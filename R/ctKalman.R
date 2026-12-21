# Assembling the ctKalman output from per-row filter scores.
#
# Factored out of ctKalmanArray() unchanged so that the stan and julia backends
# produce their prediction output from one implementation rather than two.
# Everything above this point differs between backends -- Stan runs its
# generated model, the engine runs its own filter -- and everything below it is
# arithmetic on the same four arrays, so this is where the split belongs.
#
# `e` carries ya/ycova/etaa/etacova/llrow in Stan's shape: iteration, then
# 1 = prior / 2 = updated / 3 = smoothed, then data row.
.ctKalmanTypes <- c('prior','upd','smooth')

# The elements of the output that plot as series over time, which is what
# plot.ctKalmanDF's kalmanvec selects from: the data, the prior, updated and
# smoothed estimates of observations and states, the errors against each, and
# the standardised errors when asked for. The covariances and llrow are in the
# output too, but are not series. Declared here so a caller -- ctsemGUI among
# them -- can offer the set without copying it.
.ctKalmanSeries <- c('y', paste0('y', .ctKalmanTypes), paste0('eta', .ctKalmanTypes),
  paste0('err', .ctKalmanTypes), paste0('errstd', .ctKalmanTypes))

.ctKalmanArrayAssemble <- function(e, time, Y, id, nlatent, latentNames, manifestNames,
  standardisederrors = FALSE){
  nsamples <- dim(e$etaa)[1]
  e$yprior <- array(e$ya[,1,,,drop=FALSE],dim=dim(e$ya)[-2])
  e$yupd <-  array(e$ya[,2,,,drop=FALSE],dim=dim(e$ya)[-2])
  e$ysmooth<-  array(e$ya[,3,,,drop=FALSE],dim=dim(e$ya)[-2])
  e$etaprior <-  array(e$etaa[,1,,,drop=FALSE],dim=dim(e$etaa)[-2])
  e$etaupd <-  array(e$etaa[,2,,,drop=FALSE],dim=dim(e$etaa)[-2])
  e$etasmooth <-  array(e$etaa[,3,,,drop=FALSE],dim=dim(e$etaa)[-2])
  e$ypriorcov <-  array(e$ycova[,1,,,,drop=FALSE],dim=dim(e$ycova)[-2])
  e$yupdcov <-  array(e$ycova[,2,,,,drop=FALSE],dim=dim(e$ycova)[-2])
  e$ysmoothcov <-  array(e$ycova[,3,,,,drop=FALSE],dim=dim(e$ycova)[-2])
  e$etapriorcov <-  array(e$etacova[,1,,,,drop=FALSE],dim=dim(e$etacova)[-2])
  e$etaupdcov <-  array(e$etacova[,2,,,,drop=FALSE],dim=dim(e$etacova)[-2])
  e$etasmoothcov <-  array(e$etacova[,3,,,,drop=FALSE],dim=dim(e$etacova)[-2])
  # The linear predictors and category probabilities a julia fit gives with
  # linearPredictor = TRUE: ylin<type> and its variance ylin<type>var, and
  # yprob<type> with a category per slot of the last dimension, slot c for
  # category c - 1. NaN where they do not apply.
  linear <- list()
  categories <- NULL
  if(!is.null(e$ylina)){
    for(ti in seq_along(.ctKalmanTypes)){
      typei <- .ctKalmanTypes[ti]
      linear[[paste0('ylin',typei)]] <- array(e$ylina[,ti,,,drop=FALSE],dim=dim(e$ylina)[-2])
      linear[[paste0('ylin',typei,'var')]] <- array(e$ylinvara[,ti,,,drop=FALSE],dim=dim(e$ylinvara)[-2])
      if(!is.null(e$yproba)) linear[[paste0('yprob',typei)]] <-
          array(e$yproba[,ti,,,,drop=FALSE],dim=dim(e$yproba)[-2])
    }
    if(!is.null(e$yproba)) categories <- as.character(seq_len(dim(e$yproba)[5]) - 1L)
    linear <- lapply(linear, function(a) { a[is.nan(a)] <- NA; a })
  }
  
  
  
  
  
  
  out=list(time=cbind(time), 
    y=matrix(Y,ncol=ncol(Y),dimnames=list(NULL,manifestNames)), 
    llrow=e$llrow)
  out$y[out$y==99999] <- NA
  for(basei in c('y','eta')){
    for(typei in .ctKalmanTypes){
      for(typex in c('','cov')){
        ref=paste0(basei,typei,typex)
        out[[ref]] <- e[[ref]]
        out[[ref]][out[[ref]] == 99999] <- NA
        if(basei=='y') {
          dimnames(out[[ref]]) <- list(NULL, NULL, manifestNames) 
        } 
        if(basei=='eta'){
          if(typex=='') {
            out[[ref]] <- out[[ref]][,,1:nlatent,drop=FALSE] 
            dimnames(out[[ref]]) <- list(NULL, NULL, latentNames)
          } else { #for cov
            out[[ref]] <- out[[ref]][,,1:nlatent,1:nlatent,drop=FALSE]
          }
        }
      }
    }
  }
  
  for(nm in names(linear)) {
    out[[nm]] <- linear[[nm]]
    dimnames(out[[nm]]) <- c(list(NULL, NULL, manifestNames),
      if(startsWith(nm, 'yprob')) list(categories))
  }

  for(typei in .ctKalmanTypes){
    out[[paste0('err',typei)]] <- aaply(out[[paste0('y',typei)]],1, function(yp) array(out$y-yp,dim=dim(out$y)),.drop=FALSE,.inform=TRUE)
  } 
  # 
  if(standardisederrors){
    for(typei in .ctKalmanTypes){
      arr <- array(sapply(1:dim(out$yprior)[1], function(i){
        array(sapply(1:nrow(out$y), function(r){
          tmp <- matrix(NA,length(manifestNames))
          obs <- !is.na(out$y[r,])
          # The factor of the observed block, not the observed block of the
          # full factor: those differ whenever a variable earlier in the order
          # is missing, and the latter divided a later variable's error by its
          # sd conditional on the unobserved one.
          if(sum(obs) > 0) tmp[which(obs)] <-
              matrix(solve(
                t(chol(matrix(out[[paste0('ypriorcov')]][i,r,,],ncol=length(manifestNames))[obs,obs,drop=FALSE] +
                    diag(1e-10,sum(obs)))),
                out[[paste0('err',typei)]][i,r,obs]), nrow=sum(obs))
          return(tmp)
        },simplify = 'array'), dim=c(length(manifestNames),1,nrow(out$y)))
      },simplify = 'array'), dim=c(length(manifestNames),1,nrow(out$y),nsamples))
      
      out[[paste0('errstd',typei)]] <- array(aperm(arr, c(4,3,1,2)),dim=dim(arr)[c(4,3,1)])
    }
  }
  
  mindex <- grep('(^y)|(^err)|(^ll)',names(out))
  lindex <- grep('^eta',names(out))
  nosampindex <- which(names(out) %in% c('time','y'))
  out$llrow <- matrix(out$llrow,dim(out$llrow)[1],dim(out$llrow)[2])
  
  for(i in 1:length(out)){
    d<-list()
    if(!i %in% nosampindex){
      ds <- 1:dim(out[[i]])[1]
      d <- c(d,Sample=list(ds))
    }
    do <- 1:dim(out[[i]])[ifelse(i %in% nosampindex,1,2)]#obs
    d <- c(d,Obs=list(do))
    
    if(names(out)[i] %in% 'time') d <- c(d,Row=list('Time'))
    if(names(out)[i] %in% 'y') d <- c(d,Row = list(manifestNames))
    
    
    if(length(dim(out[[i]])) > 2){
      if(i %in% mindex) dr <- manifestNames
      if(i %in% lindex) dr <- latentNames
      d <- c(d,Row=list(dr))
      if(length(dim(out[[i]])) > 3) d <- c(d,Col=list(
        if(startsWith(names(out)[i], 'yprob')) categories else dr))
    }
    
    dimnames(out[[i]]) <- d
  }
  out$id <- id
  
  return(out)
}


#' Get Kalman filter estimates from a fit
#'
#' Get Kalman filter estimates from a fit from \code{\link{ctFit}}.
#' \code{ctStanKalman} is an alias for this function. \code{ctKalman}, despite
#' the similar name, is an alias for \code{\link{ctPredict}}, which returns a
#' long data frame.
#'
#' @param fit fit object from \code{\link{ctFit}}, from any backend.
#' @param nsamples either NA (to extract all) or a positive integer from 1 to maximum samples in the fit.
#' @param cores Integer number of cpu cores to use. For a julia fit, the
#' engine's threads, over which subjects are computed side by side. For a stan
#' fit, only needed if savescores was set to FALSE when fitting.
#' @param collapsefunc function to apply over samples, such as \code{mean}
#' @param pointest If TRUE, uses the fit's point as the single sample: its
#' estimate, or for a sampled fit the median of each raw parameter's draws.
#' @param standardisederrors If TRUE, computes standardised errors for prior, upd, smooth conditions.
#' @param subjectpars if TRUE, state estimates are not returned, instead, predictions of each subjects parameters
#' are returned, for parameters that had random effects specified.
#' @param indvarstates if TRUE, do not remove indvarying states from output
#' @param removeObs Logical or integer. \code{FALSE} keeps all observations and
#' \code{TRUE} withholds all of them. A positive integer N keeps the first observed
#' occasion and every Nth occasion thereafter, separately for each subject.
#' An occasion counts if at least one manifest variable is observed. Interpolated
#' rows and rows with predictors only do not count. Withheld values remain in
#' the output for comparison and covariates are retained.
#' @param subjects 'all' (the default), or the subjects to compute for, as ids in the
#' data (see \code{realid}). The output numbers them in the order given, sorted.
#' @param realid If TRUE (the default), subjects are read as the ids in the data,
#' and integers that are not ids there are read as ctsem's numbering of the
#' subjects, 1 to N, with a message. If FALSE, they are read as that numbering.
#' @param timestep Either a positive numeric value, 'asdata' to use the times in the dataset, or 'auto' to select 
#' a timestep automatically (resulting in some interpolation but not excessive computation).
#' @param maxtime only relevant if timestep is not 'asdata'. Positive numeric denoting max time for computations.
#' @param newdata Optional long format data, in the same layout as the data
#' the model was fitted to, to compute for instead of the fit's own data. It
#' can hold new subjects, the fit's subjects with other covariate values, or a
#' record cut short. The fit's estimates (or, with \code{pointest=FALSE}, its
#' draws) are used without refitting. See \code{\link{ctPredict}}.
#' @param linearPredictor If TRUE, also return the linear predictor of each
#' manifest variable that is not Gaussian, and the category probabilities of
#' binary and ordinal variables. Julia fits only. See Value.
#' @param ... additional arguments to collpsefunc.
#'
#' @return list containing Kalman filter elements, each element in array of
#' iterations, data row, variables. llrow is the log likelihood for each row of data.
#'
#' Manifest predictions are on the scale of the observations. On the julia
#' backend, for a manifest variable that is not Gaussian, the prediction and its
#' variance are the mean and variance of the observation, with the uncertainty
#' in the latent states integrated over:
#' \itemize{
#'   \item binary: the probability of a 1;
#'   \item ordinal: the expected category, with categories numbered from 1;
#'   \item count: the expected count;
#'   \item censored: the expected recorded value;
#'   \item choice and response time: the probability of the upper boundary.
#'     The observed value is reported as the choice, 1 for the upper boundary
#'     and 0 for the lower.
#' }
#' The covariance between such a variable and any other manifest variable is
#' set to zero. On the stan backend a binary prediction is the logistic
#' function of the predicted linear predictor.
#'
#' With \code{linearPredictor = TRUE}, \code{ylinprior}, \code{ylinupd} and
#' \code{ylinsmooth} hold the mean of each such variable's linear predictor,
#' the value the measurement model gives before the link function (the log
#' rate of a count, for example), and \code{ylinpriorvar} and so on its
#' variance. \code{yprobprior}, \code{yprobupd} and \code{yprobsmooth} hold
#' the probability of each category of a binary or ordinal variable, with the
#' category value in the last dimension: 0 and 1 for a binary variable, 1 to
#' the number of categories for an ordinal one. Each is NA for a variable it
#' does not apply to.
#' @aliases ctStanKalman
#' @export
#'
#' @examples 
#' k=ctKalmanArray(ctstantestfit,subjectpars=TRUE,collapsefunc=mean)
ctKalmanArray <- function(fit,nsamples=NA,pointest=TRUE, collapsefunc=NA,cores=getOption("mc.cores", 2L),
  subjects='all', timestep='asdata',maxtime='asdata',
  standardisederrors=FALSE, subjectpars=TRUE, indvarstates=FALSE,removeObs=F,realid=TRUE,
  newdata=NULL, linearPredictor=FALSE,...){
  if(!is.null(newdata)) fit <- .ctFitReplaceData(fit, newdata)
  if(isTRUE(linearPredictor) && !.ctFitIsJulia(fit)) stop(
    "linearPredictor = TRUE needs a fit from ctFit(backend = 'julia').", call. = FALSE)
  if(!identical(subjects,'all') && .ctIsFit(fit))
    subjects <- sort(as.vector(.ctResolveSubjects(fit, subjects, realid)))
  
  # The julia engine produces the same four arrays from its own forward pass;
  # everything downstream of that is shared (see .ctKalmanArrayAssemble below
  # and R/ctBackendKalman.R).
  if(inherits(fit,'ctJuliaFit')){
    # `cores` is the engine's ceiling for the call: on a Laplace fit the
    # predictions from each subject's earlier rows (ctsem_laplace_sequential,
    # and its mixture) solve every subject's effects side by side. The samples
    # go through the engine one at a time.
    return(.ctBackendWithMaxChunks(cores, ctBackendKalman(fit,subjects=subjects,
      timestep=timestep,maxtime=maxtime,
      removeObs=removeObs,pointest=pointest,nsamples=nsamples,collapsefunc=collapsefunc,
      standardisederrors=standardisederrors,subjectpars=subjectpars,
      indvarstates=indvarstates,linearPredictor=linearPredictor,...)))
  }
  if(!'ctStanFit' %in% class(fit)) stop('Not a fit from ctFit().')
  if(identical(subjects,'all')) subjects <- 1:max(fit$standata$subject)
  if(fit$standata$intoverstates==0){
    warning('Kalman filter operation unreliable when states were sampled -- system noise represents prior while point estimates represent posterior / smoothed')
  }
  message('Computing state estimates..')
  # standata <- fit$standata
  if(pointest)  samples <- matrix(fit$stanfit$rawest,nrow=1)
  
  if(!pointest){
    samples<-ctStanRawSamples(fit)
    if(!is.na(nsamples)) samples <- samples[sample(1:nrow(samples),nsamples),,drop=FALSE] else nsamples <- nrow(samples)
    if(is.function(collapsefunc)) samples = matrix(apply(samples,2,collapsefunc,...),ncol=ncol(samples))
  }
  
  # use only selected subjects data -----------------------------------------
  if(length(subjects)!=fit$standata$nsubjects){
    idstore <- fit$standata$subject
    if(length(fit$stanfit$stanfit@sim)==0) { #only select subjects if optimized fit
      fit$standata <- standatact_specificsubjects(fit$standata, subjects = subjects)
      subjects <- sort(unique(fit$standata$subject))
    }
  }
  
  if (isTRUE(removeObs) || (is.numeric(removeObs) && removeObs > 0)) {
    hide <- .ctWithheldOccasions(fit$standata$subject, fit$standata$nobs_y > 0,
      removeObs)
    for (field in c('nobs_y', 'nbinary_y', 'ncont_y', 'whichobs_y',
                    'whichbinary_y', 'whichcont_y')) {
      values <- fit$standata[[field]]
      if (is.matrix(values)) values[hide, ] <- 0L else values[hide] <- 0L
      fit$standata[[field]] <- values
    }
  }

  # timerange ---------------------------------------------------------------
  
  if(timestep=='auto'){
    timediff <- diff(fit$standata$time)
    timediff <- timediff[timediff > 0]
    if(fit$standata$intoverstates==1) timestep=median(timediff)/5 else timestep ='asdata'
  }
  if(all(maxtime == 'asdata')) maxtime <- max(fit$standata$time[fit$standata$subject %in% subjects]) 
  if(is.na(timestep)) timestep=0
  
  if(!'asdata' %in% timestep && fit$ctstanmodel$continuoustime) {
    if(fit$ctstanmodel$continuoustime != TRUE) stop('Discrete time model fits must use timestep = "asdata"')
    times <- seq(min(fit$standata$time[fit$standata$subject %in% subjects]) ,maxtime,timestep)
    fit$standata <- standataFillTime(fit$standata,times,subject=subjects,maintainT0=TRUE)
  }
  
  #only do computations for rows of subjects requested, only really necessary for sampling approach because otherwise dropped from data
  fit$standata$dokalmanrows <- as.integer(fit$standata$subject %in% subjects)
  
  
  e=stan_constrainsamples(sm = fit$stanmodel,standata = fit$standata,
    savesubjectmatrices = subjectpars,
    samples = samples,cores=cores,savescores=TRUE,pcovn=5)
  
  
  e$ya <- e$ya[,,fit$standata$dokalmanrows==1,,drop=FALSE]
  e$ycova <- e$ycova[,,fit$standata$dokalmanrows==1,,,drop=FALSE]
  e$etaa <- e$etaa[,,fit$standata$dokalmanrows==1,,drop=FALSE]
  e$etacova <- e$etacova[,,fit$standata$dokalmanrows==1,,,drop=FALSE]
  
  nlatent <- ifelse(!indvarstates, fit$standata$nlatent,fit$standata$nlatentpop)
  latentNames <- fit$ctstanmodel$latentNames
  if(indvarstates) latentNames <- c(latentNames,
    getparnames(fit,popstatesonly=TRUE)
  )

  out <- .ctKalmanArrayAssemble(e,
    time = fit$standata$time[fit$standata$dokalmanrows==1],
    Y = fit$standata$Y[fit$standata$dokalmanrows==1,,drop=FALSE],
    id = fit$standata$subject[fit$standata$dokalmanrows==1],
    nlatent = nlatent, latentNames = latentNames,
    manifestNames = fit$ctstanmodelbase$manifestNames,
    standardisederrors = standardisederrors)

  return(out)
}

#' @export
ctStanKalman <- ctKalmanArray




#' Expected trajectories of persons who differ
#'
#' Plots or returns the expected trajectories of hypothetical persons who differ
#' in one time independent predictor, or in one individually varying parameter,
#' such as a random intercept, initial state or drift effect.
#'
#' @param fit A fitted object from \code{\link{ctFit}}.
#' @param vary A character vector naming what to vary: time independent
#'   predictors, and parameters that vary between persons, by their names in
#'   the model (such as \code{'mmX'} or \code{'T0m_X'}). Each is varied on its
#'   own. \code{'all'}, the default, varies every time independent predictor
#'   and every parameter that varies between persons.
#' @param sdValues For a parameter that varies between persons, the values of
#'   its random effect to show, in standard deviations of the random effect.
#'   The default, \code{c(-1, 0, 1)}, shows a person one standard deviation
#'   either side of the population mean, and one at it.
#' @param correlated For a parameter that varies between persons. If FALSE
#'   (the default), the other random effects stay at their population means.
#'   If TRUE, they take their expected values given the varied one, from the
#'   estimated covariances of the random effects.
#' @param quantiles For a time independent predictor, the quantiles of its
#'   observed values to show. Default is c(.16,.5,.84): the median, and one
#'   standard deviation either side for a normally distributed predictor.
#' @param TIPvalues An nvalue * nTIpred numeric matrix of values for the time
#'   independent predictors in \code{vary}, a column for each, in the order
#'   they are named. Default is NA, which uses \code{quantiles} instead.
#' @param subject The subject whose observation times and time dependent
#'   predictors the hypothetical persons take, as an id in the data (see
#'   \code{realid}), or NULL (the default) for the first subject.
#' @param realid If TRUE (the default), subject is read as an id in the data,
#' and an integer that is not an id there as ctsem's numbering of the
#' subjects, 1 to N, with a message. If FALSE, it is read as that numbering.
#' @param timestep A numeric value specifying the time step for predictions.
#'   Default is 'auto', which chooses one from the data.
#' @param plot If TRUE (the default), returns a list of ggplot objects. If
#'   FALSE, returns a data frame of the predictions.
#' @param doDynamics If TRUE (the default), also plots the discrete time effects
#'   (see \code{\link{ctDiscretePars}}) at each value of a time independent
#'   predictor. Can be slow for systems with many processes.
#' @param discreteTimeQuantiles A numeric vector of length 3 specifying the
#'   quantiles of the discrete time effects to plot, when showUncertainty is
#'   TRUE.
#' @param dynamicsControl A named list of additional arguments to pass to
#' \code{\link{ctDiscretePars}} and \code{\link{ctDiscreteParsPlot}}
#' when \code{doDynamics=TRUE}. Arguments matching
#' \code{ctDiscreteParsPlot} are automatically routed to the plot call.
#' Internally controlled arguments \code{fit}, \code{ctstanfitobj}, \code{plot},
#' \code{subjects}, \code{realid}, \code{impulseType} (and its deprecated spelling
#' \code{observational}), \code{x}, \code{quantiles}, and
#' \code{splitSubjects} are ignored if supplied.
#' @param showUncertainty If TRUE (the default), plots uncertainty bands.
#'
#' @return If plot is TRUE, a list of ggplot objects: \code{Process$Observed}
#'   and \code{Process$Latent} hold the expected trajectories of the observed
#'   variables and the latent processes, one plot for each name in
#'   \code{vary}, and \code{Dynamics} the discrete time effects for each time
#'   independent predictor. If plot is FALSE, a data frame of the predictions,
#'   with one subject for each value, named by it, such as \code{'TI1 = 0.53'}
#'   or \code{'mmX = -1'}.
#'
#' @details Each value shown is a hypothetical person with no observations,
#'   observed at the times of \code{subject} and with its time dependent
#'   predictors. For a time independent predictor, the person has that value
#'   of the predictor and the others at zero. For a parameter that varies
#'   between persons, the person's random effect for it is the given number of
#'   standard deviations from the population mean, on the parameter's raw
#'   scale, where the random effects are normal.
#'
#'   For a time independent predictor the uncertainty bands show the spread of
#'   persons with that value of the predictor, including the differences
#'   between persons that the random effects describe. For a parameter that
#'   varies between persons they show the spread of that one person's values
#'   about their expected trajectory.
#'
#'   Varying a parameter needs a fit with \code{intoverpop = 'laplace'}, the
#'   julia default, and one level of random effects.
#'   The dynamics panels are drawn for time independent predictors only.
#'
#'   \code{\link{ctPredictTIP}} is this function for time independent
#'   predictors.
#'
#' @seealso \code{\link{ctPredict}} for the predictions of persons with
#'   observations, those in the data or in new data.
#' @examples
#' \donttest{
#' if (isTRUE(ctJuliaStatus()$available)) {
#' # Persons one standard deviation either side of the population mean in each
#' # random effect, and at each quantile of the predictors.
#' p <- ctPredictVarying(ctsemtestfit, doDynamics = FALSE)
#' print(names(p$Process$Observed))
#' ctJuliaKill("session")
#' }
#' }
#' @export
ctPredictVarying <- function(fit, vary = 'all', sdValues = c(-1, 0, 1),
  correlated = FALSE, quantiles = c(.16, .5, .84), TIPvalues = NA, subject = NULL,
  realid = TRUE, timestep = 'auto', plot = TRUE, doDynamics = TRUE,
  discreteTimeQuantiles = c(.025, .5, .975), dynamicsControl = list(),
  showUncertainty = TRUE){
  sf <- fit
  if(!is.list(dynamicsControl)) stop('dynamicsControl must be a list')
  if(length(dynamicsControl) > 0 && (is.null(names(dynamicsControl)) || any(names(dynamicsControl) == ''))){
    stop('dynamicsControl must be a named list')
  }
  dynamicsControl[names(dynamicsControl) %in% c('fit','ctstanfitobj','plot','subjects','realid','observational','impulseType','x',
    'quantiles','splitSubjects')] <- NULL
  dynamicsPlotControl <- dynamicsControl[names(dynamicsControl) %in% names(formals(ctDiscreteParsPlot))]
  dynamicsControl <- dynamicsControl[!names(dynamicsControl) %in% names(dynamicsPlotControl)]
  # Everything below reads the fit through accessors rather than through
  # `standata`, so this works for stan and julia fits alike; the covariate
  # grid it builds is a *dataset*, which is what all three consume.
  ctmb <- .ctFitModelObject(sf)
  population <- .ctPredictVaryingPopulation(sf)
  varyingNames <- if(!is.null(population)) population$param else
    tryCatch(.ctModelRawPopVarNames(ctmb$pars), error = function(e) character())
  if(identical(vary, 'all')) vary <- c(ctmb$TIpredNames, varyingNames)
  if(!length(vary)) stop('The model has no time independent predictors or ',
    'parameters that vary between persons.')
  vary <- unique(as.character(vary))
  tipreds <- vary[vary %in% ctmb$TIpredNames]
  varied <- vary[!vary %in% ctmb$TIpredNames]
  unknown <- varied[!varied %in% varyingNames]
  if(length(unknown)) stop('vary names neither a time independent predictor nor ',
    'a parameter that varies between persons: ', paste(unknown, collapse = ', '))
  if(length(varied) && is.null(population)) stop('Varying a parameter (',
    paste(varied, collapse = ', '), ') needs a fit with intoverpop = \'laplace\', ',
    'the julia default, and one level of random effects. Time independent ',
    'predictors can be varied for any fit.')
  if(length(subject) > 1) stop('>1 subject!')
  subject <- if(is.null(subject)) 1L else as.vector(.ctResolveSubjects(sf, subject, realid))
  if(.ctFitNsubjects(sf) < 3) stop('With fewer than 3 subjects in the data, these predictions are not possible')

  if(length(tipreds)){
    if(all(is.na(TIPvalues))){
      TIPvalues = apply(.ctFitTIpredData(sf)[,tipreds,drop=FALSE],2,quantile,probs=quantiles)
    }
    TIPvalues <- as.matrix(TIPvalues)
    if(ncol(TIPvalues) != length(tipreds)) stop('TIPvalues needs a column for each ',
      'time independent predictor in vary: ', paste(tipreds, collapse = ', '))
    #check for duplicates in columns of TIPvalues and stop if found
    if(!all(apply(TIPvalues,2,function(x) length(unique(x))==length(x)))){
      stop('Duplicate values for TI predictors -- if using categorical / dummy predictors, specify values using TIPvalues arg')
    }
    TIPvalues <- matrix(apply(TIPvalues,2,function(x) sort(x)),ncol=ncol(TIPvalues)) #sort ascending to get plot colours correct
  }
  sdValues <- sort(unique(as.numeric(sdValues)))
  if(length(varied) && (!length(sdValues) || anyNA(sdValues))) stop('sdValues must be numbers.')

  # Kept before .ctFitReplaceData() below swaps in the fabricated dataset: the
  # nonlinear dynamics panel needs the fit as estimated, not the one refitted
  # against all-missing data.
  originalfit <- sf
  contextdependent <- isTRUE(.ctModelIsContextDependent(sf))

  dat <- data.frame(.ctFitLongData(sf))
  idmap <- .ctFitIdMap(sf)
  dat <- dat[dat[[ctmb$subjectIDname]] %in% idmap[match(subject, idmap[,2]),1],,drop=FALSE]
  dat[,ctmb$manifestNames] <- NA #set all manifest obs to missing
  dat[,ctmb$TIpredNames] <- 0 #set all covariates to zero

  # One pseudo-subject per value, its id naming both. ctsem numbers subjects
  # in the order of their ids as strings, so "TI2 = -0.03" comes before
  # "TI2 = -1.02", and a predictor's ids need not follow the order of `vary`
  # either: everything below finds a pseudo-subject by its id, never by its
  # position. Values are rounded to as few places (two at least) as keep them
  # apart, since two values sharing an id would be one subject.
  values <- list()
  for(tipi in seq_along(tipreds)) values[[tipreds[tipi]]] <- TIPvalues[,tipi]
  for(p in varied) values[[p]] <- sdValues
  ids <- lapply(names(values), function(name){
    digits <- 2
    while(anyDuplicated(round(values[[name]],digits)) && digits < 15) digits <- digits + 1
    paste0(name,' = ',round(values[[name]],digits))
  })
  names(ids) <- names(values)
  pseudo <- function(name){
    do.call(rbind, lapply(seq_along(values[[name]]), function(vali){
      tdat <- dat
      tdat[[ctmb$subjectIDname]] <- ids[[name]][vali]
      if(name %in% tipreds) tdat[,name] <- values[[name]][vali]
      tdat
    }))
  }

  k <- NULL
  if(length(tipreds)){
    tipdat <- do.call(rbind, lapply(tipreds, pseudo))
    tipfit <- .ctFitReplaceData(sf, tipdat)
    k <- ctPredict(fit = tipfit,subjects=unique(tipdat[[ctmb$subjectIDname]]),realid=TRUE,timestep=timestep)
  }
  if(length(varied)){
    redat <- do.call(rbind, lapply(varied, pseudo))
    # Each pseudo-subject's random effects, moved from the population mean: by
    # its multiple of the varied effect's standard deviation, and with
    # `correlated` the others by their regression on it.
    shift <- matrix(0, 0, length(population$parnumber),
      dimnames = list(NULL, as.character(population$parnumber)))
    for(p in varied){
      j <- match(p, population$param)
      direction <- if(isTRUE(correlated)) population$cov[, j] / sqrt(population$cov[j, j]) else
        replace(numeric(length(population$parnumber)), j, sqrt(population$cov[j, j]))
      rows <- outer(values[[p]], direction)
      rownames(rows) <- ids[[p]]
      shift <- rbind(shift, rows)
    }
    refit <- .ctFitReplaceData(sf, redat)
    out <- meltkalman(ctBackendKalman(refit, subjects = 'all', timestep = timestep,
      pointest = TRUE, subjectpars = FALSE, subjectShift = shift))
    reidmap <- .ctFitIdMap(refit)
    out$Subject <- factor(reidmap[match(out$Subject, reidmap[,2]),1])
    k <- if(is.null(k)) out else rbind(k[, names(out)], out)
  }
  k = k[k$Element %in% c('etaprior','yprior','ypriorcov','etapriorcov'),]
  k$V1 <- k$variable <- NULL

  if(!plot) return(k) else{
    Sample <- Col <- CovariateValue <- Effect <- Subject<- NULL #local variables for ggplot
    gglist <- list(Process=list(Observed=list(),Latent=list()),Dynamics=list(Independent=list(),Correlated=list())) #empty list
    for(name in names(values)){
      ks <- k[as.character(k$Subject) %in% ids[[name]],]
      ks$Subject <- factor(as.numeric(gsub('^.* = ','',ks$Subject))) #extract the subject value
      title <- if(name %in% tipreds) name else paste0(name, ' (sd)')

      for(elementi in c('yprior','etaprior')){
        ksp=plot.ctKalmanDF(ks,plot=FALSE,kalmanvec=elementi,
          polygonsteps = ifelse(showUncertainty,10,0))
        ksp <- ksp +
          aes(linetype=NULL,colour=Subject,fill=Subject)+
          scale_colour_manual(values=colorRampPalette(c("red",'black', "blue"))(length(unique(ksp$data$Subject))))+
          scale_fill_manual(values=colorRampPalette(c("red",'black', "blue"))(length(unique(ksp$data$Subject))))+
          theme(legend.position = 'bottom')+
          guides(colour=guide_legend(title=title))+
          ggtitle(paste0('Effect of ',name,' on ',ifelse(elementi=='yprior','observed','latent'),' trajectory'))+
          facet_wrap(vars(Variable),scales ='free_y')

        gglist[['Process']][[ifelse(elementi=='yprior','Observed','Latent')]][[name]] <- ksp
      }

      #include ctstandiscretepars plots
      if(doDynamics && name %in% tipreds){
        tipi <- match(name, tipreds)
        for(typei in c('Independent','Correlated')){
          if(contextdependent){
            # See .ctPredictTIPDynamics: reading a pseudo-subject's frozen
            # DRIFT would report where its fabricated trajectory drifted to,
            # not what the covariate does. The correlated variant shocks each
            # process by one standard deviation together with the correlated
            # changes in the others, rather than premultiplying by a bare
            # correlation matrix.
            ctd <- .ctPredictTIPDynamics(originalfit,
              tipredIndex = match(name, ctmb$TIpredNames),
              values = TIPvalues[,tipi], times = if(!is.null(dynamicsControl$times))
                dynamicsControl$times else seq(0,10,.5),
              ntipred = length(ctmb$TIpredNames),
              nsamples = if(!is.null(dynamicsControl$nsamples)) dynamicsControl$nsamples else 5,
              latentNames = ctmb$latentNames,
              impulseType = if(typei %in% 'Independent') 'unit' else 'observed',
              standardise = isTRUE(dynamicsControl$standardise),
              quiet = tipi > 1 || !typei %in% 'Independent')
          } else {
          discreteParsArgs <- c(dynamicsControl, list(
            fit=tipfit,
            plot=FALSE,
            subjects=ids[[name]], realid=TRUE,
            impulseType = if(typei %in% 'Independent') 'unit' else 'observed'))
          ctd=do.call(ctDiscretePars, discreteParsArgs)
          # Labelled by id, in ctsem's order; relabel each by its row of
          # TIPvalues, as the context dependent panel labels them.
          dimnames(ctd)$Subject <- match(dimnames(ctd)$Subject, ids[[name]])
          }
          if(showUncertainty) ctdQuantiles <- discreteTimeQuantiles else ctdQuantiles <- c(.5,.5,.5)
          ctdp=do.call(ctDiscreteParsPlot, c(dynamicsPlotControl,
            list(x=ctd,quantiles=ctdQuantiles,splitSubjects = TRUE)))
          # Subject is a factor: index by the row it names, not by its codes,
          # which order "10" before "2".
          ctdp$data$CovariateValue <- factor(round(
            TIPvalues[as.integer(as.character(ctdp$data$Subject)),tipi],3))

          ctdp=ctdp+aes(colour=CovariateValue,fill=CovariateValue)+
            facet_wrap(vars(Effect))+theme(legend.position = 'bottom')+
            scale_colour_manual(values=colorRampPalette(c("red",'black', "blue"))(nrow(TIPvalues)))+
            scale_fill_manual(values=colorRampPalette(c("red",'black', "blue"))(nrow(TIPvalues)))+
            theme(legend.position = 'bottom') +
            guides(colour=guide_legend(title=name),
              fill=guide_legend(title=name))

          gglist[['Dynamics']][[typei]][[name]] <- ctdp
        }
      }
    }
    return(gglist)
  }
}

# The random effects a pseudo-subject can be moved along, at the point the
# trajectories are computed from: their names, their positions in the raw
# parameter vector, and their raw-scale covariance. NULL where a subject's
# random effects cannot be set (`.ctBackendShiftedSubjectValues()`): a fit off
# the Laplace route, or one with random effects above the subject.
.ctPredictVaryingPopulation <- function(fit) {
  if (!.ctFitIsJulia(fit)) return(NULL)
  spec <- .ctBackendSpec(fit)
  if (is.null(spec$laplace) || length(spec$laplace$levels) != 1L) return(NULL)
  raw <- .ctBackendKalmanSamples(fit, TRUE, NA, NA)
  populations <- .ctBackendPopulations(fit, raw[1L, , drop = FALSE])
  if (!length(populations)) return(NULL)
  population <- populations[[1L]]
  k <- length(population$parnumber)
  list(param = as.character(population$param),
    parnumber = as.integer(population$parnumber),
    cov = matrix(population$covariance[1L, , ], k, k))
}

#' ctPredictTIP
#'
#' Outputs the estimated effect of time independent predictors (covariate
#' moderators) on the expected observations. This is
#' \code{\link{ctPredictVarying}} for time independent predictors, which can
#' also vary parameters that differ between persons.
#'
#' @param sf A fitted object from \code{\link{ctFit}}, from any backend.
#' @param tipreds A character vector specifying which time independent predictors to use. Default is 'all', which uses all time independent predictors in the model.
#' @param subject The subject for which predictions are made, as an id in the data
#' (see \code{realid}), or NULL (the default) for the first subject.
#' This is relevant only when time dependent predictors are also included in the model.
#' @param realid If TRUE (the default), subject is read as an id in the data,
#' and an integer that is not an id there as ctsem's numbering of the
#' subjects, 1 to N, with a message. If FALSE, it is read as that numbering.
#' @param doDynamics A logical value indicating whether to plot the effects of time independent predictors on the dynamics of the system. Default is TRUE.
#' Can be problematic for systems with many dimensions.
#' @param timestep A numeric value specifying the time step for predictions. Default is 'auto', which tries to automatically determine an appropriate time step.
#' @param plot A logical value indicating whether to ggplot the results instead of returning a data.frame of predictions. Default is TRUE.
#' @param quantiles A numeric vector specifying the quantiles of the time independent predictors to plot. Default is c(.16,.5,.84): the median, and one standard deviation either side for a normally distributed predictor.
#' @param discreteTimeQuantiles a numeric vector of length 3 specifying the quantiles of the discrete time points to plot, when
#' showUncertainty is TRUE.
#' @param dynamicsControl A named list of additional arguments to pass to
#' \code{\link{ctDiscretePars}} and \code{\link{ctDiscreteParsPlot}}
#' when \code{doDynamics=TRUE}. Arguments matching
#' \code{ctDiscreteParsPlot} are automatically routed to the plot call.
#' Internally controlled arguments \code{fit}, \code{ctstanfitobj}, \code{plot},
#' \code{subjects}, \code{realid}, \code{impulseType} (and its deprecated spelling
#' \code{observational}), \code{x}, \code{quantiles}, and
#' \code{splitSubjects} are ignored if supplied.
#' @param showUncertainty A logical value indicating whether to plot the uncertainty of the predictions. Default is TRUE.
#' @param TIPvalues An nvalue * nTIpred numeric matrix specifying the fixed values for each time independent predictor effect to plot.
#' Default is NA, which instead relies on the quantiles specified in the quantiles argument.
#'
#' @return If plot is TRUE, a list of ggplot objects showing the estimated effects of covariate moderators. Otherwise, a data frame with the predictions.
#'
#' @details This function estimates the effects of covariate moderators on the expected process
#' and observations for a specified subject in a dynamic system. The covariate moderators are defined at the specified quantiles,
#' and their effects on the trajectory are plotted or returned as a data frame.
#' \code{ctPredictTIP(fit, tipreds)} is \code{ctPredictVarying(fit, vary = tipreds)}.
#'
#' @seealso \code{\link{ctPredictVarying}}
#' @examples
#' # Example usage:
#' ctPredictTIP(ctstantestfit, tipreds='all', doDynamics=FALSE, plot=TRUE)
#' @export
ctPredictTIP <- function(sf,tipreds='all',subject=NULL,timestep='auto',doDynamics=TRUE, plot=TRUE,
  quantiles=c(.16,.5,.84), discreteTimeQuantiles=c(.025, .5, .975),
  dynamicsControl=list(),
  showUncertainty=TRUE,
  TIPvalues=NA, realid=TRUE){
  if(tipreds[1] %in% 'all') tipreds <- .ctFitModelObject(sf)$TIpredNames
  if(!length(tipreds)) stop('The model has no time independent predictors')
  ctPredictVarying(sf, vary = tipreds, quantiles = quantiles, TIPvalues = TIPvalues,
    subject = subject, realid = realid, timestep = timestep, plot = plot,
    doDynamics = doDynamics, discreteTimeQuantiles = discreteTimeQuantiles,
    dynamicsControl = dynamicsControl, showUncertainty = showUncertainty)
}

#' ctPredict
#'
#' Outputs predicted, updated, and smoothed estimates of manifest indicators and latent states,
#' with covariances, for specific subjects from data fit with \code{\link{ctFit}},
#' at the fit's point estimate. This is the optimum for an optimised fit, and
#' the median of each raw parameter's draws for a sampled fit.
#' \code{ctKalman} is an alias for this function. \code{ctStanKalman}, despite
#' the similar name, is an alias for \code{\link{ctKalmanArray}}, which returns
#' a list of arrays.
#'
#' @param fit fit object as generated by \code{\link{ctFit}}.
#' @param timerange Either 'asdata' to just use the observed data range, or a numeric vector of length 2 denoting start and end of time range, 
#' allowing for estimates outside the range of observed data. Ranges smaller than the observed data are ignored.
#' @param timestep Either 'asdata' to just use the observed data 
#' (which also requires 'asdata' for timerange) or a positive numeric value
#' indicating the time step to use for interpolating values. Lower values give a more accurate / smooth representation,
#' but take a little more time to calculate. 
#' @param subjects subject ids to predict for, or NULL (the default) for the first
#' subject in the data, or every subject in \code{newdata} when that is given.
#' With \code{realid=FALSE}, integers denoting subjects from 1 to N.
#' @param removeObs Logical or integer. \code{FALSE} keeps all observations and
#' \code{TRUE} withholds all of them. A positive integer N keeps the first observed
#' occasion and every Nth occasion thereafter, separately for each subject.
#' An occasion counts if at least one manifest variable is observed. Interpolated
#' rows and rows with predictors only do not count. Withheld values remain in
#' the output for comparison and covariates are retained.
#' @param standardisederrors if TRUE, also include standardised error output (based on covariance
#' per time point).
#' @param plot Logical. If TRUE, plots output instead of returning it. 
#' See \code{\link{plot.ctKalmanDF}} 
#' (Stan based fit) for the possible arguments.
#' @param randomEffects For an \code{intoverpop='laplace'} fit, which levels
#'   of random effects the trajectories include. Naming one of the model's id
#'   columns includes that level and all levels above it, so the innermost id
#'   gives each subject its own trajectory, and an outer id gives the group
#'   mean, shared by the subjects in the group. \code{'population'} includes
#'   none, giving the trajectory implied by the population parameters alone.
#'   Defaults to the innermost id. Ignored for other fits.
#'
#'   With one level of random effects, in an optimised or a sampled fit, each
#'   subject's predicted and updated values use its random effects as estimated
#'   from its observations up to each time, and its smoothed values use them as
#'   estimated from its whole record. With more than one level, all values use
#'   the random effects estimated from each subject's whole record, and a
#'   warning says so. The whole record's estimates are those of the fit, and do not
#'   change when this call changes which rows are filtered (selected subjects,
#'   a time grid, \code{removeObs}). So with every observation withheld, the
#'   smoothed values still use the subject's own random effects.
#' @param realid If TRUE (the default), subjects are read as the ids in the data,
#' and integers that are not ids there are read as ctsem's numbering of the
#' subjects, 1 to N, with a message. If FALSE, they are read as that numbering.
#' @param newdata Optional long format data to predict for instead of the
#' data the model was fitted to, with the same columns: an id, a time, the
#' manifest variables (\code{NA} where nothing is observed) and the
#' predictors. It can hold new subjects, such as hypothetical people with
#' chosen covariate values, a subject of the fit with other covariate values,
#' or a record cut short at some time, to see what could be predicted then.
#' The fit's estimates are used without refitting, and the model structure is
#' kept for any number of subjects. A subject's predicted (prior) and updated
#' values are conditional on its rows in \code{newdata} up to each time, and
#' its smoothed values on all of its rows. For a fit with random effects this
#' includes the subject's random effects (as estimated from those rows for a
#' Laplace or sampled fit with one level of random effects, and otherwise as
#' \code{randomEffects} describes), so a subject with no observations gets the
#' population's prediction for its covariate values. A row with nothing
#' observed gives a prediction at that time. A time dependent predictor left
#' \code{NA} is taken as zero, as in \code{\link{ctFit}}.
#' @param linearPredictor If TRUE, also return the linear predictor of each
#' manifest variable that is not Gaussian, and the category probabilities of
#' binary and ordinal variables, as described under Value. Julia fits only.
#' @param ... additional arguments to pass to \code{\link{plot.ctKalmanDF}}.
#' @return A long format data frame of class \code{ctKalmanDF}, with one row
#'   per subject, time, quantity and variable. \code{Element} names the
#'   quantity: \code{etaprior}, \code{etaupd} and \code{etasmooth} for the
#'   predicted, updated and smoothed latent states, \code{yprior},
#'   \code{yupd} and \code{ysmooth} for the same of the manifest variables,
#'   \code{y} for the data, \code{errprior}, \code{errupd} and
#'   \code{errsmooth} for the data minus each prediction, the covariances
#'   (\code{etapriorcov}, \code{ypriorcov} and so on) and \code{llrow}, the
#'   log likelihood of each row. With \code{standardisederrors=TRUE},
#'   \code{errstdprior}, \code{errstdupd} and \code{errstdsmooth} are
#'   included too. \code{Subject} and \code{Time} give the subject and time,
#'   \code{Row} the variable or a covariance's row, \code{Col} a covariance's
#'   column, \code{value} the value, and \code{sd} the standard deviation of
#'   a predicted, updated or smoothed value. Manifest values are
#'   on the scales \code{\link{ctKalmanArray}} describes. With
#'   \code{linearPredictor=TRUE}, \code{ylinprior}, \code{ylinupd} and
#'   \code{ylinsmooth} give the linear predictor of each manifest variable
#'   that is not Gaussian, with its \code{sd}, and \code{yprobprior},
#'   \code{yprobupd} and \code{yprobsmooth} the probability of each category
#'   of a binary or ordinal variable, with the category value in \code{Col}.
#'   With \code{plot=TRUE}, a plot instead (see \code{\link{plot.ctKalmanDF}}).
#' @seealso \code{\link{ctPredictVarying}} for the expected trajectories of
#'   persons who differ in one time independent predictor or random effect.
#' @examples
#' \donttest{
#' 
#' #Basic
#' ctPredict(ctstantestfit, timerange=c(0,60), plot=TRUE)
#' 
#' #Multiple subjects, y and yprior, showing plot arguments
#' plot1<-ctPredict(ctstantestfit, timerange=c(0,60), timestep=.1, plot=TRUE,
#'   subjects=2:3, 
#'   kalmanvec=c('y','yprior'),
#'   errorvec=c(NA,'ypriorcov')) #'auto' would also have achieved this
#'   
#'  #modify plot as per normal with ggplot
#'  print(plot1+ggplot2::coord_cartesian(xlim=c(0,10)))
#'  
#'  #or generate custom plot from scratch:#'  
#'  k=ctPredict(ctstantestfit, timerange=c(0,60), timestep=.1, subjects=2:3)
#'  library(ggplot2)
#'  ggplot(k[k$Element %in% 'yprior',],
#'    aes(x=Time, y=value,colour=Subject,linetype=Row)) +
#'    geom_line() +
#'    theme_bw()
#'
#' #New subjects: two hypothetical people differing only in TI1, each
#' #observed once at time 0, predicted to time 4.
#' newsubjects <- data.frame(id = c('lowTI1', 'highTI1'), time = 0,
#'   Y1 = 8, Y2 = 12, TD1 = 0, TI1 = c(-1, 1))
#' newsubjects <- rbind(newsubjects,
#'   transform(newsubjects, time = 4, Y1 = NA, Y2 = NA))
#' k <- ctPredict(ctstantestfit, newdata = newsubjects, timerange = c(0, 4),
#'   timestep = .1)
#' k[k$Element %in% 'yprior' & k$Time == 4, ]
#' ctPredict(ctstantestfit, newdata = newsubjects, timerange = c(0, 4),
#'   timestep = .1, plot = TRUE, kalmanvec = 'yprior', errorvec = 'ypriorcov')
#'  }
#' @aliases ctKalman
#' @export

ctPredict<-function(fit, timerange='asdata', timestep='auto',
  subjects=NULL, removeObs = FALSE, plot=FALSE, 
  standardisederrors=FALSE,realid=TRUE,randomEffects=NULL,newdata=NULL,
  linearPredictor=FALSE,...){


  if('ctsemFit' %in% class(fit)) stop('This function is no longer supported with ctsemOMX, try ctsem')
  if(!inherits(fit,c('ctStanFit','ctJuliaFit'))) stop('fit object is not a ctsem fit!')

  # Other data under the fitted model (`.ctFitReplaceData()`), from here on
  # the data this call predicts for.
  if(!is.null(newdata)) fit <- .ctFitReplaceData(fit, newdata)

  # get subjects ------------------------------------------------------------
  idmap <- .ctFitIdMap(fit) #store now because we may reduce it
  if(is.null(subjects)) subjects <- if(is.null(newdata)) idmap[1,1] else idmap[,1]
  if('factor' %in% class(idmap$original)) idmap$original <- as.character(idmap$original)
  if('factor' %in% class(subjects)) subjects <- as.character(subjects)
  subjectsarg <- subjects
  subjects <- .ctResolveSubjects(fit, subjects, realid)
  # Read as ctsem's numbering, the output is labelled with it, which is also
  # what plot() below is asked for.
  realid <- attr(subjects, 'realid')
  subjects <- sort(as.vector(subjects)) #in case not entered in ascending order

  # `randomEffects` is a named argument rather than part of `...`, which goes
  # to plot(). Only passed on when set, so a Stan fit never sees an argument
  # that means nothing to it.
  kalmanargs <- list(fit,pointest=TRUE,realid=FALSE,
    removeObs=removeObs, subjects=subjects,timestep = timestep,maxtime=max(timerange),
    collapsefunc=mean, indvarstates = FALSE,standardisederrors = standardisederrors)
  if(!is.null(randomEffects)) kalmanargs$randomEffects <- randomEffects
  if(isTRUE(linearPredictor)) kalmanargs$linearPredictor <- TRUE
  out <- do.call(ctKalmanArray, kalmanargs) #extract state predictions
  
  out <- meltkalman(out)
  out[['Subject']] <- factor(subjects[out[['Subject']]]) #correct for subjects being set 1:Nsub by ctKalmanArray
  if(!all(timerange %in% 'asdata')) out <- out[out$Time >= min(timerange) & out$Time <= max(timerange),]
  if(realid){
    out$Subject <- factor(idmap[
      match(out$Subject,idmap[,2]),1])
  }
  
  # out=out[!(out$Subject %in% subjects) %in% FALSE,]
  
  
  if(plot) {
    plot(x=out,subjects=subjectsarg,...)
  } else return(out)
}



#' @export
ctKalman <- ctPredict


#' Plots prediction output from ctPredict.
#'
#' @param x Output from \code{\link{ctPredict}}. In general it is easier to call
#' \code{\link{ctPredict}} directly with the \code{plot=TRUE} argument, which calls this function.
#' @param subjects which subjects to plot, as they appear in the Subject column of
#' \code{x}: the ids in the data, unless \code{ctPredict} read them as ctsem's numbering.
#' @param kalmanvec string vector of the elements of the output to plot: 'y', the
#' data, or 'y', 'eta', 'err' or 'errstd' followed by 'prior', 'upd' or 'smooth'. 'y' is
#' the observed variables and 'eta' the latent states; 'prior' is conditional on all
#' previous data, 'upd' on all data up to the current time point, and 'smooth' on all
#' data. 'err' is the data minus the estimate, and 'errstd' its standardised form, present
#' when the output was made with \code{standardisederrors=TRUE}. The default, 'y' and
#' 'yprior', plots the data against the one step ahead predictions.
#' @param errorvec vector of names indicating which kalmanvec elements to plot uncertainty bands for. 
#' 'auto' plots all possible.
#' @param elementNames if NA, all relevant object elements are included -- e.g. if yprior is in the kalmanvec
#' argument, all manifest variables are plotted, and likewise for latent states if etasmooth was specified.
#' Alternatively, a character vector specifying the manifest and latent names to plot explicitly can be specified.
#' @param plot If FALSE, the ggplot object is returned invisibly, so that it is
#' not drawn at the console.
#' @param errormultiply Numeric denoting the multiplication factor of the std deviation of errorvec objects. 
#' Defaults to 1.96, for 95\% intervals.
#' @param polygonsteps Number of steps to use for uncertainty band shading. 
#' @param polygonalpha Numeric for the opacity of the uncertainty region.
#' @param facets when multiple subjects are included in multivariate plots, the default is to facet plots 
#' by variable type. This can be set to NA for no facets, or "Subject" for facetting by subject.
#' @param ... not used.
#' @return A ggplot2 object. Side effect -- Generates plots.
#' @method plot ctKalmanDF
#' @export plot.ctKalmanDF
#' @export
#' @examples
#' ### Get output from ctPredict
#' x<-ctPredict(ctstantestfit,subjects=2,timestep=.01)
#' 
#' ### Plot with plot.ctKalmanDF
#' plot(x, subjects=2)
#' 
#' ###Single step procedure:
#' ctPredict(ctstantestfit,subjects=2,
#'   kalmanvec=c('y','yprior'),
#'   elementNames=c('Y1','Y2'), 
#'   plot=TRUE,timestep=.01)
plot.ctKalmanDF<-function(x, subjects=unique(x$Subject), kalmanvec=c('y','yprior'),
  errorvec='auto', errormultiply=1.96,plot=TRUE,elementNames=NA,
  polygonsteps=10,polygonalpha=.2,
  facets='Variable',
  ...){
  if(!'ctKalmanDF' %in% class(x)) stop('not a ctKalmanDF object')
  
  if(FALSE) Time <- Value <- Subject <- Row <- Variable <- Element <- NULL
  colnames(x)[colnames(x) %in% 'Row'] <- "Variable"
  colnames(x)[colnames(x) %in% 'value'] <- "Value"
  # A name that is not a series would select nothing and plot nothing.
  if(!all(kalmanvec %in% .ctKalmanSeries)) stop(call. = FALSE, 'kalmanvec takes ',
    paste0("'", .ctKalmanSeries, "'", collapse = ', '), '; not ',
    paste0("'", setdiff(kalmanvec, .ctKalmanSeries), "'", collapse = ', '))
  
  if(any(!is.na(elementNames))) x <- subset(x,Variable %in% elementNames)
  x <- subset(x,Subject %in% subjects)
  x<-subset(x,Element %in% kalmanvec)
  
  klines <- kalmanvec[grep('(prior)|(upd)|(smooth)',kalmanvec)]
  if(all(errorvec %in% 'auto')) errorvec <- klines
  errorvec <- errorvec[grep('(prior)|(upd)|(smooth)',errorvec)]
  colvec='Variable'
  # if(length(subjects) > 1){
  colvec=ifelse(facets %in% 'Subject','Variable','Subject')
  # }
  ltyvec <- setNames( rep(0,length(kalmanvec)),kalmanvec)
  ltyvec[kalmanvec %in% klines] = setNames(1:length(klines),klines)
  
  shapevec<-ltyvec
  shapevec[shapevec %in% 0] <- 1
  shapevec[shapevec>0] <- NA
  shapevec[ltyvec %in% 0] <- 19
  
  g <- ggplot(x,
    aes(x=Time,y=Value,colour=.data[[colvec]],linetype=Element,shape=Element)) +
    scale_linetype_manual(breaks=names(ltyvec),values=ltyvec)+
    guides(linetype='none',shape='none')+
    scale_shape_manual(breaks=names(shapevec),values=shapevec)
  
  if(length(unique(ltyvec[!is.na(ltyvec)]))<1) g<-g+guides(linetype='none')
  
  if(!is.na(facets[1]) && length(unique(subset(x,Element %in% kalmanvec)$Variable)) > 1){
    g <- g+ facet_wrap(facets,scales = 'free') 
  } 
  g <- g + ylab(ifelse(length(unique(x$Variable))==1, unique(x$Variable),'Variable'))
  
  polygonsteps <- polygonsteps + 1
  polysteps <- seq(errormultiply,0,-errormultiply/(polygonsteps+1))[c(-polygonsteps+1)]
  if(any(!is.na(errorvec))){
    for(si in polysteps){
      
      d2 <- subset(x,Element %in% errorvec)
      d2$sd <- d2$sd *si
      
      if(facets %in% 'Subject'){
        g<- g+ 
          geom_ribbon(data=d2,aes(ymin=(Value-sd),x=Time,
            ymax=(Value+sd),fill=(Variable)),
            alpha=ifelse(si== polysteps[1],.05,polygonalpha/polygonsteps),
            inherit.aes = FALSE,linetype=0)
        if(si== polysteps[1]) g <- g + 
            geom_line(data=d2,aes(y=(Value-sd),colour=Variable),linetype='dotted',alpha=.4) + 
            geom_line(data=d2,aes(y=(Value+sd),colour=Variable),linetype='dotted',alpha=.4)
      } else {
        g <- g+ 
          geom_ribbon(data=d2,aes(ymin=(Value-sd),x=Time,
            ymax=(Value+sd),fill=(Subject)),inherit.aes = FALSE,
            alpha=polygonalpha/polygonsteps,linetype=0)
        if(si== polysteps[1]) g <- g + 
            geom_line(data=d2,aes(y=(Value-sd),colour=Subject),linetype='dotted',alpha=.7) + 
            geom_line(data=d2,aes(y=(Value+sd),colour=Subject),linetype='dotted',alpha=.7)
      }
    } 
  }
  g <- g + 
    geom_line()+
    geom_point()+
    theme_minimal()+
    guides(fill='none')+
    theme(legend.position = 'bottom')
  
  if(plot) g else invisible(g)
}



# Rows must be in chronological order within each subject. All indicators at
# an occasion enter the filter together, including when some are missing.
.ctWithheldOccasions <- function(subject, observed, removeObs) {
  rows <- which(observed)
  if (isTRUE(removeObs) || !length(rows)) return(rows)
  if (!is.finite(removeObs) || removeObs != floor(removeObs))
    stop("removeObs must be a logical or a positive whole number.")
  kept <- lapply(split(rows, subject[rows], drop = TRUE), function(group) {
    group[seq(1, length(group), by = removeObs)]
  })
  setdiff(rows, unlist(kept, use.names = FALSE))
}
