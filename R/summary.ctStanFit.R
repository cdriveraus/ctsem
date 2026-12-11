priorchecker <- function(sf,pars=c('rawpopmeans','rawpopsdbase','tipredeffectparams')){
  e=ctExtract(sf)
  funcs <- c(base::mean,stats::sd)
  pars=unlist(lapply(pars,function(x) if(!is.null(dim(e[[x]]))) x))
  out=do.call(cbind,lapply(funcs, function(fn) do.call(c,
    lapply(pars, function(obji) apply(e[[obji]],2,fn,na.rm=TRUE)) )))
  rownames(out)=do.call(c,c(lapply(pars, function(obji) paste0(obji,'_',1:ncol(e[[obji]])))))
  out=data.frame(out,do.call(c,c(lapply(pars, function(obji) 1:ncol(e[[obji]])))))
  out=data.frame(out,do.call(c,c(lapply(pars, function(obji) rep(obji, ncol(e[[obji]]))))),stringsAsFactors = FALSE)
  colnames(out)=c('mean','sd', 'param', 'object')
  
  
  getparnamesfromraw <- function(priorcheck, sf){
    newnames=rownames(priorcheck)
    for(ni in 1:nrow(priorcheck)){
      if(priorcheck$object[ni] %in% 'rawpopmeans'){
        newnames[ni]=paste0('rawpop_',sf$setup$popsetup$parname[sf$setup$popsetup$param %in% priorcheck$param[ni]][1])
      }
      if(priorcheck$object[ni] %in% 'tipredeffectparams'){
        newnames[ni]=paste0('rawtipredeffect_',paste0(
          which(sf$standata$TIPREDEFFECTsetup == priorcheck$param[ni],arr.ind = TRUE),collapse='_'))
      }
    }
    return(newnames)
  }
  
  rownames(out) = getparnamesfromraw(priorcheck=out,sf=sf)
  return(out)
}

ctFitgetparnamesfromraw <- function(sf){
  names=list()
  ms <- sf$setup$matsetup
  names$popmeans <- unique(ms$parname[ms$when==0 & ms$param > 0 & ms$copyrow ==0])
  nvarying <- sum(.ctVaryingRows(sf$ctstanmodelbase, 'indvarying'))
  if(nvarying > 0){
    names$popsd <- paste0(ms$parname[ms$when==0 & ms$param > 0 & ms$copyrow == 0 & ms$indvarying > 0],'_SD')
  } 
  if(nvarying > 1){
    popcorrmat <- matrix(paste0(gsub('_SD','',rep(names$popsd,times=length(names$popsd))), '_', gsub('_SD','',rep(names$popsd,each=length(names$popsd))),'_corr'),ncol=length(names$popsd),nrow=length(names$popsd))
    names$popcorr <- as.vector(popcorrmat[lower.tri(popcorrmat)])
  } 
  
  if(sf$ctstanmodelbase$n.TIpred > 0){
    names$tipreds <- sapply(sf$standata$TIPREDEFFECTsetup[sf$standata$TIPREDEFFECTsetup!=0],function(x){
      index <- which(sf$standata$TIPREDEFFECTsetup == x,arr.ind = TRUE)
      paste0('rawtipredeffect_',paste0(
        names$popmeans[index[1]],'_',sf$ctstanmodelbase$TIpredNames[index[2]]))
    })
  }
  return(names)
  
}


priorcheckreport <- function(sf, meanlim = 2, sdlim= .2){
  p=priorchecker(sf)
  ps=sf$setup$popsetup
  p=p[abs(p$mean) > meanlim | p$sd > sdlim,]
  out<-p[,c('mean','sd')]
  return(out)
}



ctStanRawSamples<-function(fit){
  if(length(fit$stanfit$stanfit@sim)==0) {
    samples = fit$stanfit$rawposterior
  } else {
    samples = t(stan_unconstrainsamples(fit$stanfit$stanfit,fit$standata))
  }
  return(samples)
}



#' ctSummaryMatrices
#'
#' Summarise model-implied parameter matrices from a ctsem fit object.
#' \code{ctStanContinuousPars} is maintained as a backward-compatible alias.
#'
#'@param fit fit object from \code{\link{ctFit}}
#'@param calcfunc Function to apply over samples, must return a single value.
#'By default the median over all samples is returned using the \code{\link[stats]{quantile}} function,
#'but one might also be interested in the \code{\link[base]{mean}} or \code{\link[stats]{sd}}, for instance.
#'Each matrix element is summarised over its own draws, so a matrix of
#'medians is not a set of matrices from any one draw: compute a quantity from
#'several matrices with \code{\link{ctCalcPerDraw}}, which applies a function to
#'each draw's matrices.
#'@param calcfuncargs A list of additional parameters to pass to calcfunc. 
#'For instance, with the default of calcfunc = quantile, 
#'the probs argument is needed to ensure only a single value is returned.
#'@param timeinterval time interval for discrete time parameter matrix computation.
#'@param state The latent state at which state dependent matrix cells are
#'evaluated: \code{'T0MEANS'} (the default), \code{'mean'}, \code{'asymptotic'},
#'or a numeric state vector. The default is the population initial state, with
#'time dependent predictors at zero. For a model whose dynamics depend on the
#'state this can be far from the data, and \code{'mean'} (the mean smoothed
#'latent state) or \code{'asymptotic'} (the system's fixed point) is usually
#'more useful. The initial state and the fixed point are computed for each
#'draw. \code{'mean'} uses the estimate's mean state for every draw, so its
#'uncertainty is not included. Values other than the default need
#'\code{backend='julia'} and are an error for a stan fit. No effect for a
#'linear model.
#'@param ... arguments passed to the method for the fit's backend.
#'@examples
#'m <- ctSummaryMatrices(ctsemtestfit)
#'names(m)
#'m$DRIFT                          # median of the draws of the drift matrix
#'eigen(m$estimate$DRIFT)$values   # stable when every real part is negative
#'m$asymDIFFUSIONcor               # stationary correlation within a subject
#'@return A named list of matrices, each summarised over the posterior (or
#'approximate posterior) draws by \code{calcfunc}. These are the model's own
#'matrices (\code{DRIFT}, \code{DIFFUSION}, \code{LAMBDA}, ...), the
#'covariances computed from them (\code{DIFFUSIONcov}, \code{MANIFESTcov}, and
#'\code{T0cov}, the initial latent covariance over subjects, which is
#'\code{T0VAR} plus the population covariance of any individually varying
#'\code{T0MEANS}), the asymptotic \code{asymCINT} and \code{asymDIFFUSIONcov},
#'and \code{dtDRIFT} at \code{timeinterval}. Each covariance has a matching
#'correlation matrix, \code{DIFFUSIONcor}, \code{MANIFESTcor}, \code{T0cor} and
#'\code{asymDIFFUSIONcor}, computed for each draw before \code{calcfunc} is
#'applied. A variable with zero variance has \code{NA} correlations. These
#'matrices give the size of a covariance or correlation. The off-diagonal
#'parameters of \code{T0VAR}, \code{DIFFUSION} and \code{MANIFESTVAR} do not
#'(see \code{\link{summary.ctStanFit}}).
#'
#'On \code{backend='julia'} the list also holds the Jacobians of the drift and
#'of the measurement at the evaluation point, \code{JAx} (latent by latent) and
#'\code{Jy} (manifest by latent). These are the local effects of the model
#'linearised at \code{state}. They equal \code{DRIFT} and \code{LAMBDA} for a
#'linear model, and differ where a cell is nonlinear in the state: a
#'\code{DRIFT} cell \code{a + q*Y} in the column of process \code{Y}
#'contributes \code{a + 2*q*Y} to \code{JAx}. \code{dtDRIFT} is
#'\code{expm(JAx * timeinterval)} where there is a \code{JAx}, as in
#'\code{\link{ctDiscretePars}}, and \code{expm(DRIFT * timeinterval)} on stan.
#'For a model whose dynamics depend on the state this is accurate near a fixed
#'point or over a short interval. Elsewhere, compare with
#'\code{ctDiscretePars(method = 'simulate')}.
#'
#'Where parameters vary over subjects, the list also holds their population
#'covariance on the natural scale, \code{popcov}, and their raw-scale
#'correlations, \code{rawpopcorr}, named by parameter (with several grouping
#'levels, \code{popcov.<level>} and \code{rawpopcorr.<level>}).
#'\code{popcov} combines the sds \code{summary()} reports as \code{popsd} with
#'those correlations, so it is exact where a parameter's transform is affine,
#'as for intercepts and initial means.
#'
#'On an optimised fit, \code{estimate} holds the same matrices at the fit's
#'estimate, unrounded. For example \code{ctSummaryMatrices(fit)$estimate$DRIFT}
#'is the estimated drift matrix, and \code{ctSummaryMatrices(fit, state = s)$estimate$JAx} is the
#'model linearised at \code{s} at the estimate. On a julia fit whose draws come
#'from the normal approximation at its estimate, the median of an element that
#'depends on a single parameter is its value at the estimate, and the default
#'summary gives that value. A sampled fit has no \code{estimate}, and a
#'\code{backend='stan'} fit's has no \code{popcov}.
#'@aliases ctStanContinuousPars
#'@export
# `state` is part of the generic, not an extra the julia method happens to
# accept. It used to reach ctSummaryMatrices.ctStanFit() through `...` and be
# dropped there, so the same call reported the matrices at a caller-chosen state
# on julia and at T0MEANS on stan, with nothing said either way -- the worst
# available outcome for the one argument whose whole purpose is to say where a
# number came from. Declaring it here forces every method to answer for it.
ctSummaryMatrices <- function(fit,
  calcfunc=quantile, calcfuncargs=list(probs=0.5), timeinterval=1,
  state=NULL, ...) UseMethod("ctSummaryMatrices")

#' @export
ctSummaryMatrices.ctStanFit <- function(fit,
  calcfunc=quantile,calcfuncargs=list(probs=0.5),timeinterval=1, state=NULL, ...){

  if(!'ctStanFit' %in% class(fit)) stop(paste0('Not an object of class ctStanFit! Instead is ',paste0(class(fit),collapse=', ')))
  .ctContextRequireStateSupport(fit, state)

  # The collapse itself lives in .ctSummaryMatricesFromArrays (ctBackendSummary.R)
  # so that the stan and julia backends summarise identical pop_* arrays with
  # identical code rather than with two copies that can drift; the population
  # covariance and correlations likewise (.ctSummaryPopulationMatrices), named
  # by parameter as the julia method names them.
  ms <- ctMatsetupFreePars(fit$setup$matsetup)
  ms <- ms[ms$indvarying > 0, , drop = FALSE]
  popnames <- ms$parname[order(ms$indvarying)]
  at <- function(e, calcfunc, calcfuncargs) {
    for (name in c('popcov', 'rawpopcorr')) {
      if (length(dim(e[[name]])) == 3L && dim(e[[name]])[2L] == length(popnames))
        dimnames(e[[name]]) <- list(NULL, popnames, popnames)
    }
    c(.ctSummaryMatricesFromArrays(e,
      continuoustime = fit$ctstanmodel$continuoustime,
      latentNames = fit$ctstanmodel$latentNames,
      manifestNames = fit$ctstanmodel$manifestNames,
      TDpredNames = fit$ctstanmodel$TDpredNames,
      calcfunc = calcfunc, calcfuncargs = calcfuncargs, timeinterval = timeinterval,
      jacobians = TRUE),
      .ctSummaryPopulationMatrices(e, calcfunc, calcfuncargs))
  }
  out <- at(ctExtract(fit,cores=1), calcfunc, calcfuncargs)
  # The matrices at an optimised fit's estimate, unrounded, as the julia method
  # gives them (.ctFitEstimateArrays(), which leaves out popcov).
  estimate <- .ctFitEstimateArrays(fit)
  if (!is.null(estimate)) out$estimate <- at(estimate, mean, list())
  .ctContextMessage(fit, .ctContextPopLabel)
  .ctContextAttach(out, fit)
}

#' @export
ctStanContinuousPars <- ctSummaryMatrices




#' Extract an array of subject specific parameters from a fit
#'
#' Extract an array of subject specific parameters from a fit from
#' \code{\link{ctFit}}, on either backend.
#' \code{ctStanSubjectPars} is maintained as a backward-compatible alias.
#'
#' @param fit A fit from \code{\link{ctFit}}.
#' @param pointest if TRUE, returns only the individual parameters at the
#' fit's point: its estimate, or for a sampled fit the median of each raw
#' parameter's draws.
#' @param cores Number of cores to use. \code{backend='stan'} only, and an
#' error for a julia fit, which already holds the subject matrices.
#' @param nsamples Number of samples to calculate parameters for. Not used if pointest=TRUE.
#' @param level For a model with nested ids (\code{id = c('person', 'couple')}
#' in \code{\link{ctModel}}), the level to report. The default is the subject
#' level (the first id). A grouping level above it gives each group's own
#' parameter values, which are the population values shifted by that group's
#' random effects and those of the levels above it, without subject level
#' effects or TI predictor effects. Grouping levels need a
#' \code{backend='julia'} fit, and their draws follow \code{uncertainty} as
#' for subjects.
#' @param uncertainty For \code{backend='julia'} fits with \code{pointest=FALSE},
#' what the draws include. \code{'total'} (the default) pairs each draw of the
#' population parameters with a draw of each subject's random effects from
#' their posterior given that subject's data. The spread then includes both the
#' uncertainty of the population parameters and how well the subject's own
#' data determine its parameters. \code{'conditional'} keeps the population
#' parameters at the estimate and draws only the subject's effects.
#' \code{'population'} varies only the population parameters, with each
#' subject at its estimate, which understates a subject's uncertainty when its
#' own data are weak. A fit that sampled its random effects
#' (\code{optimize=FALSE}) only supports \code{'total'}.
#' @param linearise Logical. If TRUE (the default), each subject's values at a
#' draw are approximated by linearising them about the estimate. If FALSE, they
#' are recomputed at each draw, which is more accurate and slower. Only used
#' for \code{backend='julia'} fits with \code{intoverpop='laplace'} and
#' \code{pointest=FALSE}.
#'
#' @details This function returns the estimates of individual parameters, taking into account any
#' covariates and random effects, at every level of a nested model.
#'
#' A julia fit also stores, for every level with random effects, each group's
#' posterior for its effects on the raw parameter scale, in
#' \code{fit$randomeffects}: one entry per level, with each group's
#' \code{mean} deviation from the population value and its covariance packed
#' column by column (\code{cov}). The draws with \code{uncertainty='total'}
#' come from this posterior.
#'
#' @return an nsamples by nsubjects by nparams array, with the subjects (or
#' groups, for a grouping \code{level}) labelled by their ids in the data.
#' @aliases ctStanSubjectPars
#' @export
#'
#' @examples
#' # Each subject's values of the parameters that vary over subjects, at the
#' # fit's estimate. The array has one row for the estimate, a column for each
#' # subject (named by its id) and a slice for each parameter.
#' indpars <- ctSubjectPars(ctstantestfit)
#' dimnames(indpars)$param
#' indpars[1, 1:5, ]
#'
#' # The continuous time intercepts of the two processes, one point per
#' # subject.
#' plot(indpars[1, , 'cint1'], indpars[1, , 'cint2'],
#'   xlab = 'cint1', ylab = 'cint2')
#'
#' \donttest{
#' if (isTRUE(ctJuliaStatus()$available)) {
#' model <- ctModel(LAMBDA = diag(2),
#'   manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
#'   TDpredNames = 'TD1')
#' fit <- ctFit(ctsemtestdat, model, priors = TRUE)
#'
#' # Draws show how well each subject's values are known, with the draw in
#' # the first dimension. The standard deviation of the draws of mm_Y1 for
#' # the first five subjects:
#' draws <- ctSubjectPars(fit, pointest = FALSE, nsamples = 100)
#' print(apply(draws[, 1:5, 'mm_Y1'], 2, sd))
#'
#' # The default uncertainty = 'total' includes the uncertainty of the
#' # population parameters. 'conditional' holds them at the estimate, so the
#' # spread is smaller.
#' conditional <- ctSubjectPars(fit, pointest = FALSE, nsamples = 100,
#'   uncertainty = 'conditional')
#' print(apply(conditional[, 1:5, 'mm_Y1'], 2, sd))
#' }
#' }
ctSubjectPars <- function(fit,pointest=TRUE,cores=getOption("mc.cores", 2L),nsamples='all',level=NULL,
  uncertainty=NULL, linearise=TRUE){

  # `cores` is a stan-path argument: with pointest=FALSE it is handed to
  # ctExtract() to rebuild the subject matrices across R worker processes.
  # .ctBackendSubjectPars() has no such parameter -- it reads the arrays the
  # julia fit already carries -- so a `cores` given here reached nothing.
  # Refused rather than honoured: there is no per-sample work on this path to
  # split, so honouring it would mean accepting it and doing nothing, which is
  # what this refusal exists to stop. Before the conflated-cell warning below,
  # so a rejected call does not also emit a warning about a result it will not
  # produce.
  if(.ctFitIsJulia(fit) && !missing(cores)) stop(
    "ctSubjectPars(cores=) is only available for backend='stan' fits: it ",
    "splits ctExtract()'s subject-matrix reconstruction across R worker ",
    "processes, and a julia fit already carries those arrays. Drop it -- ",
    "ctFit(cores=) is where the julia engine takes a thread count.",
    call.=FALSE)
  if(!is.null(uncertainty)){
    if(!.ctFitIsJulia(fit)) stop("ctSubjectPars(uncertainty=) is for ",
      "backend='julia' fits. A stan fit's draws vary the population parameters, ",
      "and with intoverpop each subject's own uncertainty is ctKalman()'s ",
      "smoothed covariance of its individually varying states.", call.=FALSE)
    uncertainty <- match.arg(uncertainty, c('total', 'conditional', 'population'))
    if(isTRUE(pointest)) stop("uncertainty describes draws; use pointest=FALSE ",
      "with it.", call.=FALSE)
  }

  # A cell that reads a carrier state *is* that subject's parameter, and the
  # last row is the fully informed estimate of it -- nothing to warn about, and
  # nothing here evaluates it anywhere else. A cell that reads a carrier state
  # *and* something dynamic is the exception: its last-row value conflates the
  # individual difference with wherever that subject's trajectory ended.
  conflated <- .ctContextConflatedCells(fit)
  if(nrow(conflated)) warning(call.=FALSE, paste0(
    'Cells of ', paste0(unique(conflated$matrix),collapse=', '),
    ' reference both an individually varying parameter and the latent state or a ',
    'time dependent predictor. Their values here mix the individual difference ',
    'with the state at each subject\'s last observed row, and are not subject ',
    'parameters. Read them with ctSummaryMatrices() at an explicit evaluation ',
    'point instead.'))

  # A grouping level reports each group's own values; the subject level is
  # what the rest of this function computes.
  if(!is.null(level)){
    base <- .ctFitBaseModel(fit)
    levels <- c(base$subjectIDname, base$groupIDnames)
    if(length(level) != 1L || !level %in% levels) stop("level must be one of ",
      "this model's id levels: ", paste(levels, collapse=', '), call.=FALSE)
    if(!identical(level, levels[1L])){
      if(!.ctFitIsJulia(fit) || is.null(.ctBackendSpec(fit)$laplace)) stop(
        "ctSubjectPars(level=) for a grouping level needs a backend='julia' fit ",
        "with nested ids.", call.=FALSE)
      return(.ctBackendGroupPars(fit, level, pointest=pointest,
        nsamples=nsamples,
        uncertainty=if(is.null(uncertainty)) 'total' else uncertainty,
        linearise=linearise))
    }
  }

  # backend='julia' fits reach the same quantity by the same route -- the
  # subject matrices ctExtract() returns -- but reach the model metadata through
  # the spec rather than through matsetup; see R/ctBackendSummary.R.
  if(.ctFitIsJulia(fit)) return(.ctSubjectParsLabel(.ctBackendSubjectPars(fit,
    pointest=pointest, nsamples=nsamples,
    uncertainty=if(is.null(uncertainty)) 'total' else uncertainty,
    linearise=linearise), fit))

  if(!nsamples[1] %in% 'all') fit$stanfit$rawposterior <-
      fit$stanfit$rawposterior[sample(1:nrow(fit$stanfit$rawposterior),nsamples),,drop=FALSE]
  pnames <- getparnames(fit,subjvariationonly = TRUE)
  if(length(pnames)==0) stop('No individually varying parameters in model!')
  m <- fit$ctstanmodelbase$pars
  if(pointest) tfp <- fit$stanfit$transformedparsfull else {
    gc()
    tfp <- ctExtract(fit,subjectMatrices = TRUE,cores=cores,nsamples=nsamples)
  }
  p <- array(NA, dim=c(dim(tfp$pop_DRIFT)[1],fit$standata$nsubjects,length(pnames)))
  dimnames(p) <- list(iter=1:dim(p)[1],subject=1:dim(p)[2],param=1:dim(p)[3])
  co<-0
  for(i in 1:nrow(m)){
    if(!is.na(m$param[i]) & is.na(m$value[i]) & #if a free param, not complex and not already collected...
        !grepl('[',m$param[i],fixed=TRUE) & !m$param[i] %in% dimnames(p)[[3]]){
      if(m$param[i] %in% pnames){ #if ind differences
        co = co+1
        p[,,co] <- tfp[[paste0('subj_',m$matrix[i])]] [
          , ,m$row[i],m$col[i]]
        dimnames(p)[[3]][co] <- m$param[i]
      }
    }
  }
  p=p[,,order(dimnames(p)[[3]]),drop=FALSE]
  return(.ctSubjectParsLabel(p, fit))
}

# Subjects labelled by their ids in the data rather than by their position --
# which is all the second dimension said before, and which for a nested id
# such as '1005_1' names nothing a user can find.
.ctSubjectParsLabel <- function(p, fit) {
  ids <- try(as.character(.ctFitIdMap(fit)$original), silent = TRUE)
  if (inherits(ids, 'try-error') || length(ids) != dim(p)[2L]) return(p)
  dn <- dimnames(p)
  if (is.null(dn)) dn <- list(iter = NULL, subject = NULL, param = NULL)
  dn[[2L]] <- ids
  dimnames(p) <- dn
  p
}

#' @export
ctStanSubjectPars <- ctSubjectPars


getparnames <- function(fit,reonly=FALSE, subjvariationonly=FALSE, popstatesonly=FALSE){
  ms <- fit$setup$matsetup
  
  if(popstatesonly)  indices=ms$param > 0 & ms$copyrow <1 & ms$matrix==1 & ms$indvarying > 0 & ms$row > fit$standata$nlatent
  # The `parname` test is this caller's own: a bracketed name is a state or
  # tdpred reference rather than something to report as a parameter.
  if(!popstatesonly)  indices=.ctMatsetupFreeRows(ms, defining = TRUE) & !grepl('[',ms$parname,fixed=TRUE)
  if(subjvariationonly) indices = .ctMatsetupFreeRows(ms, defining = TRUE, varying = TRUE)
  pars <- data.frame(parnames = ms$parname[indices],  parindices = ms$param[indices])
  
  pars<-pars[!duplicated(pars$parnames),]
  pars<-pars[order(pars$parindices),]
  parnames <- pars[pars$parindices >0, 1]
  if(reonly)  parnames <- parnames[fit$standata$indvaryingindex]
  
  return(parnames)
}

#' Summarise a ctsem fit
#'
#' Summarise a fit from \code{\link{ctFit}}, on either backend: population
#' parameters with their uncertainty, random-effect spreads and correlations,
#' time independent predictor effects, the parameter matrices, and the log
#' likelihood and AIC.
#'
#' @param object fit object from \code{\link{ctFit}}, of class \code{ctStanFit}
#' or \code{ctJuliaFit}.
#' @param timeinterval positive numeric indicating time interval to use for discrete time parameter calculations
#' reported in summary.
#' @param digits Number of significant digits the \code{print} method shows.
#'   \code{NULL}, the default, shows \code{max(3, getOption("digits") - 3)}.
#'   The values returned are not rounded.
#' @param parmatrices if TRUE, also return additional parameter matrices -- can be slow to compute
#' for large models with many samples.
#' @param priorcheck Whether or not to use \code{priorchecking} to compare
#'   posterior mean and sd to prior mean and sd. \code{backend='stan'} only.
#'   \code{priorcheck = TRUE} is an error for a julia fit.
#' @param residualcov Whether or not to show standardised residual covariance. Takes a little longer to compute.
#' @param ... Additional arguments to pass to \code{priorcheckreport}, such as \code{meanlim}, or \code{sdlim}.
#' @return List containing summary items, with a \code{print} method for readable console and knitr output.
#'   The values are not rounded.
#'   The parameter tables and \code{parmatrices} give the mean, sd and
#'   quantiles of each quantity's draws. The \code{50\%} column, the median,
#'   is the point value. For an optimised fit whose draws come from the normal
#'   approximation at its estimate, the median of a quantity that depends on a
#'   single parameter is that quantity at the estimate, and \code{50\%} holds
#'   it. The matrices at the estimate are \code{ctSummaryMatrices(fit)$estimate}.
#'
#'   \code{popmeans} reports each free parameter. A \code{T0VAR},
#'   \code{DIFFUSION} or \code{MANIFESTVAR} parameter on the diagonal is a
#'   standard deviation. Off the diagonal it is a parameter that the model's
#'   \code{covmattransform} turns into correlations. Under the default
#'   \code{'z'} it is an entry of the logarithm of the correlation matrix. For
#'   two variables this is the correlation's Fisher z (\code{tanh()} of it is
#'   the correlation), and for more variables it does not correspond to any
#'   single correlation. The
#'   correlations are in \code{parmatrices}, as \code{T0cor},
#'   \code{DIFFUSIONcor}, \code{MANIFESTcor} and \code{asymDIFFUSIONcor} beside
#'   the covariances, each summarised over the draws' own correlations.
#'
#'   Under the default \code{'z'}, a covariance parameter fixed to 0 gives a
#'   covariance of exactly 0. An estimated parameter that is 0 or near 0 does not show that
#'   the covariance is 0 when there are three or more variables. To see
#'   whether a covariance or correlation is zero, or how large it is, read
#'   \code{T0cov}, \code{DIFFUSIONcov}, \code{MANIFESTcov},
#'   \code{asymDIFFUSIONcov} and the correlation matrices.
#' @examples
#' s <- summary(ctsemtestfit)
#'
#' # Printing shows every section, some with a note on how to read them.
#' s
#'
#' # The population means of the free parameters, and the standard deviations
#' # over subjects of those that vary, each with its uncertainty.
#' s$popmeans
#' s$popsd
#'
#' # The model matrices. dtDRIFT holds the autoregressive and cross-lagged
#' # effects over one unit of time (the timeinterval argument).
#' s$parmatrices[s$parmatrices$matrix %in% c('DRIFT', 'dtDRIFT'), ]
#'
#' s$loglik
#' s$aic
#' @method summary ctStanFit
#' @export

summary.ctStanFit<-function(object,timeinterval=1,digits=NULL,parmatrices=TRUE,priorcheck=TRUE,residualcov = TRUE,...){
  
  if(!'ctStanFit' %in% class(object)) stop('Not a ctStanFit object!')
  
  monitor <- function(dat,...){
    out <- rstan::monitor(dat,...)
    class(out) <- 'data.frame'
    return(out)
  }
  
  out=list()
  monvars <- c('mean','sd','2.5%','50%','97.5%')
  
  optimize=length(object$stanfit$stanfit@sim)==0
  
  if(!optimize){ 
    smr<-suppressWarnings(getMethod('summary','stanfit')(object$stanfit$stanfit))
    if('98%' %in% colnames(smr$summary)) colnames(smr$summary)[colnames(smr$summary)=='98%'] <- '97.5%'
  }
  
  
  e <- ctExtract(object) 
  
  if(residualcov){ #cov of residuals
    # Shared with the julia backend (.ctBackendResidCovStd in ctBackendSummary.R)
    # rather than recomputed here -- same algorithm, reached through the
    # backend-neutral accessors, and it also carries the conditioning note the
    # julia summary already reports.
    residCovStd <- .ctBackendResidCovStd(object)
    if(!is.null(residCovStd)){
      out$residCovStd <- residCovStd
      out$residCovStdConditioning <- attr(residCovStd, 'conditioning')
    }
  }
  
  ms=object$setup$matsetup
  parnames = getparnames(object)
  # parnames <- unique(parnames)
  parnamesiv <- getparnames(object,reonly = TRUE)
  
  #### generate covcor matrices of raw and transformed subject level params
  
  iter=dim(e$rawpopcov)[1]
  if(!is.null(iter)){ #then there is some individual variation so continue
    nindvarying=dim(e$rawpopcov)[2]
    
    if(nindvarying>1){
      
      #raw pop distribution params
      dimrawpopcorr <- dim(e$rawpopcorr)
      rawpopcorr= array(e$rawpopcorr,dim=c(dimrawpopcorr[1],1,dimrawpopcorr[2] * dimrawpopcorr[3]))
      rawpopcorrout <- suppressWarnings(monitor(rawpopcorr, warmup=0,print = FALSE)[lower.tri(diag(nindvarying)),c(monvars,'n_eff','Rhat'),drop=FALSE])
      if(optimize) rawpopcorrout <- rawpopcorrout[,-which(colnames(rawpopcorrout) %in% c('n_eff','Rhat')),drop=FALSE]
      
      rownames(rawpopcorrout) <- matrix(paste0('',parnamesiv,'__',rep(parnamesiv,each=length(parnamesiv))),
        length(parnamesiv),length(parnamesiv))[lower.tri(diag(nindvarying)),drop=FALSE]
      
      rawpopcorrout <- cbind(rawpopcorrout,rawpopcorrout[,'mean'] / rawpopcorrout[,'sd'])
      colnames(rawpopcorrout)[ncol(rawpopcorrout)] <- 'z'
      
      out$rawpopcorr = rawpopcorrout
      out$rawpopcorrNote = 'These reflect correlations between the raw / unconstrained parameters.'
    }
  }
  
  if(priorcheck && object$standata$priors) {
    priorcheckres <- priorcheckreport(object,...)
    if(nrow(priorcheckres) > 0){
      out$priorcheck=priorcheckres
      out$priorcheckNote='These posteriors exceeded arbitrary limits re normal(0,1) -- priors / transforms are likely somewhat informative (Not necessarily a problem).'
    }
  }
  
  if(object$ctstanmodel$n.TIpred > 0) {
    
    if(!optimize){
      rawtieffect <- rstan::extract(object$stanfit$stanfit,permuted=FALSE,pars='TIPREDEFFECT')
      tidiags <- suppressWarnings(monitor(rawtieffect,warmup=0,print = FALSE))
    }
    
    tieffect <- array(e$linearTIPREDEFFECT,dim=c(dim(e$linearTIPREDEFFECT)[1], 1, length(parnames) * dim(e$linearTIPREDEFFECT)[3]))
    tieffectnames <- paste0('tip_',rep(object$ctstanmodel$TIpredNames,each=length(parnames)),'_',parnames)
    dimnames(tieffect)<-list(c(),c(),tieffectnames)
    tipreds = suppressWarnings(monitor(tieffect,warmup = 0,print = FALSE)[,monvars,drop=FALSE])
    if(!optimize) tipreds <- cbind(tipreds,tidiags[,c('n_eff','Rhat'),drop=FALSE])
    tipreds <- tipreds[c(object$data$TIPREDEFFECTsetup)>0,,drop=FALSE]
    z = tipreds[,'mean'] / tipreds[,'sd'] 
    out$tipreds= cbind(tipreds,z)
    out$tipredsNote = 'Approximate (linearised) effects on the transformed parameters.'
  }
  
  
  
  if(parmatrices){
    # Five collapses of the draws already extracted, as the julia summary
    # does: the model's matrices only (ctSummaryMatrices() adds the population
    # and the estimate, which summary() reports in sections of their own), and
    # the context note is emitted once here as a summary section.
    collapse <- function(calcfunc, calcfuncargs) {
      .ctSummaryMatricesFromArrays(e,
        continuoustime = object$ctstanmodel$continuoustime,
        latentNames = object$ctstanmodel$latentNames,
        manifestNames = object$ctstanmodel$manifestNames,
        TDpredNames = object$ctstanmodel$TDpredNames,
        calcfunc = calcfunc, calcfuncargs = calcfuncargs, timeinterval = timeinterval)
    }
    Mean=collapse(mean, list())
    sd=collapse(stats::sd, list(na.rm=TRUE))
    `2.5%` = collapse(quantile, list(probs=.025))
    `50%` = collapse(quantile, list(probs=.5))
    `97.5%` = collapse(quantile, list(probs=.975))
    
    d <- data.frame(ctModelUnlist(Mean,matnames = names(Mean)))
    colnames(d)[colnames(d) %in% 'value'] <- 'Mean'
    lapply(c('sd','2.5%','50%','97.5%'),function(x){
      d[[x]] <<-ctModelUnlist(get(x),names(Mean))$value
      })
    d$param <- NULL
    rm(sd)
    d <- .ctSummaryParmatricesRows(d)

    out$parmatrices=d
    out$parmatNote <- .ctContextNote(.ctFitConditionalCells(object),
      .ctContextPopLabel, .ctContextRemedy(object))
  }
  
  
  
  if(!optimize){
    # browser()
    popsd=smr$summary[c(grep('^popsd',rownames(smr$summary),fixed=FALSE)),
      c('mean','sd','2.5%','50%','97.5%','n_eff','Rhat'),drop=FALSE] #[ object$data$indvaryingindex,,drop=FALSE]
    rownames(popsd)=parnames[ object$data$indvaryingindex]
    popmeans=smr$summary[c(grep('popmeans[', rownames(smr$summary),fixed=TRUE)),
      c('mean','sd','2.5%','50%','97.5%','n_eff','Rhat'),drop=FALSE]
    popmeans=popmeans[(nrow(popmeans)/2+1):nrow(popmeans),,drop=FALSE]
    rownames(popmeans) <- parnames
    
    loglik = data.frame(mean=mean(e$ll),sd=sd(e$ll), max=max(e$ll))
    logposterior=smr$summary[c(grep('lp',rownames(smr$summary))),
      c('mean','sd','2.5%','50%','97.5%','n_eff','Rhat'),drop=FALSE]
  }
  
  if(optimize){ #if optimized / importance sampled
    
    if(!is.null(iter)){ popsd <- suppressWarnings(monitor(array(
      e$popsd,dim=c(dim(e$popsd)[1],1,dim(e$popsd)[2])),warmup=0,print=FALSE))
    popsd=popsd[, monvars,drop=FALSE]
    rownames(popsd)=parnamesiv
    }
    popmeans=suppressWarnings(monitor(array(e$popmeans,dim=c(dim(e$popmeans)[1],1,dim(e$popmeans)[2])),warmup=0,print=FALSE))
    rownames(popmeans) = parnames #names(e)[grep('hmean_',names(e))]
    popmeans = popmeans[,monvars,drop=FALSE]
    
    loglik = object$stanfit$transformedparsfull$ll
    logposterior = object$stanfit$optimfit$value
    npars = length(object$stanfit$rawest)
    aic = 2* npars - 2*loglik
  }
  
  if(!is.null(iter)) out$popsd=popsd

  out$popmeans=popmeans
  
  free <- ctMatsetupFreePars(as.data.frame(object$setup$matsetup), defining = TRUE)
  allmats <- .ctMatricesList()$all
  freematrix <- names(allmats)[match(free$matrix, allmats)]
  offdiagonal <- freematrix %in% .ctCovSystemMatrices & free$row != free$col &
    free$parname %in% parnames
  out$popNote <- paste0('Population values on the transformed scale.',
    .ctCovParameterNote(free$parname[offdiagonal], freematrix[offdiagonal]))
  
  out$logposterior=logposterior
  if(optimize) {
    # Identical whenever there are no priors -- the print method (not this
    # builder) skips the duplicate row, so summary(fit)$loglik is always
    # present. See summaryCtStanFitLoglikDuplicatesPosterior() below.
    out$loglik=loglik
    out$npars = npars
    out$aic = aic
  }

  # `Number of samples` on an optimised fit meant the uncertainty draws, and
  # read as MCMC samples. Named for what it is.
  if(optimize) out$ndraws <- nrow(object$stanfit$samples)

  out <- lapply(out,function(x){
    if('matrix' %in% class(x)){
      x <- data.frame(x,check.names=FALSE)
    }
    x})

  attr(out,'digits') <- digits
  class(out) <- 'summary.ctStanFit'
  return(out)
}

# Each number to `digits` significant digits, as format() gives one number on
# its own, padded so that a column's decimal points line up. format() over a
# whole column gives every row the decimals its smallest value needs, so in
# the system matrices one value near zero gave every row eight decimals.
.ctFormatSignif <- function(x, digits) {
  out <- vapply(x, function(v) if (is.na(v) && !is.nan(v)) 'NA' else
    format(v, digits = digits), character(1), USE.NAMES = FALSE)
  if (!length(out)) return(out)
  # Split at the decimal point, or at the exponent of a number without one.
  point <- regexpr('.', out, fixed = TRUE)
  exponent <- regexpr('e', out, fixed = TRUE)
  at <- ifelse(point > 0L, point, ifelse(exponent > 0L, exponent, nchar(out) + 1L))
  left <- substr(out, 1L, at - 1L)
  right <- substr(out, at, nchar(out))
  paste0(format(left, justify = 'right'), format(right, justify = 'left'))
}

# Quantities read as differences in absolute units rather than relative to
# their size, printed to fixed decimals as lme4 prints them.
.ctSummaryObjectiveSections <- c('loglik', 'loglik_weighted', 'logposterior', 'aic')

summaryCtStanFitLabel <- function(x){
  labels <- c(
    residCovStd = 'Standardised residual covariance',
    residCovStdConditioning = 'Note',
    rawpopcorr = 'Random-effects correlations',
    rawpopcorrNote = 'Note',
    popsdNote = 'Note',
    priorcheck = 'Prior check',
    priorcheckNote = 'Note',
    tipreds = 'Time-independent predictor effects',
    tipredsNote = 'Note',
    smooths = 'Smooth time-independent predictor terms',
    smoothsNote = 'Note',
    parmatrices = 'System Matrices',
    popsd = 'Random-effects standard deviations',
    popmeans = 'Fixed-effects / Population means',
    thresholds = 'Ordinal thresholds',
    thresholdsNote = 'Note',
    popNote = 'Note',
    units = 'Units',
    loglik = 'Log likelihood',
    loglikNote = 'Note',
    weights = 'Sampling weights',
    loglik_weighted = 'Weighted log likelihood (maximised)',
    npars = 'Number of parameters',
    aic = 'AIC',
    logposterior = 'Log posterior',
    nsamples = 'Number of samples',
    ndraws = 'Uncertainty draws',
    backendNote = 'Note',
    # Not 'Note'. It is the first thing printed and it is the one line that says
    # whether the tables below it are a posterior at all, so it is labelled for
    # what it is rather than filed with the footnotes.
    sampleNote = 'Sampling',
    uncertaintyNote = 'Note',
    # The certification's verdict; the field name read as 'optimgap Note'.
    optimgapNote = 'Convergence',
    parmatNote = 'Note')
  if(x %in% names(labels)) return(unname(labels[x]))
  # A hierarchy names its levels, so a section can be `popsd.study`. The label
  # is the base label with the level in brackets, which keeps a multilevel
  # summary readable without a separate print method for it.
  if(grepl('.', x, fixed=TRUE)){
    base <- sub('\\..*$', '', x)
    level <- sub('^[^.]*\\.', '', x)
    if(base %in% names(labels)) return(paste0(unname(labels[base]), ' (', level, ')'))
  }
  gsub('([a-z])([A-Z])', '\\1 \\2', x)
}

printSummaryCtStanFitValue <- function(x,width,row.names,digits,...){
  if(is.character(x) && is.null(dim(x))){
    wrapped <- unlist(strwrap(x,width=width),use.names=FALSE)
    if(length(wrapped)) cat(paste(wrapped,collapse='\n'),'\n',sep='')
    return(invisible(x))
  }

  if(is.data.frame(x)){
    shown <- x
    for(col in seq_along(shown)){
      if(is.numeric(shown[[col]])) shown[[col]] <- .ctFormatSignif(shown[[col]], digits)
    }
    print(shown,row.names=row.names,right=TRUE,...)
    return(invisible(x))
  }
  
  print(x,...)
  invisible(x)
}

summaryCtStanFitIsScalar <- function(x){
  is.atomic(x) && length(x)==1
}

summaryCtStanFitIsNote <- function(section){
  grepl('Note$',section)
}

printSummaryCtStanFitScalar <- function(label,x,width,objective=FALSE){
  prefix <- paste0(label,': ')
  if(is.character(x)){
    wrapped <- unlist(strwrap(x,width=width,initial=prefix,exdent=nchar(prefix)),use.names=FALSE)
    if(length(wrapped)) cat(paste(wrapped,collapse='\n'),'\n',sep='')
    return(invisible(x))
  }

  shown <- if(objective && is.numeric(x) && is.finite(x)) formatC(as.vector(x), format='f', digits=3) else
    format(as.vector(x),trim=TRUE)
  cat(prefix,shown,'\n',sep='')
  invisible(x)
}

# Log likelihood and log posterior are identical whenever there are no
# priors -- true of essentially every optimised fit with default arguments,
# since ctFit()'s priors='auto' is FALSE when optimising. Printing one number
# twice under two names
# invites the reader to look for a difference that is not there, so the
# print method skips the row; the value itself is always returned by
# summary(). Shared by both summary.ctStanFit() and .ctBackendSummary(),
# which produce objects of the same print class.
summaryCtStanFitLoglikDuplicatesPosterior <- function(x){
  !is.null(x$loglik) && !is.null(x$logposterior) &&
    isTRUE(all.equal(as.numeric(x$loglik), as.numeric(x$logposterior)))
}

#' Print ctStanFit summaries
#'
#' @param x Object returned by \code{\link{summary.ctStanFit}}.
#' @param width Console width to use for wrapping note text and formatting tables.
#' @param sections Optional character vector of summary sections to print.
#' @param row.names Logical. Print row names for data frame sections?
#' @param digits Number of significant digits for each number in the tables.
#'   \code{NULL} uses the \code{digits} given to \code{summary()}, or else
#'   \code{max(3, getOption("digits") - 3)}. Log likelihoods, log posteriors
#'   and AIC are printed to 3 decimal places.
#' @param ... Additional arguments passed to \code{\link{print}} for individual sections.
#' @return Invisibly returns \code{x}.
#' @examples
#' s <- summary(ctsemtestfit)
#'
#' # The section names are the names of the summary list.
#' names(s)
#'
#' # Print only the population means and the log likelihood.
#' print(s, sections = c('popmeans', 'loglik'))
#' @method print summary.ctStanFit
#' @export
print.summary.ctStanFit <- function(x,width=getOption('width'),sections=names(x),row.names=TRUE,digits=NULL,...){
  defaultsections <- missing(sections)
  if(is.null(digits)) digits <- attr(x,'digits')
  if(is.null(digits)) digits <- max(3L, getOption('digits') - 3L)
  width <- suppressWarnings(as.integer(width)[1])
  if(is.na(width)) width <- getOption('width')
  width <- max(20,width)
  oldwidth <- getOption('width')
  options(width=width)
  on.exit(options(width=oldwidth),add=TRUE)
  
  sections <- intersect(sections,names(x))
  # `randomEffects` is the machine-readable payload behind the
  # `popsd.<level>` and `rawpopcorr.<level>` tables -- one entry per level,
  # each holding the raw draws. Reachable as `summary(fit)$randomEffects`, but
  # printing it means thousands of rows of draws ahead of the tables that
  # summarise them, so it is skipped unless asked for by name.
  if(defaultsections) sections <- setdiff(sections,'randomEffects')
  loglikDuplicatesPosterior <- summaryCtStanFitLoglikDuplicatesPosterior(x)
  for(section in sections){
    if(identical(section,'loglik') && loglikDuplicatesPosterior) next
    label <- summaryCtStanFitLabel(section)
    if(summaryCtStanFitIsScalar(x[[section]])){
      if(summaryCtStanFitIsNote(section)) cat('\n')
      printSummaryCtStanFitScalar(label,x[[section]],width=width,
        objective=section %in% .ctSummaryObjectiveSections)
      if(summaryCtStanFitIsNote(section)) {
        cat(paste(rep('-',min(width,72)),collapse=''),'\n',sep='')
      }
      next
    }
    cat('\n',label,'\n',paste(rep('-',nchar(label)),collapse=''),'\n',sep='')
    printSummaryCtStanFitValue(x[[section]],width=width,row.names=row.names,digits=digits,...)
  }
  invisible(x)
}
