ctModeltoNumeric <- function(ctmodelobj){
  ###read in model
  #set any matrices to numeric elements
  #
  # Free parameters need *a* value before anything can be simulated. Zero,
  # matching ctsem's behaviour before commit 437bfbc0, except for the
  # diagonals `.ctGenerateDefaults()` names there.
  #
  # `.ctGenerateDefaults()` holds the per-matrix choices. They are defaults for
  # *simulation*, not estimates: the point is that generation does not error,
  # and anything a user cares about they should set. The julia generator does
  # not use them; it puts free parameters at their prior centre.
  defaults <- .ctGenerateDefaults(continuoustime =
    if(!is.null(ctmodelobj$continuoustime)) ctmodelobj$continuoustime else TRUE)
  filled <- character()
  sapply(names(ctmodelobj), function(x){
    if(is.matrix(ctmodelobj[[x]])){
      m <- ctmodelobj[[x]]
      free <- suppressWarnings(is.na(as.numeric(m)))
      dim(free) <- dim(m)
      if(any(free)){
        spec <- defaults[[x]]
        idx <- which(free, arr.ind=TRUE)
        for(k in seq_len(nrow(idx))){
          i <- idx[k,1]; j <- idx[k,2]
          value <- if(is.null(spec)) 0 else
            if(i == j) spec$diagonal else spec$offdiagonal
          m[i,j] <- value
          # Every filled cell is named, including the ones filled with zero.
          # Reporting only the non-zero ones made the common case silent: a
          # model leaving only MANIFESTVAR or T0MEANS free said nothing at all,
          # so a script -- or a test under a set.seed() -- generated from
          # values it never stated and had no way to notice when those values
          # changed underneath it. That is how test-binary-binary-mix.R came to
          # characterise a dataset that no longer existed.
          filled <<- c(filled, sprintf('%s[%d,%d]=%s', x, i, j, format(value)))
        }
      }
      ctmodelobj[[x]] <<- matrix(as.numeric(m),nrow=nrow(m), ncol=ncol(m))
    }
  })
  if(length(filled)) message(length(filled),
    ' free parameters were given generating values: ',
    paste(utils::head(filled, 8), collapse=', '),
    if(length(filled) > 8) ', ...' else '',
    '. Set them in the model if they matter.')
  
  return(ctmodelobj)
}

# The prior predictive itself. `ctGenerate(fromPriors = TRUE)` is the way in;
# `ctGenerateFromPriors()` below is the deprecated former entry point, kept
# because it is on CRAN, and `ctPlotPosterior()` reaches here directly for
# `parsonly`, which generating data does not expose.
.ctGenerateFromPriors <- function(cts,datastruct=NA,
  fullposterior=TRUE, nsamples=200, parsonly=FALSE,cores=getOption("mc.cores", 2L),
  backend=c('auto','julia','stan'),
  n.subjects=20, Tpoints=NULL, dtmean=1){

  backend <- match.arg(backend)

  # A fit is unwrapped to the two things this needs -- the model it was built
  # from, and the design to generate over. The model is the one the user passed
  # to ctFit(), which `.ctFitBaseModel()` returns for either backend. What
  # `.ctFitModelObject()` returns, and every other backend-agnostic caller
  # wants, is that model after .ctModelIntOverPop() has augmented it. Handing
  # the augmented one back to ctFit() below augments it a second time --
  # measured on ctstantestfit, 28 parameter rows against 82 -- and renumbers
  # the raw vector the prior indices refer to. A julia fit made before fits
  # carried their model has only the augmented form, so it is refused, with
  # the way past it.
  if(inherits(cts, c('ctStanFit', 'ctJuliaFit'))){
    fit <- cts
    cts <- .ctFitBaseModel(fit)
    if(is.null(cts)) stop(
      'This fit does not carry the model it was built from -- julia fits made ',
      'before fits kept it do not -- and the augmented form it runs cannot be ',
      'prepared again. Pass the model instead: ctGenerateFromPriors(mymodel), ',
      'adding datastruct if you want the design this fit used rather than a ',
      "default one. backend='julia' is about which engine generates the data ",
      'and is available either way.', call.=FALSE)
    datastruct <- .ctFitLongData(fit)
    .ctPriorScopeWarning(fit)
  }

  # A model on its own is enough to ask what its prior implies. `datastruct`
  # says which subjects and times to generate for; a fit brought one, and
  # without either there is a balanced design to fall back on -- otherwise a
  # model that has never been fitted to anything, which is exactly the case a
  # prior predictive is for, could not be asked the question.
  if(!is.data.frame(datastruct) && !is.matrix(datastruct) &&
      length(datastruct) == 1 && is.na(datastruct)){
    tp <- if(!is.null(Tpoints) && !is.na(Tpoints[1])) as.integer(Tpoints[1]) else
      if(!is.null(cts$Tpoints) && !is.na(cts$Tpoints[1])) as.integer(cts$Tpoints[1]) else
        stop('No datastruct was given and the model carries no Tpoints, so ',
          'there is no design to generate over. Pass Tpoints (with n.subjects ',
          'and dtmean if the defaults do not suit), or a datastruct naming the ',
          'subjects, times and missingness you want.', call.=FALSE)
    datastruct <- data.frame(
      rep(seq_len(n.subjects), each = tp),
      rep(seq(0, by = dtmean, length.out = tp), times = n.subjects))
    names(datastruct) <- c(cts$subjectIDname, cts$timeName)
    # Zero rather than absent: a predictor column the model declares has to be
    # there, and zero is the value that asks it for nothing.
    for(predname in c(cts$TDpredNames, cts$TIpredNames)) datastruct[[predname]] <- 0
  }

  # -99, not NA. The placeholder says "generate a value for this row"; NA says
  # the row is missing, and a missing row is one the generator steps over.
  datastruct[,cts$manifestNames] <- -99

  cts$TIpredAuto <- 0L

  # `parsonly` asks about parameters and generates nothing, so there is no
  # generator to choose; the prior draws are the same object either way. It
  # takes the stan preparation because the constrained draws it returns are
  # stan shaped -- ctPlotPosterior() reads `$stanfit$transformedpars`.
  if(backend == 'auto') backend <-
    if(isTRUE(tryCatch(ctJuliaStatus()$available, error=function(e) FALSE)))
      'julia' else 'stan'
  if(parsonly) backend <- 'stan'

  # Prepared, not fitted.
  #
  # This used to fit the model to a one-row-per-subject dataset with every
  # manifest set to NA, so that the "posterior" it optimised would be the
  # prior, and then draw from the hessian covariance at the mode. That was a
  # way to get a stan model instance to draw through, not a statement about
  # the prior, and it cost an optimisation and a hessian to arrive at an
  # answer that is written down in the model: ctsem's raw priors are
  # independent normals, so the draws are one rnorm() each. It also went
  # wrong in the ways an unnecessary optimisation does -- an empty dataset
  # with priors off is a completely flat objective, and the optimiser wanders.
  #
  # `fit=FALSE` gives the same prepared data and model this needs, over the
  # real row and missingness structure rather than a dummy one, without
  # running anything.
  args <- cts$args
  args$model <- cts
  args$ctstanmodel <- NULL
  args$datalong <- datastruct
  args$fit <- FALSE
  args$priors <- TRUE
  args$optimize <- TRUE
  args$sample <- FALSE
  args$intoverstates <- TRUE
  args$intoverpop <- TRUE
  # `poprank` exists because the augmented *filter* cannot identify part of the
  # population covariance. Generating is the other direction -- the covariance
  # is being specified, not recovered -- so restricting its rank here would only
  # stop a user generating data with a full-rank one.
  #
  # Load-bearing since julia gained random-effect generation: without it, every
  # model with an indvarying DIFFUSION or MANIFESTVAR cell would generate from a
  # rank-restricted population covariance, and seed-for-seed output would have
  # moved for a reason that has nothing to do with generating.
  args$poprank <- NA
  args$cores <- cores
  args$backend <- backend

  prepared <- do.call(ctFit, args)

  # With nothing free there is no prior to draw from; each backend otherwise
  # failed further in, julia saying to use stan and stan with a raw exception.
  nfree <- if(backend == 'julia') .ctBackendNpar(.ctBackendSpec(prepared)) else
    as.integer(prepared$standata$nparams)
  if(!length(nfree) || nfree < 1L) stop(
    'This model has no free parameters, so there is no prior to draw from. ',
    'ctGenerate(model) generates from the values it fixes.', call.=FALSE)

  if(backend == 'julia'){
    spec <- .ctBackendSpec(prepared)
    if(is.null(spec$priors) || !length(spec$priors$index)) stop(
      'The prepared model carries no prior specification, so there is nothing ',
      "to draw from. Use backend='stan'.", call.=FALSE)
    # The spec accounts for every free parameter or refuses to be built, so its
    # index is exactly seq_len(npar).
    npar <- length(spec$priors$index)
    draws <- .ctPriorRawDraws(prepared$standata, npar, nsamples)
    prepared$estimate <- list(raw = rep(0, npar), rawposterior = draws)
    message('Generating ', nsamples, ' datasets from the prior, backend julia.')
    ppf <- .ctBackendGenerateFromFit(prepared, nsamples=nsamples,
      fullposterior=fullposterior, cores=cores)
    return(list(Y = ppf$generated$Y, llrow = ppf$generated$llrow))
  }

  # stan. `sm` follows ctFit()'s own rule: the built-in model unless this
  # model's text differs from it, in which case there is nothing compiled to
  # reuse.
  standata <- prepared$standata
  if(isTRUE(prepared$setup$recompile)){
    message('Compiling model -- usually ~ 1 min.')
    sm <- rstan::stan_model(model_code = prepared$stanmodeltext)
  } else sm <- stanmodels$ctsm

  npar <- rstan::get_num_upars(stan_reinitsf(sm, standata))
  draws <- .ctPriorRawDraws(standata, npar, nsamples)

  prepared$stanmodel <- sm
  prepared$stanfit <- list(rawest = rep(0, npar), rawposterior = draws)
  class(prepared) <- c('ctStanFit','ctFit')

  if(parsonly){
    # dokalman=FALSE matches what the fitted route computed here: it took
    # `dokalman` from `savescores`, which is off for this data.
    prepared$stanfit$transformedpars <- suppressMessages(stan_constrainsamples(
      sm = sm, standata = standata, samples = draws, cores = cores,
      savescores = FALSE, savesubjectmatrices = FALSE, dokalman = FALSE))
    return(prepared)
  }

  ppf <- ctGenerateFromFit(fit = prepared, nsamples = nsamples,
    fullposterior = fullposterior, cores = cores)

  # Named by ctGenerateFromFit() and by .ctBackendGenerateFromFit() alike, and
  # named correctly: dim 1 is the sample. This used to relabel dim 1
  # `datapoints` and dim 2 `samples`, which is the wrong way round and
  # contradicted the @return text directly above.
  list(Y = ppf$generated$Y, llrow = ppf$generated$llrow)
}

# Says so when the fit had less than the full prior the draws come from.
#
# The draws always use every parameter's prior -- `.ctGenerateFromPriors()`
# prepares with `priors = TRUE` whatever the fit used -- because that is what a
# prior predictive is. A fit made with less used to be refused. That belonged to
# the route this replaced, which fitted the model to an empty dataset and so had
# nothing to optimise without a prior; drawing directly has no such need.
#
# `priorscope` says which prior the fit had. `$args$input$priors` alone cannot,
# because ctFit() reduces 'randomCorr' to TRUE before it is captured; `$args$resolved$priors` records the scope itself, but only since
# 2026-10-05. A fit made before `priorscope` was recorded has only the logical:
# under `$args$resolved`; in `$args` itself for a fit saved by 3.11.1; or,
# failing both, in the prepared data (`.ctFitPriorScope()`).
.ctPriorScopeWarning <- function(fit){
  scope <- .ctFitPriorScope(fit)
  if(!scope %in% 'all') warning('This fit was specified with ',
    if(scope %in% 'randomCorr') paste0("priors='randomCorr', a prior on the ",
      'random-effect correlations only') else 'priors=FALSE',
    '; these datasets draw every parameter from the prior the model specifies.',
    call.=FALSE)
  invisible(scope)
}

# Which prior a fit had: 'all', 'none' or 'randomCorr', read from what a fit
# of any age records (see `.ctPriorScopeWarning()`).
.ctFitPriorScope <- function(fit){
  scope <- fit$args$input$priorscope
  if(!is.null(scope)) return(scope)
  priors <- fit$args$resolved$priors
  if(is.null(priors)) priors <- fit$args$priors
  if(is.null(priors) && !is.null(fit$standata$priors))
    priors <- as.logical(fit$standata$priors)
  if(identical(priors, 'randomCorr')) 'randomCorr' else
    if(is.null(priors) || isTRUE(as.logical(priors))) 'all' else 'none'
}

# ctsem's prior over the raw parameters, sampled directly.
#
# `.ctBackendPriorSpec()` reads the index and scale of each raw parameter's
# prior out of the prepared data. It is the same spec the julia engine is
# handed and the same layout the generated stan model uses, and every family in
# it is normal: the density the engines evaluate is
# `weight * sum(dnorm(value / scale, log = TRUE))`, which as a distribution over
# `value` is `normal(0, scale / sqrt(weight))`. `weight` is
# `priormod / nsubsets`, and is 1 for anything but a subsetted fit.
#
# The spec accounts for every free parameter or refuses to be built, so there
# is no unnamed remainder; the zero-filled matrix is there to make that
# assumption visible rather than to be relied on.
.ctPriorRawDraws <- function(standata, npar, nsamples,
  spec = .ctBackendPriorSpec(standata, npar)){
  .ctPriorRejectUnsamplable(standata)
  sdvec <- spec$scale / sqrt(spec$weight)
  draws <- matrix(0, nrow = nsamples, ncol = npar)
  draws[, spec$index] <- stats::rnorm(nsamples * length(spec$index)) *
    rep(sdvec, each = nsamples)
  # A reduced-rank level's loadings from their density (`.ctLoadingJacobian()`).
  levels <- vapply(spec$loadblocks, function(b) as.integer(b$level), integer(1))
  for (l in unique(levels)) {
    blocks <- spec$loadblocks[levels == l]
    span <- integer(max(unlist(lapply(blocks, `[[`, "rows"))))
    for (b in blocks) span[b$rows] <- span[b$rows] + ncol(b$index)
    sd <- sdvec[match(blocks[[1L]]$index[1L, 1L], spec$index)]
    radius <- vapply(span, function(d) if (d) .ctLoadingRadius(nsamples, d, sd) else
      numeric(nsamples), numeric(nsamples))
    dim(radius) <- c(nsamples, length(span))
    for (t in seq_len(nsamples)) {
      L <- .ctLoadingDraw(blocks, radius[t, ])
      draws[t, L$index] <- L$value
    }
  }
  draws
}

# The prior families this cannot draw from, refused where the caller can act.
#
# `.ctBackendRejectLaplacePriors()` refuses the same models but advises
# `backend='stan'`, which is wrong here: the obstacle is the density, not the
# engine, and no backend samples it.
#
# Worth saying plainly what changed, because it reads like a lost capability
# and is not one. The fit-to-empty-data route this replaced did not sample
# these either -- it optimised to the mode and drew from the hessian covariance
# there, so a laplaceprior parameter's "prior" draws came back gaussian
# whatever laplaceprior said, and nothing reported it.
.ctPriorRejectUnsamplable <- function(standata){
  laplaceprior <- as.integer(standata$laplaceprior)
  if((length(laplaceprior) && any(laplaceprior == 1L)) ||
      isTRUE(as.integer(standata$laplacetipreds)[1L] == 1L)) stop(
    'ctGenerateFromPriors() draws from the prior directly, and the smoothed ',
    'double exponential ctsem uses for laplaceprior parameters is not a ',
    'density it can draw from. No backend changes that -- the obstacle is the ',
    'prior rather than the engine. The route this replaced did not sample them ',
    'either: it drew from a gaussian approximation, so those draws were normal ',
    'whatever laplaceprior said. Drop laplaceprior for the affected matrices ',
    'to generate from priors.', call.=FALSE)
  invisible(TRUE)
}

#' Generate data from a model's priors (deprecated)
#'
#' Deprecated. Use \code{\link{ctGenerate}(fromPriors = TRUE)}, which does the
#' same. \code{ctStanGenerate} is an alias and is also deprecated.
#'
#' @param cts A model from \code{\link{ctModel}} or
#' \code{\link{ctModelConvertOMX}}, or a fit from either backend, which
#' supplies its model and design.
#' @param datastruct Long format data structure as used by ctsem, giving the
#' subjects, times and missing observations to generate. Ignored when
#' \code{cts} is a fit, which uses its own data. If NA and \code{cts} is a
#' model, a balanced design of \code{n.subjects} subjects observed at
#' \code{Tpoints} occasions \code{dtmean} apart is used.
#' @param n.subjects,Tpoints,dtmean The design used when \code{cts} is a model
#' and no \code{datastruct} is given. \code{Tpoints} defaults to the model's
#' own when it has one. The default \code{n.subjects} is smaller than
#' \code{\link{ctGenerate}}'s because \code{nsamples} datasets are returned.
#' @param is Deprecated and ignored, with a warning if set.
#' @param fullposterior Generate from the full prior, or from its mode (the raw
#' origin)?
#' @param nsamples How many samples to generate?
#' @param parsonly If TRUE, only return samples of raw parameters, don't generate data.
#' @param cores Number of cpu cores to use.
#' @param backend Which engine generates data from each parameter draw:
#' \code{'auto'} (the default) uses \code{'julia'} when a julia session is
#' available and \code{'stan'} otherwise, or \code{'julia'} or \code{'stan'}.
#' The parameter draws come from the model's prior and are the same either
#' way. Not used with \code{parsonly=TRUE}.
#'
#' @return List containing Y, an array of nsamples by data rows by manifest
#' variables, and llrow, an array of nsamples by data rows log likelihoods.
#' With \code{parsonly=TRUE}, the prepared model with the prior draws in
#' \code{$stanfit$rawposterior} and \code{$stanfit$transformedpars}.
#' @aliases ctStanGenerate
#' @export
#'
#' @examples
#' \donttest{
#' #generate and plot samples from prior predictive
#' priorpred <- ctGenerateFromPriors(cts = ctstantestfit,cores=2,nsamples = 50)
#' # backend = 'auto' generates with julia where it is available. Julia keeps
#' # running between calls, holding what it has compiled; this ends it.
#' if (isTRUE(ctJuliaStatus()$available)) ctJuliaKill("session")
#'}
ctGenerateFromPriors <- function(cts,datastruct=NA, is=FALSE,
  fullposterior=TRUE, nsamples=200, parsonly=FALSE,cores=getOption("mc.cores", 2L),
  backend=c('auto','julia','stan'),
  n.subjects=20, Tpoints=NULL, dtmean=1){

  .Deprecated(msg = paste0(
    'ctGenerateFromPriors() is deprecated. Use ctGenerate(model, ',
    'fromPriors = TRUE) instead -- same computation, reached through the ',
    'function that generates data from a ctsem model generally.'))

  # `is` selected stan's optimize-then-importance-sample route, back when
  # ctFit() had an `optimcontrol$is` to select it with. It is not rewired,
  # because nothing here approximates anything for it to correct. Named
  # separately from the deprecation above, since it is a different mistake.
  if(!identical(is, FALSE)) .Deprecated(msg = paste0(
    'The `is` argument is deprecated and ignored. Importance sampling ',
    'corrects a gaussian approximation to a posterior; this draws from the ',
    'prior directly, so there is no approximation to correct.'))

  .ctGenerateFromPriors(cts=cts, datastruct=datastruct,
    fullposterior=fullposterior, nsamples=nsamples, parsonly=parsonly,
    cores=cores, backend=backend, n.subjects=n.subjects, Tpoints=Tpoints,
    dtmean=dtmean)
}

#' @export
ctStanGenerate <- ctGenerateFromPriors



#' ctGenerate
#' 
#' This function generates data according to the specified ctsem model object. 
#' 
#' @param ctmodelobj ctsem model object from \code{\link{ctModel}}.
#' @param n Number of subjects to output. For a model with grouping levels
#' above the subject (\code{ctModel(id = c('subject', 'study'))}), one count
#' per level in the same order, innermost first. For example \code{c(100, 10)}
#' gives 100 subjects split evenly over 10 studies. A level not given has one
#' group.
#' @param n.subjects Deprecated; use \code{n}.
#' @param burnin Number of initial time points to discard (to simulate stationary data)
#' @param dtmean Positive numeric. Median time interval (delta T) to use.
#' Intervals are drawn as \code{exp(rnorm(n, log(dtmean), logdtsd))}, so the
#' mean interval is \code{dtmean * exp(logdtsd^2/2)}, which is longer than
#' \code{dtmean} when \code{logdtsd} is not zero.
#' @param logdtsd Numeric. Standard deviation of the log time interval. Zero
#' gives an equal-interval design.
#' @param dtmat Either NA, or numeric matrix of n rows and Tpoints-1 columns,
#' containing positive numeric values for all time intervals between measurements.
#' If not NA, dtmean and logdtsd are ignored.
#' @param Tpoints Optional number of time points to generate. If supplied, this overrides
#' any \code{Tpoints} stored in \code{ctmodelobj}. If not supplied, \code{ctGenerate}
#' uses \code{ctmodelobj$Tpoints} when available.
#' @param wide Logical. Output in wide format, with time intervals as from
#' \code{\link{ctIntervalise}}?
#' @param backend Which generator to use: \code{'julia'}, \code{'r'}, or
#' \code{'auto'} (the default), which is \code{'julia'} for
#' \code{ctModel(type='ct')} and \code{'dt'} models and \code{'r'} for
#' \code{ctModel(type='omx')} models. If Julia is not available, \code{'auto'}
#' uses \code{'r'} and gives a warning, or an error if the model or an argument
#' needs \code{'julia'}.
#'
#' \code{'julia'} generates from the model as \code{\link{ctFit}} reads it.
#' Each subject's parameters are drawn from the population at every level, the
#' latent trajectory is simulated from the process, and each observation is
#' drawn from its measurement model. Nonlinear dynamics, random effects on any
#' parameter, and binary, ordinal and count indicators are all supported.
#'
#' \code{'r'} is the generator of ctsem 3. It simulates a linear Gaussian
#' system at the values the model states, with individual differences only
#' through \code{TRAITVAR} and \code{MANIFESTTRAITVAR}, fills free parameters
#' with fixed defaults, and reads covariance matrices as Cholesky factors. It
#' does not support nonlinear models or non-Gaussian indicators, and reports
#' which random effects or TI predictor effects of the model it leaves out.
#' @param values For \code{backend='julia'}, the population values to
#' generate from, named and scaled as \code{summary()} reports them. A named
#' numeric vector gives free parameters' values on their natural scale, e.g.
#' \code{c(mm = 2, drift = -0.3)}. A list gives \code{summary()}'s sections:
#' \code{popmeans} (as above), \code{popsd} (random effect sds on the natural
#' scale, named by parameter), \code{rawpopcorr} (random effect correlations,
#' named \code{'a__b'}; see Random effects) and \code{tipreds} (linearised TI predictor effects,
#' named \code{'tip_<predictor>_<parameter>'}), as in
#' \code{list(popmeans = c(mm = 2), popsd = c(mm = 0.5), tipreds =
#' c(tip_TI1_mm = 1))}. With grouping levels, \code{popsd.<level>} and
#' \code{rawpopcorr.<level>} give a level's values. Values not given are set
#' to their prior's centre: raw zero for a mean, \code{sdscale} for a raw sd,
#' and zero for a correlation or a free effect. A value fixed in the model
#' cannot also be given here.
#' @param fromPriors Draw the parameters from the model's priors, and return
#' \code{nsamples} datasets instead of one. This gives the prior predictive
#' distribution and needs no fit or data. Without a \code{datastruct}, a
#' balanced design of \code{n} subjects at \code{Tpoints} occasions
#' \code{dtmean} apart is used.
#' @param nsamples With \code{fromPriors=TRUE}, how many datasets to draw.
#' @param datastruct A long format data frame giving the design to generate
#' for, in place of the balanced design from \code{n}, \code{Tpoints} and
#' \code{dtmean}. It gives the subject and any group ids, the times, TD and TI
#' predictor values, and which observations exist. A manifest value that is
#' NA stays missing, and any other value, or a manifest column left out, is
#' generated. A TD predictor the model names but \code{datastruct} lacks is
#' set to zero, and a TI predictor it lacks is drawn standard normal per
#' subject. The same data frame is returned with the generated values filled
#' in. Needs \code{backend='julia'}, or \code{fromPriors=TRUE}, where a fit
#' passed as \code{ctmodelobj} supplies its own design.
#' @param cores With \code{fromPriors=TRUE}, cpu cores to use.
#' @param intoverstates For \code{backend='julia'}: \code{'auto'} (the
#' default, meaning \code{FALSE}), \code{TRUE} or \code{FALSE}. Mainly for
#' checking the Kalman filter's approximation. \code{FALSE} simulates the
#' latent trajectory and then each observation given the state at its row.
#' \code{TRUE} draws each row from the filter's one-step-ahead prediction for
#' the same subjects, the density that a fit integrating over the states
#' maximises. The two agree in distribution for linear dynamics with Gaussian
#' indicators. \code{backend='r'} always simulates the states and ignores the
#' argument.
#' @section Random effects:
#' With \code{backend='julia'}, each parameter that varies over subjects
#' (\code{indvarying}) is drawn from its population. Its population-level
#' value, its standard deviation and its correlations with the other random
#' effects are set in \code{values}, by parameter name:
#'
#' \preformatted{
#' ctGenerate(model, n = 100, values = list(
#'   popmeans = c(cint1 = 1, cint2 = 0),
#'   popsd = c(cint1 = 0.5, cint2 = 0.8),
#'   rawpopcorr = c(cint1__cint2 = 0.3)))
#' }
#'
#' \code{popsd} is on the parameter's natural scale, as \code{summary()} of a
#' fit reports it. A correlation is named by its two parameters, in either
#' order, joined by two underscores. It is the correlation before the
#' parameters are transformed. For intercepts and initial states, whose default
#' transforms are linear, this is also the correlation of the parameters
#' themselves.
#'
#' A sd that is not given is the parameter's \code{sdscale} on the raw scale,
#' which by default is a sd of 10 for an intercept or initial state. A
#' correlation that is not given is zero. \code{ctGenerate} prints the values
#' it used, with a \code{values} argument to copy and edit. The values drawn
#' for each subject are in \code{attr(data, 'subjectpars')}.
#'
#' With more than one id, the elements are named by level, as in
#' \code{popsd.study} and \code{rawpopcorr.study}. A model can also state these
#' values itself, on the raw scale, in \code{RAWPOPVAR}
#' (\code{RAWPOPVAR_<level>}), for which \code{\link{ctCov}} takes a covariance
#' matrix.
#' @section Generating values:
#' With \code{backend='julia'}, each value the model leaves free is set as
#' follows, and all of them are listed in a message:
#' \itemize{
#'   \item a free parameter is at its prior's centre, raw zero, unless
#'   \code{values} names it;
#'   \item the sds and correlations of random effects are set as described
#'   under Random effects;
#'   \item a time independent predictor is drawn standard normal per subject.
#'   An effect fixed in the model (\code{'mm||||TI1=0.5'}) shifts the raw
#'   parameter by that much per unit of the predictor, and an effect left free
#'   is zero.
#' }
#' \code{fromPriors=TRUE} draws all of these from the priors.
#'
#' The julia generator also returns, as attributes, what it generated from:
#' \code{attr(, 'subjectpars')}, each subject's parameters on their natural
#' scale with its id and groups; \code{attr(, 'grouppars')}, for a model with
#' grouping levels, each group's parameters at each level, as for a subject
#' at the group's average; and \code{attr(, 'states')}, the latent states at
#' every row by id and time (not with \code{intoverstates=TRUE}, which draws
#' no states). For a model with \code{TDrandom} values,
#' \code{attr(, 'TDrandom')} holds the value drawn at every row by id and
#' time.
#' @details With \code{backend='r'}, covariance related matrices are treated as
#' Cholesky factors. With \code{backend='julia'} they are read as the model's
#' \code{covmattransform} reads them, as in \code{\link{ctFit}}. A covariance
#' given with \code{\link{ctCov}} is the same covariance on both.
#' TRAITTDPREDCOV and TIPREDCOV matrices are not accounted for, at present. 
#' The first 1:n.TDpred rows and columns of TDPREDVAR are used for generating
#' tdpreds at each time point. 
#' @examples
#' #a 2 process model, each process measured by a noisy indicator, with stable
#' #individual differences in process levels
#' generatingModel<-ctModel(Tpoints=8,n.latent=2,n.TDpred=0,n.TIpred=0,n.manifest=2,
#'  MANIFESTVAR=diag(.1,2),
#'  LAMBDA=diag(1,2),
#'  DRIFT=matrix(c(-.2,-.05,-.1,-.1),nrow=2),
#'  DIFFUSION=matrix(c(1,.2,0,4),2),
#'  CINT=matrix(c('cint1, indvarying=TRUE','cint2, indvarying=TRUE'),nrow=2),
#'  MANIFESTMEANS=matrix(0,ncol=1,nrow=2),
#'  T0MEANS=matrix(0,ncol=1,nrow=2),
#'  T0VAR=diag(1,2))
#'
#' \donttest{
#' #each subject's CINT drawn from the population: its mean, the sds of the two
#' #random effects, and their correlation
#' if (isTRUE(ctJuliaStatus()$available)) {
#'   data <- ctGenerate(generatingModel,n=200,burnin=10,values=list(
#'     popmeans=c(cint1=1,cint2=0),
#'     popsd=c(cint1=0.5,cint2=0.8),
#'     rawpopcorr=c(cint1__cint2=0.3)))
#'   #the values drawn for the subjects
#'   subjects <- attr(data,'subjectpars')
#'   cov2cor(cov(subjects[,c('cint1','cint2')]))
#' }
#' }
#'
#' #the generator of ctsem 3, which needs no Julia: every subject at the values
#' #the model states, with free cells filled by fixed defaults and no individual
#' #differences
#' data <- ctGenerate(generatingModel,n=15,burnin=10,backend='r')
#'
#' #the prior predictive: what the model says data could look like before it
#' #has seen any. No fit, and no data.
#' \donttest{
#' priorpred <- ctGenerate(generatingModel, fromPriors = TRUE, Tpoints = 6,
#'   n = 10, nsamples = 20, cores = 2)
#' str(priorpred$Y)
#' # backend = 'auto' generates with julia where it is available. Julia keeps
#' # running between calls, holding what it has compiled; this ends it.
#' if (isTRUE(ctJuliaStatus()$available)) ctJuliaKill("session")
#' }
#' @return A long format matrix with one row per subject and time point, or
#'   wide format with \code{wide = TRUE}. From the julia generator it carries
#'   the attributes described under Generating values. With
#'   \code{fromPriors = TRUE}, a list: \code{Y}, an
#'   \code{nsamples} by data rows by manifest variables array of generated
#'   data, and \code{llrow}, the matching array of row log likelihoods.
#' @export

ctGenerate<-function(ctmodelobj,n=100,burnin=0,dtmean=1,logdtsd=0,dtmat=NA,
  Tpoints=NULL, wide=FALSE, backend=c('auto','r','julia','stan'),
  intoverstates='auto', fromPriors=FALSE, nsamples=200, datastruct=NA, cores=getOption("mc.cores", 2L),
  values=NULL, n.subjects){
  backend <- match.arg(backend)
  if(!missing(n.subjects)){
    .Deprecated(msg = 'ctGenerate(n.subjects = ) is deprecated; use n.')
    n <- n.subjects
  }
  # A fit's `$model` is the specification prepared for fitting, with random
  # effects added as extra states, and the generator's matrices no longer
  # conform to it -- it failed with "non-conformable arguments". Said by name,
  # with where the model as given is kept.
  if(!is.null(ctmodelobj$modelmats)) stop(
    "This model has been prepared for fitting, so it is not one ctGenerate() ",
    "can generate from. Use the model as given to ctFit(), which a fit keeps ",
    "as fit$modelbase (backend = 'julia') or fit$ctstanmodelbase ",
    "(backend = 'stan'), or ctGenerateFromFit(fit) to generate from the ",
    "fitted values.", call. = FALSE)

  # The prior predictive is a different question about the same model -- what
  # could the data look like, before the model has seen any -- so it lives
  # behind a flag here rather than in a function of its own. The body is
  # `.ctGenerateFromPriors()`.
  #
  # Arguments that shape the balanced design carry through; the rest describe a
  # single dataset built by the generator below, which this route does not use,
  # and are refused by name rather than accepted and ignored.
  if(isTRUE(fromPriors)){
    if(backend == 'r') stop("backend='r' cannot generate from priors: it ",
      'integrates the model at fixed parameter values and has no way to ',
      "apply a draw of them. Use 'julia' or 'stan'.", call.=FALSE)
    unused <- c(if(!identical(burnin, 0)) 'burnin',
      if(!identical(logdtsd, 0)) 'logdtsd',
      if(!identical(dtmat, NA) && !is.na(dtmat[1])) 'dtmat',
      if(!identical(wide, FALSE)) 'wide',
      if(!identical(intoverstates, 'auto')) 'intoverstates',
      if(!is.null(values)) 'values',
      if(length(n) > 1L) 'one count per level in n')
    if(length(unused)) stop('fromPriors=TRUE does not use ',
      paste(unused, collapse=', '), ': it returns nsamples datasets over one ',
      'design rather than a single dataset, and the design is n, ',
      'Tpoints and dtmean, or a datastruct. Drop ',
      if(length(unused) > 1) 'those arguments' else 'that argument',
      ' or build the design yourself and pass it as datastruct.', call.=FALSE)
    return(.ctGenerateFromPriors(cts=ctmodelobj, datastruct=datastruct,
      nsamples=nsamples, cores=cores,
      backend=if(backend == 'auto') 'auto' else backend,
      n.subjects=n, Tpoints=Tpoints, dtmean=dtmean))
  }
  if(backend == 'stan') stop("backend='stan' generates only from priors, ",
    'which is what it is there for. Use fromPriors=TRUE, or one of ',
    "'auto', 'r' and 'julia'.", call.=FALSE)
  # A design given is generated for as given: the arguments that describe a
  # design to build instead are refused by name rather than ignored.
  design <- is.data.frame(datastruct) || is.matrix(datastruct)
  if(design){
    unused <- c(if(!missing(n)) 'n', if(!missing(n.subjects)) 'n.subjects',
      if(!missing(Tpoints)) 'Tpoints', if(!missing(dtmean)) 'dtmean',
      if(!missing(logdtsd)) 'logdtsd', if(!missing(dtmat)) 'dtmat',
      if(!missing(burnin)) 'burnin')
    if(length(unused)) stop('datastruct is the design to generate for, and ',
      paste(unused, collapse=', '), if(length(unused) > 1) ' describe' else
        ' describes', ' one to build instead. Drop ',
      if(length(unused) > 1) 'them.' else 'it.', call.=FALSE)
    if(backend == 'r') stop("backend='r' cannot generate for a datastruct. ",
      "Use backend='julia'.", call.=FALSE)
  }
  # `auto` is the julia generator, as julia is ctFit()'s default backend: it
  # draws from the model ctFit() fits, random effects and measurement
  # included. The R generator integrates a linear Gaussian system at fixed
  # values and reads covariance cells as a Cholesky factor, so its data can come
  # from another covariance than the fit's. Where Julia is not set up, a model
  # the R generator can take goes to it with a warning that says what differs,
  # as ctFit() then fits on stan; what only julia can do -- a nonlinear model, a
  # non-Gaussian indicator, grouping levels, stated population values -- goes to
  # julia all the same, whose error says how to install it.
  nonlinear <- isTRUE(try(.ctModelIsContextDependent(ctmodelobj), silent=TRUE))
  # The R generator has no notion of a link, so it would produce continuous
  # values for a manifest the model declares binary, ordinal or count.
  categorical <- !is.null(ctmodelobj$manifesttype) &&
    any(ctmodelobj$manifesttype > 0)
  # The matrix-list model form carries no parameter specification for the
  # engine to read, so `auto` gives it the R generator.
  specified <- inherits(ctmodelobj, 'ctStanModel')
  # Initial conditions named 'stationary' are placed by the engine.
  stationary <- specified && any(ctmodelobj$pars$param %in% 'stationary')
  # Stated population means (ctPar(mean=)) describe random effects, which only
  # julia draws.
  stated <- specified && length(ctmodelobj[['fixedpopmeans']]) > 0L
  juliaonly <- nonlinear || categorical || stationary || stated ||
    length(n) > 1L || !is.null(values) || design
  fallback <- backend == 'auto' && specified && !juliaonly && !.ctJuliaFitReady()
  if(backend == 'auto') backend <-
    if(juliaonly || (specified && !fallback)) 'julia' else 'r'
  if(backend == 'r' && stated) stop("backend='r' does not generate random ",
    "effects, so it cannot use the model's stated population-level values ",
    "(fixedpopmeans). Use backend='julia'.", call.=FALSE)
  # `'auto'` is the state-explicit route for every model. The argument stays
  # because comparing the two routes on one specification is how the
  # filter's approximation is checked; see test-julia-intoverstates.R.
  if(identical(intoverstates,'auto')) intoverstates <- FALSE
  intoverstates <- isTRUE(as.logical(intoverstates)[1])
  if(backend == 'r' && (length(n) > 1L || !is.null(values))) {
    stop("backend='r' generates subjects at the values the model states, ",
      "without grouping levels or population-level values: ",
      if(length(n) > 1L) "n must be one count" else
        "values is a backend='julia' argument",
      ". Use backend='julia'.", call.=FALSE)
  }
  if(backend == 'r' && categorical){
    warning('This model declares non-Gaussian indicators (manifesttype ',
      "1, 2 or 3) and backend='r' generates continuous values for them: the R ",
      'generator has no measurement link. Use backend="julia" for ',
      'binary, ordinal or count data.', call.=FALSE)
  }
  # Refusals first: the note below describes data that is then generated, and
  # before them it named a 'stationary' cell's placeholder as a random effect
  # in front of the refusal of the model that held it.
  if(backend == 'r' && stationary) {
    stop("This model names 'stationary' initial conditions, which ctGenerate's ",
      "own generator cannot place. Use backend='julia' (the default for such ",
      "models).", call.=FALSE)
  }
  if(backend == 'r' && nonlinear) {
    stop("This model is nonlinear, and ctGenerate's own generator integrates a ",
      "linear system: it has no way to apply a state-dependent specification. ",
      "Use backend='julia' (the default for such models), which simulates ",
      "the model directly.", call.=FALSE)
  }
  # What the R generator does not draw, named, since the julia path draws it
  # and the two otherwise look alike from the call.
  if(backend == 'r' && specified) {
    differs <- .ctGenerateRDiffers(ctmodelobj)
    if(fallback) warning("Julia is not available, so these data are ",
      "generated with backend = 'r'",
      if(nzchar(differs)) paste0('. It ', differs),
      ". Run ctJuliaInstall() to set up the default generator, or set ",
      "backend = 'r' to generate this way without this warning.", call.=FALSE)
    else if(nzchar(differs)) message("backend='r' ", differs,
      ". Use backend='julia' to generate from the model as ctFit() reads it.")
  }
  if(backend == 'julia'){
    if(!'ctStanModel' %in% class(ctmodelobj)) {
      stop("backend='julia' generation needs a ctModel(type='ct'/'dt') object, ",
        "which carries the parameter specification the engine reads. The ",
        "matrix-list form does not.", call.=FALSE)
    }
    if(design){
      out <- .ctGenerateJulia(ctmodelobj, design = datastruct,
        values = values, intoverstates = intoverstates)
      return(if(wide) .ctGenerateWide(out, ctmodelobj) else out)
    }
    modelTpoints <- if(!is.null(Tpoints) && !is.na(Tpoints[1])) Tpoints[1] else
      if(!is.null(ctmodelobj$Tpoints) && !is.na(ctmodelobj$Tpoints[1]))
        ctmodelobj$Tpoints[1] else
          stop('Tpoints not found in ctmodelobj and no Tpoints argument supplied. Provide Tpoints explicitly.')
    fullTpoints <- burnin + as.integer(modelTpoints)
    nsubjects <- as.integer(n[1])
    times <- lapply(seq_len(nsubjects), function(si){
      dtvec <- if(is.na(dtmat[1])) exp(rnorm(fullTpoints,log(dtmean),logdtsd)) else
        c(rep(1,burnin), dtmat[si,,drop=TRUE])
      tv <- numeric(fullTpoints)
      for(t in 2:fullTpoints) tv[t] <- round(tv[t-1] + dtvec[t-1], 6)
      tv
    })
    out <- .ctGenerateJulia(ctmodelobj, n, times,
      values = values, intoverstates = intoverstates)
    subjectpars <- attr(out, 'subjectpars')
    grouppars <- attr(out, 'grouppars')
    states <- attr(out, 'states')
    if(burnin > 0){
      keep <- unlist(lapply(seq_len(nsubjects), function(si)
        (si-1)*fullTpoints + (burnin+1):fullTpoints))
      out <- out[keep, , drop=FALSE]
      if(!is.null(states)) states <- states[keep, , drop=FALSE]
      # Time restarts at zero for each subject once the burnin is dropped, as
      # the generator below does. Leaving it running from the burnin would make
      # the first observed interval look like the whole burnin period.
      for(si in seq_len(nsubjects)){
        rows <- (si-1)*(fullTpoints-burnin) + seq_len(fullTpoints-burnin)
        if(!is.null(states)) states[rows,ctmodelobj$timeName] <-
          states[rows,ctmodelobj$timeName] - out[rows[1],ctmodelobj$timeName]
        out[rows,ctmodelobj$timeName] <-
          out[rows,ctmodelobj$timeName] - out[rows[1],ctmodelobj$timeName]
      }
    }
    if(wide) out <- .ctGenerateWide(out, ctmodelobj)
    attr(out, 'subjectpars') <- subjectpars
    if(!is.null(grouppars)) attr(out, 'grouppars') <- grouppars
    if(!is.null(states)) attr(out, 'states') <- states
    return(out)
  }
  if('ctStanModel' %in% class(ctmodelobj)){
    # The R generator reads every covariance as a Cholesky factor, so a
    # covariance given as ctCov() is rewritten as one.
    ctmodelobj <- .ctCovRefresh(ctmodelobj, 'cholesky')
    # Reconstruct matrix-style slots when a ctStanModel is supplied.
    mlist <- listOfMatrices(ctmodelobj$pars)
    for(nm in names(mlist)){
      ctmodelobj[[nm]] <- mlist[[nm]]
    }
  }
  
  ctmodelobj <- ctModeltoNumeric(ctmodelobj)
  
  m <- ctmodelobj
  
  modelTpoints <- NULL
  if(!is.null(m$Tpoints) && !is.na(m$Tpoints[1])) modelTpoints <- m$Tpoints[1]
  if(!is.null(Tpoints) && !is.na(Tpoints[1])) modelTpoints <- Tpoints[1]
  
  if(is.null(modelTpoints)) stop('Tpoints not found in ctmodelobj and no Tpoints argument supplied. Provide Tpoints explicitly.')
  if(length(modelTpoints) != 1 || !is.finite(modelTpoints) || modelTpoints < 1) stop('Tpoints must be a single finite value >= 1.')
  
  modelTpoints <- as.integer(modelTpoints)
  m$Tpoints <- modelTpoints
  fullTpoints<-burnin+m$Tpoints
  # A ctModel(type='ct') or 'dt' model carries no distribution for its
  # predictors, so they are as the julia generator has them: TD predictors zero,
  # TI predictors standard normal, whose effects this generator leaves out.
  if(specified){
    m$TDPREDMEANS <- matrix(0, m$Tpoints, m$n.TDpred)
    m$TIPREDMEANS <- matrix(0, m$n.TIpred, 1)
    m$TIPREDVAR <- diag(1, m$n.TIpred)
    m$TIPREDEFFECT <- matrix(0, m$n.latent, m$n.TIpred)
  }
  # In discrete time each row is one step of the model, whatever the interval.
  discrete <- isFALSE(m$continuoustime)

  for(si in 1:n){
    
    if(is.na(dtmat[1])) dtvec<- exp(rnorm(fullTpoints,log(dtmean),logdtsd))
    if(!is.na(dtmat[1])) dtvec <- c(rep(1,burnin),dtmat[si,,drop=FALSE])
    time=rep(0,fullTpoints)
    for(t in 2:fullTpoints) time[t] = round(time[t-1] + dtvec[t-1],6)
    
    if(m$n.TDpred > 0) {
      tdpreds <- rbind(matrix(0,nrow=1+(burnin),ncol=m$n.TDpred)[-1,,drop=FALSE], #additional row added then removed in case no burnin
        matrix(m$TDPREDMEANS,ncol=m$n.TDpred))
    }
    
    # #convert to triangular...
    # m$T0VAR <- t(chol(m$T0VAR))
    # m$MANIFESTVAR <- t(chol(m$MANIFESTVAR))
    
    sm=m
    if(any(m$TRAITVAR != 0)) {
      traits = m$TRAITVAR %*% rnorm(m$n.latent,0,1)
      sm$CINT = m$CINT +  traits
      sm$T0MEANS = m$T0MEANS + m$T0TRAITEFFECT %*% traits
    }
    
    if(any(m$MANIFESTTRAITVAR != 0)) {
      sm$MANIFESTMEANS = m$MANIFESTMEANS + m$MANIFESTTRAITVAR %*% rnorm(m$n.manifest,0,1)
    }
    
    if(m$n.TIpred > 0) {
      tipreds <- m$TIPREDMEANS + m$TIPREDVAR %*% rnorm(m$n.TIpred,0,1)
      sm$CINT = m$CINT + m$TIPREDEFFECT %*% tipreds
    }
    
    manifests<-matrix(NA,fullTpoints,m$n.manifest)
    latents<-matrix(NA,fullTpoints,m$n.latent)
    
    sdat <- cbind(si,time,manifests,
      if(m$n.TDpred > 0) tdpreds,
      if(m$n.TIpred > 0) matrix(tipreds,byrow=TRUE,nrow=fullTpoints,ncol=m$n.TIpred))
    
    colnames(sdat) <- c('id','time',m$manifestNames,m$TDpredNames,m$TIpredNames)
    sdat <- data.frame(sdat)

    
    latents[1,] <- sm$T0MEANS+m$T0VAR %*% rnorm(m$n.latent)
    nl <- m$n.latent
    Q <- sm$DIFFUSION %*% t(sm$DIFFUSION)

    for(i in 2:nrow(latents)){
      # The interval's intercept and noise as block exponentials, which divide
      # by nothing: a drift with an auto effect of 0 -- a trend, a trait, an
      # integrator -- has no inverse and no asymptotic covariance, and is
      # generated as it is written.
      if(discrete) latents[i,] <- sm$DRIFT %*% latents[i-1,] + sm$CINT +
        sm$DIFFUSION %*% rnorm(nl) else {
        dt <- sdat$time[i]-sdat$time[i-1]
        dtA <- expm::expm(sm$DRIFT * dt)
        dtCINT <- as.matrix(expm::expm(rbind(cbind(sm$DRIFT, sm$CINT), 0) * dt))[
          1:nl, nl + 1, drop = FALSE]
        latents[i,] <- dtA %*% latents[i-1,] + dtCINT +
          .ctGenerateRoot(.ctNetworkInnovation(sm$DRIFT, Q, dt)) %*% rnorm(nl)
      }
      if(m$n.TDpred > 0) latents[i,] <- latents[i,] + sm$TDPREDEFFECT %*%
        t(as.matrix(sdat[i,m$TDpredNames,drop=FALSE]))
    }
    
    for(i in seq_len(nrow(sdat))){
      sdat[i,m$manifestNames] <- sm$LAMBDA %*% latents[i,] + sm$MANIFESTMEANS + 
        sm$MANIFESTVAR %*% rnorm(m$n.manifest)
    }
        
    
    
    
    sdat=sdat[(burnin+1):fullTpoints,]
    
    sdat[,'time'] = sdat[,'time'] - sdat[1,'time'] 
    
    if(si==1) datalong <- sdat else datalong <- rbind(datalong,sdat)
  }
  
  datalong<-as.matrix(datalong)

  # Named as the model names them, matching backend='julia'. The loop above
  # works in 'id' and 'time' throughout, so the rename happens once here
  # rather than at every reference. A matrix-list model carries neither name
  # and keeps the defaults.
  idname <- if(!is.null(m$subjectIDname)) m$subjectIDname else 'id'
  timename <- if(!is.null(m$timeName)) m$timeName else 'time'
  colnames(datalong)[match(c('id','time'), colnames(datalong))] <-
    c(idname, timename)

  if(wide==FALSE) return(datalong) else return(.ctGenerateWide(datalong, m))
}

# Generated long data in ctsem's wide format, with the time intervals between
# occasions, from either generator. A matrix-list model names no id or time
# column and its data have the defaults.
.ctGenerateWide <- function(datalong, model){
  idname <- if(!is.null(model$subjectIDname)) model$subjectIDname else 'id'
  timename <- if(!is.null(model$timeName)) model$timeName else 'time'
  manifests <- model$manifestNames
  td <- .ctTDobservedNames(model)
  ti <- model$TIpredNames
  wide <- ctLongToWide(datalong=datalong, id=idname, time=timename,
    manifestNames=manifests, TDpredNames=td, TIpredNames=ti)
  ctIntervalise(datawide=wide, Tpoints=max(table(datalong[,idname])),
    n.manifest=length(manifests), n.TDpred=length(td), n.TIpred=length(ti),
    manifestNames=manifests, TDpredNames=td, TIpredNames=ti)
}

# How data from the R generator differ from what ctFit() reads in the model:
# the predicate of a sentence, empty for a model it generates as it stands.
.ctGenerateRDiffers <- function(model){
  pars <- model$pars
  listed <- function(x) paste0(paste(utils::head(x, 8), collapse=', '),
    if(length(x) > 8) ', ...' else '')
  varying <- .ctVaryingParams(model)
  tieffects <- unlist(lapply(model$TIpredNames, function(nm) {
    column <- pars[[paste0(nm, '_effect')]]
    if(!is.null(column) && any(.ctTipredEffectActive(column) &
        !is.na(pars$param))) nm
  }))
  # Covariances given with ctCov() are rewritten for the generator, and a
  # diagonal one reads the same either way.
  covariances <- if(!identical(model$covmattransform, 'cholesky')) setdiff(
    unique(pars$matrix[pars$matrix %in% c('DIFFUSION', 'T0VAR', 'MANIFESTVAR') &
      pars$row > pars$col & !is.na(pars$value) & pars$value != 0]),
    names(.ctCovRefresh(model)$covinput))
  says <- c(
    if(length(varying)) paste('leaves out the random effects on', listed(varying)),
    if(length(tieffects)) paste('leaves out the effects of', listed(tieffects)),
    if(any(!is.na(pars$param) & is.na(pars$value)))
      'sets free parameters to fixed defaults',
    if(length(covariances)) paste('reads', paste(covariances, collapse=' and '),
      'as a Cholesky factor, unlike ctFit()'))
  paste(says, collapse='; ')
}
