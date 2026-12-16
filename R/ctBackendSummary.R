# Transformed-parameter summaries for backend='julia' ------------------------
#
# ctsem's summary and plot functions all read the same thing: samples of the
# *model matrices* implied by the raw parameter vector, as `pop_DRIFT`,
# `pop_DIFFUSIONcov` and so on, each an [iteration, row, column] array. Given
# those, `ctSummaryMatrices()`, `summary()` and the plotting helpers work
# unchanged.
#
# So the architecture here is one primitive and a thin stack on top of it:
#
#   .ctBackendParMatricesFlat()  ask the engine to materialize every model
#                                matrix for a matrix of raw vectors
#   ctBackendParMatrices()       the same, reshaped and named, for one vector
#   ctExtract()                  the same over the posterior, as pop_* arrays
#   ctSummaryMatrices()          collapse those arrays -- the *identical* code
#                                path Stan fits use, factored out below
#   summary()                    fixed effects plus the system matrices
#
# The primitive runs inside the engine rather than re-deriving the transforms in
# R. The engine already materializes every model matrix from the raw vector on
# its way to a log likelihood, so asking it for that same materialization is the
# only way to guarantee a summary reports what the likelihood actually used. A
# second, R-side implementation of ctsem's transforms is exactly the kind of
# duplication that has let this package's backends drift apart before.
#
# Two properties of these fits shape what can honestly be reported:
#
#   * They carry `estimate$rawposterior`, because `ctFit()` finishes with
#     `ctOptimUncertainty()` as `stanoptimis()` does, and every interval below
#     comes from pushing those draws through the transforms -- which is what
#     Stan's own optimized-and-sampled path does too. A fit built with
#     `optimcontrol$estonly=TRUE` has one "sample" instead, and the interval
#     columns are omitted rather than filled with a zero-width interval that
#     would read as certainty.
#
#   * State-dependent cells are functions of the latent state, so no single
#     number describes them. They are evaluated at a state (T0MEANS by default)
#     and reported as conditional on it, not as if they were constants.

.ctBackendSpec <- function(fit) {
  if (!is.null(fit$model_spec)) fit$model_spec else fit
}

# Model metadata and sample count, for the summary and plot functions that are
# shared across backends. A ctStanFit keeps the model in `$ctstanmodel` and its
# samples in `$stanfit`; a julia fit keeps them in `$model` and `$estimate`.
# These two accessors are what let those functions stop reaching into either
# layout directly.
.ctFitModelObject <- function(fit) {
  if (!is.null(fit$ctstanmodel)) return(fit$ctstanmodel)
  # The specification's own model, ahead of the fit's, because that is the
  # object the parameter table was actually derived from. It matters when
  # something re-prepares the data (ctPredict interpolating a time grid, say):
  # ctFit hands the backends a model that has already been through
  # .ctModelIntOverPop, and re-deriving the augmentation from a model that
  # has not been produces an algebraically equivalent but differently written
  # parameter table -- with a different mapping from the raw vector.
  if (!is.null(fit$model_spec$model)) return(fit$model_spec$model)
  if (!is.null(fit$model)) return(fit$model)
  stop("The fit does not carry the model it was built from.", call. = FALSE)
}

# The model as the caller passed it to ctFit(), before any of the preparation
# that `.ctFitModelObject()`'s model has been through -- the one a fit can be
# rebuilt from. NULL for a julia fit made before fits carried it.
#
# A julia fit keeps it as `$modelbase`, not under the stan fit's name, because
# `$` matches a unique prefix. A julia fit has no `$ctstanmodel`, so with a
# `$ctstanmodelbase` beside its other fields every `fit$ctstanmodel` read
# returned the unprepared model instead of NULL -- the first line of
# `.ctFitModelObject()` among them, which moved prediction off the prepared
# model without an error.
.ctFitBaseModel <- function(fit) {
  if (inherits(fit, c('ctJuliaFit', 'ctJuliaModel'))) fit[['modelbase']] else
    fit[['ctstanmodelbase']]
}

.ctFitNsubjects <- function(fit) {
  if (!is.null(fit$standata$subject)) return(length(unique(fit$standata$subject)))
  length(.ctBackendSpec(fit)$subject_starts)
}

.ctFitNsamples <- function(fit) {
  if (!is.null(fit$stanfit$transformedpars$pop_DRIFT)) {
    return(dim(fit$stanfit$transformedpars$pop_DRIFT)[1])
  }
  posterior <- fit$estimate$rawposterior
  if (!is.null(posterior) && length(dim(posterior)) == 2L) return(nrow(posterior))
  1L
}

# The three accessors below read what both backends keep under different
# names: the raw estimate, the raw uncertainty draws and the raw parameter
# names. They are not a general "raw sample" API -- .ctBackendRawSamples()
# above already covers that for julia, and ctStanRawSamples() for stan.

# The raw (unconstrained) parameter vector at the point estimate.
.ctFitRawEstimate <- function(fit) {
  if (inherits(fit, 'ctJuliaFit')) return(as.numeric(fit$estimate$raw))
  fit$stanfit$rawest
}

# Posterior/uncertainty draws of the raw parameter vector, one row per draw --
# NULL if uncertainty was never computed for this fit (both backends require
# it explicitly, e.g. via optimcontrol$uncertainty; the default is 'hessian').
.ctFitRawPosterior <- function(fit) {
  if (inherits(fit, 'ctJuliaFit')) return(fit$estimate$rawposterior)
  fit$stanfit$rawposterior
}

# Raw parameter names, in the same order as .ctFitRawEstimate()/
# .ctFitRawPosterior(). `.ctBackendRawParameterNames()` already exists for
# julia (ctBackendLaplaceCheck.R); `ctFitgetparnamesfromraw()` is its stan
# equivalent (summary.ctStanFit.R), returning a list of name blocks in raw
# parameter order that the caller flattens with unlist().
.ctFitRawParNames <- function(fit) {
  if (inherits(fit, 'ctJuliaFit')) {
    return(.ctBackendRawParameterNames(fit, length(fit$estimate$raw)))
  }
  unlist(ctFitgetparnamesfromraw(fit))
}

# A raw parameter vector labelled by parameter, as the uncertainty slots
# already are; what coef() returns on both backends. Left unnamed rather than
# mislabelled if the names cannot be matched up.
.ctFitNameRaw <- function(fit, raw) {
  raw <- as.numeric(raw)
  nms <- tryCatch(.ctFitRawParNames(fit), error = function(e) NULL)
  if (length(nms) == length(raw)) names(raw) <- nms
  raw
}

# The same for the raw covariance vcov() returns; NULL means the fit carries
# no uncertainty, which is said rather than returned.
.ctFitNameRawCov <- function(fit, cv) {
  if (is.null(cv)) stop("This fit carries no uncertainty; ctFitUncertainty(fit) ",
    "computes it.", call. = FALSE)
  cv <- as.matrix(cv)
  nms <- unname(tryCatch(.ctFitRawParNames(fit), error = function(e) NULL))
  if (length(nms) == nrow(cv)) dimnames(cv) <- list(nms, nms)
  cv
}

# Label the raw-scale uncertainty fields -- the draws, their covariance, and the
# standard errors read off its diagonal -- with the raw parameter names, so that
# `fit$estimate$se` or `apply(fit$estimate$rawposterior, 2, quantile)` says which
# parameter each column is rather than leaving the reader to count.
#
# All three together, and on both backends, or none of them. Two measured
# constraints leave no other rule. `sd(rawposterior)` is asserted equal to
# `sqrt(diag(cov))` (test-backend-uncertainty.R), so naming the draws without
# the covariance makes two views of one quantity differ in shape; and julia's
# `estimate$cov` is compared against stan's `stanfit$cov` in the same file, so
# naming one backend and not the other is exactly the "accepted on one backend,
# ignored on the other" trap. Hence one helper, called from every writer that
# would otherwise leave them bare -- `.ctBackendUncertainty()`,
# `ctOptimUncertainty()`, `.ctLaplaceContinue()`, `.ctParticleCorrect()` and
# `ctFit()`.
# `ctFitUncertainty(fit, uncertainty = 'sample')` is the exception and needs no
# call: it names its draws where it builds them and
# takes the covariance and the standard errors from that named matrix.
#
# Names are applied only when there is exactly one per column.
# `.ctBackendRawParameterNames()` names every element by construction, but
# stan's `ctFitgetparnamesfromraw()` is assembled from the model object and
# needs one that is fully built: inside `stanoptimis()` the fit is a stub with
# no `ctstanmodelbase`, where asking raises rather than returning short. That is
# why `ctFit()` calls this again once the object is complete. An unnamed field
# is the honest outcome when the names cannot be trusted to line up; a
# misaligned one is not.
#
# One thing the names carry rather than hide. The two backends spell the
# *random-effects* blocks differently -- julia's `popsd_mm1` and
# `rawcor_mm2__mm1` against stan's `mm1_SD` and `mm2_mm1_corr`. Model
# parameters and TI-predictor effects agree exactly, and the vectors are the
# same length in the same order, so nothing is misaligned; only the spelling
# differs. That predates this and already reaches users through
# `ctPower()` and `ctReport()`, which read the same two name functions.
# Unifying it means changing a user-visible vocabulary on one backend, which is
# a decision of its own rather than a side effect of labelling three fields.
.ctFitNameRawUncertainty <- function(fit) {
  julia <- inherits(fit, 'ctJuliaFit')
  covariance <- if(julia) fit$estimate$cov else fit$stanfit$cov
  samples <- if(julia) fit$estimate$rawposterior else fit$stanfit$rawposterior
  npar <- if(!is.null(covariance)) ncol(covariance) else
    if(!is.null(samples)) ncol(samples) else NULL
  if(is.null(npar) || !length(npar)) return(fit)

  parnames <- try(.ctFitRawParNames(fit), silent = TRUE)
  if(inherits(parnames, 'try-error') || length(parnames) != npar ||
    anyNA(parnames)) return(fit)
  parnames <- as.character(parnames)

  if(!is.null(covariance) && nrow(covariance) == npar && ncol(covariance) == npar){
    dimnames(covariance) <- list(parnames, parnames)
  }
  if(!is.null(samples) && ncol(samples) == npar) colnames(samples) <- parnames

  if(julia){
    fit$estimate$cov <- covariance
    fit$estimate$rawposterior <- samples
    # Named, not recomputed: every writer of `se` here sets it to
    # `sqrt(diag(cov))` already, and relabelling cannot silently change a value.
    if(length(fit$estimate$se) == npar) names(fit$estimate$se) <- parnames
  } else {
    # Stan carries no `stanfit$se`; its standard errors are read from the
    # covariance where they are wanted, and now come out named when they are.
    fit$stanfit$cov <- covariance
    fit$stanfit$rawposterior <- samples
  }
  fit
}

.ctBackendModel <- .ctFitModelObject

# Names and dimensions of everything the engine can materialize, plus which
# cells are state dependent. A property of the model, not of the parameter
# values -- so it is computed once per objective and cached, rather than
# re-asked every time something wants to know where a matrix lives.
#
# It is cheap engine-side and was described as cheap, but it is one to two
# JuliaConnectoR round trips, and on this backend a round trip is 40-80 ms
# whatever it carries. `.ctBackendConstrain` alone asks for it once per call:
# measured on dev1 at 0.29 s on a 4-latent model and 0.33 s on a 2-latent one,
# against a whole constrain step of 2.6 s and 2.1 s.
#
# The key is the objective's, so a model whose data or parameter table
# changed gets a fresh layout for the same reason it gets a fresh objective.
.ctBackendSummaryLayout <- function(fit) {
  spec <- .ctBackendSpec(fit)
  key <- .ctJuliaObjectiveKey(spec)
  if (exists(key, envir = .ct_julia_cache$layouts, inherits = FALSE)) {
    return(get(key, envir = .ct_julia_cache$layouts, inherits = FALSE))
  }
  module <- .ctJuliaModule(spec$project)
  objective <- .ctJuliaObjective(fit)
  raw <- .ctBackendJuliaValue(module$ctsem_parameter_layout(objective))
  # Fetched separately, and only when there are any: JuliaConnectoR hangs
  # marshalling a zero-length vector, and a model with no state-dependent cells
  # is the common case, not an edge one.
  statedep <- if (as.integer(raw$n_statedep)[1L] > 0L) {
    cells <- .ctBackendJuliaValue(module$ctsem_state_dependent_cells(objective))
    data.frame(matrix = as.character(cells$matrix), row = as.integer(cells$row),
      col = as.integer(cells$col), stringsAsFactors = FALSE)
  } else {
    data.frame(matrix = character(), row = integer(), col = integer(),
      stringsAsFactors = FALSE)
  }
  layout <- list(matrix = as.character(raw$matrix), nrow = as.integer(raw$nrow),
    ncol = as.integer(raw$ncol), offset = as.integer(raw$offset),
    size = as.integer(raw$size)[1L], nlatent = as.integer(raw$nlatent)[1L],
    nmanifest = as.integer(raw$nmanifest)[1L], statedep = statedep)
  assign(key, layout, envir = .ct_julia_cache$layouts)
  layout
}

# `raw` is npar x nsamples; the result is (flat layout) x nsamples. The whole
# posterior travels in one call: the Julia bridge marshals a numeric array in
# one transfer but a list element by element, and per-sample calls were the
# single largest avoidable cost measured in this backend.
.ctBackendParMatricesFlat <- function(fit, raw, tipreds = NULL, state = NULL,
  filterstate = NULL, time = 0, dt = 0, rows = NULL) {
  raw <- if (is.matrix(raw)) raw else matrix(as.numeric(raw), ncol = 1L)
  storage.mode(raw) <- "double"
  spec <- .ctBackendSpec(fit)
  module <- .ctJuliaModule(spec$project)
  arguments <- list(.ctJuliaObjective(fit), .ctJuliaPut(raw),
    time = as.numeric(time)[1L], dt = as.numeric(dt)[1L])
  # Optional keywords are passed only when non-empty: JuliaConnectoR hangs
  # marshalling a zero-length vector.
  if (length(tipreds)) arguments$tipreds <- .ctJuliaVector(as.numeric(tipreds))
  # Two different requests, and they were one argument until a posterior was
  # swept through it. `state` asks for an evaluation point in the process
  # space, so it is one entry per latent process and the engine takes
  # everything after them -- the carrier states holding individually varying
  # parameters -- from the parameter vector it is materialising. `filterstate`
  # asks for the matrices at a state vector the filter actually carried, whose
  # carriers are that subject's own random effects and are meant to be used.
  #
  # Conflated, the first silently became the second: an evaluation point is
  # resolved once, from the point estimate, and reused across draws, so every
  # draw reported the point estimate's individually varying parameters and
  # every uncertainty band around such a cell was zero wide.
  if (length(state) && length(filterstate)) {
    stop("Pass state= (a point in the process space) or filterstate= (a whole ",
      "filter state, carriers included), not both.", call. = FALSE)
  }
  # A matrix `state` is one point per draw, a column each (per-draw fixed
  # points, `.ctContextAsymptoticStates()`).
  if (is.matrix(state)) {
    if (nrow(state) != .ctFitNlatent(fit) || ncol(state) != ncol(raw)) stop(
      "state as a matrix needs one column of ", .ctFitNlatent(fit),
      " entries per draw.", call. = FALSE)
    storage.mode(state) <- "double"
    arguments$state <- .ctJuliaPut(state)
  } else {
    point <- if (length(filterstate)) as.numeric(filterstate) else
      if (length(state)) .ctContextDynamicState(fit, state) else NULL
    if (length(point)) arguments$state <- .ctJuliaVector(as.numeric(point))
  }
  # `rows` selects flat positions engine-side. The materialization is under
  # 0.02 s either way; what this saves is the bridge, which moves about 1 MB/s
  # and does not care that 98% of what it is carrying will be dropped on
  # arrival.
  if (length(rows)) arguments$rows <- .ctJuliaVector(as.integer(rows))
  result <- .ctBackendJuliaValue(do.call(module$ctsem_parameter_matrices, arguments))
  matrix(as.numeric(result), nrow = nrow(result), ncol = ncol(result))
}

# JuliaConnectoR materialises plain arrays and named tuples on the R side
# already and only hands back a proxy for what it cannot; `juliaGet` errors on
# the former, so ask for it only when there is something to fetch.
.ctBackendJuliaValue <- function(x) {
  if (inherits(x, "JuliaProxy")) .ctJuliaGet(x) else x
}

# Which matrices carry a latent dimension, and on which side.
#
# An `intoverpop` model augments the latent state with a carrier state per
# individually-varying parameter, and the engines work throughout in that
# augmented space. Stan does too, but what it *reports* is trimmed: only the
# T0 matrices keep the carrier rows, because that is where the random effects
# live; everything else is reported over the real latent processes. Matching
# that here rather than in the collapse is deliberate -- it makes `pop_DRIFT`
# mean the same thing whichever backend produced it, which is the entire point
# of sharing the summary code below.
.ctBackendLatentRows <- c("DRIFT", "DIFFUSION", "CINT", "TDPREDEFFECT", "JAx", "Jtd",
  "DIFFUSIONcov", "asymCINT", "asymDIFFUSIONcov")
.ctBackendLatentCols <- c("DRIFT", "DIFFUSION", "LAMBDA", "JAx", "Jtd", "Jy",
  "DIFFUSIONcov", "asymDIFFUSIONcov")

.ctBackendTrimAugmented <- function(value, name, spec, margin = c(1L, 2L)) {
  nlatent <- spec$nlatent
  augmented <- spec$nlatent_augmented
  if (is.null(nlatent) || is.null(augmented) || identical(nlatent, augmented)) return(value)
  index <- lapply(dim(value), seq_len)
  if (name %in% .ctBackendLatentRows && dim(value)[margin[1L]] == augmented) {
    index[[margin[1L]]] <- seq_len(nlatent)
  }
  if (name %in% .ctBackendLatentCols && dim(value)[margin[2L]] == augmented) {
    index[[margin[2L]]] <- seq_len(nlatent)
  }
  do.call(`[`, c(list(value), index, list(drop = FALSE)))
}

.ctBackendReshape <- function(flat, layout, index) {
  count <- layout$nrow[index] * layout$ncol[index]
  block <- flat[layout$offset[index] + seq_len(count), , drop = FALSE]
  # (rows*cols) x iterations, column-major within a sample, to [iter, row, col].
  aperm(array(block, dim = c(layout$nrow[index], layout$ncol[index], ncol(block))),
    c(3L, 1L, 2L))
}

#' Model-implied parameter matrices from a julia backend fit
#'
#' Materialise every model matrix -- and the covariance and asymptotic matrices
#' derived from them -- from a raw (unconstrained) parameter vector, using the
#' same engine code the likelihood uses.
#'
#' Internal. \code{ctBackend*} means internal throughout the package, so this is
#' not exported; the public, backend-neutral accessor for the population
#' matrices is \code{\link{ctSummaryMatrices}}.
#'
#' @param fit A \code{ctJuliaFit}, or a prepared model from
#'   \code{ctFit(..., fit=FALSE)}.
#' @param raw Raw parameter vector. Defaults to the fitted estimate.
#' @param tipreds Time-independent predictor values for the subject to
#'   materialise. Defaults to all zero, i.e. the population values.
#' @param state Latent state at which to evaluate state-dependent cells: one
#'   entry per latent process. Defaults to the population \code{T0MEANS}. The
#'   carrier states an \code{intoverpop} model appends hold the individually
#'   varying parameters and are not part of this -- they always come from
#'   \code{raw}, so a cell reading one still varies across posterior draws when
#'   a state is supplied.
#' @param filterstate A whole state vector as the filter carries it, carriers
#'   included, for reporting one person's matrices at a state that person's own
#'   random effects produced. Mutually exclusive with \code{state}, which is
#'   what a caller choosing an evaluation point wants.
#' @param time,dt Time and time interval passed to state-dependent expressions
#'   that use them.
#' @param trim Report matrices over the real latent processes (the default), as
#'   ctsem's summaries do, rather than over the augmented state an
#'   \code{intoverpop} model filters in. \code{trim=FALSE} returns the matrices
#'   the filter actually uses, carrier states included.
#' @return A named list of matrices, with an attribute \code{stateDependent}
#'   giving the cells whose values are conditional on \code{state}.
#' @details For a linear model no cell depends on the state and the result is
#'   exact. For a nonlinear one, the state-dependent cells are evaluated at
#'   \code{state} and are conditional on it; \code{attr(x, 'stateDependent')}
#'   names them.
#' @examples
#' \donttest{
#' # ctBackendParMatrices(fit)$DRIFT
#' }
#' @keywords internal
ctBackendParMatrices <- function(fit, raw = NULL, tipreds = NULL, state = NULL,
  filterstate = NULL, time = 0, dt = 0, trim = TRUE) {
  if (is.null(raw)) {
    raw <- fit$estimate$raw
    if (is.null(raw)) stop("raw must be supplied for a fit without an estimate.", call. = FALSE)
  }
  layout <- .ctBackendSummaryLayout(fit)
  spec <- .ctBackendSpec(fit)
  flat <- .ctBackendParMatricesFlat(fit, raw, tipreds = tipreds, state = state,
    filterstate = filterstate, time = time, dt = dt)
  out <- lapply(seq_along(layout$matrix), function(index) {
    value <- matrix(
      flat[layout$offset[index] + seq_len(layout$nrow[index] * layout$ncol[index]), 1L],
      nrow = layout$nrow[index], ncol = layout$ncol[index])
    if (isTRUE(trim)) {
      value <- .ctBackendTrimAugmented(value, layout$matrix[index], spec)
    }
    value
  })
  names(out) <- layout$matrix
  out <- .ctBackendNameMatrices(out, .ctBackendModel(fit))
  attr(out, "stateDependent") <- layout$statedep
  out <- .ctContextAttach(out, fit)
  # Name the point whether or not the caller chose it. Saying nothing when they
  # did was the cheaper half of the same problem: `state` is usually passed from
  # a variable, so the output carried no record of what that variable held, and
  # the sentence also names *which* cells are conditional -- which the
  # stateDependent attribute gives programmatically and nothing gave in prose.
  .ctContextMessage(fit,
    if (is.null(state) && is.null(filterstate)) .ctContextPopLabel else
      "the supplied state")
  out
}

# Samples of the raw parameters: the posterior draws from ctOptimUncertainty()
# when present, otherwise the point estimate as a single row.
.ctBackendRawSamples <- function(fit) {
  posterior <- fit$estimate$rawposterior
  if (!is.null(posterior) && length(dim(posterior)) == 2L && nrow(posterior) > 0L) {
    return(matrix(as.numeric(posterior), nrow = nrow(posterior)))
  }
  matrix(as.numeric(fit$estimate$raw), nrow = 1L)
}

# The `pop_*` arrays every downstream summary reads, in Stan's shape.
#
# Split from the engine call because a summary needs the same arrays collapsed
# five different ways, and materializing them is the expensive half: ~2 s per
# thousand draws, against ~0.1 s for a collapse. `summary()` therefore calls the
# engine once and reshapes five times.
#
# `t0population` is the initial covariance the random T0MEANS carry, draws x
# nlatent x nlatent (`.ctBackendT0MeansPopulation()`), added to `pop_T0cov`
# so that it reports all of the initial variation in the latent states.
#
# The population covariance matrices (`rawpopcov`, `rawpopcov_<l>`) are left
# out: they are a level's, not the model's, and reach a reader through
# `.ctBackendPopulationArrays()` under 3.11.1's names.
.ctBackendPopArraysFromFlat <- function(flat, layout, spec, t0population = NULL) {
  keep <- which(!startsWith(layout$matrix, "rawpopcov"))
  out <- lapply(keep, function(index) {
    .ctBackendTrimAugmented(.ctBackendReshape(flat, layout, index), layout$matrix[index],
      spec, margin = c(2L, 3L))
  })
  names(out) <- paste0("pop_", layout$matrix[keep])
  if (!is.null(t0population) && !is.null(out$pop_T0cov)) {
    latent <- seq_len(dim(t0population)[2L])
    out$pop_T0cov[, latent, latent] <- out$pop_T0cov[, latent, latent, drop = FALSE] +
      t0population
  }
  out
}

# Each level's population of individually varying parameters, per draw, as
# 3.11.1's ctExtract() named them: `popsd` (draws x k, the natural-scale sds
# summary() reports), `rawpopcov` and `rawpopcorr` (draws x k x k, the raw
# scale's covariance and correlations), and `popcov`, the natural scale's
# covariance: popsd's sds with the raw correlations, exact where a parameter's
# transform is affine (intercepts, initial means), so a covariance built from
# summary()'s popsd and rawpopcorr is this one. Named by parameter. One level
# reports under the plain names, several each under `<name>.<level>`, as
# summary()'s sections do: `$popcov` then matches no level's by prefix.
# From the constrain cache alone, so a stored fit reports them without Julia.
.ctBackendPopulationArrays <- function(constrained) {
  populations <- constrained$populations
  if (!length(populations)) return(list())
  levels <- constrained$randomeffectlevels
  several <- length(populations) > 1L
  out <- list()
  for (population in populations) {
    covariance <- population$covariance
    ndraws <- dim(covariance)[1L]
    k <- dim(covariance)[2L]
    names <- .ctBackendParamLabel(population$param, population$parnumber)
    variance <- matrix(vapply(seq_len(k), function(i) covariance[, i, i],
      numeric(ndraws)), nrow = ndraws)
    rawsd <- sqrt(pmax(variance, 0))
    popsd <- NULL
    for (level in levels) if (identical(level$level, population$level)) popsd <- level$popsd
    if (is.null(popsd)) popsd <- rawsd
    popsd <- matrix(popsd, nrow = ndraws, ncol = k, dimnames = list(NULL, names))
    correlation <- covariance
    natural <- covariance
    for (i in seq_len(k)) for (j in seq_len(k)) {
      denominator <- rawsd[, i] * rawsd[, j]
      correlation[, i, j] <- if (i == j) 1 else
        ifelse(denominator > 0, covariance[, i, j] / denominator, NA_real_)
      natural[, i, j] <- popsd[, i] * popsd[, j] * correlation[, i, j]
    }
    named <- list(NULL, names, names)
    dimnames(covariance) <- dimnames(correlation) <- dimnames(natural) <- named
    suffix <- if (several) paste0(".", population$level) else ""
    out[[paste0("popsd", suffix)]] <- popsd
    out[[paste0("popcov", suffix)]] <- natural
    out[[paste0("rawpopcov", suffix)]] <- covariance
    out[[paste0("rawpopcorr", suffix)]] <- correlation
  }
  out
}

.ctBackendPopArrays <- function(fit, samples = NULL, tipreds = NULL, state = NULL,
  time = 0, dt = 0, constrained = NULL) {
  # The fit's cached constrain step covers the default evaluation point only:
  # asking for another `state`, `tipreds`, `time` or `dt` is asking for
  # different matrices, so those go to the engine.
  if (is.null(tipreds) && is.null(state) && identical(time, 0) && identical(dt, 0)) {
    if (is.null(constrained)) constrained <- .ctBackendConstrained(fit, samples)
    return(.ctBackendPopArraysFromFlat(constrained$flat, constrained$layout,
      .ctBackendSpec(fit), .ctBackendT0MeansCached(fit, constrained)))
  }
  layout <- .ctBackendSummaryLayout(fit)
  if (is.null(samples)) samples <- .ctBackendRawSamples(fit)
  # 'asymptotic' is each draw's own fixed point, found from the estimate's
  # (`.ctResolveState()` marks it so): one draw's matrices at another draw's
  # fixed point would leave out of the interval where that point is.
  if (identical(attr(state, "perdraw"), "asymptotic")) {
    state <- t(.ctContextAsymptoticStates(fit, samples, start = as.numeric(state),
      tipreds = tipreds, time = time, dt = dt))
  }
  flat <- .ctBackendParMatricesFlat(fit, t(samples), tipreds = tipreds, state = state,
    time = time, dt = dt)
  # The population covariance is the same at any predictor value or state, and
  # the random T0MEANS are read at predictors of zero, as every summary is.
  .ctBackendPopArraysFromFlat(flat, layout, .ctBackendSpec(fit),
    .ctBackendT0MeansPopulation(fit, .ctBackendRawFull(fit, samples), layout, flat))
}

# The initial latent covariance that individually varying T0MEANS carry, per
# draw: draws x nlatent x nlatent, or NULL where `pop_T0cov` holds it already
# or there is none.
#
# A population summary's T0cov is all of the initial variation in the latent
# states: T0VAR plus the population covariance of any random T0MEANS (Charles,
# 2026-11-07). Stan's T0cov and julia's augmented route hold that, because
# their filter starts from the population (the block is placed into T0cov,
# `_place_population_block!`). On the Laplace route the effects are
# coordinates and the filter starts each subject from its own T0MEANS, so the
# engine's T0cov is T0VAR alone -- the floor `T0VARredundancies()` leaves -- and
# the population block is added here, for summaries only: a subject's matrices
# and the filter keep the residual, or the block is counted twice.
#
# Every level's covariance is summed (nested ids), over the effects that are a
# latent T0MEANS cell's own parameter. Its state scale comes through the cells'
# own transforms by third-degree cubature, `mu +- sqrt(m) R e_j` for the
# symmetric root `R` of the effects' raw covariance: exact for the affine
# transforms T0MEANS takes, and the transform's spread otherwise. TI
# predictors are at zero.
.ctBackendT0MeansPopulation <- function(fit, full, layout, flat) {
  spec <- .ctBackendSpec(fit)
  if (is.null(spec$laplace)) return(NULL)
  nlatent <- spec$nlatent
  levels <- .ctBackendPopulationLevels(spec)
  table <- as.data.frame(spec$parameter_table, stringsAsFactors = FALSE)
  own <- table$matrix %in% "T0MEANS" & table$row <= nlatent & !is.na(table$parnumber)
  effects <- sort(intersect(unique(as.integer(table$parnumber[own])),
    unlist(lapply(levels, `[[`, "parnumber"))))
  if (!length(effects)) return(NULL)

  full <- if (is.matrix(full)) full else matrix(full, nrow = 1L)
  ndraws <- nrow(full)
  m <- length(effects)
  covariance <- array(0, c(ndraws, m, m))
  for (level in levels) {
    at <- match(effects, level$parnumber)
    present <- which(!is.na(at))
    if (!length(present)) next
    levelcov <- .ctBackendRawPopCovMatrix(layout, flat, level$matrix)
    covariance[, present, present] <- covariance[, present, present, drop = FALSE] +
      levelcov[, at[present], at[present], drop = FALSE]
  }
  # A draw whose covariance or raw values are not finite gets NA, as the
  # summaries' other non-finite draws do (their quantiles drop them); its
  # cubature points stay at the others' first draw so the engine sees finite
  # values. A draw along an unidentified correlation reaches coordinates of
  # several hundred, past where the 'z' construction's exponential overflows,
  # and one such draw of 1000 made eigen() stop the whole fit (the book's
  # quadratic trend model, seeds 5 and 6).
  usable <- apply(is.finite(covariance), 1L, all) & apply(is.finite(full), 1L, all)
  if (!any(usable)) return(array(NA_real_, c(ndraws, nlatent, nlatent)))
  # Only where there is a draw to replace: matrix() of no rows from a
  # non-empty vector warns, and every julia fit with random T0MEANS warned so.
  if (any(!usable)) full[!usable, ] <- matrix(full[which(usable)[1L], ],
    sum(!usable), ncol(full), byrow = TRUE)
  roots <- array(0, c(ndraws, m, m))
  for (draw in which(usable)) {
    roots[draw, , ] <- .ctSymRoot(matrix(covariance[draw, , ], m, m))
  }
  # Point 2j - 1 is effect direction j taken down, point 2j up.
  cells <- data.frame(matrix = "T0MEANS", row = seq_len(nlatent), col = 1L)
  values <- .ctBackendDisplacedValues(fit, ndraws, ncol(full), 2L * m,
    function(draws, set) {
      j <- (set + 1L) %/% 2L
      sign <- if (set %% 2L) -1 else 1
      point <- full[draws, , drop = FALSE]
      point[, effects] <- point[, effects, drop = FALSE] +
        sign * sqrt(m) * matrix(roots[draws, , j], nrow = length(draws), ncol = m)
      point
    }, .ctBackendCellPositions(cells, layout))
  # [draw, point, latent]: the points' rows are draw-fastest within each point.
  values <- array(values, c(ndraws, 2L * m, nlatent))
  deviation <- lapply(seq_len(nlatent), function(i) {
    latent <- matrix(values[, , i], ndraws, 2L * m)
    latent - rowMeans(latent)
  })
  out <- array(0, c(ndraws, nlatent, nlatent))
  for (i in seq_len(nlatent)) for (k in seq_len(i)) {
    out[, i, k] <- out[, k, i] <- rowMeans(deviation[[i]] * deviation[[k]])
  }
  out[!usable, , ] <- NA_real_
  out
}

# The fit's own block from its constrain cache, computed where a cache made
# before the cache kept it lacks it.
.ctBackendT0MeansCached <- function(fit, constrained) {
  if ("t0population" %in% names(constrained)) return(constrained$t0population)
  .ctBackendT0MeansPopulation(fit, .ctBackendRawFull(fit, constrained$samples),
    constrained$layout, constrained$flat)
}

# Each subject's raw vector before TI-predictor effects at every draw, for a
# fit whose random effects are coordinates: draws x subjects x parameters, the
# subjects those of `spec` (all of the fit's, or the ones `.ctBackendKalmanSpec`
# kept). Plausible values, as `ctSubjectPars(uncertainty = 'total')` gives:
# the effects drawn with the parameters where a sampled fit saved them, and
# otherwise each subject's values within a tenth of a posterior sd of its
# modes at each draw plus a draw from its conditional posterior
# (`ctsem_laplace_subject_values(conditional = TRUE)`).
# NULL for one draw, or a fit whose effects are filter states.
.ctBackendPlausibleValues <- function(fit, spec, samples, rows = NULL) {
  fitspec <- .ctBackendSpec(fit)
  if (is.null(fitspec$laplace) || nrow(samples) < 2L) return(NULL)
  module <- .ctJuliaModule(fitspec$project)
  objective <- .ctJuliaObjective(fit, layer = !.ctBackendHybridReports(fitspec))
  sampled <- identical(fit$sample$target, "joint") &&
    length(fit$sample$effect_mean) > 0L
  saved <- fit$sample$effects
  if (sampled && !is.null(saved) && !is.null(rows) &&
      nrow(saved) == nrow(.ctBackendRawSamples(fit))) {
    raw <- module$ctsem_laplace_subject_values(objective,
      .ctJuliaPut(as.matrix(samples)), .ctJuliaPut(as.matrix(saved[rows, , drop = FALSE])),
      ti_effects = FALSE)
  } else {
    if (sampled) message("This fit sampled its random effects, but their draws ",
      "are not on it, so each subject's matrices come from its Laplace posterior ",
      "about the mode at each draw. Sample with saveEffects=TRUE to report from ",
      "the draws.")
    raw <- module$ctsem_laplace_subject_values(objective,
      .ctJuliaPut(as.matrix(samples)), .ctJuliaNumericVector(fit$estimate$raw),
      conditional = TRUE, seed = sample.int(.Machine$integer.max, 1L),
      ti_effects = FALSE)
  }
  # A subject's vector holds the stated means and integrated missing TI
  # values' positions after the free parameters.
  raw <- array(as.numeric(.ctBackendJuliaValue(raw)),
    dim = c(nrow(samples), length(fitspec$subject_starts), .ctBackendSubjectWidth(fitspec)))
  subjects <- attr(spec, "laplaceSubjects")
  if (!is.null(subjects)) raw <- raw[, subjects, , drop = FALSE]
  .ctJuliaSubjectValuesFor(raw, fitspec, spec)
}

# Every draw's subject matrices from one engine call,
# `ctsem_kalman_subject_matrices`: each row of `samples` filtered as
# `.ctBackendKalmanRaw()` filters one, on the Laplace route at that draw's
# plausible values. NULL on a Laplace specification without plausible values,
# whose subject values the per-draw call takes from the fitted source.
.ctBackendSubjectMatricesAll <- function(spec, samples, plausible) {
  laplace <- !is.null(spec$laplace)
  if (laplace && is.null(plausible)) return(NULL)
  storage.mode(samples) <- "double"
  module <- .ctJuliaModule(spec$project)
  arguments <- list(.ctJuliaObjective(spec, layer = !.ctBackendHybridReports(spec)),
    .ctJuliaPut(as.matrix(samples)))
  if (laplace) {
    arguments$from_level <- 1L
    storage.mode(plausible) <- "double"
    arguments$subject_values <- .ctJuliaPut(plausible)
  }
  .ctBackendJuliaValue(do.call(module$ctsem_kalman_subject_matrices, arguments))
}

.ctBackendExtract <- function(object, subjectMatrices = FALSE, nsamples = "all",
  subjects = "all", ...) {
  samples <- .ctBackendRawSamples(object)
  rows <- seq_len(nrow(samples))
  if (!identical(nsamples, "all")) {
    wanted <- min(nrow(samples), as.integer(nsamples)[1L])
    rows <- round(seq(1, nrow(samples), length.out = wanted))
    samples <- samples[rows, , drop = FALSE]
  }
  # Subject matrices need the filter, not just the transforms: an individually
  # varying parameter is an augmented latent state, so a subject's value for it
  # is only known once that subject's data has been filtered and smoothed.
  #
  # A draw from a normal approximation can land somewhere the filter cannot go
  # -- a prior covariance the smoother's solve finds singular, say -- and one
  # such draw must not take the whole extract with it. `stan_constrainsamples()`
  # has always dropped inadmissable samples and reported the proportion; this
  # does the same, and drops them from the rest of the extract too, so every
  # array it returns is over the same surviving draws.
  subject <- NULL
  if (isTRUE(subjectMatrices)) {
    spec <- .ctBackendKalmanSpec(object, subjects = subjects)
    # Where the random effects are coordinates, each draw's subject matrices
    # are at that draw's plausible values: the population draw with the
    # subject's own uncertainty, as ctSubjectPars() reports. At the modes alone
    # a subject with little data would look as certain as the population.
    plausible <- .ctBackendPlausibleValues(object, spec, samples, rows)
    # Every draw in one engine call where it applies; a call a draw cost a
    # bridge round trip each, most of the time for 10,000 draws.
    batch <- .ctBackendSubjectMatricesAll(spec, samples, plausible)
    if (!is.null(batch)) {
      failed <- as.logical(batch$failed)
      firsterror <- batch$first_error
      flat <- batch$subject_matrices
    } else {
      computed <- lapply(seq_len(nrow(samples)), function(iteration) {
        # Only `subject_matrices` is read below, which `fields` does not gate --
        # it is assembled separately from the filter trace regardless of which
        # named arrays are requested. The bridge cannot marshal a zero-length
        # vector, so `fields` still needs one name; `subject_loglik` is the
        # smallest of the eight.
        scores <- try(.ctBackendKalmanRaw(spec, samples[iteration, ],
          subjectmatrices = TRUE, fields = "subject_loglik"), silent = TRUE)
        if (inherits(scores, "try-error")) scores else scores$subject_matrices
      })
      failed <- vapply(computed, inherits, logical(1L), "try-error")
      firsterror <- if (all(failed)) conditionMessage(attr(computed[[1L]], "condition"))
      if (!all(failed)) {
        flat <- array(NaN, dim = c(length(computed), dim(computed[[which(!failed)[1L]]])))
        for (iteration in which(!failed)) flat[iteration, , ] <- computed[[iteration]]
      }
    }
    # When no draw survives the cause is rarely the draws -- Julia missing, or
    # the engine failing -- so the first draw's own error says what it is.
    # "No admissable samples!?" sent a user without Julia looking at the fit.
    if (all(failed)) stop("None of the ", length(failed), " draws could be ",
      "evaluated. The first failed with: ", firsterror, call. = FALSE)
    if (any(failed)) {
      message(round(mean(failed) * 100, 1), "% of samples inadmissable")
      samples <- samples[!failed, , drop = FALSE]
      flat <- flat[!failed, , , drop = FALSE]
    }
    subject <- .ctBackendSubjectMatrices(spec, flat)
  }

  constrained <- .ctBackendConstrained(object, samples)
  arrays <- .ctBackendPopArrays(object, samples = samples, constrained = constrained, ...)
  popmeans <- .ctBackendPopMeanSamples(object, samples = samples)
  c(list(rawpars = samples, popmeans = popmeans$values,
    loglik = object$estimate$loglik, gradient = object$optim$gradient,
    subject_loglik = object$estimate$subject_loglik),
    .ctBackendPopulationArrays(constrained), arrays, subject)
}

.ctBackendNameMatrices <- function(out, model) {
  latent <- model$latentNames
  manifest <- model$manifestNames
  tdpred <- model$TDpredNames
  setnames <- function(name, rows, cols) {
    if (is.null(out[[name]]) || !length(dim(out[[name]]))) return(invisible(NULL))
    if (length(rows) == nrow(out[[name]]) && length(cols) == ncol(out[[name]])) {
      dimnames(out[[name]]) <<- list(rows, cols)
    } else if (length(rows) == nrow(out[[name]])) {
      rownames(out[[name]]) <<- rows
    }
    invisible(NULL)
  }
  for (name in c("DRIFT", "DIFFUSION", "DIFFUSIONcov", "T0VAR", "T0cov",
    "asymDIFFUSIONcov", "JAx")) setnames(name, latent, latent)
  for (name in c("MANIFESTVAR", "MANIFESTcov", "Jy")) setnames(name, manifest, manifest)
  setnames("LAMBDA", manifest, latent)
  if (length(tdpred)) setnames("TDPREDEFFECT", latent, tdpred)
  for (name in c("T0MEANS", "CINT", "asymCINT")) setnames(name, latent, "")
  setnames("MANIFESTMEANS", manifest, "")
  out
}


# Shared summary-matrix collapse ---------------------------------------------
#
# Factored out of `ctSummaryMatrices.ctStanFit()` unchanged so that the Stan
# and Julia backends collapse identical inputs with identical code. Anything
# that changes about how ctsem summarises system matrices changes here, once.

# The correlation matrix the summaries report beside each covariance.
.ctCovCorrelations <- c(T0cov = "T0cor", DIFFUSIONcov = "DIFFUSIONcor",
  MANIFESTcov = "MANIFESTcor", asymDIFFUSIONcov = "asymDIFFUSIONcor")

# summary()'s table of the matrices, as both backends build it: the
# covariance matrices' own cells are left out (their covariances are there),
# and a correlation matrix's diagonal, one by definition, and upper triangle,
# which repeats the lower.
.ctSummaryParmatricesRows <- function(d) {
  correlation <- d$matrix %in% .ctCovCorrelations & d$row <= d$col
  d[!d$matrix %in% c("DIFFUSION", "T0VAR") & !correlation, , drop = FALSE]
}

# The sentence summary() puts under popmeans where T0VAR, DIFFUSION or
# MANIFESTVAR has a free off-diagonal parameter (`names`, each in `matrices`):
# such a parameter is a coordinate of the covariance's construction -- under
# covmattransform 'z' an entry of a matrix logarithm, the correlation's Fisher
# z only for two variables -- and reads as a correlation without being one:
# an estimate near zero is not a covariance near zero, though a parameter
# fixed at zero is a zero covariance. NULL where there is none.
.ctCovParameterNote <- function(names, matrices) {
  if (!length(names)) return(NULL)
  cors <- c(T0VAR = "T0cor", DIFFUSION = "DIFFUSIONcor",
    MANIFESTVAR = "MANIFESTcor")
  cors <- cors[names(cors) %in% matrices]
  paste0(" Off-diagonal covariance parameters (", paste(names, collapse = ", "),
    ") are not correlations; ", paste(cors, collapse = ", "), " under System ",
    "Matrices, or ctSummaryMatrices(), ", if (length(cors) > 1L) "give" else
    "gives", " the correlations. With three or more variables an estimate ",
    "near 0 does not show a correlation near 0.")
}

# Each draw's correlations from its covariance, draws x k x k: NA where a
# variance is zero or not finite, so a process without noise reads as having
# no correlation rather than as NaN.
.ctDrawCorrelations <- function(covariance) {
  n <- dim(covariance)[1L]
  k <- dim(covariance)[2L]
  sd <- matrix(sqrt(pmax(vapply(seq_len(k), function(i) covariance[, i, i],
    numeric(n)), 0)), n, k)
  out <- covariance
  for (i in seq_len(k)) for (j in seq_len(k)) {
    scale <- sd[, i] * sd[, j]
    out[, i, j] <- ifelse(is.finite(scale) & scale > 0,
      covariance[, i, j] / scale, NA_real_)
  }
  out
}

# `jacobians` adds the drift's and the measurement's Jacobians at the
# evaluation point, `JAx` and `Jy`, where the draws carry them (julia):
# ctSummaryMatrices() reports them, summary()'s table does not, since for a
# linear model they repeat DRIFT and LAMBDA. `dtDRIFT` exponentiates JAx
# wherever the draws carry it, as ctDiscretePars() does: the transition of the
# model linearised at the evaluation point, which is expm(DRIFT * t) for a
# linear model and not, for a cell nonlinear in the state, expm of DRIFT's
# value there.
#
# `exact`, `list(at =, raw =)`, puts the median where it is known in place of
# the draws' (`.ctExactMedians()`): `at` the arrays at the estimate, one draw
# deep, `raw` the draws' raw parameters where they are symmetric about it
# (`.ctFitCentredDraws()`). Callers pass it only when `calcfunc` takes the
# median.
.ctSummaryMatricesFromArrays <- function(e, continuoustime, latentNames, manifestNames,
  TDpredNames, calcfunc = quantile, calcfuncargs = list(probs = 0.5), timeinterval = 1,
  binaryNames = NULL, jacobians = FALSE, exact = NULL) {
  build <- function(x) .ctSummaryArrays(x, continuoustime = continuoustime,
    latentNames = latentNames, manifestNames = manifestNames,
    TDpredNames = TDpredNames, timeinterval = timeinterval,
    binaryNames = binaryNames, jacobians = jacobians)
  if (!is.null(exact)) exact$at <- build(exact$at)
  .ctCollapseArrays(build(e), calcfunc, calcfuncargs, exact)
}

# The model's matrices for each draw, draws x rows x cols, trimmed to the
# processes and labelled as ctSummaryMatrices() reports them, with dtDRIFT and
# each covariance's correlations computed draw by draw. `.ctCollapseArrays()`
# summarises them, and ctCalcPerDraw() hands a user's function one draw of them.
.ctSummaryArrays <- function(e, continuoustime, latentNames, manifestNames,
  TDpredNames, timeinterval = 1, binaryNames = NULL, jacobians = FALSE) {

  mats <- .ctMatricesList()
  mats <- c(names(mats$base), names(mats$asymptotic), names(mats$extra),
    names(mats$julia), if (isTRUE(jacobians)) c("JAx", "Jy"))
  if (isTRUE(continuoustime)) {
    d <- list(DRIFT = if (!is.null(e$pop_JAx)) e$pop_JAx else e$pop_DRIFT)
    dd <- ctDiscreteParsDrift(d, timeinterval, impulseType = 'unit', standardise = FALSE,
      cov = FALSE, quiet = TRUE)
    e$pop_dtDRIFT <- array(dd, dim = dim(dd)[-2:-3])
    mats <- c(mats, "dtDRIFT")
  }
  # Each covariance's correlations, draw by draw and then collapsed, so their
  # intervals are the correlation's own: cov2cor of a collapsed covariance is
  # no draw's correlation (-0.53 on the README's first example, against a
  # mean over draws of -0.528). The off-diagonal parameters of T0VAR,
  # DIFFUSION and MANIFESTVAR are coordinates of the construction, not these.
  for (name in names(.ctCovCorrelations)) {
    covariance <- e[[paste0("pop_", name)]]
    if (length(dim(covariance)) != 3L) next
    e[[paste0("pop_", .ctCovCorrelations[[name]])]] <-
      .ctDrawCorrelations(covariance)
    mats <- c(mats, .ctCovCorrelations[[name]])
  }

  out <- list()
  for (matname in mats) {
    a <- e[[paste0("pop_", matname)]]
    if (length(dim(a)) != 3L) next
    dimnames(a) <- NULL
    out[[matname]] <- a
  }
  rows <- function(a) dim(a)[2L]
  cut <- function(a, r, c) a[, r, c, drop = FALSE]

  if (rows(out$T0MEANS) > rows(out$CINT)) { # then intoverpop used...
    nlatent <- rows(out$CINT)
    keep <- seq_len(nlatent)
    out$T0MEANS <- cut(out$T0MEANS, keep, 1L)
    out$DRIFT <- cut(out$DRIFT, keep, keep)
    out$T0VAR <- cut(out$T0VAR, keep, keep)
    out$T0cov <- cut(out$T0cov, keep, keep)
    if (!is.null(out$T0cor)) out$T0cor <- cut(out$T0cor, keep, keep)
    # The carriers' rows of the transition are constant states and their
    # columns the effects they carry, so the processes' own block is the
    # transition of DRIFT's block, as DRIFT's block is the processes' drift.
    for (name in intersect(c("dtDRIFT", "JAx"), names(out))) {
      out[[name]] <- cut(out[[name]], keep, keep)
    }
    if (!is.null(out$Jy)) out$Jy <- cut(out$Jy, seq_len(rows(out$Jy)), keep)
  }

  ln <- latentNames
  mn <- manifestNames
  tdn <- TDpredNames
  label <- function(name, r, c) {
    a <- out[[name]]
    if (is.null(a)) return()
    if (!is.null(r) && length(r) != dim(a)[2L]) return()
    if (!is.null(c) && length(c) != dim(a)[3L]) return()
    dimnames(a) <- list(NULL, r, c)
    out[[name]] <<- a
  }
  for (name in c("dtDRIFT", "JAx", "DRIFT", "DIFFUSIONcov", "DIFFUSION", "T0cov",
    "asymDIFFUSIONcov", "T0VAR", "T0cor", "DIFFUSIONcor", "asymDIFFUSIONcor")) {
    label(name, ln, ln)
  }
  label("Jy", mn, ln)
  label("CINT", ln, NULL)
  label("MANIFESTMEANS", mn, NULL)
  label("T0MEANS", ln, NULL)
  label("LAMBDA", mn, ln)
  for (name in c("MANIFESTVAR", "MANIFESTcov", "MANIFESTcor")) label(name, mn, mn)
  if (!is.null(e$pop_TDPREDEFFECT)) label("TDPREDEFFECT", ln, tdn)
  if (length(binaryNames)) label("ASYMPTOTES", binaryNames, c('lower', 'upper'))
  label("RESPONSE", mn, c('halfwidth', 'power'))
  label("WIENER", mn, .ctWienerColumns)

  out$MANIFESTVAR <- NULL
  out
}

# Each array of draws (draws x ...) collapsed over its draws by `calcfunc`,
# keeping its labels; `exact` as for `.ctSummaryMatricesFromArrays()`, its
# `at` arrays matching these by name.
.ctCollapseArrays <- function(arrays, calcfunc, calcfuncargs, exact = NULL) {
  out <- list()
  for (name in names(arrays)) {
    draws <- arrays[[name]]
    if (length(dim(draws)) < 2L || !prod(dim(draws)[-1L])) next
    args <- calcfuncargs
    args$collapsemargin <- 1
    args$collapsefunc <- calcfunc
    args$na.rm <- TRUE
    args$inarray <- draws
    value <- try(array(do.call(ctCollapse, args), dim = dim(draws)[-1L],
      dimnames = dimnames(draws)[-1L]), silent = TRUE)
    if (inherits(value, "try-error")) next
    at <- exact$at[[name]]
    if (!is.null(at) && length(at) == length(value)) {
      known <- .ctExactMedians(matrix(draws, nrow = dim(draws)[1L]), exact$raw,
        as.numeric(at))
      value[!is.na(known)] <- known[!is.na(known)]
    }
    out[[name]] <- value
  }
  out
}

# The population covariance (`popcov`, natural scale) and correlation
# (`rawpopcorr`) matrices among the draws' arrays `e`, each level's
# (`<name>.<level>`), collapsed as the model matrices are and named by
# parameter. Shared by both backends: a stan fit's ctExtract() carries both under
# these names. `exact` as for `.ctSummaryMatricesFromArrays()`.
.ctSummaryPopulationMatrices <- function(e, calcfunc, calcfuncargs, exact = NULL) {
  .ctCollapseArrays(.ctPopulationArrays(e), calcfunc, calcfuncargs, exact)
}

.ctPopulationArrays <- function(e) {
  out <- list()
  for (name in grep("^(popcov|rawpopcorr)(\\..+)?$", names(e), value = TRUE)) {
    draws <- e[[name]]
    if (length(dim(draws)) == 3L && prod(dim(draws)[-1L])) out[[name]] <- draws
  }
  out
}

# Where a median is known without the draws' noise. An optimised fit's draws
# from the normal at its estimate are symmetric about it in every raw
# coordinate, so a quantity that is a monotone function of one coordinate --
# a single parameter on its own scale, its exponential, its square where the
# parameter keeps one sign -- has its median exactly at the estimate's value. `values` are draws x quantities
# (rows the draws of `raw`), `at` the quantities at the estimate; returned is
# `at` where so and NA elsewhere. Monotone is read off the draws: ordered by
# the coordinate, the quantity never turns. One that also moves with any other
# coordinate turns somewhere among a few hundred draws. With `raw` NULL, all NA.
.ctExactMedians <- function(values, raw, at) {
  values <- as.matrix(values)
  out <- rep(NA_real_, ncol(values))
  if (is.null(raw) || nrow(values) != nrow(raw) || length(at) != ncol(values) ||
      nrow(values) < 3L) return(out)
  n <- nrow(raw)
  sub <- seq_len(min(n, 500L))
  ranked <- apply(raw[sub, , drop = FALSE], 2L, rank)
  moving <- which(apply(ranked, 2L, function(r) length(unique(r)) > 1L))
  if (!length(moving)) return(out)
  orders <- list()
  for (k in seq_len(ncol(values))) {
    v <- values[, k]
    if (!is.finite(at[k]) || !all(is.finite(v)) || length(unique(v[sub])) < 2L) next
    rho <- suppressWarnings(abs(stats::cor(rank(v[sub]), ranked[, moving, drop = FALSE])))
    if (!isTRUE(max(rho, na.rm = TRUE) > 0.999)) next
    best <- as.character(moving[which.max(rho)])
    if (is.null(orders[[best]])) orders[[best]] <- order(raw[, as.integer(best)])
    step <- diff(v[orders[[best]]])
    if (all(step >= 0) || all(step <= 0)) out[k] <- at[k]
  }
  out
}

# The fit's raw draws where every coordinate is symmetric about its estimate:
# an optimised julia fit whose draws are the normal there (`draws = 'normal'`:
# uncertainty 'hessian', 'opg' or 'sandwich'). NULL for a sampled fit, for
# draws reweighted or resampled ('checked', 'is', 'bootstrap'), and on stan.
.ctFitCentredDraws <- function(fit, samples) {
  if (!.ctFitIsJulia(fit) || !is.null(fit$sample)) return(NULL)
  if (!identical(fit$uncertainty$settings$draws, "normal")) return(NULL)
  raw <- .ctFitEstimateRaw(fit)
  if (is.null(raw) || !is.matrix(samples) || nrow(samples) < 3L ||
      ncol(samples) != ncol(raw)) return(NULL)
  samples
}

# Whether a ctSummaryMatrices() collapse takes the median, where
# `.ctExactMedians()` applies.
.ctIsMedian <- function(calcfunc, calcfuncargs) {
  identical(calcfunc, stats::median) || (identical(calcfunc, stats::quantile) &&
    length(calcfuncargs$probs) == 1L &&
    isTRUE(all.equal(as.numeric(calcfuncargs$probs), 0.5)))
}

# The model's arrays and population arrays at `samples` (NULL: the fit's
# draws), with the raw draws they come from.
.ctBackendDrawArrays <- function(fit, samples = NULL, ...) {
  constrained <- .ctBackendConstrained(fit, samples)
  list(e = .ctBackendPopArrays(fit, samples = samples, constrained = constrained, ...),
    population = .ctBackendPopulationArrays(constrained),
    raw = constrained$samples)
}

.ctBackendSummaryMatrices <- function(fit, calcfunc = quantile,
  calcfuncargs = list(probs = 0.5), timeinterval = 1, ...) {
  model <- .ctBackendModel(fit)
  collapse <- function(arrays, calcfunc, calcfuncargs, point = NULL, raw = NULL) {
    exact <- function(at) if (!is.null(raw)) list(at = at, raw = raw)
    c(.ctSummaryMatricesFromArrays(arrays$e, continuoustime = model$continuoustime,
      latentNames = model$latentNames, manifestNames = model$manifestNames,
      TDpredNames = model$TDpredNames, calcfunc = calcfunc,
      calcfuncargs = calcfuncargs, timeinterval = timeinterval,
      binaryNames = model$manifestNames[model$manifesttype %in% 1], jacobians = TRUE,
      exact = exact(point$e)),
      .ctSummaryPopulationMatrices(arrays$population, calcfunc, calcfuncargs,
        exact = exact(point$population)))
  }
  draws <- .ctBackendDrawArrays(fit, NULL, ...)
  # The matrices at the estimate, unrounded, where the fit has one, beside the
  # summary of its draws; and the median taken from them where it is exact.
  raw <- .ctFitEstimateRaw(fit)
  point <- if (!is.null(raw)) .ctBackendDrawArrays(fit, raw, ...)
  centred <- if (!is.null(point) && .ctIsMedian(calcfunc, calcfuncargs))
    .ctFitCentredDraws(fit, draws$raw)
  out <- collapse(draws, calcfunc, calcfuncargs, point, centred)
  if (!is.null(point)) out$estimate <- collapse(point, mean, list())
  out
}

# A fit's estimate as a one-row matrix of raw parameters, or NULL where it has
# none: an optimised fit's. A sampled fit's `raw` is the median of its raw
# draws, which is no estimate. ctSummaryMatrices() and ctDiscretePars() report
# their `estimate` from this, on both backends, so the two give the same point.
.ctFitEstimateRaw <- function(fit) {
  if (inherits(fit, "ctStanFit")) {
    if (length(fit$stanfit$stanfit@sim) == 0L && length(fit$stanfit$rawest)) {
      return(matrix(as.numeric(fit$stanfit$rawest), nrow = 1L))
    }
    return(NULL)
  }
  if (is.null(fit$sample) && length(fit$estimate$raw)) {
    return(matrix(as.numeric(fit$estimate$raw), nrow = 1L))
  }
  NULL
}

# The population arrays at that estimate, one draw deep, as ctExtract() gives
# them over the draws; NULL where the fit has no estimate. `state` as
# ctExtract()'s, resolved. A stan fit's leave out `popcov`, which stan
# simulates at each point: two calls gave covariances 0.35 apart, which is no
# estimate.
.ctFitEstimateArrays <- function(fit, state = NULL) {
  raw <- .ctFitEstimateRaw(fit)
  if (is.null(raw)) return(NULL)
  if (inherits(fit, "ctStanFit")) {
    e <- stan_constrainsamples(sm = fit$stanmodel, standata = fit$standata,
      samples = raw, cores = 1L, savescores = FALSE, savesubjectmatrices = FALSE,
      dokalman = FALSE, quiet = TRUE)
    e$popcov <- NULL
    return(e)
  }
  .ctBackendPopArrays(fit, samples = raw,
    constrained = .ctBackendConstrained(fit, raw), state = state)
}


# Fixed effects on the transformed scale --------------------------------------
#
# Each free raw parameter is defined by a transform into one or more model
# matrix cells, so the transformed value of raw parameter j *is* the value the
# engine wrote into a cell that j occupies. Reading it back is therefore exact
# and needs no second implementation of the transform; the only choice is which
# cell to read when a parameter is shared across several, and any of them gives
# the same number by construction.

# Jacobian blocks are derivatives of the model matrices, not model matrices, so
# a cell in one of these never reports a parameter's own value.
.ctBackendJacobianMatrices <- c("JAx", "Jy", "Jtd")

# The model-matrix cell whose value *is* each free parameter's population value.
#
# For most parameters that is the first cell the parameter occupies. An
# `intoverpop` random effect is the exception, and not a rare one: ctsem
# represents such a parameter as a carrier latent state, so the cell the
# parameter itself occupies is `T0MEANS[k]` -- the *raw* value, carrying none of
# the parameter's transform -- while the transform lives in whichever model
# matrix reads `state[k]`. Reading the carrier cell reports a raw number where
# the transformed one belongs: a random-effects CINT parameter came back ten
# times too small, its `10*param` transform missing. Stan resolves the same
# ambiguity the same way, following its `pr2` reference from the parameter's own
# matsetup row to the state-dependent one before applying `tform`.
.ctBackendFreeParameterCells <- function(fit) {
  spec <- .ctBackendSpec(fit)
  table <- as.data.frame(spec$parameter_table, stringsAsFactors = FALSE)
  free <- .ctBackendOwnRows(table[!is.na(table$parnumber), , drop = FALSE])
  free <- free[order(free$parnumber), , drop = FALSE]

  nlatent <- spec$nlatent
  carrier <- if (is.null(nlatent)) rep(FALSE, nrow(free)) else {
    free$matrix %in% "T0MEANS" & free$row > nlatent
  }
  if (any(carrier)) {
    blank <- function(x) if (is.null(x)) rep("", nrow(table)) else replace(x, is.na(x), "")
    expressions <- paste(blank(table$predicttransform), blank(table$updatetransform),
      blank(table$tdtransform))
    reportable <- !table$matrix %in% .ctBackendJacobianMatrices
    references <- paste0("state[", free$row, "]")
    for (index in which(carrier)) {
      candidates <- which(reportable & grepl(references[index], expressions, fixed = TRUE))
      if (!length(candidates)) next
      free[index, c("matrix", "row", "col")] <- table[candidates[1L], c("matrix", "row", "col")]
    }
  }
  # The population sd / correlation parameters `.ctJuliaAugmentRandomEffects`
  # appends are free parameters too, but they belong in the random-effects
  # sections rather than among the fixed effects -- as they do for Stan, whose
  # `popmeans` covers only `nparams`.
  free$randomeffect <- free$parnumber %in% .ctBackendRandomEffectParameters(spec)
  # A stated population mean (R/ctFixedPopMeans.R) is a cell a subject's
  # parameters read, and not an estimate.
  free$stated <- free$parnumber %in% spec$anchors$index
  free
}

.ctBackendRandomEffectParameters <- function(spec) {
  effects <- spec$random_effects
  if (is.null(effects) || !length(effects) || !nrow(effects)) return(integer())
  as.integer(effects$parameter)
}

# One row per parameter number of a parameter table: the cell that names the
# parameter, else the first that reads it. A cell written as an expression of
# a later matrix's cell -- a LAMBDA reading `DRIFT[1,1]` -- is composed into a
# transform of that cell's parameter, unnamed, and sits before the cell itself:
# taken first, it labelled the drift `param2` and reported the loading's value
# as the drift's.
.ctBackendOwnRows <- function(table) {
  table <- table[order(is.na(table$param)), , drop = FALSE]
  table[!duplicated(table$parnumber), , drop = FALSE]
}

# A parameter's own name, or `paramN` when the model gave the cell none.
#
# Four places wanted this rule and had three spellings of it, differing only in
# where the number came from -- `parnumber` here and in the raw-label table,
# `re_index` at a Laplace level. Same rule, one place.
.ctBackendParamLabel <- function(param, number) {
  label <- as.character(param)
  unnamed <- is.na(label)
  label[unnamed] <- paste0("param", as.integer(number)[unnamed])
  label
}

.ctBackendParameterNames <- function(cells) {
  .ctBackendParamLabel(cells$param, cells$parnumber)
}

# The value of every parameter's population cell, for a whole matrix of raw
# vectors: nsamples x nrow(cells). One engine call, whatever the sample count.
.ctBackendPopCellValues <- function(fit, samples, cells, layout, ...) {
  # Only these cells' rows cross the bridge. Callers ask for a handful of cells
  # out of the eighty-odd a model has, and the whole array used to come back
  # every time: five nodes of the random-effect quadrature spent 3.7 s
  # transferring 3.3 MB to keep 66 KB of it.
  flat <- .ctBackendParMatricesFlat(fit, t(samples),
    rows = .ctBackendCellPositions(cells, layout), ...)
  values <- t(flat)
  colnames(values) <- .ctBackendParameterNames(cells)
  values
}

# The flat positions `rows` of the parameter matrices at `nsets` displaced
# copies of `ndraws` raw vectors of `npar` entries: an (nsets x ndraws) x rows
# matrix, set by set with the draws in order within each, as one call over
# the stacked copies returns it. `displace(draws, set)` returns set `set`'s
# copies of the vectors `draws`, a row each.
#
# The random-effect quadrature, the TI linearisation and the T0MEANS cubature
# each read the matrices at displaced copies of every draw, and one call
# carries them all, because a call costs a round trip whatever it carries.
# But each copy is a whole raw vector, so stacked at once they cost draws x
# parameters x sets: 32,000 draws of 476 parameters, linearised for 54 TI
# predictors, staged 13 GB three times over (the copies, their stack, its
# transpose), and Julia died receiving them. So the copies go in blocks of
# draws, as many as keep a block's stack near `.ctBackendStackBytes()`; an
# ordinary sample is one block. The engine evaluates each column alone, so the
# values do not depend on the blocks.
.ctBackendStackBytes <- function() 64 * 2^20

.ctBackendDisplacedValues <- function(fit, ndraws, npar, nsets, displace, rows) {
  perblock <- max(1L, floor(.ctBackendStackBytes() / (8 * npar * nsets)))
  out <- matrix(NA_real_, nsets * ndraws, length(rows))
  for (first in seq(1L, ndraws, by = perblock)) {
    draws <- first:min(ndraws, first + perblock - 1L)
    stacked <- do.call(rbind, lapply(seq_len(nsets), function(set)
      displace(draws, set)))
    values <- .ctBackendParMatricesFlat(fit, t(stacked), rows = rows)
    rm(stacked)
    for (set in seq_len(nsets)) {
      out[(set - 1L) * ndraws + draws, ] <-
        t(values[, (set - 1L) * length(draws) + seq_along(draws), drop = FALSE])
    }
  }
  out
}

# Where each cell sits in the flat parameter-matrix column.
.ctBackendCellPositions <- function(cells, layout) {
  index <- match(cells$matrix, layout$matrix)
  layout$offset[index] + (cells$col - 1L) * layout$nrow[index] + cells$row
}

.ctBackendPopCellsFromFlat <- function(flat, cells, layout) {
  values <- t(flat[.ctBackendCellPositions(cells, layout), , drop = FALSE])
  colnames(values) <- .ctBackendParameterNames(cells)
  values
}

.ctBackendPopMeanSamples <- function(fit, samples = NULL, ...) {
  if (!length(list(...))) {
    constrained <- .ctBackendConstrained(fit, samples)
    cells <- constrained$cells[!constrained$cells$randomeffect &
      !(constrained$cells$stated %in% TRUE), , drop = FALSE]
    return(list(
      values = .ctBackendPopCellsFromFlat(constrained$flat, cells, constrained$layout),
      parnumber = as.integer(cells$parnumber)))
  }
  cells <- .ctBackendFreeParameterCells(fit)
  cells <- cells[!cells$randomeffect & !(cells$stated %in% TRUE), , drop = FALSE]
  layout <- .ctBackendSummaryLayout(fit)
  if (is.null(samples)) samples <- .ctBackendRawSamples(fit)
  values <- .ctBackendPopCellValues(fit, samples, cells, layout, ...)
  list(values = values, parnumber = as.integer(cells$parnumber))
}

# Convergence diagnostics for a matrix of draws, or NULL when there are none to
# have.
#
# `rstan::monitor()` rather than a second implementation, because that is the
# function `summary.ctStanFit()` already reports the stan backend's `n_eff` and
# `Rhat` with (`rawpopcorr` and `tipreds` there call it directly, and
# `summary(stanfit)` supplies the same two names for the rest). Sharing it is
# what makes a column called `Rhat` mean the same quantity on both backends
# rather than two things spelled alike: `Rhat` is the rank-normalised split
# R-hat of Vehtari et al. (2021) and `n_eff` the split-chain effective sample
# size, whichever backend produced the draws.
#
# `values` is draws x quantities with the rows chain-major -- chain 1's draws,
# then chain 2's -- which is the layout `estimate$rawposterior` carries and
# everything derived from it inherits. Getting that wrong would not error; it
# would report R-hat over an interleaved mixture, which is always reassuring.
#
# Only a genuine sample gets these. An optimised fit's `rawposterior` holds
# draws from a covariance fitted around the mode, and there is no such thing as
# a between-chain variance for those -- which is why `summary.ctStanFit()` drops
# the same two columns under `optimize`.
#' @keywords internal
.ctBackendDrawDiagnostics <- function(values, chains) {
  if (is.null(values) || !length(dim(values))) return(NULL)
  # Chains of different lengths, one count each: rstan's monitor needs one
  # length, so the engine's diagnostics, which weight each chain by its
  # length (`ctsem_sample_diagnostics`), take them instead.
  lengths <- suppressWarnings(as.integer(chains))
  if (length(lengths) > 1L && length(unique(lengths)) > 1L) {
    if (anyNA(lengths) || any(lengths < 4L) || sum(lengths) != nrow(values)) {
      return(NULL)
    }
    d <- try(.ctJuliaCall("ContinuousTimeSEM.ctsem_sample_diagnostics",
      .ctJuliaPut(t(values)), lengths), silent = TRUE)
    if (inherits(d, "try-error")) return(NULL)
    return(data.frame(n_eff = as.numeric(d$ess), Rhat = as.numeric(d$rhat),
      row.names = colnames(values), check.names = FALSE))
  }
  chains <- if (length(lengths) > 1L) length(lengths) else lengths[1L]
  if (is.na(chains) || chains < 1L) return(NULL)
  total <- nrow(values)
  if (total < 1L || total %% chains != 0L) return(NULL)
  perchain <- total %/% chains
  # rstan's split diagnostics halve each chain, so four draws is the least that
  # produces a number rather than an NA.
  if (perchain < 4L) return(NULL)
  quantities <- ncol(values)
  if (is.null(quantities) || quantities < 1L) return(NULL)
  sims <- array(as.numeric(values), dim = c(perchain, chains, quantities))
  dimnames(sims) <- list(NULL, NULL, colnames(values))
  monitored <- try(suppressWarnings(
    rstan::monitor(sims, warmup = 0, print = FALSE)), silent = TRUE)
  if (inherits(monitored, "try-error")) return(NULL)
  data.frame(n_eff = as.numeric(monitored[, "n_eff"]),
    Rhat = as.numeric(monitored[, "Rhat"]),
    row.names = colnames(values), check.names = FALSE)
}

# Mean / sd / quantiles of a sample matrix, in Stan's summary column order, with
# `n_eff` and `Rhat` in Stan's place when the draws are a Hamiltonian sample and
# `chains` says how they are grouped. Base R for the moments: with one
# point-estimate "sample" there is nothing to monitor. `at`, the same
# quantities at the optimiser's estimate (one row), is the `50%` of each that
# `.ctExactMedians()` finds exact, given `raw`, the draws' raw parameters
# where they are symmetric about the estimate (`.ctFitCentredDraws()`).
.ctBackendSampleSummary <- function(values, z = FALSE, chains = NULL,
  at = NULL, raw = NULL) {
  if (nrow(values) < 2L) {
    return(data.frame(mean = as.numeric(values[1L, ]), row.names = colnames(values)))
  }
  probs <- c(.025, .5, .975)
  quantiles <- t(apply(values, 2L, stats::quantile, probs = probs, na.rm = TRUE))
  out <- data.frame(mean = colMeans(values, na.rm = TRUE),
    sd = apply(values, 2L, stats::sd, na.rm = TRUE),
    quantiles, check.names = FALSE, row.names = colnames(values))
  colnames(out) <- c("mean", "sd", "2.5%", "50%", "97.5%")
  # Before `z`, so the column order is Stan's: the moments, the interval, the
  # diagnostics, then the derived z.
  diagnostics <- if (is.null(chains)) NULL else
    .ctBackendDrawDiagnostics(values, chains)
  if (!is.null(diagnostics)) {
    out$n_eff <- diagnostics$n_eff
    out$Rhat <- if (isFALSE(attr(chains, "rhat"))) NA_real_ else diagnostics$Rhat
  }
  if (!is.null(raw) && !is.null(at) && length(at) &&
      ncol(as.matrix(at)) == ncol(values)) {
    at <- as.matrix(at)
    at <- if (!is.null(colnames(at)) && !is.null(colnames(values)) &&
        all(colnames(values) %in% colnames(at))) at[1L, colnames(values)] else at[1L, ]
    known <- .ctExactMedians(values, raw, as.numeric(at))
    out[["50%"]][!is.na(known)] <- known[!is.na(known)]
  }
  # A quantity with no posterior spread has no z, rather than an enormous one.
  # Two things land here with an exactly zero sd and both want this: a
  # structurally determined report (in a `poprank` fit the correlation between
  # a regressed effect and its only basis effect is 1 by construction), and a
  # parameter whose direction carried no curvature and was projected out of the
  # Hessian before inversion. Dividing by zero gave `z` = 2.7e16 for the first
  # and a confident-looking number for the second.
  if (isTRUE(z)) out$z <- ifelse(out$sd > 0, out$mean / out$sd, NA_real_)
  out
}

# Reported quantities the covariance has no width for at all.
#
# `.ctBackendIntervalCheck()` measures which raw coordinates lie in the
# directions `ctOptimCovFromHessian()` projected out before inverting, and
# those get almost none of the variance that is left -- a tight interval and a
# large z on a coordinate the likelihood does not distinguish. The numbers are
# not merely uncertain, they are an artefact of the projection, so they are
# reported as NA rather than printed.
#
# Only for a fit whose draws come from that inverse. A Hamiltonian sample's
# spread is its chains' and owes nothing to a projection; there the same
# geometry shows up as R-hat, which is already reported, and blanking those
# columns would throw a real diagnostic away. `chains` is what tells the two
# apart, and it is the same test the rest of this file uses.
.ctBackendNoWidthCoordinates <- function(fit, chains) {
  if (!is.null(chains)) return(character())
  named <- fit$uncertainty$intervalcheck$unidentified
  if (is.null(named)) return(character())
  as.character(named)
}

# Whether each row of a reported table is one of those coordinates.
#
# The two vocabularies again (see `.ctIdentifyPartition`): the raw vector calls
# it `popsd_diff_eta1` and `rawcor_a__b`, a summary table calls the same thing
# `diff_eta1` and `a__b`, and a multilevel Laplace fit puts the level on the
# end of the raw name and in the section heading instead. So the prefix and the
# level are supplied by the caller and the row name is what is matched.
.ctBackendNoWidthRows <- function(nowidth, rows, prefix = "", level = NULL) {
  if (!length(nowidth) || !length(rows)) return(logical(length(rows)))
  suffix <- if (is.null(level)) "" else paste0(".", as.character(level))
  paste0(prefix, rows, suffix) %in% nowidth
}

# Which of a set of reported quantities have no width, by the same rule asked
# of the quantity rather than of a coordinate. `values` holds them at the
# estimate displaced along each raw coordinate in turn (`.ctBackendDisplaced()`),
# 2p x m: up along each of the p coordinates, then down. A quantity's share of
# the directions left out of the covariance (`directions`, p x k) is the
# squared length of its gradient there over its whole squared length. For one
# coordinate's own transform that is the coordinate's share, so a DRIFT cell
# and the parameter it holds get one answer. A quantity that reads several
# coordinates and does not change along those directions, such as the variance
# a loading and a process sd make together, has a width and keeps it.
#
# A change below 1e-9 of the largest value is rounding: a covariance's zero
# cells have one. `values` NULL (no such table) is no quantity.
.ctBackendNoWidthValues <- function(values, directions, bar = .ctNullMassBar()) {
  if (is.null(values) || is.null(directions)) return(FALSE)
  p <- nrow(directions)
  up <- values[seq_len(p), , drop = FALSE]
  down <- values[p + seq_len(p), , drop = FALSE]
  change <- up - down
  size <- abs(values[is.finite(values)])
  change[is.finite(change) & abs(change) <= 1e-9 * max(size, 0)] <- 0
  whole <- colSums(change^2)
  held <- colSums(crossprod(directions, change)^2)
  (whole > 0 & held >= bar * whole) %in% TRUE
}

# The constrain step at the estimate displaced by `step` raw units, up along
# each raw coordinate and then down, for `.ctBackendNoWidthValues()`: NULL
# for a fit whose reported intervals all have a width. Kept with the fit's
# constrain cache, so that a stored fit's summary needs no engine.
.ctBackendDisplaced <- function(fit, step = 1e-3) {
  if (!length(.ctBackendNoWidthCoordinates(fit, fit$sample)) ||
      is.null(fit$uncertainty$intervalcheck$directions)) return(NULL)
  raw <- .ctFitEstimateRaw(fit)
  p <- length(raw)
  samples <- matrix(raw, 2L * p, p, byrow = TRUE) + step * rbind(diag(p), -diag(p))
  .ctBackendConstrain(fit, samples)[c("flat", "popsd", "rawpopcorr",
    "randomeffectlevels", "tipreds", "t0population")]
}

# The sentence beside a table with such a quantity.
.ctBackendNoWidthNote <- function(flagged) if (any(flagged)) paste0(
  "sd and interval are NA where a value depends on parameters the data do not ",
  "identify.")

# Blank the width columns, keeping the point value (`mean`, `50%`). The point
# is an arbitrary one on the ridge and the warning says so, but it is what the
# optimiser returned and there is nothing else to put there; the sd, the
# interval and the z are the ones that claim something false.
.ctBackendMarkNoWidth <- function(table, flagged) {
  if (!is.data.frame(table) || !length(flagged) || !any(flagged)) return(table)
  for (column in intersect(names(table), c("sd", "2.5%", "97.5%", "z"))) {
    table[[column]][flagged] <- NA_real_
  }
  table
}

# Blank the rows whose reported value is not a number, and say how many.
#
# `.ctBackendMarkNoWidth` above blanks the *width* of an estimate that has
# none. This is the same judgement one column over: an estimate that came back
# `Inf` or `NaN` is not an estimate, and printing it as one reads as a
# population correlation of positive infinity.
#
# It happens, and for a reason worth naming rather than hiding. `popsd` and
# `rawpopcorr` report the spread of the *transformed* parameter by quadrature,
# so a population sd estimated large enough to push its parameter onto the flat
# part of its own transform gives a transformed spread of numerically zero --
# and then the correlation is 0/0. Observed on a 6-subject fit whose optimiser
# walked one drift sd to about 13 on the raw scale.
#
# Returns the table with an `nonfinite` attribute carrying the count, so the
# caller can put a sentence beside the table rather than leaving a column of
# blanks unexplained.
.ctBackendMarkNotFinite <- function(table) {
  if (!is.data.frame(table) || !nrow(table)) return(table)
  numeric_columns <- names(table)[vapply(table, is.numeric, logical(1))]
  if (!length(numeric_columns)) return(table)
  # `is.nan() | is.infinite()` and not `!is.na() & !is.finite()`: in R
  # `is.na(NaN)` is TRUE, so the second form excludes the NaN it is meant to
  # catch and only finds +-Inf. Written the first way it is also plainly what
  # it means -- not a number, as against not available -- and a genuine NA,
  # which is what a blanked width already is, is left alone by both.
  notanumber <- function(x) is.nan(x) | is.infinite(x)
  bad <- Reduce(`|`, lapply(table[numeric_columns], notanumber))
  if (!any(bad)) return(table)
  for (column in numeric_columns) {
    entries <- table[[column]]
    entries[notanumber(entries)] <- NA_real_
    table[[column]] <- entries
  }
  attr(table, "nonfinite") <- sum(bad)
  table
}

# The sentence that goes with it, or nothing when every row is a number.
#
# Singular and plural both spelled out. "1 correlations is not reported" is the
# kind of thing that never gets fixed afterwards, and this note appears exactly
# when a reader is already puzzled.
.ctBackendNotFiniteNote <- function(table, singular, plural = paste0(singular, "s")) {
  n <- attr(table, "nonfinite")
  if (is.null(n) || !isTRUE(n > 0L)) return(NULL)
  paste0(n, " ", if (n == 1L) singular else plural,
    if (n == 1L) " is" else " are",
    " not reported: the population spread of a parameter involved is",
    " numerically zero on the transformed scale, so the quantity is",
    " undefined there. That happens when a population sd has been estimated",
    " large enough to push its parameter onto the flat part of its own",
    " transform. See fit$identifiability.")
}

# Gauss-Hermite nodes and weights for a standard normal, by Golub-Welsch on the
# probabilists' Hermite recurrence. Used to integrate a parameter's transform
# over its population distribution (see .ctBackendRandomEffectSummary), where a
# fixed quadrature is both cheaper and steadier than Stan's 5000 random draws.
#
# Five nodes integrates a degree-9 polynomial exactly, which for a second moment
# of a smooth transform is far inside Stan's own Monte Carlo error; each node
# costs one engine call over the whole posterior, so this is also the term that
# sets what a summary costs.
.ctBackendGaussHermite <- function(nodes = 5L) {
  index <- seq_len(nodes - 1L)
  jacobi <- matrix(0, nodes, nodes)
  jacobi[cbind(index, index + 1L)] <- sqrt(index)
  jacobi[cbind(index + 1L, index)] <- sqrt(index)
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(node = decomposition$values, weight = decomposition$vectors[1L, ]^2)
}

# Random-effects standard deviations and raw correlations -- Stan's `popsd` and
# `rawpopcorr` sections.
#
# Both come from the population covariance of the carrier states, `T0cov`, but
# they report it on different scales, and that is the whole subtlety:
#
#   * The **correlations** are between the *raw* parameters, so the state
#     scaling `.ctJuliaAugmentRandomEffects` folds into the sd transform cancels
#     and `cov2cor(T0cov)` is already the reported quantity.
#
#   * The **standard deviations** are of the *transformed* parameter, which for
#     a nonlinear transform is not the transform of the standard deviation. Stan
#     draws 5000 subjects from the raw population distribution, pushes each
#     through the transform and takes the sd; this does the same integral by
#     Gauss-Hermite quadrature over the same distribution, so a linear transform
#     is exact and a nonlinear one is far steadier than a random cloud. The
#     quadrature displaces the *raw* parameter and reads the population cell
#     back through the engine, so whatever the transform is, it is applied once,
#     by the code that owns it.
#
# All the varying parameters are displaced together on a shared node, which is
# what keeps this to one engine call per node rather than one per parameter:
# only each parameter's own marginal spread is read, so the perfect correlation
# a shared node induces between them never enters an answer.
.ctBackendRandomEffectDraws <- function(fit, samples, cells, layout, flat) {
  spec <- .ctBackendSpec(fit)
  populations <- .ctBackendPopulationsOf(fit, spec, samples, layout, flat)
  if (is.null(populations) || !length(populations)) return(NULL)

  # One set of results per level. With a single level this is the ordinary
  # random-effects summary and `levels` has one entry; with a study level above
  # the subjects it has two, and each is a population in its own right -- a
  # study sd is the spread between studies, not between subjects, and averaging
  # them together would describe neither.
  out <- list(levels = list())
  for (population in populations) {
    out$levels[[length(out$levels) + 1L]] <-
      .ctBackendRandomEffectLevel(fit, population, cells, layout, samples)
  }
  # The innermost level stays at the top level of the result, so every existing
  # single-level caller of `$popsd` and `$rawpopcorr` keeps working unchanged.
  out$popsd <- out$levels[[1]]$popsd
  out$rawpopcorr <- out$levels[[1]]$rawpopcorr
  out$populations <- populations
  return(out)
}

# Every level's population at raw draws `samples` (extended,
# `.ctBackendRawFull()`): each draw's raw covariance of the level's varying
# parameters, `covariance[draw, i, j]`, and the sds and correlations read off
# it (`.ctBackendPopulationMoments()`). The covariance is the model matrix the
# engine builds with the draw's other matrices, on either route, so one reader
# serves both (`.ctBackendPopulationLevels()` says where each level's
# parameters are listed). A `poprank` fit on the augmented route reports the
# covariance its basis and coefficients imply (`.ctBackendPopRegressionPopulation()`).
.ctBackendPopulationsOf <- function(fit, spec, samples, layout, flat) {
  regression <- .ctBackendPopRegressionPopulation(spec, samples, layout, flat)
  out <- if (!is.null(regression)) list(regression) else
    lapply(.ctBackendPopulationLevels(spec), function(level)
      .ctBackendPopulationMoments(list(parnumber = level$parnumber,
        param = level$param, level = level$name,
        covariance = .ctBackendRawPopCovMatrix(layout, flat, level$matrix))))
  if (length(out)) out else NULL
}

# The levels whose population covariance is a model matrix: each one's varying
# parameters (raw positions and labels), its name, and the matrix's. On the
# Laplace route the specification's levels, `rawpopcov` for the subject and
# `rawpopcov_<l>` above it; on the augmented route the subject level alone, its
# parameters those of the population sds (`.ctBackendAugmentedSds()`), in the
# order R sends the engine their carrier states, which is the matrix's.
.ctBackendPopulationLevels <- function(spec) {
  laplace <- spec$laplace
  if (!is.null(laplace)) {
    out <- list()
    for (l in seq_along(laplace$levels)) {
      level <- laplace$levels[[l]]
      if (!level$nrandom) next
      out[[length(out) + 1L]] <- list(parnumber = as.integer(level$re_index),
        param = .ctBackendParamLabel(level$param, level$re_index),
        name = level$name,
        matrix = if (l == 1L) "rawpopcov" else paste0("rawpopcov_", l))
    }
    return(out)
  }
  augmented <- .ctBackendAugmentedSds(spec)
  if (is.null(augmented) || any(is.na(augmented$parnumber))) return(list())
  list(list(parnumber = augmented$parnumber,
    param = .ctBackendParamLabel(augmented$param, augmented$parnumber),
    name = spec$model$subjectIDname, matrix = "rawpopcov"))
}

# The same at the fit's own draws (`samples = NULL`) or at others. The fit's
# own come from its constrain cache, which a stored fit carries, so reading
# them needs no Julia; other draws, a point estimate among them, are computed.
.ctBackendPopulations <- function(fit, samples = NULL) {
  if (is.null(samples)) {
    constrained <- .ctBackendConstrained(fit)
    if ("populations" %in% names(constrained)) return(constrained$populations)
    samples <- constrained$samples
  }
  # The estimate, or some of the draws, from the fit's cache, as a stored fit
  # reports without Julia.
  cached <- .ctBackendCachedConstrain(fit$transformedpars, samples)
  if ("populations" %in% names(cached)) return(cached$populations)
  spec <- .ctBackendSpec(fit)
  full <- .ctBackendRawFull(fit, samples)
  .ctBackendPopulationsOf(fit, spec, full, .ctBackendSummaryLayout(fit),
    .ctBackendParMatricesFlat(fit, t(full)))
}

# A population's sds and correlations, per draw, read off its covariance
# (`population$covariance`, draws x k x k). The correlations run column-major
# over the lower triangle, the order `sdcovsqrt2cov`'s and Stan's correlation
# coordinates use; one with a zero sd is NA.
.ctBackendPopulationMoments <- function(population) {
  covariance <- population$covariance
  ndraws <- dim(covariance)[1L]
  k <- dim(covariance)[2L]
  variance <- matrix(vapply(seq_len(k), function(i) covariance[, i, i],
    numeric(ndraws)), nrow = ndraws)
  population$rawsd <- sqrt(pmax(variance, 0))
  population["rawcorr"] <- list(NULL)
  if (k > 1L) {
    lower <- which(lower.tri(diag(k)), arr.ind = TRUE)
    population$rawcorr <- matrix(vapply(seq_len(nrow(lower)), function(entry) {
      i <- lower[entry, 1L]; j <- lower[entry, 2L]
      denominator <- sqrt(variance[, i] * variance[, j])
      ifelse(denominator > 0, covariance[, i, j] / denominator, NA_real_)
    }, numeric(ndraws)), nrow = ndraws)
  }
  population
}

# The quadrature for one level. Split out because it is identical at every
# level: what differs is only which raw parameters vary and how spread out they
# are, both of which arrive in `population`.
.ctBackendRandomEffectLevel <- function(fit, population, cells, layout, samples) {
  # Displaced at the varying parameters' positions, a stated population mean's
  # among them (R/ctFixedPopMeans.R).
  samples <- .ctBackendRawFull(fit, samples)
  parnumber <- population$parnumber
  parname <- population$param
  rawsd <- matrix(population$rawsd, nrow = nrow(samples))

  out <- list(level = population$level)
  column <- match(parnumber, cells$parnumber)
  quadrature <- .ctBackendGaussHermite()
  # Narrowed before the call, not after: asking for every cell and keeping
  # `column` was five full transfers of the whole parameter-matrix array per
  # level, ~97% of it discarded on arrival.
  wanted <- cells[column, , drop = FALSE]
  # One engine call for all five nodes, not one per node.
  #
  # Every node asks for the same cells of the same posterior, displaced by a
  # different multiple of the same sd, so the five calls differ only in the
  # numbers they send. `ctsem_parameter_matrices` already takes a matrix of
  # raw vectors and treats each column independently, so stacking the five
  # displaced posteriors and splitting the result afterwards computes exactly
  # the same values in exactly the same way.
  #
  # It is worth doing because this phase is not compute bound. Measured on
  # dev1: a `ctsem_parameter_matrices` call costs about 0.25 s of which about
  # 0.01 s is the engine -- the rest is JuliaConnectoR round trips, whose cost
  # is per call and nearly independent of how much is in each. Five narrow
  # calls cost 1.27 s; one call five times as wide costs about a fifth of
  # that. `rows` keeps the reply narrow either way.
  ndraws <- nrow(samples)
  together <- .ctBackendDisplacedValues(fit, ndraws, ncol(samples),
    length(quadrature$node), function(draws, set) {
      perturbed <- samples[draws, , drop = FALSE]
      perturbed[, parnumber] <- perturbed[, parnumber, drop = FALSE] +
        rawsd[draws, , drop = FALSE] * quadrature$node[set]
      perturbed
    }, .ctBackendCellPositions(wanted, layout))
  displaced <- lapply(seq_along(quadrature$node), function(index) {
    together[seq_len(ndraws) + (index - 1L) * ndraws, , drop = FALSE]
  })
  centre <- Reduce(`+`, Map(function(value, weight) value * weight,
    displaced, quadrature$weight))
  spread <- Reduce(`+`, Map(function(value, weight) weight * (value - centre)^2,
    displaced, quadrature$weight))
  spread <- matrix(sqrt(pmax(spread, 0)), nrow = nrow(samples))
  colnames(spread) <- parname
  out$popsd <- spread

  if (!is.null(population$rawcorr) && ncol(population$rawcorr)) {
    lower <- which(lower.tri(diag(length(parnumber))), arr.ind = TRUE)
    correlation <- population$rawcorr
    colnames(correlation) <- paste0(parname[lower[, 1L]], "__", parname[lower[, 2L]])
    out$rawpopcorr <- correlation
  }
  out
}

# The augmented route's population sds, and the raw parameter each one belongs
# to. NULL when the model has none.
#
# `.ctJuliaAugmentRandomEffects` records an sd against its carrier state's
# T0VAR row, so the parameter that state varies is whatever its T0MEANS cell
# holds. The random-effects summary and ctSubjectPars both need that lookup and
# had a copy each, which is one lookup too many for a mapping this indirect.
.ctBackendAugmentedSds <- function(spec) {
  effects <- spec$random_effects
  if (is.null(effects) || !length(effects) || !nrow(effects)) return(NULL)
  sds <- effects[effects$type %in% "sd", , drop = FALSE]
  if (!nrow(sds)) return(NULL)
  table <- as.data.frame(spec$parameter_table, stringsAsFactors = FALSE)
  t0means <- table[table$matrix %in% "T0MEANS" & table$col == 1L, , drop = FALSE]
  position <- match(sds$row, t0means$row)
  list(sds = sds, parnumber = as.integer(t0means$parnumber[position]),
    param = t0means$param[position])
}

# Which parameters this fit can report per subject.
#
# The two routes reach the same set from different starting points -- the
# augmented one through its carrier states, the Laplace one through its own
# `re_index` -- and both then added the TI-predictor effects, filtered against
# the reportable cells, and raised the same message when nothing survived. Only
# the first line differs, so only the first line is written twice.
.ctBackendVaryingParameters <- function(spec, cells) {
  regression <- spec$model$popregression
  # Every level's: a subject's parameters differ from the population's when
  # anything varies above it too, and a model whose only random effects are a
  # study's still has a value per subject -- its study's. Reading the subject
  # level's index alone refused that model as having nothing to report.
  varying <- if (!is.null(spec$laplace)) c(as.integer(spec$laplace$re_index),
    unlist(lapply(spec$laplace$levels, function(l) as.integer(l$re_index)))) else
    if (isTRUE(regression$standardised)) {
    # The loading form has no population sd parameters at all: the block is a
    # fixed identity and the loadings carry the spread. So the parameters that
    # differ by subject are the effects' MEANS -- which is the slot the
    # quadrature displaces to integrate a transform over its population
    # distribution, and the slot a regressed effect has always been identified
    # by (see `.ctBackendPopRegressionPopulation()`). Every effect is in that
    # position now, the basis ones included.
    as.integer(.ctBackendPopParnumber(spec,
      c(regression$basis, regression$regressed)))
  } else {
    augmented <- .ctBackendAugmentedSds(spec)
    if (is.null(augmented)) integer() else augmented$parnumber
  }
  if (!is.null(spec$ti_effects) && nrow(spec$ti_effects)) {
    varying <- c(varying, as.integer(spec$ti_effects$parameter))
  }
  varying <- sort(unique(varying[!is.na(varying)]))
  varying <- varying[varying %in% cells$parnumber]
  if (!length(varying)) stop("No individually varying parameters in model!", call. = FALSE)
  varying
}

# A population covariance model matrix, draws x k x k, which every summary of a
# population reads. Missing only from an engine older than it, which the fit
# then cannot be summarised with.
.ctBackendRawPopCovMatrix <- function(layout, flat, name) {
  index <- match(name, layout$matrix)
  if (is.na(index)) stop("The engine reported no ", name, " matrix: it predates ",
    "reporting the population covariance. Update ctsem's Julia engine.", call. = FALSE)
  .ctBackendReshape(flat, layout, index)
}

# Each group's own parameter values at a level above the subject --
# ctSubjectPars(level = ) for a julia fit with nested ids.
#
# The engine builds a subject's raw vector from the population values outward
# (`ctsem_laplace_subject_values(from_level = )`, which the variance
# decomposition also reads): from the group level, every level inside it is at
# zero, so the vector is the group's own and the same for each of its
# subjects. TI predictor effects are a subject's and are left out. Reported
# for the parameters that differ between groups at that level -- those varying
# there or at a level above it -- through the transforms the subject values
# use. Draws are the subject route's, at that level: the group's effects drawn
# with the levels inside it, which are then dropped.
.ctBackendGroupPars <- function(fit, level, pointest = TRUE, nsamples = "all",
  uncertainty = "total") {
  spec <- .ctBackendSpec(fit)
  model <- .ctFitBaseModel(fit)
  levels <- c(model$subjectIDname, model$groupIDnames)
  position <- match(level, levels)
  params <- .ctVaryingParams(model, .ctVaryingColumns(model)[position:length(levels)])
  if (!length(params)) stop("Nothing varies between groups of '", level,
    "' or above, so every group's parameters are the population's.", call. = FALSE)
  values <- .ctBackendLaplaceSubjectPars(fit, spec, pointest = pointest,
    nsamples = nsamples, uncertainty = uncertainty, from_level = position,
    params = params)

  ids <- as.character(.ctFitIdMap(fit)$original)
  group <- as.character(spec$data[[level]][match(ids,
    as.character(spec$data[[model$subjectIDname]]))])
  first <- which(!duplicated(group))
  out <- values[, first, , drop = FALSE]
  dimnames(out) <- stats::setNames(list(dimnames(values)[[1L]], group[first],
    dimnames(values)[[3L]]), c("iter", level, "param"))
  out
}

# Subject parameters on the Laplace route.
#
# The augmented route reads these off the filter, because there the random
# effects *are* states and the filter estimates them. Here they come from the
# inner modes instead, which is the same conditional-mode quantity by a
# different route: the engine assembles each subject's raw vector -- population
# values, plus its own random effects, plus its own TI-predictor effects -- and
# it is pushed through the model's transforms by the same code that produces the
# population values, so a subject's parameter and the population parameter are
# reported on the same scale by construction.
#
# On an optimised fit the draws are a normal approximation's, and the modes are
# linearised around the estimate and moved where that is not within a tenth of
# a posterior sd of the modes at the draw, rather than re-solved at every draw
# (see `ctsem_laplace_subject_values`). A sampled fit on the joint posterior drew
# every subject's effects with the parameters, so it reports from those
# instead: the point is the posterior mean of each subject's raw vector (the
# mean parameters plus the mean deviations; both shifts are additive), and the
# draws pair draw `s` of the parameters with draw `s` of the effects, as
# generation does. Without the effect draws (`saveEffects = FALSE`, the
# default) the draws fall back to the Laplace posterior's, and say so.
#
# `from_level` > 1 builds each subject's vector from that level outward, with
# no TI-predictor effects -- its group's values, `.ctBackendGroupPars()` --
# for the parameters named in `params`.
.ctBackendLaplaceSubjectPars <- function(fit, spec, pointest = TRUE,
  nsamples = "all", uncertainty = "total", from_level = 1L, params = NULL) {
  cells <- .ctBackendFreeParameterCells(fit)
  cells <- cells[!cells$randomeffect, , drop = FALSE]
  varying <- .ctBackendVaryingParameters(spec, cells)
  if (!is.null(params)) {
    named <- cells$parnumber[.ctBackendParameterNames(cells) %in% params]
    varying <- sort(unique(named))
  }
  from_level <- as.integer(from_level)
  ti_effects <- from_level <= 1L

  module <- .ctJuliaModule(spec$project)
  estimate <- .ctJuliaNumericVector(fit$estimate$raw)
  index <- match(varying, cells$parnumber)
  selected <- cells[index, , drop = FALSE]
  layout <- .ctBackendSummaryLayout(fit)
  parnames <- .ctBackendParameterNames(cells)[index]
  alphabetical <- order(parnames)

  draws <- if (isTRUE(pointest)) NULL else .ctBackendRawSamples(fit)
  if (!is.null(draws) && identical(nrow(draws), 1L)) draws <- NULL
  keep <- NULL
  if (!is.null(draws) && !identical(nsamples, "all")) {
    keep <- unique(round(seq(1, nrow(draws), length.out = min(nrow(draws),
      as.integer(nsamples)))))
    draws <- draws[keep, , drop = FALSE]
  }

  sampled <- identical(fit$sample$target, "joint") &&
    length(fit$sample$effect_mean) > 0L
  if (sampled && !is.null(draws) && !identical(uncertainty, "total")) stop(
    "This fit sampled each subject's random effects with the parameters, so its ",
    "draws carry both uncertainties together; uncertainty = 'total' is what ",
    "they give.", call. = FALSE)
  # With the population held at the estimate, every draw is the estimate and
  # only the subject's own effects vary.
  if (!is.null(draws) && identical(uncertainty, "conditional")) {
    draws <- matrix(as.numeric(fit$estimate$raw), nrow(draws), ncol(draws),
      byrow = TRUE)
  }
  # The engine reports deviations its filter integrates at their conditional
  # modes, at each draw too (`.ctBackendHybridReports`); a variational fit
  # reports its approximations' effects; a fit that sampled its effects has a
  # draw of every coordinate, so it reads them from the layer holding them.
  objective <- .ctJuliaObjective(fit, layer = sampled ||
    !.ctBackendHybridReports(spec) || (!ti_effects && !.ctBackendVariational(spec)))
  effects <- NULL
  if (!is.null(draws) && sampled) {
    saved <- fit$sample$effects
    if (!is.null(saved) && nrow(saved) == nrow(.ctBackendRawSamples(fit))) {
      effects <- if (is.null(keep)) saved else saved[keep, , drop = FALSE]
    } else message("This fit sampled its random effects, but their draws are ",
      "not on it, so each subject's draws come from its Laplace posterior about ",
      "the mode at each draw rather than from its sampled effects. Sample with ",
      "saveEffects=TRUE to report from the draws.")
  }

  if (is.null(draws)) {
    subject_raw <- .ctBackendJuliaValue(if (sampled)
      module$ctsem_laplace_subject_values(objective, estimate,
        .ctJuliaNumericVector(fit$sample$effect_mean), from_level = from_level,
        ti_effects = ti_effects) else
      module$ctsem_laplace_subject_values(objective, estimate,
        from_level = from_level, ti_effects = ti_effects))
    # A subject's vector carries any stated population means after the free
    # parameters (R/ctFixedPopMeans.R).
    subject_raw <- matrix(as.numeric(subject_raw), ncol = .ctBackendSubjectWidth(fit))
    values <- .ctBackendPopCellValues(fit, subject_raw, selected, layout)
    out <- array(as.numeric(values[, alphabetical, drop = FALSE]),
      dim = c(1L, nrow(subject_raw), length(varying)))
    dimnames(out) <- list(iter = 1L, subject = seq_len(nrow(subject_raw)),
      param = parnames[alphabetical])
    return(out)
  }

  # Draws. With sampled effects, each draw is its own parameters and effects.
  # Otherwise each subject's deviation is linearised around the estimate on the
  # raw scale, checked at each draw by a gradient, and moved where it is not
  # within a tenth of a posterior sd of the modes there; see
  # `ctsem_laplace_subject_values`.
  # Each subject's own uncertainty, drawn in the engine from its conditional
  # posterior at the estimate (`conditional`); the seed is R's, so set.seed()
  # governs the draws.
  raw <- .ctBackendJuliaValue(if (!is.null(effects))
    module$ctsem_laplace_subject_values(objective, .ctJuliaPut(as.matrix(draws)),
      .ctJuliaPut(as.matrix(effects)), from_level = from_level,
      ti_effects = ti_effects) else
    module$ctsem_laplace_subject_values(objective, .ctJuliaPut(as.matrix(draws)),
      estimate, conditional = !identical(uncertainty, "population"),
      seed = sample.int(.Machine$integer.max, 1L), from_level = from_level,
      ti_effects = ti_effects))
  nsubjects <- length(spec$subject_starts)
  raw <- array(as.numeric(raw), dim = c(nrow(draws), nsubjects,
    .ctBackendSubjectWidth(fit)))
  # A draw whose population covariance does not factor has no subject values
  # (NaN from the engine). It is left out and said, as `.ctBackendExtract()`
  # leaves out a draw its filter cannot take.
  admissible <- apply(is.finite(raw), 1L, all)
  if (!any(admissible)) stop("None of the ", length(admissible), " draws gave ",
    "subject values, because the population covariance does not factor at any ",
    "of them.", call. = FALSE)
  if (!all(admissible)) {
    message(round(mean(!admissible) * 100, 1), "% of samples inadmissable")
    raw <- raw[admissible, , , drop = FALSE]
    draws <- draws[admissible, , drop = FALSE]
  }
  flat <- matrix(aperm(raw, c(2L, 1L, 3L)), nrow = nsubjects * nrow(draws))
  values <- .ctBackendPopCellValues(fit, flat, selected, layout)
  out <- array(NA_real_, dim = c(nrow(draws), nsubjects, length(varying)))
  for (position in seq_along(alphabetical)) {
    out[, , position] <- matrix(values[, alphabetical[position]],
      nrow = nrow(draws), ncol = nsubjects, byrow = TRUE)
  }
  dimnames(out) <- list(iter = seq_len(nrow(draws)), subject = seq_len(nsubjects),
    param = parnames[alphabetical])
  out
}

# The raw population covariance of the varying parameters, one entry per level.
#
# `popsd`/`rawpopcorr` report this population the way a summary reads it: the
# spread of the *transformed* parameter, by quadrature. On the raw scale the
# same population is a normal with a covariance -- Stan's `rawpopcov` -- and
# that is what an equation of the model needs, because it is the scale the
# distribution is actually normal on.
#
# The level populations are the ones `.ctBackendRandomEffectDraws()`
# summarises (`.ctBackendPopulations()`), so a stored fit's are read from its
# constrain cache without Julia. A `poprank` fit's implied covariance over
# *every* varying parameter arrives here: `ctModelLatex()` draws the subject
# parameter distribution from this, and without it a reduced-rank fit's figure
# showed only the basis effects. Averaged over draws as a covariance, not as an sd and
# a correlation separately -- for a skewed posterior those are different
# numbers, and Stan averages the covariance.
.ctBackendRawPopCov <- function(fit, samples = NULL) {
  populations <- .ctBackendPopulations(fit, samples)
  if (is.null(populations) || !length(populations)) return(NULL)
  lapply(populations, function(population) {
    parname <- .ctBackendParamLabel(population$param, population$parnumber)
    # A posterior mean of the covariance, which for a `poprank` fit is *not*
    # itself rank deficient even though every draw is: the degenerate direction
    # turns with the coefficients, and an average of rank-`r` matrices has
    # higher rank. So `det()` of a reduced-rank fit's reported covariance is
    # not zero, and that is arithmetic rather than the restriction having
    # failed. It is also why the note beside these tables has to say the
    # dimension count -- the matrix itself does not show it.
    k <- length(parname)
    cov <- matrix(apply(population$covariance, c(2L, 3L), mean), k, k,
      dimnames = list(parname, parname))
    list(level = population$level, parnumber = population$parnumber,
      param = parname, cov = cov)
  })
}

# Raw time-independent predictor coefficients, parameters x predictors.
#
# `.ctBackendTipredDraws()` below reports the effect on the transformed
# parameter, linearised at the population mean, which is the quantity a summary
# should show. The raw coefficient is the one a raw-scale equation multiplies
# its covariate by, and it needs no derivation at all: an effect is a free
# parameter, and `ti_effects$coefficient` is its index in the raw vector.
#
# Zero where a parameter takes one predictor and not another, which is the same
# rectangle Stan's `TIPREDEFFECT` is, rather than a ragged list.
.ctBackendRawTipredEffects <- function(fit) {
  spec <- .ctBackendSpec(fit)
  effects <- spec$ti_effects
  if (is.null(effects) || !nrow(effects)) return(NULL)
  effects <- as.data.frame(effects, stringsAsFactors = FALSE)
  cells <- .ctBackendFreeParameterCells(fit)
  parname <- stats::setNames(.ctBackendParameterNames(cells), cells$parnumber)
  predictors <- .ctBackendModel(fit)$TIpredNames
  parameters <- sort(unique(as.integer(effects$parameter)))
  out <- matrix(0, length(parameters), length(predictors),
    dimnames = list(unname(parname[as.character(parameters)]), predictors))
  out[cbind(match(as.integer(effects$parameter), parameters),
    as.integer(effects$predictor))] <-
    .ctFitRawEstimate(fit)[as.integer(effects$coefficient)]
  out
}

# Time-independent predictor effects, on the transformed parameters -- Stan's
# `linearTIPREDEFFECT`.
#
# The raw coefficient is an effect on the *unconstrained* parameter, which is
# not a quantity anyone reads off a summary. Stan reports the effect the
# covariate has on the parameter itself, linearised at the population mean: the
# transform evaluated a hundredth of an effect either side of the raw mean,
# differenced, and scaled back up. This does exactly that, through the engine's
# own transforms rather than a second copy of them, displacing each predictor's
# effects together, so that a predictor costs two copies of the draws rather
# than two per effect.
.ctBackendTipredDraws <- function(fit, samples, cells, layout) {
  spec <- .ctBackendSpec(fit)
  effects <- spec$ti_effects
  if (is.null(effects) || !nrow(effects)) return(NULL)
  predictor_names <- .ctBackendModel(fit)$TIpredNames
  parameter_names <- stats::setNames(.ctBackendParameterNames(cells), cells$parnumber)

  predictors <- sort(unique(effects$predictor))
  perpredictor <- lapply(predictors, function(predictor)
    effects[effects$predictor %in% predictor, , drop = FALSE])
  # A predictor may act on a stated population mean (R/ctFixedPopMeans.R).
  samples <- .ctBackendRawFull(fit, samples)
  ndraws <- nrow(samples)

  # Every predictor and both directions go together, in blocks of draws
  # (`.ctBackendDisplacedValues()`), for the same reason the random-effect
  # quadrature's nodes do: the calls differ only in the numbers they send, and
  # on this backend the cost is per call rather than per byte sent. This was
  # two calls per predictor -- six on a three-predictor model, measured at
  # 1.72 s, which was 67% of the whole constrain step.
  #
  # The reply is still narrowed by `rows`, now to the union of the cells any
  # predictor asks for. In the ordinary case every predictor perturbs the same
  # parameters, so that union is one predictor's set and the batched call
  # returns exactly the bytes the separate calls did between them. A model
  # whose predictors touch disjoint parameters would send more, which is the
  # trade this makes knowingly: a round trip costs 40-80 ms before it carries
  # anything, and the bridge moves about 1.7 MB/s.
  parameters <- sort(unique(unlist(lapply(perpredictor, function(rows) rows$parameter))))
  wanted <- cells[match(parameters, cells$parnumber), , drop = FALSE]

  together <- .ctBackendDisplacedValues(fit, ndraws, ncol(samples),
    2L * length(predictors), function(draws, set) {
      rows <- perpredictor[[(set + 1L) %/% 2L]]
      direction <- if (set %% 2L) 1 else -1
      perturbed <- samples[draws, , drop = FALSE]
      perturbed[, rows$parameter] <- perturbed[, rows$parameter, drop = FALSE] +
        direction * (perturbed[, rows$coefficient, drop = FALSE] * .01)
      perturbed
    }, .ctBackendCellPositions(wanted, layout))

  # Block 2i-1 is predictor i displaced up and block 2i the same displaced
  # down, in the order they were stacked. `take` puts the union's columns back
  # into this predictor's own order, which is what the names below assume.
  linear <- lapply(seq_along(predictors), function(index) {
    rows <- perpredictor[[index]]
    take <- match(rows$parameter, parameters)
    up <- together[seq_len(ndraws) + (2L * index - 2L) * ndraws, take, drop = FALSE]
    down <- together[seq_len(ndraws) + (2L * index - 1L) * ndraws, take, drop = FALSE]
    values <- matrix((up - down) / .02, nrow = ndraws)
    colnames(values) <- paste0("tip_", predictor_names[predictors[index]], "_",
      parameter_names[as.character(rows$parameter)])
    values
  })
  do.call(cbind, linear)
}

# Per-subject parameter values -- ctSubjectPars() for a julia backend fit.
#
# Every parameter that varies over subjects, for every subject, read out of the
# `subj_*` matrices the filter already produced. Which parameters those are is a
# property of the specification (a random effect, a TI predictor effect, or
# both), and where each one lives is the same population cell the fixed-effects
# summary reads -- so a random-effects CINT parameter is reported from `subj_
# CINT`, transform applied, rather than from its raw carrier state.
.ctBackendSubjectPars <- function(fit, pointest = TRUE, nsamples = "all",
  uncertainty = "total") {
  spec <- .ctBackendSpec(fit)
  if (!is.null(spec$laplace)) {
    return(.ctBackendLaplaceSubjectPars(fit, spec, pointest, nsamples, uncertainty))
  }
  cells <- .ctBackendFreeParameterCells(fit)
  cells <- cells[!cells$randomeffect, , drop = FALSE]
  regression <- spec$model$popregression
  # Under the standardised loading form no effect is locatable by parameter
  # number: a carrier state is a dimension rather than an effect, and an
  # effect's `varying` parameter is its *mean*, which is a fixed effect whose
  # cell is the same for every subject. Reading it gives a constant column. So
  # every effect goes through the cell route below instead, basis included.
  standardised <- isTRUE(regression$standardised)
  varying <- if (standardised) integer() else
    .ctBackendVaryingParameters(spec, cells)

  if (isTRUE(pointest)) fit$estimate$rawposterior <- NULL
  conditional <- !isTRUE(pointest) && !identical(uncertainty, "population")
  if (conditional && (standardised || (!is.null(regression$cells) &&
      nrow(regression$cells)))) stop("Each subject's own uncertainty is not ",
    "available for a reduced-rank (poprank) fit on the augmented route, whose ",
    "effects are dimensions rather than parameters; use intoverpop = 'laplace', ",
    "or uncertainty = 'population'.", call. = FALSE)
  # With the population held at the estimate every draw is the estimate, so
  # only the subject's own effects, added below, vary.
  if (identical(uncertainty, "conditional") && !isTRUE(pointest)) {
    draws <- .ctBackendRawSamples(fit)
    count <- if (identical(nsamples, "all")) nrow(draws) else
      min(nrow(draws), as.integer(nsamples))
    fit$estimate$rawposterior <- matrix(as.numeric(fit$estimate$raw), count,
      ncol(draws), byrow = TRUE)
  }
  extracted <- .ctBackendExtract(fit, subjectMatrices = TRUE, nsamples = nsamples)

  index <- match(varying, cells$parnumber)
  parnames <- .ctBackendParameterNames(cells)[index]
  if (length(index)) {
    reference <- extracted[[paste0("subj_", cells$matrix[index[1L]])]]
    out <- array(NA_real_, dim = c(dim(reference)[1L], dim(reference)[2L],
      length(varying)))
    for (position in seq_along(index)) {
      cell <- index[position]
      values <- extracted[[paste0("subj_", cells$matrix[cell])]]
      out[, , position] <- values[, , cells$row[cell], cells$col[cell]]
    }
    if (conditional) out <- .ctRandomEffectsAugmentedDraws(fit, out,
      cells[index, , drop = FALSE])
  } else {
    # Nothing from this route. The dimensions come from whichever subject
    # matrix the cell route is about to read, so that the arrays concatenate.
    first <- if (!is.null(regression$basiscells)) regression$basiscells$matrix[1L]
      else regression$cells$matrix[1L]
    reference <- extracted[[paste0("subj_", first)]]
    if (is.null(reference)) {
      stop("No individually varying parameters in model!", call. = FALSE)
    }
    out <- array(NA_real_, dim = c(dim(reference)[1L], dim(reference)[2L], 0L))
    parnames <- character()
  }

  # A `poprank` fit's regressed effects vary by subject without having a
  # carrier state of their own, so `.ctBackendVaryingParameters()` -- which
  # enumerates carrier states -- does not see them and they were silently
  # absent from the result. Their per-subject values need no new computation:
  # the cell each one drives is an expression over the basis carrier states, so
  # `subj_<MATRIX>` already holds the value, on the same transformed scale as
  # every other column here. Only the coordinates have to be carried, because
  # the cell's `param` is that expression and cannot be found by label.
  #
  # This is a second place that knows about `poprank`, against the one branch
  # the population summary needed. It earns it: what is wanted is the
  # per-subject value of a cell that is not a plain parameter, and the
  # enumeration this function is built on has no way to name that.
  driven <- regression$cells
  # The basis effects join them under the loading form. Their coordinates were
  # recorded before the augmentation, and the augmentation rewrites a cell's
  # text in place rather than moving it, so they still locate the same cells.
  if (standardised && !is.null(regression$basiscells)) {
    shared <- intersect(names(regression$basiscells), names(driven))
    driven <- if (is.null(driven) || !nrow(driven))
      regression$basiscells[, c("param", "matrix", "row", "col"), drop = FALSE]
      else rbind(regression$basiscells[, shared, drop = FALSE],
        driven[, shared, drop = FALSE])
    # One effect can drive more than one cell -- a DRIFT entry and its JAx
    # mirror carry the same label -- and they hold the same value, so reporting
    # both would give a duplicated column.
    driven <- driven[!duplicated(driven$param), , drop = FALSE]
  }
  if (!is.null(driven) && nrow(driven)) {
    extra <- array(NA_real_, dim = c(dim(out)[1L], dim(out)[2L], nrow(driven)))
    keep <- rep(TRUE, nrow(driven))
    for (position in seq_len(nrow(driven))) {
      values <- extracted[[paste0("subj_", driven$matrix[position])]]
      if (is.null(values)) { keep[position] <- FALSE; next }
      extra[, , position] <- values[, , driven$row[position], driven$col[position]]
    }
    if (any(keep)) {
      out <- array(c(out, extra[, , keep, drop = FALSE]),
        dim = c(dim(out)[1L], dim(out)[2L], dim(out)[3L] + sum(keep)))
      parnames <- c(parnames, driven$param[keep])
    }
  }

  alphabetical <- order(parnames)
  out <- out[, , alphabetical, drop = FALSE]
  dimnames(out) <- list(iter = seq_len(dim(out)[1L]), subject = seq_len(dim(out)[2L]),
    param = parnames[alphabetical])
  out
}


# Standardised residual covariance -- Stan's `residCovStd`, from the same
# quantity (the filter's prior errors at the estimate) reached through the
# backend-neutral accessors.
.ctBackendResidCovStd <- function(object) {
  errors <- .ctFitPriorErrors(object)
  if (is.null(errors)) return(NULL)
  observed <- .ctFitObservedY(object)
  obscov <- stats::cov(observed, use = "pairwise.complete.obs")
  standardise <- diag(1 / sqrt(diag(obscov)), ncol(obscov))
  rescov <- stats::cov(matrix(errors, ncol = ncol(obscov)),
    use = "pairwise.complete.obs")
  unavailable <- which(is.na(rescov))
  rescov[unavailable] <- 0
  out <- standardise %*% rescov %*% standardise
  out[unavailable] <- NA
  manifest <- .ctBackendModel(object)$manifestNames
  dimnames(out) <- list(manifest, manifest)
  # Carried on the result so `print.summary` can say it without recomputing it.
  attr(out, "conditioning") <- attr(errors, "conditioning")
  out
}

# The constrain step, done once ------------------------------------------------
#
# A Stan fit carries `stanfit$transformedpars`: its draws pushed through the
# model's transforms once, at fit time, so `summary()` is a collapse over
# something already computed. This is the same thing for the julia backend, and
# for the same reason -- without it every `summary()` call re-materialized every
# model matrix for every draw, which on a 28-parameter model was about sixteen
# seconds, every time.
#
# What it holds is everything downstream reads that costs an engine call:
#
#   flat        every model matrix for every draw, in the engine's flat layout
#   popsd       the population sd of each varying parameter, per draw
#   rawpopcorr  the raw population correlations, per draw
#   tipreds     the linearised TI predictor effects, per draw
#   t0population the initial covariance random T0MEANS carry, per draw, where
#               the engine's T0cov leaves it out (`.ctBackendT0MeansPopulation()`)
#
# and, on the cache a fit keeps, the same at its estimate (`atestimate`) and,
# where some reported interval has no width, at the estimate displaced along
# each raw coordinate (`displaced`, `.ctBackendDisplaced()`).
#
# The random-effect and TI quantities are here rather than derived on demand
# because they are read at *displaced* parameter values -- the quadrature nodes,
# cubature points and linearisation steps -- so they cannot be recovered from
# `flat` afterwards. Stan computes its
# equivalents (`popsd`, `linearTIPREDEFFECT`) in generated quantities at the
# same moment, for the same reason.
#
# `samples` is kept alongside so the cache can be checked rather than trusted:
# anything that changes the posterior (a fresh `ctOptimUncertainty()`, say)
# leaves a cache that no longer matches, and is recomputed rather than silently
# describing the previous draws.
.ctBackendConstrain <- function(fit, samples = NULL) {
  if (is.null(samples)) samples <- .ctBackendRawSamples(fit)
  layout <- .ctBackendSummaryLayout(fit)
  cells <- .ctBackendFreeParameterCells(fit)
  # The draws with any stated population means after them
  # (R/ctFixedPopMeans.R), for everything below that reads a cell's position;
  # `samples` itself stays the free parameters, as the cache compares it.
  full <- .ctBackendRawFull(fit, samples)
  flat <- .ctBackendParMatricesFlat(fit, t(full))
  randomeffects <- .ctBackendRandomEffectDraws(fit, samples = full, cells = cells,
    layout = layout, flat = flat)
  out <- list(samples = samples, layout = layout, cells = cells, flat = flat,
    popsd = randomeffects$popsd, rawpopcorr = randomeffects$rawpopcorr,
    randomeffectlevels = randomeffects$levels,
    populations = randomeffects$populations,
    tipreds = .ctBackendTipredDraws(fit, samples = full, cells = cells,
      layout = layout))
  # Kept when NULL too, so the cache says it was computed.
  out["t0population"] <- list(.ctBackendT0MeansPopulation(fit, full, layout, flat))
  out
}

# The cached constrain step if it describes these draws, otherwise a fresh one.
# The cache holds the fit's draws and, beside them, its estimate
# (`atestimate`, `.ctBackendConstrainCache()`); draws that are some of the
# cached ones are read from it too, as ctExtract(nsamples = ) takes them. So a
# stored fit summarises, extracts and reports its matrices with no engine.
.ctBackendConstrained <- function(fit, samples = NULL) {
  if (is.null(samples)) samples <- .ctBackendRawSamples(fit)
  out <- .ctBackendCachedConstrain(fit$transformedpars, samples)
  if (is.null(out)) out <- .ctBackendConstrain(fit, samples)
  out
}

# The constrain step for `samples` from a fit's cache, or NULL where the cache
# does not hold them: its draws, its estimate, or some of its draws.
.ctBackendCachedConstrain <- function(cached, samples) {
  if (is.null(cached) || !"populations" %in% names(cached)) return(NULL)
  for (stored in list(cached, cached$atestimate)) {
    if (!is.null(stored) && identical(dim(stored$samples), dim(samples)) &&
        isTRUE(all.equal(stored$samples, samples, check.attributes = FALSE))) {
      stored$atestimate <- NULL
      return(stored)
    }
  }
  rows <- .ctBackendCachedRows(cached, samples)
  if (is.null(rows)) NULL else .ctBackendConstrainRows(cached, rows)
}

# The constrain step a fit keeps: its draws, and its estimate where the draws
# are not the estimate, which summary()'s exact medians and
# ctSummaryMatrices()'s `estimate` read. `fresh` recomputes where the draws are
# unchanged but what they are pushed through may not be.
.ctBackendConstrainCache <- function(fit, fresh = FALSE) {
  if (isTRUE(fresh)) fit$transformedpars <- NULL
  out <- .ctBackendConstrained(fit)
  raw <- .ctFitEstimateRaw(fit)
  out["atestimate"] <- list(if (!is.null(raw) && nrow(out$samples) > 1L &&
      ncol(raw) == ncol(out$samples)) .ctBackendConstrained(fit, raw))
  if (!"displaced" %in% names(out)) out["displaced"] <- list(.ctBackendDisplaced(fit))
  out
}

# A report a fit stores so that summary() and the rest need no engine
# (`transformedpars`, `priorerrors`), or NULL with a warning where building it
# fails. Each is built once the estimate and draws exist, after an
# optimisation or a sample that may have taken hours, and each reader builds
# it again where it is missing (`.ctBackendConstrained()`,
# `.ctFitPriorErrors()`). Unguarded, a failure here lost a CoTiMA2 sample of
# 32,000 draws after its sampling had finished.
.ctBackendStoredReport <- function(expr, what) tryCatch(expr, error = function(e) {
  warning(what, " failed (", conditionMessage(e), "). The fit is returned ",
    "without them, and summary() computes them again.", call. = FALSE)
  NULL
})

# The rows of the cached draws that `samples` are, or NULL where any is not
# among them. Exact, because a caller's draws are the fit's own rows, copied:
# found by their first value and then compared whole, so that a first value
# two draws share sends the lookup to the engine rather than to a wrong row.
.ctBackendCachedRows <- function(cached, samples) {
  stored <- cached$samples
  if (!is.matrix(stored) || nrow(stored) < 2L || ncol(stored) != ncol(samples) ||
      !ncol(samples)) return(NULL)
  rows <- match(samples[, 1L], stored[, 1L])
  if (anyNA(rows)) return(NULL)
  same <- vapply(seq_along(rows), function(i)
    isTRUE(all(samples[i, ] == stored[rows[i], ])), NA)
  if (all(same)) rows else NULL
}

# The cached constrain step at some of its draws. `flat` holds a draw per
# column, and every other per-draw array, at the top level and in each level's
# lists, holds one per row or first index. The layout and cells hold none.
.ctBackendConstrainRows <- function(cached, rows) {
  ndraws <- nrow(cached$samples)
  cut <- function(x) {
    if (is.data.frame(x)) return(x)
    if (is.list(x)) {
      for (i in seq_along(x)) if (!is.null(x[[i]])) x[[i]] <- cut(x[[i]])
      return(x)
    }
    d <- dim(x)
    if (length(d) < 2L || d[1L] != ndraws) return(x)
    do.call(`[`, c(list(x, rows), rep(list(TRUE), length(d) - 1L), list(drop = FALSE)))
  }
  out <- cached
  out$atestimate <- out$displaced <- NULL
  for (name in setdiff(names(out), c("layout", "cells", "flat"))) {
    if (!is.null(out[[name]])) out[[name]] <- cut(out[[name]])
  }
  out$flat <- cached$flat[, rows, drop = FALSE]
  out
}

# How many chains a summary's draws came from, or NULL if they are not a sample.
#
# Three things have to hold before `n_eff` and `Rhat` mean anything: the fit
# sampled, it recorded how the draws are grouped, and the draws being summarised
# are still those draws. The third is not decoration -- a between-chain
# variance computed over draws with no chain structure would be a number with
# nothing behind it. (`ctFitUncertainty()` would replace them so, and refuses a
# sampled fit outright for every method but 'sample' rather than reach here.)
#' @keywords internal
.ctBackendSummaryChains <- function(fit, samples) {
  diagnostics <- fit$sample
  if (is.null(diagnostics)) return(NULL)
  # The chain count, or, when chains run in worker processes differ in length,
  # the draws of each: every reader below uses this only as how the rows are
  # grouped (`.ctBackendDrawDiagnostics()`).
  lengths <- suppressWarnings(.ctSampleChainDraws(diagnostics))
  if (!length(lengths) || anyNA(lengths) || any(lengths < 1L)) return(NULL)
  if (!identical(nrow(samples), sum(lengths))) return(NULL)
  out <- if (length(unique(lengths)) > 1L) lengths else length(lengths)
  # Tempered SMC's chains on a marginal target start from particles already
  # drawn from the posterior, so their agreement says nothing about mixing,
  # and over their few draws R-hat reads autocorrelation: no R-hat for them,
  # here as in `fit$sample` (`.ctSampleNoRhat()`). Their effective size
  # stands.
  if (.ctSampleNoRhat(diagnostics)) attr(out, "rhat") <- FALSE
  out
}

# The convergence verdict as one line, from the tables the reader is about to
# see rather than from a second set of numbers.
#
# Deliberately the summary's own `Rhat` and `n_eff` columns and not
# `fit$sample$rhat`: the latter is the engine's split R-hat over the *raw*
# coordinates, this is the rank-normalised one over the transformed quantities
# actually tabulated, and a headline quoting a number that appears nowhere below
# it is worse than no headline.
#' @keywords internal
.ctBackendSampleNote <- function(fit, sections, chains) {
  worst <- NA_real_; worstname <- NA_character_
  fewest <- NA_real_; fewestname <- NA_character_
  for (section in sections) {
    if (!is.data.frame(section)) next
    if (!all(c("Rhat", "n_eff") %in% names(section))) next
    rhat <- suppressWarnings(as.numeric(section$Rhat))
    ess <- suppressWarnings(as.numeric(section$n_eff))
    labels <- rownames(section)
    if (any(is.finite(rhat))) {
      index <- which.max(replace(rhat, !is.finite(rhat), -Inf))
      if (is.na(worst) || rhat[index] > worst) {
        worst <- rhat[index]; worstname <- labels[index]
      }
    }
    if (any(is.finite(ess))) {
      index <- which.min(replace(ess, !is.finite(ess), Inf))
      if (is.na(fewest) || ess[index] < fewest) {
        fewest <- ess[index]; fewestname <- labels[index]
      }
    }
  }
  note <- paste0(.ctSampleDrawsLabel(if (length(chains) > 1L)
    list(chains = length(chains), chain_draws = chains) else
    list(chains = chains, draws = nrow(fit$estimate$rawposterior) %/% chains)),
    ".")
  # The thresholds are the ones `.ctSampleWarn()` warns at, so the summary and
  # the fit-time warning cannot disagree about whether a run failed.
  rhatmax <- .ctSampleRhatCeiling(fit$sample)
  # A sampler that reports no R-hat (tempered SMC: ceiling Inf, every Rhat NA)
  # is not sent to a column it does not fill.
  hasrhat <- is.finite(rhatmax) && is.finite(worst)
  # Whether the chains converged is R-hat's to say; divergent transitions are
  # given beside it as a share of the transitions (`.ctSampleDiagnosis()`).
  essnote <- if (is.finite(fewest))
    paste0("smallest n_eff ", round(fewest), " (", fewestname, ")") else ""
  if (hasrhat) {
    note <- paste0(note, if (worst > rhatmax) " The chains have not converged: "
      else " The chains converged: ", "worst R-hat ", signif(worst, 4), " (",
      worstname, ")", if (nzchar(essnote)) paste0(", ", essnote) else "", ".")
  } else if (.ctSampleNoRhat(fit$sample)) {
    note <- paste0(note, " Tempered SMC, which reports no R-hat",
      if (nzchar(essnote)) paste0("; ", essnote) else "", ".")
  } else if (nzchar(essnote)) {
    note <- paste0(note, " ", toupper(substr(essnote, 1L, 1L)),
      substring(essnote, 2L), ".")
  }
  divergent <- .ctSampleDivergent(fit$sample)
  if (divergent > 0L) {
    note <- paste0(note, " ", .ctSampleDivergentShare(fit$sample),
      .ctSampleTargetText(fit$sample),
      ", so the draws may under-represent where that happened.")
  }
  bound <- .ctSampleDivergentBound(fit$sample)
  if (bound > 0L) {
    note <- paste0(note, " ", bound, " transition", if (bound > 1L) "s" else "",
      " stopped at the random-effect correlation bound.",
      .ctSampleBoundRankNote(fit$sample))
  }
  if (hasrhat && worst > rhatmax) {
    # Not "these are not posterior summaries": a run can mix perfectly in the
    # population parameters and not at all in the random-effects scales, and it
    # commonly does. The reader is sent to the column rather than told to
    # discard the table.
    note <- paste0(note, " Any estimate with an R-hat above ", rhatmax,
      " is not a posterior summary. See fit$sample.")
  } else if (divergent > 0L) {
    note <- paste0(note, " See fit$sample.")
  } else if (is.finite(fewest) && fewest < .ctSampleEssFloor(fit$sample)) {
    note <- paste0(note, " Too few effective draws for reliable intervals.")
  }
  note
}

# What the interval check beside a curvature-only uncertainty found (`'hessian'`
# with `control$check`, a fit's default), in one sentence; NULL where it named
# no direction or did not run. Fit-level only: per parameter it names a third
# of the intervals that are off (review/REVIEW-fit-uncertainty-2026-10-25.md,
# section 5). The check is made where the intervals are drawn, so on a
# refined fit (`intoverpop = 'quadrature'`) it is the refined fit's. A fit
# that ended on a jump and was not refined has its intervals from the Laplace
# objective where it
# jumps: a check made there reads the jump, and the jump says what one would,
# that some unit's posterior is not one Gaussian basin.
.ctUncertaintyCheckNote <- function(fit) {
  u <- fit$uncertainty
  if (!identical(u$settings$method, "hessian")) return(NULL)
  if (!is.null(fit$laplace$jump) &&
      !identical(fit$laplace$correction$draws, "redrawn")) return(paste0(
    "Intervals are approximate, from the curvature where the Laplace ",
    "approximation jumps. ctFitUncertainty(fit, 'sample') gives intervals to report."))
  check <- u$details$normalcheck
  if (is.null(check)) return(NULL)
  if (!is.null(check$failed)) return(paste0("The interval check could not be ",
    "made (", check$failed, "), so intervals are from the curvature at the ",
    "estimate alone."))
  named <- if (is.matrix(check$directions)) ncol(check$directions) else 0L
  if (!named) return(NULL)
  # Out of how many: 7 directions of 300 and 7 of 9 read differently.
  of <- length(fit$estimate$raw)
  sprintf(paste0("The posterior is not normal in %d%s direction%s, so intervals ",
    "from the curvature at the estimate are approximate. ",
    "ctFitUncertainty(fit, 'sample') gives intervals to report."), named,
    if (of >= named) sprintf(" of %d", of) else "",
    if (max(named, of) > 1L) "s" else "")
}

.ctBackendSummary <- function(object, timeinterval = 1, digits = NULL, parmatrices = TRUE,
  residualcov = TRUE, ...) {
  has_posterior <- !is.null(object$estimate$rawposterior)

  out <- list()

  constrained <- .ctBackendConstrained(object)
  samples <- constrained$samples
  cells <- constrained$cells
  layout <- constrained$layout
  flat <- constrained$flat
  # The estimate through the same transforms, as the `50%` of each quantity
  # whose median it is exactly (`.ctExactMedians()`), which removes the draws'
  # noise from those rows. Only where the draws are the normal at the
  # estimate (`.ctFitCentredDraws()`); elsewhere every median is the draws'.
  centred <- .ctFitCentredDraws(object, samples)
  atest <- if (!is.null(centred))
    .ctBackendConstrained(object, matrix(as.numeric(object$estimate$raw), nrow = 1L))
  atlevel <- function(level, field, from = atest) {
    for (m in from$randomeffectlevels) if (identical(m$level, level)) return(m[[field]])
    NULL
  }

  # Non-NULL only for a Hamiltonian sample, and only while the draws still are
  # the ones the sampler produced: draws with no chains would make `n_eff` and
  # `Rhat` arithmetic rather than a diagnostic.
  chains <- .ctBackendSummaryChains(object, samples)
  # Which raw coordinates the reported covariance has no width for, so every
  # table below can mark its own rows as it builds them.
  nowidth <- .ctBackendNoWidthCoordinates(object, chains)
  # And which quantities computed from them have none, from the model at the
  # displaced estimate: the tables of a quantity per row take both answers.
  displaced <- if (length(nowidth)) {
    cached <- object$transformedpars
    if (is.null(cached)) .ctBackendDisplaced(object) else cached[["displaced"]]
  }
  lacking <- function(values) .ctBackendNoWidthValues(values,
    object$uncertainty$intervalcheck$directions)

  if (isTRUE(residualcov)) {
    residCovStd <- .ctBackendResidCovStd(object)
    if (!is.null(residCovStd)) {
      out$residCovStd <- residCovStd
      # As a field rather than only an attribute on the matrix: attributes do
      # not reliably survive the way a summary is assembled and printed, and
      # this is not decoration. The augmented, Laplace and sampled routes
      # condition the residuals on different things -- effects learned
      # observation by observation, effects from a subject's whole record, and
      # the posterior mean respectively -- so the same table means three
      # different quantities and a reader comparing fits needs to know which.
      out$residCovStdConditioning <- attr(residCovStd, "conditioning")
    }
  }

  if (length(constrained$randomeffectlevels) > 1L) {
    # More than one level, so nothing goes in the unlabelled slot: a bare
    # "Random-effects correlations" table would leave the reader guessing
    # whether it described spread between subjects or between studies. Each
    # level gets its own named section instead, and `$randomEffects` carries
    # them all for programmatic use.
    out$randomEffects <- constrained$randomeffectlevels
    for (lv in constrained$randomeffectlevels) {
      if (!is.null(lv$rawpopcorr)) {
        section <- .ctBackendSampleSummary(lv$rawpopcorr,
          chains = chains, at = atlevel(lv$level, "rawpopcorr"), raw = centred)
        section <- .ctBackendMarkNoWidth(section,
          .ctBackendNoWidthRows(nowidth, rownames(section), "rawcor_", lv$level) |
            lacking(atlevel(lv$level, "rawpopcorr", displaced)))
        section <- .ctBackendMarkNotFinite(section)
        out[[paste0("rawpopcorr.", lv$level)]] <- section
        note <- .ctBackendNotFiniteNote(section, "correlation")
        if (!is.null(note)) out[[paste0("rawpopcorr.", lv$level, "Note")]] <- note
      }
    }
  } else if (!is.null(constrained$rawpopcorr)) {
    out$rawpopcorr <- .ctBackendSampleSummary(constrained$rawpopcorr,
      z = nrow(samples) > 1L, chains = chains,
      at = atest$rawpopcorr, raw = centred)
    out$rawpopcorr <- .ctBackendMarkNoWidth(out$rawpopcorr,
      .ctBackendNoWidthRows(nowidth, rownames(out$rawpopcorr), "rawcor_") |
        lacking(displaced$rawpopcorr))
    out$rawpopcorr <- .ctBackendMarkNotFinite(out$rawpopcorr)
    out$rawpopcorrNote <- paste(c(
      "These reflect correlations between the raw / unconstrained parameters.",
      .ctBackendNotFiniteNote(out$rawpopcorr, "correlation")),
      collapse = " ")
  }

  # A `poprank` fit's regression coefficients are the mechanism, not the
  # result. What a reader wants from the individual differences is the same
  # thing they want from any multilevel fit -- how much each parameter varies
  # and how those spreads go together -- and that is the `popsd` and
  # `rawpopcorr` tables either way. So the coefficients are *not* printed, and
  # the structure is carried by a note beside the tables it qualifies instead.
  # `.ctBackendPopRegressionTable()` remains available for anyone who wants the
  # coefficients themselves, on the same footing as `rawpopcov`: reachable,
  # not in the way.

  if (!is.null(constrained$tipreds)) {
    out$tipreds <- .ctBackendSampleSummary(constrained$tipreds,
      z = nrow(samples) > 1L, chains = chains, at = atest$tipreds, raw = centred)
    flagged <- .ctBackendNoWidthRows(nowidth, rownames(out$tipreds)) |
      lacking(displaced$tipreds)
    out$tipreds <- .ctBackendMarkNoWidth(out$tipreds, flagged)
    out$tipredsNote <- paste(c(
      "Approximate (linearised) effects on the transformed parameters.",
      .ctBackendNoWidthNote(flagged)), collapse = " ")
  }
  # A smooth term's columns are one effect, and a coefficient of its basis says
  # nothing alone: the term is reported whole (R/ctTIpredSmooth.R), and
  # ctTIpredEffects() draws it.
  smooths <- .ctTIsmoothSummary(object)
  if (!is.null(smooths)) {
    columns <- .ctTIsmoothColumns(.ctBackendModel(object))
    if (!is.null(out$tipreds) && length(columns)) {
      pattern <- paste0("^tip_(", paste(columns, collapse = "|"), ")_")
      out$tipreds <- out$tipreds[!grepl(pattern, rownames(out$tipreds)), ,
        drop = FALSE]
      if (!nrow(out$tipreds)) out$tipreds <- out$tipredsNote <- NULL
    }
    out$smooths <- smooths
    out$smoothsNote <- paste0("Smooth terms: effective degrees of freedom ",
      "(for a TI predictor's, the linear trend included), the sd of the ",
      "penalised coefficients, for a TI predictor's the share of the target's ",
      "variance over persons the term accounts for (raw scale, against the ",
      "random effects' variance), and an approximate test of the whole term. ",
      "ctTIpredEffects() plots a TI predictor's, ctStateDependencePlot() a ",
      "state's.")
  }

  if (isTRUE(parmatrices)) {
    # One materialization, five collapses -- not five calls to
    # .ctBackendSummaryMatrices(), each of which would ask the engine for the
    # same arrays again.
    model <- .ctBackendModel(object)
    build <- function(from) .ctSummaryArrays(from,
      continuoustime = model$continuoustime, latentNames = model$latentNames,
      manifestNames = model$manifestNames, TDpredNames = model$TDpredNames,
      timeinterval = timeinterval)
    arrays <- build(.ctBackendPopArraysFromFlat(flat, layout, .ctBackendSpec(object),
      .ctBackendT0MeansCached(object, constrained)))
    # The matrices at the estimate give the `50%` where it is exact, as in the
    # other tables.
    exact <- if (!is.null(atest)) list(raw = centred, at = build(
      .ctBackendPopArraysFromFlat(atest$flat, layout, .ctBackendSpec(object),
        atest$t0population)))
    collapse <- function(calcfunc, calcfuncargs, exact = NULL)
      .ctCollapseArrays(arrays, calcfunc, calcfuncargs, exact)
    collapsed <- list(Mean = collapse(mean, list()))
    if (has_posterior) {
      collapsed$sd <- collapse(stats::sd, list(na.rm = TRUE))
      for (probability in c(.025, .5, .975)) {
        collapsed[[paste0(probability * 100, "%")]] <- collapse(stats::quantile,
          list(probs = probability), if (probability == .5) exact)
      }
      names(collapsed) <- c("Mean", "sd", "2.5%", "50%", "97.5%")
    }
    d <- data.frame(ctModelUnlist(collapsed$Mean, matnames = names(collapsed$Mean)))
    colnames(d)[colnames(d) %in% "value"] <- "Mean"
    for (name in setdiff(names(collapsed), "Mean")) {
      d[[name]] <- ctModelUnlist(collapsed[[name]], names(collapsed$Mean))$value
    }
    d$param <- NULL
    # The cells without a width: each parameter's own, and any whose value
    # moves along the directions left out of the covariance.
    if (length(nowidth)) {
      held <- cells[!cells$randomeffect & .ctBackendNoWidthRows(nowidth,
        .ctBackendParameterNames(cells)), , drop = FALSE]
      place <- function(x) paste(x$matrix, x$row, x$col)
      flagged <- place(d) %in% place(held)
      if (!is.null(displaced)) {
        moved <- build(.ctBackendPopArraysFromFlat(displaced$flat, layout,
          .ctBackendSpec(object), displaced$t0population))
        moved <- lapply(moved[names(collapsed$Mean)], function(a)
          array(as.numeric(lacking(matrix(a, nrow = dim(a)[1L]))), dim(a)[-1L]))
        flagged <- flagged | ctModelUnlist(moved, names(collapsed$Mean))$value > 0
      }
      d <- .ctBackendMarkNoWidth(d, flagged)
      d$nowidth <- flagged
    }
    d <- .ctSummaryParmatricesRows(d)
    # A model with no PARS still carries a 1x1 PARS matrix, which printed as a
    # row of zeros among the estimates -- a matrix the user never mentioned,
    # reported as though it were a result. Dropped when it says nothing.
    parsrows <- d$matrix %in% "PARS"
    if (any(parsrows)) {
      values <- as.matrix(d[parsrows, intersect(names(d),
        c("Mean", "sd", "2.5%", "50%", "97.5%")), drop = FALSE])
      if (all(!is.finite(values) | values == 0)) d <- d[!parsrows, , drop = FALSE]
    }
    flagged <- d$nowidth
    d$nowidth <- NULL
    out$parmatrices <- d

    # The note comes from the shared classifier (R/ctContextDependence.R)
    # rather than from the engine's `statedep` count, because that count does
    # not distinguish an individually varying parameter's carrier state -- which
    # is reported exactly and needs no caveat -- from a genuinely dynamic
    # reference, which does.
    note <- c(.ctContextNote(.ctFitConditionalCells(object),
      .ctContextPopLabel, .ctContextRemedy(object)), .ctBackendNoWidthNote(flagged))
    if (length(note)) out$parmatNote <- paste(note, collapse = " ")
  }

  # The population sds the random-effect check names (R/ctBackendEffectInformation.R)
  # are reported as a coordinate with no width is: the estimate, and no sd,
  # interval or z. Their standard error is the Hessian's, repaired where the
  # direction is flat, and where it is not it still claims a precision the
  # data do not give: on AnomAuth the exact likelihood is flat to 0.03 nats
  # from a drift sd of zero to 0.31. Only where the draws come from that
  # Hessian, as `.ctBackendNoWidthCoordinates()` has it; a sampled fit's
  # spread is its chains'. `[[`: a fit made before the check has no `effects`.
  identifiability <- object[["identifiability"]]
  effects <- if (is.list(identifiability)) identifiability[["effects"]] else NULL
  weakrows <- if (is.null(chains)) .ctEffectRows(effects, "weak") else NULL
  undetermined <- union(nowidth, weakrows$coordinate)
  if (length(constrained$randomeffectlevels) > 1L) {
    for (lv in constrained$randomeffectlevels) {
      if (!is.null(lv$popsd)) {
        section <- .ctBackendSampleSummary(lv$popsd,
          chains = chains, at = atlevel(lv$level, "popsd"), raw = centred)
        out[[paste0("popsd.", lv$level)]] <- .ctBackendMarkNoWidth(section,
          .ctBackendNoWidthRows(undetermined, rownames(section), "popsd_",
            lv$level) | lacking(atlevel(lv$level, "popsd", displaced)))
      }
    }
  } else if (!is.null(constrained$popsd)) {
    out$popsd <- .ctBackendSampleSummary(constrained$popsd,
      chains = chains, at = atest$popsd, raw = centred)
    out$popsd <- .ctBackendMarkNoWidth(out$popsd,
      .ctBackendNoWidthRows(undetermined, rownames(out$popsd), "popsd_") |
        lacking(displaced$popsd))
    out$popsd <- .ctBackendMarkNotFinite(out$popsd)
  }
  # Said here because this is the table it qualifies: some of these spreads
  # were estimated and some follow from the dimension structure, and a reader
  # cannot tell which from the numbers. The non-finite sentence joins it rather
  # than replacing it -- both can be true of one table.
  popsdnote <- c(.ctBackendPopRegressionNote(.ctBackendSpec(object)),
    .ctBackendPopBlocksNote(.ctBackendSpec(object)))
  popsdnote <- c(popsdnote,
    .ctBackendNotFiniteNote(out$popsd, "standard deviation"))
  # The random effects the data barely inform, from the check the fit made
  # at its estimate. Here because these are the spreads it qualifies; on a
  # multilevel fit the note follows the per-level tables.
  weak <- .ctEffectAdvice(effects)
  if (length(popsdnote) && !is.null(out$popsd)) {
    out$popsdNote <- paste(popsdnote, collapse = " ")
  }
  if (length(weak)) out$popsdNote <- paste(c(out$popsdNote, weak,
    if (!is.null(weakrows)) if (nrow(weakrows) > 1L)
      "Those population sds are shown with their medians only: no sd, interval or z."
      else "That population sd is shown with its median only: no sd, interval or z.",
    "See fit$identifiability$effects."), collapse = " ")

  fixed <- cells[!cells$randomeffect & !(cells$stated %in% TRUE), , drop = FALSE]
  # A `poprank` fit's loadings are free parameters, so without this they
  # appear here as `poploading_df11_dim1` beside the model's own parameters --
  # an internal coordinate in the one table a reader treats as the answer.
  # Dropped, every row of the loading matrix: the regressed rows'
  # (`coefficients`) and the basis rows' (`loadings`), which were shown until
  # the names were aligned with the engine's. The note under `popsd` says the
  # structure, and `npar` still counts them.
  popregression <- .ctBackendSpec(object)$model$popregression
  # An s() term's coefficients say nothing alone either: the term is reported
  # whole, in `smooths` (R/ctStateSmooth.R).
  internal <- c(popregression$coefficients$coefficient,
    popregression$loadings$loading,
    unlist(lapply(.ctBackendSpec(object)$model$statesmooths, `[[`, "coefs")))
  if (length(internal)) {
    fixed <- fixed[!(.ctBackendParameterNames(fixed) %in% internal), , drop = FALSE]
  }
  out$popmeans <- .ctBackendSampleSummary(
    .ctBackendPopCellsFromFlat(flat, fixed, layout),
    chains = chains, raw = centred, at = if (!is.null(atest))
      .ctBackendPopCellsFromFlat(atest$flat, fixed, layout))
  # A model parameter's raw coordinate is spelled the same way here as in the
  # raw vector, so no prefix -- see `.ctBackendRawParameterNames()`. Marked
  # too, because a flat direction is not confined to random-effect
  # coordinates: a free loading against a diffusion is the textbook case and
  # both of those are population means.
  out$popmeans <- .ctBackendMarkNoWidth(out$popmeans,
    .ctBackendNoWidthRows(nowidth, rownames(out$popmeans)))
  offdiagonal <- fixed[fixed$matrix %in% .ctCovSystemMatrices &
    fixed$row != fixed$col, , drop = FALSE]
  out$popNote <- paste0("Population values on the transformed scale.",
    .ctCovParameterNote(.ctBackendParameterNames(offdiagonal), offdiagonal$matrix))
  anchors <- .ctBackendSpec(object)$anchors
  if (length(anchors$index)) out$popNote <- paste0(out$popNote,
    " Population means stated in the model, not estimated: ",
    paste0(anchors$param, " = ", format(anchors$value), collapse = ", "), ".")

  # Immediately after the parameters it re-expresses, because the `threshold_`
  # rows above are gaps and are not readable on their own -- which is the whole
  # reason this section exists.
  thresholds <- .ctThresholdSummary(object, flat, layout, chains = chains)
  if (!is.null(thresholds)) {
    flagged <- if (is.null(displaced)) FALSE else
      lacking(.ctThresholdValues(object, displaced$flat, layout))
    out$thresholds <- .ctBackendMarkNoWidth(thresholds, flagged)
    out$thresholdsNote <- paste(c(paste0("Where each category boundary sits on the ",
      "latent process: 'y1 2|3' is the point above which y1 is answered 3 ",
      "rather than 2. The threshold_ rows in the population means are the ",
      "estimated gaps between these, which is what keeps them ordered."),
      .ctBackendNoWidthNote(flagged)), collapse = " ")
  }

  # How many units each level of a nested id has: the random-effect tables
  # above are per level, and nothing else in the summary says how many units
  # each level's spread was estimated from.
  base <- .ctFitBaseModel(object)
  if (length(base$groupIDnames)) {
    data <- .ctBackendSpec(object)$data
    levels <- c(base$subjectIDname, base$groupIDnames)
    counts <- vapply(levels, function(l) length(unique(data[[l]])), integer(1))
    out$units <- paste(paste(counts, levels), collapse = " within ")
  }
  # A sampled fit's point is the posterior median, and the log likelihood and
  # posterior it carries are the placement optimisation's, at another point --
  # under SAEM placement, the start. Neither they nor an AIC describe a
  # posterior sample; ctLOO() compares those.
  sampled <- !is.null(object$sample)
  logposterior <- object$estimate$logposterior
  if (is.null(logposterior)) logposterior <- object$estimate$loglik
  # With sampling weights the objective is the weighted log likelihood (plus
  # any prior), and without a prior calling it a posterior would be wrong: it
  # is reported as what it is, below, and the posterior only when a prior made
  # it something more.
  weighted <- .ctFitWeighted(object)
  if (!sampled && (!weighted || !isTRUE(all.equal(as.numeric(logposterior),
      as.numeric(object$estimate$loglik_weighted))))) out$logposterior <- logposterior
  # Without priors these are the same number; the shared print method (not
  # this builder) skips the duplicate row -- see
  # summaryCtStanFitLoglikDuplicatesPosterior() in R/summary.ctStanFit.R.
  # The likelihood is always returned, priors or not.
  if (!sampled) out$loglik <- object$estimate$loglik
  if (!sampled && identical(object$estimate$loglik_method, "checked")) {
    out$loglikNote <- paste0("The log likelihood is Laplace's (",
      format(object$estimate$loglik_laplace, digits = 8), ") plus its error, ",
      "integrated by the random-effects check: ",
      .ctLoglikCheckedError(object$estimate), ".")
  }
  if (!sampled && identical(object$estimate$loglik_method, "variational")) {
    out$loglikNote <- paste0("The log likelihood is integrated by the random-effects ",
      "check at the estimate: ", .ctLoglikCheckedError(object$estimate), ". The ",
      "variational bound the fit maximised is ",
      format(object$estimate$loglik_lowerbound, digits = 8), ".")
  }
  if (!sampled && identical(object$estimate$loglik_method, "variational_bound")) {
    out$loglikNote <- paste0("The log likelihood is the variational lower bound ",
      "the fit maximised. With checks = TRUE the random-effects check integrates it.")
  }
  # A refined fit's value is the placed rules' sum, with their error as print()
  # gives it (`fit$laplace$correction$error`); nothing is said where the error
  # is zero, as on a linear Gaussian fit, whose screen flags nothing. Not
  # "Laplace's plus its error": `loglik_laplace` is Laplace's where the climb
  # started, not at this estimate.
  quaderror <- object$laplace$correction$error
  if (!sampled && identical(object$estimate$loglik_method, "quadrature") &&
      is.list(quaderror) && isTRUE(is.finite(quaderror$nats)) &&
      isTRUE(quaderror$nats > 0)) {
    out$loglikNote <- paste0("The log likelihood is integrated by quadrature: ",
      "within ", format(quaderror$nats, digits = 2), ".")
  }
  if (weighted) {
    w <- .ctBackendSpec(object)$subject_weights
    out$weights <- sprintf("%d subjects, relative weights %s to %s (mean 1)",
      length(w), signif(min(w), 3), signif(max(w), 3))
    out$loglik_weighted <- object$estimate$loglik_weighted
  }
  out$npars <- length(object$estimate$raw)
  # A smooth counts by its effective degrees of freedom, not its columns.
  penalty <- .ctBackendSpec(object)$penalty
  effective <- out$npars
  if (!is.null(penalty) && nrow(penalty) && !is.null(penalty$edf) &&
      all(is.finite(penalty$edf))) {
    effective <- out$npars - sum(penalty$m) + sum(penalty$edf)
  }
  # A weighted fit maximises a pseudo-likelihood, whose differences are not
  # chi-square, so it has no AIC.
  if (!weighted && !sampled) out$aic <- 2 * effective - 2 * object$estimate$loglik
  # How far this estimate is from the optimum, when the curvature to say so was
  # computed. Absent rather than zero when it was not -- `estonly = TRUE`
  # computes no Hessian, and reporting a gap of zero for a fit nobody checked
  # would be the most expensive kind of wrong answer here.
  certification <- object$uncertainty$certification
  if (!is.null(certification) && is.finite(certification$gap)) {
    # As a sentence, with where the exact value is kept. A gap worth reporting
    # spans 1e-8 to 1e2; when summaries rounded to three decimals, a converged
    # fit's 1.9e-04 printed as `0`, a measurement turned into a claim of
    # exactness.
    out$optimgapNote <- paste0(
      "Predicted objective still available at this estimate: ",
      signif(certification$gap, 3), " (joint displacement ",
      signif(certification$lambda, 3),
      " in the information metric). Status: ",
      .ctBackendCertificationStatus(certification),
      ". Exact value: fit$uncertainty$certification$gap.")
  }
  # Named for what they are. "Number of samples" on an optimised fit meant the
  # uncertainty draws and read as MCMC samples -- a fit that never sampled
  # reporting a sample count.
  if (has_posterior) {
    out[[if (isTRUE(object$args$resolved$optimize %in% FALSE)) "nsamples" else "ndraws"]] <-
      nrow(object$estimate$rawposterior)
  }
  likelihood <- object$uncertainty$settings$control$likelihood
  checknote <- .ctUncertaintyCheckNote(object)
  out$uncertaintyNote <- if (!is.null(chains)) {
    # A sampled fit ran no uncertainty pass, and saying it did was not a
    # cosmetic slip: `uncertainty$settings$method` is NULL on this route, so the
    # note read "intervals from ctOptimUncertainty(uncertainty='')" -- a normal
    # approximation named on the one fit that does not use one.
    paste0("Julia backend; intervals from posterior draws (",
      if (identical(object$sample$sampler, "saem")) "SAEM kernel" else
      if (identical(object$sample$sampler, "smc")) "tempered SMC" else "NUTS",
      ") pushed through the transforms.")
  } else if (has_posterior) {
    # Draws taken on the quadrature hybrid say what that density is known to
    # (`fit$laplace$correction$error`, piece B of the fitting consolidation).
    error <- if (!is.null(object$uncertainty$details$laplace_correction$error))
      object$laplace$correction$error else NULL
    paste0("Julia backend; intervals from ctFitUncertainty(method = '",
      object$uncertainty$settings$method, "'", if (length(likelihood))
        paste0(", ", .ctLikelihoodWords(likelihood)),
      ") draws pushed through the transforms.",
      if (!is.null(error) && isTRUE(is.finite(error$nats))) paste0(
        " The density drawn from is the quadrature hybrid, known to within ",
        signif(error$nats, 2), " nats (", signif(error$se, 2),
        " standard errors)."),
      if (!is.null(checknote)) paste0(" ", checknote))
  } else {
    paste0("Julia backend; point estimates only. ",
      "Run ctFitUncertainty() for standard errors and intervals.")
  }
  # One sentence, in the note that is already about what the intervals are, and
  # only when there is something to say -- rather than a section that appears
  # on some fits and not others, which is a summary shape this codebase does
  # not vary. The NAs in the tables above are the marker; this says what they
  # are and where to read the detail.
  if (length(nowidth)) {
    named <- utils::head(nowidth, 6)
    out$uncertaintyNote <- paste0(out$uncertaintyNote,
      " No curvature at the estimate along ", paste(named, collapse = ", "),
      if (length(nowidth) > 6) ", ..." else "",
      ", so sd, interval and z are NA for ",
      if (length(nowidth) > 1L) "those coordinates" else "that coordinate",
      " and for what depends on ", if (length(nowidth) > 1L) "them" else "it",
      ". See fit$uncertainty$intervalcheck and fit$identifiability.")
  }

  # The convergence verdict, first, so that a reader who never opens a table
  # still meets it. The case this exists for returned in five minutes with two
  # chains 384,000 log units apart and a summary that read like any other.
  if (!is.null(chains)) {
    out <- c(list(sampleNote = .ctBackendSampleNote(object, out, chains)), out)
  }

  # Matrices become data frames exactly as summary.ctStanFit does, so the shared
  # print method treats a one-manifest residual covariance as a table rather
  # than as a bare scalar. Nothing is rounded: `digits` is for the print method.
  out <- lapply(out, function(x) {
    if ("matrix" %in% class(x)) x <- data.frame(x, check.names = FALSE)
    x
  })
  attr(out, "digits") <- digits
  # Two classes, one print method: the sections are named as
  # print.summary.ctStanFit expects, so it prints these unchanged and there is
  # no second printer to keep in step. The extra class is there for code that
  # wants to tell a backend summary apart -- notably, one whose intervals come
  # from a normal approximation rather than from HMC.
  class(out) <- c("summary.ctBackendFit", "summary.ctStanFit")
  out
}

# Prior prediction errors, and what they were conditioned on.
#
# `errprior = y - yprior` is the only part of a filter pass any summary reads --
# `.ctBackendResidCovStd()` here and `summary.ctStanFit()` are the two callers,
# and both want exactly this. Caching the whole filter output for it was 18
# arrays where one was wanted, and on the julia backend that is a bridge
# transfer rather than a memory cost: `etacov` alone is `nrows * nlatent^2`.
#' @keywords internal
.ctBackendPriorErrors <- function(fit) {
  observed <- .ctFitObservedY(fit)
  # `y` from the engine is the *prior prediction*; the observations are already
  # on this side. So only that one array need cross, not the covariances.
  raw <- try(.ctBackendKalmanRaw(fit, as.numeric(fit$estimate$raw),
    subjectmatrices = FALSE, fields = "y"), silent = TRUE)
  if (inherits(raw, "try-error") || is.null(raw$y)) return(NULL)
  # The engine hands this back manifest-major, and sometimes with a leading
  # sample dimension, so the shape is rebuilt from the length rather than
  # trusted. `.ctBackendPriorErrors` is checked against a full filter pass in
  # the test suite, which is what pins the ordering.
  # The engine stacks three predictions -- prior, updated, smoothed -- as
  # `3 x nrows x nmanifest`. The first is the one a prior residual is defined
  # against.
  predicted <- raw$y
  if (length(dim(predicted)) == 3L) {
    predicted <- predicted[1L, , , drop = TRUE]
  }
  predicted <- matrix(as.numeric(predicted), nrow = nrow(observed))
  if (!identical(dim(predicted), dim(observed))) return(NULL)
  errors <- observed - predicted
  attr(errors, "conditioning") <- .ctFitResidualConditioning(fit)
  errors
}

# Whichever backend and route produced the fit, say what the residuals are
# conditional on. The three answers are genuinely different quantities and a
# reader comparing them across fits needs to know which they have. A model
# with no random effects has nothing to say here: every residual is
# conditional on the parameters alone, and the last answer, reached by
# elimination, described effects such a model does not have (the ctsem
# book's N = 1 model). A fit whose structure cannot be read keeps the note.
#' @keywords internal
.ctFitResidualConditioning <- function(fit) {
  if (!isTRUE(tryCatch(.ctFitHasRandomEffects(fit), error = function(e) TRUE))) {
    return(NULL)
  }
  sampled <- !is.null(fit$sample) ||
    identical(fit$uncertainty$settings$method, "sampling")
  laplace <- !is.null(fit$model_spec$laplace)
  if (sampled && laplace) {
    return(paste("at the posterior median of the population parameters, with each",
      "subject's random effects re-estimated from their whole record"))
  }
  if (laplace) {
    return(paste("on each subject's random effects estimated from their whole",
      "record, so these are smoothed rather than filtered residuals"))
  }
  paste("on random effects carried as states and learned observation by",
    "observation, so early residuals for a subject are larger than late ones")
}

# The prior errors, from wherever this fit keeps them.
#' @keywords internal
.ctFitPriorErrors <- function(fit) {
  # The note is read off the fit each time rather than trusted from when the
  # errors were stored, so a fit kept from an earlier version says what this
  # one would.
  if (!is.null(fit$priorerrors)) {
    errors <- fit$priorerrors
    attr(errors, "conditioning") <- .ctFitResidualConditioning(fit)
    return(errors)
  }
  # Older objects, and the Stan path, keep a whole filter pass.
  cached <- if (!is.null(fit$kalman)) fit$kalman else fit$stanfit$kalman
  if (!is.null(cached$errprior)) {
    errors <- matrix(cached$errprior, ncol = ncol(.ctFitObservedY(fit)))
    attr(errors, "conditioning") <- .ctFitResidualConditioning(fit)
    return(errors)
  }
  if (inherits(fit, "ctJuliaFit")) return(.ctBackendPriorErrors(fit))
  NULL
}
