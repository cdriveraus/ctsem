# Prediction and Kalman output for backend='julia' ---------------------------
#
# `ctKalman()` / `ctPredict()` read four arrays: prior, filtered and smoothed
# states and observations for every data row. The engines now produce those from
# the same forward pass they use for the likelihood (see `kalman.hpp` and
# `kalman_trace.jl`), so everything downstream -- unpacking, standardised
# residuals, naming, melting, plotting -- is the code Stan fits already use,
# reached through `.ctKalmanArrayAssemble()`.
#
# What is genuinely backend-specific is only the two steps around that:
#
#   * getting the arrays out of the engine (`.ctBackendKalmanRaw`), and
#   * preparing the data to filter, when the caller wants a subset of subjects,
#     a finer time grid than the data has, or observations withheld
#     (`.ctBackendKalmanSpec`).
#
# The second is done by rebuilding the *data*, not by editing a prepared
# structure. Stan interpolates by inserting rows into `standata` and remerging;
# the engines take a `datalong`, so inserting the rows there and re-preparing is
# both simpler and impossible to get subtly out of step with what a fresh fit to
# the same frame would do.

# Whether `fit` is a julia backend fit. `model_spec` is set only by the julia
# path (see .ctFitJuliaBackendImpl / .ctJuliaSampleFit in R/ctJuliaBackend.R
# and R/ctBackendSample.R), so its presence is a reliable backend test -- and,
# since a julia fit now also carries `$standata` (for `$data`/`$standata`
# parity with a stan fit, see R/ctFit.R), no longer one that presence of
# `$standata` can make. The functions below use this to keep a julia fit
# routed through its own `model_spec`, which is what stays in the row order
# the engine actually used: ctPostPredData() zips several of these accessors
# together by row position, and mixing one that reads `$standata` with others
# that read `model_spec` would misalign rows the moment the two disagree on
# ordering, silently.
.ctFitIsJulia <- function(fit) !is.null(fit$model_spec)

# Whether `x` is a fit. A fit saved by ctsem 3.x carries the class ctStanFit
# alone.
.ctIsFit <- function(x) inherits(x, c('ctFit', 'ctStanFit'))

# The original-id to internal-index mapping, for the backends that do not carry
# a `standata`. ctPredict() speaks in the user's own subject ids and the filter
# speaks in positions, so something has to hold the correspondence.
.ctFitIdMap <- function(fit) {
  if (!.ctFitIsJulia(fit) && !is.null(fit$standata$idmap)) return(fit$standata$idmap)
  spec <- .ctBackendSpec(fit)
  ids <- unique(spec$data[[.ctFitModelObject(fit)$subjectIDname]])
  data.frame(original = ids, new = seq_along(ids), stringsAsFactors = FALSE)
}

# The subjects a caller names, as ctsem's numbering 1..N. Names that are all
# ids in the data are read as those; otherwise integers in 1..N are read as the
# numbering, with a message, as ctPredict() always has. realid = FALSE reads
# the numbering without looking at the ids. The result carries `realid`, how
# the names were read, and `ids`, what to label the subjects with in output.
.ctResolveSubjects <- function(fit, subjects, realid = TRUE) {
  idmap <- .ctFitIdMap(fit)
  original <- idmap[, 1]
  if (is.factor(original)) original <- as.character(original)
  position <- as.integer(idmap[, 2])
  asked <- as.character(subjects)
  short <- function(x) paste0(paste(utils::head(x, 5), collapse = ', '),
    if (length(x) > 5) ', ...' else '')
  if (realid && length(asked) && all(asked %in% as.character(original))) {
    out <- position[match(asked, as.character(original))]
    attr(out, 'realid') <- TRUE
    attr(out, 'ids') <- original[match(asked, as.character(original))]
    return(out)
  }
  number <- suppressWarnings(as.numeric(asked))
  if (length(asked) && all(!is.na(number)) && all(number %in% position)) {
    if (realid) message('Subjects ', short(setdiff(asked, as.character(original))),
      ' are not ids in the data, so the subjects were read as ctsem\'s numbering, 1 to ',
      length(position), '.')
    out <- as.integer(number)
    attr(out, 'realid') <- FALSE
    attr(out, 'ids') <- as.integer(number)
    return(out)
  }
  missing <- if (realid) setdiff(asked, as.character(original)) else asked[!number %in% position]
  stop(call. = FALSE, 'Subjects not found: ', short(missing), '. Give ids from the data',
    if (realid) paste0(', or ctsem\'s numbering 1 to ', length(position)), '.')
}

# Which levels of random effect a Laplace trajectory is built from.
#
# Naming a level means "this level and every level outside it": the innermost
# id gives each subject its own trajectory, an outer id gives the group mean --
# every subject in a study sharing one -- and 'population' gives the trajectory
# implied by the population parameters alone. The rule is the same one
# `_laplace_restrict_levels` applies, stated once here in the user's terms.
.ctBackendLaplaceLevel <- function(spec, effects) {
  if (is.null(spec$laplace)) return(1L)
  names <- vapply(.ctSpecRandomEffectLevels(spec), function(x) x$name,
    character(1))
  if (identical(effects, "population")) return(length(names) + 1L)
  position <- match(effects, names)
  if (is.na(position)) {
    stop("randomEffects must be 'population' or one of the model's id names (",
      paste(names, collapse = ", "), "), not '", effects, "'.", call. = FALSE)
  }
  as.integer(position)
}

# What a Laplace fit's trajectories are conditional on, for the calls that
# return trajectories. Silent for every other kind of fit.
.ctBackendLaplaceTrajectoryNote <- function(spec, randomEffects) {
  if (is.null(spec$laplace)) return(invisible(NULL))
  if (is.null(randomEffects)) randomEffects <- .ctSpecRandomEffectLevels(spec)[[1L]]$name
  # Validates the name here rather than leaving a bad one to error further in,
  # where the message would be about a level index.
  from <- .ctBackendLaplaceLevel(spec, randomEffects)
  variational <- .ctBackendVariational(spec)
  kind <- if (variational) "Variational fit: " else "Laplace fit: "
  if (.ctBackendSequentialApplies(spec, from)) {
    message(kind, "predicted and updated trajectories condition on each ",
      "subject's earlier data only (random effects at their ",
      if (variational) "approximation" else "posterior", " given ",
      "it); smoothed ones on the whole record.")
    return(invisible(NULL))
  }
  # A Laplace fit's effects are conditional modes; a 'none' fit samples them,
  # and calling a draw a mode would be a different claim about the same number.
  sampled <- identical(.ctBackendIntOverPop(spec), "none")
  message(if (sampled) "Sampled random effects: " else kind,
    "trajectories are conditional on random effects ",
    if (sampled) "drawn for each subject" else
      "estimated from each subject's whole record",
    ", so they are the smoothed equivalent rather than filtered. ",
    "randomEffects='", as.character(randomEffects), "'.")
  invisible(NULL)
}

# Whether a trajectory's predicted and updated passes can take each subject's
# random effects from its earlier data alone (`ctsem_laplace_sequential`): a
# Laplace fit, not a sampled one, a single level of random effects, and those
# effects in the trajectory. A nested unit's group effects are shared, so one
# member's truncated record would move them for the others.
.ctBackendSequentialApplies <- function(spec, from = 1L) {
  !is.null(spec$laplace) && !identical(.ctBackendIntOverPop(spec), "none") &&
    length(spec$laplace$levels) == 1L && identical(as.integer(from), 1L)
}

# `subjectvalues`, on the Laplace route: each subject's raw vector before
# TI-predictor effects, one row per subject of this specification, in place of
# the modes -- a draw of plausible values (`.ctBackendPlausibleValues()`).
.ctBackendKalmanRaw <- function(fit, raw, subjectmatrices = TRUE,
  randomEffects = NULL, fields = NULL, sequential = FALSE, compact = FALSE,
  subjectvalues = NULL, linear = FALSE) {
  # One raw vector for every subject, or on the filter's route a matrix with
  # one row per subject (`ctsem_kalman`'s second form).
  persubject <- is.matrix(raw)
  if (persubject) storage.mode(raw) <- "double" else raw <- as.numeric(raw)
  spec <- .ctBackendSpec(fit)
  if (persubject && !is.null(spec$laplace)) {
    stop("Internal: per-subject parameters are for the filter's route.",
      call. = FALSE)
  }
  module <- .ctJuliaModule(spec$project)
  hybrid <- .ctBackendHybridReports(spec)
  arguments <- list(.ctJuliaObjective(fit, layer = !hybrid),
    if (persubject) .ctJuliaPut(raw) else .ctJuliaNumericVector(raw),
    subject_matrices = isTRUE(subjectmatrices))
  if (length(fields)) arguments$fields <- .ctJuliaVector(as.character(fields))
  # `compact`: only what the misfit tests read (`_ctsem_kalman_compact`) --
  # `eta12`, `etavar12`, `y1`, `ycov1` -- in place of the full arrays, whose
  # transfer was most of an adequacy pass.
  if (isTRUE(compact)) arguments$compact <- TRUE
  # `linear`: also `ylin`, `ylinvar` and `yprob`, the linear predictors behind
  # the response-scale values and the category probabilities.
  linear <- isTRUE(linear) && !isTRUE(compact)
  if (linear) arguments$linear <- TRUE
  from <- 1L

  # The Laplace route is the same call with two more keywords: which levels of
  # random effect to build the trajectory from, and -- when this specification
  # filters different rows than the fit did -- the fitted modes to use. The
  # engine dispatches on the objective type, so `from_level` must not be sent
  # on the augmented route at all, which is what the branch is for; everything
  # else about the call is shared and used to be written out twice.
  if (!is.null(spec$laplace)) {
    if (is.null(randomEffects)) randomEffects <- .ctSpecRandomEffectLevels(spec)[[1L]]$name
    from <- .ctBackendLaplaceLevel(spec, randomEffects)
    arguments$from_level <- as.integer(from)
    # Modes from the fit, not from whatever rows this call happens to filter
    # over. `.ctBackendKalmanSpec` attaches the fitted specification when it
    # rebuilds; without one, this specification *is* the fit's and there is
    # nothing to carry. Before TI-predictor effects: the filter adds those
    # itself, so vectors that carried them would have them twice.
    source <- attr(fit, "laplaceSource")
    if (!is.null(subjectvalues)) {
      arguments$subject_values <- .ctJuliaPut(as.matrix(subjectvalues))
    } else if (!is.null(source)) {
      subjects <- attr(fit, "laplaceSubjects")
      fitted <- .ctBackendJuliaValue(module$ctsem_laplace_subject_values(
        .ctJuliaObjective(source, layer = !hybrid), .ctJuliaNumericVector(raw),
        from_level = as.integer(from), ti_effects = FALSE))
      # Laid out for this specification, whose integrated missing TI values
      # sit where its own subjects read them.
      arguments$subject_values <- .ctJuliaPut(.ctJuliaSubjectValuesFor(
        as.matrix(fitted)[subjects, , drop = FALSE], source, spec))
    }
  }

  result <- .ctBackendJuliaValue(do.call(module$ctsem_kalman, arguments))
  if (!is.null(result$subject)) result$subject <- as.integer(result$subject)
  # Predicted and updated passes from each subject's earlier data alone, and
  # each row's log predictive density with them; the smoothed pass from the
  # whole record, the effects' uncertainty added as in the others (under
  # 'mixture' it stays the plug-in one). Asked for by the calls that
  # return trajectories; the others compare like with like through the plug-in.
  # `sequential = 'mixture'`: the same rows from the model's exact predictive,
  # the random effects integrated by importance sampling against their
  # posterior given each row's predecessors (ctsem_laplace_sequential_mixture)
  # rather than at each truncated record's mode by the delta method -- on the
  # objective that integrates own variances in the filter, so those are
  # marginalised exactly inside each draw rather than sampled.
  mixture <- identical(sequential, 'mixture')
  if ((isTRUE(sequential) || mixture) && .ctBackendSequentialApplies(spec, from)) {
    seq <- .ctBackendJuliaValue(if (mixture)
      module$ctsem_laplace_sequential_mixture(.ctJuliaObjective(fit),
        .ctJuliaNumericVector(raw),
        particles = as.integer(getOption('ctsem.sequential.particles', 512L)),
        seed = as.integer(getOption('ctsem.sequential.seed', 20261011L)),
        compact = isTRUE(compact)) else
      module$ctsem_laplace_sequential(arguments[[1L]], .ctJuliaNumericVector(raw),
        compact = isTRUE(compact), linear = linear))
    if (mixture) result$ess <- as.numeric(seq$ess)
    # The Gaussian items' distribution functions under the mixture, for errors
    # that are standard normal where the mixture is not (.ctAdequacyErrors).
    if (mixture) {
      result$pitgauss <- seq$pitgauss
      result$pitseq <- seq$pitseq
    }
    # Non-Gaussian items' distribution function bounds, from the same draws.
    if (mixture && !is.null(result$pitlower)) {
      result$pitlower <- seq$pitlower
      result$pitupper <- seq$pitupper
      result$pittime <- seq$pittime
    }
    if (isTRUE(compact)) {
      for (f in c("eta12", "etavar12", "y1", "ycov1")) result[[f]] <- seq[[f]]
    } else {
      # The sequential pass has a smoothed slot; the mixture has none.
      for (f in c("eta", "y")) {
        if (!is.null(result[[f]])) result[[f]][seq_len(dim(seq[[f]])[1L]), , ] <- seq[[f]]
      }
      for (f in c("etacov", "ycov")) {
        if (!is.null(result[[f]])) {
          result[[f]][seq_len(dim(seq[[f]])[1L]), , , ] <- seq[[f]]
        }
      }
      if (linear && !mixture) {
        result$ylin <- seq$ylin
        result$ylinvar <- seq$ylinvar
        result$yprob <- seq$yprob
      }
      # The mixture's passes average over weighted draws of the effects and
      # have no single linear predictor.
      if (linear && mixture) {
        passes <- seq_len(dim(seq$y)[1L])
        result$ylin[passes, , ] <- NaN
        result$ylinvar[passes, , ] <- NaN
        if (!is.null(result$yprob)) result$yprob[passes, , , ] <- NaN
      }
    }
    if (!is.null(result$llrow)) result$llrow <- as.numeric(seq$llrow)
    # The effects' own posterior at each row, for `indvarstates`.
    result$effect <- seq$effect
    result$effectcov <- seq$effectcov
  }
  result
}

# Whether this fit's random effects are separate coordinates rather than
# augmented latent states.
#
# `spec$laplace` is named after one of the two methods that use it and is built
# for both: `.ctJuliaPrepare()` prepares 'none' exactly as it prepares
# 'laplace', because what that structure holds is the *description* of the
# random effects -- which raw parameters vary, at which level, with which
# population scale -- and that description is needed whether they are then
# integrated out or sampled. So the presence of the field says how the effects
# are represented and not what the fit did with them, and the two questions
# have to be asked separately.
.ctSpecEffectsAreCoordinates <- function(spec) !is.null(spec$laplace)

# How a fit integrates its random effects, so that re-preparing a specification
# keeps doing what the fit did. `.ctJuliaPrepare` defaults to "augmented",
# which for a Laplace fit is not a slower path to the same answer -- it is a
# different model, with the random effects carried as latent states.
#
# Read from the specification rather than derived from it. Deriving gave
# "laplace" for every fit carrying the structure above, which includes every
# `intoverpop='none'` fit -- the NUTS-over-parameters-and-effects route a
# sampled fit with random effects takes (`ctFit(sample=TRUE)`, see the table
# in R/ctFit.R). Nothing breaks today, because 'none' and 'laplace' prepare
# identically and differ only in what happens afterwards, so re-preparing one
# as the other rebuilds the same structure. It is correct by coincidence
# though, and this function's whole job is to say what the fit did.
# Whether a specification is a variational fit's (`intoverpop =
# 'variational'`): the Laplace route's units, each integrated by its fitted
# bound. Its route is still 'laplace'.
.ctBackendVariational <- function(spec) !is.null(spec$laplace$variational)

.ctBackendIntOverPop <- function(spec) {
  recorded <- spec$intoverpop
  if (!is.null(recorded) && nzchar(as.character(recorded)[1L])) {
    return(as.character(recorded)[1L])
  }
  if (.ctSpecEffectsAreCoordinates(spec)) "laplace" else "augmented"
}

# Rebuild the prepared specification over the subjects, times and observations a
# prediction call asks for.
.ctBackendKalmanSpec <- function(fit, subjects = "all", timestep = "asdata",
  maxtime = "asdata", removeObs = FALSE) {
  spec <- .ctBackendSpec(fit)
  # Nothing to change: hand back the specification the fit already has, rather
  # than rebuilding an identical one. That is not only faster (it keeps the
  # cached engine objective) -- re-preparation is the one step in this file that
  # could differ from what the fit itself did, so not doing it when it buys
  # nothing is the safer default.
  if (identical(subjects, "all") && identical(timestep, "asdata") &&
      (identical(removeObs, FALSE) || identical(removeObs, 0))) {
    return(.ctBackendAsModel(spec))
  }
  model <- .ctFitModelObject(fit)
  idname <- model$subjectIDname
  timename <- model$timeName
  dat <- spec$data
  ids <- unique(dat[[idname]])

  if (!identical(subjects, "all")) {
    wanted <- if (is.numeric(subjects)) ids[subjects] else subjects
    wanted <- wanted[!is.na(wanted)]
    if (!length(wanted)) stop("No subjects selected.", call. = FALSE)
    dat <- dat[dat[[idname]] %in% wanted, , drop = FALSE]
  }

  # A discrete time model has values only at its occasions, so 'auto', the
  # default of ctPredict(), means the times in the data.
  if (!isTRUE(model$continuoustime) && identical(timestep, "auto")) timestep <- "asdata"
  if (!identical(timestep, "asdata")) {
    if (!isTRUE(model$continuoustime)) {
      stop("Discrete time model fits must use timestep = 'asdata'.", call. = FALSE)
    }
    step <- if (identical(timestep, "auto")) {
      gaps <- diff(dat[[timename]])
      gaps <- gaps[gaps > 0]
      if (!length(gaps)) stop("Cannot choose a timestep automatically.", call. = FALSE)
      stats::median(gaps) / 5
    } else as.numeric(timestep)[1L]
    if (!is.finite(step) || step <= 0) stop("timestep must be a positive number.", call. = FALSE)
    upper <- if (identical(maxtime, "asdata")) max(dat[[timename]]) else max(as.numeric(maxtime))
    grid <- seq(min(dat[[timename]]), upper, by = step)
    dat <- .ctBackendFillTime(dat, grid, idname, timename, model$manifestNames,
      model$TDpredNames)
  }

  dat <- dat[order(match(dat[[idname]], unique(dat[[idname]])), dat[[timename]]), ,
    drop = FALSE]

  # removeObs withholds observations from the *filter*, not from the report:
  # the point of it is to compare a prediction against the observations it was
  # not given, so what comes back still carries the data. TRUE withholds
  # everything, a positive integer N keeps every Nth. Covariates are untouched
  # either way. This runs after the time grid is built so that the reported
  # observations line up with the rows that were actually filtered.
  reported <- t(as.matrix(dat[, model$manifestNames, drop = FALSE]))
  withhold <- isTRUE(removeObs) || (is.numeric(removeObs) && removeObs > 0)
  if (withhold) {
    observed <- colSums(!is.na(reported)) > 0L
    hide <- .ctWithheldOccasions(dat[[idname]], observed, removeObs)
    dat[hide, model$manifestNames] <- NA
  }

  # With the fit's integration step and its TI predictor values. Re-preparing
  # put a mesh from `maxtimestep = 'auto'` back to the maxtimestep rule, so every
  # prediction that selected subjects or interpolated a grid -- ctPredict()'s
  # defaults do both -- was integrated more coarsely than the fit. Preparation's
  # messages are about fitting these rows -- a population rank too high for two
  # subjects -- and a prediction fits nothing, so they are not passed on.
  prepared <- .ctJuliaCarryFit(suppressMessages(
    .ctJuliaPrepare(dat, model, project = spec$project,
      intoverpop = .ctBackendIntOverPop(spec),
      laplacecontrol = spec$laplace$inner)), spec, .ctFitRawEstimate(fit))
  # A variational fit's route too (`.ctFitReplaceData()`), so its readers take
  # the effects from the fit's approximations rather than Laplace's layer.
  if (!is.null(spec$laplace$variational) && !is.null(prepared$laplace))
    prepared$laplace$variational <- spec$laplace$variational
  prepared <- .ctBackendAsModel(prepared)
  if (withhold) attr(prepared, "reportManifest") <- reported

  # A Laplace fit's random effects are conditional modes, and a mode is only
  # defined relative to the data it was estimated from. This specification
  # filters over different rows than the fit did, so re-solving here would
  # answer a different question -- and with `removeObs` it would answer none at
  # all, because a subject with no observations left has nothing to condition
  # on and its mode collapses to zero. The fitted specification is carried
  # along so the modes can be taken from it instead, together with the map from
  # this specification's subjects back to its own.
  if (!is.null(spec$laplace)) {
    attr(prepared, "laplaceSource") <- .ctBackendAsModel(spec)
    attr(prepared, "laplaceSubjects") <- match(
      unique(dat[[idname]]), unique(spec$data[[idname]]))
  }
  prepared
}

.ctBackendAsModel <- function(spec) {
  structure(spec, class = c("ctJuliaModel", "ctFitModel"))
}

# Extra rows at the requested times, with every manifest missing and every TD
# predictor zero, so the filter produces an expectation there without being told
# anything about it. A subject's own first observation is kept as its t0 rather
# than being displaced by a grid point below it, matching `standataFillTime`.
.ctBackendFillTime <- function(dat, grid, idname, timename, manifestNames, TDpredNames) {
  added <- lapply(split(seq_len(nrow(dat)), dat[[idname]]), function(rows) {
    block <- dat[rows, , drop = FALSE]
    present <- round(block[[timename]], 10)
    wanted <- grid[!round(grid, 10) %in% present & grid > min(block[[timename]])]
    if (!length(wanted)) return(NULL)
    filler <- block[rep(1L, length(wanted)), , drop = FALSE]
    filler[[timename]] <- wanted
    filler[, manifestNames] <- NA
    if (length(TDpredNames)) filler[, TDpredNames] <- 0
    filler
  })
  added <- added[!vapply(added, is.null, logical(1))]
  if (!length(added)) return(dat)
  rbind(dat, do.call(rbind, added))
}

# Raw parameter draws for a prediction call, in ctKalmanArray's terms.
.ctBackendKalmanSamples <- function(fit, pointest, nsamples, collapsefunc, ...) {
  if (isTRUE(pointest)) return(matrix(as.numeric(fit$estimate$raw), nrow = 1L))
  samples <- .ctBackendRawSamples(fit)
  if (!is.na(nsamples) && nsamples < nrow(samples)) {
    samples <- samples[sample(seq_len(nrow(samples)), nsamples), , drop = FALSE]
  }
  if (is.function(collapsefunc)) {
    samples <- matrix(apply(samples, 2, collapsefunc, ...), nrow = 1L)
  }
  samples
}

#' Kalman filter and smoother estimates from a julia backend fit
#'
#' Prior, filtered and smoothed estimates of the latent states and the
#' observations, for every row of data, from the same forward pass the engine
#' uses for the likelihood.
#' \code{\link{ctKalmanArray}} (alias \code{ctStanKalman}) dispatches here for
#' a \code{ctJuliaFit}, so call that unless you want the julia route
#' specifically. \code{\link{ctPredict}} (alias \code{ctKalman}) returns the
#' same information as a long data frame.
#'
#' Internal. \code{ctBackend*} means internal throughout the package, so this is
#' not exported; users reach it through \code{\link{ctKalmanArray}} and
#' \code{\link{ctPredict}}, which dispatch here for a \code{ctJuliaFit}. The
#' \code{randomEffects} notes below describe behaviour those two inherit.
#'
#' @param fit A \code{ctJuliaFit}.
#' @param subjects \code{'all'}, a vector of subject ids, or integer positions
#'   into the fitted subjects.
#' @param timestep \code{'asdata'} to use the observed times, \code{'auto'} to
#'   choose an interpolation step, or a positive number.
#' @param maxtime Only used when interpolating: the largest time to compute for.
#' @param removeObs \code{TRUE} withholds every observation so that only
#'   expectations given parameters and covariates are returned; a positive
#'   integer N keeps every Nth.
#' @param pointest Use the point estimate as the single sample.
#' @param nsamples Number of posterior draws to use when \code{pointest=FALSE}.
#' @param collapsefunc Function applied over draws, e.g. \code{mean}.
#' @param standardisederrors Also return residuals standardised by the prior
#'   observation covariance.
#' @param subjectpars Also return each subject's own model matrices.
#' @param indvarstates Keep the augmented individual-difference states in the
#'   latent output rather than trimming to the real processes. On a single
#'   level of Laplace random effects, where the effects are not states, they
#'   are appended as if they were: predicted and updated from the subject's
#'   rows before and up to each row, smoothed from its whole record, on the raw
#'   scale as deviations from the population value. Their covariances with the
#'   latent states are not computed and are \code{NA}.
#' @param subjectShift On a single level of Laplace random effects, a matrix
#'   with a row for each subject to move, named by its id, and a column for
#'   each raw parameter to move, named by its position in the raw parameter
#'   vector: each named subject's values are its modes plus this row, for
#'   every pass. NULL, the default,
#'   leaves every subject at its modes. Used by \code{\link{ctPredictVarying}}.
#' @param linearPredictor Also return the linear predictors and category
#'   probabilities, as \code{\link{ctKalmanArray}} describes.
#' @param ... Passed to \code{collapsefunc}.
#' @return A list of arrays, the same shape \code{\link{ctKalmanArray}} returns
#'   for Stan fits, with \code{subjectMatrices} attached when
#'   \code{subjectpars=TRUE}.
#' @details Individual-difference parameters come out of the smoothed initial
#'   state: ctsem carries an individually varying parameter as an augmented
#'   latent state with no drift and no diffusion, so its smoothed t0 estimate is
#'   the subject's value for it.
#' @examples
#' \donttest{
#' # ctBackendKalman(fit, timestep = .1)
#' }
#' @param randomEffects For an `intoverpop='laplace'` fit, which levels of
#'   random effect the trajectories are built from. Naming one of the model's
#'   id columns includes that level and every level outside it, so the
#'   innermost id gives each subject its own trajectory and an outer id gives
#'   the group mean, shared by every subject in the group. `'population'`
#'   includes none, giving the trajectory implied by the population parameters
#'   alone. Defaults to the innermost id. Ignored for other fits.
#'
#'   With one level of random effects, left in, the predicted and updated
#'   passes take each subject's effects at their posterior given its rows up
#'   to each row (`ctsem_laplace_sequential`), and the smoothed pass at their
#'   posterior given its whole record, the effects' uncertainty included in
#'   every pass. On a variational fit both take the mean and covariance of the
#'   fitted approximation instead. Otherwise every pass
#'   takes the whole-record modes. A message says which once per call.
#'
#'   The whole-record modes are the ones the fit arrived at, and they stay
#'   fixed however this call changes the rows being filtered. Selecting
#'   subjects, interpolating a time grid or withholding observations with
#'   \code{removeObs} therefore leaves them alone: with every observation
#'   withheld the smoothed pass still uses that subject's own random effects.
#' @keywords internal
ctBackendKalman <- function(fit, subjects = "all", timestep = "asdata",
  maxtime = "asdata", removeObs = FALSE, pointest = TRUE, nsamples = NA,
  collapsefunc = NA, standardisederrors = FALSE, subjectpars = FALSE,
  indvarstates = FALSE, randomEffects = NULL, subjectShift = NULL,
  linearPredictor = FALSE, ...) {

  # Same hazard as .ctBackendGenerateFromFit's statepath branch further down
  # this file: the estimate of a fit optimised with its states is the mode of
  # the joint density of states and data, not of the marginal the filter below
  # computes. Filtering through it at that estimate is a draw from a density
  # this fit did not maximise, and it looks entirely reasonable.
  if (.ctFitAtJointMode(fit)) {
    warning('This fit maximised over the latent states as well, so its ',
      'estimates are not those of the likelihood the Kalman filter computes, ',
      'and its predictions are unreliable.', call. = FALSE)
  }

  spec <- .ctBackendKalmanSpec(fit, subjects = subjects, timestep = timestep,
    maxtime = maxtime, removeObs = removeObs)
  # Said here, at the one entry point that returns trajectories, because the
  # difference is easy to miss and changes what the picture means. An
  # augmented fit's random effects are carrier *states*, updated observation by
  # observation, so its filtered output shows an effect being learned. A
  # Laplace fit's predicted and updated passes do the same on one level of
  # random effects (`.ctBackendSequentialApplies()`); elsewhere they take the
  # mode from all of a subject's data at once, the smoothed equivalent.
  #
  # Not in `.ctBackendKalmanRaw`, where it used to be. Every julia fit runs a
  # filter pass for its prior residuals, `ctLOO` runs one per fold and the
  # summary runs one per posterior draw -- so a note about how to read a
  # trajectory was printed by things that return no trajectory, and every
  # Laplace fit said it whether or not anyone asked for a prediction.
  # Not said for shifted subjects, whose every pass takes the values given.
  if (is.null(subjectShift)) .ctBackendLaplaceTrajectoryNote(spec, randomEffects)
  model <- .ctFitModelObject(fit)
  samples <- .ctBackendKalmanSamples(fit, pointest, nsamples, collapsefunc, ...)

  nrows <- length(spec$times)
  naug <- spec$nlatent_augmented
  nmanifest <- length(model$manifestNames)
  iterations <- nrow(samples)

  etaa <- array(0, dim = c(iterations, 3L, nrows, naug))
  etacova <- array(0, dim = c(iterations, 3L, nrows, naug, naug))
  # A Laplace fit's effects as states (`indvarstates`), from the sequential pass.
  effects <- isTRUE(indvarstates) && !is.null(spec$laplace)
  if (effects && !.ctBackendSequentialApplies(spec, .ctBackendLaplaceLevel(spec,
      if (is.null(randomEffects)) .ctSpecRandomEffectLevels(spec)[[1L]]$name else
        randomEffects))) stop("ctKalman(indvarstates = TRUE) adds the random ",
    "effects as states for a single level of Laplace random effects. Each ",
    "group's posterior of its effects is fit$randomeffects, and ctSubjectPars() ",
    "gives subject parameters with their uncertainty.", call. = FALSE)
  effectnames <- if (effects) .ctSpecRandomEffectLevels(spec)[[1L]]$params else character()
  keff <- length(effectnames)
  if (effects) {
    effa <- array(NA_real_, dim = c(iterations, 3L, nrows, keff))
    effcova <- array(NA_real_, dim = c(iterations, 3L, nrows, keff, keff))
  }
  ya <- array(0, dim = c(iterations, 3L, nrows, nmanifest))
  ycova <- array(0, dim = c(iterations, 3L, nrows, nmanifest, nmanifest))
  linear <- NULL
  llrow <- matrix(0, iterations, nrows)
  subjectmatrices <- NULL
  id <- NULL

  for (iteration in seq_len(iterations)) {
    # Subjects moved by `subjectShift` take their shifted values in every pass,
    # so the sequential passes, which re-solve each prefix's modes, are not run.
    shifted <- .ctBackendShiftedSubjectValues(spec, samples[iteration, ],
      subjectShift, randomEffects)
    scores <- .ctBackendKalmanRaw(spec, samples[iteration, ],
      subjectmatrices = isTRUE(subjectpars),
      # Every field this loop reads, and nothing else -- in particular not
      # `transition`, which nothing here or downstream looks at.
      fields = c("eta", "etacov", "y", "ycov", "llrow", "subject", "subject_loglik"),
      randomEffects = randomEffects, sequential = is.null(shifted),
      subjectvalues = shifted, linear = linearPredictor)
    etaa[iteration, , , ] <- scores$eta
    etacova[iteration, , , , ] <- scores$etacov
    ya[iteration, , , ] <- scores$y
    ycova[iteration, , , , ] <- scores$ycov
    if (isTRUE(linearPredictor)) {
      if (is.null(linear)) {
        slots <- if (is.null(scores$yprob)) 0L else dim(scores$yprob)[4L]
        linear <- list(ylina = array(NA_real_, dim = c(iterations, 3L, nrows, nmanifest)),
          ylinvara = array(NA_real_, dim = c(iterations, 3L, nrows, nmanifest)),
          yproba = if (slots) array(NA_real_,
            dim = c(iterations, 3L, nrows, nmanifest, slots)))
      }
      linear$ylina[iteration, , , ] <- scores$ylin
      linear$ylinvara[iteration, , , ] <- scores$ylinvar
      if (!is.null(linear$yproba)) linear$yproba[iteration, , , , ] <- scores$yprob
    }
    llrow[iteration, ] <- scores$llrow
    if (is.null(id)) id <- scores$subject
    if (effects && !is.null(scores$effect)) {
      effa[iteration, 1:2, , ] <- array(scores$effect, c(2L, nrows, keff))
      effcova[iteration, 1:2, , , ] <- array(scores$effectcov, c(2L, nrows, keff, keff))
      # Smoothed: the posterior given the whole record, which is the updated
      # one at the subject's last row.
      last <- tapply(seq_len(nrows), scores$subject, max)
      rowlast <- as.integer(last[as.character(scores$subject)])
      effa[iteration, 3L, , ] <- effa[iteration, 2L, rowlast, , drop = FALSE]
      effcova[iteration, 3L, , , ] <- effcova[iteration, 2L, rowlast, , , drop = FALSE]
    }
    # A subject whose filter failed leaves its smoothed rows untouched, so this
    # has to be said rather than returned as zeros that look like estimates.
    failed <- which(!is.finite(scores$subject_loglik))
    if (length(failed)) {
      warning("The filter failed for subject(s) ", paste(failed, collapse = ", "),
        "; their smoothed estimates are not usable.", call. = FALSE)
    }
    if (isTRUE(subjectpars)) {
      if (is.null(subjectmatrices)) {
        subjectmatrices <- array(0, dim = c(iterations, dim(scores$subject_matrices)))
      }
      subjectmatrices[iteration, , ] <- scores$subject_matrices
    }
  }

  latentNames <- model$latentNames
  nlatent <- spec$nlatent
  if (isTRUE(indvarstates)) {
    nlatent <- naug
    if (naug > length(latentNames)) {
      latentNames <- c(latentNames, .ctBackendCarrierNames(spec, naug - length(latentNames)))
    }
  }
  if (effects) {
    # Appended after the processes; nothing relates them to the processes here.
    joined <- array(NA_real_, dim = c(iterations, 3L, nrows, naug + keff))
    joined[, , , seq_len(naug)] <- etaa
    joined[, , , naug + seq_len(keff)] <- effa
    etaa <- joined
    joinedcov <- array(NA_real_, dim = c(iterations, 3L, nrows, naug + keff, naug + keff))
    joinedcov[, , , seq_len(naug), seq_len(naug)] <- etacova
    joinedcov[, , , naug + seq_len(keff), naug + seq_len(keff)] <- effcova
    etacova <- joinedcov
    nlatent <- naug + keff
    latentNames <- c(latentNames[seq_len(naug)], effectnames)
  }

  # The manifests as reported, which is not the same as the manifests filtered
  # when removeObs withheld some (see .ctBackendKalmanSpec).
  reported <- attr(spec, "reportManifest")
  Y <- t(if (is.null(reported)) spec$manifest_data else reported)
  Y[!is.finite(Y)] <- NA
  colnames(Y) <- model$manifestNames
  # A choice and response time indicator is predicted as its choice, the
  # probability of the upper boundary, so its observed value is reported as
  # the choice too.
  wiener <- which(model$manifesttype %in% 5L)
  if (length(wiener)) Y[, wiener] <- as.numeric(Y[, wiener] > 0)

  out <- .ctKalmanArrayAssemble(
    c(list(etaa = etaa, etacova = etacova, ya = ya, ycova = ycova, llrow = llrow),
      linear),
    time = spec$times, Y = Y, id = id, nlatent = nlatent, latentNames = latentNames,
    manifestNames = model$manifestNames, standardisederrors = standardisederrors)

  if (isTRUE(subjectpars)) {
    out$subjectMatrices <- .ctBackendSubjectMatrices(spec, subjectmatrices)
  }
  out
}

# Each subject's raw vector with the rows of `shift` added to the subjects it
# names: the subject values a Laplace pass takes in place of the modes
# (`.ctBackendKalmanRaw()`'s `subjectvalues`), for a hypothetical person whose
# random effects sit at chosen values. The base is the modes the pass would
# otherwise use, from the fitted source where this specification has one, so a
# subject with no data starts at the population's values. NULL when nothing is
# shifted.
.ctBackendShiftedSubjectValues <- function(spec, raw, shift, randomEffects = NULL) {
  if (is.null(shift)) return(NULL)
  if (is.null(spec$laplace) || length(spec$laplace$levels) != 1L) {
    stop("Moving a subject's random effects needs a fit with one level of ",
      "random effects and intoverpop = 'laplace', the julia default.", call. = FALSE)
  }
  if (!is.null(randomEffects) && !identical(.ctBackendLaplaceLevel(spec, randomEffects), 1L)) {
    stop("subjectShift moves a subject's own random effects, so randomEffects ",
      "must be the subject level.", call. = FALSE)
  }
  module <- .ctJuliaModule(spec$project)
  hybrid <- .ctBackendHybridReports(spec)
  source <- attr(spec, "laplaceSource")
  objective <- .ctJuliaObjective(if (is.null(source)) spec else source, layer = !hybrid)
  base <- as.matrix(.ctBackendJuliaValue(module$ctsem_laplace_subject_values(objective,
    .ctJuliaNumericVector(as.numeric(raw)), from_level = 1L, ti_effects = FALSE)))
  if (!is.null(source)) base <- .ctJuliaSubjectValuesFor(
    base[attr(spec, "laplaceSubjects"), , drop = FALSE], source, spec)
  ids <- as.character(unique(spec$data[[spec$model$subjectIDname]]))
  rows <- match(rownames(shift), ids)
  if (anyNA(rows)) stop("Internal: subjectShift names subjects that are not in ",
    "the data: ", paste(rownames(shift)[is.na(rows)], collapse = ", "), call. = FALSE)
  columns <- as.integer(colnames(shift))
  if (anyNA(columns) || any(columns > ncol(base))) stop("Internal: subjectShift's ",
    "columns must name positions in the subject parameter vector.", call. = FALSE)
  base[rows, columns] <- base[rows, columns, drop = FALSE] + shift
  base
}

# Names for the augmented carrier states, which are the individually varying
# parameters themselves.
.ctBackendCarrierNames <- function(spec, count) {
  effects <- spec$random_effects
  # Only the states beyond the real latent processes are carriers: a random
  # effect on T0MEANS varies a genuine state, and has a `random_effects` row
  # too, so taking the first `count` rows named the wrong parameters whenever
  # both kinds were present.
  if (!is.null(effects) && length(effects) && !is.null(effects$param) &&
      !is.null(spec$nlatent)) {
    carriers <- effects[effects$type %in% "sd" & effects$row > spec$nlatent, , drop = FALSE]
    carriers <- carriers[order(carriers$row), , drop = FALSE]
    if (nrow(carriers) == count && !anyNA(carriers$param)) {
      return(as.character(carriers$param))
    }
  }
  paste0("indvar", seq_len(count))
}

# Subject matrices, reshaped from the engine's flat layout into the `subj_*`
# arrays ctExtract() reports for Stan fits: [iteration, subject, row, col].
.ctBackendSubjectMatrices <- function(spec, flat) {
  if (is.null(flat)) return(NULL)
  layout <- .ctBackendSummaryLayout(spec)
  # The population covariances are the population's, not a subject's, and the
  # Laplace route's subject passes do not carry them.
  subject <- which(!startsWith(layout$matrix, "rawpopcov"))
  out <- lapply(subject, function(index) {
    count <- layout$nrow[index] * layout$ncol[index]
    block <- flat[, layout$offset[index] + seq_len(count), , drop = FALSE]
    value <- aperm(array(block, dim = c(dim(flat)[1], layout$nrow[index],
      layout$ncol[index], dim(flat)[3])), c(1L, 4L, 2L, 3L))
    .ctBackendTrimAugmented(value, layout$matrix[index], spec, margin = c(3L, 4L))
  })
  names(out) <- paste0("subj_", layout$matrix[subject])
  out
}


# Posterior-predictive data generation ----------------------------------------
#
# The engines draw each row's observation from its own prior predictive as the
# filter reaches it, so the generated data is a draw from the model rather than
# a sequence of independent one-step predictions. The standard normals are drawn
# *here*, with R's RNG, so that `set.seed()` means what a user expects and the
# two engines produce identical data for the same seed.
#
# One deviate per cell covers every manifest type but the count. A count given
# its predictor is a Poisson, and given a dispersion a Poisson mixed over the
# predictor, so the draw needs a second, independent source of randomness rather
# than a second reading of the first -- reusing the one deviate for both stages
# ties them together and comes out over-dispersed. The julia engine draws that
# part from a stream of its own, seeded by the integer below, which is drawn
# here with R's RNG for exactly the reason the normals are: `set.seed()` has to
# govern the whole dataset, not most of it.
#
# `.Machine$integer.max` rather than anything wider because the engine splits
# the seed into two 32-bit halves and a subject index, matching the particle
# filter's streams.

.ctBackendGenerate <- function(fit, raw, base, effects = NULL) {
  spec <- .ctBackendSpec(fit)
  module <- .ctJuliaModule(spec$project)
  objective <- .ctJuliaObjective(fit, layer = TRUE)
  raw <- .ctJuliaNumericVector(as.numeric(raw))
  # A draw of the random effects, when the caller has one.
  #
  # Without it `ctsem_generate(laplace, ...)` puts each subject at its
  # *conditional mode*, solved from that subject's data. For a fit that
  # integrated the effects out that is the right quantity. For a fit that
  # sampled them it is not: the draws exist, and using modes conditions the
  # predictive on a point estimate of each effect rather than integrating over
  # its posterior, which understates between-subject uncertainty. Measured on a
  # 12-subject sampled fit, the generated subject means carried no relationship
  # to the effect draws they were supposed to come from -- mean |correlation|
  # 0.123 against a shuffled null of 0.087 -- while tracking the *mean* effect
  # across subjects at 0.965, which is the signature of modes.
  #
  # The draw goes to the engine as it is, as it does for
  # `.ctBackendGenerateStates()`, and each subject's vector is built there, so
  # this side never has to know which form of that vector a filter takes. A
  # vector with its TI-predictor effects already in it has them added twice.
  arguments <- list(objective, raw, .ctJuliaPut(base),
    seed = sample.int(.Machine$integer.max, 1L))
  if (!is.null(effects)) {
    arguments$effects <- .ctJuliaNumericVector(as.numeric(effects))
  }
  .ctBackendJuliaValue(do.call(module$ctsem_generate, arguments))
}


# The state-explicit route -----------------------------------------------------
#
# `intoverstates=FALSE`. Rather than drawing each row from the filter's
# one-step-ahead predictive and conditioning on the draw, this samples the
# latent trajectory from the process itself and then each observation from its
# conditional distribution given the state at its row.
#
# For a linear Gaussian model the two agree in distribution, because the
# filter's predictive is then exact. For a non-Gaussian one they do not: the
# filter's categorical update is an assumed-density projection that moves the
# state it conditions on, and with an unbounded indicator -- a count -- an
# improbable draw moves it far enough that the next row is drawn from a rate
# that has already run. Nothing of the kind can happen here, because no
# observation touches a state.
#
# Two blocks of standard normals, both drawn on the R side so `set.seed()`
# governs the result: one per latent innovation, and one per manifest cell.

.ctBackendStateDimension <- function(fit) {
  spec <- .ctBackendSpec(fit)
  module <- .ctJuliaModule(spec$project)
  as.integer(.ctBackendJuliaValue(
    module$ctsem_state_dimension(.ctJuliaObjective(fit, layer = TRUE))))
}

# Where each subject's innovations sit inside the vector
# `.ctBackendGenerateStates()` takes. Zero-based offsets, and the first
# `nlatent` entries of a subject's block are its initial state draw -- which is
# what lets a caller pin a person and redraw only its path.
.ctBackendStateLayout <- function(fit) {
  spec <- .ctBackendSpec(fit)
  module <- .ctJuliaModule(spec$project)
  layout <- .ctBackendJuliaValue(module$ctsem_state_layout(.ctJuliaObjective(fit, layer = TRUE)))
  lapply(layout, as.numeric)
}

.ctBackendGenerateStates <- function(fit, raw, z, base, effects = NULL) {
  spec <- .ctBackendSpec(fit)
  module <- .ctJuliaModule(spec$project)
  arguments <- list(.ctJuliaObjective(fit, layer = TRUE),
    .ctJuliaNumericVector(as.numeric(raw)),
    .ctJuliaNumericVector(as.numeric(z)), .ctJuliaPut(base),
    transition = .ctJuliaOr(spec$transition, "exponential"),
    seed = sample.int(.Machine$integer.max, 1L))
  # A draw of the random effects, so each subject's trajectory is drawn at that
  # subject's own parameters rather than at the population vector. Only the
  # random-effect objective takes it; the plain one has no effects to place.
  if (!is.null(effects)) {
    arguments$effects <- .ctJuliaNumericVector(as.numeric(effects))
  }
  .ctBackendJuliaValue(do.call(module$ctsem_generate_states, arguments))
}

# The joint density of states and data, and its gradient with respect to the
# two of them stacked. `z` is `.ctBackendStateDimension()` long.
.ctBackendJointDensity <- function(fit, raw, z, gradient = TRUE) {
  spec <- .ctBackendSpec(fit)
  module <- .ctJuliaModule(spec$project)
  .ctBackendJuliaValue(module$ctsem_joint_evaluate(.ctJuliaObjective(fit),
    .ctJuliaNumericVector(as.numeric(raw)),
    .ctJuliaNumericVector(as.numeric(z)), gradient = isTRUE(gradient)))
}

.ctBackendGenerateFromFit <- function(fit, nsamples = 200, fullposterior = FALSE,
  cores = 2, intoverstates = "fit", effects = c("population", "fitted")) {
  effects <- match.arg(effects)
  spec <- .ctBackendSpec(fit)
  # Which subjects. A Laplace or 'none' fit describes its random effects as
  # raw-parameter deviations, so it can either keep its fitted subjects or
  # draw new ones from the fitted population. An augmented fit carries them as
  # initial states, which every generation route draws from the population.
  population <- identical(effects, "population")
  if (!population && is.null(spec$laplace) && .ctAnyVarying(.ctFitModelObject(fit))) {
    stop("effects = 'fitted' needs per-subject effects, and this fit ",
      "integrated its random effects as states (intoverpop = 'augmented'), ",
      "which generation draws from the population. Use effects = ",
      "'population', or refit with intoverpop = 'laplace'.", call. = FALSE)
  }
  model <- .ctFitModelObject(fit)
  manifestNames <- model$manifestNames
  nmanifest <- length(manifestNames)
  nrows <- length(spec$times)

  # Random effect draws, paired with the parameter draws they were taken with.
  #
  # A fit that sampled its random effects carries one draw of every effect
  # alongside every draw of the parameters, and the two belong together: draw
  # `s` of the predictive is the model at draw `s` of everything. Pairing them
  # is what makes this integrate over the random effects. Without it the engine
  # falls back to conditional modes, which is a point estimate of each effect.
  #
  # `sample$effects` exists only when the fit was sampled with
  # `saveEffects=TRUE` -- the draws are nsubjects x neffects x chains x draws
  # numbers and the bridge moves about 1 MB/s, so they are summarised by
  # default. Where they are absent this says so and uses the modes, rather than
  # substituting them in silence.
  effectdraws <- if (!population) fit$sample$effects
  sampledeffects <- !population && !is.null(fit$sample) &&
    (!is.null(effectdraws) || length(fit$sample$effect_mean))

  if (isTRUE(fullposterior)) {
    posterior <- fit$estimate$rawposterior
    if (is.null(posterior)) {
      stop("fullposterior=TRUE needs posterior draws; run ctFitUncertainty() first, ",
        "or use fullposterior=FALSE to generate from the point estimate.", call. = FALSE)
    }
    rows <- sample(seq_len(nrow(posterior)), nsamples, replace = nsamples > nrow(posterior))
    samples <- posterior[rows, , drop = FALSE]
    # The same rows, so parameters and effects come from one draw. They are
    # only alignable when the two have the same number of draws; a fit whose
    # `rawposterior` came from somewhere other than the sampler (a Hessian
    # draw, say) is not paired with these effects and must not be treated as
    # though it were.
    fitted <- if (!is.null(effectdraws) &&
        nrow(effectdraws) == nrow(posterior)) effectdraws[rows, , drop = FALSE]
  } else {
    samples <- matrix(as.numeric(fit$estimate$raw), nrow = nsamples,
      ncol = length(fit$estimate$raw), byrow = TRUE)
    # A point estimate of the parameters takes the point estimate of the
    # effects, which is their posterior mean -- available whether or not the
    # draws themselves were kept.
    mean_effects <- if (!population && length(fit$sample$effect_mean))
      as.numeric(fit$sample$effect_mean) else
        if (!is.null(effectdraws)) colMeans(effectdraws)
    fitted <- if (!is.null(mean_effects))
      matrix(mean_effects, nrow = nsamples, ncol = length(mean_effects),
        byrow = TRUE)
  }

  if (sampledeffects && is.null(fitted)) {
    message("This fit sampled its random effects, but the draws needed to pair ",
      "them with the parameter draws are not on it, so each subject is ",
      "generated at its conditional mode instead -- a point estimate of its ",
      "effect rather than a draw from its posterior. Re-sample with ",
      "saveEffects=TRUE to generate from the draws.")
  }

  # Which route generates the states, and it is a choice rather than a
  # consequence.
  #
  # `'fit'`, the default, mirrors the fit: a state-explicit fit gets a
  # state-explicit predictive, because generating through the filter at its
  # estimate would be a draw from a density that fit did not maximise, and it
  # would look entirely reasonable. It also keeps the identity that the
  # generated dataset's `llrow` is the likelihood reported while generating it.
  #
  # `FALSE` resamples the trajectory whatever the fit did -- drawn from the
  # process at that subject's own parameters, then each observation from its
  # conditional distribution given the state. That is a draw from the model
  # rather than from the filter's approximation of it, and the two differ for a
  # non-Gaussian indicator, where the measurement update is an assumed-density
  # projection, or for state-dependent dynamics. `TRUE` forces the filter
  # route.
  #
  # Either way the states are *regenerated*: nothing a fit sampled is carried
  # over. What comes from the fit is the individual differences.
  statepath <- if (identical(as.character(intoverstates)[1L], "fit"))
    isFALSE(fit$args$resolved$intoverstates) else
      !isTRUE(as.logical(intoverstates)[1L])
  nz <- if (statepath) .ctBackendStateDimension(fit) else 0L
  # New subjects are drawn at each draw's own parameters, so a posterior draw
  # carries its own population; the engine makes the deviations from these
  # standard normals (`ctsem_laplace_population_deviations`).
  neffects <- if (population) .ctGenerateEffectDimension(fit) else 0L

  # Everything random is drawn here, with R's RNG, so `set.seed()` governs the
  # result -- per draw the random effects, then the innovations, then the
  # observation deviates, then the engine's own seed, the order
  # `.ctGenerateJulia` draws them in -- and the draws are then generated in one
  # engine call, side by side on up to `cores` threads. One call rather than
  # one a draw, which cost a bridge round trip each, and three on a Laplace fit
  # drawing new subjects.
  normals <- if (neffects > 0L) matrix(NA_real_, neffects, nsamples)
  z <- if (statepath) matrix(NA_real_, nz, nsamples)
  base <- array(NA_real_, c(nmanifest, nrows, nsamples))
  seeds <- integer(nsamples)
  for (iteration in seq_len(nsamples)) {
    if (neffects > 0L) normals[, iteration] <- stats::rnorm(neffects)
    if (statepath) z[, iteration] <- stats::rnorm(nz)
    base[, , iteration] <- stats::rnorm(nmanifest * nrows)
    seeds[iteration] <- sample.int(.Machine$integer.max, 1L)
  }
  module <- .ctJuliaModule(spec$project)
  # A zero-length vector deadlocks the bridge; a fit with no free parameter
  # sends one unread element, as `.ctGenerateJulia` does.
  values <- if (ncol(samples)) t(samples) else matrix(0, 1L, nsamples)
  arguments <- list(.ctJuliaObjective(fit, layer = TRUE), .ctJuliaPut(values),
    .ctJuliaPut(base), .ctJuliaVector(seeds))
  if (statepath) {
    arguments$z <- .ctJuliaPut(z)
    arguments$transition <- .ctJuliaOr(spec$transition, "exponential")
  }
  if (neffects > 0L) arguments$normals <- .ctJuliaPut(normals)
  if (!population && !is.null(fitted)) arguments$effects <- .ctJuliaPut(t(fitted))
  drawn <- .ctBackendJuliaValue(.ctBackendWithMaxChunks(cores,
    do.call(module$ctsem_generate_draws, arguments)))

  generated <- aperm(array(as.numeric(drawn$Y), c(nmanifest, nrows, nsamples)),
    c(3L, 2L, 1L))
  dimnames(generated) <- list(sample = seq_len(nsamples), row = seq_len(nrows),
    manifestNames)
  llrow <- t(matrix(as.numeric(drawn$llrow), nrows, nsamples))
  llrow[llrow == 0] <- NA
  fit$generated <- list(Y = generated, llrow = llrow)
  fit
}


# Accessors the posterior-predictive machinery needs, for whichever backend ----
#
# ctPostPredData() reaches into `standata` for the observed data, the row-to-
# subject map and the fitted row likelihoods. These give the same four things
# from either a ctStanFit or a backend fit, so that function has one body.

.ctFitObservedY <- function(fit) {
  if (!.ctFitIsJulia(fit) && !is.null(fit$standata$Y)) {
    observed <- fit$standata$Y
    observed[observed == 99999] <- NA
    colnames(observed) <- .ctFitModelObject(fit)$manifestNames
    return(observed)
  }
  spec <- .ctBackendSpec(fit)
  observed <- t(spec$manifest_data)
  observed[!is.finite(observed)] <- NA
  colnames(observed) <- .ctFitModelObject(fit)$manifestNames
  observed
}

.ctFitRowSubject <- function(fit) {
  if (!.ctFitIsJulia(fit) && !is.null(fit$standata$subject)) return(as.integer(fit$standata$subject))
  spec <- .ctBackendSpec(fit)
  starts <- spec$subject_starts
  rep(seq_along(starts), diff(c(starts, length(spec$times) + 1L)))
}

.ctFitRowTime <- function(fit) {
  if (!.ctFitIsJulia(fit) && !is.null(fit$standata$time)) return(as.numeric(fit$standata$time))
  as.numeric(.ctBackendSpec(fit)$times)
}

# Each row's log likelihood at the fitted estimate -- the quantity a posterior
# predictive check compares the generated ones against.
.ctFitObservedRowLoglik <- function(fit) {
  if (!is.null(fit$stanfit$transformedparsfull$llrow)) {
    return(as.numeric(fit$stanfit$transformedparsfull$llrow[1, ]))
  }
  spec <- .ctBackendAsModel(.ctBackendSpec(fit))
  as.numeric(.ctBackendKalmanRaw(spec, fit$estimate$raw, subjectmatrices = FALSE,
    fields = "llrow")$llrow)
}

# A copy of the fit whose observed data has been replaced, so that the residual
# branch of ctPostPredData() can filter a generated dataset.
.ctFitReplaceY <- function(fit, Y) {
  if (!.ctFitIsJulia(fit) && !is.null(fit$standata$Y)) {
    fit$standata$Y <- matrix(Y, ncol = ncol(fit$standata$Y))
    return(fit)
  }
  data <- .ctBackendSpec(fit)$data
  data[, .ctFitModelObject(fit)$manifestNames] <- Y
  .ctFitReplaceData(fit, data)
}

# The observed data as a long data frame in its original structure. A ctStanFit
# has to reconstruct it from `standata`; a julia fit now carries a `standata`
# of its own too (see R/ctFit.R), so this reconstructs it the same way for
# both -- unlike the accessors above, nothing here reads another accessor's
# output by row position, so there is no ordering hazard in preferring
# `standata` whichever backend produced it.
#
# `standatatolong()`'s id column is `standata$subject`, the ascending 1:N
# `makeNumericIDs()` (R/ctsemUtils.R) assigned -- never the user's own ids,
# which only `standata$idmap` (original/new, built right before that
# remapping in .ctPrepareData(), R/ctData.R) still knows. Left unmapped, a stan
# fit returned the internal index and a julia fit returned the user's real
# ids (from the verbatim frame this used to fall back to), so the two
# backends silently disagreed about what a subject is called -- a
# `merge(userdata, ..., by='id')` downstream would mismatch every row on one
# backend and not the other. Mapped back here, both return the ids the user
# supplied.
.ctFitLongData <- function(fit) {
  if (!is.null(fit$standata)) {
    model <- .ctFitModelObject(fit)
    long <- standatatolong(standata = fit$standata, ctm = model,
      origstructure = TRUE)
    idname <- model$subjectIDname
    idmap <- fit$standata$idmap
    if (!is.null(idmap) && idname %in% names(long)) {
      long[[idname]] <- idmap$original[match(long[[idname]], idmap$new)]
    }
    # The ids of the levels above the subject, which `standata` does not
    # carry: one value per subject, from the data the fit was prepared from.
    # Without them a refit of a model with nested ids stopped at "Grouping id
    # column not found".
    groups <- setdiff(as.character(model$groupIDnames), names(long))
    if (length(groups) && idname %in% names(long)) {
      dat <- tryCatch(.ctBackendSpec(fit)$data, error = function(e) NULL)
      rows <- if (is.null(dat) || !idname %in% names(dat)) NULL else
        match(long[[idname]], dat[[idname]])
      if (!is.null(rows)) for (nm in intersect(groups, names(dat))) {
        long[[nm]] <- dat[[nm]][rows]
      }
    }
    return(long)
  }
  .ctBackendSpec(fit)$data
}

# TI predictor values per subject, for whichever backend. ctPredictTIP() reads
# these to pick the covariate values it predicts at.
.ctFitTIpredData <- function(fit) {
  model <- .ctFitModelObject(fit)
  values <- if (!.ctFitIsJulia(fit) && !is.null(fit$standata$tipredsdata)) {
    as.matrix(fit$standata$tipredsdata)
  } else as.matrix(.ctBackendSpec(fit)$tipred_data)
  if (ncol(values) == length(model$TIpredNames)) colnames(values) <- model$TIpredNames
  values
}

# What varies between units in this fit, however it is represented ------------
#
# ctsem has two representations of individual differences and they share no
# field. `intoverpop='augmented'` carries each varying parameter as a latent
# state and describes the set in `spec$random_effects`; `'laplace'` keeps them
# as separate coordinates, describes them in `spec$laplace$levels`, and leaves
# `spec$random_effects` empty. A stan fit is always the augmented kind and
# describes itself through `standata` instead.
#
# A consumer that knows one representation and not the other does not fail on
# the other. It reports a model with no individual differences in it -- which is
# a legitimate model, so the answer looks like an answer. That is how
# ctVarianceDecomposition() came to return a between person variance of exactly
# zero for every Laplace fit, which is every multilevel model, while the
# information sat unread in `spec$laplace$levels`.
#
# So the question "what varies, between which units" is answered once, here,
# and the three representations differ only inside this function. Returns a list
# of levels, innermost first, each with
#
#   name    the id column that indexes the level
#   units   which unit of this level each subject belongs to, one entry per
#           subject -- `seq_len(nsubjects)` at the subject level
#   nunits  how many units the level has
#   params  the parameters that vary at it
#
# and an empty list when the model declares no individual differences at all.
# That emptiness is a statement about the model rather than about what this
# function could find, which is the distinction the failure above turned on:
# `.ctFitHasRandomEffects()` below is what a caller should ask before trusting a
# between-unit number it computed some other way.
# The julia layer of it. `spec` is a prepared specification, not a fit, which is
# what the call sites inside the backend have to hand.
#
# `labels` is left NULL at the subject level here: naming a subject needs the
# id map, which belongs to the fit. `.ctFitRandomEffectLevels()` fills it.
.ctSpecRandomEffectLevels <- function(spec, idname = NULL) {
  if (!is.null(spec$laplace) && length(spec$laplace$levels)) {
    return(lapply(spec$laplace$levels, function(level) {
      # `group` is one entry per subject, saying which unit of this level that
      # subject is in; `labels` is one entry per unit, the identifier the user
      # wrote. Both are built where the hierarchy is read (R/ctJuliaBackend.R),
      # so nothing downstream has to reconstruct either from the data -- which
      # is what the two call sites that used to do it got wrong in different
      # ways.
      list(name = as.character(level$name)[1L],
        units = as.integer(level$group),
        nunits = as.integer(level$ngroups)[1L],
        params = as.character(level$param),
        labels = if (is.null(level$labels)) NULL else as.character(level$labels))
    }))
  }
  effects <- spec$random_effects
  if (is.null(effects) || !length(effects) || !NROW(effects)) return(list())
  params <- unique(as.character(effects$param[effects$type %in% "sd"]))
  params <- params[!is.na(params)]
  if (!length(params)) return(list())
  n <- length(spec$subject_starts)
  list(list(name = idname, units = seq_len(n), nunits = n, params = params,
    labels = NULL))
}

.ctFitRandomEffectLevels <- function(fit) {
  idname <- .ctFitModelObject(fit)$subjectIDname

  # Selected by what the object *is*, not by the absence of a julia field.
  # `.ctFitIsJulia()` asks for `$model_spec`, which a prepared model from
  # `ctFit(fit = FALSE)` does not have -- it *is* the specification -- so that
  # test sent every prepared model down the stan branch, where `getparnames()`
  # fails and the answer came back as "no random effects". Which is this
  # function's whole failure mode, reintroduced inside it.
  levels <- if (inherits(fit, 'ctStanFit')) {
    varying <- tryCatch(getparnames(fit, subjvariationonly = TRUE),
      error = function(e) character())
    if (!length(varying)) list() else {
      n <- as.integer(fit$standata$nsubjects)
      list(list(name = idname, units = seq_len(n), nunits = n,
        params = as.character(varying), labels = NULL))
    }
  } else {
    spec <- .ctBackendSpec(fit)
    # An empty answer has to mean "this model declares no individual
    # differences", so anything this cannot read says so instead of agreeing.
    if (is.null(spec$parameter_table)) {
      stop('Cannot read the random effect structure of this object: it is ',
        'neither a stan fit nor a prepared julia specification.', call. = FALSE)
    }
    .ctSpecRandomEffectLevels(spec, idname = idname)
  }

  # The innermost level's units are the subjects, so its labels are their ids.
  if (length(levels) && is.null(levels[[1L]]$labels)) {
    map <- try(.ctFitIdMap(fit), silent = TRUE)
    if (!inherits(map, "try-error") && nrow(map) == levels[[1L]]$nunits) {
      levels[[1L]]$labels <- as.character(map$original)
    }
  }
  levels
}

# Does this fit declare individual differences at all?
#
# The question worth asking before reporting a between-unit quantity computed
# some other way: an empty answer here is a statement about the model, where
# "I found no carrier states" is a statement about one representation.
.ctFitHasRandomEffects <- function(fit) length(.ctFitRandomEffectLevels(fit)) > 0L

# A copy of the fit re-prepared against a different long data frame: the fit's
# estimates under the model the fit ran, with other subjects, rows or values.
# What ctPredict(newdata =) and ctFitUpdate(data =, refit = FALSE) put new data
# under a fit with, ctPredictTIP() builds its covariate grid of pseudo-subjects
# with, and ctLOO() its training folds.
#
# Prepared under the fitted model rather than set up afresh from the model as
# written, so the structure is the fit's whatever the data: ctFit() drops the
# random effects for a single subject, and a specification set up so for one
# new patient read the fit's estimates as another model's parameters. The data
# themselves are read as ctFit() reads them (`.ctFitDataCheck()`, the smooth
# terms' basis columns, `.ctPrepareData()`, which sets a missing TD predictor
# to zero), and the prepared data replace the fit's, so `$standata` and `$data`
# describe the same subjects as the specification. Preparation's messages are
# about fitting these rows -- a population rank too high for one subject,
# uncentred predictors -- and nothing is fitted here, so they are not passed on.
.ctFitReplaceData <- function(fit, datalong) {
  julia <- .ctFitIsJulia(fit)
  model <- .ctFitModelObject(fit)
  datalong <- data.frame(datalong)
  if (length(model$TIsmooths)) datalong <- .ctTIsmoothData(model, datalong,
    includeOutcome = isTRUE(fit$args$input$optimcontrol$tipredMissingIncludeOutcome))$data
  datalong <- .ctFitDataCheck(datalong, model)
  # The fit's estimator, as ctFit() hands it to the preparation: stan's
  # schedule of when matrices are recomputed, and whether a missing TI
  # predictor is imputed or a parameter, follow it.
  sampled <- .ctFitCallSampled(fit)
  standata <- suppressMessages(.ctPrepareData(model, datalong, sample = sampled,
    tipredMissing = if (julia) 'leave' else if (sampled) 'sample' else 'impute'))
  # Settings ctFit() adds to the prepared data, which are the fit's, not the data's.
  for (setting in c('verbose', 'savesubjectmatrices', 'gendata', 'savescores')) {
    if (!is.null(fit$standata[[setting]])) standata[[setting]] <- fit$standata[[setting]]
  }
  fit$standata <- standata
  fit$data <- .ctStandataNA(standata)
  if (!julia) return(fit)
  spec <- .ctBackendSpec(fit)
  prepared <- suppressMessages(.ctJuliaPrepare(datalong, model,
    prepared_data = standata, project = spec$project,
    intoverpop = .ctBackendIntOverPop(spec), laplacecontrol = spec$laplace$inner))
  # Carry across the two things that are properties of the *fit* rather than of
  # the data, and that re-preparation would otherwise silently drop: the prior
  # specification (a function of the model, and `priors` defaults to FALSE
  # here) and the integration step. Cross-validation re-optimises against a
  # re-prepared specification, and a refit that quietly lost its priors or its
  # step size would not be the same model. A step chosen by
  # `maxtimestep = 'auto'` is a count per fitted row, and goes only with those
  # rows: ctPredictTIP()'s pseudo-subjects are none of them.
  prepared$priors <- spec$priors
  # And the route: a variational fit's data put under it are integrated by
  # the bound as the fit's were, with its linear term, which is the fit's
  # correction of the bound's slope as the priors are its own; prepared as a
  # Laplace specification, ctLOO's folds, prediction for new data and
  # ctFitUpdate(refit = FALSE) read Laplace's terms and modes under a
  # variational estimate.
  if (!is.null(spec$laplace$variational) && !is.null(prepared$laplace))
    prepared$laplace$variational <- spec$laplace$variational
  fit$model_spec <- .ctJuliaCarryFit(prepared, spec, .ctFitRawEstimate(fit))
  fit
}
