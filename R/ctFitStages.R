# The stages of a julia fit, each a function of one state.
#
# A fit is a chain of optimiser runs (`.ctJuliaOptimise()`), and every run but
# the first goes on from where another ended, often on a changed objective: the
# filter's mesh refined, the loadings written again on other leading effects,
# the smoothing parameters moved. Where a run ended is more than its point. It
# is each unit's maximum there, what L-BFGS learnt of the curvature, an exact
# Hessian in hand, the other maxima the run found, and the start the fit took.
# Until 2027-01 each call handed on the items its author had thought of, and a
# new kind of stage or a new item meant finding every call: about ten fixes in
# five months each added one item to one call
# (CT-SEM review/FIT-stage-handoffs-assessment-2027-01-01.md).
#
# So it is one list, `state`, which every stage takes whole and returns:
#
# - `.ctFitRun()` is the one caller of `.ctJuliaOptimise()` in a fit. It starts
#   the run from everything the state holds and writes back where it ended.
# - `.ctFitMove()` is the one place the fit changes its objective between two
#   runs. It carries everything the state holds to the new one. (A run takes the
#   units' other maxima it finds into its own, `.ctFitTake()`.)
# - A run that may not be kept (a finer mesh level, the run without SAEM) runs
#   on a copy. The state before it is the one to go back to, charged with what
#   the trial cost (`.ctFitCharge()`).
#
# A new item of state goes into these three and nowhere else, and a new stage
# is a function that calls them. test-fit-stages.R holds the package to it.
#
# What the state holds:
#   spec        the specification in force, with the units' other maxima the
#               runs found (`spec$laplace$known`), which are part of its objective
#   point       where the fit is: the raw parameters, and the states' innovations
#               after them on the state-explicit target
#   modes       each unit's maxima there (`.ctJuliaResultModes()`), further
#               starts for the next run's opening search and held by everything
#               that reads the objective there (R/ctJuliaFitModes.R)
#   kept        an exact Hessian for the next run to start on: `hessian`, `at`
#   inverse     L-BFGS's first metric, from the fit this one starts from
#   pairs       whether the objective keeps L-BFGS's curvature between runs
#   result      the last kept run's engine result, with its own counts
#   spent       the counts of every run since the warm-up
#   correction  the last certification's record (`.ctBackendCorrectResult()`)
#   stages      a row for each run (`.ctFitStageRows()`), and `run`, the row of
#               the run that ended where the fit is
#   moved       what has changed in the objective since that run
#   start, coldstart   where the first run started, and the start before the
#               warm-up moved it
#   ownstart, given   whether the start is ctsem's own, and whether `inits`, or
#               a checkpoint, said anything of it
#   joint, nstate   the state-explicit target and its innovations
#   substeps, levels   the filter's mesh as the fit reports it, and its levels
#   checkpoint  the checkpoint's file and what its next write names
#   fromfit, cachebefore   what the cache keeps beside `spec` (`.ctFitSettle()`)
# and what the fit was asked for, which no stage changes: npar, control,
# gradient, cores, verbose, callback, intoverstates.

# The early phases are for a run that starts away from an optimum, which every
# run after the first does not.
.ctFitLaterControl <- list(saem = FALSE, stochastic = FALSE, batch = FALSE)

.ctFitObjective <- function(spec) .ctJuliaObjective(structure(spec,
  class = c("ctJuliaModel", "ctFitModel")))

# One optimiser run from where the fit is, on the objective in force. `control`
# changes the fit's `optimcontrol` for this run; `walked`, `resumed` and
# `probed` are `.ctJuliaOptimise()`'s, and so is anything in `...`. `settled`
# marks the run's checkpoints as the certified stage's. `settle = FALSE` leaves
# the cache alone, for a run compared with another on an earlier objective.
.ctFitRun <- function(state, stage, control = list(), walked = FALSE,
  resumed = FALSE, probed = FALSE, settled = FALSE, settle = TRUE,
  label = NULL, ...) {
  first <- is.null(state$result)
  checkpoint <- state$checkpoint
  if (settled && !is.null(checkpoint)) checkpoint$settled <- TRUE
  result <- .ctJuliaOptimise(state$spec, state$point,
    optimcontrol = utils::modifyList(if (first) state$control else
      utils::modifyList(state$control, .ctFitLaterControl), control),
    gradient = state$gradient, cores = state$cores, verbose = state$verbose,
    callback = state$callback, objective = state$joint, progress_label = label,
    resumed = resumed, inverse = state$inverse, hessian = state$kept$hessian,
    hessian_at = state$kept$at, walked = walked, checkpoint = checkpoint,
    probed = probed, pairs = state$pairs, coldstart = state$coldstart,
    resume = state$modes,
    # A start of ctsem's own may be moved where the engine refuses it
    # (`.ctStartFallback()`), one the caller supplied never is.
    fallback = first && state$ownstart, ...)
  moved <- result$start_fallback
  if (!is.null(moved)) {
    if (identical(state$coldstart, state$point)) state$coldstart <- moved
    state$start <- moved
  }
  state$spent <- state$spent + .ctJuliaRunCounts(result)
  state <- .ctFitTake(state, stage, result)
  # A run that ends on its walk certifies nothing, so the last certification
  # stands until the next run that makes one.
  if (!isTRUE(walked)) state$correction <- as.list(result$retry)
  # These were for this run. The next starts on what this one left.
  state$inverse <- NULL
  state$kept <- NULL
  if (!is.null(state$checkpoint)) {
    state$checkpoint$hessian_id <- NULL
    state$checkpoint$settled <- NULL
  }
  if (settle) .ctFitSettle(state)
  state
}

# Where a run ended, taken into the state.
.ctFitTake <- function(state, stage, result) {
  before <- NROW(state$stages)
  state$stages <- rbind(state$stages, .ctFitStageRows(state, stage, result))
  state$run <- before + which(result$runrecord$kept)
  # Maxima of units a run kept as starts belong to the objective from then on:
  # every stage and evaluation after it, and the fit, build it from `spec`.
  if (!is.null(result$laplace_known)) state$spec$laplace$known <- result$laplace_known
  state$point <- as.numeric(result$minimizer)[seq_along(state$point)]
  state$modes <- .ctJuliaResultModes(result)
  state$result <- result
  state$moved <- character()
  state
}

# `state` after a run on a copy of it (`trial`) that is not kept: where it was,
# with what the run cost.
.ctFitCharge <- function(state, trial) {
  state$spent <- trial$spent
  state$stages <- trial$stages
  state
}

# `state` with the other maxima of units that `other` knows, which are the
# model's whichever mesh they were found on.
.ctFitKnown <- function(state, other) {
  if (is.null(other$spec$laplace$known)) return(state)
  spec <- state$spec
  spec$laplace$known <- other$spec$laplace$known
  .ctFitMove(state, spec, character())
}

# `state` where the run that left `other` ended, on `state`'s own objective.
.ctFitAt <- function(state, other) {
  ended <- c("point", "modes", "result", "correction", "run")
  state[ended] <- other[ended]
  state
}

# The rows of `fit$optim$stages` for a stage of `state`, one for each engine run
# it made (`.ctOptimRecord()`): which stage it was, what the run was for, the
# row of the run it went on from (0 for none), what had changed since (`""` for
# nothing), the log posterior where it opened and ended, and what it cost. The
# stage's first run goes on from the last stage's, with what the fit has changed
# in the objective between the two. A run that opens well below where the run
# before it ended, from the same point on the same objective, was not handed
# something that run had (`.ctFitStageDrops()`).
.ctFitStageRows <- function(state, stage, result) {
  rows <- result$runrecord
  first <- rows$from == 0L
  rows$from <- ifelse(first, .ctJuliaOr(state$run, 0L), rows$from + NROW(state$stages))
  rows$change[first] <- paste(unique(state$moved), collapse = ", ")
  cbind(stage = stage, rows[setdiff(names(rows), "kept")])
}

# The runs of `stages` that opened more than `tolerance` below where the run they
# went on from ended, on the same objective (rewritten loadings are the same
# one in other coordinates). On a changed objective the two values are not
# each other's.
.ctFitStageDrops <- function(stages, tolerance) {
  from <- replace(stages$from, stages$from < 1L, NA)
  drop <- stages$ended[from] - stages$opened
  stages[which(stages$change %in% c("", "loadings") & drop > tolerance), , drop = FALSE]
}

# Stops a fit any of whose runs opened so, under
# `options(ctsem.stagedrops = "stop")`, which the tests set: nothing a fit does
# between two runs moves it down, so something the earlier run ended with was
# not handed on. On the affect pilot such a run opened 7.8 nats low and took
# three hours to climb back. Nothing else says so: the fit ends well. Asked once
# the runs are done, since a stage that tries a run catches its errors.
.ctFitStageCheck <- function(state) {
  if (!identical(getOption("ctsem.stagedrops"), "stop")) return(invisible(NULL))
  stages <- state$stages
  dropped <- .ctFitStageDrops(stages, .ctBackendResolvedTolerance(state$result,
    .ctBackendConvergeTol(state$control)))[1L, ]
  if (!is.na(dropped$from)) stop("Internal error: a run of the fit (",
    dropped$stage, ", ", dropped$run, ") opened ", signif(stages$ended[dropped$from] - dropped$opened, 2),
    " below where the run it went on from (", stages$stage[dropped$from], ") ended, ",
    "on the same objective.", call. = FALSE)
  invisible(NULL)
}

# The fit's result as it reports it: the last kept run's, counting every run
# (`.ctJuliaAddRunCounts()`).
.ctFitResult <- function(state) .ctJuliaAddRunCounts(state$result,
  state$spent - .ctJuliaRunCounts(state$result))

# An objective is cached under everything it is built from, the units' other
# maxima among it. So each specification the fit replaces leaves its objective
# in the cache for the rest of the session, with the workspaces it grew for
# every subject: the warm-up's, the one before the measurement update's plan,
# each mesh level tried, each smoothing pass's, the loadings before they were
# anchored again, and the objective a run started on whenever it kept another
# maximum of a unit, which on a large Laplace model is every run. This drops
# what the fit has gained but the objectives of the specification in force (and
# of a fit it started from): between stages, where nothing else is read again.
# On the affect pilot's tied fit (1,321 units, 80 random effects, 12 threads)
# Julia held 3 GB more after each of three runs, and 8 GB more with the units'
# passes on a GPU (workstation, 2026-12-26; CT-SEM
# review/REVIEW-gpu-laplace-units-report-2026-12-24.md, section 9), and that
# fit's Julia held 27 GB five smoothing passes in (dev1, 2026-12-26, CT-SEM
# scripts/gpu-laplace-units-assessment-2026-12/objective_memory_per_smoothing_pass.R).
.ctFitSettle <- function(state) invisible(.ctJuliaCacheTrim(state$cachebefore,
  list(state$spec, state$fromfit)))

# Moves the fit to another objective: `spec`, the one in force changed in its
# mesh, its measurement update's plan, its smoothing parameters or the effects
# that lead its loadings (`turns`, `.ctLoadingAnchorsChoose()`'s). `point` is
# where the fit then is, where that changes too. What the state holds goes with
# it, each item by what the change means for it:
#
# - L-BFGS's curvature goes unchanged to an objective that is the same one
#   integrated more closely (`ctsem_curvature_move!`). A change of the smoothing
#   parameters is a known change of precision on the penalised coefficients, so
#   each pair is changed by exactly that (`ctsem_lbfgs_carry!`): a pass that
#   started cold learnt again what the stage before it ended with. The pairs go
#   only where the next run starts within a standard error of where they were
#   learnt (`near`), the distance over which a curvature is taken as constant.
#   The first pass often starts far off, where the model puts the optimum for
#   parameters that moved a hundredfold, and pairs from elsewhere then give one
#   long step: on test-julia-tismooth.R's fixture that step took a scale's raw
#   value from -0.9 to -65, where the objective is flat and 0.09 lower, and the
#   fit stayed there. The local curvature (`lbfgs_local`) goes however far the
#   pass starts: without it a pass that starts without pairs has nothing behind
#   its steps, and on the affect pilot's tied fit such a stage gave way to its
#   finish after two iterations, whose walk made a seventh of what L-BFGS made
#   an hour once it had built one, 41 minutes. Rewritten loadings are other
#   coordinates, so none goes with them.
# - The units' maxima stay where they are, or turn with their coordinates
#   (`.ctLoadingModesTurned()`): the known ones and those the last run ended
#   on. Dropped, the next stage opened with a search from the origin, which on
#   the affect pilot lacked maxima the fit had found on its way and started 9 to
#   18 nats under where the last stage ended.
# - The state-explicit target has one innovation per substep, so its objective
#   and the innovations are built again.
.ctFitMove <- function(state, spec, what, point = NULL, turns = NULL, near = TRUE,
  settle = FALSE) {
  before <- state$spec
  if (!is.null(turns)) {
    old <- .ctFitObjective(before)
    spec$laplace$known <- .ctLoadingModesTurned(old, turns, before$laplace$known)
    state$modes <- .ctLoadingModesTurned(old, turns, state$modes)
    if (!is.null(state$modes$at)) state$modes$at <-
      as.numeric(point)[seq_along(state$modes$at)]
  }
  state$spec <- spec
  if (!is.null(point)) state$point <- as.numeric(point)
  if (identical(spec, before)) return(state)
  if (!is.null(state$joint)) {
    state$joint <- .ctJuliaJointObjective(spec, state$npar)
    state$nstate <- .ctJuliaStateDimension(spec)
    state$point <- c(state$point[seq_len(state$npar)], numeric(state$nstate))
  } else if (!is.null(state$result)) {
    new <- .ctFitObjective(spec)
    precision <- .ctFitPenaltyChange(before, spec)
    if (!is.null(turns)) {
      .ctJuliaCall("ContinuousTimeSEM.ctsem_lbfgs_forget!", new)
    } else if (!is.null(precision)) {
      .ctJuliaCall("ContinuousTimeSEM.ctsem_lbfgs_carry!", new, .ctFitObjective(before),
        .ctJuliaVector(precision$index), .ctJuliaVector(precision$change), near)
    } else {
      .ctJuliaCall("ContinuousTimeSEM.ctsem_curvature_move!", new, .ctFitObjective(before))
    }
  }
  state$moved <- c(state$moved, what)
  if (settle) .ctFitSettle(state)
  state
}

# The change of precision on each penalised coefficient between two
# specifications that differ in their smoothing parameters; NULL where they do
# not.
.ctFitPenaltyChange <- function(before, spec) {
  if (is.null(spec$penalty) || is.null(before$penalty) ||
      identical(spec$penalty$lambda, before$penalty$lambda)) return(NULL)
  list(index = as.integer(unlist(spec$penalty$index)),
    change = as.numeric(rep(spec$penalty$lambda - before$penalty$lambda,
      lengths(spec$penalty$index))))
}

# The state a fit begins with: its starting values, from a checkpoint, `inits`,
# another fit, or ctsem's own, and everything that comes with them. `resume`:
# the units' maxima at `inits`, where the maximum check found the point
# (`.ctBackendMaximumCheck()`). `cachebefore`: what the caches held as the fit
# began.
.ctFitState <- function(model_spec, npar, datalong, model, inits, cores,
  optimcontrol, verbose, intoverstates, gradient, resume, cachebefore) {
  .ctJuliaVariationalReset(model_spec)
  state <- list(spec = model_spec, npar = npar, modes = resume,
    spent = .ctJuliaRunCounts(list()), moved = character(), pairs = FALSE,
    nstate = 0L, reanchored = FALSE, control = optimcontrol, gradient = gradient,
    cores = cores, verbose = verbose, callback = optimcontrol$callback,
    intoverstates = isTRUE(intoverstates), cachebefore = cachebefore)
  # The fit the start is taken from: `inits` itself, or the one values made from
  # it name (ctModelImprove's refits, `.ctImproveRefit()`).
  state$fromfit <- if (inherits(inits, "ctFit")) inits else attr(inits, "startfit")
  # A checkpoint from an earlier run of this fit is its start, and its modes
  # the opening search's further starts (`.ctJuliaCheckpoint()`).
  checkpoint <- .ctJuliaCheckpoint(optimcontrol, model_spec, npar, intoverstates)
  resumedsettled <- FALSE
  if (!is.null(checkpoint)) {
    if (!is.null(checkpoint$start)) inits <- checkpoint$start
    if (!is.null(checkpoint$resume)) state$modes <- checkpoint$resume
    # Its loadings are on the triangles the run had written by then. The
    # smoothing parameters the checkpoint's point was optimised at, which the
    # fit goes on from rather than estimating them again from their start, and
    # the exact Hessian it kept, for the first stage's finish to walk on where
    # the objective is the one it was formed on.
    state$spec <- .ctJuliaStateTake(model_spec, checkpoint$state)
    if (!is.null(checkpoint$hessian) &&
        identical(.ctJuliaCheckpointState(state$spec), checkpoint$state))
      state$kept <- list(hessian = checkpoint$hessian, at = checkpoint$hessian_at)
    # A resume that holds the Hessian of the certified stage a fit ends on:
    # its first stage is that stage gone on, and the smoothing parameters'
    # check on its Hessian is taken as the run that formed it would have
    # taken it (`checked`, in `.ctFitSmoothing()`).
    resumedsettled <- isTRUE(checkpoint$settled) && !is.null(state$kept)
    if (!resumedsettled) checkpoint$settled <- NULL
    if (is.null(state$kept)) checkpoint$hessian_id <- NULL
    state$checkpoint <- checkpoint[setdiff(names(checkpoint),
      c("start", "resume", "hessian", "hessian_at"))]
  }
  state$resumedsettled <- resumedsettled
  # Whether the start is ctsem's own.
  state$ownstart <- is.null(inits) || identical(inits, "random")
  state$given <- !is.null(inits)
  # Starting values read off the data, for the diagonals whose defaults are
  # guesses about the data's scale. See R/ctDataStart.R for what is derived and
  # why; `optimcontrol$datastart = FALSE` restores the fixed start. Supplied
  # `inits` are never overridden -- a starting value the caller chose is the
  # one thing here that is not a guess. `say` for the fit's own start, not for
  # the run-off escape's (below).
  initsd <- .ctJuliaOr(optimcontrol$initsd, .01)
  withdata <- function(base, say = TRUE) .ctWithDataStart(base, datalong, model,
    state$spec, optimcontrol, say = say && verbose > 0)
  start <- .ctJuliaInitialValues(npar, inits, initsd = initsd, spec = state$spec)
  if (!state$given) start <- withdata(start)
  # Its loadings along the gradient there, and the effects that lead them
  # (R/ctLoadingAnchors.R).
  if (state$ownstart && state$intoverstates) {
    led <- .ctLoadingGradientStart(state$spec, start, gradient, cores)
    if (!is.null(led)) {
      if (!identical(led$spec, state$spec)) .ctJuliaForgetObjective(state$spec)
      state$spec <- led$spec
      start <- led$values
      .ctJuliaVariationalReset(state$spec)
    }
  }
  # The state-explicit target, when asked for: the same optimiser over a longer
  # vector. The innovations start at zero, which is both their prior mode and
  # the trajectory the parameters alone imply -- there is nothing better to
  # start them at and nothing arbitrary about it.
  if (!state$intoverstates) {
    state$joint <- .ctJuliaJointObjective(state$spec, npar)
    state$nstate <- .ctJuliaStateDimension(state$spec)
    start <- c(start, numeric(state$nstate))
  }
  # Started at another julia fit's estimate, the first stage takes that fit's
  # curvature as L-BFGS's first metric, and its units' maxima as a stage takes
  # the last one's.
  if (is.null(state$joint) && .ctFitIsJulia(state$fromfit)) {
    state$inverse <- .ctJuliaInverseFromFit(state$fromfit, state$spec, npar, start)
    if (is.null(state$modes))
      state$modes <- .ctJuliaModesFromFit(state$fromfit, state$spec)
  }
  # The start before the warm-up moves it, where a run-off escape restarts the
  # parameters it does not hold (`.ctBackendStallEscape()`): the warm-up's end
  # is already in the basin the escape is leaving. So is a start the caller
  # chose where it is an earlier fit's estimate, as `ctFitFlatRetry()` hands
  # it, so with `inits` the escape restarts from the start the fit takes
  # without them.
  state$point <- state$coldstart <- start
  if (state$given && isTRUE(optimcontrol$flatretry) && state$intoverstates)
    state$coldstart <- withdata(.ctJuliaInitialValues(npar, NULL, initsd = initsd,
      spec = state$spec), say = FALSE)
  # The iterated measurement update's steps a row are chosen as the mesh is
  # (`.ctFitReplan()`). Not on the state-explicit target, which has no
  # measurement update.
  state$replan <- is.null(state$joint)
  state
}

# `carefulfit`, the same argument `stanoptimis` takes and with the same
# meaning: a first pass with the priors on, to get starting values, when
# priors are otherwise off. It runs on every model by default, to the prior
# objective's own convergence, capped at `.ctJuliaWarmCap` (200)
# iterations; a number sets the cap, FALSE turns it off.
#
# What it buys is where the fit lands: the prior holds every coordinate near
# the middle of its transform while the rest of the vector finds its place,
# so the likelihood starts from a point no boundary has captured -- a
# correlation at one, an sd at zero, a drift at white noise. Its history:
#
# - Until 2026-11-08 the cap was 10 and the warm-up ran only where an
#   indicator was not Gaussian (Charles, 2026-09-27). Ten was set when the
#   first step was a full unit alpha and the transform metric was on, on a
#   simulation study where a cap of 20 left a mixed-indicator model at a
#   random-effect sd of 8 (truth 0.5) that 10 removed. That study at today's
#   optimiser (dev/simstudies/simstudy-carefulfit.R with caps 0, 10 and 200:
#   one latent, random CINT, 60 subjects x 10 occasions, four indicator
#   kinds, both routes, 720 fits, dev4 2026-11-08) no longer shows it: 200
#   was never below no warm-up, and above it twice (13.4 and 1.9 nats, fits
#   that did not converge without); against 10 it rescued three fits that 10
#   left unconverged 2.3-10.2 nats short, and lost 0.34-0.45 nats on one
#   ordinal data set, on both routes, where 10 reached a second maximum at
#   sd 0. The warm-up's own iterations there were at most 38.
# - The ctsem book's full-rank quadratic trend model reached 1787.6-1824.5
#   (-2LL) from eight seeds with no warm-up and 1785.13 from all eight with
#   it run to convergence (70-115 iterations); its FE-DPM with the transform
#   metric reached the best maximum from 6 of 6 seeds only so.
# - On the bench's 70 default cells (review/bench/2026-11-08-warmup.md) the
#   objective each fit maximises was higher in four cells (AnomAuth S1 and
#   S2 by 25.2 and 24.3, gB8 by 0.2 and 0.02) and lower in one (gA14 s3,
#   0.36); every cell converged and certified either way. The exact log
#   likelihood moved the other way on AnomAuth, 4.7 and 4.8 nats down: the
#   point the warmed fit reaches is where Laplace over-credits a random
#   drift's sd, and the fit's random-effects check reports the gap there.
#   The warm-up was 61% of the warmed cells' gradients, the fit after it
#   needed 0.80 of the cold fit's, 1.49 times the gradients in all.
#
# Neither the transform metric (off by default since 2026-11-07) nor the
# short first step replaces it: conditioning and basin selection are
# different problems.
#
# What it did is recorded from what executed rather than from what was asked
# for (`state$warmup`): a stage whose builder returned NULL looks exactly like
# one that ran unless the fit says which. `skipped` is why not, NA when it ran
# and its point became the start; `iterations` what it took.
.ctFitWarmup <- function(state, prepared_data, priors, priorscope) {
  npar <- state$npar
  careful <- state$control$carefulfit
  if (is.null(careful)) careful <- TRUE
  cap <- if (isTRUE(careful)) .ctJuliaWarmCap else
    if (is.numeric(careful) && length(careful) == 1L && careful >= 1)
      as.integer(careful) else 0L
  skip <- function(why, iterations = 0L) {
    state$warmup <- list(skipped = why, iterations = iterations)
    state
  }
  if (cap < 1L) return(skip("switched off by optimcontrol$carefulfit"))
  # `stanoptimis` turns `carefulfit` off when starting values were supplied,
  # since the point of the pass is to produce some. Overriding a starting
  # value the caller chose would be worse than surprising.
  if (!state$ownstart) return(skip("starting values were supplied"))
  # And not at all on the state-explicit target. The warm-up exists to place
  # the *population* parameters from the priors; the innovations already
  # start at their own prior mode, and running a second optimisation over
  # the whole extended vector to rediscover that would cost as much as the
  # fit it is warming.
  if (!state$intoverstates) return(skip("intoverstates=FALSE"))
  # Under exactly these priors a warm-up would be the first iterations of the
  # fit itself. The fit's own prior scope, as `.ctJuliaPrepare()` read it: a
  # NULL scope is the logical `priors` alone.
  if (isTRUE(priors) && !identical(priorscope, "randomCorr"))
    return(skip("priors=TRUE: the fit already has these priors"))
  if (is.null(prepared_data)) return(skip("no prepared data to build the priors from"))
  # The warm-up has its own prior scope, N(0,1) on every raw coordinate -- the
  # spec `priors = TRUE` builds -- whatever the fit's own priors are. It used
  # to borrow the fit's: it ran only when `priors` was FALSE, which was right
  # while the scopes were all or none, and while `priors = 'randomCorr'` was
  # the julia default (4b2dbf05, 2026-09-22, to 2026-10-19) resolved to TRUE on
  # every default fit, so the stage was skipped there while `$optim$carefulfit`
  # reported that it ran. A prior on the random-effect correlations alone does
  # nothing to place the rest of the vector, which is what this stage is for.
  #
  # `.ctBackendLaplacePriorSpec` refuses shapes it cannot map onto the model's
  # raw layout rather than mis-assigning priors across levels, so this is
  # allowed to fail and simply leave the fit unwarmed.
  warm <- state
  warm$spec$priors <- try(.ctJuliaFullPriorSpec(state$spec, prepared_data, npar),
    silent = TRUE)
  if (inherits(warm$spec$priors, "try-error") || !length(warm$spec$priors$index))
    return(skip("the priors do not map onto this model's layout"))
  .ctJuliaVariationalReset(warm$spec)
  # No callback here, deliberately. This stage is a starting-value device,
  # not the fit: it optimises a *different* objective (the posterior rather
  # than the likelihood) and its result is used only as the start.
  #
  # Passing the user's callback through gave it two runs of iteration
  # numbers -- 1..10 from here, then 1..N from the fit -- so a front end
  # drawing a live trace saw the counter restart, and
  # `max(seen$iterations)` reported this stage's cap rather than the fit's
  # iteration count. That broke the contract the callback shares with
  # `fit$optim$trace` and `fit$optim$iterations`, both of which describe the
  # fit alone. Reported as test-julia-trace.R expecting 8 and seeing 10,
  # which is exactly the cap it had.
  warm$callback <- NULL
  warm$checkpoint <- NULL
  # No overshoot probe either, and for the same reason as the callback:
  # this stage is a starting-value device and its convergence verdict is
  # discarded -- only `minimizer` is read. The probe costs up to
  # `4 * npar` value-only evaluations, which on a 50-subject laplace fit
  # is about a fifth of a stage, so paying it for a verdict nobody reads
  # doubled what the probe costs a default fit.
  #
  # Nor the Newton finish, nor batching: L-BFGS over all the data, to its
  # own stopping rule, which is the stage every measurement above ran,
  # with its gap rule at the certification's bar rather than a hundredth
  # of it (the fit's own): its point is only a start for another
  # objective. On the optimiser bench's 71 default cells that took a
  # tenth of the warm-up's gradients and changed no end point for the
  # worse; at 0.005 nats, the bar of other stages whose objective
  # changes next, AnomAuth's creeping warm-ups halved their fits but six
  # fits changed basin, four for the worse
  # (CT-SEM/review/bench/2026-12-warmtol.md).
  # The finish would polish the prior mode with Hessians -- 18 Newton
  # steps after 6 L-BFGS iterations on the ten-subject fixture in
  # test-backend-controlsurface.R -- precision a starting value has no
  # use for. A batch would make the pass a warm start from a subset of
  # the subjects, which measured worse than no warm-up at all (116 of 120
  # converged against 117, and a random-effect sd of 2.3 for a truth of
  # 0.5).
  warm <- try(.ctFitRun(warm, "prior warm-up",
    control = c(list(overshoot = "off", newton = FALSE, batch = FALSE),
      if (is.null(state$control$innergaptol))
        list(innergaptol = .ctBackendConvergeTol(state$control))),
    maxiter = as.integer(cap), label = "prior warm-up", settle = FALSE,
    # A stage with a budget: its counter keeps the cap as denominator, and
    # no sgd or SAEM phase runs in it.
    progress_budget = TRUE), silent = TRUE)
  # A warm start is only a starting value: if it produced numbers the fit
  # can use, use them, and otherwise start where we would have anyway.
  if (inherits(warm, "try-error")) return(skip("the warm-up failed"))
  state$stages <- warm$stages
  state$run <- warm$run
  state$moved <- "priors"
  state$coldstart <- warm$coldstart
  iterations <- as.integer(.ctJuliaOr(warm$result$iterations, 0L))[1L]
  if (!all(is.finite(warm$point)))
    return(skip("the warm-up returned no usable point", iterations))
  state$point <- warm$point
  # Its modes go with its point, where none came with the start. Without them
  # one of six seeded fits of a choice and response time model with contaminant
  # trials stopped at the first stage's opening search, a person's inner mode
  # not found from the origin where the warm-up had held it (CT-SEM
  # review/FILTER-mesh-loop-three-forms-2026-12-14.md).
  if (is.null(state$modes)) state$modes <- warm$modes
  skip(NA_character_, iterations)
}

# The filter's mesh where the fit is, chosen again (`.ctJuliaAutoSubsteps()`).
.ctFitRemesh <- function(state) {
  chosen <- .ctJuliaAutoSubsteps(state$spec, state$point[seq_len(state$npar)],
    cores = state$cores)
  state <- .ctFitMove(state, chosen$spec, "mesh")
  state$substeps <- chosen$summary
  state
}

# The iterated measurement update's steps a row where the fit is, chosen again
# (`.ctJuliaRelinPlan()`).
.ctFitReplan <- function(state) {
  planned <- .ctJuliaRelinPlan(state$spec, state$point[seq_len(state$npar)],
    cores = state$cores)
  if (identical(planned$relinsteps, state$spec$relinsteps)) return(state)
  .ctFitMove(state, planned, "measurement plan")
}

# Automatic substeps: a mesh chosen at the starting values, to start on.
# Frozen within each stage so the objective stays smooth; see
# substep_mesh.jl. Where the fit's objective is the filter's, stages
# without a finish go to near the optimum on ever finer meshes until a
# finer one no longer moves the estimates by more than the target, and the
# fit finishes on the last mesh that did not need refining
# (`.ctFitChooseLevels()`); with smoothing parameters to estimate, those stages
# follow the smoothing passes. Chosen at the start alone, the mesh was chosen
# for dynamics the fit then left. Otherwise -- the state-explicit
# target, which has one innovation per substep, so its objective and start
# vector are rebuilt whenever the mesh changes, or a resume holding a
# Hessian -- the mesh is chosen again at the optimum and the fit redone
# once from there if it moved. The measurement update's plan goes with it.
.ctFitPlaceMesh <- function(state) {
  if (!is.null(state$spec$substeps)) {
    state <- .ctFitRemesh(state)
    # A mesh that could not be chosen at a start of ctsem's own is one sign
    # that the engine refuses it, and a mesh chosen there would serve nothing.
    if (state$ownstart && is.null(state$joint) &&
        (!isTRUE(state$substeps$finite) || isTRUE(state$substeps$stopped > 0L))) {
      changed <- .ctStartFallback(state$spec, state$point, state$gradient, state$cores,
        warmed = !identical(state$coldstart, state$point))
      if (!is.null(changed)) {
        state$point <- state$coldstart <- changed
        state <- .ctFitRemesh(state)
      }
    }
    # Subjects whose finer substeps the filter could not evaluate here: the
    # moments blow up within an interval near the starting values, which a
    # model parameterised so that raw values near zero are workable does not
    # do (a cubic drift whose coefficient was free in sign failed from 4 of 6
    # starts, review/SUBSTEP-midpoint-step-2026-12-04.md).
    substeps <- state$substeps
    if (isTRUE(substeps$stopped > 0L)) warning("At the starting values, finer ",
      "integration steps could not be evaluated for ", substeps$stopped, " of ",
      substeps$subjects, " subjects: the dynamics may be explosive there. ",
      "Parameterise the model so that raw parameter values near zero give ",
      "stable dynamics, or supply inits.", call. = FALSE)
  }
  if (state$replan) state <- .ctFitReplan(state)
  state
}

# From the start to the first optimum, by one of two routes: through stages
# with no finish, which place the choices a fit makes near its optimum -- the
# filter's meshes and the effects that lead a loading triangle -- and then the
# fit from where they ended, which forms its Hessian once; or directly.
.ctFitFirstStages <- function(state) {
  .ctFitSettle(state)
  state$start <- state$point
  control <- state$control
  # Where smoothing parameters are to be estimated, the first stage ends on its
  # walk too, as the smoothing passes do (`.ctFitSmoothing()`), where that walk
  # is on the Krylov model (`walked = 'dear'`): its exact Hessian would be
  # formed for the starting smoothing parameters, which the first pass usually
  # moves, and on the affect pilot that Hessian was 8.2 hours. Where the walk
  # starts on an exact Hessian it certifies as before. Nor where a checkpoint
  # brings the exact Hessian at this point, which certifies there at no cost.
  penalised <- !is.null(state$spec$penalty) && NROW(state$spec$penalty) > 0L
  state$walkfirst <- state$intoverstates && !isTRUE(control$estonly) &&
    !identical(control$certify, FALSE) && penalised && is.null(state$kept)
  # The measurement's nodes have levels of their own (`.ctNodeMeshLevel()`).
  nodelevels <- isTRUE(state$spec$measurement$auto)
  if (nodelevels && is.null(state$substeps)) state$substeps <- list(finite = TRUE)
  state$substeps <- .ctFitMeasurementNodes(state$substeps, state$spec)
  state$targeted <- !is.null(state$substeps) && isTRUE(state$substeps$finite) &&
    (!is.null(state$spec$substeps) || nodelevels) &&
    is.null(state$joint) && is.null(state$kept)
  # Whether effects lead a reduced-rank level's loading triangle
  # (R/ctLoadingAnchors.R), to be chosen again if they are weak there.
  rough <- state$targeted || (is.null(state$joint) && is.null(state$kept) &&
    .ctLoadingLed(state$spec))
  # A fit of several runs on objectives that differ by the filter's meshes or
  # by the penalty starts each from the curvature the last ended with; the
  # first starts cold, whatever an earlier fit left on an objective R had
  # cached.
  state$pairs <- is.null(state$joint) && (penalised || rough)
  if (state$pairs) .ctJuliaCall("ContinuousTimeSEM.ctsem_lbfgs_forget!",
    .ctFitObjective(state$spec))
  state <- if (rough) .ctFitFromRoughStages(state, nodelevels) else .ctFitDirectly(state)
  # Nothing certifies on the state-explicit route: its curvature is the
  # profile's, which the states flatten, so there is nothing to certify against
  # -- the same reason that route reports no standard errors. Nor a run that
  # ended on a jump: its point is on no continuous objective (a refined fit
  # certifies where its rounds end).
  state$certifying <- state$intoverstates && !isTRUE(control$estonly) &&
    !identical(control$certify, FALSE) && is.null(state$result[["jumprecord"]])
  state
}

# The measurement's nodes and lattice points in the mesh's summary.
.ctFitMeasurementNodes <- function(summary, spec) {
  if (is.null(spec$measurement)) return(summary)
  summary$nodes <- as.integer(spec$measurement$nodes)
  summary$points <- as.integer(.ctJuliaOr(spec$measurement$points, 0L))
  summary
}

# The fit from its start, and once more where the mesh or the measurement
# update's plan, chosen again at its optimum, moved.
.ctFitDirectly <- function(state) {
  walked <- if (state$walkfirst) "dear" else FALSE
  state <- .ctFitRun(state, "fit", walked = walked)
  before <- state$spec
  if (!is.null(state$spec$substeps) && isTRUE(state$substeps$finite)) {
    state <- .ctFitRemesh(state)
    if (!identical(state$spec$max_timestep, before$max_timestep)) state$substeps$refit <- TRUE
  }
  if (state$replan && length(state$spec$relinsteps)) state <- .ctFitReplan(state)
  if (identical(state$spec$max_timestep, before$max_timestep) &&
      identical(state$spec$relinsteps, before$relinsteps)) return(state)
  .ctFitRun(state, "fit on the mesh moved", walked = walked)
}

# An L-BFGS run with no finish, to near the optimum of an objective that is
# about to change.
.ctFitRoughRun <- function(state) .ctFitRun(state,
  if (state$targeted) "filter mesh" else "before the loadings are led again",
  control = list(newton = FALSE, overshoot = "off", certify = FALSE,
    innergaptol = .ctSubstepRoughGap), settle = FALSE,
  label = if (state$targeted) "choosing substeps")

# The stages that place the filter's meshes and the loadings' leading effects
# near the optimum, and the fit from where they ended. With no mesh to choose
# there is one such stage, and the fit goes on from it with its pairs.
.ctFitFromRoughStages <- function(state, nodelevels) {
  zero <- c(time = 0L, nodes = 0L)
  # The filter's levels: the one each mesh is at (`at`), each one's error read
  # so far (`shift`), whether a comparison has been made (`compared`) and met
  # its target (`met`, `target`).
  state$levels <- list(at = zero, shift = c(time = NA_real_, nodes = NA_real_),
    compared = zero > 0L, met = zero > 0L, nodes = nodelevels,
    target = c(time = as.numeric(.ctJuliaOr(state$spec$substeps$target, NA_real_)),
      nodes = as.numeric(.ctJuliaOr(state$spec$measurement$target, NA_real_))))
  state <- .ctFitRoughRun(state)
  # Smoothing parameters to estimate shape the dynamics the levels are judged
  # on, so the levels wait until those have settled (`.ctFitSmoothing()`), and
  # only the level the fit starts on is placed here. Judged at the starting
  # parameters, a monotone curve still its line needed no substeps, and the
  # fit kept none: on a cubic drift it ended up to 1.9 standard errors from
  # its own refit, which started at the curve (CT-SEM
  # scripts/smooth-refit-settles-2026-12/).
  if (state$targeted && !state$walkfirst) state <- .ctFitChooseLevels(state) else
    if (state$targeted) state <- .ctJuliaOr(.ctFitToMesh(state, state$levels$at, NULL), state)
  # The measurement update's plan where the fit is, which a level above
  # brings with it.
  if (!state$targeted && state$replan && length(state$spec$relinsteps))
    state <- .ctFitReplan(state)
  # A reduced-rank level's triangle led by effects that barely vary there is
  # written again with the effects that vary most leading: the same
  # covariance, so the fit goes on from the same point.
  led <- .ctLoadingAnchorsChoose(state$spec, state$point)
  if (!is.null(led)) {
    state <- .ctFitMove(state, led$spec, "loadings",
      point = led$values[seq_len(state$npar)], turns = led$turns)
    state$reanchored <- TRUE
  }
  # The stages' objectives are done with: the levels tried, and the
  # specification before its loadings were anchored again.
  .ctFitSettle(state)
  .ctFitRun(state, "fit", walked = if (state$walkfirst) "dear" else FALSE, resumed = TRUE)
}

# `spec` with its meshes at `levels` (`c(time = , nodes = )`), and the
# measurement update's plan with it, where the fit is at `at`, and the mesh's
# summary; NULL where neither mesh would change. The time mesh is chosen again
# at `at` only where its level changes from `from` (or `from` is NULL), so a
# node level's comparison changes the nodes alone.
.ctFitMeshAt <- function(state, at, levels, from) {
  spec <- state$spec
  out <- .ctNodeMeshLevel(.ctTimeMeshLevel(spec, levels[["time"]]), levels[["nodes"]])
  summary <- state$substeps
  if (!is.null(spec$substeps) && (is.null(from) || levels[["time"]] != from[["time"]])) {
    chosen <- .ctJuliaAutoSubsteps(out, at, cores = state$cores)
    if (!isTRUE(chosen$summary$finite)) return(NULL)
    out <- chosen$spec
    summary <- chosen$summary
  }
  if (identical(out$max_timestep, spec$max_timestep) &&
      identical(out$measurement$nodes, spec$measurement$nodes) &&
      identical(out$measurement$points, spec$measurement$points)) return(NULL)
  if (state$replan && length(out$relinsteps))
    out <- .ctJuliaRelinPlan(out, at, cores = state$cores)
  list(spec = out, summary = .ctFitMeasurementNodes(summary, out))
}

# The fit on the meshes at `levels`, from where it is, or NULL as above.
.ctFitToMesh <- function(state, levels, from) {
  placed <- .ctFitMeshAt(state, state$point, levels, from)
  if (is.null(placed)) return(NULL)
  state <- .ctFitMove(state, placed$spec, "mesh")
  state$substeps <- placed$summary
  state
}

# The filter mesh loop. The filter has two meshes, each with levels of its
# own: the time mesh, the substeps the prediction takes within each
# observation interval (`.ctTimeMeshLevel()`: a level doubles the floor of
# substeps on every interval), and the node mesh, the nodes of the
# measurement update's quadrature rules (`.ctNodeMeshLevel()`: two more
# nodes a level). A model has either, both or neither. L-BFGS stages with
# no finish, each from where the last ended, judge each mesh apart: a
# stage with that mesh one level finer and the other as it is, from the
# same point, and the move from the coarser level's optimum to the finer
# one's. A mesh whose move is within its target (`substeptol`,
# `nodetol`) stays where it is; one whose move is over goes a
# level up, and the other does not go with it. The fit then finishes on
# the levels kept, from where the last stage ended, and forms its Hessian
# there once.
#
# Judged by a fit on the finer level, not at a point: a mesh adequate
# where the fit on it ended can be far from adequate where a finer mesh
# puts the optimum. On a cubic drift (review/SMOOTH-of-a-state-cost-
# 2026-12-04.md) a mesh of 3.1 substeps a row moved the gradient at its own
# optimum by 0.42 se against a fixed fine step, and a fit 16 times finer
# ended 2.6-3.2 se away: the coarse mesh damped the cubic, which where
# weaker needed fewer steps. The levels carry a floor of substeps on every
# interval because the step's error in the moments accumulates over every
# interval: with the single step, first order, 8 substeps an interval left
# 0.40 se, where the indicator's mesh left 1.25 se at 13 a row. The
# midpoint step (`_ekf_midpoint_substep!`) is second order, 0.20 se at 2
# and 0.054 at 4 (review/SUBSTEP-midpoint-step-2026-12-04.md). The
# coarser level's error is taken as twice the move to the next, read at
# the finer stage's end (`.ctJuliaSubstepMove()`). Where a level halves
# every step that carries the error the midpoint step's falls fourfold and
# twice the move overstates it by half, but at the first levels the floor
# leaves the intervals the indicator refined as they were: from level 0 to
# 1 the error fell at most 1.3-fold on three models of four, and was
# 3.7-6.9 times the move (review/SUBSTEP-levels-read-2026-12-07.md).
#
# A level whose stage met its target is not judged again. Whether the
# objective changed is `levels$changed`.
.ctFitChooseLevels <- function(state) {
  levels <- state$levels
  cores <- state$cores
  top <- c(time = .ctTimeMeshLevels(state$spec), nodes = .ctNodeMeshLevels(state$spec))
  # Dynamics the filter integrates exactly need no time mesh levels: the
  # indicator, identically zero there, refines nothing even at the finest
  # tolerance.
  if (top[["time"]] > 0L && isTRUE(.ctJuliaAutoSubsteps(.ctTimeMeshLevel(state$spec,
      0L, tol = .ctSubstepMinTol), state$point, cores = cores)$summary$refined == 0L))
    top[["time"]] <- 0L
  # The mesh was chosen for dynamics the fit has left: chosen again where
  # the fit is, before any level is judged.
  placed <- .ctFitToMesh(state, levels$at, NULL)
  levels$changed <- !is.null(placed)
  if (levels$changed) state <- .ctFitRoughRun(placed)
  repeat {
    raised <- list()
    for (mesh in names(levels$at)) {
      if (levels$met[[mesh]] || levels$at[[mesh]] >= top[[mesh]]) next
      up <- levels$at
      up[[mesh]] <- up[[mesh]] + 1L
      finer <- .ctFitToMesh(state, up, levels$at)
      # A level whose objective cannot be evaluated from here verifies
      # nothing: the mesh stays on the level it has.
      trial <- if (!is.null(finer)) tryCatch(.ctFitRoughRun(finer), error = function(e) NULL)
      if (is.null(trial)) {
        top[[mesh]] <- levels$at[[mesh]]
        next
      }
      state <- .ctFitKnown(.ctFitCharge(state, trial), trial)
      # The coarser level's error, from the move to the next: both levels'
      # gradients and the curvature on the modes the finer stage ended
      # with, so the move is the levels' and not a unit's change of maximum.
      curvature <- .ctJuliaSubstepCurvature(trial$spec, trial$point, cores,
        modes = trial$modes)
      shift <- 2 * .ctJuliaSubstepMove(state$spec, trial$spec, state$point, trial$point,
        curvature, cores, modes = trial$modes)
      levels$shift[[mesh]] <- shift
      levels$compared[[mesh]] <- TRUE
      if (is.finite(shift) && shift <= levels$target[[mesh]]) {
        levels$met[[mesh]] <- TRUE
        next
      }
      raised[[mesh]] <- trial
    }
    if (!length(raised)) break
    # The meshes over their targets go a level up; where both do, the next
    # round starts on both from where the last of their stages ended.
    before <- levels$at
    for (mesh in names(raised)) {
      levels$at[[mesh]] <- levels$at[[mesh]] + 1L
      levels$shift[[mesh]] <- levels$shift[[mesh]] / 2
    }
    last <- .ctFitKnown(.ctFitCharge(raised[[length(raised)]], state), state)
    now <- if (length(raised) == 1L) last else
      .ctFitToMesh(.ctFitAt(state, last), levels$at, before)
    if (is.null(now)) {
      levels$at <- before
      break
    }
    state <- now
    levels$changed <- TRUE
  }
  state$levels <- levels
  if (!is.null(state$spec$substeps)) {
    state$substeps$level <- levels$at[["time"]]
    state$substeps$target <- levels$target[["time"]]
    if (levels$compared[["time"]]) state$substeps$shift <- levels$shift[["time"]]
  }
  if (levels$nodes) {
    state$substeps$nodelevel <- levels$at[["nodes"]]
    state$substeps$nodetarget <- levels$target[["nodes"]]
    if (levels$compared[["nodes"]]) state$substeps$nodeshift <- levels$shift[["nodes"]]
  }
  state
}

# Random restarts, when asked for, only for a fit still not converged -- see
# R/ctBackendRestarts.R for when they run and when they deliberately do not
# (supplied inits or a set maxiter: the fit asked for). Not the prior retry
# an earlier version had, which carefulfit made redundant; this is for a
# likelihood with more than one basin, where the start decides. Each starts
# afresh, with nothing of the fit's but its objective.
.ctFitRestarts <- function(state) {
  wanted <- if (is.null(state$joint)) .ctBackendRestartsWanted(state$result,
    state$correction$certification, state$control, if (state$given) state$start,
    state$intoverstates) else 0L
  if (wanted < 1L) return(state)
  reporting <- .ctBackendReporting(state$verbose)
  if (reporting) message("Not converged; trying ", wanted,
    " random restarts. Esc or Ctrl-C stops them and keeps this fit.")
  restarts <- .ctBackendRestarts(state$spec, state$start[seq_len(state$npar)],
    state$npar, wanted, state$control, state$gradient,
    # Workers only when each restart is a very slow fit; see
    # `.ctWorkerFitSeconds`.
    cores = if (state$seconds > .ctWorkerFitSeconds) state$cores else 1L,
    current = as.numeric(state$result$maximum_loglik)[1L], report = reporting)
  state$restarts <- restarts
  if (is.null(restarts$best)) return(state)
  state$run <- NULL
  state <- .ctFitTake(state, "random restart", restarts$best)
  state$spent <- state$spent + .ctJuliaRunCounts(restarts$best)
  state$correction <- as.list(restarts$best$retry)
  .ctFitSettle(state)
  state
}

# `saem = TRUE`: SAEM's averaged point carries Monte Carlo error, and where
# the posterior itself has several maxima that error decides which one the
# finish reaches -- on the ?ctFit example with a drift random effect, three
# certified maxima 2.3 apart, quadrature agreeing at each, the default fit
# reaching the best from every seed and saem one of the three by seed
# (review/SAEM-fell-short-2026-10-05.md). So the fit also finishes from its
# own start without SAEM and keeps whichever maximum is higher on the
# corrected log posterior, by the correction's own screen. Compared there
# rather than on the Laplace objective, so that a maximum the approximation
# over-credits -- SAEM's reason to exist -- still loses. Ties keep SAEM's.
#
# The run without SAEM starts afresh, without the units' maxima the SAEM run
# ended on: those are the basin it is there to be independent of.
.ctFitSaemGuard <- function(state) {
  if (.ctJuliaSaemIterations(state$control) < 1L || is.null(state$spec$laplace) ||
      !is.null(state$joint) || !state$intoverstates) return(state)
  plain <- state
  plain$point <- state$start
  plain$modes <- plain$result <- plain$run <- plain$checkpoint <- NULL
  plain$pairs <- FALSE
  plain <- try(.ctFitRun(plain, "without SAEM", control = list(saem = FALSE),
    label = "without SAEM", settle = FALSE), silent = TRUE)
  if (inherits(plain, "try-error")) return(state)
  # At the fit's cores: between stages the ceiling is the session's default.
  value <- function(at) .ctBackendWithMaxChunks(state$cores,
    .ctLaplaceCorrectedValue(state$spec, at))
  withsaem <- value(state$point)
  without <- value(plain$point)
  chosen <- if (all(is.finite(c(withsaem[["corrected"]], without[["corrected"]]))) &&
      without[["corrected"]] > withsaem[["corrected"]] + 1e-3) "without" else "saem"
  saemrun <- state$result
  state <- .ctFitCharge(state, plain)
  state$saemguard <- list(chosen = chosen,
    logpost_saem = withsaem[["corrected"]],
    logpost_without = without[["corrected"]],
    laplace_saem = withsaem[["laplace"]], laplace_without = without[["laplace"]])
  if (identical(chosen, "without")) {
    state <- .ctFitAt(state, plain)
    state$spec <- plain$spec
    # The kept run is the plain one, but the SAEM phase that ran stays
    # recorded, beside the comparison that set it aside.
    for (nm in grep("^saem_", names(saemrun), value = TRUE))
      state$result[nm] <- list(saemrun[[nm]])
    message(sprintf(paste0("SAEM reached a maximum with log posterior %.2f; ",
      "finishing without it reached %.2f, which the fit keeps. See ",
      "fit$optim$saem_guard."), withsaem[["corrected"]], without[["corrected"]]))
  }
  .ctFitSettle(state)
  state
}

# Smoothing parameters (R/ctTIpredSmooth.R): the generalised Fellner-Schall
# fixed point on the quadratic model the curvature gives, and the fit
# re-optimised at it, until a step gains less than a tenth of a standard
# error (`.ctTIsmoothSettled()`). A pass starts where that
# quadratic model puts the optimum, or back toward the last one where the
# objective is lower there (`.ctTIsmoothStart()`), with its Hessian, so it is
# mostly a finish. Without a certification (`estonly`) the smoothing
# parameters stay where they started.
#
# Each pass changes the objective, so the stages before the parameters
# settle are not certified: each ends where its finish's walk ends. What
# curvature the next step reads there depends on what it costs (`modelled`,
# below). Where the exact Hessian is dear the first stage ends on its walk
# too (`walkfirst`), and the steps read the matrix the walk stepped on
# (`walked`, `.ctJuliaWalkedHessian()`); once the parameters settle on that
# curvature, one certified stage forms the exact Hessian, and the fixed
# point is checked on it. Certified after every pass, each formed its own:
# on a large Laplace model 11-16 hours a pass (the affect pilot,
# review/PILOT-curvature-coresets-2026-10-25.md); certified after the first
# stage alone, the pilot formed one there for starting parameters its first
# pass moved (8.2 hours, review/HANDOFF-pilot-fit-2026-11-04.md).
#
# The filter's levels are chosen once the parameters have settled
# (`.ctFitChooseLevels()`), and a fit whose parameters have not settled in
# `.ctTIsmoothMaxPasses` passes is certified where it is, with a warning.
.ctFitSmoothing <- function(state) {
  if (is.null(state$spec$penalty) || !nrow(state$spec$penalty)) return(state)
  cores <- state$cores
  passes <- 0L
  unsettled <- NULL
  # The curvature the next step reads, where it was formed (NULL for where the
  # fit is), and whether it is a certification's.
  curvature <- NULL
  formedat <- NULL
  certified <- TRUE
  if (state$certifying) {
    # The first stage's walk where it ended on one (`walkfirst`), else its
    # certification's Hessian.
    curvature <- if (state$walkfirst) .ctJuliaWalkedHessian(state$result)
    certified <- is.null(curvature)
    if (certified) curvature <- state$correction$hessian
  }
  # The first stage ended on the Krylov model's walk, so every curvature
  # before the certified stage is that model: each smoothing step then takes
  # the smooths' own columns exactly (`.ctTIsmoothExactColumns()`). Where the
  # exact Hessian is cheap the first stage formed one, and the steps go on
  # from exact ones: the Hessian a pass started on where the pass ended within
  # the distance one is kept over (`hessianreuse`), which the last passes do,
  # else one formed where it ended. The matrix a pass's walk stepped on was
  # formed where the pass started, however far that is, and a smooth's degrees
  # of freedom on it were up to 1.8 from the exact ones: the passes settled on
  # it, left again on the certified stage's and met the limit. The smooths'
  # own columns alone, in the Hessian the pass started on, are too few after a
  # long pass: the rest of it is the curvature of where the pass began, and
  # the passes crept to the limit, on a covariate's smooth with a random drift
  # as on a state's (CT-SEM scripts/smooth-refit-settles-2026-12/).
  modelled <- !certified
  # Whether the exact Hessian in hand is this loop's own, formed once the
  # parameters had settled on walked curvature (below), or the one a
  # resume brought from the certified stage of the run it resumes. Read
  # as a first stage's, that Hessian's check, where it moved a term, sent
  # the resume through a walked pass and a second exact Hessian, 8 hours
  # on the affect pilot's tied fit, where the run that formed it takes a
  # stage seeded with it.
  checked <- state$resumedsettled
  # The exact Hessian a check has moved the parameters on, where it was
  # taken and at which precisions (below).
  exact <- NULL
  # The smoothing parameters the filter's levels were last looked at.
  levelsat <- NULL
  if (is.null(curvature)) {
    message("Smoothing parameters held at their starting values: ",
      "estimating them needs the certified Hessian, which this fit does not ",
      "form (estonly, certify = FALSE or intoverstates = FALSE).")
  } else repeat {
    onmodel <- modelled && !certified && is.null(exact)
    if (onmodel) curvature <- .ctTIsmoothExactColumns(state$spec, curvature,
      state$point, cores, state$modes)
    # On a model the step only tightens (`loosen`).
    gfs <- .ctTIsmoothLambda(state$spec$penalty, curvature, state$point,
      gradient = as.numeric(state$result$gradient), loosen = !onmodel)
    state$spec$penalty$edf <- gfs$edf
    settled <- .ctTIsmoothSettled(gfs)
    # Out of passes: certified where it is, and said.
    unsettled <- if (!settled && passes >= .ctTIsmoothMaxPasses) gfs
    if (!is.null(unsettled)) settled <- TRUE
    # The filter's levels, at parameters that have settled; the passes go
    # on from there, on the new mesh's objective, and the levels are chosen
    # again where those passes left the mesh behind (`.ctFitMeshHolds()`). Once
    # the certified stage has run, what is left to move is less. A fit out of
    # passes chooses them once, where it is.
    if (settled && !checked && state$targeted && (is.null(levelsat) ||
        (is.null(unsettled) && !identical(levelsat, state$spec$penalty$lambda)))) {
      held <- !is.null(levelsat) && .ctFitMeshHolds(state, curvature)
      levelsat <- state$spec$penalty$lambda
      if (!held) {
        state$levels$met[] <- FALSE
        state <- .ctFitChooseLevels(state)
        if (state$levels$changed) {
          pass <- .ctFitSmoothPass(state, modelled)
          state <- pass$state
          curvature <- pass$curvature
          formedat <- pass$at
          certified <- FALSE
          if (!is.null(curvature)) next
        }
      }
    }
    if (settled && certified) break
    if (!settled) {
      spec <- state$spec
      spec$penalty$lambda <- gfs$lambda
      from <- .ctFitSmoothStart(state, spec, gfs$point)
      step <- from - state$point
      # The exact Hessian the settled parameters were checked on moved
      # them a little further. The penalty is quadratic, so that Hessian
      # with the new precisions (`gfs$hessian`) is the new objective's
      # exact one at the same point. It is kept (`exact`), the passes
      # below walk on it until the parameters settle again, as they did
      # before it, and the certified stage that follows is handed it at
      # the settled precisions and keeps it where the estimate ended
      # within `hessianreuse` of where it was taken. A certified stage
      # for each move of the parameters instead cost the affect pilot's
      # tied fit a flat ladder and a pullback check each time, four
      # hours, and its second check moved one term by 0.02 degrees of
      # freedom (2026-11-17, dev3).
      if (certified && checked && modelled) exact <- list(hessian = gfs$hessian,
        at = state$point, spec = spec)
      hessian <- list(hessian = gfs$hessian,
        at = if (is.null(formedat)) state$point else formedat)
      # Checkpointed as every stage is: the record carries the smoothing
      # parameters (`.ctJuliaCheckpointState()`), so a resume goes on from
      # this pass rather than from the first stage's.
      state <- .ctFitMove(state, spec, "smoothing parameters", point = from,
        near = isTRUE(-sum(step * (gfs$hessian %*% step)) <= 1), settle = TRUE)
      passes <- passes + 1L
      pass <- .ctFitSmoothPass(state, modelled, hessian,
        # A step stopped at the last parameters its model has a maximum at
        # (`held`) leaves a Hessian with almost no curvature along a term:
        # every pass is near by its standard errors, and the next steps on
        # it went nowhere.
        keep = !any(gfs$held))
      state <- pass$state
      if (!is.null(pass$curvature)) {
        curvature <- pass$curvature
        formedat <- pass$at
        certified <- FALSE
        next
      }
    }
    # Settled, or a pass that left no curvature to read: certified here, on
    # the exact Hessian in hand where there is one, at the precisions the
    # parameters settled on.
    #
    # The certified stage goes on from a stage that stopped by its own rule,
    # on that stage's objective or one a smoothing step moved a little, with
    # its curvature pairs: a resumed stage (`resumed`), whose L-BFGS gives way
    # to the finish once a window of it gains under a tenth of a standard
    # error. Held to a step's predicted gain alone, a hundredth of the
    # certification's tolerance, L-BFGS on the affect pilot's tied fit gained
    # 0.10 nats in the stage's first hour and under 0.01 in the next, two
    # minutes an iteration, with 360 iterations to go before it could hand
    # over to the finish, whose Hessian is either point's. (Where that finish
    # walks the Krylov model, as on that fit, the engine also holds the
    # stage's L-BFGS to the exact Hessian's reach: `ctsem_optimize`.)
    # Its checkpoints say which stage it is (`settled`), for a resume.
    own <- settled && !modelled && !certified && !is.null(curvature)
    state$kept <- if (own) list(hessian = curvature, at = formedat) else
      .ctFitExactAtPenalty(exact, state$spec)
    # A stage handed the last certified stage's Hessian starts beside
    # where that stage probed for an overshoot.
    state <- .ctFitRun(state, "certified", resumed = TRUE, settled = TRUE,
      probed = !own && !is.null(state$kept))
    exact <- NULL
    formedat <- NULL
    curvature <- state$correction$hessian
    certified <- TRUE
    checked <- TRUE
    if (is.null(curvature) || !is.null(unsettled)) break
  }
  if (!is.null(unsettled)) warning(.ctTIsmoothUnsettledText(
    state$spec$penalty, unsettled, passes), call. = FALSE)
  state$spec$penalty$passes <- passes
  state$spec$penalty$settled <- if (state$certifying) is.null(unsettled) else NA
  state
}

# The exact Hessian `exact` at the smoothing parameters now in force: the
# penalty is quadratic, so its diagonal moves by the change of precision.
.ctFitExactAtPenalty <- function(exact, spec) {
  if (is.null(exact)) return(NULL)
  precision <- .ctFitPenaltyChange(exact$spec, spec)
  hessian <- exact$hessian
  if (!is.null(precision)) {
    diagonal <- cbind(precision$index, precision$index)
    hessian[diagonal] <- hessian[diagonal] - precision$change
  }
  list(hessian = hessian, at = exact$at)
}

# Where a pass on `spec`, the specification at the new smoothing parameters,
# starts: `point`, where the quadratic model puts its optimum, or back toward
# where the fit is (`.ctTIsmoothStart()`), read on the units' maxima there.
.ctFitSmoothStart <- function(state, spec, point) {
  .ctJuliaHoldModes(spec, state$modes)
  .ctTIsmoothStart(state$point, point, function(x) .ctJuliaEvaluate(structure(spec,
    class = c("ctJuliaModel", "ctFitModel")), x, gradient = FALSE,
    cores = state$cores)$value)
}

# A pass from where the fit is, on the objective in force: its walk, and the
# curvature the next step reads where it ended, with where that was formed.
# Handed no Hessian, it starts on one formed where it starts, which the walk
# would form anyway and not hand back. `keep = FALSE`: the Hessian it started on
# does not serve the next step, however near the pass ended.
.ctFitSmoothPass <- function(state, modelled, hessian = NULL, keep = TRUE) {
  exact <- function(state) .ctJuliaExactHessian(state$spec, state$point, state$cores,
    state$modes)
  formed <- 0
  if (is.null(hessian) && !modelled) {
    here <- exact(state)
    hessian <- if (!is.null(here)) list(hessian = here, at = state$point)
    formed <- 1
  }
  state$kept <- hessian
  state <- .ctFitRun(state, "smoothing pass", walked = TRUE)
  if (modelled) return(list(state = state,
    curvature = .ctJuliaWalkedHessian(state$result), at = state$point))
  keep <- keep && !is.null(hessian) && !.ctBackendSaddleCurvature(hessian$hessian) &&
    isTRUE(.ctBackendHessianDistance(hessian$hessian, hessian$at, state$point) <=
      .ctBackendHessianReuse(state$control))
  state$spent[["newton_hessians"]] <- state$spent[["newton_hessians"]] + formed + !keep
  if (keep) return(list(state = state, curvature = hessian$hessian, at = hessian$at))
  list(state = state, curvature = exact(state), at = state$point)
}

# Whether the mesh in force is still the one the levels would place where the
# fit is: to within what the levels themselves are held to (`substeptol`), by
# the move in the estimates from one to the other. Chosen again after every
# move of the smoothing parameters instead, the mesh moved a smooth by about
# 0.1 effective degrees of freedom each time, and the passes met their limit.
.ctFitMeshHolds <- function(state, hessian) {
  placed <- .ctFitMeshAt(state, state$point, state$levels$at, NULL)
  if (is.null(placed)) return(TRUE)
  isTRUE(2 * .ctJuliaSubstepMove(state$spec, placed$spec, state$point, state$point,
    hessian, state$cores, modes = state$modes) <= state$levels$target[["time"]])
}

# Each kept level's error in the log likelihood: twice the next level's
# value at the estimate less its own, as the move in the estimates is twice
# the move to the next, for each mesh that stopped on a comparison. Read at
# a rough stage's end it was 2 nats on a DDM where at the estimate it was
# 0.013 (scripts/mixture-update-2026-12/21_llshift_check.R). Rewritten
# loadings are other coordinates than the next level's.
.ctFitLevelErrors <- function(state) {
  if (is.null(state$levels) || !any(state$levels$met) || state$reanchored) return(state)
  # Both levels on the modes the fit ended with, as every reader of a fit
  # holds them (R/ctJuliaFitModes.R): searched afresh, a unit that lands on
  # another maximum at one level reads as that level's error.
  value <- function(spec) {
    .ctJuliaHoldModes(spec, state$modes)
    tryCatch(as.numeric(.ctJuliaEvaluate(structure(spec,
      class = c("ctJuliaModel", "ctFitModel")), state$point, gradient = FALSE,
      cores = state$cores)$value)[1L], error = function(e) NA_real_)
  }
  here <- value(state$spec)
  for (mesh in names(which(state$levels$met))) {
    up <- state$levels$at
    up[[mesh]] <- up[[mesh]] + 1L
    finer <- .ctFitMeshAt(state, state$point, up, state$levels$at)
    shift <- if (is.null(finer)) NA_real_ else 2 * abs(value(finer$spec) - here)
    state$substeps[[if (mesh == "time") "llshift" else "nodellshift"]] <- shift
  }
  .ctFitSettle(state)
  state
}
