# One call of the optimiser: a chain of engine runs on one state.
#
# `.ctJuliaOptimise()` maximises one objective. That is usually one engine run
# (`ctsem_optimize`, `ctsem_laplace_optimize`) and sometimes several: a run goes
# on where it found other maxima of units or stopped on a jump, a certification
# sends a point that is no maximum back, an escape starts again from another
# point. What those runs share is `run`, an environment, since the
# certification's loop (`.ctBackendCorrectResult()`) calls back into it:
#
#   spec, objective   the specification, with the units' other maxima the runs
#                     found (`spec$laplace$known`), and the objective built
#                     from it
#   explicit          whether the caller brought the objective (the
#                     state-explicit route)
#   arguments         the keywords every engine run of the call takes
#   pin, gradient, cores   likewise
#   result            the last kept run's engine result
#   runs              a row for each engine run, as `fit$optim$stages` has them
#                     (`.ctFitStageRows()`): what the run was for, the row it
#                     went on from (0: none of this call's), what had changed
#                     since (`""`: nothing), the objective where it opened and
#                     ended, and what it cost
#   ranoff            the coordinates a run-off escape has moved
#
# - `.ctOptimRun()` is the one place an engine run is made, and writes its row.
# - `.ctOptimNewMaxima()` goes on from a run on the maxima of units it found.
# - `.ctOptimCorrect()` certifies where the runs ended, and resumes or escapes.
# - What the engine is told is put together once, by the four functions at the
#   foot of this file: the settings, the early phases, what the caller hands
#   over, and the callbacks.
#
# The chain of such calls a fit makes is R/ctFitStages.R's.

# How many times a run resumes with modes kept as starts (`.ctJuliaOptimise()`)
# -- a jump's, or better ones its closing search found -- before it is left.
# Whether the closing search's are worth a resume is the engine's call
# (`anchor_missed_resume`), by the bar its own rounds use.
.ctJuliaKnownRounds <- 4L

# Whether an engine optimisation ended on a jump the route named.
.ctJuliaJumped <- function(result) {
  identical(as.character(.ctJuliaOr(result$stop_reason, ""))[1L], "jump")
}

# The units a jump named, from an engine result.
.ctJuliaJumpNamed <- function(result) {
  named <- as.integer(result$jump_units)
  named[!is.na(named) & named > 0L]
}

# The known modes (`spec$laplace$known`: `units`, one per column of `values`)
# with the modes a jump's result saw for the units it named added, or NULL
# where it adds none: every column of `jump_point_values` belonging to a named
# unit (`.ctJuliaKnownAdd()`).
.ctJuliaKnownModes <- function(known, result) {
  named <- .ctJuliaJumpNamed(result)
  if (!length(named)) return(NULL)
  units <- as.integer(result$jump_point_units)
  values <- as.matrix(result$jump_point_values)
  if (length(units) != ncol(values)) return(NULL)
  take <- units %in% named
  if (!any(take)) return(NULL)
  .ctJuliaKnownAdd(known, units[take], values[, take, drop = FALSE])
}

# The known modes with column `j` of `values`, a mode of unit `units[j]`,
# added where it is not one already held, or NULL where none is added; rows
# padded with NaN to the longer of the two matrices. A column's mode is its
# entries before the first NaN (`_laplace_known_column`), and its length says
# which objective's layout it is in: the engine passes over one whose length
# is not the unit's there. A unit of 0 is the engine's "none".
.ctJuliaKnownAdd <- function(known, units, values) {
  units <- as.integer(units)
  values <- as.matrix(values)
  if (!length(units) || length(units) != ncol(values)) return(NULL)
  take <- !is.na(units) & units > 0L
  if (!any(take)) return(NULL)
  units <- units[take]
  values <- values[, take, drop = FALSE]
  old_units <- if (is.null(known)) integer() else as.integer(known$units)
  old_values <- if (is.null(known)) matrix(0, nrow(values), 0) else as.matrix(known$values)
  rows <- max(nrow(values), nrow(old_values))
  pad <- function(m) rbind(m, matrix(NaN, rows - nrow(m), ncol(m)))
  values <- pad(values)
  old_values <- pad(old_values)
  column <- function(v) v[seq_len(match(TRUE, is.nan(c(v, NaN))) - 1L)]
  held <- function(a, b) {
    a <- column(a)
    b <- column(b)
    length(a) == length(b) && isTRUE(max(abs(a - b), 0) < 1e-8)
  }
  fresh <- vapply(seq_along(units), function(j) {
    same <- which(old_units == units[j])
    !any(vapply(same, function(k) held(old_values[, k], values[, j]), logical(1)))
  }, logical(1))
  if (!any(fresh)) return(NULL)
  list(units = c(old_units, units[fresh]),
    values = cbind(old_values, values[, fresh, drop = FALSE]))
}

# Maximises the objective `model_spec` builds, or `objective`, from `start`.
# `optimcontrol` is the fit's; the other arguments are what one call changes of
# it (`maxiter`, `pin`, `walked`, `progress_label`, `progress_budget`) and what
# the call before it hands on (`.ctFitRun()`, `.ctOptimHanded()`). Returns the
# last kept run's engine result, its counts those of every run, with the
# certification's record (`retry`) and the runs' (`runrecord`).
.ctJuliaOptimise <- function(model_spec, start, optimcontrol = list(),
  gradient = "adjoint", cores = 1L, verbose = 0L, maxiter = NULL,
  callback = NULL, objective = NULL, progress_label = NULL,
  progress_budget = FALSE, pin = NULL, resumed = FALSE, inverse = NULL,
  hessian = NULL, hessian_at = NULL, walked = FALSE, checkpoint = NULL,
  probed = FALSE, pairs = FALSE, coldstart = NULL, resume = NULL,
  fallback = FALSE) {
  # Missing TI predictor values are never optimised: a fit whose sample made
  # them parameters comes here through `.ctJuliaTIMissingHeld()`.
  if (NROW(model_spec$ti_missing)) {
    stop("Internal error: missing TI predictor values reached the optimiser ",
      "as parameters. This is a bug in ctsem; please report it.", call. = FALSE)
  }
  # Where a run-off escape restarts the coordinates it does not hold: the
  # fit's start before its warm-up where the caller has one, else this stage's.
  if (length(coldstart) != length(start)) coldstart <- start
  # `pin` holds coordinates for every run of the call: `ctFitProfile()` fixes
  # one at a profile point and needs the batching, the metric and the stall
  # escapes the fit itself gets around it, not a bare call to the engine's
  # optimiser. An escape holds more of them for one run (`.ctOptimResume()`).
  run <- list2env(list(spec = model_spec, explicit = !is.null(objective),
    objective = objective, pin = pin, gradient = gradient, cores = cores,
    result = NULL, runs = NULL, ranoff = integer()), parent = emptyenv())
  # A caller may hand in the objective to maximise. `intoverstates=FALSE` does,
  # passing the joint one over `[theta; z]`; everything below is unchanged by
  # that, because `ctsem_optimize` is typed on what the two have in common.
  if (!run$explicit) run$objective <- .ctFitObjective(model_spec)
  # The objective keeps the curvature its last run ended with -- the pairs
  # where asked (`pairs`) and the local curvature (`lbfgs_local`) -- and the
  # runs of this call go on from it: a resume on new modes, or on a jump.
  # A call that is no stage of a fit already under way (`pairs`) starts
  # without what an earlier fit left on an objective R had cached.
  if (!isTRUE(pairs)) .ctJuliaCall("ContinuousTimeSEM.ctsem_lbfgs_forget!",
    run$objective)
  # A run the engine anchors (`_ctsem_anchor_start!`) clears its anchors at
  # its end; one an interrupt ends leaves them on the objective R caches.
  on.exit(try(.ctJuliaCall("ContinuousTimeSEM.ctsem_laplace_clear_anchors!",
    run$objective, .defer = TRUE), silent = TRUE), add = TRUE)

  settings <- .ctOptimSettings(model_spec, start, optimcontrol, maxiter, verbose,
    progress_label, progress_budget, run$explicit)
  # Only on a stage that starts away from the optimum: not a stage resumed
  # after certification (`resumed`), the prior warm-up's fixed budget, or a
  # profile point, which all start near one.
  early <- if (!resumed && !isTRUE(progress_budget) && is.null(pin))
    .ctOptimEarlyPhases(model_spec, length(as.numeric(start)), optimcontrol,
      run$explicit)
  calls <- .ctOptimCallbacks(model_spec, callback, checkpoint, hessian, hessian_at)
  run$arguments <- c(settings$first, .ctOptimModes(.ctJuliaOr(checkpoint$resume,
    resume)), calls$arguments, settings$curvature, early)
  handed <- .ctOptimHanded(settings$first$overshoot_probe, inverse, hessian,
    hessian_at, resumed, walked, pairs, probed)
  run$arguments[names(handed)] <- handed

  # `fallback`: the start is ctsem's own, so where the engine refuses it the run
  # starts from it with its state dependent terms and random effect sds changed
  # (`.ctStartFallback()`), which the result carries as `start_fallback`. Any
  # other error stops as it was.
  changed <- NULL
  run$result <- if (!isTRUE(fallback)) .ctOptimRun(run, "first", start) else
    tryCatch(.ctOptimRun(run, "first", start), error = function(e) {
      changed <<- .ctStartFallback(model_spec, start, gradient, cores,
        run$objective, warmed = !identical(coldstart, start))
      if (is.null(changed)) stop(e)
      NULL
    })
  if (!is.null(changed)) {
    if (identical(coldstart, start)) coldstart <- changed
    start <- changed
    run$result <- .ctOptimRun(run, "first", start)
  }
  # The two early phases belong to the first run, which is the one that starts
  # away from the optimum. A later one starts beside it, so neither runs again
  # there -- and SAEM's record is the first run's, kept for the result
  # whichever run the call keeps.
  run$arguments[names(early)] <- NULL
  saem <- lapply(stats::setNames(nm = c("saem_iterations", "saem_settled",
    "saem_trend", "saem_chains", "saem_acceptance", "saem_trace")),
    function(nm) run$result[[nm]])
  # A run that reached its cap with the estimate still moving: the point the
  # optimiser continued from is short of where SAEM was going.
  if (isTRUE(saem$saem_iterations > 0) && !isTRUE(saem$saem_settled)) {
    message("SAEM had not settled after ", saem$saem_iterations,
      " iterations; a larger optimcontrol$saem may help.")
  }

  .ctOptimNewMaxima(run)
  .ctOptimCorrect(run, optimcontrol, verbose = verbose, coldstart = coldstart,
    certify = isTRUE(settings$first$certify) && !isTRUE(walked))

  result <- run$result
  for (nm in names(saem)) result[nm] <- list(saem[[nm]])
  # The modes kept at jumps, for the fit's specification: every objective
  # built from it afterwards (certification, curvature, uncertainty, a stored
  # fit in a later session) is then the one this run optimised.
  result$laplace_known <- run$spec$laplace$known
  result$start_fallback <- changed
  result$runrecord <- .ctOptimRecord(run)
  if (!is.null(calls$failure())) {
    warning("The progress callback failed and was disabled after the first ",
      "error; the fit itself is unaffected. The error was: ", calls$failure(),
      call. = FALSE)
  }
  result
}

# One engine run of a call, from the point `from`, and its row in `run$runs`.
# `after` is the row of the run it goes on from, 0 for the call's first, and
# `change` what is different since: the point (an escape's), the objective by
# the units' maxima now known, or nothing. What a run takes of its own:
#
# `pin` holds coordinates still while the rest of the model re-optimises
# around them -- `list(index = , value = )`, or NULL for an ordinary run.
# See `ctsem_pin` in the engine for why that is not the same as resuming from
# a displaced point, and `.ctBackendStallEscape()` for what uses it.
# `modes`: further starts for its opening search, in place of the call's: the
# modes the run it resumes ended with.
# `endgame`: the curvature a certification's verdict was reached on.
# `finish = FALSE`: a run that only settles the rest of the model around held
# coordinates (a run-off escape's) forms no Hessian and probes for no
# overshoot: the run that frees them does both where it ends.
.ctOptimRun <- function(run, purpose, from, after = 0L, change = "",
  pin = run$pin, resumed = FALSE, endgame = NULL, finish = TRUE, modes = NULL) {
  began <- proc.time()[["elapsed"]]
  args <- run$arguments
  modes <- .ctOptimModes(modes)
  args[names(modes)] <- modes
  if (!finish) {
    args$newton <- FALSE
    args$overshoot_probe <- "off"
  }
  # A later run is on the full data -- it starts where the full objective
  # already brought the fit, so a first batch of a few units only walks it away
  # again (on the SNSF pilot, 493 units, every resume began at the 20-unit
  # batch, its log posterior back at -271148 from -386462) -- with its stall
  # watch left to stop it on progress alone once it stops gaining; and on the
  # curvature the verdict was reached on, where there is one: its covariance as
  # L-BFGS's first metric and the Hessian for the finish to walk on where
  # Hessians are dear. Every other rule is the first run's.
  if (resumed) {
    args$batch <- FALSE
    args$stall_alone <- TRUE
  }
  if (!is.null(endgame)) {
    # The verdict's stage probed for an overshoot where it ended, which is
    # where this one starts (`.ctBackendCorrectResult()`).
    handed <- .ctOptimHanded(args$overshoot_probe, .ctBackendResumeInverse(endgame),
      if (is.matrix(endgame$hessian) && length(endgame$evaluated_at)) endgame$hessian,
      endgame$evaluated_at, probed = isTRUE(endgame$cleared))
    args[names(handed)] <- handed
  }
  held <- !is.null(pin) && length(pin$index)
  module <- .ctJuliaModule(run$spec$project)
  target <- run$objective
  if (held) {
    target <- module$ctsem_pin(target, .ctJuliaVector(as.integer(pin$index)),
      .ctJuliaNumericVector(as.numeric(pin$value)))
  }
  # `cores` is the ceiling the subject loop runs at, and the fit records it.
  # Restored afterwards so the session does not carry this fit's ceiling into
  # the next thing that runs.
  out <- .ctBackendWithMaxChunks(run$cores, {
    # A pinned objective is a wrapper and not a `CTSEMLaplaceObjective`, so
    # it goes through the generic entry point. Nothing is lost by that:
    # `ctsem_laplace_optimize` only picks the gradient method before handing
    # over, and the wrapper forwards every route-specific method -- including
    # the trial predicate that refuses a point whose inner Newton did not
    # converge.
    if (!is.null(run$spec$laplace) && !held) {
      # `gradient` selects how the *process* likelihood's gradient is taken
      # and does not apply here: the Laplace objective's gradient is a forward
      # sweep over that reverse pass regardless.
      .ctJuliaGet(do.call(module$ctsem_laplace_optimize,
        c(list(target, .ctJuliaNumericVector(from)), args)))
    } else {
      .ctJuliaGet(do.call(module$ctsem_optimize,
        c(list(target, .ctJuliaNumericVector(from)), args,
          list(gradient_method = run$gradient))))
    }
  })
  # The pinned entries are restored rather than trusted. They cannot move in
  # exact arithmetic -- their gradient is zero and so is their contribution
  # to every secant pair -- but that is a different claim from having
  # verified they did not, and everything downstream reads `minimizer` as the
  # point the objective was evaluated at.
  if (held) {
    values <- as.numeric(out$minimizer)
    keep <- as.integer(pin$index)
    inside <- keep >= 1L & keep <= length(values)
    values[keep[inside]] <- as.numeric(pin$value)[inside]
    out$minimizer <- values
  }
  counts <- .ctJuliaRunCounts(out)
  run$runs <- rbind(run$runs, data.frame(run = purpose,
    from = after, change = change,
    opened = .ctJuliaOr(.ctBackendTrace(out$trace)$objective[1L], NA_real_),
    ended = as.numeric(out$maximum_loglik)[1L],
    iterations = as.integer(counts[["iterations"]]),
    gradients = as.integer(counts[["g_calls"]]),
    hessians = as.integer(counts[["newton_hessians"]]),
    began = began, stringsAsFactors = FALSE))
  out$runrow <- nrow(run$runs)
  out
}

# The call's rows as it returns them, each run's seconds to the start of the
# next, so that what was done where a run ended (its certification) is counted
# with it. `kept`: the run the call ended on.
.ctOptimRecord <- function(run) {
  rows <- run$runs
  rows$seconds <- diff(c(rows$began, proc.time()[["elapsed"]]))
  rows$began <- NULL
  rows$kept <- seq_len(nrow(rows)) == run$result[["runrow"]]
  rows
}

# Modes a run puts in the objective (`spec$laplace$known`, the inner solve's
# further starts: `_laplace_known_modes` in the engine), so every objective
# built for the fit afterwards reaches them. The engine takes most of them
# within the run and carries on (`found_mode_*`; `ctsem_optimize`): a
# jump's, and a search's where L-BFGS stopped and where the finish ended.
# The run is resumed from where it ended here only on what it could not
# take itself:
# - where it still ended on a jump (`stop_reason == "jump"`: a unit's term
#   moved with where its inner solve stopped, at no optimum of anything
#   continuous), the modes the watch saw, where they are new. Where the
#   solve reached a unit's better mode only at isolated points, that mode
#   kept as a start makes its term continuous there: on the affect pilot
#   (v3_sub40ns, step 11 of its finish) the objective then moved as its
#   gradient said, where every step had lost a person's 3.85 nats
#   (`scripts/pilot-curvature-2026-10/known_modes.R`);
# - from the engine's closing search, after the probe
#   (`_ctsem_anchor_finish!`): modes the anchored run reached that a search
#   from the origin misses, kept; and maxima it found that the run missed,
#   which resume the run where the engine says they move the objective
#   enough (`anchor_missed_resume`, its `_CTSEM_MODE_RESUME_TOL`).
# Up to `.ctJuliaKnownRounds` resumes, a unit named again included: its
# maxima are combined (`_laplace_mode_sum`), each fading out before the
# solve can lose it, and the modes a repeated jump saw are further starts
# like any other.
.ctOptimNewMaxima <- function(run) {
  if (run$explicit || is.null(run$spec$laplace)) return(invisible(run))
  rounds <- 0L
  repeat {
    result <- run$result
    known <- run$spec$laplace$known
    found <- .ctJuliaKnownAdd(known, result[["found_mode_units"]],
      result[["found_mode_values"]])
    if (!is.null(found)) known <- found
    jumpknown <- .ctJuliaKnownModes(known, result)
    if (!is.null(jumpknown)) known <- jumpknown
    kept <- .ctJuliaKnownAdd(known, result$anchor_kept_units,
      result$anchor_kept_values)
    if (!is.null(kept)) known <- kept
    missed <- .ctJuliaKnownAdd(known, result$anchor_missed_units,
      result$anchor_missed_values)
    if (!is.null(missed)) known <- missed
    gain <- as.numeric(.ctJuliaOr(result$anchor_missed_gain, 0))[1L]
    resume <- !is.null(jumpknown) ||
      (!is.null(missed) && isTRUE(result$anchor_missed_resume))
    if (!identical(known, run$spec$laplace$known)) {
      run$spec$laplace$known <- known
      ran <- run$objective
      run$objective <- .ctFitObjective(run$spec)
      # The curvature the run left on the objective it ran on goes to the
      # one built with its modes, which a resume here and the fit's next
      # stage start from.
      .ctJuliaCall("ContinuousTimeSEM.ctsem_curvature_move!", run$objective, ran)
    }
    if (!resume || rounds >= .ctJuliaKnownRounds) break
    if (!is.null(jumpknown)) {
      named <- .ctJuliaJumpNamed(result)
      message(sprintf(paste0("Laplace: the objective jumped at %s %s (its term ",
        "changed by more than its curvature explains); its modes there are kept as ",
        "starts and the fit goes on."), if (length(named) == 1L) "unit" else "units",
        paste(named, collapse = ", ")))
    } else {
      n <- length(unique(as.integer(result$anchor_missed_units)))
      message(sprintf(paste0("Laplace: a search at the end found other maxima for ",
        "%d %s, moving the objective by %+.3g; they are kept as starts and the ",
        "fit goes on."), n, if (n == 1L) "unit" else "units", gain))
    }
    rounds <- rounds + 1L
    run$result <- .ctJuliaAddRunCounts(.ctOptimRun(run,
      if (is.null(jumpknown)) "other maxima" else "jump",
      as.numeric(result$minimizer), after = result$runrow, change = "units' maxima",
      resumed = TRUE, modes = .ctJuliaResultModes(result)), result)
  }
  # A run still ended on a jump stops there, at no maximum of anything
  # continuous, so it is not certified; the fit warns and leaves integrating
  # the named units to the user (`intoverpop = 'quadrature'`, which flags
  # them through `fit$laplace$jump` and starts from the modes the watch saw,
  # kept as the specification's known modes: `.ctLaplaceContinue()`), as it
  # leaves a flagged check. `jumprecord`, since `$jump` on an engine result would
  # match its `jump_units`.
  result <- run$result
  if (.ctJuliaJumped(result)) {
    named <- .ctJuliaJumpNamed(result)
    run$result$jumprecord <- list(units = named,
      iterations = as.integer(.ctJuliaOr(result$iterations, NA_integer_))[1L])
    message(sprintf(paste0("Laplace: the objective jumped at %s %s (its term changed ",
      "by more than its curvature explains) after %d %s with modes kept; the fit ",
      "stops there."), if (length(named) == 1L) "unit" else "units",
      paste(named, collapse = ", "), rounds, if (rounds == 1L) "resume" else "resumes"))
  }
  invisible(run)
}

# A fit that stopped short is tried again under one budget
# (`.ctBackendCorrectResult()`, `optimcontrol$stallretries`): from the
# better point its probe measured, or from where it stopped when the
# certification finds it short, each stage kept only if it came out ahead.
# The certification's record rides on the result (`retry`) for the fit to
# read. A profile point and the warm-up do not certify (`certify = FALSE`),
# and the state-explicit route is never escaped from: its joint mode is
# degenerate, so a pullback can nearly always find something
# (`.ctBackendStallEscape()`).
#
# Pin, re-optimise, then release (`optimcontrol$escapepin`): hold the
# coordinates an escape moved at their displaced values while the rest of
# the model accommodates them, and only then let go. Off by default,
# because it was measured and it is worse. From a drift raw of 8 inside its
# own flat transform: -2950.5929 pinned against -2939.0339 free, both
# converged. The point an escape resumes from is already a *measured*
# improvement -- the pullback probe found it by evaluating there -- so the
# free resume starts somewhere good and gets the rest of the way on its
# own. Pinning adds a constraint that is not needed, and the rest of the
# model settles into a configuration adapted to the held value that
# releasing does not undo. Kept reachable so the measurement can be
# repeated, and because the same primitive under `ctProfile()` is what a
# profile point is -- see `ctsem_pin` in the engine. Nor is an escape
# damped: holding the freed coordinate back with the metric was measured
# and it breaks the escape (-3721.05 against -2950.59 on one fit), since
# after zeroing it the refit needs that coordinate to *travel*.
.ctOptimCorrect <- function(run, optimcontrol, verbose, coldstart, certify) {
  # Not for a run that ended on a jump: its point is on no continuous
  # objective, so a certification there has nothing to judge, and a resume
  # from it meets the same jump.
  # Nor is a stage asked for no iterations resumed from anywhere (no
  # `optimise`): it is asked for its start, laid out and judged as a fit's
  # point is (`.ctPowerTruthFit()`'s fit of the generating values). Its probe
  # can still measure a better point, and a resume from there, of no iterations
  # too, was kept wherever that point was higher: another point and its value,
  # returned as the start's. Where the call certifies, the start is certified.
  if (!is.null(run$result[["jumprecord"]])) {
    run$result$stall_escapes <- 0L
    return(invisible(run))
  }
  retried <- .ctBackendCorrectResult(run$result, run$spec,
    npar = length(coldstart),
    tolerance = .ctBackendConvergeTol(optimcontrol),
    maxtries = .ctJuliaOr(optimcontrol$stallretries, 2L), gradient = run$gradient,
    optimise = if (!identical(run$arguments$maxiter, 0L))
      function(from, endgame = NULL) .ctOptimResume(run, from, endgame,
        hold = isTRUE(optimcontrol$escapepin)),
    escape = function(r, runoffonly = FALSE) {
      point <- .ctBackendStallEscape(r, optimcontrol, run$spec, verbose,
        escapes = !run$explicit, tried = run$ranoff, runoffonly = runoffonly,
        gradient = run$gradient, cores = run$cores, restart = coldstart)
      if (identical(attr(point, "kind"), "runoff")) {
        run$ranoff <- c(run$ranoff, as.integer(attr(point, "coordinates")))
        if (isTRUE(attr(point, "unusable"))) return(NULL)
      }
      point
    },
    certify = certify && is.null(.ctJuliaWalkedHessian(run$result)),
    verbose = verbose, cores = run$cores)
  result <- retried$result
  result$stall_escapes <- retried$escapes
  # The work of every stage the loop did not keep, added to the kept stage's
  # counts after it (`.ctJuliaAddRunCounts()`), and the certification's
  # record for the fit.
  result <- .ctJuliaAddRunCounts(result, retried$totals - .ctJuliaRunCounts(result))
  result$retry <- retried[setdiff(names(retried), c("result", "escapes", "totals"))]
  result$retry$totals <- .ctJuliaRunCounts(result)
  run$result <- result
  invisible(run)
}

# The run `.ctBackendCorrectResult()` asks for: from where the last one stopped,
# on the curvature its certification formed (`endgame`), or from an escape's
# point, which names the coordinates it moved. The point carries the last run's
# row and the units' maxima it ended with. `hold`: `optimcontrol$escapepin`.
.ctOptimResume <- function(run, from, endgame, hold) {
  after <- attr(from, "runrow")
  coordinates <- attr(from, "coordinates")
  # A run-off escape always pins (`.ctBackendStallEscape()`): its point is
  # on the other side of the coordinate's range, not a measured improvement,
  # and the rest of the model has to move first.
  runoff <- identical(attr(from, "kind"), "runoff")
  purpose <- if (runoff) "run-off escape" else
    if (is.null(endgame)) "escape" else "resumed"
  modes <- attr(from, "modes")
  from <- as.numeric(from)
  change <- if (identical(purpose, "resumed")) "" else "point"
  held <- NULL
  if ((hold || runoff) && length(coordinates)) {
    inside <- coordinates >= 1L & coordinates <= length(from)
    coordinates <- coordinates[inside]
    # Merged with the call's pin rather than replacing it: a profile point's
    # fixed coordinate must stay fixed through an escape too.
    pin <- list(index = c(if (length(run$pin$index)) as.integer(run$pin$index), coordinates),
      value = c(if (length(run$pin$index)) as.numeric(run$pin$value), from[coordinates]))
    held <- .ctOptimRun(run, paste0(purpose, ", held"), from, after, change,
      pin = pin, resumed = TRUE, finish = !runoff, modes = modes)
    from <- as.numeric(held$minimizer)
    after <- held$runrow
    change <- ""
    modes <- .ctJuliaResultModes(held)
  }
  result <- .ctOptimRun(run, purpose, from, after, change, resumed = TRUE,
    endgame = endgame, modes = modes)
  if (is.null(held)) result else .ctJuliaAddRunCounts(result, held)
}

# What the settings say to the engine: `first`, and `curvature`, L-BFGS's own.
# Two lists because a keyword's place in the call is part of the call's type:
# with them in the order the package image recorded
# (tools/generate-precompile-shapes.R) a session's first fit does not compile
# the optimiser's entry again. Hence too that a keyword is sent only where
# there is something to send.
#
# `explicit`: the state-explicit route, whose degenerate joint mode several
# rules below are off for. It is asked of whether the caller brought its own
# objective, before the default one is filled in: asked after, it read FALSE on
# every route, both stopping rules were off for every fit in the package, and a
# laplace fit started inside a flat transform ran 885 iterations, the last 300
# with a predicted gain of 1e-8, and stopped 387 nats short.
.ctOptimSettings <- function(model_spec, start, optimcontrol, maxiter, verbose,
  progress_label, progress_budget, explicit) {
  # The shared optimcontrol vocabulary (see the table at the top of R/ctFit.R).
  # `tol` is the objective criterion on both backends -- mize's `abs_tol` there,
  # the engine's `f_tol` here -- and `g_tol` is the gradient norm on both. The
  # defaults are this backend's own and are the mirror image of stan's: stop on
  # the gradient, with the objective criterion off unless asked for.
  # `maxiter` as an argument is the caller overriding the cap for one stage (the
  # prior warm-up does), and beats the user's setting for that stage only.
  # Whether anything is reported at all, decided before the list below because
  # two of its elements need the same answer: `progress` runs the engine's
  # reporter and `progress_sink` says where its line goes. See the note on
  # `progress` at the foot of the list for why it is not simply `verbose`.
  reporting <- isTRUE(.ctJuliaOr(optimcontrol$progress, .ctBackendReporting(verbose)))
  settings <- list(
    # Not scaled with the parameters. A first stage that is slow but not
    # stuck has no other end -- the stall watch only cools down there -- and
    # ten iterations a parameter let a 697-parameter Laplace fit creep on at
    # 2e-5 log likelihood an iteration for days rather than hours (affint,
    # 2026-10-17). A fit this stops short is resumed by the certification,
    # whose stage does stop on progress alone (`CTSEMStallWatch`).
    maxiter = as.integer(.ctJuliaOr(maxiter, .ctJuliaOr(optimcontrol$maxiter, 1000L))),
    g_tol = .ctJuliaOr(optimcontrol$g_tol, 1e-8),
    f_tol = .ctJuliaOr(optimcontrol$tol, 0),
    x_tol = .ctJuliaOr(optimcontrol$x_tol, 0),
    # The cheap stopping rule, in objective units: stop once a step is
    # predicted to gain less than this. The same tolerance the certification
    # uses, and zero whenever nothing will certify -- see
    # `.ctBackendInnerGapTol()`, which is where that reasoning lives.
    # `objective` is supplied only by the state-explicit route, which is
    # what `intoverstates = FALSE` means here -- that name is not in this
    # function's scope, and `explicit` above is how it is asked.
    gap_tol = .ctBackendInnerGapTol(optimcontrol, !explicit),
    # The same bar the certification will use, so the optimiser's own verdict
    # and the curvature's are the same question asked with different metrics
    # rather than two different questions. `gap_tol` above is the stopping rule
    # and aims inside it, at a hundredth.
    converge_tol = .ctBackendConvergeTol(optimcontrol),
    # Which directions the post-fit overshoot probe pulls back, or "off" to
    # skip it. See `.ctBackendOvershootProbe()` for what the settings mean and
    # `_ctsem_overshot` in the engine for what the probe costs.
    overshoot_probe = .ctBackendOvershootProbe(optimcontrol),
    # Stop a run that has stopped converging, rather than letting it grind to
    # the iteration cap. See `.ctBackendStallWindow()` and `_ctsem_stalled`.
    #
    # Off on the state-explicit route, where `objective` is the joint target.
    # Every premise the check rests on fails there: that mode is degenerate --
    # the innovations re-optimise to absorb almost any parameter change -- so
    # the objective is nearly flat everywhere, which makes the progress half
    # meaningless, and a pullback can nearly always find something, which makes
    # the third condition meaningless too. `.ctBackendInnerGapTol()` excludes
    # the same route for the same reason, and `test-julia-intoverstates.R`
    # measured what including it costs: the joint fit stopped somewhere else
    # and its curvature came back indefinite in a substantial direction.
    stall_window = if (explicit) 0L
      else .ctBackendStallWindow(optimcontrol),
    # The hysteresis: a fit that stalls with nothing flat is slow rather than
    # stuck, so it is left alone for a while before it is asked again.
    stall_cooldown = as.integer(.ctJuliaOr(optimcontrol$stallcooldown, 30L)),
    # How much of its live responsiveness a transform has to have lost before
    # it counts as the reason a fit stopped. Relative, because an absolute
    # derivative floor means a different thing for every transform.
    stall_ratio = as.numeric(.ctJuliaOr(optimcontrol$stallratio, 1e-3)),
    # Progressive batching, only where asked for (`optimcontrol$batch =
    # TRUE`): start on a subset of the subjects and grow it as the optimiser
    # needs more data. Off by default since 2026-12-04. The main stage starts
    # where the prior warm-up, run on the full data, ended, so on every bench
    # problem the batch was the whole data within two iterations; it saved at
    # most 5% of a fit and cost up to a third
    # (CT-SEM/review/bench/2026-12-batching.md). Asked for, it decides for
    # itself whether it applies -- a route without a subset, a sampled TI
    # predictor, too few subjects -- and is plain L-BFGS otherwise. Never on
    # the state-explicit route, whose target is not a sum over subjects and
    # whose joint mode is not an estimate.
    batch = !explicit && isTRUE(optimcontrol$batch),
    # The endgame: Newton steps, the final Hessian, an escape from a saddle
    # and the flat-direction probe, all in the engine (`_ctsem_newton_finish`
    # in optimiser.jl).
    newton = !explicit && !identical(optimcontrol$newton, FALSE),
    # `newton` may also name what the finish's steps are taken against --
    # 'exact', 'chord', 'subset' or 'krylov'; otherwise the route's own: the
    # chord, one Hessian walked with SR1 updates and refreshed when its walk
    # stops paying, or on the Laplace route where that Hessian is dear the
    # Krylov model, the scores' curvature corrected by Hessian-vector products.
    # See `_ctsem_newton_finish`.
    newton_curvature = if (is.character(optimcontrol$newton))
      as.character(optimcontrol$newton)[1L] else "auto",
    # Whether a certification will read what the endgame returns. It adds the
    # flat-direction probe, and on the Laplace route, whose Hessian costs `2
    # npar` gradients, it is what the endgame runs for at all: the finish's
    # Hessian is then the certification's, not an extra one. Not on a budget
    # stage (the prior warm-up, whose verdict nobody reads), nor where nothing
    # certifies -- `estonly`, `certify = FALSE`, the state-explicit route.
    #
    # A certificate without the Hessian for the doors that need no standard
    # errors (conjugate gradients on Hessian-vector products, plan P8) was
    # considered and not built, because those doors form no Hessian to save:
    # profile points pass `certify = FALSE`, which zeroes `gap_tol` and with it
    # the finish, and ctLOO's folds set a gap rule of their own, start L-BFGS
    # from the fit's covariance and leave the finish off (`.ctBackendLOOFold()`);
    # `estonly` forms none on the Laplace route and on
    # the augmented only the finish's exact ones, which its Newton steps need
    # (optimiser bench at juliaFit 908b068d, dev1: no Hessian in any Laplace
    # estonly cell). Restarts form one each, as the finish's metric; they are
    # opt-in and run only for a fit that did not certify.
    certify = !explicit && !isTRUE(optimcontrol$estonly) &&
      !identical(optimcontrol$certify, FALSE) && !isTRUE(progress_budget),
    # The endgame's two rules, passed from here so one number serves the
    # engine and R: how far a Hessian may have been taken from the estimate and
    # still be its curvature (`.ctBackendHessianReuse()`), and the relative
    # curvature below which a direction is flat (`.ctFlatDirectionRtol()`).
    newton_reuse = .ctBackendHessianReuse(optimcontrol),
    flat_rtol = .ctFlatDirectionRtol(),
    # The transform metric (`.ctJuliaParameterScale()`, `_ctsem_metric` in the
    # engine), off unless asked for: L-BFGS's initial inverse Hessian is learnt
    # per coordinate from the curvature pairs (`lbfgs_diagonal`), and the
    # first step is short, which together do what the metric was added for
    # (2026-09-12, when L-BFGS had one scalar scale): a count model with
    # `meanscale = 10` reached its optimum 10/10 on both routes without it.
    # On the default, a `10 * param` intercept's metric made it the slow
    # coordinate early on, so variances, correlations and drift adapted to
    # intercepts still far from the data and settled in a worse basin: on the
    # ctsem book's measurement models the RI-CLPM's Laplace route ended 660
    # -2LL short from every start and the FE-DPM reached its maximum from 1
    # start in 6; without the metric 3/3 and 6/6, and the trends chapter's RC
    # linear model its best maximum 3/3 where the metric's fits stopped 9-14
    # short. Without it they need no data-based start either.
    precondition = if (!isTRUE(optimcontrol$precondition)) NULL else
      .ctJuliaVector(.ctJuliaParameterScale(model_spec,
        at = as.numeric(start), npar = length(as.numeric(start)))),
    # The line search's first step, in the metric's own norm (see
    # `_ctsem_lbfgs` in optimiser.jl). Guards against a first step landing deep
    # inside a flat transform before any curvature has been learned -- a full
    # unit step from a cold start is what walks a saturating coordinate straight
    # to its plateau. One of the seven constants that move where a fit ends
    # (`review/OPTIM-consolidation-plan-2026-09-25.md` Appendix B), measured on
    # flat-transform starts and recorded in
    # `review/LAPLACE-optimise-heuristics-survey-2026-09-25.md` section 3. On
    # the bench's 70 default cells, categorical and nested among them, 0.03, 0.3
    # and 1 each moved fits between basins both ways and none was better across
    # them; a unit step lost 6.8 nats on both AnomAuth fits
    # (`review/bench/2026-10-31-defaults-jf-f979c331.md`).
    initial_alpha = if (is.null(optimcontrol$initial_alpha)) .1 else
      as.numeric(optimcontrol$initial_alpha)[1L],
    verbose = verbose > 0L,
    # Overwrite one line in place when someone is watching, and print
    # occasional separate lines when the output is going to a file or a knitr
    # chunk, where a carriage return is not a cursor movement. `verbose = 2`
    # keeps the history too, because at that point the point is the history.
    progress_overwrite = .ctProgressOverwrite(verbose),
    # Delivered as an R message rather than printed by the engine; see
    # `.ctProgressSink()`. Only when something is being reported at all -- a
    # silent fit should not pay a bridge callback per iteration.
    progress_sink = if (reporting) .ctProgressSink(
      .ctProgressOverwrite(verbose)) else NULL,
    # Names the stage on the progress line, defaulting to the engine's own
    # "optimise" when unset. `carefulfit` runs an optimisation before the fit's
    # and both carried that same label, so the counter ran up to the warm-up's
    # cap and then restarted from one -- which reads as a run that finished and
    # began again. The callback had the same fault, fixed separately; this is
    # its printed twin.
    progress_label = if (is.null(progress_label)) "optimise" else
      as.character(progress_label)[1L],
    # Whether `maxiter` is the plan or a safety limit, which decides whether
    # the counter carries a denominator at all. The warm-up's cap of 10 is
    # always reached, so "7/10" is honest there; the fit's cap of 1000 is not a
    # target and showing "297/1000" invited reading a completion fraction that
    # meant nothing. See `_progress_optimise` in progress.jl. A cap of zero is
    # the plan too -- a call that asks for the start and warm-up alone -- and
    # was reported as ITERATION CAP REACHED.
    progress_budget = isTRUE(progress_budget) ||
      identical(as.integer(.ctJuliaOr(maxiter, optimcontrol$maxiter)), 0L),
    # `verbose = 2` asks for the history, and the engine's non-overwriting
    # cadence is 5s against 0.4s for the overwriting one -- so raising the
    # level printed *fewer* progress lines than leaving it alone, and on any
    # fit shorter than five seconds it printed none at all. Asking for more
    # detail must not give less of it.
    # Keyed on the level, not on `!.ctProgressOverwrite()`: that is also FALSE
    # for a `verbose = 1` run whose output goes to a log file, where the slow
    # cadence is right and hundreds of lines are not.
    progress_every = if (is.numeric(verbose) && length(verbose) == 1L &&
      !is.na(verbose) && verbose >= 2) 0.4 else 0,
    # On when someone is watching, which is not the same question as how
    # verbose to be. A default fit used to print two lines and then nothing at
    # all however long it ran, because progress was tied to `verbose` and
    # `verbose` defaults to 0 -- so the reporting existed and almost nobody
    # saw it. Keyed on the same console detection the overwriting uses, so a
    # script or a knitr chunk still gets nothing, and overridable with
    # `optimcontrol$progress`.
    progress = reporting)
  first <- settings
  settings <- list()
  # Exposed because it is the one optimiser knob that measurably changed both
  # speed and whether the gradient criterion was met; the engine's default is
  # documented at `_CTSEM_LBFGS_MEMORY`.
  if (!is.null(optimcontrol$lbfgs_memory)) {
    settings$lbfgs_memory <- as.integer(optimcontrol$lbfgs_memory)[1L]
  }
  # A second model of the curvature beside L-BFGS's, from the per-unit score
  # outer products (`CTSEMStructured`); on unless asked not to. Off, the
  # bench's 70 default cells ended the same but one, 8.2 nats lower.
  if (!isFALSE(optimcontrol$lbfgs_scores)) settings$lbfgs_scores <- TRUE
  # L-BFGS's initial curvature exact where parameters are read by few units
  # (`CTSEMLocalCurvature`); on unless asked not to. It never builds on the
  # bench's cells, whose runs are short and parameters widely read; the case
  # for it is the affect pilot's (CLAUDE.md).
  if (!isFALSE(optimcontrol$lbfgs_local)) settings$lbfgs_local <- TRUE
  # L-BFGS's initial inverse Hessian per coordinate, and a non-monotone line
  # search (see `_ctsem_lbfgs` in optimiser.jl).
  if (!is.null(optimcontrol$lbfgs_diagonal)) {
    settings$lbfgs_diagonal <- isTRUE(optimcontrol$lbfgs_diagonal)
  }
  if (!is.null(optimcontrol$lbfgs_nonmonotone)) {
    settings$lbfgs_nonmonotone <- as.numeric(optimcontrol$lbfgs_nonmonotone)[1L]
  }
  # Grippo-Lampariello-Lucidi acceptance over the last `lbfgs_gll` values.
  if (!is.null(optimcontrol$lbfgs_gll)) {
    settings$lbfgs_gll <- as.integer(optimcontrol$lbfgs_gll)[1L]
  }
  # How far each coordinate's move may grow per step on a run that starts with
  # no curvature (`_ctsem_lbfgs`'s `growth`; the engine's default, 2, when
  # unset, so that a default call keeps the shape the package image
  # recorded). 0 removes the limit.
  if (!is.null(optimcontrol$lbfgs_growth)) {
    growth <- as.numeric(optimcontrol$lbfgs_growth)[1L]
    if (!is.finite(growth) || growth < 0)
      stop("optimcontrol$lbfgs_growth must be 0 or a positive number.", call. = FALSE)
    settings$lbfgs_growth <- growth
  }
  # `coreset`: stretches of the L-BFGS stage on a weighted few of the units,
  # each checked by a full gradient (`_ctsem_coreset_plan` in the engine),
  # where `.ctJuliaCoresetOn()` says. Sent only when on, so
  # that a small fit's call keeps the shape the package image recorded.
  if (.ctJuliaCoresetOn(optimcontrol, model_spec)) settings$coreset <- TRUE
  list(first = first, curvature = settings)
}

# The phases before L-BFGS, for a run that starts away from an optimum.
.ctOptimEarlyPhases <- function(model_spec, npar, optimcontrol, explicit) {
  early <- list()
  # `stochastic`, as on stan: TRUE runs the sgd phase (`_ctsem_sgd`) before
  # L-BFGS, 'auto' runs it above 50 parameters -- stan's own rule -- and FALSE,
  # the julia default, does not. Only on a stage that starts away from the
  # optimum: not a stage resumed after certification (`resumed`), the prior
  # warm-up's fixed budget, or a profile point, which all start near one.
  stochastic <- optimcontrol$stochastic
  if (!is.null(stochastic)) {
    early$sgd <- if (identical(stochastic, "auto"))
      npar > 50L else isTRUE(stochastic)
  }
  # `saem`: SAEM before L-BFGS on a Laplace objective (`ctsem_saem`), on the
  # same stages as `stochastic` and for the same reason. Its seed comes from
  # R's generator, so `set.seed()` reproduces the fit at a given `cores`.
  saem <- .ctJuliaSaemIterations(optimcontrol)
  if (saem > 0L && !is.null(model_spec$laplace) && !explicit) {
    early$saem <- TRUE
    early$saem_maxiter <- saem
    early$saem_seed <- sample.int(.Machine$integer.max, 1L)
    # 'laplace': each subject also takes f-SAEM's independence move from its
    # conditional Laplace approximation (`_saem_independence_move!`).
    if (!is.null(optimcontrol$saem_proposal)) {
      proposal <- as.character(optimcontrol$saem_proposal)[1L]
      if (!proposal %in% c("rw", "laplace")) {
        stop("optimcontrol$saem_proposal must be 'rw' or 'laplace'.", call. = FALSE)
      }
      early$saem_proposal <- proposal
    }
  }
  early
}

# Maxima of units as the further starts of a run's opening search, as
# `.ctJuliaResultModes()` and a checkpoint hold them: `units`, one per column of
# `values`. They come with a start from a checkpoint, from the run before, and
# from the maximum check's search at the point a fit starts from
# (`.ctBackendMaximumCheck()`).
.ctOptimModes <- function(modes) {
  if (!length(modes$units)) return(NULL)
  values <- as.matrix(modes$values)
  storage.mode(values) <- "double"
  list(resume_units = .ctJuliaVector(as.integer(modes$units)), resume_values = values)
}

# What one run hands the next, and a caller the first: `probe` is the overshoot
# probe the settings ask for.
#
# A curvature the caller already holds near `start`, as L-BFGS's initial
# inverse Hessian (`_ctsem_lbfgs`'s `inverse`): a fit's covariance, for a
# refit to part of its data (ctLOO's folds). Sent only when there is one:
# the keywords are part of the call's type, and an always-present
# `lbfgs_inverse = nothing` made every fit's call differ from the ones the
# package image recorded (tools/generate-precompile-shapes.R), so every
# first fit compiled the optimiser's entry again.
#
# A Hessian the caller holds at `hessian_at` (of the maximised objective),
# for the finish to walk on where Hessians are dear rather than form one
# again: the certification's, for the stage it resumes. Sent only when there
# is one, for the reason above.
#
# `walked`: a stage on an objective the caller is about to change again (the
# smoothing passes, `.ctFitSmoothPass()`) ends where its finish's walk
# ends, with the matrix the walk stepped on as `newton_walked`, and is not
# certified: the exact Hessian and the certification are for the stage
# after the changes settle. `walked = 'dear'` does so only where the walk
# was on the Krylov model, the exact Hessian being dear, and certifies
# elsewhere (the first stage of a fit with smoothing parameters to
# estimate). Sent only when asked, for the reason above.
#
# `pairs`: L-BFGS starts from the curvature the objective holds from its
# last run -- its pairs and its local curvature (`lbfgs_local`) -- and
# leaves this run's there (the engine's `lbfgs_pairs =
# :objective`), for a fit whose stages are runs on one objective, or on
# objectives that differ by a known quadratic term: the smoothing passes
# (`.ctFitMove()`, `ctsem_lbfgs_carry!`). Sent only when asked.
#
# `probed`: the caller's last stage probed for an overshoot where `hessian`
# was taken and found none, so this one does not probe again where it ends
# beside that point (the engine's `:cleared`).
#
# A stage resumed after a certification found the point short of a maximum
# (`.ctBackendCorrectResult()`), or certified after a fit's uncertified
# stages (`.ctFitSmoothing()`), may stop on progress
# alone, once a window gains nothing the certification could use. Every
# other rule is the first stage's. See `CTSEMStallWatch` in the engine.
.ctOptimHanded <- function(probe, inverse = NULL, hessian = NULL, hessian_at = NULL,
  resumed = FALSE, walked = FALSE, pairs = FALSE, probed = FALSE) {
  handed <- list()
  if (isTRUE(resumed)) handed$stall_alone <- TRUE
  if (!is.null(inverse)) {
    inverse <- as.matrix(inverse)
    storage.mode(inverse) <- "double"
    handed$lbfgs_inverse <- inverse
  }
  if (!is.null(hessian) && !is.null(hessian_at)) {
    hessian <- as.matrix(hessian)
    storage.mode(hessian) <- "double"
    handed$newton_hessian <- hessian
    handed$newton_hessian_at <- .ctJuliaVector(as.numeric(hessian_at))
  }
  if (isTRUE(walked)) handed$newton_final <- "walked"
  if (identical(walked, "dear")) handed$newton_final <- "dear"
  if (isTRUE(pairs)) handed$lbfgs_pairs <- "objective"
  if (isTRUE(probed) && identical(probe, "magnitude")) handed$overshoot_probe <- "cleared"
  handed
}

# The engine's calls back into R, as keywords (`arguments`), and `failure()`,
# what stopped the user's callback.
#
# A live callback into R, for a front end that wants to draw the trace as it
# happens rather than read it afterwards. The engine calls it on the same time
# cadence as the printed line, not once per iteration: measured through
# JuliaConnectoR a callback costs 0.5 ms, which is nothing occasionally and
# 17% of a three-second fit at every iteration.
#
# A checkpoint (`optimcontrol$checkpoint`, read by `.ctJuliaCheckpoint()`):
# the engine forces the callback every `every` seconds and at a run's end,
# handing it the anchored modes beside the point, and the file is written
# then. The modes a resume brings (`resume`) are further starts for each
# run's opening search (`_ctsem_anchor_start!`).
#
# Each exact Hessian the finish forms is kept beside the checkpoint as it
# comes (`hessian_callback`, `.ctJuliaCheckpointHessian()`), and the
# checkpoint names the latest; one a resume brought (`checkpoint$hessian_id`,
# the caller's `hessian`) stays named until another replaces it. A resume
# walks on it where its objective is the one the Hessian was formed on
# (`.ctJuliaCheckpointState()`), and keeps it where the walk ends within
# `hessianreuse` standard errors of where it was formed.
.ctOptimCallbacks <- function(model_spec, callback, checkpoint, hessian, hessian_at) {
  common <- list()
  failure <- NULL
  hessian_id <- NULL
  last_write <- NULL
  if (!is.null(checkpoint)) {
    common$checkpoint_every <- as.numeric(checkpoint$every)
    checkpoint$state <- .ctJuliaCheckpointState(model_spec)
    hessian_id <- checkpoint$hessian_id
    # A Hessian the caller hands this run that the checkpoint does not name
    # (a stage seeded with the last stage's at new smoothing precisions) is
    # kept now: the finish may keep it and form none of its own, and the
    # checkpoint would then name no Hessian for the stage it ends on.
    if (is.null(hessian_id) && !is.null(hessian) && !is.null(hessian_at)) {
      hessian_id <- tryCatch(.ctJuliaCheckpointHessian(checkpoint, hessian,
        hessian_at), error = function(e) NULL)
    }
    common$hessian_callback <- function(at, hessian) {
      kept <- tryCatch(list(id = .ctJuliaCheckpointHessian(checkpoint, hessian, at)),
        error = function(e) list(failed = conditionMessage(e)))
      if (!is.null(kept$failed)) {
        if (is.null(checkpoint$failed)) {
          checkpoint$failed <<- kept$failed
          warning("The Hessian could not be kept beside the checkpoint at ",
            checkpoint$path, ": ", kept$failed, call. = FALSE)
        }
      } else if (!is.null(kept$id)) {
        hessian_id <<- kept$id
        # The checkpoint names it at once: the finish's probe can run for
        # hours after its Hessian, and a write on the callback's cadence
        # waits for the probe's end.
        if (!is.null(last_write)) try(do.call(.ctJuliaCheckpointWrite,
          c(list(checkpoint), last_write, list(hessian_id = hessian_id))),
          silent = TRUE)
      }
      NULL
    }
    if (is.null(callback)) callback <- function(iteration, total, objective,
      gradient_norm) NULL
  }
  if (!is.null(callback)) {
    if (!is.function(callback)) {
      stop("optimcontrol$callback must be a function of (iteration, total, ",
        "objective, gradient_norm), optionally taking the current point as a ",
        "fifth argument.", call. = FALSE)
    }
    # Caught here rather than in the engine, because an error thrown out of an
    # R callback does not reach the engine at all: it aborts before a reply is
    # sent, JuliaConnectoR reports "Message type not supported (yet)", and the
    # bridge is left desynchronised -- the fit is lost to a fault in a
    # *reporting* function. A callback is a convenience and must never be able
    # to do that, so it is wrapped to swallow everything and disable itself.
    #
    # The message is stored rather than warned immediately: `options(warn = 2)`
    # would turn the warning into exactly the error this exists to prevent.
    alive <- TRUE
    # The engine always sends the current point as a fifth value. A callback
    # written before that existed takes four arguments, so it is called with
    # four: handing it a fifth would turn an addition into a breaking change.
    # `...` counts as accepting it, since such a function can ask for it.
    fmls <- names(formals(callback))
    wants_pars <- length(fmls) >= 5L || "..." %in% fmls
    common$progress_callback <- function(iteration, total, objective,
      gradient_norm, parameters, mode_units = NULL, mode_values = NULL) {
      if (alive) {
        tryCatch(if (wants_pars)
            callback(iteration, total, objective, gradient_norm, parameters)
          else callback(iteration, total, objective, gradient_norm),
          error = function(e) {
            alive <<- FALSE
            failure <<- conditionMessage(e)
          })
      }
      # Not swallowed with the callback's errors: a checkpoint that cannot be
      # written says so once, and the fit goes on.
      if (!is.null(checkpoint) && !is.null(mode_units)) {
        point <- list(iteration = iteration, objective = objective,
          parameters = parameters, mode_units = mode_units,
          mode_values = mode_values)
        written <- tryCatch(do.call(.ctJuliaCheckpointWrite, c(list(checkpoint),
          point, list(hessian_id = hessian_id))), error = function(e)
          conditionMessage(e))
        if (isTRUE(written)) last_write <<- point
        if (is.character(written) && is.null(checkpoint$failed)) {
          checkpoint$failed <<- written
          warning("The checkpoint could not be written to ", checkpoint$path,
            ": ", written, call. = FALSE)
        }
      }
      NULL
    }
  }
  list(arguments = common, failure = function() failure)
}
