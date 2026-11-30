# The random-effects check and the refined fit (random effects by
# quadrature), both `.ctLaplaceContinue()`: the check scores every unit's
# Laplace error at the estimate (the default, `optimcontrol$checks`); the
# refined fit (`ctFit(intoverpop = 'quadrature')`, or `ctFitUncertainty(fit, intoverpop =
# 'quadrature')` after the fit) climbs the quadrature hybrid from the estimate
# with the units the check names integrated, and draws the fit's uncertainty
# on that density. A request to sample against the quadrature --
# `ctFitUncertainty(fit, 'is' or 'checked', intoverpop = 'quadrature')`,
# `.ctBackendUncertaintyQuadrature()` -- is the continuation with the method
# asked for. The separate importance sampler against the adaptive
# Gauss-Hermite posterior at every unit (`.ctLaplaceCorrect()`, to
# 2026-10-23) paid `nodes^k` member evaluations a unit a draw where the hybrid
# pays them only for the units the screen flags, moved the estimate by one
# Newton step where the continuation climbs, and reported no error for the
# density it sampled.

# What a fit does about Laplace's error -- FALSE, "check" (the random-effects
# check) or "quadrature" (the refined fit) -- from `optimcontrol$checks`
# and `ctFit(intoverpop = 'quadrature')` (`optimcontrol$.refit`, set by
# ctFit), refusing a refinement that cannot apply. The default is the check
# alone, which warns where Laplace's error moves an estimate and names the
# refined fit, rather than running it (Charles, 2026-10-27): it adds seconds
# to hours to a fit. With rules placed at any width it took a tenth to a
# seventh of joint sampling's time on the race and #87, but 3-5 times it on
# wide non-Gaussian units (w4s, w6;
# CT-SEM/review/PLACED-anywidth-results-2026-10-31.md), so whether to pay
# for either, and which, is the user's call. A refined fit runs the check first, whatever
# `checks` says.
.ctLaplaceCorrectResolve <- function(optimcontrol, intoverpop, optimize,
  intoverstates) {
  # A variational fit has no Laplace term.
  if (isTRUE(optimcontrol$.variational)) return(FALSE)
  refit <- isTRUE(optimcontrol$.refit)
  check <- "randomeffects" %in% .ctUncertaintyChecks(.ctJuliaOr(optimcontrol$checks, TRUE))
  if (!refit && !check) return(FALSE)
  method <- if (refit) "quadrature" else "check"
  why <- if (!identical(as.character(intoverpop)[1L], "laplace")) {
    paste0("applies to intoverpop='laplace' only; with intoverpop='",
      intoverpop, "' there is no Laplace term")
  } else if (!isTRUE(optimize)) {
    paste0("concerns an optimised estimate, and a sampled fit ",
      "(optimize=FALSE) has none")
  } else if (!isTRUE(intoverstates)) {
    paste0("concerns the marginal Laplace estimate, which an ",
      "intoverstates=FALSE fit does not make")
  } else if (isTRUE(optimcontrol$estonly)) {
    "steps against the fit's Hessian, which optimcontrol$estonly skips"
  } else NULL
  if (is.null(why)) return(method)
  if (refit) stop("intoverpop = 'quadrature' ", why, ".", call. = FALSE)
  FALSE
}

# The raw estimate the Laplace objective was maximised at: the fit's estimate,
# unless the default correction moved it. Anything that is about the Laplace
# objective itself -- cross-validating it, importance sampling its posterior --
# reads this rather than `fit$estimate$raw`.
.ctLaplaceOptimum <- function(fit) {
  corr <- fit$laplace$correction
  if (isTRUE(corr$applied) &&
      length(corr$laplace_estimate) == length(fit$estimate$raw)) {
    return(as.numeric(corr$laplace_estimate))
  }
  as.numeric(fit$estimate$raw)
}

# Whether the default correction moved this fit's estimate.
.ctLaplaceIsCorrected <- function(fit) isTRUE(fit$laplace$correction$applied)

# `fit` with the uncertainty `measure(fit)` gives on the Laplace objective,
# for a fit whose refined fit did not draw it on its own objective (`ctFit()`).
# Where the refined fit moved the estimate with no Hessian of its own that the
# method reads (`.ctLaplacePlacedRefine()`, `draws = "recentred"`) the stored
# curvature is the Laplace optimum's, so the method runs there and its draws
# move with the estimate, as the refined fit moves the normal's; otherwise it
# runs at the estimate.
.ctLaplaceUncertaintyAtOptimum <- function(fit, measure) {
  at <- .ctLaplaceOptimum(fit)
  est <- as.numeric(fit$estimate$raw)
  if (identical(at, est)) return(measure(fit))
  laplace <- fit
  laplace$estimate$raw <- at
  laplace <- measure(laplace)
  note <- fit$uncertainty$details$laplace_correction
  fit$estimate$cov <- laplace$estimate$cov
  fit$estimate$se <- laplace$estimate$se
  fit$estimate$rawposterior <- sweep(laplace$estimate$rawposterior, 2L, est - at, "+")
  fit$uncertainty <- laplace$uncertainty
  fit$uncertainty$details$laplace_correction <- note
  fit$identifiability <- laplace$identifiability
  fit
}

# The refined fit (`intoverpop = 'quadrature'`) climbs the quadrature
# objective from the Laplace optimum, its flagged units' rules placed at every
# evaluation (`laplace_placed.jl`, `.ctLaplacePlacedRefine()`). bigIRT's
# `laplaceRefine` was the first model (../bigIRT/optimisation-review-2026-09.md,
# R3.4 and R3.5).
#
#   screen   the rule at the Laplace optimum against Laplace, unit by unit.
#            A fit that passes is left untouched to the bit.
#   flags    only the units the screen flags carry rules: largest gap first,
#            until what is left carries at most the screen's tolerance. Every
#            other unit keeps its Laplace term and its exact gradient.
#   climb    `ctsem_optimize`, L-BFGS and the Newton finish, on one objective
#            whose gradient is its value's, the placement's own derivative
#            included: its maximum is that of the quadrature value with the
#            rules placed at every point. Until 2026-10-30 rounds climbed the
#            rules frozen where they were placed and placed them again between
#            rounds, towards the fixed point of the frozen rules' score, which
#            is not that maximum; on the race's seven fixtures five ran out of
#            rounds with no Hessian, where the placed climb certified all seven
#            (review/PLACED-rules-race-2026-10-30.md). At 5 nodes neither
#            point was resolved better than the other on a 9-node reference.
#   draws    a unit on importance draws keeps them for the whole run, placed
#            again only where their effective size has collapsed, the run's
#            L-BFGS memory then dropped (`ctsem_laplace_placed_optimize`).
#   no worse the estimate is only reported if the objective there is not
#            below its value at the Laplace optimum by more than `value_tol`;
#            otherwise the fit keeps the Laplace optimum (status `no_gain`),
#            with the quadrature log likelihood there reported.
#   guard    a run that moves the objective by more than max(50, N/2) nats is
#            reverted to the Laplace optimum with a warning, keeping the
#            rejected point, as bigIRT does.
#   Hessian  of the same objective at the estimate, by differences of its
#            exact gradient over each column's readers; the certification, the
#            covariance and the draws come from it, the draws on that objective.
#   stay     (`stay = TRUE`) places the rules at the estimate and moves
#            nothing: a fit already refined, or `correctEstimate = FALSE`.
#
# What moves when it applies: `fit$estimate$raw` is the climb's estimate;
# `loglik`, `logposterior` and `subject_loglik` the quadrature values there
# (every unit by its rule placed there, `ctsem_laplace_placed_quadrature`),
# with `loglik_laplace` kept; `cov`, `se` and the draws from the objective's
# Hessian, which is `fit$uncertainty$hessian`, and whose certification is the
# fit's (`hessian_at` in the record says which). `fit$laplace$correction` says
# what ran.
#
# Provenance of the constants. `nodes` (5): enough to locate the maximum in
# the cases tested, 9 to settle the value (quadrature.jl's docstring measured
# the gap on one 40-subject dataset). `tolerance` (0.01 nats, summed
# absolutely over units): the screen's pass mark, in objective units; the
# linear fixture screens at 3e-14, so any model with a nonlinear effect clears
# it by orders of magnitude. `material` (0.1 se): when print() says the
# estimate moved. Which rule each unit takes, product Gauss-Hermite or
# lattice-t, and at how many points, is the engine's choice by counted cost
# for the accuracy, at any width (`_continuation_refine!`, point_sets.jl); the
# climb places it at every evaluation (`laplace_placed.jl`). `maxiter` (1000)
# caps the climb's L-BFGS, as a fit's own does.
# `guard` and `guard_per_subject` are bigIRT's max(50, N/2).
# `value_tol` (1e-3 nats): a change in the objective below it is not one to
# act on either way.
# `rtol` (1e-8) is the identifiability report's: a direction the Laplace
# curvature does not identify is held where the fit left it, in the shift
# check's step. `draws_se` (0.05 nats) is the error every flagged unit's
# rule is refined to. A unit no rule reaches it on is scored by frozen draws
# instead, per block of its tree when it nests, `draws` (256) the first batch,
# doubling to that standard error or `draws_max` (16384) draws, the blocks
# beneath another each to its share of that, explained in
# laplace_continuation.jl. `draws_df` (4) is the degrees of freedom of the proposal's components, a
# Student t whose tails cover what a Gaussian's at the mode missed (0.6 to 1.0
# nats over gA1's 40 units with the replicates' spread saying 0.1), `Inf` for
# Gaussian; only a unit's top block takes it.
# `check` (TRUE) runs the shift check first (`.ctLaplaceShiftCheck()`): every
# unit, whatever its width, on `check_draws` (128) frozen draws at each of
# `check_seeds` (4) seeds. Where the step correcting Laplace would take is
# resolved under `material` the climb does not run; otherwise the units
# carrying it are forced into the climb, each on the rule its cost chooses --
# or, under `.ctLaplaceContinue(correct =
# FALSE)`, the default fit's, named in a warning with the calls that correct
# them, and kept in the record (`check$carriers`) for the post-hoc
# correction to force. 128 draws resolved the step to 0.05 se
# on the bench's narrow fixtures and 32 did not (0.17-0.45 se of noise where
# nothing moved); four seeds give the noise, which at ten effects a unit with
# a weakly identified covariance was larger than the step itself
# (scripts/lapcheck-2026-10/highdim_check.R).
# `slope_bar` (0.5) is how far, in standard errors, the refined fit's rules
# may move the estimate (`_PLACED_SLOPE_BAR`); users set it as
# `control$quadratureTolerance` (`.ctLaplaceRefineSettings()`).
.ctLaplaceContinueDefaults <- list(nodes = 5L, tolerance = 0.01,
  maxiter = 1000L, material = 0.1, slope_bar = 0.5, guard = 50,
  guard_per_subject = 0.5,
  rtol = 1e-8, value_tol = 1e-3,
  draws = 256L, draws_se = 0.05, draws_max = 16384L, draws_df = 4,
  check = TRUE, check_draws = 128L, check_seeds = 4L, stay = FALSE)

# The refined fit's settings with what a user's control list sets, from
# `ctFitUncertainty(control =)` or `ctFit(optimcontrol = list(uncertaintyControl
# =))`: `nodes`, the screen's nodes per effect, and `quadratureTolerance`, how
# far the rules' error may move an estimate, in its standard errors.
.ctLaplaceRefineSettings <- function(control = list(),
  settings = .ctLaplaceContinueDefaults) {
  if (!is.null(control$nodes)) settings$nodes <- as.integer(control$nodes)
  tol <- control$quadratureTolerance
  if (!is.null(tol)) {
    tol <- suppressWarnings(as.numeric(tol))
    if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
      stop("control$quadratureTolerance must be one positive number, in ",
        "standard errors.", call. = FALSE)
    }
    settings$slope_bar <- tol
  }
  settings
}

# How far the hybrid's objective is from the exact marginal, from the engine's
# info at a placement (`ctsem_laplace_continuation_info`): `nats`, the frozen
# draws' and lattices' spreads in quadrature plus the systematic errors
# (product rules' node errors, lattices' count steps) plus what the screen
# leaves on Laplace; `se`, how far the estimate can be from the exact-marginal
# optimum in standard errors -- the refined fit's slope check where it ran
# (`slope`, `se_from = "slope"`), otherwise the certification's arithmetic on
# the level (a displacement costing `e` nats on the quadratic is at most
# `sqrt(2 e)` long; `se_from = "level"`); the three parts; and each unit's own
# error (`NaN` where its term is Laplace's).
.ctLaplaceIntegrationError <- function(info, slope = NULL) {
  nats <- as.numeric(info$error)[1L]
  # Rounding is not an error: on a linear Gaussian fit the screen's gaps are
  # 1e-14 nats of arithmetic, and reported as such they read as a finding.
  if (is.finite(nats) && nats < 1e-8) nats <- 0
  # How far the error can move the estimate, in its standard errors: what a
  # refined fit's slope check measured (`slope`, `_placed_slope_check`: each
  # unit's gradient error through the inverse curvature), where it ran. What
  # moves an estimate is the error's slope, and a level read as a distance,
  # `sqrt(2 nats)`, reported a constant offset as a move; that stays only where
  # no curvature measured the slope.
  slope <- suppressWarnings(as.numeric(slope)[1L])
  fromslope <- length(slope) && is.finite(slope)
  list(nats = nats,
    se = if (fromslope) slope else if (is.finite(nats) && nats >= 0) sqrt(2 * nats) else
      NA_real_,
    se_from = if (fromslope) "slope" else "level",
    draws = as.numeric(info$error_draws)[1L],
    nodes = as.numeric(info$error_nodes)[1L],
    residual = as.numeric(info$error_residual)[1L],
    units = as.numeric(info$centre_error))
}

# The engine arguments of a continuation built under `control`: the screen's
# node count and tolerance, the frozen importance rule's for units no rule
# converges on (`draws`, `draws_se`, `draws_max`; laplace_continuation.jl's
# module docstring), the units the caller names to flag whatever their gap
# (`force`), and whether every unit is scored (`screen`). The modes a jump saw
# reach the engine as the objective's known modes, from the fit's
# specification. Optional entries are left out rather than sent empty, which
# would hang the bridge.
.ctLaplaceContinuationArgs <- function(control, force = NULL, screen = TRUE) {
  args <- list(nodes = as.integer(control$nodes),
    tolerance = as.numeric(control$tolerance),
    draws = as.integer(.ctJuliaOr(control$draws, 0L)),
    draws_se = as.numeric(.ctJuliaOr(control$draws_se, 0.05)),
    draws_max = as.integer(.ctJuliaOr(control$draws_max, 16384L)),
    draws_df = as.numeric(.ctJuliaOr(control$draws_df, 4)),
    screen = isTRUE(screen))
  force <- suppressWarnings(as.integer(force))
  force <- force[!is.na(force) & force > 0L]
  if (length(force)) args$force <- .ctJuliaVector(force)
  args
}

# The directions the shift check steps in (`.ctLaplaceShiftCheck()`): the
# Laplace curvature's identified ones, each scaled to one of its standard
# errors.
#
# Left out, and held where the fit left them: the directions the likelihood was
# measured flat along (`flat`, the columns of
# `fit$uncertainty$details$flatdirections$vectors`), and those whose curvature
# is below `rtol` of the largest -- the identifiability report's two rules for
# a direction the data do not identify. A direction of negative curvature is
# kept, whitened by its magnitude: the quadrature objective may rise along it.
.ctLaplaceContinueBasis <- function(hessian, flat = NULL,
  rtol = .ctLaplaceContinueDefaults$rtol) {
  information <- -(hessian + t(hessian)) / 2
  n <- nrow(information)
  projector <- diag(n)
  measured <- 0L
  if (is.matrix(flat) && nrow(flat) == n && ncol(flat) > 0L &&
      all(is.finite(flat))) {
    decomposition <- qr(flat)
    q <- qr.Q(decomposition)[, seq_len(decomposition$rank), drop = FALSE]
    projector <- projector - q %*% t(q)
    measured <- decomposition$rank
  }
  kept <- projector %*% information %*% projector
  e <- eigen((kept + t(kept)) / 2, symmetric = TRUE)
  scale <- max(abs(e$values))
  if (!is.finite(scale) || scale <= 0) return(NULL)
  keep <- abs(e$values) > rtol * scale
  basis <- e$vectors[, keep, drop = FALSE] %*%
    diag(1 / sqrt(abs(e$values[keep])), nrow = sum(keep), ncol = sum(keep))
  list(basis = basis, kept = sum(keep), frozen = n - sum(keep),
    measured_flat = measured, negative = sum(e$values[keep] < 0))
}

# The Laplace term checked on every unit, whatever its width
# (review/PROPOSAL-laplace-check-every-unit-2026-10-27.md): each unit on
# `draws` frozen importance draws at the estimate, at each of `seeds`
# independently (`ctsem_laplace_check`), and the Newton step the corrected
# gradient takes in the identified directions (`.ctLaplaceContinueBasis()`) --
# how far correcting Laplace would move
# each estimate, in its standard errors. The seeds are replicates, so the step
# is their mean and its noise their spread over sqrt(seeds): at ten effects a
# unit with a weakly identified covariance one seed's step was mostly noise.
# `status` is "passed" where every parameter's step is resolved under `bar`
# (its size plus twice its noise), "flagged" where one is resolved over it,
# and "unresolved" where the noise decides neither. `carrying` are the units
# whose own steps account for the step, largest first, until what is left is
# under `bar`. `gap` is the corrected minus the Laplace log likelihood: on
# each unit where Laplace's term with its O(1/n) correction
# (`ctsem_laplace_expansion`) has the tighter error (`.ctLaplaceExpanded()`),
# that, whose bounds `gap_bound` sums; on the rest, the draws, whose seeds give
# `gap_se`. NULL where the fit has no curvature to step on or fewer than two
# seeds scored. A variational fit's estimate maximises its bound, so the same
# step measures how far correcting the bound's error would move it
# (`.ctVariationalLoglik()`), which takes the integral alone where there is no
# curvature (`shiftless`; `status` then "unchecked"), and no unit's step
# (`carriers = FALSE`), and floors each unit's integral at its bound (`floor`,
# `.ctLaplaceCheckIntegral()`).
.ctLaplaceShiftCheck <- function(fit, draws = 128L, seeds = 1:4, bar = 0.1,
  control = .ctLaplaceContinueDefaults, progress = NULL, shiftless = FALSE,
  carriers = TRUE, floor = NULL) {
  est <- as.numeric(fit$estimate$raw)
  hessian <- .ctBackendStoredHessian(fit, est)
  basis <- if (!is.null(hessian) && all(is.finite(hessian)))
    .ctLaplaceContinueBasis(hessian, fit$uncertainty$details$flatdirections$vectors,
      rtol = control$rtol)
  if (is.null(basis) && !shiftless) return(NULL)
  # In the curvature's widths along the directions it identifies, the basis
  # the step is taken in. A coordinate the fit reports with a near-zero
  # standard error because it lies where there is no curvature has no width
  # here either, and no step: divided by the reported one, a 20-effect fit
  # with most directions held showed steps of thousands of standard errors.
  if (!is.null(basis)) {
    B <- basis$basis
    se <- sqrt(rowSums(B^2))
    held <- !is.finite(se) | se <= 1e-8 * max(se[is.finite(se)], 0)
    se[held] <- 1
  }
  carriers <- carriers && !is.null(basis)
  module <- .ctJuliaModule(fit$model_spec$project)
  started <- proc.time()[["elapsed"]]
  # Each seed on the progress line (`progress(done, total)`, the seeds and
  # then the expansion): on the affect pilot the check ran 19 minutes after a
  # line at 0 s. Sent only where there is one, as the optimiser's hooks are.
  hook <- if (!is.null(progress)) list(progress = progress)
  r <- .ctJuliaGet(do.call(module$ctsem_laplace_check, c(list(
    .ctJuliaObjective(fit), .ctJuliaNumericVector(est),
    draws = as.integer(draws), seeds = .ctJuliaVector(as.integer(seeds)),
    draws_df = as.numeric(control$draws_df), unit_scores = carriers,
    expansion_gate = .ctLaplaceExpansionGate), hook)))
  G <- matrix(as.numeric(r$gradient), nrow = length(est))
  scored <- apply(G, 2L, function(g) all(is.finite(g)))
  if (sum(scored) < 2L) return(NULL)
  integral <- .ctLaplaceCheckIntegral(r, scored, floor = floor)
  counts <- list(units = length(integral$laplace_units), draws = as.integer(draws),
    seeds = sum(scored), seconds = proc.time()[["elapsed"]] - started)
  if (is.null(basis)) return(c(list(status = "unchecked"), integral, counts))
  project <- B %*% t(B)
  project[held, ] <- 0
  Z <- (project %*% G[, scored, drop = FALSE]) / se
  shift <- rowMeans(Z)
  noise <- apply(Z, 1L, stats::sd) / sqrt(ncol(Z))
  status <- if (all(abs(shift) + 2 * noise < bar)) "passed" else
    if (any(abs(shift) - 2 * noise >= bar)) "flagged" else "unresolved"
  # Each unit's own step, units in rows; the units carrying the step taken in
  # order of their largest component until what is left is under `bar`.
  carrying <- integer()
  if (carriers) {
    U <- matrix(as.numeric(r$unit_gradient), ncol = length(est))
    steps <- t((project %*% t(U)) / se)
    order <- order(-apply(abs(steps), 1L, max))
    left <- shift
    for (u in order) {
      if (max(abs(left)) < bar) break
      carrying <- c(carrying, u)
      left <- left - steps[u, ]
    }
  }
  c(list(status = status, shift = shift, noise = noise, bar = bar,
    max_shift = max(abs(shift)), worst = which.max(abs(shift)),
    carrying = carrying), integral, counts)
}

# The integral the random-effects check makes at its point (`r`, from
# `ctsem_laplace_check`), as Laplace's term plus each unit's gap: on each unit
# where Laplace's term with its O(1/n) correction has the tighter error
# (`.ctLaplaceExpanded()`), that, whose bounds `gap_bound` sums; on the rest,
# the draws, jackknifed over the seeds `scored` (`.ctSeedJackknife()`), whose
# spread over them gives `gap_se`. Read by the check and by a variational
# fit's log likelihood (`.ctVariationalLoglik()`).
#
# `floor`, where given, is a lower bound on each unit's integral (a
# variational fit's bound): a unit whose integral comes out below it by more
# than three of its own standard errors takes it (`floored`), and its draws
# leave `gap_se`. The draws centre on one of Laplace's maxima, so where a
# unit's posterior has another they miss its mass: on test-julia-variational.R's
# two-signed loading the integral came out 3.7 nats under the bound the fit
# maximised. Within its error a unit keeps its integral: the bound is a bound
# to its rule's error, and over 1,000 units of the simulated pair
# (review/LAPLACE-plateau-credit-2026-11-25.md) it lay 0.5 nats above the
# integral, so a floor at the bound itself would take every unit whose draws
# fall below it, about 0.4 of a unit's error each: some two nats over 1,000
# such units (estimated).
.ctLaplaceCheckIntegral <- function(r, scored, floor = NULL) {
  laplace_units <- as.numeric(r$laplace_unit)
  checked <- matrix(as.numeric(r$check_unit), nrow = length(laplace_units))
  expanded <- .ctLaplaceExpanded(r, length(laplace_units), scored)
  expansion <- as.numeric(r$expansion_term) + as.numeric(r$expansion_correction) -
    laplace_units
  unit_gap <- .ctSeedJackknife(checked[, scored, drop = FALSE]) - laplace_units
  unit_gap[expanded] <- expansion[expanded]
  floored <- .ctLaplaceFloored(r, scored, laplace_units + unit_gap, floor, expanded)
  unit_gap[floored] <- floor[floored] - laplace_units[floored]
  drawn <- !expanded & !floored
  gaps <- colSums(checked[drawn, scored, drop = FALSE]) - sum(laplace_units[drawn])
  list(laplace_units = laplace_units,
    gap = sum(unit_gap),
    gap_se = stats::sd(gaps) / sqrt(length(gaps)),
    gap_bound = sum(as.numeric(r$expansion_bound)[expanded & !floored]),
    expanded = sum(expanded & !floored), expanded_units = which(expanded & !floored),
    floored = which(floored), unit_gap = unit_gap)
}

# A unit's integral from its seeds' estimates, `l` (units in rows, one column
# a seed, each the log of its draws' mean). Each is low by about half its
# mean's relative variance, with one sign over units, so their mean is low by
# about half the variance of one seed's total over the seeds, however many
# seeds there are. On the hc-wellbeing life satisfaction fits (8,446 units,
# four seeds of 128 draws, against sixteen seeds) that was 12.5 and 8.1 nats
# (scripts/vgq-2026-11/vcheck_jack.R). The jackknife over the seeds, `R
# log(mean of all) - (R - 1) mean over seeds of log(mean without it)`, takes
# off the term of order 1/R: there 0.03 and 0.00, its spread over the seeds
# the mean's. Never above the largest seed's own estimate: where one seed holds
# nearly all of a unit's mass the correction is past its expansion. A unit
# with a seed not finite, or a single seed, keeps the mean.
.ctSeedJackknife <- function(l) {
  l <- as.matrix(l)
  R <- ncol(l)
  out <- rowMeans(l)
  if (R < 2L) return(out)
  ok <- apply(is.finite(l), 1L, all)
  if (!any(ok)) return(out)
  x <- l[ok, , drop = FALSE]
  top <- apply(x, 1L, max)
  e <- exp(x - top)
  total <- rowSums(e)
  pooled <- top + log(total / R)
  loo <- top + log(pmax(total - e, 0) / (R - 1))
  jack <- R * pooled - (R - 1) * rowMeans(loo)
  out[ok] <- ifelse(is.finite(jack), pmin(jack, top), pooled)
  out
}

# Which units of the check `r` (`ctsem_laplace_check`, seeds `scored`) take
# their bound `floor`: those whose integral `value` is below it by more than
# three of their own errors, the seeds' spread or the draws' replicate error
# where that is larger, and on a unit the expansion integrates (`expanded`) its
# bound. None where `floor` is not one a unit.
.ctLaplaceFloored <- function(r, scored, value, floor, expanded = NULL) {
  n <- length(value)
  if (length(floor) != n) return(rep(FALSE, n))
  checked <- matrix(as.numeric(r$check_unit), nrow = n)
  drawn_se <- matrix(as.numeric(r$check_se), nrow = n)
  spread <- apply(checked[, scored, drop = FALSE], 1L, stats::sd) / sqrt(sum(scored))
  replicate <- sqrt(rowMeans(drawn_se[, scored, drop = FALSE]^2) / sum(scored))
  unit_se <- pmax(spread, replicate, na.rm = TRUE)
  if (length(expanded) == n) unit_se[expanded] <- as.numeric(r$expansion_bound)[expanded]
  is.finite(floor) & is.finite(unit_se) & value < floor - 3 * unit_se
}

# The smallest eigenvalue of a unit's curvature in its effects, relative to the
# prior's 1, from which Laplace's O(1/n) correction (`ctsem_laplace_expansion`)
# may integrate the unit for the reported log likelihood. At 1 the likelihood
# is concave in every direction at the mode. On 17 fixtures, 2,486 units
# (review/LAPLACE-correction-measure-2026-10-30.md, section 8), every unit at or
# above it was within its bound, `|c4| + c3`, of a converged product rule.
# Below it the evidence is AnomAuth's alone, the only fixture whose units went
# below 0.906: its units with three to five waves exceeded the bound from 0.95
# down, and below about 0.8 the correction made them worse, by up to 8 nats.
.ctLaplaceExpansionGate <- 1

# Which units the expansion integrates: those past the gate whose bound is
# under twice the draws' standard error there -- of the unit's two error
# statements the tighter -- and whose expansion evaluated; none where the
# engine returned none. Past the gate alone was worse: the correction errs
# with one sign, by 1.01-1.5 times Laplace's error, so over many units its
# errors add while the draws' average out, and on 17 fixtures the summed gap
# was 8.5 nats off against the draws' 2.3. With the choice it was 1.6, and no
# fixture's was further off than the draws'.
.ctLaplaceExpanded <- function(r, nunits, scored = NULL) {
  term <- as.numeric(r$expansion_term)
  corr <- as.numeric(r$expansion_correction)
  bound <- as.numeric(r$expansion_bound)
  lowest <- as.numeric(r$expansion_mineig)
  if (length(term) != nunits || length(corr) != nunits || length(bound) != nunits ||
      length(lowest) != nunits) return(logical(nunits))
  se <- matrix(as.numeric(r$check_se), nrow = nunits)
  if (is.null(scored)) scored <- apply(se, 2L, function(v) all(is.finite(v)))
  if (!any(scored)) return(logical(nunits))
  # The draws' standard error for their mean over the seeds that scored.
  drawn_se <- rowMeans(se[, scored, drop = FALSE]) / sqrt(sum(scored))
  is.finite(term) & is.finite(corr) & is.finite(bound) & !is.na(lowest) &
    lowest >= .ctLaplaceExpansionGate & bound < 2 * drawn_se
}

# What a fit keeps of the shift check (`fit$laplace$correction$check`): the
# verdict, the largest step and its noise by parameter name, the Laplace gap,
# how many units carried the step and which (`carriers`, the engine's unit
# indices, which a correction made later forces). NULL where no check ran.
.ctLaplaceShiftRecord <- function(check, fit) {
  if (is.null(check)) return(NULL)
  names <- .ctBackendRawParameterNames(fit, length(check$shift))
  list(status = check$status, max_shift = check$max_shift,
    worst = names[check$worst], noise = check$noise[check$worst],
    shift = stats::setNames(check$shift, names),
    shift_noise = stats::setNames(check$noise, names), bar = check$bar,
    gap = check$gap, gap_se = check$gap_se, gap_bound = check$gap_bound,
    expanded = check$expanded, expanded_units = as.integer(check$expanded_units),
    carrying = length(check$carrying),
    carriers = as.integer(check$carrying),
    draws = check$draws, seeds = check$seeds, seconds = check$seconds)
}

# The fit's log likelihood where the random-effects check integrated every unit and
# left the estimate alone: Laplace's plus the check's gap, the summed
# difference between each unit's integral and its Laplace term -- by Laplace's
# O(1/n) correction where that has the tighter error, within `loglik_bound`,
# and on its draws elsewhere (their seeds' mean, `loglik_se` their standard
# error) -- and each subject's term likewise where units are subjects. Laplace's value, the one the
# optimiser maximised, is kept as `loglik_laplace`, as the refined fit keeps it
# (`loglik_method` says which a fit reports): a model's log likelihood is for
# comparing models, and Laplace's error differs between them -- 30 nats on
# anomS1, 0.2 on cf_binary. Comparisons of where optimisations ended read the
# maximised value (`.ctFitOptimisedLoglik()`).
.ctLaplaceCheckedLoglik <- function(fit, check) {
  gap <- as.numeric(check$gap)
  if (length(gap) != 1L || !is.finite(gap) || gap == 0) return(fit)
  fit$estimate$loglik_laplace <- as.numeric(fit$estimate$loglik)
  fit$estimate$loglik <- fit$estimate$loglik_laplace + gap
  if (!is.null(fit$estimate$logposterior)) {
    fit$estimate$logposterior <- as.numeric(fit$estimate$logposterior) + gap
  }
  fit$estimate$loglik_se <- as.numeric(check$gap_se)
  fit$estimate$loglik_bound <- as.numeric(.ctJuliaOr(check$gap_bound, 0))
  units <- as.numeric(check$unit_gap)
  if (length(units) && length(units) == length(fit$estimate$subject_loglik) &&
      all(is.finite(units))) {
    fit$estimate$subject_loglik <- fit$estimate$subject_loglik + units
  }
  fit$estimate$loglik_method <- "checked"
  fit
}

# How far a checked log likelihood can be off, in words: the bound on the units
# the expansion integrated and the draws' standard error on the rest, each
# where it applies. A fit checked before the expansion has only the second.
.ctLoglikCheckedError <- function(estimate) {
  bound <- as.numeric(.ctJuliaOr(estimate$loglik_bound, 0))
  se <- as.numeric(.ctJuliaOr(estimate$loglik_se, NA_real_))
  parts <- c(if (length(bound) && is.finite(bound) && bound > 0)
      paste0("within ", format(bound, digits = 2), " by the expansion"),
    if (length(se) && is.finite(se) && se > 0) paste0("se ", format(se, digits = 2),
      " by draws"))
  if (!length(parts)) return("exact on every unit")
  paste(parts, collapse = ", ")
}

# The log likelihood the optimiser maximised: Laplace's on a fit that reports
# the check's integral (`.ctLaplaceCheckedLoglik()`), else the one reported.
.ctFitOptimisedLoglik <- function(fit) {
  if (identical(fit$estimate$loglik_method, "checked") &&
      !is.null(fit$estimate$loglik_laplace)) {
    return(as.numeric(fit$estimate$loglik_laplace))
  }
  if (identical(fit$estimate$loglik_method, "variational") &&
      !is.null(fit$estimate$loglik_lowerbound)) {
    return(as.numeric(fit$estimate$loglik_lowerbound))
  }
  as.numeric(fit$estimate$loglik)
}

# What a fit the check flagged and nothing corrected says, in its message and
# in print(): how far correcting would move the estimates, the parameter it
# moves most, and the two calls -- the refined fit for corrected estimates to
# build a model on, sampling the joint posterior, which has no Laplace error,
# for intervals to report. The log likelihood's own error is left to print(),
# whose log likelihood line gives both values.
#
# Some Laplace error is the usual case with random effects on dynamics or
# noise, so below a standard error it is said as a message (Charles,
# 2026-11-25): warned at every flag, it read as a fit that had failed. At a
# standard error or more the estimates' meaning changes, so it is a warning,
# and says where the error comes from and that fewer such effects reduce it,
# which is the model-building advice a reader can act on. Laplace is exact for
# random intercepts in linear Gaussian models (`laplace$quadratic`, never
# flagged); the error comes from effects whose unit posterior is not Gaussian.
#
# The step is the check's linearisation, right in size to about one standard
# error and no guide past it, in either direction: on the bench it read the
# refined fit's moves of 3.5 and 10 se as 1.1 and 1.0 (gD3, anomS1), and one of 1.6
# as 2.9-3.8 (k5; review/PROPOSAL-laplace-check-every-unit-2026-10-27.md). So
# past one standard error the message gives a range, not a size. Quoted as
# "up to" its value, anomS1's warning said 1 standard error where the
# posterior mean was 1.9 posterior sds away and Laplace's interval held 1 per
# cent of the mass (review/REVIEW-fit-uncertainty-2026-10-29.md, section 6).
#
# Past a standard error the message says to sample the refined fit, and a
# joint sample of a fit flagged so refines it first (`.ctSampleRefined()`,
# which says why).
.ctLaplaceShiftMessage <- function(shift, worst) {
  refine <- "ctFitUncertainty(fit, intoverpop = 'quadrature')"
  sample <- "ctFitUncertainty(fit, 'sample', intoverpop = 'none')"
  if (shift < 1) return(paste0("Correcting for Laplace approximation error would ",
    "move some estimates by about ", format(shift, digits = 2), " standard errors ",
    "(most: ", worst, "). ", refine, " gives corrected estimates, and ", sample,
    " intervals to report."))
  paste0("Correcting for Laplace approximation error would move some estimates ",
    "by a standard error or more (most: ", worst, "), so they and their ",
    "intervals are approximate. This error comes from random effects on the ",
    "dynamics, noise or categorical items, and is larger with few observations ",
    "per unit. Fewer such random effects reduce it. ", refine, " gives corrected ",
    "estimates, and ", sample, " on the corrected fit gives intervals to report.")
}

# The log posterior the quadrature correction would report at `values`, from
# its own screen (`ctsem_laplace_continuation`): quadrature for every unit,
# plus the prior. `NA` when the quadrature cannot be evaluated. Used to compare two
# maxima of one Laplace objective on the objective the fit reports
# (`.ctJuliaOptimiseFit()`'s guard on `saem = TRUE`).
#' @keywords internal
.ctLaplaceCorrectedValue <- function(model_spec, values,
  control = .ctLaplaceContinueDefaults) {
  spec <- structure(model_spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- .ctJuliaModule(spec$project)
  cont <- try(do.call(module$ctsem_laplace_continuation,
    c(list(.ctJuliaObjective(spec), .ctJuliaNumericVector(values)),
      .ctLaplaceContinuationArgs(control))), silent = TRUE)
  if (inherits(cont, "try-error")) return(c(corrected = NA_real_,
    laplace = NA_real_, units = NA_real_))
  info <- .ctJuliaGet(module$ctsem_laplace_continuation_info(cont))
  c(corrected = as.numeric(info$quadrature)[1L],
    laplace = as.numeric(info$laplace)[1L], units = as.numeric(info$nunits)[1L])
}

# A try-error's message in a phrase: its first line, without the Julia
# stacktrace that follows an engine error.
# The first line that says what went wrong. An engine error arrives as
# "Evaluation in Julia failed." and then the engine's own message, which is
# the line a reader needs; the generic one is what a record used to keep.
.ctLaplaceTryReason <- function(x) {
  lines <- trimws(strsplit(paste(conditionMessage(attr(x, "condition")),
    collapse = "\n"), "\n", fixed = TRUE)[[1L]])
  lines <- lines[nzchar(lines)]
  if (!length(lines)) return("")
  own <- lines[!grepl("^Evaluation in Julia failed|^Original (Julia )?error message",
    lines)]
  reason <- if (length(own)) own[1L] else lines[1L]
  if (nchar(reason) > 300) reason <- paste0(substr(reason, 1, 300), "...")
  reason
}

# `correct = FALSE` is the default fit's (the random-effects check): the
# shift check alone, and where it finds Laplace's error moving an estimate, a
# warning naming the corrections and the estimate left where it is. `force`
# adds units to those the refined fit integrates whatever the screen says: a
# correction asked for after such a fit forces the units its check named.
# `quiet` keeps the check's advice (a flag, a jump) in the record alone, for a
# caller that acts on it itself (`.ctSampleRefined()`); a check that could not
# be made is still said.
.ctLaplaceContinue <- function(fit, cores = 1L, verbose = 0L,
  control = .ctLaplaceContinueDefaults, method = NULL, uncertaintycontrol = NULL,
  correct = TRUE, force = NULL, quiet = FALSE) {
  started <- proc.time()[["elapsed"]]
  seconds <- function() proc.time()[["elapsed"]] - started
  est <- as.numeric(fit$estimate$raw)
  npar <- length(est)
  nsubjects <- length(fit$model_spec$subject_starts)
  module <- .ctJuliaModule(fit$model_spec$project)
  get <- .ctJuliaGet
  # The fit's modes held for the check and the placement (R/ctJuliaFitModes.R).
  .ctJuliaHoldModes(fit$model_spec, .ctJuliaFitModes(fit))
  # The whole correction's progress line: the screen, the climb and its
  # Hessian all report through this one sink, at the same default verbosity as
  # the optimiser's own line, rather than only when `verbose > 0` -- which is
  # how a 22-minute correction (screen, a climb of 4.8 min, then the Hessian
  # 18.8 min) printed nothing at all by default. One sink for the
  # whole function, not one per phase, so a shorter later phrase does not
  # leave the tail of a longer earlier one behind it when a line is
  # overwritten in place.
  sink <- .ctBackendProgressSink(verbose)
  # Unconditional and registered before any early return below: whatever the
  # last thing printed through `sink` was, this closes it so a warning or the
  # ordinary R prompt does not land on the same line. Safe to call with
  # nothing open -- `.ctProgressSink()`'s "break" is then a no-op.
  if (!is.null(sink)) on.exit(sink("", "break"), add = TRUE)
  failed <- function(phrase) {
    if (!is.null(sink)) sink("", "break")
    warning("Correcting the estimates for Laplace approximation error failed (",
      phrase, "), so the uncorrected fit is returned. See fit$laplace$correction.",
      call. = FALSE)
    fit$laplace$correction <- list(method = "quadrature", status = "failed",
      applied = FALSE, message = phrase, nodes = as.integer(control$nodes))
    fit
  }
  # The call's `cores`, never the width the fit ran at (`fit$optim$chunks`):
  # read first, that held a fit made at three cores to three slots whatever
  # `ctFitUncertainty(cores =)` asked for, 3 of 16 cores busy on the
  # hc-wellbeing refinement.
  chunks <- suppressWarnings(as.integer(cores)[1L])
  if (is.na(chunks) || chunks < 1L) chunks <- 1L
  previous <- .ctBackendSetMaxChunks(chunks)
  on.exit(.ctBackendRestoreMaxChunks(previous), add = TRUE)
  # `sink` is non-NULL exactly when `.ctBackendReporting(verbose)` is, which
  # `verbose > 0` alone already satisfies -- so there is no separate case left
  # for a bare `verbose > 0` to reach for a plainer `message()` here.
  if (!is.null(sink)) {
    sink(sprintf("Correcting for Laplace approximation error, screen (%d nodes) | %8s",
      control$nodes, .ctDuration(seconds())), "update")
  }
  # Units whose Laplace terms jumped in the fit (`fit$laplace$jump`) are
  # flagged whatever the screen finds; the modes the line search saw either
  # side are the objective's known modes (the fit's specification), which their
  # searches and any draws' proposals start from. The climb then starts from
  # the jump point, which is the fit's estimate.
  jump <- fit$laplace$jump
  # Asked only to check, at a jump: no optimum to take the check's step from,
  # and the jump says what the check would, that a unit's term is not one
  # Gaussian basin's. Said, with the call that integrates the units named.
  if (!correct && !is.null(jump)) {
    named <- as.integer(jump$units)
    msg <- sprintf(paste0("The fit stopped where the Laplace approximation for ",
      "%s %s jumps, so the estimates and standard errors are approximate. ",
      "ctFitUncertainty(fit, intoverpop = 'quadrature') gives corrected estimates, ",
      "and ctFitUncertainty(fit, 'sample', intoverpop = 'none') intervals to ",
      "report."), if (length(named) == 1L) "unit" else "units",
      .ctNameList(named, 6L))
    if (!quiet) warning(msg, call. = FALSE)
    fit$laplace$correction <- list(method = "quadrature", status = "jump",
      applied = FALSE, units = named, message = msg, laplace_estimate = est,
      loglik_laplace = as.numeric(fit$estimate$loglik),
      seconds = c(total = seconds()))
    return(fit)
  }
  # Where every unit's integrand is Gaussian in its effects
  # (`laplace$quadratic`), each Laplace term is that unit's exact integral, at
  # any width: nothing to score and nothing to move. The screen's product
  # rules used to run here for nothing.
  if (is.null(jump) && isTRUE(fit$model_spec$laplace$quadratic)) {
    fit$laplace$correction <- list(method = "quadrature", status = "exact",
      applied = FALSE, nodes = as.integer(control$nodes),
      tolerance = as.numeric(control$tolerance), screen = 0, gap = 0,
      laplace_estimate = est, loglik_laplace = as.numeric(fit$estimate$loglik),
      flagged = 0L,
      error = list(nats = 0, se = 0, draws = 0, nodes = 0, residual = 0,
        units = NULL),
      seconds = c(total = seconds()))
    return(fit)
  }
  # The shift check first, on every unit whatever its width: where correcting
  # Laplace would move no estimate by `material` standard errors, resolved
  # past the check's own noise, the fit is left alone; otherwise the units
  # carrying the move are flagged as jump units are, and the refined fit
  # climbs. Not at a jump, whose units are named already and whose
  # point is no optimum to take a step from.
  checkfailed <- NULL
  check <- if (is.null(jump) && (!correct || !isFALSE(control$check))) {
    checkdraws <- as.integer(.ctJuliaOr(control$check_draws, 128L))
    if (!is.null(sink)) sink(sprintf("Random-effects check, every unit on %d draws | %8s",
      checkdraws, .ctDuration(seconds())), "update")
    tryCatch(.ctLaplaceShiftCheck(fit, draws = checkdraws,
      seeds = seq_len(as.integer(.ctJuliaOr(control$check_seeds, 4L))),
      bar = as.numeric(control$material), control = control,
      progress = if (!is.null(sink)) function(done, total) sink(sprintf(
        "Random-effects check, every unit on %d draws, %s | %8s", checkdraws,
        if (done < total) sprintf("pass %d of %d", done, total - 1L) else
          "finishing", .ctDuration(seconds())), "update")),
      error = function(e) {
        checkfailed <<- .ctLaplaceTryReason(structure("", condition = e))
        NULL
      })
  }
  checkrecord <- .ctLaplaceShiftRecord(check, fit)
  # Asked only to check, and the check could not be made: said, unless the
  # fit has no curvature to check against, which its uncertainty stage has
  # said already.
  if (!correct && is.null(check)) {
    if (!is.null(sink)) sink("", "break")
    if (!is.null(checkfailed) || !is.null(.ctBackendStoredHessian(fit, est))) {
      warning("The Laplace approximation's error could not be checked at this ",
        "estimate", if (!is.null(checkfailed)) paste0(" (", checkfailed, ")"),
        ". ctLaplaceCheck(fit) measures it.", call. = FALSE)
    }
    fit$laplace$correction <- list(method = "quadrature", status = "unchecked",
      applied = FALSE, message = checkfailed, laplace_estimate = est,
      loglik_laplace = as.numeric(fit$estimate$loglik),
      seconds = c(check = seconds(), total = seconds()))
    return(fit)
  }
  # Left alone where the check resolved no move, and, asked only to check,
  # where it resolved none either way: a step that may or may not reach
  # `material` is no reason to warn.
  if (identical(check$status, "passed") ||
      (identical(check$status, "unresolved") && (!correct || !length(check$carrying)))) {
    # Left alone to the bit, as a passed screen leaves it: "exact" where the
    # corrected terms equal Laplace's to the screen's tolerance, "checked"
    # where they differ without moving the estimate. Every unit was looked
    # at, and the estimate's distance from the
    # exact-marginal optimum is the check's resolved step, not the bound a
    # value gap of that size would give.
    gap <- abs(check$gap)
    if (!is.finite(gap) || gap < 1e-8) gap <- 0
    record <- list(method = "quadrature",
      status = if (gap <= control$tolerance) "exact" else "checked",
      applied = FALSE, nodes = as.integer(control$nodes),
      tolerance = as.numeric(control$tolerance), screen = gap, gap = check$gap,
      laplace_estimate = est, loglik_laplace = as.numeric(fit$estimate$loglik),
      flagged = 0L, units = as.integer(check$units), check = checkrecord)
    bound <- if (gap > 0) max(abs(check$shift) + 2 * check$noise) else 0
    record$error <- list(nats = gap, se = bound, draws = check$gap_se, nodes = 0,
      residual = 0, units = NULL)
    record$seconds <- c(check = seconds(), total = seconds())
    fit$laplace$correction <- record
    return(.ctLaplaceCheckedLoglik(fit, check))
  }
  # A move found and asked only to check: said once, with the calls that
  # correct it, and kept in the record for print(). A warning only from a
  # standard error up (`.ctLaplaceShiftMessage()`).
  if (!correct) {
    if (!is.null(sink)) sink("", "break")
    said <- .ctLaplaceShiftMessage(check$max_shift, checkrecord$worst)
    if (!quiet) {
      if (isTRUE(check$max_shift >= 1)) warning(said, call. = FALSE) else message(said)
    }
    fit$laplace$correction <- list(method = "quadrature", status = "flagged",
      applied = FALSE, message = said, laplace_estimate = est,
      loglik_laplace = as.numeric(fit$estimate$loglik),
      units = as.integer(check$units), check = checkrecord,
      seconds = c(check = seconds(), total = seconds()))
    return(.ctLaplaceCheckedLoglik(fit, check))
  }
  cont <- try(do.call(module$ctsem_laplace_continuation,
    c(list(.ctJuliaObjective(fit), .ctJuliaNumericVector(est)),
      .ctLaplaceContinuationArgs(control,
        force = union(union(jump$units, check$carrying), as.integer(force))))),
    silent = TRUE)
  # The engine's reason, which is what tells an allocation it refused from a
  # point the model cannot evaluate.
  if (inherits(cont, "try-error")) return(failed(paste0(
    "the quadrature could not be evaluated (", .ctLaplaceTryReason(cont), ")")))
  start <- get(module$ctsem_laplace_continuation_info(cont))
  # `loglik_laplace` is the Laplace objective's log likelihood at the point the
  # correction starts from, from the placement's own Laplace terms.
  record <- list(method = "quadrature", status = "exact", applied = FALSE,
    nodes = as.integer(start$nodes), tolerance = as.numeric(start$tolerance),
    screen = as.numeric(start$screen), gap = as.numeric(start$gap),
    laplace_estimate = est, loglik_laplace = sum(as.numeric(start$laplace_units)),
    flagged = as.integer(start$nflagged), units = as.integer(start$nunits),
    rule_failures = as.integer(start$rule_failures),
    lattice = as.integer(start$nlattice))
  record$check <- checkrecord
  # What the objective is known to at the screen; the paths that place again
  # replace it with the final placement's.
  record$error <- .ctLaplaceIntegrationError(start)
  # Wall seconds by stage as each is passed -- the screen, the climb, its
  # Hessian, the certification, the uncertainty redrawn from it -- and `total`
  # when the record is written (`.ctLaplacePlacedRefine()` adds its stages).
  stages <- c(screen = seconds())
  timed <- function() c(stages, total = seconds())
  since <- function(from) proc.time()[["elapsed"]] - from
  if (!is.finite(record$screen)) {
    return(failed("the quadrature was not finite at the estimate"))
  }
  # Passed: Laplace is exact here to
  # the tolerance, and the fit is left alone to the bit. Not at a jump: the
  # screen says the hybrid agrees with Laplace at the point, which is no
  # optimum of either (round 9's jump point passed the screen with a gradient
  # of 2.5e5), and the climb is what leaves it. Nor where a shift check found
  # a move to make, this call's or the fit's whose units are forced (`force`,
  # as a refinement asked for after the fit passes them): the screen reads
  # values, the check the move.
  if (is.null(jump) && is.null(check) && !length(force) &&
      record$screen <= record$tolerance) {
    record$seconds <- timed()
    fit$laplace$correction <- record
    return(fit)
  }
  # The quadrature log likelihood wherever the screen found a gap, as the step
  # correction reports it, whether or not anything moves.
  report_quadrature <- function(fit, info) {
    units <- as.numeric(info$quadrature_units)
    if (!all(is.finite(units))) return(fit)
    fit$estimate$loglik_laplace <- record$loglik_laplace
    fit$estimate$loglik <- sum(units)
    fit$estimate$logposterior <- as.numeric(info$quadrature)
    subjects <- as.numeric(info$quadrature_subjects)
    if (length(subjects) == length(fit$estimate$subject_loglik) &&
        all(is.finite(subjects))) fit$estimate$subject_loglik <- subjects
    fit$estimate$loglik_method <- "quadrature"
    fit
  }
  # The rules placed at every evaluation and one objective climbed from the
  # estimate (`.ctLaplacePlacedRefine()`); asked to stay (`stay = TRUE`: a fit
  # already refined, or one a caller wants left where it is), the rules placed
  # at the estimate, its Hessian and the uncertainty drawn there.
  .ctLaplacePlacedRefine(fit, module, cont, est, record, control,
    tol = .ctBackendGapTolerance(fit), stay = isTRUE(control$stay), chunks = chunks,
    verbose = verbose, sink = sink, method = method,
    uncertaintycontrol = uncertaintycontrol, report = report_quadrature,
    timed = timed)
}

# Each unit's bound at a variational fit's estimate, from the approximations
# the objective holds (the fit's: `.ctJuliaObjective()` restores them for a
# stored fit in a new session), nothing kept;
# NULL for any other fit or where the bound cannot be evaluated.
.ctVariationalUnitBounds <- function(fit) {
  if (!.ctBackendVariational(fit$model_spec)) return(NULL)
  r <- tryCatch(.ctJuliaGet(.ctJuliaCall("ContinuousTimeSEM.ctsem_variational_evaluate",
    .ctJuliaObjective(fit), .ctJuliaNumericVector(as.numeric(fit$estimate$raw)),
    gradient = FALSE, keep = FALSE)), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  as.numeric(r$unit_loglik)
}

# Whether a variational fit climbs the refined objective from the bound's
# maximum: some parameter's step (`shift`, in standard errors) at least `bar`
# and at least twice the rules' error in it (`noise`). Not where that error
# could not be read.
.ctVariationalClimbs <- function(shift, noise, bar = 0.05) {
  length(noise) == length(shift) && length(shift) > 0L && all(is.finite(noise)) &&
    any(abs(shift) >= pmax(bar, 2 * noise))
}

# A variational fit's estimate against the maximum of the refined objective:
# every unit's random effects by quadrature, each unit's rule placed at its
# mode and curvature at every evaluation (`ctsem_laplace_placed`, the refined
# fit's objective), built once at the variational estimate with every unit on
# the continuation's rule, which meets the value's targets. One value and
# gradient there gives the step that objective's slope implies on the bound's
# Hessian (`coarse`). By default the estimate stays at the bound's maximum
# (Charles, 2026-11-30): only where some parameter's step is `bar` standard
# errors or more and twice the rules' own error in it or more (the slope
# check's measure, `ctsem_laplace_placed_slope`; `noise`) are the rules
# chosen for the slope, as a refined fit chooses them before its climb
# (`ctsem_laplace_placed_rules!`), and the refined objective climbed; else
# the fit keeps the bound's estimate and reports that step. On the affect
# pilot's fit L (830 parameters, 1,324 units) three independent sets of shifts
# of the continuation's rules put the largest step at 1.4, 3.7 and 1.7 se, an
# sd of 1.1-1.4 se on the parameters that moved most, and the rules chosen for
# the slope (2.5 hours at 12 threads) at 2.5, inside that spread: a climb there
# follows the rules' noise (review/VARIATIONAL-hessian-and-posterior-2026-11-27.md,
# parts 16 and 19). Where it climbs, the refined objective is climbed from the
# certified point
# (L-BFGS, its metric the bound's covariance), the bound's slope at the
# climb's end, taken back, becomes a linear term the variational objective
# carries (`ctsem_variational_tilt!`), so that bound plus term is stationary
# there, and a certified stage (`stage(from, hessian, previous)`) forms the
# Hessian there, which a linear term leaves exact. Up to `rounds` times. Only
# the slope along directions the curvature trusts enters the term
# (`.ctLaplaceContinueBasis()`): along a direction without curvature a linear
# term has no maximum to move the fit to.
#
# Before this, rounds set the term from the refined slope at each certified
# point, Anderson-mixed, and a certified stage climbed bound plus term after
# each. They need the bound's curvature to model the refined objective's,
# which on the sign fixture it does not: the refined slope moved against the
# bound's prediction (ratio -0.04), and after five rounds the fit was 2 nats
# below the integral's maximum. On the four bench cells the climb took 3-5
# iterations and one certified stage, ended 0.000-0.008 se from the refined
# objective's maximum by its own slope against the rounds' 0.008-0.042, in the
# same or less time (scripts/vgq-2026-11/vclimb_compare.R; on the
# continuation's rules, chosen for the value, two of the four reported
# integrals 0.1-0.2 nats from their refined fits' and now within 0.03).
#
# Returns NULL where the refined objective could not be built, else the
# climbs taken, the last stage's `result` and `correction` where any was, the
# term, the step on the continuation's rules and the rules' error in it by
# parameter (`coarse`, `noise`, NULL where the step was under `bar`), whether
# the fit climbed (`climbed`), the step before and after each climb (the
# coarse step alone where it did not), along each climb's move the
# ratio of the refined objective's change in slope to the bound's prediction
# (`curvature`: one where the bound's Hessian, which gives the fit's standard
# errors, models the refined objective there), the units whose rules the
# choice raised, the last climb's iterations and how far its stage moved from
# its end (`climb`), the units that took the bending family at each climb's
# end (`bent`), why the last round was not kept where it was not
# (`refused`: "saddle" where the bound is not concave at the climb's end,
# "moved" where the stage left it, "gradient" or "hessian" where either could
# not be had there), and the refined objective's integral and error at the
# end (`quadrature`), which the fit reports (`.ctVariationalLoglik()`), its
# `se` from the slope check.
.ctVariationalScoreRounds <- function(model_spec, result, correction, stage, cores,
  bar = 0.05, rounds = 3L, control = .ctLaplaceContinueDefaults,
  tol = .ctBackendDefaultGapTol()) {
  hessian <- correction$hessian
  if (!is.matrix(hessian) || !all(is.finite(hessian))) return(NULL)
  npar <- nrow(hessian)
  module <- .ctJuliaModule(model_spec$project)
  handle <- function(spec) structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  objective <- .ctJuliaObjective(handle(model_spec))
  # Zeros for none: an empty vector does not cross the bridge.
  settilt <- function(value) .ctJuliaCall("ContinuousTimeSEM.ctsem_variational_tilt!",
    objective, .ctJuliaNumericVector(value))
  x <- as.numeric(result$minimizer)[seq_len(npar)]
  # The refined objective, on the Laplace objective the bound is built on.
  plain <- model_spec
  plain$laplace$variational <- NULL
  placed <- tryCatch({
    cont <- .ctBackendWithMaxChunks(cores, do.call(module$ctsem_laplace_continuation,
      c(list(.ctJuliaObjective(handle(plain)), .ctJuliaNumericVector(x)),
        .ctLaplaceContinuationArgs(control, force = seq_len(.ctJuliaUnits(plain))))))
    module$ctsem_laplace_placed(cont)
  }, error = function(e) NULL)
  if (is.null(placed)) return(NULL)
  at <- function(x) {
    r <- .ctJuliaGet(.ctBackendWithMaxChunks(cores, module$ctsem_laplace_placed_evaluate(
      placed, .ctJuliaNumericVector(x), gradient = TRUE)))
    list(value = as.numeric(r$value), slope = as.numeric(r$gradient)[seq_len(npar)])
  }
  # The directions the curvature trusts, in their widths: the step a slope
  # implies is `project %*% slope / width`.
  frame <- function(hessian) {
    basis <- .ctLaplaceContinueBasis(hessian)
    if (is.null(basis)) return(NULL)
    B <- basis$basis
    width <- sqrt(rowSums(B^2))
    held <- !is.finite(width) | width <= 1e-8 * max(width[is.finite(width)], 0)
    width[held] <- 1
    project <- B %*% t(B)
    project[held, ] <- 0
    list(width = width, held = held, project = project)
  }
  tilt <- rep(0, npar)
  steps <- numeric()
  curvature <- numeric()
  worst <- NA_integer_
  taken <- 0L
  climb <- NULL
  before <- NULL
  bent <- integer()
  refused <- NA_character_
  coarse <- NULL
  noise <- NULL
  coarse_sd <- NA_real_
  climbed <- FALSE
  chosen <- NULL
  f0 <- frame(hessian)
  first <- if (!is.null(f0)) tryCatch(at(x), error = function(e) NULL)
  if (!is.null(first) && all(is.finite(first$slope))) {
    shift0 <- as.numeric(f0$project %*% first$slope) / f0$width
    coarse <- max(abs(shift0))
    steps <- coarse
    worst <- which.max(abs(shift0))
    if (coarse >= bar) {
      check <- tryCatch(.ctJuliaGet(.ctBackendWithMaxChunks(cores, .ctJuliaCall(
        "ContinuousTimeSEM.ctsem_laplace_placed_slope", placed, .ctJuliaNumericVector(x),
        hessian))), error = function(e) NULL)
      noise <- as.numeric(check$measure)
      coarse_sd <- as.numeric(.ctJuliaOr(check$sd, NA_real_))
      climbed <- .ctVariationalClimbs(shift0, noise, bar)
    }
  }
  if (climbed) {
    steps <- numeric()
    chosen <- tryCatch(.ctJuliaGet(.ctBackendWithMaxChunks(cores, .ctJuliaCall(
      "ContinuousTimeSEM.ctsem_laplace_placed_rules!", placed, .ctJuliaNumericVector(x),
      hessian))), error = function(e) NULL)
  }
  while (climbed) {
    f <- frame(hessian)
    if (is.null(f)) break
    width <- f$width
    held <- f$held
    project <- f$project
    here <- tryCatch(at(x), error = function(e) list(value = NA_real_, slope = NA_real_))
    slope <- here$slope
    if (!all(is.finite(slope))) break
    if (!is.null(before)) {
      move <- x - before$x
      predicted <- sum(move * as.numeric(before$hessian %*% move))
      curvature <- c(curvature, if (abs(predicted) > 0)
        sum(move * (slope - before$slope)) / predicted else NA_real_)
    }
    # At the certified point the bound plus term has no slope, so the refined
    # objective's is where the two disagree; the step it takes on the
    # curvature, in its widths.
    shift <- as.numeric(project %*% slope) / width
    steps <- c(steps, max(abs(shift)))
    worst <- which.max(abs(shift))
    if (max(abs(shift)) < bar || taken >= rounds) break
    climbargs <- list(placed, .ctJuliaNumericVector(x), maxiter = 1000L,
      gap_tol = tol, converge_tol = tol, newton = FALSE)
    inverse <- .ctBackendResumeInverse(list(hessian = hessian))
    if (!is.null(inverse)) climbargs$lbfgs_inverse <- inverse
    up <- tryCatch(.ctJuliaGet(.ctBackendWithMaxChunks(cores,
      do.call(module$ctsem_laplace_placed_optimize, climbargs))),
      error = function(e) NULL)
    xs <- as.numeric(up$minimizer)[seq_len(npar)]
    if (length(xs) != npar || !all(is.finite(xs))) break
    previous <- tilt
    settilt(rep(0, npar))
    # Each unit takes the family a run takes where it stops
    # (`ctsem_variational_choose!`) here, before the term is set: the stage
    # stops at once, and a unit moved on to the bending family there would
    # leave the term set for the families before. A round not kept puts the
    # bound's state back as it was (`.ctJuliaVariationalSnapshot()`), families
    # included.
    kept <- .ctJuliaVariationalSnapshot(model_spec)
    refuse <- function() {
      settilt(previous)
      .ctJuliaVariationalRestore(model_spec, kept)
    }
    took <- tryCatch(.ctJuliaGet(.ctBackendWithMaxChunks(cores, .ctJuliaCall(
      "ContinuousTimeSEM.ctsem_variational_choose!", objective,
      .ctJuliaNumericVector(xs)))), error = function(e) NULL)
    bent <- c(bent, as.integer(.ctJuliaOr(took$units, NA_integer_)))
    g <- tryCatch(as.numeric(.ctJuliaGet(.ctBackendWithMaxChunks(cores,
      module$ctsem_variational_evaluate(objective, .ctJuliaNumericVector(xs),
        gradient = TRUE, keep = FALSE)))$gradient)[seq_len(npar)],
      error = function(e) NULL)
    if (length(g) != npar || !all(is.finite(g))) {
      refused <- "gradient"
      refuse()
      break
    }
    tilt <- -g
    tilt[held] <- 0
    settilt(tilt)
    # The term is linear, so the bound's Hessian here is the bound plus term's,
    # and the point is a maximum of it only where the bound is concave here.
    # Where the bound rises along a direction the point is a saddle, which the
    # stage's finish leaves along that direction: on the hc-wellbeing life
    # satisfaction fit (8,446 units, the climb's end a median 1.1 and at most
    # 6.1 of the bound's standard errors from its maximum) the bound rose at
    # 42 along a direction mostly eta's auto-effect, intercept and diffusion,
    # and the stage climbed bound plus term 6,000 nats into explosive dynamics
    # (scripts/vgq-2026-11/vtilt_hess.R, vtilt_stage.R). Nor does the bound's
    # curvature give standard errors there, so the round is not kept and the
    # estimate stays the bound's, the step its slope implies reported beside
    # it (`steps`).
    curve <- .ctBackendWithMaxChunks(cores, .ctBackendHessianAt(model_spec, xs))
    split <- if (is.matrix(curve) && all(is.finite(curve)))
      .ctBackendInformationSplit(curve)
    if (is.null(split) || any(split$negative)) {
      refused <- if (is.null(split)) "hessian" else "saddle"
      tilt <- previous
      refuse()
      break
    }
    next_correction <- tryCatch(stage(xs, curve, result), error = function(e) NULL)
    # The stage holds the bound plus term at its stationary point here; one
    # that ends a standard error or more from it has climbed the term, not the
    # integral, and the round is not kept.
    if (is.null(next_correction$result) ||
        !all(is.finite(as.numeric(next_correction$result$minimizer))) ||
        max(abs(as.numeric(next_correction$result$minimizer)[seq_len(npar)] - xs) /
          width) >= 1) {
      refused <- "moved"
      tilt <- previous
      refuse()
      break
    }
    before <- list(x = x, slope = slope, hessian = hessian)
    correction <- next_correction
    result <- correction$result
    x <- as.numeric(result$minimizer)[seq_len(npar)]
    if (is.matrix(correction$hessian) && all(is.finite(correction$hessian)))
      hessian <- correction$hessian
    taken <- taken + 1L
    climb <- list(iterations = as.integer(up$iterations), converged = isTRUE(up$converged),
      stop = as.character(.ctJuliaOr(up$stop_reason, NA_character_)),
      moved = max(abs(x - xs) / width))
  }
  if (taken == 0L) settilt(rep(0, npar))
  # How far the rules' error can move the estimate, in its standard errors, as
  # a refined fit's slope check states it at its end; at the start's point the
  # choice's own check, or the continuation's rules' where it did not climb.
  slope_sd <- if (taken == 0L) {
    if (climbed) as.numeric(.ctJuliaOr(chosen$slope_sd, NA_real_)) else coarse_sd
  } else
    tryCatch(as.numeric(.ctJuliaGet(.ctBackendWithMaxChunks(cores, .ctJuliaCall(
      "ContinuousTimeSEM.ctsem_laplace_placed_slope", placed, .ctJuliaNumericVector(x),
      hessian)))$sd), error = function(e) NA_real_)
  quadrature <- tryCatch({
    q <- .ctJuliaGet(.ctBackendWithMaxChunks(cores,
      module$ctsem_laplace_placed_quadrature(placed, .ctJuliaNumericVector(x))))
    e <- .ctJuliaGet(module$ctsem_laplace_placed_error(placed))
    list(at = x, value = as.numeric(q$value), units = as.numeric(q$unit_loglik),
      subjects = as.numeric(q$subject_loglik),
      error = .ctLaplaceIntegrationError(e, slope_sd))
  }, error = function(e) NULL)
  list(rounds = taken, result = if (taken > 0L) result,
    correction = if (taken > 0L) correction, tilt = if (taken > 0L) tilt,
    steps = steps, curvature = curvature, worst = worst, quadrature = quadrature,
    raised = as.integer(.ctJuliaOr(chosen$raised, NA_integer_)), climb = climb,
    bent = bent, refused = refused, coarse = coarse, noise = noise, climbed = climbed)
}

# A variational fit's log likelihood (`intoverpop = 'variational'`): the
# random-effects check's integral at the estimate (`.ctLaplaceShiftCheck()` on
# the Laplace objective underneath), which integrates every unit whatever its
# width or nesting, with its standard error and the expansion's bound, as a
# checked Laplace fit reports its own (`.ctLaplaceCheckedLoglik()`); and on
# each unit at least the unit's bound, which the integral is above wherever
# the draws do not miss its mass (`.ctLaplaceCheckIntegral()`'s `floor`). The bound
# the optimiser maximised is kept as `loglik_lowerbound`, which
# `.ctFitOptimisedLoglik()` reads. Where the fit has a Hessian the check also
# steps from the estimate towards the integral's maximum, as it does on a
# Laplace fit: kept in `fit$variational$check`, and said where it is resolved
# over its bar (`.ctVariationalShiftMessage()`).
.ctVariationalLoglik <- function(fit, cores, draws = 128L, seeds = 1:4,
  quiet = FALSE) {
  # Where the fit's rounds left the refined objective's integral at this
  # estimate (`.ctVariationalScoreRounds()`), that, the integral the estimate
  # maximises, with its error as a refined fit states it: the draws' part as
  # the standard error, the rules' and the screen's as the bound. The step
  # its slope implied after the last round is kept beside it.
  rounds <- fit$variational$rounds
  quadrature <- rounds$quadrature
  if (!is.null(quadrature) && length(quadrature$at) == length(fit$estimate$raw) &&
      isTRUE(max(abs(quadrature$at - fit$estimate$raw)) < 1e-10) &&
      all(is.finite(quadrature$units))) {
    bound <- as.numeric(fit$estimate$loglik)
    value <- sum(quadrature$units)
    fit$estimate$loglik_lowerbound <- bound
    fit$estimate$loglik <- value
    if (!is.null(fit$estimate$logposterior))
      fit$estimate$logposterior <- as.numeric(fit$estimate$logposterior) + value - bound
    fit$estimate$loglik_se <- as.numeric(quadrature$error$draws)
    fit$estimate$loglik_bound <- sum(as.numeric(quadrature$error[c("nodes", "residual")]),
      na.rm = TRUE)
    if (length(quadrature$subjects) == length(fit$estimate$subject_loglik))
      fit$estimate$subject_loglik <- quadrature$subjects
    fit$estimate$loglik_method <- "variational"
    last <- rounds$steps[length(rounds$steps)]
    # Where the fit stayed at the bound's maximum, the rules' own error in the
    # step along its largest coordinate; a step within twice it is said, not
    # warned of.
    noise <- if (!isTRUE(rounds$climbed) && length(rounds$noise) >= rounds$worst)
      rounds$noise[rounds$worst] else NA_real_
    if (isTRUE(last >= .ctLaplaceContinueDefaults$material)) {
      said <- .ctVariationalShiftMessage(last, .ctBackendRawParameterNames(fit,
        length(fit$estimate$raw))[rounds$worst], noise)
      past <- !is.finite(noise) || last >= 2 * noise
      if (!quiet) if (last >= 1 && past) warning(said, call. = FALSE) else message(said)
    }
    return(fit)
  }
  check <- .ctBackendWithMaxChunks(cores, .ctLaplaceShiftCheck(fit, draws = draws,
    seeds = seeds, shiftless = TRUE, carriers = FALSE,
    floor = .ctVariationalUnitBounds(fit)))
  if (is.null(check)) stop("the check scored every unit at fewer than two seeds")
  units <- check$laplace_units + check$unit_gap
  value <- sum(units)
  if (!is.finite(value)) stop("its value is not finite")
  bound <- as.numeric(fit$estimate$loglik)
  fit$estimate$loglik_lowerbound <- bound
  fit$estimate$loglik <- value
  if (!is.null(fit$estimate$logposterior))
    fit$estimate$logposterior <- as.numeric(fit$estimate$logposterior) + value - bound
  fit$estimate$loglik_se <- as.numeric(check$gap_se)
  fit$estimate$loglik_bound <- as.numeric(check$gap_bound)
  if (length(units) == length(fit$estimate$subject_loglik) && all(is.finite(units)))
    fit$estimate$subject_loglik <- units
  fit$estimate$loglik_method <- "variational"
  if (!is.null(check$shift)) {
    record <- .ctLaplaceShiftRecord(check, fit)
    if (identical(record$status, "flagged")) {
      record$message <- .ctVariationalShiftMessage(record$max_shift, record$worst)
      if (!quiet) {
        if (record$max_shift >= 1) warning(record$message, call. = FALSE) else
          message(record$message)
      }
    }
    fit$variational$check <- record
  }
  fit
}

# How finely a variational fit's interval check solves each unit's
# approximation at its draws (`ctsem_variational_tolerance!`, half the Newton
# decrement), against the fit's own 1e-8. The check reads how the density
# departs from the Hessian's normal to a few hundredths. On gD3, on the same
# draws, 1e-3 took the check from 196 s to 86 s (2 cores) and moved what it
# measures along each direction by at most 0.05, naming the same directions
# (scripts/vrefine-2026-11/vfit_levers.R).
.ctVariationalCheckTolerance <- 1e-3

# Sets the rough tolerance on a variational fit's objective for its interval
# check, where `lpgFunc` is a variational fit's density (its `variational`
# attribute, `.ctBackendLpgFunc()`), and returns a function that puts the
# fit's own back, which may be called more than once. A no-op on any other
# density.
.ctVariationalRoughCheck <- function(lpgFunc, tol = .ctVariationalCheckTolerance) {
  engine <- attr(lpgFunc, "engine")
  if (!isTRUE(attr(lpgFunc, "variational")) || !is.function(engine))
    return(function() invisible(NULL))
  objective <- engine()$objective
  set <- function(value) .ctJuliaCall("ContinuousTimeSEM.ctsem_variational_tolerance!",
    objective, as.numeric(value))
  old <- as.numeric(set(tol))
  function() invisible(set(old))
}

# What a variational fit the check flagged says: how far correcting the
# bound's error would move the estimates, by the same step and the same rule
# for message or warning as a Laplace fit's (`.ctLaplaceShiftMessage()`), the
# integration error in that step where it was measured (`noise`), and the
# calls that refine the estimate and give intervals to report.
.ctVariationalShiftMessage <- function(shift, worst, noise = NA_real_) {
  paste0("Correcting for the variational approximation's error would move some ",
    "estimates by ", if (shift < 1) paste0("about ", format(shift, digits = 2),
      " standard errors") else "a standard error or more", " (most: ", worst, ")",
    if (is.finite(noise)) paste0(", with an integration error of about ",
      format(noise, digits = 2), " standard errors in that move"),
    ". ctFitUncertainty(fit, intoverpop = 'quadrature') refines the estimate, and ",
    "ctFitUncertainty(fit, 'sample', intoverpop = 'none') gives intervals to report.")
}

# A variational fit as the Laplace fit its refinement starts from
# (`ctFitUncertainty(fit, intoverpop = 'quadrature')`,
# `.ctBackendUncertaintyQuadrature()`). The refined fit is the Laplace
# objective with the flagged units integrated, so it climbs that objective from
# the variational estimate, and the units the random-effects check names
# against Laplace there are flagged whatever the screen says
# (`check$carriers`), as a Laplace fit's own check names them. The check the
# variational fit made for its log likelihood was against its bound
# (`.ctVariationalLoglik()`), which names no units.
.ctVariationalAsLaplace <- function(fit, cores,
  control = .ctLaplaceContinueDefaults) {
  fit$model_spec$laplace$variational <- NULL
  check <- .ctBackendWithMaxChunks(cores, .ctLaplaceShiftCheck(fit,
    draws = as.integer(control$check_draws),
    seeds = seq_len(as.integer(control$check_seeds)),
    bar = as.numeric(control$material), control = control))
  fit$laplace$correction <- list(method = "quadrature", status = "variational",
    applied = FALSE, laplace_estimate = as.numeric(fit$estimate$raw),
    check = .ctLaplaceShiftRecord(check, fit))
  fit
}
