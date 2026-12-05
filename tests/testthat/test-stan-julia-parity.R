# Reuse ctsem's own precompiled generic Stan binary (`stanmodels$ctsm`) when
# `standata$recompile` says it's safe to, exactly the way `ctFit`'s own Stan
# backend decides this (see `stanoptimis.R`: `if(standata$recompile==0)
# smf <- stan_reinitsf(stanmodels$ctsm, standata)`). `recompile` is set in
# `ctFit.R` based on genuine structural requirements -- e.g. any state- or
# TD/TI-dependent calc not already expressible via `JAx[...]` (`ncalcsNoJ`,
# which includes the PARS-substituted-into-DRIFT and nonlinear-DRIFT models
# below) forces it to 1, because those need an analytic Jacobian the generic
# binary's finite-difference fallback doesn't have. An earlier version of
# this file called `stan_reinitsf(stanmodels$ctsm, ...)` unconditionally,
# which happened to work for the simpler models here but silently produced
# `multi_normal_cholesky_lpdf: Location parameter is nan`/`quad_form_sym: A
# is not symmetric, Inf` for the `recompile==1` ones -- checking the flag
# `ctFit` itself computes, instead of reimplementing (badly) a guess at when
# reuse is safe, is what actually fixes that.
#
# A compiled program is cached by its text, so data sets that share a model
# share its compile.
#
# Every test here puts julia on stan's filter (`local_julia_ekf()`): a random
# drift carried as a state makes the drift's Jacobian read the state, where
# julia takes the midpoint step and stan the single one.
.parity_stan_cache <- new.env(parent = emptyenv())

# Tiered, because the tiers differ by orders of magnitude in cost. A model with
# `recompile == 0` reuses the precompiled binary and costs seconds. One with
# `recompile == 1` compiles C++ at test time: about five minutes on a Linux box,
# 15 to 25 on Windows, per distinct program. So it runs under
# `skip_unless_slow()` (`CTSEM_SLOW_TESTS=true`), which julia-tests' weekly
# run sets, and by hand before a release or a change to the generated program.
# A gate of this file's own, which nothing set, let that tier fail unseen.
#
# Keep the compiled tier to what the precompiled binary cannot express -- a
# PARS reference or an expression in a cell -- and to one program: a random
# effect on any cell, or a partly missing row, runs in seconds on the binary.

.compiled_stan_fit <- function(stan_spec) {
  if (identical(stan_spec$standata$recompile, 0L)) {
    return(ctsem:::stan_reinitsf(ctsem:::stanmodels$ctsm, stan_spec$standata))
  }
  skip_unless_slow("compiling a stan program for this model")
  key <- digest::digest(stan_spec$stanmodeltext)
  if (!exists(key, envir = .parity_stan_cache, inherits = FALSE)) {
    assign(key, rstan::stan_model(model_code = stan_spec$stanmodeltext), envir = .parity_stan_cache)
  }
  ctsem:::stan_reinitsf(get(key, envir = .parity_stan_cache, inherits = FALSE), stan_spec$standata)
}

test_that("Stan and Julia agree for a linear likelihood", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  model <- ctModel(type = "ct", LAMBDA = diag(1), DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix(.2, 1, 1), MANIFESTVAR = matrix(.1, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1), T0MEANS = matrix(0, 1, 1))
  data <- data.frame(id = rep(1:2, each = 3), time = rep(c(0, .5, 1.5), 2),
    Y1 = c(0, .1, .2, .1, 0, -.1))
  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  stan_fit <- .compiled_stan_fit(stan_spec)
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE))
  raw <- -.7

  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)
  expect_equal(as.numeric(julia_value$value), as.numeric(stan_value), tolerance = 1e-8)
  expect_equal(as.numeric(julia_value$gradient), as.numeric(attributes(stan_value)$gradient), tolerance = 1e-7)
})

test_that("Stan refreshes the discrete diffusion when only DIFFUSION differs between subjects", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # A shared DRIFT and a DIFFUSION with a TI effect, at equal intervals: a
  # subject's first interval equals the previous subject's last, so only the
  # DIFFUSION triggers say the discrete covariance is stale. Gated on the
  # drift's alone, stan kept the previous subject's, and its value moved with
  # the order of the subjects. With one predictor both backends lay the TI
  # effects out by parameter, so one raw vector serves both.
  model <- ctModel(type = "ct", n.latent = 2, n.manifest = 2, LAMBDA = diag(2),
    n.TIpred = 1, TIpredNames = "grp", tipredDefault = FALSE,
    DRIFT = matrix(c("d11", "d21", "d12", "d22"), 2, 2),
    DIFFUSION = matrix(c("q11||||grp", "q21", 0, "q22||||grp"), 2, 2),
    MANIFESTVAR = diag(.3, 2), MANIFESTMEANS = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1), T0VAR = diag(2), CINT = matrix(0, 2, 1))
  data <- data.frame(id = rep(1:4, each = 4), time = rep(0:3, 4),
    Y1 = sin(1:16), Y2 = cos(.7 * (1:16)), grp = rep(c(0, 1, 0, 1), each = 4))
  reversed <- data
  reversed$id <- 5 - reversed$id
  reversed <- reversed[order(reversed$id, reversed$time), ]
  raw <- c(-.5, .1, -.1, -.7, -.2, .1, .3, .6, -.5)

  stan_value <- function(d) {
    spec <- suppressMessages(ctFit(d, model, backend = "stan", fit = FALSE, priors = FALSE))
    rstan::log_prob(.compiled_stan_fit(spec), upars = raw, adjust_transform = FALSE,
      gradient = TRUE)
  }
  forward <- stan_value(data)
  backward <- stan_value(reversed)
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE))
  julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)

  expect_equal(as.numeric(backward), as.numeric(forward), tolerance = 1e-10)
  expect_equal(as.numeric(julia_value$value), as.numeric(forward), tolerance = 1e-8)
  expect_equal(as.numeric(julia_value$gradient), as.numeric(attributes(forward)$gradient),
    tolerance = 1e-7)
})

test_that("Stan and Julia agree for a discrete-time model with augmented random effects", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # Every other test in this file is `type = "ct"`, and that is how a
  # discrete-time defect survived: the engine's one-step form
  # (`_compute_one_step_form!`) formed the local affine offset over every
  # state instead of only the diffusing ones. In continuous time that is
  # harmless, because DRIFT and JAx agree (both zero) on the static
  # coordinates a random effect augments the state with. In discrete time
  # `ctJacobian()` puts 1 on JAx's augmented diagonal -- a static state
  # carries forward one whole step -- while the DRIFT the engine holds stays
  # padded with zeros there, so the offset came out as `-x[i]` and cancelled
  # the state: every random-effect coordinate was zeroed at every step, and a
  # subject's intercept deviation applied to the first transition only.
  #
  # On the tutorial handbook's two-variable ESM model that moved the
  # autoregression from .71 to .99 and the intercept from -.01 to -.55, with
  # nothing failing: a near-unit root absorbing the individual differences in
  # level the augmented intercept could no longer carry.
  #
  # T0MEANS and CINT are `indvarying` by default, so the plain specification
  # below is the one a user writes -- 13 population means, 4 population SDs
  # and 6 population correlations.
  model <- suppressMessages(ctModel(
    type = "dt", n.latent = 2, LAMBDA = diag(2),
    DRIFT = matrix(c("d11", "d12", "d21", "d22"), 2, 2, byrow = TRUE),
    DIFFUSION = matrix(c("diff11", 0, "diff21", "diff22"), 2, 2, byrow = TRUE),
    MANIFESTVAR = matrix(c("merr1", 0, 0, "merr2"), 2, 2, byrow = TRUE),
    MANIFESTMEANS = matrix(0, 2, 1),
    CINT = matrix(c("cint1", "cint2"), 2, 1),
    T0MEANS = matrix(c("t0m1", "t0m2"), 2, 1)))
  set.seed(11)
  data <- data.frame(id = rep(1:3, each = 5),
    time = rep(c(0, .125, .25, .5, 1), 3),
    Y1 = rnorm(15), Y2 = rnorm(15))
  data$Y2[4] <- NA

  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  stan_fit <- .compiled_stan_fit(stan_spec)
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE, intoverpop = "augmented"))

  # The augmentation is what this test is about, so assert it happened rather
  # than silently checking parity on a two-state model.
  expect_equal(julia_spec$nlatent_augmented, 4L)
  npar <- rstan::get_num_upars(stan_fit)
  expect_equal(npar, 23L)

  set.seed(5)
  raw <- rnorm(npar, 0, .3)
  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  # Both gradient methods: the reverse pass has its own copy of the one-step
  # form (`_reverse_predict_discrete!`) and had the same defect.
  forward <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE, gradient_method = "forward")
  adjoint <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE, gradient_method = "adjoint")

  expect_equal(as.numeric(forward$value), as.numeric(stan_value), tolerance = 1e-8)
  expect_equal(as.numeric(forward$gradient), as.numeric(attributes(stan_value)$gradient),
    tolerance = 1e-7)
  expect_equal(as.numeric(adjoint$gradient), as.numeric(attributes(stan_value)$gradient),
    tolerance = 1e-7)
})

test_that("Stan and Julia agree for a latent with no diffusion of its own", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # Two sub-blocks of the state appear in the continuous form and conflating
  # them was a bug:
  #
  #   derrind    the states with their own diffusion, grown through JAx
  #              coupling (`.ctJuliaDerrind`). The Lyapunov solve lives here.
  #   1:nlatent  everything that is not a static random-effect carrier. The
  #              intercept solve and the affine offset live here.
  #
  # They coincide for every other model in this file, because a full DIFFUSION
  # makes every latent diffusion-reachable -- which is why using the first for
  # the second passed the whole suite. Latent 2 below has a zero DIFFUSION row
  # and column and no coupling to latent 1, so derrind excludes it, and the
  # affine offset is NOT zero on its row: `cint2` left the likelihood
  # altogether, with a gradient of exactly zero, so the optimiser held it at
  # its starting value and the summary reported that as an estimate. 1745 log
  # posterior units on this model.
  #
  # `drift22` came out wrong too, not just `cint2`: the predicted mean for the
  # indicator loading on latent 2 was wrong, so everything touching that state
  # was. Both are checked.
  #
  # Run in both time bases. The discrete form has no solve and so needs no
  # index set at all -- it runs over every row -- but it was briefly given the
  # same wrong one, so it is pinned here as well.
  for (type in c("ct", "dt")) {
    model <- suppressWarnings(suppressMessages(ctModel(
      type = type, n.latent = 2, LAMBDA = diag(2),
      DRIFT = matrix(c("drift11", 0, 0, "drift22"), 2, 2, byrow = TRUE),
      DIFFUSION = matrix(c("diff11", 0, 0, 0), 2, 2, byrow = TRUE),
      MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1),
      T0VAR = diag(2), T0MEANS = matrix(c("t0m1", "t0m2"), 2, 1),
      CINT = matrix(c("cint1", "cint2"), 2, 1))))
    model$pars$indvarying <- FALSE   # keep this about derrind, not augmentation
    set.seed(4)
    data <- data.frame(id = rep(1:3, each = 4), time = rep(c(0, 1, 2, 3), 3),
      Y1 = stats::rnorm(12, 0, .5), Y2 = stats::rnorm(12, 0, .5))

    stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE,
      priors = FALSE))
    stan_fit <- .compiled_stan_fit(stan_spec)
    julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
      priors = FALSE))

    # The premise of the test: derrind really is the smaller set here. Without
    # this the model could quietly become an ordinary one and prove nothing.
    expect_equal(julia_spec$dynamic_state_indices, 1L, info = type)
    expect_equal(julia_spec$nlatent, 2L, info = type)

    npar <- rstan::get_num_upars(stan_fit)
    set.seed(9)
    raw <- stats::rnorm(npar, 0, .3)
    stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE,
      gradient = TRUE)
    stan_grad <- as.numeric(attributes(stan_value)$gradient)
    forward <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE, gradient_method = "forward")
    adjoint <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE, gradient_method = "adjoint")

    # Relative, because this raw vector puts the model somewhere stiff: the
    # gradient entries run to 5e4, so 1e-7 relative is ~5e-3 absolute and is
    # accumulated floating point, not a difference in the model. Pre-fix the gap
    # was 1745 on the value and the whole of one gradient entry.
    expect_equal(as.numeric(forward$value), as.numeric(stan_value),
      tolerance = 1e-7, info = type)
    expect_equal(as.numeric(forward$gradient), stan_grad, tolerance = 1e-7, info = type)
    expect_equal(as.numeric(adjoint$gradient), stan_grad, tolerance = 1e-7, info = type)

    # The two entries the defect actually moved, named so a failure says which.
    which_cint2 <- which(julia_spec$parameter_table$param %in% "cint2")[1L]
    par_cint2 <- julia_spec$parameter_table$parnumber[which_cint2]
    expect_false(isTRUE(all.equal(as.numeric(adjoint$gradient)[par_cint2], 0)),
      info = type)
  }
})

test_that("Stan and Julia agree for a row with partial (not total) missingness", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # This exercises _ekf_update_observed!()'s partial-observation branch (some,
  # but not all, manifest variables observed in a row) -- the branch that
  # previously double-applied S^{-1} in the Kalman gain state update
  # (`gain * (factor \ innovation)` instead of `gain * innovation`), which the
  # other parity tests here never reached because their rows are always fully
  # observed or fully missing. The engine's gradient tests reach the branch,
  # but a wrong value with a consistent gradient passes them. The random
  # effect on the drift, carried as a state, makes the state wider than the
  # observation; on a cell rather than through PARS it runs on the
  # precompiled program, so this runs in every suite.
  model <- suppressWarnings(ctModel(
    type = "ct", n.latent = 2, LAMBDA = diag(2),
    DRIFT = matrix(c("d11", "cross||TRUE", "d21", "d22"), 2, 2, byrow = TRUE),
    DIFFUSION = diag(c(.2, .15)), MANIFESTVAR = diag(c(.1, .1)),
    MANIFESTMEANS = matrix(0, 2, 1), T0VAR = diag(2), T0MEANS = matrix(0, 2, 1)
  ))
  data <- data.frame(id = rep(1:2, each = 3), time = rep(c(0, .5, 1.5), 2),
    Y1 = c(0, .1, .2, .1, 0, -.1), Y2 = c(0, -.1, .1, .2, NA, 0))
  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  expect_identical(stan_spec$standata$recompile, 0L)
  stan_fit <- .compiled_stan_fit(stan_spec)
  # Stan carries the effect as a state; julia's default when optimising is
  # the Laplace route, a different integral for an effect on the drift.
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE, intoverpop = "augmented"))
  raw <- c(-1, .1, -1, .2, -.4)
  expect_equal(rstan::get_num_upars(stan_fit), length(raw))

  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)
  expect_equal(as.numeric(julia_value$value), as.numeric(stan_value), tolerance = 1e-8)
  expect_equal(as.numeric(julia_value$gradient), as.numeric(attributes(stan_value)$gradient), tolerance = 1e-7)
})

test_that("Stan and Julia agree where cells read the state and predictors", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # The one model here that needs a stan program of its own, so it carries
  # everything that needs one: a random effect reached through PARS and
  # carried as a state, a drift cell reading that state, eta1 and a TD
  # predictor, a TI effect, and a loading reading eta1 and the predictor.
  # The partly missing row exercises `_ekf_masked_update_step!`, which takes
  # the innovation from LAMBDA and the covariance from its Jacobian. The two
  # coincide for an item whose loading is fixed, so the row drops Y1 and keeps
  # Y2, whose loading reads the state: dropping Y2 tested nothing of this.
  model <- suppressWarnings(ctModel(
    type = "ct", n.latent = 2,
    LAMBDA = matrix(c("1", "0", "1 + .1 * eta1 + .05 * dose", "1"), 2, 2, byrow = TRUE),
    PARS = matrix("cross||TRUE", 1, 1),
    DRIFT = matrix(c(
      "d11", "PARS[1,1] * (1 + .05 * eta1 + .02 * dose)",
      "d21", "d22"
    ), 2, 2, byrow = TRUE),
    DIFFUSION = diag(c(.2, .15)), MANIFESTVAR = diag(c(.1, .1)),
    MANIFESTMEANS = matrix(0, 2, 1), T0VAR = diag(2), T0MEANS = matrix(0, 2, 1),
    n.TDpred = 1, TDpredNames = "dose", TDPREDEFFECT = matrix(c("impulse", 0), 2, 1),
    n.TIpred = 1, TIpredNames = "group", tipredDefault = FALSE
  ))
  model$pars$group_effect[model$pars$param == "d11"] <- TRUE
  data <- data.frame(
    id = rep(1:2, each = 3), time = rep(c(0, .5, 1.5), 2),
    Y1 = c(0, NA, .2, .1, 0, -.1), Y2 = c(0, -.1, .1, .2, .1, 0),
    dose = c(0, 1, 0, 1, 0, 1), group = rep(c(-.5, .75), each = 3)
  )
  # The predictors at zero drop their terms out, so a failure here and not
  # below is in how a cell reads a predictor. Same program, no second compile.
  zero_predictors <- data
  zero_predictors$dose <- 0
  zero_predictors$group <- 0
  raw <- c(-1, .1, -1, .1, .2, -.4, .05)

  # Julia on stan's route and filter (`local_julia_ekf()`, above): the effect
  # is a state rather than a Laplace coordinate, and the dynamics and
  # measurement are linearised at the mean rather than predicted by moments
  # and iterated to the mode.
  compare <- function(d) {
    stan_spec <- suppressMessages(ctFit(d, model, backend = "stan", fit = FALSE,
      priors = FALSE, nlcontrol = list(maxtimestep = .25)))
    stan_fit <- .compiled_stan_fit(stan_spec)
    julia_spec <- suppressMessages(ctFit(d, model, backend = "julia", fit = FALSE,
      priors = FALSE, nlcontrol = list(maxtimestep = .25), intoverpop = "augmented"))
    expect_equal(rstan::get_num_upars(stan_fit), length(raw))
    expect_equal(max(c(julia_spec$parameter_table$parnumber,
      julia_spec$ti_effects$coefficient), na.rm = TRUE), length(raw))
    stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE,
      gradient = TRUE)
    julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)
    expect_equal(as.numeric(julia_value$value), as.numeric(stan_value), tolerance = 1e-8)
    expect_equal(as.numeric(julia_value$gradient),
      as.numeric(attributes(stan_value)$gradient), tolerance = 1e-7)
  }
  compare(zero_predictors)
  compare(data)
})

test_that("Stan and Julia agree for a T0MEANS-indvarying population SD with non-unit meanscale", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # Stan builds the population covariance in raw-parameter units, then
  # explicitly rescales each indvarying T0MEANS row/column by that parameter's
  # `multiplier*meanscale` to convert to state-space units before it's used as
  # a covariance (ctModelWriter.R: `T0cov[matsetup[ri,1], ] *= matvalues[ri,2]
  # * matvalues[ri,3]` and the matching column update). T0MEANS/CINT-type
  # custom pars default to meanscale=10 (`.ctModelDefaultFreePar`), so any
  # T0MEANS-indvarying parameter -- like `t0m||TRUE` below -- exercises this.
  # The Julia port originally omitted this rescaling entirely, so its fitted
  # population SD came out ~10x too large relative to Stan's (same maximum
  # likelihood, different raw parameter, since the two backends' unconstrained
  # spaces disagreed) -- this is the model shape that surfaced it, distilled
  # from ctsemTutorial.qmd's individual-differences example.
  model <- suppressWarnings(ctModel(
    type = "ct", n.latent = 1, LAMBDA = matrix(1, 1, 1),
    DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix(.2, 1, 1), MANIFESTVAR = matrix(.1, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix("t0m||TRUE", 1, 1)
  ))
  data <- data.frame(id = rep(1:2, each = 3), time = rep(c(0, .5, 1.5), 2),
    Y1 = c(0, .1, .2, .1, 0, -.1))
  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  stan_fit <- .compiled_stan_fit(stan_spec)
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE))
  raw <- c(0.4112875, -0.1694095, 0.1089385)
  expect_equal(rstan::get_num_upars(stan_fit), length(raw))

  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)
  expect_equal(as.numeric(julia_value$value), as.numeric(stan_value), tolerance = 1e-8)
  expect_equal(as.numeric(julia_value$gradient), as.numeric(attributes(stan_value)$gradient), tolerance = 1e-7)
})

test_that("Stan and Julia agree for a moderate-dimensional model mixing both kinds of random effect", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # Distilled from ctsemTutorial.qmd's individual-differences example, which
  # originally crashed Julia outright with a LAPACKException from the
  # Schur-based Lyapunov solver (then LAPACK's `trsyl!`) before
  # `dynamic_state_indices` was fixed in `.ctJuliaAugmentRandomEffects`
  # (ctsem/R/ctJuliaBackend.R), and separately mismatched Stan's T0VAR
  # population SD before the `multiplier*meanscale` rescaling above was
  # added. This model combines *both* kinds of population-varying state that
  # `augmented_indices`/`intoverpopindvaryingindex` conflates: two original,
  # still-dynamic states with directly indvarying T0MEANS (`t0a`, `t0b`) and
  # two newly-created static carrier states for non-T0MEANS random effects
  # (`cross21` on DRIFT, `B1`/`B2` on CINT) -- five augmented states total,
  # one more than the `n > 4` threshold that then selected the Schur solver
  # over the small-system `ksolve!` path. If either fix regresses, this either
  # throws (dynamic_state_indices) or the value/gradient checks below fail
  # (meanscale rescaling).
  model <- suppressWarnings(ctModel(
    type = "ct", n.latent = 2, LAMBDA = diag(1, 2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1),
    T0VAR = diag(2),
    T0MEANS = c("t0a||TRUE", "t0b||TRUE"),
    CINT = c("B1||TRUE", "B2||TRUE"),
    DRIFT = matrix(c("auto1", "cross21||TRUE", "cross21||TRUE", "auto2"), 2, 2, byrow = TRUE),
    DIFFUSION = diag(c(.2, .15))
  ))
  data <- data.frame(id = rep(1:2, each = 3), time = rep(c(0, .5, 1.5), 2),
    Y1 = c(0, .1, .2, .1, 0, -.1), Y2 = c(0, -.1, .1, .2, .1, 0))
  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  stan_fit <- .compiled_stan_fit(stan_spec)
  # Augmented by name: the comparison is with stan's augmented layout, and
  # 'auto' takes laplace for this model's random DRIFT.
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE, intoverpop = "augmented"))
  expect_equal(julia_spec$nlatent_augmented, 5L)
  expect_equal(julia_spec$dynamic_state_indices, 1:2)

  raw <- c(0.6861741, -0.3590315, -0.2082878, -0.1236879, -0.291202, -0.284184,
    0.2244418, -0.03508657, 0.04579729, 0.6569934, 0.1070959, 0.8150255,
    0.6844356, 0.09720616, 0.5688201, 0.1403042, -0.2681402, -0.09219849,
    -0.001446727, 0.2964492, 0.2519251, 0.2116025)
  expect_equal(rstan::get_num_upars(stan_fit), length(raw))

  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)
  expect_equal(as.numeric(julia_value$value), as.numeric(stan_value), tolerance = 1e-6)
  expect_equal(as.numeric(julia_value$gradient), as.numeric(attributes(stan_value)$gradient), tolerance = 1e-6)
})

test_that("Stan and Julia agree for 3 original (not just augmented) latents", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # The "moderate-dimensional" test above has 5 *augmented* states but only
  # 2 *original* latents -- this checks the core EKF math (matrix-exponential
  # discretization, Lyapunov solve, Kalman recursion) directly at 3+ original
  # latents, fully cross-coupled DRIFT/DIFFUSION/T0VAR, with no indvarying
  # parameters or state-dependent calcs so this isolates dimensionality from
  # the random-effects machinery already covered elsewhere.
  model <- suppressWarnings(ctModel(
    type = "ct", n.latent = 3,
    LAMBDA = matrix(c(
      1, 0, 0,
      0, 1, 0,
      0, "cross32", 1
    ), 3, 3, byrow = TRUE),
    DRIFT = matrix(c(
      "d11", "d12", "d13",
      "d21", "d22", "d23",
      "d31", "d32", "d33"
    ), 3, 3, byrow = TRUE),
    DIFFUSION = matrix(c(
      "diff11", 0, 0,
      "diff21", "diff22", 0,
      "diff31", "diff32", "diff33"
    ), 3, 3, byrow = TRUE),
    MANIFESTVAR = diag(c(.1, .1, .1)),
    MANIFESTMEANS = matrix(0, 3, 1),
    T0VAR = matrix(c(
      "t0v11", 0, 0,
      "t0v21", "t0v22", 0,
      "t0v31", "t0v32", "t0v33"
    ), 3, 3, byrow = TRUE),
    T0MEANS = matrix(0, 3, 1)
  ))
  data <- data.frame(
    id = rep(1:2, each = 4), time = rep(c(0, .5, 1, 1.5), 2),
    Y1 = c(0, .1, .2, .1, 0, -.1, -.05, .05),
    Y2 = c(0, -.1, .1, .2, .1, 0, .1, -.05),
    Y3 = c(0, .05, -.05, .1, -.1, .05, 0, .1)
  )
  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  stan_fit <- .compiled_stan_fit(stan_spec)
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE))
  raw <- c(-0.28858, -0.08775772, 0.07763646, -0.3456396, 0.05873485, 0.009037183,
    0.02562532, 0.3349831, -0.3656572, 0.3802106, -0.2234345, -0.3393656,
    -0.2149075, 0.07579571, 0.04561371, -0.09229693, -0.2859052, -0.1944728,
    0.3672941, 0.05994348, -0.1735451, -0.2826902)
  expect_equal(rstan::get_num_upars(stan_fit), length(raw))

  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  julia_value <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE)
  expect_equal(as.numeric(julia_value$value), as.numeric(stan_value), tolerance = 1e-8)
  expect_equal(as.numeric(julia_value$gradient), as.numeric(attributes(stan_value)$gradient), tolerance = 1e-7)
})

# The combined TD/TI-predictor + both-kinds-of-individual-differences model
# from the "moderate-dimensional" test above -- a CINT with a TI effect and a
# DRIFT cell varying over subjects -- over data simulated with those
# differences, so the maximum is interior and well determined. Six subjects of
# pure noise with five random effects, as this once was, put the
# maximum-likelihood covariance on the singular boundary, where julia's
# correlation bound holds a fit (R/ctCorBound.R) and the stan program does not.
# Simulated by hand and exactly discretised, because ctGenerate's draw stream
# moves under unrelated commits. This model shape has standata$recompile==0,
# so no C++ compile is needed. The seed is set here, so a fit made right after
# calling this draws the same starting values every time.
.parity_optimiser_fixture <- function() {
  model <- suppressWarnings(ctModel(
    type = "ct", n.latent = 2, LAMBDA = diag(1, 2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1),
    T0VAR = diag(2),
    T0MEANS = c("t0a||FALSE", "t0b||FALSE"),
    CINT = c("B1||TRUE", "B2||FALSE"),
    DRIFT = matrix(c("auto1", "cross21||TRUE", "cross21||TRUE", "auto2"), 2, 2, byrow = TRUE),
    DIFFUSION = diag(c(.2, .15)),
    n.TDpred = 1, TDpredNames = "dose", TDPREDEFFECT = matrix(c("impulse", 0), 2, 1),
    n.TIpred = 1, TIpredNames = "group", tipredDefault = FALSE
  ))
  model$pars$group_effect[model$pars$param == "B1"] <- TRUE

  set.seed(21)
  expm <- function(M) {
    e <- eigen(M)
    Re(e$vectors %*% diag(exp(e$values)) %*% solve(e$vectors))
  }
  times <- c(0, .4, 1, 1.7, 2.3, 3.2)
  dose <- rep(c(0, 1), length.out = length(times))
  Q <- diag(c(.2, .15))^2
  data <- data.frame()
  for (i in 1:16) {
    group <- rnorm(1)
    cross <- 0.2 + rnorm(1, 0, 0.15)
    A <- matrix(c(-0.8, cross, cross, -0.6), 2, 2, byrow = TRUE)
    b <- c(0.5 + 0.4 * group + rnorm(1, 0, 0.5), -0.3)
    stationary <- matrix(solve(kronecker(diag(2), A) + kronecker(A, diag(2)), -c(Q)), 2)
    x <- rnorm(2)
    for (j in seq_along(times)) {
      if (j > 1) {
        E <- expm(A * (times[j] - times[j - 1]))
        V <- stationary - E %*% stationary %*% t(E)
        x <- c(E %*% x) + c(solve(A, (E - diag(2)) %*% b)) + c(t(chol(V)) %*% rnorm(2))
      }
      x[1] <- x[1] + 0.8 * dose[j]
      data <- rbind(data, data.frame(id = i, time = times[j],
        Y1 = x[1] + rnorm(1, 0, .1), Y2 = x[2] + rnorm(1, 0, .1),
        dose = dose[j], group = group))
    }
  }
  list(model = model, data = data)
}

# The julia fit of that fixture, made once. `priors = FALSE`, as stan's fits
# below: this compares two implementations of one likelihood. Augmented by
# name: stan has that route only, and 'auto' takes laplace for this model's
# random DRIFT, whose objective is a different function.
.parity_fit_cache <- new.env(parent = emptyenv())
.parity_julia_fit <- function() {
  if (!exists("fit", envir = .parity_fit_cache, inherits = FALSE)) {
    fixture <- .parity_optimiser_fixture()
    assign("fit", suppressWarnings(suppressMessages(ctFit(fixture$data,
      model = fixture$model, backend = "julia", priors = FALSE, verbose = 0,
      intoverpop = "augmented"))), envir = .parity_fit_cache)
  }
  get("fit", envir = .parity_fit_cache, inherits = FALSE)
}

test_that("Stan and Julia's actual optimizers converge to the same fit for TD/TI + individual differences", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # Every other test here checks log_prob/gradient agreement at one fixed
  # raw-parameter point -- necessary but not sufficient: the T0-SD meanscale
  # bug had both backends reach the same maximum likelihood from different raw
  # parameters. This one runs each backend's own optimiser from its own default
  # start and asks for the same point.
  fixture <- .parity_optimiser_fixture()
  jf <- .parity_julia_fit()
  sf <- suppressMessages(ctFit(fixture$data, model = fixture$model,
    backend = "stan", optimcontrol = list(carefulfit = FALSE, stochastic = FALSE),
    optimize = TRUE, verbose = 0, savescores = FALSE, cores = 1))

  cert <- jf$uncertainty$certification
  expect_true(isTRUE(cert$certified),
    info = paste0("status: ", cert$status, " -- ", cert$reason))
  expect_equal(jf$identifiability$nweak, 0)
  expect_equal(-sf$stanfit$optimfit$f, jf$estimate$loglik, tolerance = 1e-6)
  expect_equal(as.numeric(jf$estimate$raw), as.numeric(sf$stanfit$rawest),
    tolerance = 1e-4)

  # And stan's objective at julia's point is julia's, through the log_prob()
  # route the fixed-point tests use.
  stan_spec <- suppressMessages(ctFit(fixture$data, fixture$model, backend = "stan",
    fit = FALSE, priors = FALSE))
  stan_at_julia <- rstan::log_prob(.compiled_stan_fit(stan_spec),
    upars = as.numeric(jf$estimate$raw), adjust_transform = FALSE)
  expect_equal(as.numeric(stan_at_julia), jf$estimate$loglik, tolerance = 1e-6)
})

test_that("Julia's adjoint gradient matches its forward gradient and Stan", {
  skip_without_julia()
  skip_if_not_installed("rstan")
  local_julia_ekf()

  # The Julia-side suite already checks the adjoint against ForwardDiff and
  # finite differences across every model shape
  # (`test_adjoint_gradient_validation.jl`). What this adds is the part only
  # the R side can check: that `gradient_method` actually survives the
  # JuliaConnectoR boundary (R marshals character vectors to Julia `String`,
  # not `Symbol`), and that the adjoint agrees with *Stan* -- the independent
  # ground truth -- and not merely with the other Julia gradient, which shares
  # the same forward filter and so could in principle share a misreading of it.
  model <- ctModel(type = "ct", LAMBDA = diag(2),
    DRIFT = matrix(c("drift11", "drift21", "drift12", "drift22"), 2, 2),
    DIFFUSION = matrix(c("diff11", "diff21", 0, "diff22"), 2, 2),
    MANIFESTVAR = matrix(c(.1, 0, 0, .1), 2, 2),
    MANIFESTMEANS = matrix(c("mm1", "mm2"), 2, 1),
    T0VAR = matrix(c(1, 0, 0, 1), 2, 2), T0MEANS = matrix(c("t0m1", "t0m2"), 2, 1),
    CINT = matrix(c("cint1", 0), 2, 1))
  set.seed(3)
  data <- data.frame(id = rep(1:4, each = 4), time = rep(c(0, .4, 1.1, 2.0), 4),
    Y1 = rnorm(16, 0, .5), Y2 = rnorm(16, 0, .5))

  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE, priors = FALSE))
  stan_fit <- .compiled_stan_fit(stan_spec)
  julia_spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    priors = FALSE, intoverpop = "augmented"))

  npar <- max(c(julia_spec$parameter_table$parnumber,
    julia_spec$ti_effects$coefficient), na.rm = TRUE)
  set.seed(7)
  raw <- rnorm(npar, 0, .3)

  stan_value <- rstan::log_prob(stan_fit, upars = raw, adjust_transform = FALSE, gradient = TRUE)
  forward <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE, gradient_method = "forward")
  adjoint <- ctJuliaEvaluate(julia_spec, raw, gradient = TRUE, gradient_method = "adjoint")

  expect_equal(as.numeric(adjoint$value), as.numeric(forward$value), tolerance = 1e-12)
  expect_equal(as.numeric(adjoint$gradient), as.numeric(forward$gradient), tolerance = 1e-9)
  expect_equal(as.numeric(adjoint$value), as.numeric(stan_value), tolerance = 1e-8)
  expect_equal(as.numeric(adjoint$gradient), as.numeric(attributes(stan_value)$gradient),
    tolerance = 1e-7)
})
