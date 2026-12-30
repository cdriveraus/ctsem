# The refined fit, `ctFit(intoverpop = 'quadrature')` or
# `ctFitUncertainty(fit, intoverpop = 'quadrature')`, and the default's
# random-effects check (`.ctLaplaceContinue()` in
# R/ctBackendLaplaceCorrect.R, laplace_continuation.jl in the engine).
#
# What is pinned here: that a model on which Laplace is exact is left alone to
# the bit; that on a nonlinear one the continuation lands at the optimum of the
# EXACT marginal likelihood -- computed here by a dense grid and maximised by
# Nelder-Mead, sharing nothing with the continuation but the model; that what
# the fit then reports is the
# continuation's own (estimate, quadrature log likelihood, covariance from its
# Hessian, certification); that the default checks, warns and leaves the
# estimate, and that the correction its warning names is the fit-time one;
# that the guard reverts; and that each request that cannot apply is refused
# by name.

# A random effect on an identity-transformed MANIFESTMEANS: Laplace is exact.
.lc_linear_model <- function() {
  model <- suppressWarnings(suppressMessages(ctModel(
    type = "ct", manifestNames = "Y1", latentNames = "eta1",
    LAMBDA = matrix(1), T0MEANS = matrix(0), CINT = matrix(0),
    T0VAR = matrix(0.5), MANIFESTMEANS = matrix("mmean"))))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$param %in% "mmean"] <- TRUE
  model
}

.lc_linear_data <- function(nsubjects = 25, nobs = 6) {
  set.seed(20260827)
  drift <- -0.4; diffusion <- 0.6
  do.call(rbind, lapply(seq_len(nsubjects), function(i) {
    intercept <- stats::rnorm(1, 1.5, 0.9)
    state <- stats::rnorm(1, 0, 0.5)
    out <- numeric(nobs)
    for (t in seq_len(nobs)) {
      if (t > 1) {
        decay <- exp(drift)
        state <- decay * state +
          stats::rnorm(1, 0, sqrt(diffusion^2 / (-2 * drift) * (1 - decay^2)))
      }
      out[t] <- state + intercept + stats::rnorm(1, 0, 0.3)
    }
    data.frame(id = i, time = seq_len(nobs) - 1, Y1 = out)
  }))
}

# One random effect, on a `-log1p_exp` DRIFT; simulated here rather than by
# ctGenerate, whose draw stream moves. The fixture of
# test-julia-laplace-autocorrect.R.
.lc_nonlinear_model <- function() {
  model <- suppressMessages(ctModel(silent = TRUE, type = "ct", CINT = 0,
    MANIFESTMEANS = 0, LAMBDA = matrix(1), T0MEANS = matrix(0),
    DRIFT = "drift|-log1p_exp(-param)|TRUE"))
  model$pars$indvarying <- model$pars$param %in% "drift"
  model
}

.lc_nonlinear_data <- function(seed = 3L, nsubjects = 40L, ntimes = 8L) {
  set.seed(seed)
  drift <- -log1p(exp(-stats::rnorm(nsubjects, 1, 1)))
  rows <- lapply(seq_len(nsubjects), function(i) {
    a <- drift[i]; decay <- exp(a)
    innovation <- sqrt(0.25 * (exp(2 * a) - 1) / (2 * a))
    latent <- numeric(ntimes); latent[1] <- stats::rnorm(1, 0, 1)
    for (t in seq_len(ntimes - 1L)) latent[t + 1L] <- decay * latent[t] +
      stats::rnorm(1, 0, innovation)
    data.frame(id = i, time = seq_len(ntimes) - 1L,
      Y1 = latent + stats::rnorm(ntimes, 0, 0.3))
  })
  do.call(rbind, rows)
}

.lc_cache <- new.env(parent = emptyenv())
# Every fit of a set shares a seed, so everything before the correction --
# start, optimiser, Hessian, draws -- is the same computation in each.
.lc_fits <- function(which) {
  key <- paste0(which, "_fits")
  if (!exists(key, envir = .lc_cache, inherits = FALSE)) {
    data <- if (identical(which, "linear")) .lc_linear_data() else .lc_nonlinear_data()
    model <- if (identical(which, "linear")) .lc_linear_model() else .lc_nonlinear_model()
    # 'checked' by name: what these tests read is the draws a corrected fit
    # takes on the hybrid, which the default's curvature does not take.
    # The warnings and messages are kept on the fit, for the tests that read
    # them: the default's check says so where it finds a move, as a message
    # below a standard error and a warning from one up.
    fitwith <- function(correct, uncertainty = "checked") {
      set.seed(11)
      warned <- character()
      said <- character()
      fit <- withCallingHandlers(ctFit(data, model,
        backend = "julia", cores = 1,
        intoverpop = if (identical(correct, "refit")) "quadrature" else "laplace",
        optimcontrol = c(list(finishsamples = 100, uncertainty = uncertainty),
          if (identical(correct, "off")) list(checks = FALSE))),
        warning = function(w) {
          warned <<- c(warned, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        message = function(m) {
          said <<- c(said, conditionMessage(m))
          invokeRestart("muffleMessage")
        })
      attr(fit, "warned") <- warned
      attr(fit, "said") <- said
      fit
    }
    fits <- list(off = fitwith("off"), quadrature = fitwith("refit"))
    if (!identical(which, "linear")) {
      fits$default <- fitwith("default")
      # Every default: the curvature's normal, and the shift check alone.
      fits$development <- fitwith("default", uncertainty = NULL)
    }
    assign(key, fits, envir = .lc_cache)
  }
  get(key, envir = .lc_cache, inherits = FALSE)
}

# The exact log marginal likelihood of a one-level, one-random-effect Laplace
# objective, by a trapezoid rule over a fixed grid on the standardised effect:
# sum_i log int exp(ll_i(theta + L(theta) u)) phi(u) du, plus the prior. It
# shares nothing with the quadrature but the member shift. 41 points over
# [-7, 7] agree with 161 over [-8, 8] to 1e-10 on this fixture (measured).
.lc_exact <- function(fit, x, npoints = 41L, umax = 7) {
  JuliaConnectoR::juliaEval('
    if !isdefined(Main, :_lc_exact_grid)
      function _lc_exact_grid(laplace, values, umax, npoints)
        C = ContinuousTimeSEM
        theta = collect(Float64, values)
        Ls = C._laplace_popchols(theta, laplace.spec)
        grid = collect(range(-Float64(umax), Float64(umax); length=Int(npoints)))
        h = grid[2] - grid[1]
        logw = [log(h) - u^2 / 2 - log(2pi) / 2 for u in grid]
        logw[1] += log(0.5); logw[end] += log(0.5)
        total = 0.0
        for U in eachindex(laplace.units.members)
          i = laplace.units.members[U][1]
          subject = laplace.objective.subject_objectives[i]
          terms = map(eachindex(grid)) do g
            shifted = C._laplace_member_values(theta, laplace.spec, Ls, [grid[g]],
              laplace.units.offsets[U][1])
            ll = subject(shifted)
            isfinite(ll) ? ll + logw[g] : -Inf
          end
          peak = maximum(terms)
          total += peak + log(sum(t -> exp(t - peak), terms))
        end
        return total + C._ctsem_log_prior(laplace.objective, theta)
      end
    end
    nothing')
  as.numeric(JuliaConnectoR::juliaCall("_lc_exact_grid", .ctJuliaObjective(fit),
    .ctJuliaNumericVector(as.numeric(x)), as.numeric(umax), as.integer(npoints)))
}

test_that("the expansion's gate and the checked log likelihood's error read the engine's record", {
  expanded <- ctsem:::.ctLaplaceExpanded
  r <- list(expansion_term = c(-5, -6, -7, NaN, -8), expansion_correction = c(0.1, 0.2, NaN, 0.1, 0.1),
    expansion_bound = c(0.2, 0.3, NaN, 0.1, 0.5), expansion_mineig = c(1.5, 0.95, 0.4, 2, 1.2),
    check_se = matrix(0.4, 5, 4))
  # Passing needs the gate, a correction that evaluated, and a bound under
  # twice the draws' standard error over the seeds (0.4 / 2 here).
  expect_identical(expanded(r, 5L), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  r$check_se[1L, ] <- 0.1
  expect_identical(expanded(r, 5L)[1L], FALSE)
  # A check from before the expansion, or the wrong length, integrates none.
  expect_identical(expanded(list(), 4L), logical(4L))
  expect_identical(expanded(r, 3L), logical(3L))
  words <- ctsem:::.ctLoglikCheckedError
  expect_identical(words(list(loglik_bound = 0.123, loglik_se = 0.0456)),
    "within 0.12 by the expansion, se 0.046 by draws")
  expect_identical(words(list(loglik_bound = 0.123, loglik_se = 0)), "within 0.12 by the expansion")
  expect_identical(words(list(loglik_se = 0.0456)), "se 0.046 by draws")
  expect_identical(words(list(loglik_bound = 0, loglik_se = 0)), "exact on every unit")
})

test_that("a model on which Laplace is exact is screened and left alone", {
  skip_without_julia()
  fits <- .lc_fits("linear")
  corr <- fits$quadrature$laplace$correction
  expect_identical(corr$method, "quadrature")
  expect_identical(corr$status, "exact")
  expect_false(corr$applied)
  expect_lt(corr$screen, corr$tolerance)
  expect_identical(corr$flagged, 0L)
  # Bit for bit: nothing but the record differs from the uncorrected fit.
  expect_identical(fits$quadrature$estimate$raw, fits$off$estimate$raw)
  expect_identical(fits$quadrature$estimate$loglik, fits$off$estimate$loglik)
  expect_identical(fits$quadrature$estimate$cov, fits$off$estimate$cov)
  expect_identical(fits$quadrature$estimate$rawposterior, fits$off$estimate$rawposterior)
  expect_null(fits$quadrature$estimate$loglik_method)
})

test_that("the default checks and warns, and the refined fit after it is the fit-time one", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  default <- fits$default
  corr <- default$laplace$correction
  # Correcting Laplace moves the population sd here, resolved past the
  # check's noise, so the default says so, names the corrections, and leaves
  # the estimate and its draws as the uncorrected fit's. Its log likelihood is
  # Laplace's plus the check's integral of every unit's error.
  expect_identical(corr$method, "quadrature")
  expect_identical(corr$status, "flagged")
  expect_false(corr$applied)
  expect_identical(corr$check$status, "flagged")
  expect_gt(corr$check$carrying, 0L)
  expect_length(corr$check$carriers, corr$check$carrying)
  expect_identical(default$estimate$raw, fits$off$estimate$raw)
  expect_identical(default$estimate$loglik_laplace, fits$off$estimate$loglik)
  expect_identical(default$estimate$loglik_method, "checked")
  expect_equal(default$estimate$loglik, fits$off$estimate$loglik + corr$check$gap)
  expect_gt(default$estimate$loglik_se, 0)
  expect_equal(sum(default$estimate$subject_loglik), default$estimate$loglik,
    tolerance = 1e-8)
  expect_identical(ctsem:::.ctFitOptimisedLoglik(default), fits$off$estimate$loglik)
  expect_identical(default$estimate$rawposterior, fits$off$estimate$rawposterior)
  # Said once with both calls, the variational fit and the joint sample: a
  # message below a standard error, a warning from one up.
  said <- c(attr(default, "warned"), attr(default, "said"))
  expect_true(any(grepl(.ctLaplaceVariationalCall, said, fixed = TRUE)))
  expect_true(any(grepl("intoverpop = 'none'", said, fixed = TRUE)))
  expect_true(any(grepl(corr$message, attr(default,
    if (corr$check$max_shift >= 1) "warned" else "said"), fixed = TRUE)))
  expect_true(any(grepl(corr$message, capture.output(print(default)), fixed = TRUE)))
  # The refined fit asked for after the fit is the fit-time one: on the units
  # its check named, from the same estimate, then its objective's curvature.
  shown <- testthat::capture_messages(corrected <- ctFitUncertainty(default,
    intoverpop = "quadrature", cores = 1, verbose = 1))
  # The rule choice before the climb's first iteration says it is running.
  expect_true(any(grepl("Refined fit, choosing rules", shown, fixed = TRUE)))
  expect_identical(corrected$laplace$correction$status, "continued")
  expect_equal(corrected$estimate$raw, fits$quadrature$estimate$raw, tolerance = 1e-6)
  expect_equal(corrected$estimate$loglik, fits$quadrature$estimate$loglik,
    tolerance = 1e-6)
  expect_identical(corrected$uncertainty$settings$method, "hessian")
  expect_identical(corrected$uncertainty$settings$draws, "normal")
  # The intervals are the hybrid's curvature at the refined fit's estimate,
  # and the interval check is made there, with its draws.
  expect_false(is.null(corrected$uncertainty$details$laplace_correction$error))
  expect_identical(corrected$uncertainty$hessian, corrected$laplace$correction$hessian)
  expect_false(is.null(corrected$uncertainty$details$normalcheck))
  # The Laplace run converged (no unit's term jumped, `fit$laplace$jump`), so
  # what the fit did is `.ctLaplaceContinue()` applied to the uncorrected fit,
  # exactly.
  expect_null(fits$quadrature$laplace$jump)
  posthoc <- .ctLaplaceContinue(fits$off)
  expect_identical(posthoc$estimate$raw, fits$quadrature$estimate$raw)
  expect_identical(posthoc$estimate$loglik, fits$quadrature$estimate$loglik)
  # And sampling against the quadrature will not apply it a second time.
  expect_error(ctFitUncertainty(fits$quadrature, "is", intoverpop = "quadrature", control = list(correctEstimate = TRUE)), "already corrected")
})

test_that("a joint sample of a fit flagged a standard error or more starts from a variational fit", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  default <- fits$development
  expect_identical(default$laplace$correction$status, "flagged")
  # The check's move here is resolved, at whatever size; set past a standard
  # error, as the reading a sample acts on.
  flagged <- default
  flagged$laplace$correction$check$max_shift <-
    max(1.5, default$laplace$correction$check$max_shift)
  # The joint by name: the fixture named intoverpop = 'laplace', whose own
  # sample is the Laplace marginal, which the variational fit does not place.
  said <- character()
  out <- suppressWarnings(withCallingHandlers(ctFitUncertainty(flagged, "sample",
      intoverpop = "none", cores = 1,
      control = list(chains = 2, draws = 20, minESS = 0)),
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  expect_true(any(grepl("a variational fit is made first", said, fixed = TRUE)))
  # The chains start where the variational fit from the Laplace fit ends, and
  # the sampled fit is that fit.
  vfit <- suppressWarnings(suppressMessages(.ctSampleVariationalFit(flagged,
    cores = 1, verbose = 0)))
  expect_true(.ctBackendVariational(vfit$model_spec))
  expect_true(.ctBackendVariational(out$model_spec))
  expect_equal(out$estimate$placed_raw, as.numeric(vfit$estimate$raw),
    tolerance = 1e-5)
  expect_gt(max(abs(as.numeric(vfit$estimate$raw) -
    as.numeric(default$estimate$raw))), 1e-4)
  expect_false(is.null(out$sample))
  # Below a standard error, and on a fit already refined or variational, the
  # fit is left as it is, with no check made again.
  below <- default
  below$laplace$correction$check$max_shift <- 0.5
  expect_identical(.ctSampleStart(below, cores = 1, verbose = 0), below)
  expect_identical(.ctSampleStart(fits$quadrature, cores = 1, verbose = 0),
    fits$quadrature)
  expect_identical(.ctSampleStart(vfit, cores = 1, verbose = 0), vfit)
  # A variational fit that cannot be made leaves the fit as it was, and says so.
  expect_message(kept <- .ctSampleStart(flagged, cores = 1, verbose = 0,
    refit = function(fit) stop("no variational fit")),
    "variational fit stopped (no variational fit)", fixed = TRUE)
  expect_identical(kept, flagged)
})

test_that("ctFit(sample = TRUE) samples from a variational placement where the check flags a standard error", {
  skip_without_julia()
  # The placement's check, made quietly before sampling, read as a move of a
  # standard error or more: the placement is then made again on the
  # variational specification, from the Laplace placement, and sampled.
  checked <- 0L
  testthat::local_mocked_bindings(.ctLaplaceContinue = function(fit, ...) {
    checked <<- checked + 1L
    fit$laplace$correction <- list(method = "quadrature", status = "flagged",
      applied = FALSE, check = list(max_shift = 1.5, worst = "drift"))
    fit
  })
  said <- character()
  fit <- suppressWarnings(withCallingHandlers(ctFit(.lc_nonlinear_data(),
      .lc_nonlinear_model(), backend = "julia", sample = TRUE, chains = 1,
      cores = 1, sampleControl = list(iter = 60L, warmup = 30L)),
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  expect_identical(checked, 1L)
  expect_true(any(grepl("a variational fit is made first", said, fixed = TRUE)))
  expect_true(.ctBackendVariational(fit$model_spec))
  expect_false(is.null(fit$sample))
  expect_identical(fit$args$resolved$intoverpop, "none")
})

test_that("the check integrates the units its gate passes by Laplace's expansion, within its bound", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  fit <- fits$off
  module <- ctsem:::.ctJuliaModule(fit$model_spec$project)
  lap <- ctsem:::.ctJuliaObjective(fit)
  x <- ctsem:::.ctJuliaNumericVector(as.numeric(fit$estimate$raw))
  ex <- ctsem:::.ctJuliaGet(module$ctsem_laplace_expansion(lap, x))
  rule <- function(nodes) as.numeric(ctsem:::.ctJuliaGet(
    module$ctsem_laplace_quadrature(lap, x, nodes = nodes, contributions = TRUE))$subject_loglik)
  gated <- ex$mineig >= ctsem:::.ctLaplaceExpansionGate
  expect_gt(sum(gated), 20L)
  # Laplace's term for the unit's integrand is the one-node rule's wherever
  # its curvature is at least the prior's; a 15-node rule is the integral.
  expect_equal(ex$term[gated], rule(1L)[gated], tolerance = 1e-6)
  exact <- rule(15L)
  laplace_error <- abs(exact - ex$term)[gated]
  corrected_error <- abs(exact - ex$term - ex$correction)[gated]
  expect_true(all(corrected_error <= ex$bound[gated] + 1e-8))
  expect_lt(sum(corrected_error), sum(laplace_error) / 3)
  # Below the gate the term comes back without the correction, which the
  # check would throw away.
  expect_true(all(is.na(ex$correction[!gated])))
  # A unit whose curvatures cost more than the check's draws for it is left to
  # the draws; one within the budget is expanded as before.
  dims <- as.integer(ctsem:::.ctJuliaEval("o -> collect(Int, o.units.dims)")(lap))
  q <- max(dims)
  capped <- ctsem:::.ctJuliaGet(module$ctsem_laplace_expansion(lap, x, budget = 2 * q))
  expect_true(all(is.na(capped$term[dims == q])))
  expect_equal(capped$term[dims < q], ex$term[dims < q])
  within <- ctsem:::.ctJuliaGet(module$ctsem_laplace_expansion(lap, x, budget = 2 * q + 1))
  expect_equal(within$term, ex$term)
  expect_equal(within$correction, ex$correction)
  # The default fit's check takes from it the gap of the gated units whose
  # bound is the tighter error, and says how far its log likelihood can be
  # off.
  check <- fits$default$laplace$correction$check
  expect_identical(check$expanded, length(check$expanded_units))
  expect_true(all(gated[check$expanded_units]))
  est <- fits$default$estimate
  expect_equal(est$loglik_bound, sum(ex$bound[check$expanded_units]), tolerance = 1e-6)
  expect_match(summary(fits$default)$loglikNote,
    paste0("within ", format(est$loglik_bound, digits = 2), " by the expansion"), fixed = TRUE)
})

test_that("the continuation lands at the exact marginal's optimum", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  cont <- fits$quadrature; off <- fits$off
  corr <- cont$laplace$correction
  expect_identical(corr$status, "continued")
  expect_true(corr$applied)
  # By default the rules are placed at every evaluation and the one objective
  # climbed to its own convergence rule (`.ctLaplacePlacedRefine()`).
  expect_identical(corr$route, "placed")
  expect_identical(corr$continuation, "converged")
  expect_true(isTRUE(corr$optimiser$converged))
  expect_false(corr$guard$fired)
  expect_equal(corr$laplace_estimate, as.numeric(off$estimate$raw))

  # The independent reference: the exact marginal likelihood, maximised
  # without derivatives from the continuation's estimate.
  exact <- function(x) .lc_exact(off, x)
  best <- stats::optim(as.numeric(cont$estimate$raw), function(p) -exact(p),
    method = "Nelder-Mead", control = list(reltol = 1e-11, maxit = 3000))
  best <- stats::optim(best$par, function(p) -exact(p), method = "Nelder-Mead",
    control = list(reltol = 1e-12, maxit = 3000))
  xbest <- best$par
  se <- sqrt(diag(as.matrix(off$estimate$cov)))
  distance <- function(x) max(abs((as.numeric(x) - xbest) / se))
  # Stated tolerance: three twentieths of a Laplace standard error in every
  # coordinate. Measured 0.107 for the refined fit, which maximises the 5-node
  # rules' value placed at every point, 0.07 for the fixed point of the frozen
  # rules' score the removed rounds reached (0.14 for that value's maximum, by
  # the quadrature gap's step, below), and 1.29 for the uncorrected Laplace
  # optimum. The exact log likelihood below is the comparison that decides.
  expect_lt(distance(cont$estimate$raw), 0.15)
  expect_lt(distance(cont$estimate$raw), distance(off$estimate$raw))
  # And in exact log likelihood, the order the distances say.
  expect_gt(exact(cont$estimate$raw), exact(off$estimate$raw))
  expect_lt(-best$value - exact(cont$estimate$raw), 0.01)
})

test_that("what a continued fit reports is the continuation's own", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  cont <- fits$quadrature; off <- fits$off
  corr <- cont$laplace$correction
  x <- as.numeric(cont$estimate$raw)
  # The quadrature log likelihood at the estimate, every unit by the rule with
  # its nodes placed there, and the per-subject terms summing to it.
  module <- .ctJuliaModule(cont$model_spec$project)
  quad <- JuliaConnectoR::juliaGet(module$ctsem_laplace_quadrature(
    .ctJuliaObjective(cont), .ctJuliaNumericVector(x), nodes = 5L))$value
  expect_identical(cont$estimate$loglik_method, "quadrature")
  expect_equal(cont$estimate$logposterior, quad, tolerance = 1e-8)
  expect_equal(cont$estimate$loglik, corr$loglik_quadrature)
  expect_equal(sum(cont$estimate$subject_loglik), cont$estimate$loglik, tolerance = 1e-8)
  # summary() says how far the value can be off, in print()'s number.
  expect_gt(corr$error$nats, 0)
  expect_identical(summary(cont)$loglikNote, paste0("The log likelihood is ",
    "integrated by quadrature: within ", format(corr$error$nats, digits = 2), "."))
  # The Laplace log likelihood kept is the Laplace objective's at the point the
  # correction started from, the climb's end.
  lap <- JuliaConnectoR::juliaGet(module$ctsem_laplace_evaluate(
    .ctJuliaObjective(cont), .ctJuliaNumericVector(corr$laplace_estimate),
    gradient = FALSE))
  expect_equal(cont$estimate$loglik_laplace, sum(lap$unit_loglik), tolerance = 1e-8)
  # The covariance and draws come from the continuation's Hessian, evaluated at
  # its estimate -- or where the finish's steps started, within the reuse
  # distance of it -- not from the Laplace curvature at the Laplace optimum.
  expect_lte(.ctBackendHessianDistance(corr$hessian,
    cont$uncertainty$evaluated_at, x), .ctBackendHessianReuse())
  expect_equal(cont$uncertainty$hessian, corr$hessian)
  expect_false(isTRUE(all.equal(as.matrix(cont$estimate$cov),
    as.matrix(off$estimate$cov))))
  # The normal is the continuation's Hessian's inverse. 'checked', asked for
  # here, reports it unless its check finds it wrong along some direction; then it
  # importance-samples the continuation's quadrature objective from it and
  # reports the weighted draws' covariance, the normal's construction kept as
  # the proposal's (`details$proposal_covariance`). On this fixture the check
  # finds the normal wrong (a slope of -4.4 along one direction), so the
  # covariance is the sampler's, and the proposal is tied to the Hessian by
  # the information's smallest eigenvalue, which its record keeps. Values only:
  # the covariance carries its construction's diagnostics as an attribute.
  information <- -(corr$hessian + t(corr$hessian)) / 2
  details <- cont$uncertainty$details
  # The method asked for, drawn once, on the continuation's hybrid: the pass
  # before the continuation took only the curvature's normal.
  expect_identical(cont$uncertainty$settings$method, "checked")
  if (isTRUE(details$importance_sampling$used)) {
    expect_true(isTRUE(details$importance_sampling$weighted))
    # The hybrid's density carries the gradient batches the Stein check reads.
    expect_false(is.null(details$importance_sampling$stein))
    expect_identical(details$proposal_covariance$method, "solve")
    expect_false(isTRUE(details$proposal_covariance$usedNullProjection))
    expect_equal(details$proposal_covariance$minInfoEigenOriginal,
      min(eigen(information, symmetric = TRUE, only.values = TRUE)$values),
      tolerance = 1e-6)
  } else {
    expect_equal(as.numeric(cont$estimate$cov), as.numeric(solve(information)),
      tolerance = 1e-6)
  }
  # The draws are the continuation's posterior's, not the Laplace optimum's:
  # in every coordinate where the two estimates separate by more than the
  # draws' error, the draws' mean is the continued estimate's side. Not within
  # a fixed share of a standard error of the estimate: 'checked' centres them
  # on the posterior mean (b063aaaf), which on this fixture sits 0.5-0.7 se
  # from the mode in two coordinates where the two estimates agree.
  se <- as.numeric(cont$estimate$se)
  centre <- colMeans(cont$estimate$rawposterior)
  laplace <- as.numeric(off$estimate$raw)
  apart <- abs(x - laplace) / se > 0.3
  expect_true(any(apart))
  expect_true(all(abs(centre - x)[apart] < abs(centre - laplace)[apart]))
  expect_identical(corr$draws, "redrawn")
  # Certified on the objective it maximises.
  expect_true(isTRUE(corr$certification$certified))
  expect_identical(cont$uncertainty$certification$status, corr$certification$status)
  expect_true(isTRUE(cont$optim$converged))
  # The accounting a reader needs.
  expect_true(all(c("values", "gradients", "placements") %in% names(corr$evaluations)))
  expect_gt(corr$flagged, 0L)
  expect_lte(corr$residual, corr$tolerance)
  # What cross-validation reads is the point the correction started from.
  expect_equal(.ctLaplaceOptimum(cont), as.numeric(corr$laplace_estimate))
  expect_true(.ctLaplaceIsCorrected(cont))
  # And print says what ran.
  printed <- capture.output(print(cont))
  expect_identical(any(grepl("continued on the quadrature objective", printed)),
    isTRUE(corr$material))
})

test_that("a default fit keeps the Laplace curvature's normal, beside both checks", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  dev <- fits$development
  corr <- dev$laplace$correction
  # Checked as the fit asking for 'checked' was, on the same curvature, and
  # left where it is.
  expect_identical(corr$status, "flagged")
  expect_equal(corr$check$shift, fits$default$laplace$correction$check$shift)
  expect_equal(dev$estimate$raw, fits$off$estimate$raw)
  expect_identical(dev$uncertainty$settings$method, "hessian")
  # The normal is the Laplace curvature's at the estimate, and the normal
  # check, made beside it, is kept and changes nothing.
  hessian <- dev$uncertainty$hessian
  information <- -(hessian + t(hessian)) / 2
  expect_equal(as.numeric(dev$estimate$cov), as.numeric(solve(information)),
    tolerance = 1e-6)
  check <- dev$uncertainty$details$normalcheck
  expect_false(is.null(check))
  expect_null(dev$uncertainty$details$importance_sampling)
  # And summary() says what it found, where it found something.
  named <- if (is.matrix(check$directions)) ncol(check$directions) else 0L
  note <- suppressMessages(summary(dev, parmatrices = FALSE))$intervals
  expect_identical(grepl("ctFitUncertainty(fit, 'sample')", note, fixed = TRUE),
    named > 0L)
})

test_that("the refined fit's density places the flagged units' rules at each point", {
  skip_without_julia()
  fit <- .lc_fits("nonlinear")$quadrature
  module <- .ctJuliaModule(fit$model_spec$project)
  x <- as.numeric(fit$estimate$raw)
  cont <- do.call(module$ctsem_laplace_continuation,
    c(list(.ctJuliaObjective(fit), .ctJuliaNumericVector(x)),
      .ctLaplaceContinuationArgs(.ctLaplaceContinueDefaults)))
  info <- .ctJuliaGet(module$ctsem_laplace_continuation_info(cont))
  flagged <- as.integer(info$flagged)[seq_len(info$nflagged)]
  expect_gt(length(flagged), 0L)
  # Every flagged unit on a product rule, which the placed objective places
  # at each point; a unit on draws would keep them where they were placed.
  expect_identical(as.integer(info$nimportance), 0L)
  frozen <- function(z) .ctJuliaGet(module$ctsem_laplace_continuation_evaluate(cont,
    .ctJuliaNumericVector(z), gradient = TRUE))$value
  before <- frozen(x)
  lpg <- .ctLaplacePlacedLpg(module, module$ctsem_laplace_placed(cont))(fit)
  away <- x + 2 * as.numeric(fit$estimate$se) * rep_len(c(1, -1), length(x))
  value <- lpg(away)
  # The same as the continuation's own placement there (`_continuation_unit_rule`)
  # on each flagged unit's rule, beside the rest's Laplace terms and the prior.
  # The placed objective keeps the rules chosen at the estimate, as a climb's
  # must; a continuation placed there from nothing chooses its own (nine nodes
  # or a lattice where five served at the estimate, 0.5 nats apart in all).
  .ctJuliaEval(paste(
    "function _lc_test_there(o, x)",
    "  C = ContinuousTimeSEM",
    "  laplace = o.laplace",
    "  theta = C._laplace_extend(laplace, collect(Float64, x))",
    "  Ls = C._laplace_popchols(theta, laplace.spec)",
    "  opts = C._continuation_opts(o)",
    "  ws = C._laplace_workspace!(laplace, Float64, length(theta))",
    "  rules = sum(C._laplace_unit_weight(laplace, U) * C._continuation_unit_rule(laplace,",
    "    U, theta, Ls, ws, merge(opts, (choice=o.unit_rules[U],))).value for U in o.flagged)",
    "  return rules + C.ctsem_laplace_evaluate(o.rest, collect(Float64, x);",
    "    gradient=false).value",
    "end", sep = "\n"))
  there <- as.numeric(.ctJuliaCall("Main._lc_test_there", cont,
    .ctJuliaNumericVector(away)))
  expect_equal(as.numeric(value), there, tolerance = 1e-6)
  expect_length(attr(value, "gradient"), length(x))
  expect_true(all(is.finite(attr(value, "gradient"))))
  # A batch is the points one at a time, values with or without gradients.
  both <- rbind(away, x)
  batch <- attr(lpg, "batch")(both)
  expect_equal(batch[1L], as.numeric(value), tolerance = 1e-8)
  expect_equal(attr(lpg, "gradbatch")(both)$value, batch, tolerance = 1e-8)
  # And the continuation is left placed where it was.
  after <- .ctJuliaGet(module$ctsem_laplace_continuation_info(cont))
  expect_equal(as.numeric(after$centre), as.numeric(info$centre))
  expect_identical(after$recentres, info$recentres)
  expect_equal(frozen(x), before, tolerance = 1e-10)
})

test_that("drawing a corrected fit on its hybrid leaves it corrected", {
  skip_without_julia()
  skip_if_not_installed('mvtnorm'); skip_if_not_installed('diagis')
  fit <- .lc_fits("nonlinear")$quadrature
  set.seed(2)
  redrawn <- suppressWarnings(ctFitUncertainty(fit, "is", intoverpop = "quadrature", finishsamples = 20,
    control = list(isitersize = 20, imisMaxIter = 1L,
      isESS = 10)))
  # Drawn on the hybrid, placed where the fit stands: before, the run that
  # moved nothing returned before drawing, and its record replaced the fit's.
  expect_false(is.null(redrawn$uncertainty$details$laplace_correction$error))
  expect_identical(redrawn$laplace$correction, fit$laplace$correction)
  expect_equal(as.numeric(redrawn$estimate$raw), as.numeric(fit$estimate$raw))
  expect_identical(redrawn$uncertainty$settings$method, "is")
})

test_that("the quadrature correction reports progress at the default verbosity", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  # `.ctProgressConsole()` mocked TRUE stands in for a real console this test
  # cannot open: reporting is meant to appear whenever something is watching,
  # by default, with nothing asked for on `verbose` -- unmocked, a testthat
  # run is non-interactive and would report nothing, which is correct there
  # and would prove nothing here.
  testthat::local_mocked_bindings(.ctProgressConsole = function() TRUE)
  seen <- character()
  withCallingHandlers(
    invisible(.ctLaplaceContinue(fits$off)),
    message = function(m) {
      seen <<- c(seen, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  # The screen and the climb with the rules placed, whose finish forms the
  # Hessian on the same line -- phases that went a combined 22 minutes without
  # a word on Charles's ordinal fit (2026-09-28) when each was gated on
  # `verbose > 0` alone.
  expect_true(any(grepl("Correcting for Laplace approximation error, screen", seen, fixed = TRUE)))
  expect_true(any(grepl("Refined fit, rules placed", seen, fixed = TRUE)))
})

test_that("a certification that forms its own Hessian reports progress through the shared sink", {
  skip_without_julia()
  # Fit-free: a certification that forms its own Hessian is `ctsem_endgame`
  # (R/ctBackendOptimGap.R's `.ctBackendEndgameAt()`), reached here directly
  # with no optimisation run at all -- only an objective, built from an
  # already-fitted spec's Laplace layout, and a point to evaluate at.
  fits <- .lc_fits("nonlinear")
  spec <- structure(fits$off$model_spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(spec$project)
  objective <- ctsem:::.ctJuliaObjective(spec)
  est <- as.numeric(fits$off$estimate$raw)
  seen <- character()
  capture <- function(text, kind = "update") seen <<- c(seen, text)
  # `progress_every` set far below any real cadence: this fixture's Hessian is
  # only a handful of columns, fast enough on an already-compiled shape that
  # the production cadence (0.4s/5s) might never be crossed inside a test's
  # patience. That is not what is under test here -- the finish already
  # shares this reporter with the main optimiser's own line, which uses the
  # production cadence -- what is under test is that the callback reaches the
  # sink at all, with the right counts.
  out <- JuliaConnectoR::juliaGet(module$ctsem_endgame(objective,
    ctsem:::.ctJuliaNumericVector(est), progress = TRUE, progress_sink = capture,
    progress_overwrite = TRUE, progress_label = "certify",
    progress_every = 1e-9))
  npar <- length(est)
  expect_true(is.matrix(out$hessian))
  expect_equal(dim(out$hessian), c(npar, npar))
  expect_true(any(grepl("hessian", seen, fixed = TRUE)))
  expect_true(any(grepl(paste0("of ", 2L * npar, " gradients"), seen)))
  # The closing line, once something was actually shown.
  expect_true(any(grepl("hessian formed", seen, fixed = TRUE)))
})

test_that("ctsem_hessian_progress reports the same way, for the caller with no finish to borrow a reporter from", {
  skip_without_julia()
  # `.ctBackendHessian()` (R/ctBackendUncertainty.R) is the standalone
  # `ctFitUncertainty()`/certification Hessian call: reached with no running
  # optimiser and no `ctsem_endgame` certification either. Before this it hand
  # -built an R-side rate limiter and a copy of the "hessian K of N gradients"
  # text `ctsem_endgame` already produces; now it asks for the engine's own
  # reporter the same way `ctsem_endgame` does, through `ctsem_hessian_progress`.
  fits <- .lc_fits("nonlinear")
  spec <- structure(fits$off$model_spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(spec$project)
  objective <- ctsem:::.ctJuliaObjective(spec)
  est <- as.numeric(fits$off$estimate$raw)
  npar <- length(est)

  seen <- character()
  capture <- function(text, kind = "update") seen <<- c(seen, text)
  # `ctsem_hessian`/`ctsem_hessian_forward` return a bare `Matrix{Float64}`,
  # which JuliaConnectoR marshals straight to an R matrix rather than a proxy
  # -- `.ctBackendJuliaValue()` is what the rest of the package calls a value
  # that may or may not need `juliaGet()` through, and is what
  # `.ctBackendHessian()` itself uses below.
  result <- ctsem:::.ctBackendJuliaValue(module$ctsem_hessian_progress(objective,
    ctsem:::.ctJuliaNumericVector(est), progress = TRUE, progress_sink = capture,
    progress_overwrite = TRUE, progress_label = "hessian", progress_every = 1e-9))
  hessian <- matrix(as.numeric(result), npar, npar)
  expect_true(all(is.finite(hessian)))
  expect_true(any(grepl(paste0("of ", 2L * npar, " gradients"), seen)))

  # Reporting is a side channel, not a second computation: the same call with
  # no reporter at all gives the same matrix. `expect_equal()`, not
  # `expect_identical()`: this call is not pinned to one chunk, and two
  # separate invocations summing per-unit contributions over however many
  # threads the session has can differ in the last bit or two from
  # floating-point addition's own non-associativity -- observed here as
  # "equal but not identical", on this direct call, which sets no thread or
  # cores ceiling of its own. A real second computation would move far more
  # than that.
  bare <- matrix(as.numeric(ctsem:::.ctBackendJuliaValue(
    module$ctsem_hessian_progress(objective, ctsem:::.ctJuliaNumericVector(est)))),
    npar, npar)
  expect_equal(hessian, bare, tolerance = 1e-10)

  # And `.ctBackendHessian()` reaches this same function and the same numbers.
  # `estonly = TRUE` leaves the fit with no stored Hessian at all
  # (`fit$uncertainty` is NULL), so `.ctBackendStoredHessian()` cannot short
  # -circuit the call and this actually exercises the computation, not a
  # cache hit.
  estonly <- suppressMessages(ctFit(.lc_nonlinear_data(), .lc_nonlinear_model(),
    backend = "julia", intoverpop = "laplace", cores = 1,
    optimcontrol = list(estonly = TRUE)))
  expect_null(estonly$uncertainty)
  direct <- suppressMessages(ctsem:::.ctBackendHessian(estonly,
    as.numeric(estonly$estimate$raw)))
  expect_true(is.matrix(direct))
  expect_equal(dim(direct), c(npar, npar))
})

test_that("the quadrature gap's step from a continued fit is small", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  cont <- fits$quadrature
  # At the continuation's estimate the further first-order step is small but
  # not zero, and it should not be: the check steps towards the maximum of the
  # quadrature VALUE with its nodes re-placed at every point, and the
  # continuation stops at the zero of the quadrature estimate of the score,
  # which on this fixture is the nearer of the two to the exact optimum (0.07
  # against 0.14 standard errors). Measured 0.057.
  check <- .ctLaplaceQuadratureGap(cont, nodes = 5L)
  expect_identical(check$at, "corrected")
  expect_lt(max(abs(check$parameters$delta_se), na.rm = TRUE), 0.1)
  # The two reports count the same directions.
  expect_identical(check$dropped_directions, as.integer(cont$identifiability$nweak))
})

test_that("the guard reverts a continuation that moves the objective too far", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  off <- fits$off
  control <- .ctLaplaceContinueDefaults
  control$guard <- 1e-6
  control$guard_per_subject <- 0
  expect_warning(out <- .ctLaplaceContinue(off, control = control),
    "keeps the Laplace optimum")
  corr <- out$laplace$correction
  expect_identical(corr$status, "reverted")
  expect_false(corr$applied)
  expect_true(corr$guard$fired)
  expect_identical(out$estimate$raw, off$estimate$raw)
  expect_identical(out$estimate$cov, off$estimate$cov)
  expect_false(isTRUE(all.equal(corr$rejected_estimate, as.numeric(off$estimate$raw))))
  # The quadrature log likelihood at the Laplace optimum is what is reported.
  expect_identical(out$estimate$loglik_method, "quadrature")
})

test_that("a refined fit keeps the maxima its climb found as known modes", {
  skip_without_julia()
  # Every objective built for the refined fit later reaches them, as a Laplace
  # fit keeps its runs': kept where the climb is taken and where the guard
  # reverts it alike. The climb is handed one more maximum of unit 2 to report.
  fits <- .lc_fits("nonlinear")
  off <- fits$off
  climb <- .ctLaplacePlacedClimb
  local_mocked_bindings(.ctLaplacePlacedClimb = function(...) {
    res <- climb(...)
    units <- as.integer(res$found_mode_units)
    values <- as.matrix(res$found_mode_values)
    keep <- units > 0L
    res$found_mode_units <- c(units[keep], 2L)
    res$found_mode_values <- cbind(values[, keep, drop = FALSE], 3.5)
    res
  })
  held <- function(fit) {
    known <- fit$model_spec$laplace$known
    !is.null(known) && any(as.integer(known$units) == 2L &
      abs(as.matrix(known$values)[1L, ] - 3.5) < 1e-12)
  }
  expect_false(held(off))
  taken <- suppressWarnings(suppressMessages(.ctLaplaceContinue(off)))
  expect_identical(taken$laplace$correction$status, "continued")
  expect_true(held(taken))
  control <- .ctLaplaceContinueDefaults
  control$guard <- 1e-6
  control$guard_per_subject <- 0
  reverted <- suppressWarnings(.ctLaplaceContinue(off, control = control))
  expect_identical(reverted$laplace$correction$status, "reverted")
  expect_true(held(reverted))
})

test_that("every unit is scored whatever its width, and Laplace is exact on a Gaussian integrand", {
  skip_without_julia()
  # No width past which a unit keeps its Laplace term unscored: the refined
  # fit scores every subject, each on the rule its cost chooses, here the
  # product rule at one effect a subject.
  fits <- .lc_fits("nonlinear")
  corr <- fits$quadrature$laplace$correction
  expect_identical(corr$rule_failures, 0L)
  expect_identical(corr$lattice, 0L)
  expect_null(corr$wide)
  expect_null(corr$maxdim)
  # On a Gaussian integrand Laplace is exact at any width: no check, no
  # screen, and nothing reported as left on Laplace -- with the effect a
  # coordinate as much as with the subject filter integrating it.
  control <- utils::modifyList(.ctLaplaceContinueDefaults, list(check = FALSE))
  linear <- .lc_fits("linear")$off
  layer <- linear
  layer$model_spec$laplace$hybrid <- NULL
  for (f in list(linear, layer)) {
    expect_no_message(exact <- .ctLaplaceContinue(f, control = control))
    expect_identical(exact$laplace$correction$status, "exact")
    expect_null(exact$laplace$correction$check)
    expect_identical(exact$estimate$raw, f$estimate$raw)
  }
})

test_that("requests that cannot apply are refused by name", {
  # No julia needed.
  resolve <- function(oc, intoverpop = "laplace", sample = FALSE,
    intoverstates = TRUE) .ctLaplaceCorrectResolve(oc, intoverpop, sample,
      intoverstates)
  # The default checks; a refit (`.refit`, which ctFit sets for
  # intoverpop = 'quadrature') checks first, whatever `checks` says; FALSE,
  # or the interval check alone, leaves the random effects unchecked.
  expect_identical(resolve(list()), "check")
  expect_identical(resolve(list(checks = TRUE)), "check")
  expect_identical(resolve(list(checks = "randomeffects")), "check")
  expect_false(resolve(list(checks = "intervals")))
  expect_false(resolve(list(checks = FALSE)))
  expect_identical(resolve(list(.refit = TRUE)), "quadrature")
  expect_identical(resolve(list(.refit = TRUE, checks = FALSE)), "quadrature")
  expect_error(resolve(list(checks = "yes")), "checks must be")
  expect_error(resolve(list(checks = NA)), "checks must be")
  # Where there is no Laplace estimate the check does not apply; a refit
  # asked for is refused, naming what was asked.
  expect_false(resolve(list(), intoverpop = "augmented"))
  expect_error(resolve(list(.refit = TRUE), intoverpop = "augmented"),
    "intoverpop = 'quadrature' applies to intoverpop='laplace' only", fixed = TRUE)
  expect_false(resolve(list(), sample = TRUE))
  expect_error(resolve(list(.refit = TRUE), sample = TRUE), "sampled fit")
  expect_false(resolve(list(), intoverstates = FALSE))
  expect_error(resolve(list(.refit = TRUE), intoverstates = FALSE),
    "intoverstates=FALSE")
  expect_false(resolve(list(estonly = TRUE)))
  expect_error(resolve(list(.refit = TRUE, estonly = TRUE)), "estonly")
  expect_error(.ctFitCheckControls(list(checks = TRUE), "stan"), "checks")
  expect_error(.ctFitCheckControls(list(checks = FALSE), "stan"), NA)
  expect_error(.ctFitCheckControls(list(checks = "intervals"), "julia"), NA)
})

test_that("refused at ctFit by name, before anything is fitted", {
  skip_without_julia()
  data <- .lc_linear_data(); model <- .lc_linear_model()
  expect_error(ctFit(data, model, backend = "stan", intoverpop = "quadrature"),
    "needs backend = 'julia'")
  expect_error(ctFit(data, model, backend = "julia", intoverpop = "quadrature",
    sample = TRUE), "sampled fit")
  expect_error(ctFit(data, model, backend = "julia", intoverpop = "quadrature",
    optimcontrol = list(estonly = TRUE)), "estonly")
  # The names of 4.0.0's development, refused with what they are now.
  expect_error(ctFit(data, model, backend = "julia",
    optimcontrol = list(laplace_refit = TRUE)),
    "optimcontrol$laplace_refit is now intoverpop = 'quadrature'", fixed = TRUE)
  expect_error(ctFit(data, model, backend = "julia",
    optimcontrol = list(laplace_check = FALSE)),
    "optimcontrol$laplace_check is now optimcontrol$checks", fixed = TRUE)
  expect_error(ctFit(data, model, backend = "julia",
    optimcontrol = list(uncertaintyControl = list(check = FALSE))),
    "is now optimcontrol$checks", fixed = TRUE)
  estonly <- suppressMessages(ctFit(data, model,
    backend = "julia", intoverpop = "laplace", optimcontrol = list(estonly = TRUE)))
  expect_identical(estonly$laplace$correction$status, "estonly")
  expect_false(estonly$laplace$correction$applied)
})

test_that("a fit without the record reads as uncorrected", {
  skip_without_julia()
  fits <- .lc_fits("nonlinear")
  # As a fit saved before the default existed: no `$laplace$correction`.
  legacy <- fits$off
  legacy$laplace$correction <- NULL
  expect_false(.ctLaplaceIsCorrected(legacy))
  expect_equal(.ctLaplaceOptimum(legacy), as.numeric(legacy$estimate$raw))
  expect_error(capture.output(print(legacy)), NA)
  # A refit that left the estimate where it was says how far Laplace's log
  # likelihood is from the quadrature value, when that is a nat or more.
  kept <- fits$quadrature
  kept$laplace$correction$applied <- FALSE
  kept$laplace$correction$status <- "no_gain"
  kept$laplace$correction$gap_reported <- -27.3
  expect_true(any(grepl("exceeds the quadrature value by 27.3",
    capture.output(print(kept)))))
})

test_that("the shift check scores every unit, and the refined fit follows its step", {
  skip_without_julia()
  # One effect a subject on a nonlinear drift: the check finds correcting
  # Laplace would move an estimate past 0.1 se, the units carrying that go to
  # the refined fit (on product rules, each one effect wide), and it moves the
  # largest coordinate the way the step pointed. On the linear fixture
  # Laplace is exact, and no check runs.
  fits <- .lc_fits("nonlinear")
  corr <- fits$quadrature$laplace$correction
  check <- corr$check
  expect_true(is.list(check))
  expect_identical(check$seeds, 4L)
  expect_length(check$shift, length(fits$quadrature$estimate$raw))
  expect_true(check$status %in% c("flagged", "unresolved"))
  expect_gt(check$carrying, 0L)
  expect_true(isTRUE(corr$applied))
  w <- which.max(abs(check$shift))
  expect_identical(sign(unname(check$shift[w])), sign(unname(corr$delta_se[w])))
  expect_null(.lc_fits("linear")$quadrature$laplace$correction$check)
})

test_that("a corrected fit reports how far its objective is from the exact marginal", {
  skip_without_julia()
  fits <- .lc_fits("linear")
  # Linear Gaussian: Laplace is exact, the screen flags nothing, and the error
  # is zero with nothing to say in print.
  err <- fits$quadrature$laplace$correction$error
  expect_true(is.list(err))
  expect_identical(err$nats, 0)
  expect_identical(err$se, 0)
  expect_false(any(grepl("integrated to within", capture.output(print(fits$quadrature)))))
  # The summary is a sum of its parts, and se is the certification's arithmetic.
  info <- list(error = 0.03, error_draws = 0.01, error_nodes = 0.005,
    error_residual = 0.015, centre_error = c(NaN, 0.01, 0.005))
  e <- .ctLaplaceIntegrationError(info)
  expect_equal(e$nats, 0.03)
  expect_equal(e$se, sqrt(0.06))
  expect_equal(e$draws + e$nodes + e$residual, e$nats)
  expect_true(is.na(.ctLaplaceIntegrationError(list(error = NA_real_))$se))
})

test_that("draws' defaults reach the engine, and a flag names the variational fit and sampling", {
  # No julia needed.
  control <- .ctLaplaceContinueDefaults
  expect_identical(control$draws_se, 0.05)
  expect_identical(control$draws_df, 4)
  expect_identical(.ctLaplaceContinuationArgs(control)$draws_df, 4)
  # The variational fit and the joint sample are named, whatever the move;
  # the refined fit is the variational fit's own check's to name.
  plain <- .ctLaplaceShiftMessage(0.63, "popsd_drift")
  wide <- .ctLaplaceShiftMessage(2.3, "popsd_mm_Y5")
  for (said in c(plain, wide)) {
    expect_match(said, "ctFitUpdate(fit, refit = TRUE, intoverpop = 'variational')",
      fixed = TRUE)
    expect_match(said, "ctFitUncertainty(fit, 'sample', intoverpop = 'none')", fixed = TRUE)
    expect_no_match(said, "'quadrature'", fixed = TRUE)
    expect_match(said, "Laplace approximation error", fixed = TRUE)
  }
  expect_match(.ctVariationalShiftMessage(1.4, "drift_x"),
    "ctFitUncertainty(fit, intoverpop = 'quadrature')", fixed = TRUE)
  # The step is a linearisation: a size below one standard error, a range
  # past it, where it has read moves of 10 se as 1 and of 1.6 as 3.8.
  expect_match(plain, "by about 0.63 standard errors (most: popsd_drift)", fixed = TRUE)
  expect_match(wide, "by a standard error or more (most: popsd_mm_Y5)", fixed = TRUE)
  expect_no_match(plain, "or more", fixed = TRUE)
  expect_no_match(wide, "2.3", fixed = TRUE)
  # Past a standard error: where the error comes from, and that fewer such
  # effects reduce it.
  expect_match(wide, "Fewer such random effects reduce it", fixed = TRUE)
  expect_no_match(plain, "Fewer", fixed = TRUE)
})

# The gated-gaps A14 config (review/LAPLACE-gated-gaps-2026-09-24.md): 40
# subjects of 6 waves, a random -log1p_exp DRIFT beside random T0MEANS and
# CINT, so three effects per subject and the soft-direction rule. Its data
# generator, copied from the gaps job's (dev/optimbench/cells.R, gg_genA).
.lc_a14_data <- function(seed = 2L, nsub = 40L, ntimes = 6L, mu = 3, sdp = 2.5) {
  set.seed(seed)
  baseline <- stats::rnorm(nsub, 2, 2)
  start <- stats::rnorm(nsub, baseline / 2, 1)
  raw <- stats::rnorm(nsub, mu + (baseline - 2) / 2, sdp)
  drift <- -log1p(exp(-raw))
  do.call(rbind, lapply(seq_len(nsub), function(i) {
    a <- drift[i]; decay <- exp(a)
    intercept <- (baseline[i] / a) * (decay - 1)
    innovation <- sqrt(0.25 * (exp(2 * a) - 1) / (2 * a))
    latent <- numeric(ntimes); latent[1] <- start[i]
    for (t in seq_len(ntimes - 1L)) latent[t + 1L] <- decay * latent[t] +
      intercept + stats::rnorm(1, 0, innovation)
    data.frame(id = i, time = seq_len(ntimes) - 1L,
      Y1 = latent + stats::rnorm(ntimes, 0, 0.5))
  }))
}

test_that("a continuation whose fixed-node model misleads it does not walk downhill", {
  skip_without_julia()
  # Slow because the failure needs the soft rule, so three effects a subject,
  # and this is the data it was measured on. The fixture above has two effects,
  # where the product rule applies, and passed under the old acceptance. A
  # smaller version of this config was not tried.
  skip_unless_slow("the A14 continuation (a 40-subject, three-effect Laplace fit)")
  model <- suppressMessages(ctModel(silent = TRUE, type = "ct", CINT = "cint",
    MANIFESTMEANS = 0, LAMBDA = matrix(1), DRIFT = "drift|-log1p_exp(-param)|TRUE"))
  set.seed(1)
  fit <- suppressWarnings(suppressMessages(ctFit(.lc_a14_data(), model,
    backend = "julia", intoverpop = "quadrature", cores = 1,
    optimcontrol = list(finishsamples = 100))))
  corr <- fit$laplace$correction
  tol <- .ctLaplaceContinueDefaults$value_tol
  expect_true(corr$status %in% c("continued", "no_gain"))
  # Rounds that kept a step on the fixed-point residual alone gave up 0.9 nats
  # of re-placed value here, ending 0.84 exact nats below where rounds kept
  # only on the value stopped (-398.81 against -397.97; Laplace -399.23); with
  # the one-node stiff complement the soft rule had before, 4.9 below Laplace.
  # The refined fit climbs one objective, and a run that ends lower than it
  # began keeps the Laplace optimum.
  if (identical(corr$status, "continued")) {
    expect_gte(corr$guard$change, -tol)
  } else {
    expect_equal(fit$estimate$raw, corr$laplace_estimate)
  }
  # A Hessian that could not serve keeps the fit's own uncertainty, at the
  # Laplace optimum, and recentres its draws.
  if (isTRUE(corr$applied) && identical(corr$hessian_at, "laplace_estimate")) {
    expect_identical(corr$draws, "recentred")
    expect_equal(as.numeric(fit$uncertainty$evaluated_at),
      as.numeric(corr$laplace_estimate))
  }
})
