# ctFit(intoverpop = 'variational'): each unit's random effects integrated by
# a lower bound fitted at every evaluation (variational.jl in the engine,
# `.ctBackendVariational()`).
#
# What is pinned here: on a model where every unit's integrand is Gaussian the
# bound is the integral, so the fit is Laplace's (exact there); on a
# nonlinear one the fit reports the random-effects check's integral with the
# bound below it and the check's step from the estimate, its estimate is the
# bound's maximum, the refined fit asked for from it ends where ctFit's
# refined fit does, and without the check it reports the bound; and the route
# is refused where it cannot apply.

.vf_linear_model <- function() {
  model <- suppressWarnings(suppressMessages(ctModel(
    type = "ct", manifestNames = "Y1", latentNames = "eta1",
    LAMBDA = matrix(1), T0MEANS = matrix(0), CINT = matrix(0),
    T0VAR = matrix(0.5), MANIFESTMEANS = matrix("mmean"))))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$param %in% "mmean"] <- TRUE
  model
}

.vf_linear_data <- function(nsubjects = 25, nobs = 6) {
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

# One random effect, on a `-log1p_exp` DRIFT, simulated here rather than by
# ctGenerate, whose draw stream moves.
.vf_nonlinear_model <- function() {
  model <- suppressMessages(ctModel(silent = TRUE, type = "ct", CINT = 0,
    MANIFESTMEANS = 0, LAMBDA = matrix(1), T0MEANS = matrix(0),
    DRIFT = "drift|-log1p_exp(-param)|TRUE"))
  model$pars$indvarying <- model$pars$param %in% "drift"
  model
}

.vf_nonlinear_data <- function(seed = 3L, nsubjects = 40L, ntimes = 8L) {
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

.vf_cache <- new.env(parent = emptyenv())
.vf_fit <- function(which, route) {
  key <- paste(which, route)
  if (!exists(key, envir = .vf_cache, inherits = FALSE)) {
    data <- if (identical(which, "linear")) .vf_linear_data() else .vf_nonlinear_data()
    model <- if (identical(which, "linear")) .vf_linear_model() else .vf_nonlinear_model()
    set.seed(1)
    assign(key, suppressWarnings(suppressMessages(ctFit(data, model,
      backend = "julia", intoverpop = route, cores = 2))), envir = .vf_cache)
  }
  get(key, envir = .vf_cache)
}

test_that("on Gaussian units the variational fit is Laplace's", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("linear", "variational")
  lf <- .vf_fit("linear", "laplace")
  expect_identical(vf$args$resolved$intoverpop, "variational")
  expect_identical(vf$estimate$loglik_method, "variational")
  # Every unit's bound reached its maximum, as the fit reports.
  expect_true(vf$laplace$inner_converged)
  # One function: value, gradient and curvature at the point each fit
  # reached, and away from both.
  for (at in list(lf$estimate$raw, vf$estimate$raw, lf$estimate$raw + 0.1)) {
    v <- ctsem:::.ctJuliaEvaluate(vf, pars = at, cores = 2)
    l <- ctsem:::.ctJuliaEvaluate(lf, pars = at, cores = 2)
    expect_equal(v$value, l$value, tolerance = 1e-10)
    expect_equal(v$gradient, l$gradient, tolerance = 1e-8)
    expect_equal(ctsem:::.ctBackendHessianColumns(vf$model_spec, at, seq_along(at)),
      ctsem:::.ctBackendHessianColumns(lf$model_spec, at, seq_along(at)),
      tolerance = 1e-6)
  }
  # The fits are two optimisations of it, each stopped within the
  # certification's gap of the maximum, so they meet to a small fraction of a
  # standard error rather than to the digit: one parameter here is barely
  # held by the data (raw se 14 to 22), the fits stopped 0.16 raw apart
  # along it, 3.7e-5 nats apart, and its curvature changes within that.
  expect_lt(max(abs(vf$estimate$raw - lf$estimate$raw) / lf$estimate$se), 0.05)
  expect_equal(vf$estimate$loglik, lf$estimate$loglik, tolerance = 1e-3)
  expect_equal(vf$estimate$loglik_lowerbound, vf$estimate$loglik, tolerance = 1e-3)
})

test_that("on a nonlinear model the bound lies below the reported log likelihood", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  qf <- .vf_fit("nonlinear", "quadrature")
  e <- vf$estimate
  expect_identical(e$loglik_method, "variational")
  expect_true(is.finite(e$loglik) && is.finite(e$loglik_lowerbound))
  expect_lte(e$loglik_lowerbound, e$loglik + 4 * e$loglik_se + e$loglik_bound)
  expect_equal(ctsem:::.ctFitOptimisedLoglik(vf), e$loglik_lowerbound)
  # The refined fit integrates every flagged unit numerically; the variational
  # estimate lies within a fifth of a standard error of it.
  expect_lt(max(abs(vf$estimate$raw - qf$estimate$raw) / qf$estimate$se), 0.2)
  expect_equal(e$loglik, qf$estimate$loglik, tolerance = 0.1)
  # The check's step from the estimate towards the integral's maximum, in the
  # bound's standard errors: small where the estimate is the refined fit's.
  expect_true(vf$variational$check$status %in% c("passed", "unresolved", "flagged"))
  expect_lt(vf$variational$check$max_shift, 0.2)
})

test_that("a variational fit's interval check and 'checked' run", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  check <- vf$uncertainty$details$normalcheck
  expect_null(check$failed)
  expect_gt(check$draws, 0)
  # 'checked' takes no coreset of an objective the engine cannot take one of.
  u <- suppressWarnings(suppressMessages(ctFitUncertainty(vf, "checked", cores = 2)))
  expect_true(all(is.finite(u$estimate$se)))
  # The joint sample's target is the Laplace objective of the same
  # specification; the bound's marginal is no sampler's.
  lf <- vf
  lf$model_spec$laplace$variational <- NULL
  joint <- ctsem:::.ctBackendSampleObjective(vf, list(marginal = FALSE))
  x <- as.numeric(vf$estimate$raw)
  module <- ctsem:::.ctJuliaModule(vf$model_spec$project)
  value <- function(o) as.numeric(ctsem:::.ctJuliaGet(module$ctsem_evaluate(o,
    ctsem:::.ctJuliaNumericVector(x), gradient = FALSE))$value)
  expect_equal(value(joint), value(ctsem:::.ctJuliaObjective(lf)))
  expect_error(ctsem:::.ctBackendSampleObjective(vf, list(marginal = TRUE)),
    "marginal cannot be sampled")
})

# The interval check on a variational fit solves its draws to a rough
# tolerance (`.ctVariationalCheckTolerance`), and the fit's own is back once
# it has run: what the objective's tolerance is while the check runs, read by
# a stand-in for the check, and after.
test_that("a variational fit's interval check solves its draws roughly", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  objective <- ctsem:::.ctJuliaObjective(vf)
  tolerance <- function() {
    old <- as.numeric(ctsem:::.ctJuliaCall(
      "ContinuousTimeSEM.ctsem_variational_tolerance!", objective, 1))
    ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_variational_tolerance!", objective, old)
    old
  }
  expect_equal(tolerance(), 1e-8)
  during <- NULL
  testthat::local_mocked_bindings(.ctOptimNormalCheck = function(gradients, est, cov,
    ...) {
    during <<- tolerance()
    list(draws = 0L, unusable = 0L, directions = matrix(0, length(est), 0L),
      slope = numeric(), shape = numeric(), widths = numeric(),
      parameters = integer(), centre = as.numeric(est))
  })
  suppressWarnings(suppressMessages(ctFitUncertainty(vf, cores = 2)))
  expect_equal(during, ctsem:::.ctVariationalCheckTolerance)
  expect_equal(tolerance(), 1e-8)
})

test_that("a variational fit is refined by quadrature from its own estimate", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  qf <- .vf_fit("nonlinear", "quadrature")
  rf <- suppressWarnings(suppressMessages(ctFitUncertainty(vf,
    intoverpop = "quadrature", cores = 2)))
  corr <- rf$laplace$correction
  expect_identical(corr$status, "continued")
  expect_true(corr$applied)
  # The climb started at the variational estimate, on the Laplace objective
  # with the units the check names against Laplace there flagged.
  expect_equal(corr$laplace_estimate, vf$estimate$raw)
  expect_null(rf$model_spec$laplace$variational)
  expect_gt(length(corr$check$carriers), 0)
  expect_true(all(corr$check$carriers %in% corr$flagged_units))
  expect_identical(rf$estimate$loglik_method, "quadrature")
  # It ends where ctFit(intoverpop = 'quadrature') ends from Laplace's
  # optimum, up to the units the screen flags at the two starts.
  expect_lt(max(abs(rf$estimate$raw - qf$estimate$raw) / qf$estimate$se), 0.1)
  expect_lt(abs(rf$estimate$loglik - qf$estimate$loglik), 0.1)
})

test_that("without the random-effects check a variational fit reports its bound", {
  skip_on_cran()
  skip_without_julia()
  set.seed(1)
  vf <- suppressWarnings(suppressMessages(ctFit(.vf_nonlinear_data(),
    .vf_nonlinear_model(), backend = "julia", intoverpop = "variational", cores = 2,
    optimcontrol = list(checks = FALSE))))
  e <- vf$estimate
  expect_identical(e$loglik_method, "variational_bound")
  expect_identical(e$loglik, e$loglik_lowerbound)
  expect_null(vf$variational)
  expect_equal(e$loglik, .vf_fit("nonlinear", "variational")$estimate$loglik_lowerbound,
    tolerance = 1e-4)
})

test_that("leave-one-out and the score tests read a variational fit's bound", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  est <- as.numeric(vf$estimate$raw)
  # The units' terms are their bounds, and a subject with every row withheld
  # scores nothing.
  ut <- ctsem:::.ctBackendUnitTerms(vf$model_spec, est)
  expect_equal(sum(ut$unit_loglik), vf$estimate$loglik_lowerbound, tolerance = 1e-6)
  training <- vf$model_spec$data
  training[training$id == unique(training$id)[3], "Y1"] <- NA
  tf <- ctsem:::.ctFitReplaceData(vf, training)
  # Other data under the fit are integrated by the bound as its own were
  # (`.ctFitReplaceData()`): such a subject's approximation is the prior, its
  # bound zero to the rule's error.
  expect_true(ctsem:::.ctBackendVariational(tf$model_spec))
  emptied <- ctsem:::.ctBackendUnitTerms(tf$model_spec, est, subjects = 3L)
  expect_equal(emptied$unit_loglik[3, 1], 0, tolerance = 1e-4)
  l <- suppressWarnings(suppressMessages(ctLOO(vf, folds = 4, cores = 2,
    casewiseApproximation = TRUE)))
  expect_true(all(is.finite(l$outsampleLogLikSubject)))
  expect_match(l$scoring, "variational bound")
  # A subject's row scores sum to its score on the bound, up to the inner
  # solves' tolerance.
  R <- ctsem:::.ctBackendRowScores(vf, est, diag(length(est)), 2)
  S <- ctsem:::.ctBackendScoreMatrix(vf, est, prior = FALSE)
  expect_lt(max(abs(rowsum(R, ctsem:::.ctFitRowSubject(vf)) - S)), 1e-3)
  # A sample takes the joint; ctLaplaceCheck reads the integral against the
  # bound.
  expect_identical(ctsem:::.ctBackendSampleRoute("laplace", requested = "variational"),
    "none")
  chk <- suppressWarnings(suppressMessages(ctLaplaceCheck(vf, cores = 2)))
  expect_identical(chk$approximation, "variational")
  expect_equal(chk$laplace, vf$estimate$loglik_lowerbound, tolerance = 1e-6)
  expect_equal(chk$gap, chk$quadrature - chk$laplace)
})

# Persons in studies: a manifest mean that varies at both levels (a Gaussian
# integrand, where the bound is the integral), and with `drift` a person-level
# drift through `-log1p_exp` beside it (not Gaussian).
.vf_nested_model <- function(drift = FALSE) {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", silent = TRUE,
    id = c("id", "study"), manifestNames = "Y1", latentNames = "eta1",
    LAMBDA = matrix(1), DRIFT = if (drift) "drift|-log1p_exp(-param)|TRUE" else
      matrix(-0.5), DIFFUSION = matrix(0.5), MANIFESTMEANS = matrix("mm"),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
  m$pars$indvarying <- m$pars$param %in% "mm" | (drift & m$pars$param %in% "drift")
  if (drift) m$pars$indvarying[m$pars$param %in% "drift"] <- "id"
  m
}

.vf_nested_data <- function(npersons = 40L, nstudies = 8L, ntimes = 8L, seed = 7L) {
  set.seed(seed)
  study <- rep(seq_len(nstudies), length.out = npersons)
  smean <- stats::rnorm(nstudies, 1, 0.7)
  rows <- lapply(seq_len(npersons), function(i) {
    a <- -log1p(exp(-stats::rnorm(1, 0.7, 0.6)))
    decay <- exp(a)
    innovation <- sqrt(0.25 * (exp(2 * a) - 1) / (2 * a))
    latent <- numeric(ntimes)
    latent[1] <- stats::rnorm(1, 0, 1)
    for (t in seq_len(ntimes - 1L)) latent[t + 1L] <- decay * latent[t] +
      stats::rnorm(1, 0, innovation)
    data.frame(id = i, study = study[i], time = seq_len(ntimes) - 1L,
      Y1 = smean[study[i]] + stats::rnorm(1, 0, 0.5) + latent +
        stats::rnorm(ntimes, 0, 0.3))
  })
  do.call(rbind, rows)
}

.vf_nested_fit <- function(drift, route) {
  key <- paste("nested", drift, route)
  if (!exists(key, envir = .vf_cache, inherits = FALSE)) {
    set.seed(1)
    assign(key, suppressWarnings(suppressMessages(ctFit(.vf_nested_data(),
      .vf_nested_model(drift), backend = "julia", intoverpop = route, cores = 2))),
      envir = .vf_cache)
  }
  get(key, envir = .vf_cache)
}

test_that("persons in studies: the tree family is Laplace's on a Gaussian integrand", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_nested_fit(FALSE, "variational")
  lf <- .vf_nested_fit(FALSE, "laplace")
  expect_identical(vf$estimate$loglik_method, "variational")
  expect_equal(vf$estimate$raw, lf$estimate$raw, tolerance = 1e-3)
  expect_equal(vf$estimate$loglik_lowerbound, vf$estimate$loglik, tolerance = 1e-3)
})

test_that("persons in studies with a random drift: the bound lies below the integral", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_nested_fit(TRUE, "variational")
  e <- vf$estimate
  expect_identical(e$loglik_method, "variational")
  expect_true(is.finite(e$loglik) && is.finite(e$loglik_lowerbound))
  expect_lte(e$loglik_lowerbound, e$loglik + 4 * e$loglik_se + e$loglik_bound)
})

test_that("a variational fit stays at the bound's maximum, and the refined fit is asked for", {
  skip_on_cran()
  skip_without_julia()
  # Persons in studies with a random drift, where the bound's slope and the
  # integral's differ at the bound's maximum. The fit stays there, as one
  # without the random-effects check does, and reports the check's integral
  # with the bound below it; ctFitUncertainty(fit, intoverpop = 'quadrature')
  # moves it to where ctFit's refined fit ends.
  vf <- .vf_nested_fit(TRUE, "variational")
  qf <- .vf_nested_fit(TRUE, "quadrature")
  set.seed(1)
  bf <- suppressWarnings(suppressMessages(ctFit(.vf_nested_data(), .vf_nested_model(TRUE),
    backend = "julia", intoverpop = "variational", cores = 2,
    optimcontrol = list(checks = FALSE))))
  se <- qf$estimate$se[seq_along(qf$estimate$raw)]
  apart <- function(f, to = qf) max(abs(f$estimate$raw - to$estimate$raw) / se)
  expect_lt(apart(vf, bf), 0.01)
  expect_false(is.null(vf$variational$check))
  expect_equal(vf$estimate$loglik_lowerbound, bf$estimate$loglik, tolerance = 1e-4)
  expect_lte(vf$estimate$loglik_lowerbound, vf$estimate$loglik + 4 * vf$estimate$loglik_se +
    vf$estimate$loglik_bound)
  expect_equal(vf$estimate$logposterior - vf$estimate$loglik,
    bf$estimate$logposterior - bf$estimate$loglik, tolerance = 0.5)
  rf <- suppressWarnings(suppressMessages(ctFitUncertainty(vf, intoverpop = "quadrature",
    cores = 2)))
  expect_identical(rf$estimate$loglik_method, "quadrature")
  expect_lt(apart(rf), apart(vf))
  expect_lt(apart(rf), 0.2)
})

test_that("a variational fit's subject effects are its approximations' means", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  est <- as.numeric(vf$estimate$raw)
  V <- ctsem:::.ctJuliaObjective(vf)
  # Each person's posterior mean of their drift effect by a dense grid of
  # their exact integrand, against the mean of their approximation and the
  # mode Laplace reports, in posterior sds.
  ctsem:::.ctJuliaEval(paste(
    "function _vf_test_means(V, x)",
    "  C = ContinuousTimeSEM",
    "  lap = V.laplace",
    "  lam = C._vf_solved(V, x)",
    "  theta = C._laplace_extend(lap, collect(Float64, x))",
    "  Ls = [Matrix{Float64}(M) for M in C._laplace_popchols(theta, lap.spec)]",
    "  aws = C._laplace_workspace!(lap, Float64, length(theta))",
    "  grid = collect(-8.0:0.005:8.0)",
    "  out = zeros(length(lam), 4)",
    "  for U in eachindex(lam)",
    "    g = [C._laplace_unit_objective_gradient(lap, U, theta, Ls, [u], aws).value for u in grid]",
    "    w = exp.(g .- maximum(g)); w ./= sum(w)",
    "    ex = sum(w .* grid)",
    "    out[U, :] = [C._vf_unit_mean(V.layouts[U], lam[U])[1],",
    "      C._laplace_newton_unit_mode(lap, U, theta, Ls, aws, zeros(1)).u[1], ex,",
    "      sqrt(sum(w .* (grid .- ex) .^ 2))]",
    "  end",
    "  out",
    "end", sep = "\n"))
  r <- matrix(as.numeric(ctsem:::.ctJuliaCall("Main._vf_test_means", V,
    ctsem:::.ctJuliaNumericVector(est))), ncol = 4)
  expect_lt(max(abs(r[, 1] - r[, 3]) / r[, 4]), 0.01)
  expect_gt(stats::median(abs(r[, 2] - r[, 3]) / r[, 4]), 0.05)
  # Each subject's raw drift is the population's shifted by that mean.
  module <- ctsem:::.ctJuliaModule(vf$model_spec$project)
  sv <- as.matrix(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_subject_values(V,
    ctsem:::.ctJuliaNumericVector(est), ti_effects = FALSE)))
  drift <- match("drift", ctsem:::.ctBackendRawParameterNames(vf, length(est)))
  expect_equal(cor(sv[, drift], r[, 1]), 1, tolerance = 1e-6)
  # And the readers of the effects run on them.
  expect_equal(dim(ctSubjectPars(vf)), c(1L, 40L, 1L))
  expect_true(nrow(suppressMessages(ctKalman(vf, subjects = 1:2))) > 0)
  ex <- ctExtract(vf, subjectMatrices = TRUE, nsamples = 10)
  expect_false(is.null(ex))
})

test_that("a variational fit's predictions from earlier rows are its approximations'", {
  skip_on_cran()
  skip_without_julia()
  vf <- .vf_fit("nonlinear", "variational")
  est <- as.numeric(vf$estimate$raw)
  xx <- ctsem:::.ctJuliaNumericVector(est)
  V <- ctsem:::.ctJuliaObjective(vf)
  module <- ctsem:::.ctJuliaModule(vf$model_spec$project)
  seq <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(V, xx))
  lap <- ctsem:::.ctJuliaCall("getfield", V, ctsem:::.ctJuliaEval(":laplace"))
  lseq <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(lap, xx))
  subject <- as.integer(seq$subject)
  last <- vapply(split(seq_along(subject), subject), max, integer(1))
  # A subject's rows sum to its unit's bound, as a Laplace fit's rows sum to
  # its Laplace term.
  bound <- as.numeric(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_evaluate(V,
    xx))$unit_loglik)
  expect_equal(as.numeric(tapply(seq$llrow, subject, sum)), bound, tolerance = 1e-6)
  # Given the whole record, the effect is the mean of the fit's approximation,
  # which shifts the subject's own drift: the two solve it from different
  # starts to the bound's tolerance, which leaves the mean 1e-4 sds or so apart.
  sv <- as.matrix(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_subject_values(V,
    xx, ti_effects = FALSE)))
  drift <- match("drift", ctsem:::.ctBackendRawParameterNames(vf, length(est)))
  sd <- sqrt(seq$effectcov[2, last, 1, 1])
  expect_lt(max(abs(seq$effect[2, last, 1] - (sv[, drift] - est[drift])) / sd), 1e-3)
  # The mean is not the mode Laplace's rows take: a median of 0.05 posterior
  # sds apart and more on these short records.
  expect_gt(stats::median(abs(seq$effect[2, last, 1] - lseq$effect[2, last, 1]) / sd),
    0.05)
  expect_true(all(is.finite(seq$y[1, , 1])) && all(seq$ycov[1, , 1, 1] > 0))
  said <- capture_messages(ctKalman(vf, subjects = 1:2))
  expect_true(any(grepl("^Variational fit: predicted", said)))
})

# A person-specific loading whose sign the data barely say: each person's
# posterior has two maxima, one each side of zero (test-julia-laplace-modes.R's
# sign fixture), so each unit's bound has an optimum near each.
.vf_sign_data <- function() {
  set.seed(3)
  n <- 12; nt <- 8
  d <- data.frame(id = rep(1:n, each = nt), time = rep(0:(nt - 1), n))
  lambda <- 1.5 * sample(c(-1, 1), n, TRUE)
  eta <- unlist(lapply(1:n, function(i) {
    e <- numeric(nt)
    e[1] <- stats::rnorm(1)
    for (t in 2:nt) e[t] <- 0.6 * e[t - 1] + stats::rnorm(1, 0, 0.8)
    e
  }))
  d$Y1 <- lambda[d$id] * eta + stats::rnorm(n * nt, 0, 0.3)
  d
}

.vf_sign_model <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", id = "id",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix("lambda"),
    DRIFT = matrix(-0.5), DIFFUSION = matrix(0.8), MANIFESTVAR = matrix(0.3),
    MANIFESTMEANS = matrix(0), T0MEANS = matrix(0), T0VAR = matrix(1),
    CINT = matrix(0))))
  m$pars$indvarying <- m$pars$param %in% "lambda"
  m$pars$transform[m$pars$param %in% "lambda"] <- "param"
  m
}

test_that("a variational fit keeps its approximations, and a stage that reads it holds them", {
  skip_on_cran()
  skip_without_julia()
  # The bound's own maximum, without the random-effects check, so the line and
  # the holds read the bound alone.
  set.seed(1)
  vf <- suppressWarnings(suppressMessages(ctFit(.vf_sign_data(), .vf_sign_model(),
    backend = "julia", intoverpop = "variational", cores = 2,
    optimcontrol = list(checks = FALSE))))
  e <- vf$estimate
  modes <- ctsem:::.ctJuliaFitModes(vf)
  expect_identical(modes$units, 1:12)
  spec <- structure(vf$model_spec, class = c("ctJuliaModel", "ctFitModel"))
  value <- function(x) as.numeric(ctJuliaEvaluate(spec, x, gradient = FALSE,
    cores = 1L)$value)
  at <- value(e$raw)
  # Outside a run an evaluation keeps nothing, so a line through the estimate
  # reads the same whichever way it is walked, and without a jump. The
  # loadings' spread is small at the estimate, so a step of a standard error
  # in their mean moves every person's maximum several of its sds, and a
  # person far from its approximation starts from its Laplace approximation
  # at the point.
  grid <- e$raw[1] + seq(-2, 2, by = 0.25) * e$se[1]
  out <- vapply(grid, function(a) value(c(a, e$raw[2])), numeric(1))
  back <- rev(vapply(rev(grid), function(a) value(c(a, e$raw[2])), numeric(1)))
  expect_identical(out, back)
  bend <- abs(diff(out, differences = 2))
  expect_lt(max(bend), 2 * stats::median(bend))
  # An objective built from the specification alone, as a reader that is
  # handed no fit builds it in a new session, read first at the mirrored
  # loading, follows other optima; the fit's held approximations give the
  # fit's value back.
  cache <- get(".ct_julia_cache", envir = asNamespace("ctsem"))
  cache$objectives <- new.env(parent = emptyenv())
  invisible(value(c(-e$raw[1], e$raw[2])))
  held <- local({
    expect_identical(ctsem:::.ctJuliaHoldModes(spec, modes), 12L)
    value(e$raw)
  })
  expect_equal(held, at, tolerance = 1e-6)
  # An objective built for the stored fit, as a new session builds it, starts
  # from the fit's approximations, so read first at the mirrored loading it
  # still gives the fit's value at the estimate.
  cache$objectives <- new.env(parent = emptyenv())
  invisible(ctsem:::.ctJuliaObjective(vf))
  invisible(value(c(-e$raw[1], e$raw[2])))
  expect_equal(value(e$raw), at, tolerance = 1e-6)
  # The random-effects check's integral (`.ctVariationalLoglik()`), which the
  # fit reports, is at least the bound wherever its
  # draws, centred on one of Laplace's maxima, would have missed the other's
  # mass: unfloored, it came out 3.7 nats under the bound here.
  checked <- ctsem:::.ctVariationalLoglik(vf, cores = 2L, quiet = TRUE)
  expect_identical(checked$estimate$loglik_method, "variational")
  expect_gte(checked$estimate$loglik, checked$estimate$loglik_lowerbound -
    3 * checked$estimate$loglik_se)
})

test_that("the refined fit from a variational fit reaches the integral's maximum far from the bound's", {
  skip_on_cran()
  skip_without_julia()
  # The bound has two maxima here: a wide spread of loadings, 7 nats below the
  # integral's maximum, and every person sharing one sign, where the bound is
  # the integral. Each person started from their Laplace approximation, the
  # fit reaches the second, which the random-effects check passes.
  set.seed(1)
  qf <- suppressWarnings(suppressMessages(ctFit(.vf_sign_data(), .vf_sign_model(),
    backend = "julia", intoverpop = "quadrature", cores = 2)))
  set.seed(1)
  lf <- suppressWarnings(suppressMessages(ctFit(.vf_sign_data(), .vf_sign_model(),
    backend = "julia", intoverpop = "variational", cores = 2)))
  expect_identical(lf$variational$check$status, "passed")
  expect_lt(abs(lf$estimate$loglik - qf$estimate$loglik), 0.01)
  expect_lt(abs(lf$estimate$raw[1] - qf$estimate$raw[1]) / qf$estimate$se[1], 0.05)
  # Started from the prior, the fit stays at the first and says the estimate
  # would move, naming the refined fit; asked for, that ends where ctFit's
  # does.
  cache <- get(".ct_julia_cache", envir = asNamespace("ctsem"))
  cache$objectives <- new.env(parent = emptyenv())
  ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_variational_laplace_start!(false)")
  on.exit(ctsem:::.ctJuliaEval(
    "ContinuousTimeSEM.ctsem_set_variational_laplace_start!(true)"), add = TRUE)
  said <- character()
  set.seed(1)
  vf <- withCallingHandlers(ctFit(.vf_sign_data(), .vf_sign_model(),
    backend = "julia", intoverpop = "variational", cores = 2),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_variational_laplace_start!(true)")
  expect_gt(qf$estimate$loglik - vf$estimate$loglik, 3)
  expect_identical(vf$variational$check$status, "flagged")
  expect_true(any(grepl("ctFitUncertainty(fit, intoverpop = 'quadrature')", said,
    fixed = TRUE)))
  rf <- suppressWarnings(suppressMessages(ctFitUncertainty(vf, intoverpop = "quadrature",
    cores = 2)))
  expect_lt(abs(rf$estimate$loglik - qf$estimate$loglik), 0.01)
  expect_lt(abs(rf$estimate$raw[1] - qf$estimate$raw[1]) / qf$estimate$se[1], 0.05)
})

test_that("the check's draws on a variational fit take each unit's approximation as a proposal", {
  skip_on_cran()
  skip_without_julia()
  # Fit-free, the nonlinear drift model. A unit handed an approximation of its
  # posterior draws from it beside Laplace's normal; every other unit's draws
  # are as they were, to the last digit, and the unit's integral is the same
  # to its error. The check on the variational objective hands every unit its
  # own approximation.
  spec <- suppressWarnings(suppressMessages(ctFit(.vf_nonlinear_data(),
    .vf_nonlinear_model(), backend = "julia", intoverpop = "variational",
    fit = FALSE)))
  handle <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  V <- ctsem:::.ctJuliaObjective(handle)
  set.seed(2)
  x <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.2)
  ctsem:::.ctJuliaEval(paste(
    "function _vf_test_proposals(V, x)",
    "  C = ContinuousTimeSEM; xs = collect(Float64, x)",
    "  C.ctsem_variational_evaluate(V, xs)",
    "  one = Dict(1 => C._vf_unit_moments(V.layouts[1], V.lam[1]))",
    "  kw = (seeds=1:2, expansion=false, unit_scores=false)",
    "  a = C.ctsem_laplace_check(V.laplace, xs; kw...)",
    "  b = C.ctsem_laplace_check(V.laplace, xs; proposals=one, kw...)",
    "  v = C.ctsem_laplace_check(V, xs; kw...)",
    "  (a=a.check_unit, b=b.check_unit, v=v.check_unit, ase=a.check_se,",
    "    bse=b.check_se, vse=v.check_se)",
    "end", sep = "\n"))
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main._vf_test_proposals", V,
    ctsem:::.ctJuliaNumericVector(x)))
  a <- as.matrix(r$a); b <- as.matrix(r$b); v <- as.matrix(r$v)
  expect_equal(b[-1, ], a[-1, ], tolerance = 0)
  expect_false(isTRUE(all.equal(b[1, ], a[1, ], tolerance = 0)))
  se <- function(s) sqrt(mean(as.matrix(s)[1, ]^2) / ncol(a))
  expect_lt(abs(mean(b[1, ]) - mean(a[1, ])), 4 * sqrt(se(r$ase)^2 + se(r$bse)^2))
  expect_true(all(rowSums(abs(v - a)) > 0))
  total <- function(m, s) c(sum(rowMeans(m)), sqrt(sum(rowMeans(as.matrix(s)^2)) / ncol(m)))
  ta <- total(a, r$ase); tv <- total(v, r$vse)
  expect_lt(abs(tv[1] - ta[1]), 4 * sqrt(ta[2]^2 + tv[2]^2))
})

test_that("a unit's nodes span only the coordinates its data reach", {
  skip_on_cran()
  skip_without_julia()
  # Two binary items with an intercept each, the second never answered by six
  # people: their second coordinate reaches nothing, and on the product rule
  # the bound over the first alone is the bound over both. On the Gaussian
  # family throughout (no unit offered the bending family) that coordinate
  # holds no parameters either.
  set.seed(5)
  data <- do.call(rbind, lapply(1:16, function(i) {
    eta <- as.numeric(stats::arima.sim(list(ar = 0.6), 8))
    b <- stats::rnorm(2, 0, 0.8)
    y2 <- stats::rbinom(8, 1, stats::plogis(eta + b[2]))
    if (i <= 6) y2[] <- NA
    data.frame(id = i, time = 0:7, Y1 = stats::rbinom(8, 1, stats::plogis(eta + b[1])),
      Y2 = y2)
  }))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = c("Y1", "Y2"), latentNames = "eta1", LAMBDA = matrix(1, 2, 1),
    manifesttype = c(1, 1), MANIFESTMEANS = matrix(c("mm1", "mm2"), 2, 1),
    MANIFESTVAR = matrix(0, 2, 2), T0MEANS = matrix(0), CINT = matrix(0), silent = TRUE)))
  model$pars$indvarying <- model$pars$param %in% c("mm1", "mm2")
  spec <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    intoverpop = "variational", fit = FALSE)))
  spec <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  invisible(ctsem:::.ctJuliaModule(spec$project))
  set.seed(2)
  x <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.2)
  cache <- get(".ct_julia_cache", envir = asNamespace("ctsem"))
  read <- function(prune, family = "auto") {
    ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_laplace_prune!", prune)
    on.exit(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_laplace_prune!", TRUE))
    cache$objectives <- new.env(parent = emptyenv())
    s <- spec
    s$laplace$variational$family <- family
    info <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall(
      "ContinuousTimeSEM.ctsem_variational_info", ctsem:::.ctJuliaObjective(s)))
    r <- ctJuliaEvaluate(s, x, gradient = TRUE, cores = 1L)
    list(nodes = as.numeric(info$nodes), parameters = as.numeric(info$parameters),
      value = as.numeric(r$value), gradient = as.numeric(r$gradient))
  }
  all <- read(FALSE)
  reached <- read(TRUE)
  gauss_all <- read(FALSE, "gauss")
  gauss_reached <- read(TRUE, "gauss")
  cache$objectives <- new.env(parent = emptyenv())
  expect_identical(all$nodes, rep(9, 16))
  expect_identical(reached$nodes, c(rep(3, 6), rep(9, 10)))
  expect_identical(reached$parameters, rep(5, 16))
  expect_equal(reached$value, all$value, tolerance = 1e-8)
  expect_equal(reached$gradient, all$gradient, tolerance = 1e-6)
  expect_identical(gauss_all$parameters, rep(5, 16))
  expect_identical(gauss_reached$parameters, c(rep(2, 6), rep(5, 10)))
  expect_identical(gauss_reached$nodes, reached$nodes)
  expect_equal(gauss_reached$value, gauss_all$value, tolerance = 1e-8)
  expect_equal(gauss_reached$gradient, gauss_all$gradient, tolerance = 1e-6)
})

test_that("a nested unit holds parameters only for the coordinates its data reach", {
  skip_on_cran()
  skip_without_julia()
  # Studies of four persons answering two binary items, an intercept for each
  # at both levels: two persons a study never answer the second, and in the
  # fourth study nobody does. Each study's parameters lose the unreached
  # persons' second coordinates and their rows, and the fourth study its own
  # second coordinate too; on the product rule the bound is the same.
  set.seed(6)
  data <- do.call(rbind, lapply(1:16, function(i) {
    s <- (i - 1L) %/% 4L + 1L
    eta <- as.numeric(stats::arima.sim(list(ar = 0.6), 8))
    b <- stats::rnorm(2, 0, 0.8)
    y2 <- stats::rbinom(8, 1, stats::plogis(eta + b[2]))
    if (s == 4L || (i - 1L) %% 4L < 2L) y2[] <- NA
    data.frame(id = i, study = s, time = 0:7,
      Y1 = stats::rbinom(8, 1, stats::plogis(eta + b[1])), Y2 = y2)
  }))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", id = c("id", "study"),
    manifestNames = c("Y1", "Y2"), latentNames = "eta1", LAMBDA = matrix(1, 2, 1),
    manifesttype = c(1, 1), MANIFESTMEANS = matrix(c("mm1", "mm2"), 2, 1),
    MANIFESTVAR = matrix(0, 2, 2), T0MEANS = matrix(0), CINT = matrix(0), silent = TRUE)))
  model$pars$indvarying <- model$pars$param %in% c("mm1", "mm2")
  spec <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    intoverpop = "variational", fit = FALSE)))
  spec <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  spec$laplace$variational$rule <- "product"
  invisible(ctsem:::.ctJuliaModule(spec$project))
  set.seed(2)
  x <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.2)
  cache <- get(".ct_julia_cache", envir = asNamespace("ctsem"))
  read <- function(prune) {
    ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_laplace_prune!", prune)
    on.exit(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_laplace_prune!", TRUE))
    cache$objectives <- new.env(parent = emptyenv())
    info <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall(
      "ContinuousTimeSEM.ctsem_variational_info", ctsem:::.ctJuliaObjective(spec)))
    r <- ctJuliaEvaluate(spec, x, gradient = TRUE, cores = 1L)
    list(parameters = as.numeric(info$parameters), value = as.numeric(r$value),
      gradient = as.numeric(r$gradient))
  }
  all <- read(FALSE)
  reached <- read(TRUE)
  cache$objectives <- new.env(parent = emptyenv())
  expect_identical(all$parameters, rep(41, 4))
  expect_identical(reached$parameters, c(31, 31, 31, 14))
  expect_equal(reached$value, all$value, tolerance = 1e-8)
  expect_equal(reached$gradient, all$gradient, tolerance = 1e-6)
})

# Fit-free: what a variational fit the check flagged says.
test_that("a flagged variational fit names the refined fit", {
  said <- ctsem:::.ctVariationalShiftMessage(1.4, "drift_x")
  expect_match(said, "a standard error or more")
  expect_match(said, "(most: drift_x)", fixed = TRUE)
  expect_match(said, "intoverpop = 'quadrature'", fixed = TRUE)
  expect_match(ctsem:::.ctVariationalShiftMessage(0.4, "x"), "about 0.4 standard errors")
})

test_that("intoverpop = 'variational' is refused where it cannot apply", {
  skip_on_cran()
  expect_error(suppressWarnings(suppressMessages(ctFit(.vf_linear_data(5, 3),
    .vf_linear_model(), backend = "stan", intoverpop = "variational"))),
    "needs backend = 'julia'")
  expect_error(suppressWarnings(suppressMessages(ctFit(.vf_linear_data(5, 3),
    .vf_linear_model(), backend = "julia", intoverpop = "variational",
    optimize = FALSE))), "fits by optimizing")
})
