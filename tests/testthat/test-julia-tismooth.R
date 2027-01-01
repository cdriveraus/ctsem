# Smooth TI predictor terms, s() in TIpredNames (R/ctTIpredSmooth.R).
#
# The checks against independent answers come first and fit nothing: the
# basis's penalty is the integrated squared second derivative with a line as
# its null space, and the Fellner-Schall update reaches the REML smoothing
# parameter of a Gaussian mixed model, which has a closed form. Then one fit
# with a curve in age, recovered and reported.

test_that("TIpredNames takes a formula of names and smooths", {
  m <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), CINT = matrix("cint"), MANIFESTMEANS = matrix(0),
    TIpredNames = ~ s(age, k = 6) + female, tipredDefault = TRUE))
  expect_equal(m$TIpredNames, c("age_lin", paste0("age_s", 1:4), "female"))
  expect_equal(m$TIsmooths$age$penalised, paste0("age_s", 1:4))
  # Under tipredDefault = TRUE a smooth reaches the parameters that vary
  # between persons; a linear predictor every free one.
  pars <- m$pars[!is.na(m$pars$param), ]
  varies <- pars$indvarying %in% TRUE
  expect_true(all(pars$age_s1_effect[varies] == "TRUE"))
  expect_true(all(pars$age_s1_effect[!varies] == "FALSE"))
  expect_true(all(pars$female_effect == "TRUE"))
  # A cell names the covariate to take the smooth.
  m2 <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), CINT = matrix("cint"), MANIFESTMEANS = matrix(0),
    DRIFT = matrix("dr||||age"), TIpredNames = ~ s(age, k = 5)))
  dr <- m2$pars$param %in% "dr"
  expect_true(all(unlist(m2$pars[dr, paste0(m2$TIpredNames, "_effect")]) == "TRUE"))
  expect_error(suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), DRIFT = matrix("dr||||age=0.5"),
    TIpredNames = ~ s(age, k = 5))), "estimated whole")
  expect_error(suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), DRIFT = matrix("dr||||age_s1"),
    TIpredNames = ~ s(age, k = 5))), "name the covariate")
  expect_error(ctsem:::.ctTIpredParseFormula(~ s(age, k = 3)), "at least 4")
  expect_error(ctsem:::.ctTIpredParseFormula(~ s(age) + age), "both")
  expect_error(ctsem:::.ctTIpredParseFormula(~ log(age)), "covariate names")
})

test_that("the basis is centred, its line unpenalised and the rest an identity penalty", {
  set.seed(3)
  x <- runif(200)
  basis <- ctsem:::.ctTIsmoothBuild(x, 8, "x")
  X <- ctsem:::.ctTIsmoothEval(basis, x)
  expect_equal(unname(colMeans(X)), rep(0, 7), tolerance = 1e-10)
  # The first column is the centred covariate at unit spread.
  expect_equal(as.numeric(X[, 1]), as.numeric(scale(x)) * sqrt(200 / 199),
    tolerance = 1e-8)
  # The integrated squared second derivative, by a fine Riemann sum: zero on
  # the line, the identity (up to one scale) on the rest.
  fine <- seq(0, 1, length.out = 20001)
  B2 <- ctsem:::.ctTIsmoothBSpline(basis$knots, fine, 2L) %*% basis$transform
  S <- crossprod(B2) * (fine[2] - fine[1])
  expect_equal(unname(S / S[2, 2]), diag(c(0, rep(1, 6))), tolerance = 1e-3)
  # Beyond the data the curve continues as a line.
  out <- ctsem:::.ctTIsmoothEval(basis, c(-1, -0.5, 0))
  expect_equal(unname(out[2, ] - out[1, ]), unname(out[3, ] - out[2, ]),
    tolerance = 1e-8)
})

test_that("the Fellner-Schall update reaches the REML smoothing parameter", {
  # y = X0 beta + Z b + e, e ~ N(0, 1): a Gaussian mixed model, where the
  # quadratic model is exact and REML has a closed form.
  set.seed(3)
  n <- 200
  x <- runif(n)
  X0 <- cbind(1, x)
  basis <- ctsem:::.ctTIsmoothBuild(x, 8, "x")
  Z <- ctsem:::.ctTIsmoothEval(basis, x)[, -1]
  y <- 1 + 2 * x + sin(6 * x) + rnorm(n)
  C <- cbind(X0, Z)
  m <- ncol(Z)
  pen <- 2 + seq_len(m)
  penalty <- data.frame(term = "s(x)", param = "p", m = m, lambda = 10)
  penalty$index <- list(pen)
  info <- crossprod(C)
  info[cbind(pen, pen)] <- info[cbind(pen, pen)] + 10
  theta <- as.numeric(solve(info, crossprod(C, y)))
  gradient <- as.numeric(crossprod(C, y - C %*% theta)) - c(0, 0, rep(10, m)) * theta
  gfs <- ctsem:::.ctTIsmoothLambda(penalty, -info, theta, gradient)
  reml <- function(logtau2) {
    V <- diag(n) + exp(logtau2) * tcrossprod(Z)
    Vi <- solve(V)
    XtVi <- crossprod(X0, Vi)
    beta <- solve(XtVi %*% X0, XtVi %*% y)
    r <- y - X0 %*% beta
    -0.5 * as.numeric(determinant(V)$modulus + determinant(XtVi %*% X0)$modulus +
      crossprod(r, Vi %*% r))
  }
  best <- stats::optimize(function(l) -reml(l), c(-15, 10), tol = 1e-10)$minimum
  expect_equal(gfs$lambda, exp(-best), tolerance = 1e-4)
  # The step's gain is the restricted likelihood's, and what theta had still to
  # gain at the smoothing parameter it came with.
  expect_equal(gfs$gain, reml(-log(gfs$lambda)) - reml(-log(penalty$lambda)) +
    sum(gradient * solve(info, gradient)) / 2, tolerance = 1e-6)
  # And the quadratic model's optimum is the penalised fit at that lambda.
  info2 <- crossprod(C)
  info2[cbind(pen, pen)] <- info2[cbind(pen, pen)] + gfs$lambda
  expect_equal(gfs$point, as.numeric(solve(info2, crossprod(C, y))),
    tolerance = 1e-8)
  # With a parameter the data say nothing about, the information is singular,
  # as a large fit's is along its flat directions: the update reads the
  # directions with curvature and reaches the same smoothing parameter, and the
  # point stays put along the one without. `solve()` stopped the affect
  # pilot's fit there after an 11-hour optimisation.
  flat <- matrix(0, ncol(C) + 1, ncol(C) + 1)
  flat[seq_len(ncol(C)), seq_len(ncol(C))] <- info
  again <- ctsem:::.ctTIsmoothLambda(penalty, -flat, c(theta, 0.3), c(gradient, 0))
  expect_equal(again$lambda, gfs$lambda, tolerance = 1e-8)
  expect_equal(again$edf, gfs$edf, tolerance = 1e-8)
  expect_equal(again$point, c(gfs$point, 0.3), tolerance = 1e-8)
})

test_that("a smoothing pass starts no lower than the last one ended", {
  # A quadratic objective takes the step's point as it is.
  quadratic <- function(x) -sum((x - c(1, 2))^2)
  expect_equal(ctsem:::.ctTIsmoothStart(c(0, 0), c(1, 2), quadratic), c(1, 2))
  # One with a wall past the optimum, or none at all there, halves the step.
  wall <- function(x) if (x > 3) -Inf else if (x > 2) NaN else -(x - 1)^2
  expect_equal(ctsem:::.ctTIsmoothStart(0, 8, wall), 2)
  expect_equal(ctsem:::.ctTIsmoothStart(0, 6, wall), 1.5)
  # And where no shorter step is as good, the pass starts where it was.
  expect_equal(ctsem:::.ctTIsmoothStart(1, 8, wall), 1)
  # A point the objective stops at has no value either; where the pass ended
  # an error is the fit's.
  stops <- function(x) if (x > 2) stop("outside the support") else -(x - 1)^2
  expect_equal(ctsem:::.ctTIsmoothStart(0, 8, stops), 2)
  expect_error(ctsem:::.ctTIsmoothStart(3, 8, stops), "outside the support")
})

test_that("smooths are refused where they cannot be estimated", {
  dat <- data.frame(id = rep(1:3, each = 3), time = rep(0:2, 3), Y1 = rnorm(9),
    age = rep(c(20, 30, 40), each = 3))
  m <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), CINT = matrix("cint||||age"), MANIFESTMEANS = matrix(0),
    TIpredNames = ~ s(age, k = 4)))
  expect_error(suppressMessages(ctFit(dat, m, backend = "stan", fit = FALSE)),
    "backend='julia'")
  within <- dat
  within$age[2] <- 21
  expect_error(suppressMessages(ctFit(within, m, backend = "julia", fit = FALSE)),
    "varies within persons")
  few <- dat
  expect_error(ctsem:::.ctTIsmoothData(m, few), "distinct values")
  # A person without a value is held at the value the imputation model
  # predicts for them; here, with nothing else known, their study's mean shrunk
  # towards everyone's, and everyone's where the study has no values.
  set.seed(1)
  persons <- data.frame(id = 1:12, study = rep(1:3, each = 4),
    age = c(21, 25, 33, NA, 61, 67, 72, 78, NA, NA, NA, NA))
  long <- persons[rep(1:12, each = 2), ]
  long$time <- rep(0:1, 12)
  long$Y1 <- rnorm(24)
  long$age[3] <- NA
  nested <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), CINT = matrix("cint||||age"), MANIFESTMEANS = matrix(0),
    id = c("id", "study"), TIpredNames = ~ s(age, k = 4)))
  out <- suppressWarnings(expect_message(ctsem:::.ctTIsmoothData(nested, long,
    includeOutcome = FALSE), "5 persons"))
  basis <- out$model$TIsmooths$age$basis
  at <- function(a) as.numeric(ctsem:::.ctTIsmoothEval(basis, a))
  row <- function(i) as.numeric(out$data[out$data$id == i,
    out$model$TIsmooths$age$columns][1L, ])
  # A value on any of a person's rows is theirs.
  expect_equal(row(2), at(25))
  everyone <- mean(c(21, 25, 33, 61, 67, 72, 78))
  study1 <- mean(c(21, 25, 33))
  imputed <- ctsem:::.ctTIImpute("age", c(21, 25, 33, NA, 61, 67, 72, 78, NA),
    NULL, includeOutcome = FALSE, group = rep(1:3, c(4, 4, 1)))
  expect_gt(imputed$mu[1L], study1)
  expect_lt(imputed$mu[1L], everyone)
  expect_equal(imputed$mu[2L], everyone)
  expect_gt(imputed$sigma[2L], imputed$sigma[1L])
  expect_equal(row(4), at(imputed$mu[1L]))
  expect_equal(row(9), at(everyone))
})

test_that("a smooth covariate is imputed from the person's other data", {
  # A covariate that is close to a time dependent predictor's mean is
  # recovered from it for the persons who lack it.
  set.seed(3)
  n <- 60
  td <- rnorm(n)
  persons <- data.frame(id = 1:n, age = 40 + 10 * td + rnorm(n, 0, 1))
  persons$age[1:5] <- NA
  long <- persons[rep(1:n, each = 3), ]
  long$time <- rep(0:2, n)
  long$Y1 <- rnorm(3 * n)
  long$TD1 <- rep(td, each = 3)
  m <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    LAMBDA = diag(1), CINT = matrix("cint||||age"), MANIFESTMEANS = matrix(0),
    TDpredNames = "TD1", TIpredNames = ~ s(age, k = 5)))
  out <- suppressMessages(ctsem:::.ctTIsmoothData(m, long,
    includeOutcome = FALSE))
  basis <- out$model$TIsmooths$age$basis
  imputed <- out$data$age_lin[match(1:5, out$data$id)]
  truth <- ctsem:::.ctTIsmoothEval(basis, 40 + 10 * td[1:5])[, 1]
  expect_lt(max(abs(imputed - truth)), 0.1)
})

test_that("the imputation model is each person's, from all they have", {
  set.seed(2)
  n <- 200
  x <- rnorm(n)
  z <- rnorm(n)
  target <- 2 * x - z + rnorm(n, 0, 0.3)
  truth <- target
  target[1:3] <- NA
  inputs <- cbind(x = x, z = z)
  inputs[2, "z"] <- NA
  inputs[3, ] <- NA
  out <- ctsem:::.ctTIImpute("t", target, inputs, includeOutcome = FALSE)
  expect_equal(out$person, 1:3)
  # Both inputs, one, none: each person's own model, and its own residual sd.
  expect_lt(abs(out$mu[1L] - (2 * x[1] - z[1])), 0.2)
  expect_lt(abs(out$mu[2L] - 2 * x[2]), 0.4)
  expect_equal(out$mu[3L], mean(target, na.rm = TRUE))
  expect_lt(out$sigma[1L], out$sigma[2L])
  expect_lt(out$sigma[2L], out$sigma[3L])
  expect_equal(out$sigma[3L], stats::sd(target, na.rm = TRUE))
  # A column the data cannot separate from another is dropped, not fatal.
  twin <- cbind(inputs, x2 = 2 * inputs[, "x"])
  same <- ctsem:::.ctTIImpute("t", target, twin, includeOutcome = FALSE)
  expect_equal(same$mu, out$mu)
  # Held within the observed range.
  far <- inputs
  far[1, "x"] <- 50
  expect_equal(ctsem:::.ctTIImpute("t", target, far,
    includeOutcome = FALSE)$mu[1L], max(target, na.rm = TRUE))
})

# One fit: a random intercept whose mean is a curve in age, and a model whose
# initial level varies with it, as a stationary process's does.
.tismooth_data <- function() {
  set.seed(11)
  n <- 120
  tp <- 10
  age <- runif(n, 20, 80)
  curve <- function(a) 0.6 * sin(2 * pi * (a - 20) / 60)
  drift <- -0.5
  A <- exp(drift)
  Q <- (1 - A^2) / (-2 * drift)
  rows <- lapply(seq_len(n), function(i) {
    cint <- curve(age[i]) + stats::rnorm(1, 0, 0.2)
    mu <- -cint / drift
    eta <- mu + stats::rnorm(1, 0, sqrt(1 / (-2 * drift)))
    y <- numeric(tp)
    for (t in seq_len(tp)) {
      if (t > 1) eta <- A * eta + (1 - A) * mu + stats::rnorm(1, 0, sqrt(Q))
      y[t] <- eta + stats::rnorm(1, 0, 0.4)
    }
    data.frame(id = i, time = seq_len(tp) - 1, Y1 = y, age = age[i])
  })
  list(data = do.call(rbind, rows), curve = curve)
}

.tismooth_model <- function() ctModel(type = "ct", n.latent = 1, n.manifest = 1,
  LAMBDA = diag(1), DRIFT = matrix("drift"), DIFFUSION = matrix("diff"),
  MANIFESTVAR = matrix("mvar"), CINT = matrix("cint||||age"),
  T0MEANS = matrix("t0m||||"), T0VAR = matrix("t0v"),
  MANIFESTMEANS = matrix(0), TIpredNames = ~ s(age, k = 8), silent = TRUE)

.tismooth_fit <- function() fit_cached("tismooth_fit", {
  suppressWarnings(suppressMessages(ctFit(.tismooth_data()$data,
    .tismooth_model(), backend = "julia", cores = 1)))
})

test_that("a curve in age is recovered, with its smoothness estimated", {
  skip_without_julia()
  fit <- .tismooth_fit()
  truth <- .tismooth_data()$curve
  expect_true(fit$optim$converged)
  expect_equal(nrow(fit$smooths), 1L)
  expect_equal(fit$smooths$param, "cint")
  # Neither a line nor every column: the curve is a sine.
  expect_gt(fit$smooths$edf, 2)
  expect_lt(fit$smooths$edf, 7)
  # The smoothing parameter has nothing left to gain at the reported estimate.
  penalty <- fit$model_spec$penalty
  again <- ctsem:::.ctTIsmoothLambda(penalty, fit$uncertainty$hessian,
    as.numeric(fit$estimate$raw), as.numeric(fit$optim$gradient))
  expect_true(ctsem:::.ctTIsmoothSettled(again))
  # The fitted curve against the true one, both centred over the grid: CINT is
  # the parameter's own value at the average person.
  grid <- seq(25, 75, by = 5)
  X <- ctsem:::.ctTIsmoothEval(fit$modelbase$TIsmooths$age$basis, grid)
  fitted <- vapply(seq_along(grid), function(g) suppressMessages(as.numeric(
    ctBackendParMatrices(fit, tipreds = X[g, ])$CINT[1, 1])), 0)
  error <- (fitted - mean(fitted)) - (truth(grid) - mean(truth(grid)))
  expect_lt(sqrt(mean(error^2)), 0.15)
  expect_gt(stats::cor(fitted, truth(grid)), 0.9)
  # The basis and the smoothing parameter go back on the model, so a refit
  # evaluates the same function and starts from that smoothness.
  expect_equal(fit$modelbase$TIsmooths$age$lambda$cint, penalty$lambda)
})

# Where the finish walks the Krylov model, the exact Hessian being dear, the
# first stage ends on its walk as the smoothing passes do, and the one exact
# Hessian is the certified stage's once the smoothing parameter settles:
# certified after the first stage too, the affect pilot formed an 8-hour
# Hessian for a smoothing parameter its first pass then moved. A random drift
# keeps a Laplace coordinate, which the finish's Krylov model needs.
#
# One exact Hessian in the whole fit. Until 2026-11-15 there were three, and
# the count this test read showed two: the run dropped every walk its finish
# ended on, so the certification formed its own Hessian after the first stage
# (which `newton_hessians` does not count) and a certified stage followed each
# pass; and the pass after the certified stage's check walked and certified
# again, where it now starts on that stage's Hessian and keeps it.
test_that("a fit with a curve in a covariate is refitted from what it kept", {
  skip_without_julia()
  # The fit keeps the curve's columns, not the covariate.
  fit <- .tismooth_fit()
  again <- suppressWarnings(suppressMessages(ctFitUpdate(fit, refit = TRUE,
    cores = 1)))
  expect_true(again$optim$converged)
  expect_equal(again$model_spec$penalty$passes, 0L)
  expect_equal(again$model_spec$penalty$lambda, fit$model_spec$penalty$lambda)
  expect_equal(again$estimate$loglik, fit$estimate$loglik, tolerance = 1e-5)
})

test_that("a fit leaves no objective in the cache but its own", {
  skip_without_julia()
  # An objective's cache key takes everything it is built from, the smoothing
  # parameters among it, so each pass builds an objective, and so does every
  # other specification a fit replaces (the measurement update's plan, a mesh
  # level, loadings anchored again, a unit's other maxima kept). The fit drops
  # what it has gained but its own between stages (`settle()` in
  # `.ctJuliaOptimiseFit()`). Until 2026-12-26 the cache kept them all: the
  # fixture's seven passes left eight objectives that were not the fit's own,
  # and with the passes' alone dropped, the one before the plan. Other people
  # than the cached fixture's, so that every objective this fit builds is new
  # to the cache.
  cache <- ctsem:::.ct_julia_cache$objectives
  d <- .tismooth_data()$data
  before <- ls(cache, all.names = TRUE)
  fit <- suppressWarnings(suppressMessages(ctFit(d[d$id <= 90, ],
    .tismooth_model(), backend = "julia", cores = 1)))
  gained <- setdiff(ls(cache, all.names = TRUE), before)
  expect_gt(fit$model_spec$penalty$passes, 2L)
  expect_gt(length(gained), 0L)
  others <- gained[!ctsem:::.ctJuliaKeyIn(gained, ctsem:::.ctJuliaObjectiveKeys(fit))]
  expect_length(others, 0L)
})

test_that("a fit whose smoothing parameters meet the pass limit says so", {
  skip_without_julia()
  fit <- .tismooth_fit()
  testthat::local_mocked_bindings(.ctTIsmoothMaxPasses = 0L, .package = "ctsem")
  expect_warning(stopped <- suppressMessages(ctFit(.tismooth_data()$data,
    .tismooth_model(), backend = "julia", cores = 1)), "had not settled")
  expect_false(stopped$model_spec$penalty$settled)
  expect_true(stopped$optim$converged)
  expect_true(fit$model_spec$penalty$settled)
})

test_that("a smooth fit on the Krylov finish forms no exact Hessian before its smoothing settles", {
  skip_without_julia()
  dat <- .tismooth_data()$data
  m <- ctModel(type = "ct", n.latent = 1, n.manifest = 1, LAMBDA = diag(1),
    DRIFT = matrix("drift"), DIFFUSION = matrix("diff"),
    MANIFESTVAR = matrix("mvar"), CINT = matrix("cint||||age"),
    T0MEANS = matrix("t0m||||"), T0VAR = matrix("t0v"),
    MANIFESTMEANS = matrix(0), TIpredNames = ~ s(age, k = 8), silent = TRUE)
  m$pars$indvarying <- m$pars$param %in% "drift"
  # The certification's own Hessians, formed where a run hands back none; and
  # the smoothing steps taken on the Krylov model, each with the smooth's own
  # columns exact in it. And the stages on the smoothing objective (those that
  # keep its curvature pairs): the certified one goes on from stages that
  # stopped by their own rule, so it is run as a resumed stage, whose L-BFGS
  # gives way to the finish once it stops gaining. Run as a first stage, the
  # affect pilot's crept for hours towards a hand-over 360 iterations away.
  own <- 0L
  endgame <- ctsem:::.ctBackendEndgameAt
  exact <- ctsem:::.ctTIsmoothExactColumns
  optimise <- ctsem:::.ctJuliaOptimise
  moved <- numeric()
  stages <- list()
  testthat::local_mocked_bindings(.ctBackendEndgameAt = function(...) {
    own <<- own + 1L
    endgame(...)
  }, .ctTIsmoothExactColumns = function(spec, hessian, theta, cores, modes = NULL) {
    out <- exact(spec, hessian, theta, cores, modes)
    cols <- ctsem:::.ctTIsmoothOwnParameters(spec, length(theta))
    moved <<- c(moved, max(abs(out - hessian)[, cols]))
    out
  }, .ctJuliaOptimise = function(...) {
    asked <- list(...)
    if (isTRUE(asked[["pairs"]])) stages[[length(stages) + 1L]] <<- list(
      certified = identical(asked[["walked"]], FALSE) || is.null(asked[["walked"]]),
      resumed = isTRUE(asked[["resumed"]]),
      modes = length(asked[["resume"]]$units) > 0L)
    optimise(...)
  }, .package = "ctsem")
  set.seed(1)
  fit <- suppressWarnings(suppressMessages(ctFit(dat, m, backend = "julia",
    intoverpop = "laplace", cores = 1,
    optimcontrol = list(checks = FALSE, newton = "krylov"))))
  expect_true(fit$optim$converged)
  expect_gt(fit$optim$newton_krylov_models, 0L)
  penalty <- fit$model_spec$penalty
  expect_gte(penalty$passes, 1L)
  expect_equal(fit$optim$newton_hessians, 1L)
  expect_equal(own, 0L)
  expect_gte(length(moved), 1L)
  expect_true(all(moved > 0))
  certified <- vapply(stages, function(s) s$certified, NA)
  resumed <- vapply(stages, function(s) s$resumed, NA)
  expect_false(certified[1L])
  expect_gte(sum(certified), 1L)
  expect_identical(resumed, certified)
  # Each stage after the first starts from the modes the last one ended with.
  expect_false(is.null(ctsem:::.ctJuliaFitModes(fit)))
  expect_true(all(vapply(stages[-1L], function(s) s$modes, NA)))
  again <- ctsem:::.ctTIsmoothLambda(penalty, fit$uncertainty$hessian,
    as.numeric(fit$estimate$raw), as.numeric(fit$optim$gradient))
  expect_true(ctsem:::.ctTIsmoothSettled(again))
})

# A resume from a checkpoint that holds the certified stage's Hessian goes on
# as the run that formed it would. Where that Hessian's check moves a
# smoothing parameter, the passes walk on it at the new precisions and a
# certified stage seeded with it follows. Read as a first stage's Hessian, as it was until
# 2026-11-16, the check sent the resume through a walked pass and a second
# exact Hessian: 8 hours on the affect pilot's tied fit. The checkpoint says
# which stage wrote it (`settled`).
test_that("a resumed smooth fit takes its kept Hessian's check as the run that formed it would", {
  skip_without_julia()
  path <- tempfile(fileext = ".rds")
  side <- paste0(path, ".hessian")
  on.exit(unlink(c(path, side)), add = TRUE)
  dat <- .tismooth_data()$data
  m <- ctModel(type = "ct", n.latent = 1, n.manifest = 1, LAMBDA = diag(1),
    DRIFT = matrix("drift"), DIFFUSION = matrix("diff"),
    MANIFESTVAR = matrix("mvar"), CINT = matrix("cint||||age"),
    T0MEANS = matrix("t0m||||"), T0VAR = matrix("t0v"),
    MANIFESTMEANS = matrix(0), TIpredNames = ~ s(age, k = 8), silent = TRUE)
  m$pars$indvarying <- m$pars$param %in% "drift"
  fitto <- function() {
    set.seed(1)
    suppressWarnings(suppressMessages(ctFit(dat, m, backend = "julia",
      intoverpop = "laplace", cores = 1,
      optimcontrol = list(checks = FALSE, newton = "krylov", checkpoint = path))))
  }
  first <- fitto()
  expect_true(first$optim$converged)
  saved <- readRDS(path)
  kept <- readRDS(side)
  expect_true(isTRUE(saved$settled))
  expect_identical(kept$id, saved$hessian_id)
  # The checkpoint as it would be had the stage ended at three times the
  # smoothing parameter: the same point, and the same Hessian with the
  # penalty's precision changed on the penalised coefficients, which is the
  # exact one there. Its check moves the parameter back.
  penalty <- first$model_spec$penalty
  expect_equal(saved$state$lambda, penalty$lambda)
  index <- as.integer(unlist(penalty$index))
  more <- rep(2 * penalty$lambda, lengths(penalty$index))
  saved$state$lambda <- 3 * saved$state$lambda
  kept$state <- saved$state
  kept$hessian[cbind(index, index)] <- kept$hessian[cbind(index, index)] - more
  saveRDS(saved, path)
  saveRDS(kept, side)
  stages <- list()
  optimise <- ctsem:::.ctJuliaOptimise
  testthat::local_mocked_bindings(.ctJuliaOptimise = function(...) {
    asked <- list(...)
    stages[[length(stages) + 1L]] <<- list(
      walked = !(identical(asked[["walked"]], FALSE) || is.null(asked[["walked"]])),
      held = !is.null(asked[["hessian"]]))
    optimise(...)
  }, .package = "ctsem")
  second <- fitto()
  expect_true(second$optim$converged)
  # The first stage on the kept Hessian; then the check's move as passes
  # that walk on it until the parameters settle, and one certified stage
  # handed it at the settled precisions. Each holds a Hessian, and the
  # first and last do not end on a walk.
  expect_gte(length(stages), 3L)
  walked <- vapply(stages, function(s) s$walked, NA)
  expect_false(walked[1L])
  expect_false(walked[length(walked)])
  expect_true(any(walked))
  expect_true(all(vapply(stages, function(s) s$held, NA)))
  expect_gte(second$model_spec$penalty$passes, 1L)
  expect_equal(second$model_spec$penalty$edf, penalty$edf, tolerance = 0.05)
  expect_equal(second$estimate$loglik, first$estimate$loglik, tolerance = 1e-3)
})

test_that("a smooth's test reads the curvature on the directions that have any", {
  # Three parameters, the second with no curvature and alone on its direction,
  # as an error sd at zero is.
  A <- matrix(c(4, 0, 1, 0, 0, 0, 1, 0, 3), 3, 3)
  out <- ctsem:::.ctTIsmoothCovariance(-A)
  expect_equal(out$V[c(1, 3), c(1, 3)], solve(A[c(1, 3), c(1, 3)]))
  expect_equal(out$flat, c(0, 1, 0))
  # With curvature everywhere it is the inverse.
  full <- ctsem:::.ctTIsmoothCovariance(-(A + diag(c(0, 2, 0))))
  expect_equal(full$V, solve(A + diag(c(0, 2, 0))))
  expect_equal(full$flat, c(0, 0, 0))
  expect_null(ctsem:::.ctTIsmoothCovariance(matrix(NA_real_, 2, 2)))
})

test_that("summary() and ctTIpredEffects() report a smooth whole", {
  skip_without_julia()
  fit <- .tismooth_fit()
  s <- suppressMessages(summary(fit))
  expect_equal(rownames(s$smooths), "s(age) on cint")
  # Also where the fit ends with the error sd at zero, which this model's
  # likelihood allows within 0.2 of its interior maximum.
  expect_lt(s$smooths$p, 0.01)
  # Most of the person differences in cint are the curve's: a sine of
  # amplitude 0.6 against a random sd of 0.2.
  expect_gt(s$smooths$share, 0.5)
  expect_lt(s$smooths$share, 1)
  expect_false(any(grepl("^tip_age_", rownames(s$tipreds))))
  expect_output(print(s), "Smooth time-independent predictor terms")
  # AIC counts the smooth by its effective degrees of freedom.
  edf <- fit$model_spec$penalty$edf
  expect_equal(s$aic, 2 * (s$npars - fit$model_spec$penalty$m + edf) -
    2 * fit$estimate$loglik, tolerance = 1e-6)
  effects <- suppressMessages(ctTIpredEffects(fit, whichTIpreds = "age",
    parmatrices = FALSE, whichpars = "all", nsubjects = 15))
  expect_equal(colnames(effects$x), "age")
  expect_equal(dim(effects$y)[1L], 15L)
  expect_true("cint" %in% dimnames(effects$y)[[2L]])
  # The bands carry the coefficients' uncertainty.
  width <- effects$y[, "cint", 3L] - effects$y[, "cint", 1L]
  expect_true(all(width > 0))
  # Each person as a point at their own age.
  persons <- effects$persons[effects$persons$variable == "cint", ]
  expect_equal(nrow(persons), 120L)
  g <- suppressMessages(ctTIpredEffects(fit, whichTIpreds = "age",
    parmatrices = FALSE, nsubjects = 15, plot = TRUE))
  expect_s3_class(g, "ggplot")
})

test_that("a fit given as inits starts a changed model where it stopped", {
  skip_without_julia()
  fit <- .tismooth_fit()
  # The same model without the smooth: its parameters are the fit's, by name.
  dat <- .tismooth_data()$data
  plain <- ctModel(type = "ct", n.latent = 1, n.manifest = 1, LAMBDA = diag(1),
    DRIFT = matrix("drift"), DIFFUSION = matrix("diff"),
    MANIFESTVAR = matrix("mvar"), CINT = matrix("cint"),
    T0MEANS = matrix("t0m"), T0VAR = matrix("t0v"),
    MANIFESTMEANS = matrix(0), silent = TRUE)
  spec <- suppressMessages(ctFit(dat, plain, backend = "julia", fit = FALSE))
  npar <- ctsem:::.ctBackendNpar(spec)
  start <- expect_message(ctsem:::.ctJuliaInitsFromFit(fit, spec, npar),
    paste0("for all ", npar, " parameters"), fixed = TRUE)
  names <- ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), npar)
  old <- ctsem:::.ctBackendRawParameterNames(fit, length(fit$estimate$raw))
  expect_equal(start, as.numeric(fit$estimate$raw)[match(names, old)])
  # And the smooth model from the plain one's values: its coefficients at zero.
  back <- suppressMessages(ctsem:::.ctJuliaInitsFromFit(
    structure(list(model_spec = spec, estimate = list(raw = start)),
      class = c("ctJuliaFit", "ctFit")), fit$model_spec,
    length(fit$estimate$raw)))
  coefficients <- unlist(fit$model_spec$penalty$index)
  expect_true(all(back[coefficients] == 0))
  expect_error(suppressMessages(ctFit(dat, plain, backend = "stan",
    inits = fit, fit = FALSE)), "backend='julia' fit")
})

test_that("the Laplace Hessian takes a smooth's columns from its target's", {
  skip_without_julia()
  fit <- .tismooth_fit()
  dat <- .tismooth_data()$data
  spec <- suppressMessages(ctFit(dat, fit$modelbase, backend = "julia",
    intoverpop = "laplace", fit = FALSE))
  npar <- ctsem:::.ctBackendNpar(spec)
  x <- suppressMessages(ctsem:::.ctJuliaInitsFromFit(fit, spec, npar))
  objective <- ctsem:::.ctJuliaObjective(structure(spec,
    class = c("ctJuliaModel", "ctFitModel")))
  module <- ctsem:::.ctJuliaModule(spec$project)
  ctsem:::.ctJuliaEval(paste0("ctsem_test_nderived(o, n) = ",
    "length(ContinuousTimeSEM._laplace_ti_derivable(o, collect(1:n)))"))
  derived <- ctsem:::.ctJuliaCall("ctsem_test_nderived", objective,
    as.integer(npar))
  # Every coefficient of the smooth: seven, on cint.
  expect_equal(as.integer(derived), 7L)
  fast <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_hessian(objective,
    ctsem:::.ctJuliaNumericVector(x)))
  slow <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_hessian(objective,
    ctsem:::.ctJuliaNumericVector(x), localised = FALSE))
  expect_equal(as.matrix(fast), as.matrix(slow), tolerance = 1e-5)
})

test_that("smoothing parameters are settled when a step gains nothing", {
  # A term at its linear limit: its coefficients at zero. From anywhere
  # beyond the limit its lambda runs to its bound at no change in the curve,
  # which the gain says and a change in lambda does not. No fit.
  penalty <- data.frame(lambda = 1e3)
  penalty$index <- list(1:3)
  info <- diag(c(1, 1, 1, 5e5))
  theta <- c(0, 0, 0, 0.3)
  gfs <- ctsem:::.ctTIsmoothLambda(penalty,
    -(info + diag(c(rep(penalty$lambda, 3), 0))), theta)
  expect_gt(abs(log(gfs$lambda / penalty$lambda)), 1)
  expect_true(ctsem:::.ctTIsmoothSettled(gfs))
  # The bound is the sharpest curvature of the rest of the model, so the
  # penalised information's largest eigenvalue stays the data's to a factor
  # of two, and a rule relative to it reads what it did without the smooth.
  expect_equal(gfs$lambda, 5e5)
  expect_lte(max(eigen(-gfs$hessian, symmetric = TRUE, only.values = TRUE)$values),
    2 * max(diag(info)))
  # The same term from a weak penalty has its three degrees of freedom to lose.
  penalty$lambda <- 1
  gfs <- ctsem:::.ctTIsmoothLambda(penalty,
    -(info + diag(c(rep(penalty$lambda, 3), 0))), theta)
  expect_false(ctsem:::.ctTIsmoothSettled(gfs))
  expect_equal(gfs$gain, 1.5 * log(2), tolerance = 1e-4)
  # A fit that ended short of its optimum has that to gain too.
  short <- ctsem:::.ctTIsmoothLambda(penalty,
    -(info + diag(c(rep(penalty$lambda, 3), 0))), theta, c(0, 0, 0, 1e3))
  expect_equal(short$gain - gfs$gain, 1e6 / 5e5 / 2, tolerance = 1e-6)
  # Nor is it settled where the quadratic model has no maximum.
  rising <- ctsem:::.ctTIsmoothLambda(penalty,
    -(diag(c(-2, 1, 1, 5e5)) + diag(c(rep(penalty$lambda, 3), 0))), theta)
  expect_false(ctsem:::.ctTIsmoothSettled(rising))
})

test_that("a smoothing step on a model of the curvature only tightens", {
  # No fit. A model whose account of the other parameters is short can leave
  # a term's coefficients with the wrong curvature of their own, here negative
  # once the penalty is taken off. The step from an exact Hessian takes the
  # term, whose coefficients are large beside what a precision of 100 allows,
  # down to where the quadratic model's maximum stops, a precision of 5. Told
  # the matrix is a model, it leaves the term where it was, and still
  # tightens a term whose coefficients sit at zero.
  penalty <- data.frame(lambda = c(100, 1))
  penalty$index <- list(1:3, 4:6)
  data <- diag(c(-5, -5, -5, 2, 2, 2, 5e5))
  theta <- c(0.3, -0.6, 0.3, 0, 0, 0, 0.3)
  information <- data + diag(c(rep(penalty$lambda, each = 3), 0))
  free <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta)
  held <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta, loosen = FALSE)
  expect_equal(free$lambda[1], 5, tolerance = 0.01)
  expect_true(free$held[1])
  expect_equal(held$lambda[1], penalty$lambda[1])
  expect_equal(held$lambda[2], 5e5)
  expect_equal(free$lambda[2], 5e5)
  # Coefficients small beside what the precision allows are at the term's
  # linear limit whatever the sign of the curvature, and either step tightens
  # them to the bound.
  small <- c(0.01, -0.02, 0.01, 0, 0, 0, 0.3)
  expect_equal(ctsem:::.ctTIsmoothLambda(penalty, -information, small)$lambda, c(5e5, 5e5))
  expect_equal(ctsem:::.ctTIsmoothLambda(penalty, -information, small,
    loosen = FALSE)$lambda, c(5e5, 5e5))
})

test_that("a smoothing step stops where the quadratic model has a maximum", {
  # No fit. The data's curvature along the second term's coefficients is
  # negative, so under a precision of 0.2 the quadratic model rises without
  # bound along them, and the step stays above that. The first term's is
  # positive.
  penalty <- data.frame(lambda = c(1, 1))
  penalty$index <- list(1:3, 4:6)
  data <- diag(c(2, 2, 2, -0.2, 1, 1, 500))
  theta <- c(1, 1, 1, 4, 3, 3, 0.3)
  information <- data + diag(c(rep(penalty$lambda, each = 3), 0))
  gfs <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta)
  expect_lt(gfs$lambda[2], 1)
  expect_gt(gfs$lambda[2], 0.2 - 1e-4)
  # To within the curvature that is read as none, 1e-8 of the sharpest.
  expect_gt(min(eigen(-gfs$hessian, symmetric = TRUE, only.values = TRUE)$values), -1e-4)
  expect_gt(gfs$edf[2], 0)
  # It is the term the model's maximum stopped, a tolerance above 0.2. The
  # first term's fixed point is 4/7: its coefficients go to 3 / (2 + lambda)
  # each, and its degrees of freedom are 6 / (2 + lambda).
  expect_identical(gfs$held, c(FALSE, TRUE))
  expect_lt(gfs$lambda[2], 0.2 + 1e-4)
  expect_equal(gfs$lambda[1], 4 / 7, tolerance = 1e-6)
})

test_that("a smoothing step's fixed point reads the data's negative curvature at its size", {
  # No fit. The data's curvature is negative along the first term's first
  # coefficient, which the second term's first shares, and every coefficient
  # is small: nothing in the data asks for a curve. On the data's own
  # information the first term's degrees of freedom are negative at any
  # smoothing parameter (its curvatures sum to less than nothing), so its
  # update was zero, and the step took it down to the last parameter its
  # model has a maximum at, where the model's covariance is unbounded along a
  # direction the second term shares. With that direction's curvature read at
  # its size, both terms' scores are small beside their curvature, and they
  # go to their upper bound, the data's sharpest curvature.
  penalty <- data.frame(lambda = c(100, 100))
  penalty$index <- list(1:2, 3:4)
  data <- diag(c(-8, 2, 5, 3, 500))
  data[1, 3] <- data[3, 1] <- 3
  theta <- c(1e-3, 1e-3, 1e-3, 1e-3, 0.3)
  information <- data + diag(c(rep(penalty$lambda, each = 2), 0))
  gfs <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta)
  top <- max(eigen(data, symmetric = TRUE, only.values = TRUE)$values)
  expect_equal(gfs$lambda, c(top, top))
  expect_false(any(gfs$held))
  expect_lt(gfs$iterations, 20)
  expect_true(all(gfs$edf >= 0))
  # The Hessian handed back is the objective's own at the new parameters,
  # with the negative curvature in it.
  expect_equal(-gfs$hessian, data + diag(c(rep(gfs$lambda, each = 2), 0)))
  # What is read is the matrix with each negative curvature's sign turned,
  # and the matrix itself where it has none.
  proper <- ctsem:::.ctTIsmoothProper(data)
  values <- eigen(data, symmetric = TRUE)
  expect_equal(proper, values$vectors %*% (t(values$vectors) * abs(values$values)))
  expect_identical(ctsem:::.ctTIsmoothProper(proper + diag(5)), proper + diag(5))
})

test_that("a smoothing step where the fit is not at a maximum stays near it", {
  # No fit. A pass can end short of a maximum: here the log posterior rises
  # along a direction almost wholly outside the term's coefficients, with a
  # gradient along it. The step is the one on the information with that
  # curvature positive: the term's parameter, its degrees of freedom and the
  # gain are those, and the model's optimum is the gradient over the
  # curvature's size away along the direction. With the curvature read as
  # none the penalty's share of the direction alone held it, and this term's
  # parameter went to its floor of 1e-8.
  penalty <- data.frame(lambda = 2)
  penalty$index <- list(1:2)
  data <- diag(c(4, 3, 50, -5, 80))
  data[1, 4] <- data[4, 1] <- 0.3
  theta <- c(0.5, 0.2, 1, -1, 0.4)
  gradient <- c(0.01, -0.02, 0.1, 2, 0)
  precision <- diag(c(2, 2, 0, 0, 0))
  gfs <- ctsem:::.ctTIsmoothLambda(penalty, -(data + precision), theta, gradient = gradient)
  proper <- ctsem:::.ctTIsmoothProper(data)
  expect_gt(min(eigen(proper, symmetric = TRUE, only.values = TRUE)$values), 0)
  positive <- ctsem:::.ctTIsmoothLambda(penalty, -(proper + precision), theta, gradient = gradient)
  expect_equal(gfs[c("lambda", "edf", "edf0", "point", "gain")],
    positive[c("lambda", "edf", "edf0", "point", "gain")])
  expect_false(any(gfs$held))
  expect_lt(max(abs(gfs$point - theta)), 1)
  expect_equal(gfs$point[4] - theta[4], 2 / 5, tolerance = 0.05)
  # The Hessian handed back is still the objective's own.
  expect_equal(-gfs$hessian, data + diag(c(rep(gfs$lambda, 2), 0, 0, 0)))
})

test_that("a smoothing step's fixed point is the whole information's, taken on the coefficients", {
  # No fit. The step decomposes the information once and iterates on the
  # smooths' coefficients given the other parameters. What it returns is what
  # the whole information gives at its smoothing parameters: each term's
  # degrees of freedom from the whole inverse, the model's optimum for every
  # parameter, and the fixed point itself, a parameter equal to its degrees
  # of freedom over its coefficients' squared size.
  set.seed(4)
  n <- 10L
  penalty <- data.frame(lambda = c(3, 0.5))
  penalty$index <- list(c(2L, 5L, 7L), c(1L, 9L))
  at <- unlist(penalty$index)
  A <- matrix(rnorm(n * n), n)
  data <- crossprod(A) / 2 + diag(c(1, 1, 30, 60, 1, 90, 1, 200, 1, 400))
  theta <- c(1.2, 0.8, 0.3, -0.2, -0.9, 0.1, 0.7, 0.4, -1.1, 0.2)
  gradient <- c(0.2, -0.1, 0.5, 0.3, 0.1, -0.4, 0.2, 0.6, -0.3, 0.1)
  old <- rep(penalty$lambda, lengths(penalty$index))
  information <- data
  information[cbind(at, at)] <- information[cbind(at, at)] + old
  gfs <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta, gradient = gradient)
  expect_lt(gfs$iterations, 200)
  expect_false(any(gfs$held))
  precision <- rep(gfs$lambda, lengths(penalty$index))
  whole <- data
  whole[cbind(at, at)] <- whole[cbind(at, at)] + precision
  V <- solve(whole)
  datagradient <- gradient
  datagradient[at] <- datagradient[at] + old * theta[at]
  score <- datagradient
  score[at] <- score[at] - precision * theta[at]
  point <- theta + as.numeric(V %*% score)
  edf <- vapply(seq_along(gfs$lambda), function(g)
    length(penalty$index[[g]]) - gfs$lambda[g] * sum(diag(V)[penalty$index[[g]]]), numeric(1))
  expect_equal(gfs$point, point, tolerance = 1e-8)
  expect_equal(gfs$edf, edf, tolerance = 1e-8)
  size <- vapply(penalty$index, function(j) sum(point[j]^2), numeric(1))
  expect_equal(gfs$lambda, edf / size, tolerance = 1e-4)
  expect_equal(-gfs$hessian, whole)
  # Where the data's curvature along a term's coefficient is negative given
  # another parameter (-0.5 - 2^2 / 50), the term is held at the least
  # parameter the model has a maximum at, counted on the coefficients too:
  # the objective's own Hessian has no direction that rises there, and has
  # one a little below.
  penalty <- data.frame(lambda = c(5, 1))
  penalty$index <- list(1:2, 3:4)
  data <- diag(c(-0.5, 1, 2, 2, 50, 400))
  data[1, 5] <- data[5, 1] <- 2
  data[3, 6] <- data[6, 3] <- 5
  theta <- c(2, 1.5, 0.4, -0.3, 0.2, 0.1)
  gfs <- ctsem:::.ctTIsmoothLambda(penalty,
    -(data + diag(c(rep(penalty$lambda, each = 2), 0, 0))), theta)
  expect_identical(gfs$held, c(TRUE, FALSE))
  expect_equal(gfs$lambda[1], 0.5 + 4 / 50, tolerance = 1e-3)
  expect_false(any(ctsem:::.ctBackendInformationSplit(gfs$hessian)$negative))
  below <- data + diag(c(rep(gfs$lambda * c(0.99, 1), each = 2), 0, 0))
  expect_equal(sum(ctsem:::.ctBackendInformationSplit(-below)$negative), 1L)
})

test_that("a smoothing step runs a slow fixed point to its end", {
  # No fit. One coefficient whose estimate without the penalty is just under
  # its standard error (0.494 at a curvature of 4): its fixed point is the
  # linear limit, and each iteration raises the smoothing parameter by 2.5%,
  # the reciprocal of the squared ratio. From 1 to the upper bound of 5e5 that
  # is 329 iterations. Within the 200 a step had, the parameter was left at
  # 21,400, for the next pass to take further.
  penalty <- data.frame(lambda = 1)
  penalty$index <- list(1L)
  estimate <- sqrt(0.976 / 4)
  theta <- c(4 * estimate / (4 + 1), 0.3)
  information <- diag(c(4 + 1, 5e5))
  gfs <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta)
  expect_equal(gfs$lambda, 5e5)
  expect_gt(gfs$iterations, 300)
  expect_lt(gfs$iterations, 400)
  short <- ctsem:::.ctTIsmoothLambda(penalty, -information, theta, maxiter = 200L)
  expect_equal(short$lambda, 21435, tolerance = 0.01)
})

test_that("the first halving that holds is found in few tries", {
  # No fit. A term that comes down is taken back to the first of its halvings
  # at which the model rises no more. The search asks the last of them first,
  # one eigendecomposition where the model holds the term where it was, and
  # then halves the range. Its answer is the one trying them in turn gives,
  # wherever among them the answer is.
  cases <- do.call(rbind, lapply(0:40, function(n) data.frame(n = n, first = seq_len(n + 1L))))
  found <- asked <- integer(nrow(cases))
  lastfirst <- logical(nrow(cases))
  for (i in seq_len(nrow(cases))) {
    tries <- integer(0)
    found[i] <- ctsem:::.ctFirstFalse(cases$n[i], function(k) {
      tries <<- c(tries, k)
      k < cases$first[i]
    })
    asked[i] <- length(tries)
    lastfirst[i] <- !length(tries) || tries[1] == cases$n[i]
  }
  expect_identical(found, cases$first)
  expect_true(all(lastfirst))
  expect_true(all(asked <= 1L + ceiling(log2(pmax(cases$n, 1L)))))
  expect_true(all(asked[cases$first == cases$n + 1L & cases$n > 0L] == 1L))
})

test_that("a curvature model takes the smooths' own columns exactly", {
  # No fit: the columns' source is mocked. One term on parameter 1: its
  # penalised coefficients (2, 3), its line (4) and another predictor's
  # coefficient on the same parameter (5) are its own, with the parameter;
  # 6 and 7 are the rest, 7 with a coefficient of its own that is not.
  penalty <- data.frame(lambda = 5, linear = 4L, parameter = 1L)
  penalty$index <- list(2:3)
  spec <- list(penalty = penalty, ti_effects = data.frame(
    coefficient = c(2L, 3L, 4L, 5L, 7L), parameter = c(1L, 1L, 1L, 1L, 6L)))
  own <- 1:5
  rest <- 6:7
  expect_identical(ctsem:::.ctTIsmoothOwnParameters(spec, 7L), own)
  truth <- -(crossprod(matrix(sin(1:49), 7, 7)) + diag(7))
  model <- -(crossprod(matrix(cos(1:49), 7, 7)) + diag(7))
  asked <- NULL
  held <- NULL
  testthat::local_mocked_bindings(.ctBackendHessianColumns = function(spec, est, columns) {
    asked <<- columns
    truth[, columns, drop = FALSE]
  }, .ctBackendWithMaxChunks = function(chunks, expr) expr,
  .ctJuliaHoldModes = function(spec, modes, ...) held <<- modes, .package = "ctsem")
  # The run's modes held for the columns, as for the rest of the curvature.
  runmodes <- list(units = 1L, values = matrix(0.5), at = numeric(7))
  out <- ctsem:::.ctTIsmoothExactColumns(spec, model, numeric(7), modes = runmodes)
  expect_identical(asked, own)
  expect_identical(held, runmodes)
  # The own columns are the exact ones, the matrix symmetric and a maximum's,
  # and the rest keeps the covariance the model gave it.
  expect_equal(out[, own], truth[, own])
  expect_equal(out, t(out))
  expect_true(all(eigen(-out, symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_equal(solve(-out)[rest, rest], solve(-model)[rest, rest])
  expect_gt(max(abs(out[rest, rest] - model[rest, rest])), 0.01)
  # Columns that did not solve, or an own block that is no maximum's, leave
  # the model as it came.
  testthat::local_mocked_bindings(.ctBackendHessianColumns = function(spec, est, columns)
    matrix(NaN, 7, length(columns)), .package = "ctsem")
  expect_identical(ctsem:::.ctTIsmoothExactColumns(spec, model, numeric(7)), model)
  testthat::local_mocked_bindings(.ctBackendHessianColumns = function(spec, est, columns)
    -truth[, columns, drop = FALSE], .package = "ctsem")
  expect_identical(ctsem:::.ctTIsmoothExactColumns(spec, model, numeric(7)), model)
})
