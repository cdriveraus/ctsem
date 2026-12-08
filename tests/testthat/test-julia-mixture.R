# The mixture measurement update: a row whose MANIFESTVAR, THRESHOLDS,
# ASYMPTOTES or WIENER cells read a state is integrated over those states at
# product Gauss-Hermite nodes (`_ekf_mixture_update!`), the count from
# `nlcontrol$measurementnodes`. Accuracy against a grid filter is measured in
# CT-SEM/scripts/mixture-update-2026-12; here: one node is the plug-in update,
# the adjoint gradient against forward mode, the hand-coded Hessian against
# differences of the adjoint gradient, the Laplace gradient against
# differences of its value, and the nodes a fit chooses.

.mixture_spec <- function(model, dat, nodes = "auto", ...) suppressMessages(suppressWarnings(
  ctFit(dat, model, fit = FALSE, priors = FALSE, cores = 1,
    nlcontrol = list(maxtimestep = Inf, measurementnodes = nodes), ...)))

# Raw parameter vector in the specification's order, from named values.
.mixture_at <- function(spec, values) {
  pt <- spec$parameter_table
  keep <- !is.na(pt$parnumber) & pt$parnumber > 0
  nm <- pt$param[keep][match(seq_len(.ctBackendNpar(spec)), pt$parnumber[keep])]
  setNames(unname(values[nm]), nm)
}

.mixture_helpers <- function() invisible(.ctJuliaEval(paste0(
  'ContinuousTimeSEM.eval(:(_mixture_test_value(o, x) = ctsem_adjoint_gradient(o, x).value)); ',
  'ContinuousTimeSEM.eval(:(_mixture_test_grad(o, x) = collect(ctsem_adjoint_gradient(o, x).gradient))); ',
  'ContinuousTimeSEM.eval(:(_mixture_test_forward(o, x) = ForwardDiff.gradient(o, x)))')))

# The objective's value, adjoint gradient, forward-mode gradient, hand-coded
# Hessian and central differences of the adjoint gradient, at `x`.
.mixture_derivatives <- function(spec, x) {
  obj <- .ctJuliaObjective(spec)
  .mixture_helpers()
  call <- function(f, z) as.numeric(.ctJuliaCall(f, obj, .ctJuliaNumericVector(unname(z))))
  grad <- function(z) call('ContinuousTimeSEM._mixture_test_grad', z)
  hd <- vapply(seq_along(x), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (grad(xp) - grad(xm)) / (2 * h)
  }, numeric(length(x)))
  list(value = call('ContinuousTimeSEM._mixture_test_value', x), gradient = grad(x),
    forward = call('ContinuousTimeSEM._mixture_test_forward', x),
    hessian = as.matrix(.ctJuliaCall('ContinuousTimeSEM.ctsem_hessian', obj,
      .ctJuliaNumericVector(unname(x)))), differences = hd)
}

.mixture_noise_model <- function() {
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'y', latentNames = c('x', 'v'),
    LAMBDA = matrix(c(1, 0), 1), DRIFT = matrix(c('xdrift', 0, 0, 'vdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('xdiff', 0, 0, 'vdiff'), 2, byrow = TRUE), CINT = matrix(0, 2),
    T0MEANS = matrix(0, 2), T0VAR = matrix(c(1, 0, 0, 0.6), 2),
    MANIFESTMEANS = matrix('mm'), MANIFESTVAR = matrix('exp(v)')))
  m$pars$transform[m$pars$param %in% c('xdrift', 'vdrift', 'xdiff', 'vdiff', 'mm')] <- 'param'
  m$pars$indvarying <- FALSE
  m
}
.mixture_noise_data <- function(nsub = 3, nobs = 20, seed = 3) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(nsub), function(i) data.frame(id = i,
    time = cumsum(c(0, stats::rexp(nobs - 1))),
    y = stats::rnorm(nobs, i / 3, exp(stats::rnorm(nobs, 0, 0.6))))))
}
.mixture_noise_values <- c(xdrift = -0.5, vdrift = -0.3, xdiff = 1, vdiff = 0.5, mm = 0.1)

test_that("a state read only by MANIFESTVAR is integrated, and its diffusion informs the fit", {
  skip_on_cran()
  skip_without_julia()
  m <- .mixture_noise_model()
  d <- .mixture_noise_data()
  auto <- .mixture_spec(m, d)
  expect_identical(auto$measurement$nodes, 3L)
  expect_true(auto$measurement$auto)
  expect_true(auto$measurement$reads)
  one <- .mixture_spec(m, d, 1)
  seven <- .mixture_spec(m, d, 7)
  expect_false(seven$measurement$auto)
  x <- .mixture_at(seven, .mixture_noise_values)
  .mixture_helpers()
  value <- function(spec) as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_value',
    .ctJuliaObjective(spec), .ctJuliaNumericVector(unname(x))))
  grad <- function(spec) as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad',
    .ctJuliaObjective(spec), .ctJuliaNumericVector(unname(x))))
  # The plug-in update never moves v, so its diffusion has no gradient.
  expect_identical(grad(one)[names(x) == 'vdiff'], 0)
  expect_true(value(seven) != value(one))
  r <- .mixture_derivatives(seven, x)
  expect_true(abs(r$gradient[names(x) == 'vdiff']) > 1e-3)
  expect_equal(r$gradient, r$forward, tolerance = 1e-9)
  expect_equal(r$hessian, r$differences, tolerance = 1e-6)
})

test_that("a latent boundary beside the Wiener item's hidden variables integrates", {
  skip_on_cran()
  skip_without_julia()
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'rt', latentNames = c('v', 'lb'),
    manifesttype = 5, LAMBDA = matrix(c(1, 0), 1),
    DRIFT = matrix(c('vdrift', 0, 0, 'lbdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('vdiff', 0, 0, 'lbdiff'), 2, byrow = TRUE),
    CINT = matrix(c(0.2, 0.05), 2), T0MEANS = matrix(c(1, 0.18), 2),
    T0VAR = matrix(c(0.5, 0, 0, 0.3), 2), MANIFESTMEANS = matrix(0), MANIFESTVAR = matrix(0),
    WIENER = c('exp(lb)', 'tau', 'w', 'st0', 'sz', 'pc', 3)))
  m$pars$transform[m$pars$param %in% c('vdrift', 'lbdrift', 'vdiff', 'lbdiff', 'tau', 'w',
    'st0', 'sz', 'pc')] <- 'param'
  m$pars$indvarying <- FALSE
  set.seed(5)
  # Response times either side of the nondecision range, so the cut of its
  # uniform at the response time is reached, and one contaminant-like value.
  d <- do.call(rbind, lapply(1:2, function(i) data.frame(id = i,
    time = cumsum(c(0, stats::rexp(14))),
    rt = sample(c(-1, 1), 15, TRUE, prob = c(0.3, 0.7)) *
      c(0.33, 2.9, stats::runif(13, 0.36, 1.4)))))
  spec <- .mixture_spec(m, d, 5)
  expect_true(spec$measurement$hidden)
  x <- .mixture_at(spec, c(vdrift = -0.2, lbdrift = -0.3, vdiff = 0.3, lbdiff = 0.25,
    tau = 0.3, w = 0.5, st0 = 0.2, sz = 0.3, pc = 0.05))
  r <- .mixture_derivatives(spec, x)
  expect_true(is.finite(r$value))
  expect_equal(r$gradient, r$forward, tolerance = 1e-9)
  expect_true(all(abs(r$gradient[names(x) %in% c('st0', 'sz', 'pc', 'lbdiff')]) > 0))
  expect_equal(r$hessian, r$differences, tolerance = 1e-6)
})

test_that("two states read by WIENER take the product rule, adjoint exact", {
  skip_on_cran()
  skip_without_julia()
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'rt',
    latentNames = c('v', 'lb', 'lt'), manifesttype = 5, LAMBDA = matrix(c(1, 0, 0), 1),
    DRIFT = matrix(c('vdrift', 0, 0, 0, 'lbdrift', 0, 0, 0, 'ltdrift'), 3, byrow = TRUE),
    DIFFUSION = matrix(c('vdiff', 0, 0, 0, 'lbdiff', 0, 0, 0, 'ltdiff'), 3, byrow = TRUE),
    CINT = matrix(c(0.2, 0.05, -0.4), 3), T0MEANS = matrix(c(1, 0.18, -1.2), 3),
    T0VAR = diag(c(0.5, 0.3, 0.2)), MANIFESTMEANS = matrix(0), MANIFESTVAR = matrix(0),
    WIENER = c('exp(lb)', 'exp(lt)', 0.5)))
  free <- c('vdrift', 'lbdrift', 'ltdrift', 'vdiff', 'lbdiff', 'ltdiff')
  m$pars$transform[m$pars$param %in% free] <- 'param'
  m$pars$indvarying <- FALSE
  set.seed(7)
  d <- do.call(rbind, lapply(1:2, function(i) data.frame(id = i,
    time = cumsum(c(0, stats::rexp(11))),
    rt = sample(c(-1, 1), 12, TRUE, prob = c(0.3, 0.7)) * stats::runif(12, 0.45, 1.4))))
  spec <- .mixture_spec(m, d, 4)
  x <- .mixture_at(spec, c(vdrift = -0.2, lbdrift = -0.3, ltdrift = -0.4, vdiff = 0.3,
    lbdiff = 0.25, ltdiff = 0.2))
  .mixture_helpers()
  obj <- .ctJuliaObjective(spec)
  xj <- .ctJuliaNumericVector(unname(x))
  g <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad', obj, xj))
  fwd <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_forward', obj, xj))
  expect_equal(g, fwd, tolerance = 1e-9)
  expect_true(all(abs(g[names(x) %in% c('lbdiff', 'ltdiff')]) > 0))
})

test_that("the Laplace gradient through mixture rows matches differences", {
  skip_on_cran()
  skip_without_julia()
  m <- .mixture_noise_model()
  m$pars$indvarying[m$pars$param %in% 'mm'] <- TRUE
  spec <- .mixture_spec(m, .mixture_noise_data(nsub = 6, nobs = 15), 5)
  x <- .mixture_at(spec, .mixture_noise_values)
  x[is.na(x)] <- 0.1
  ev <- function(z, g = TRUE) .ctJuliaEvaluate(spec, unname(z), gradient = g, cores = 1)
  fd <- vapply(seq_along(x), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (ev(xp, FALSE)$value - ev(xm, FALSE)$value) / (2 * h)
  }, numeric(1))
  expect_equal(as.numeric(ev(x)$gradient), fd, tolerance = 1e-6)
})

test_that("a fit chooses its nodes with the substep levels and reports them", {
  skip_on_cran()
  skip_without_julia()
  m <- .mixture_noise_model()
  fit <- suppressWarnings(ctFit(.mixture_noise_data(nsub = 4, nobs = 30), m, cores = 2,
    nlcontrol = list(maxtimestep = Inf)))
  nodes <- fit$substeps$nodes
  expect_true(is.integer(nodes) && nodes >= 3L && nodes <= 11L)
  expect_identical(fit$model_spec$measurement$nodes, nodes)
  expect_true(is.finite(fit$substeps$shift))
  expect_true(is.finite(fit$loglik))
})
