# The mixture measurement update (prototype, branch mixture-update): a row
# whose MANIFESTVAR, THRESHOLDS, ASYMPTOTES or WIENER cells read a state is
# integrated over those states at Gauss-Hermite nodes, and a Wiener row over
# its hidden variables (contaminant, st0, sz) at Gauss-Legendre nodes. Off by
# default (`ctsem_set_mixture!`), and then the filter is the plug-in one.
# Accuracy against a grid filter is measured in
# CT-SEM/scripts/mixture-update-2026-12; here: the switch, the identity at one
# node, and the adjoint gradient against forward mode.

.mixture_reset <- function() invisible(.ctJuliaEval(paste0(
  'ContinuousTimeSEM.ctsem_set_mixture!(nodes = 0, st0 = (0, 0), sz = (0, 0), ',
  'pcont = (0, 0))')))

.mixture_spec <- function(model, dat) suppressMessages(suppressWarnings(
  ctFit(dat, model, fit = FALSE, priors = FALSE, cores = 1,
    nlcontrol = list(maxtimestep = Inf))))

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

test_that("a state read only by MANIFESTVAR is integrated, and its diffusion informs the fit", {
  skip_on_cran()
  skip_without_julia()
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'y', latentNames = c('x', 'v'),
    LAMBDA = matrix(c(1, 0), 1), DRIFT = matrix(c('xdrift', 0, 0, 'vdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('xdiff', 0, 0, 'vdiff'), 2, byrow = TRUE), CINT = matrix(0, 2),
    T0MEANS = matrix(0, 2), T0VAR = matrix(c(1, 0, 0, 0.6), 2),
    MANIFESTMEANS = matrix(0), MANIFESTVAR = matrix('exp(v)')))
  m$pars$transform[m$pars$param %in% c('xdrift', 'vdrift', 'xdiff', 'vdiff')] <- 'param'
  m$pars$indvarying <- FALSE
  set.seed(3)
  d <- do.call(rbind, lapply(1:3, function(i) data.frame(id = i,
    time = cumsum(c(0, stats::rexp(19))),
    y = stats::rnorm(20, 0, exp(stats::rnorm(20, 0, 0.6))))))
  spec <- .mixture_spec(m, d)
  obj <- .ctJuliaObjective(spec)
  withr::defer(.mixture_reset())
  .mixture_helpers()
  x <- .mixture_at(spec, c(xdrift = -0.5, vdrift = -0.3, xdiff = 1, vdiff = 0.5))
  xj <- .ctJuliaNumericVector(unname(x))
  value <- function() as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_value', obj, xj))
  grad <- function() as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad', obj, xj))

  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture!(nodes = 0)')
  plugin <- value()
  gplugin <- grad()
  # The plug-in update never moves v, so its diffusion has no gradient.
  expect_identical(gplugin[names(x) == 'vdiff'], 0)
  # One node is the plug-in update, to the last bit.
  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture!(nodes = 1)')
  expect_identical(value(), plugin)

  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture!(nodes = 7)')
  mixed <- value()
  expect_true(is.finite(mixed) && mixed != plugin)
  g <- grad()
  expect_true(abs(g[names(x) == 'vdiff']) > 1e-3)
  fwd <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_forward', obj, xj))
  expect_equal(g, fwd, tolerance = 1e-9)
})

test_that("a Wiener row's hidden variables and a latent boundary integrate, adjoint exact", {
  skip_on_cran()
  skip_without_julia()
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'rt', latentNames = c('v', 'lb'),
    manifesttype = 5, LAMBDA = matrix(c(1, 0), 1),
    DRIFT = matrix(c('vdrift', 0, 0, 'lbdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('vdiff', 0, 0, 'lbdiff'), 2, byrow = TRUE),
    CINT = matrix(c(0.2, 0.05), 2), T0MEANS = matrix(c(1, 0.18), 2),
    T0VAR = matrix(c(0.5, 0, 0, 0.3), 2), MANIFESTMEANS = matrix(0), MANIFESTVAR = matrix(0),
    WIENER = c('exp(lb)', 'tau', 'w'), PARS = matrix(c('st0', 'sz', 'pc'), 1, 3)))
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
  spec <- .mixture_spec(m, d)
  obj <- .ctJuliaObjective(spec)
  withr::defer(.mixture_reset())
  .mixture_helpers()
  at <- c(vdrift = -0.2, lbdrift = -0.3, vdiff = 0.3, lbdiff = 0.25, tau = 0.3, w = 0.5,
    st0 = 0.2, sz = 0.3, pc = 0.05)
  x <- .mixture_at(spec, at)
  xj <- .ctJuliaNumericVector(unname(x))
  cells <- m$pars[m$pars$matrix == 'PARS', ]
  pos <- function(p) sprintf('(%d, %d)', cells$row[cells$param == p], cells$col[cells$param == p])
  .ctJuliaEval(sprintf(paste0('ContinuousTimeSEM.ctsem_set_mixture!(nodes = 5, st0 = %s, ',
    'sz = %s, pcont = %s, contmax = 3.0, nst0 = 4, nsz = 3)'), pos('st0'), pos('sz'), pos('pc')))
  v <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_value', obj, xj))
  expect_true(is.finite(v))
  g <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad', obj, xj))
  fwd <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_forward', obj, xj))
  expect_equal(g, fwd, tolerance = 1e-9)
  expect_true(all(abs(g[names(x) %in% c('st0', 'sz', 'pc', 'lbdiff')]) > 0))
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
  spec <- .mixture_spec(m, d)
  obj <- .ctJuliaObjective(spec)
  withr::defer(.mixture_reset())
  .mixture_helpers()
  x <- .mixture_at(spec, c(vdrift = -0.2, lbdrift = -0.3, ltdrift = -0.4, vdiff = 0.3,
    lbdiff = 0.25, ltdiff = 0.2))
  xj <- .ctJuliaNumericVector(unname(x))
  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture!(nodes = 4)')
  g <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad', obj, xj))
  fwd <- as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_forward', obj, xj))
  expect_equal(g, fwd, tolerance = 1e-9)
  expect_true(all(abs(g[names(x) %in% c('lbdiff', 'ltdiff')]) > 0))
})
