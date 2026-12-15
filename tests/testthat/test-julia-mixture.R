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

.mixture_helpers <- function() {
  .ctJuliaModule()
  invisible(.ctJuliaEval(paste0(
    'ContinuousTimeSEM.eval(:(_mixture_test_value(o, x) = ctsem_adjoint_gradient(o, x).value)); ',
    'ContinuousTimeSEM.eval(:(_mixture_test_grad(o, x) = collect(ctsem_adjoint_gradient(o, x).gradient))); ',
    'ContinuousTimeSEM.eval(:(_mixture_test_forward(o, x) = ForwardDiff.gradient(o, x))); ',
    'ContinuousTimeSEM.eval(:(_mixture_test_parts(o) = ',
    'length(_init_continuous_ekf_workspace(Float64, o.params).mix.parts)))')))
}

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

.mixture_noise_model <- function(variance = 'exp(v)', PARS = NULL) {
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'y', latentNames = c('x', 'v'),
    LAMBDA = matrix(c(1, 0), 1), DRIFT = matrix(c('xdrift', 0, 0, 'vdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('xdiff', 0, 0, 'vdiff'), 2, byrow = TRUE), CINT = matrix(0, 2),
    T0MEANS = matrix(0, 2), T0VAR = matrix(c(1, 0, 0, 0.6), 2),
    MANIFESTMEANS = matrix('mm'), MANIFESTVAR = matrix(variance), PARS = PARS))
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
  # Read through a PARS cell, the variance is integrated as it is written
  # directly: the PARS cell is evaluated at the nodes too.
  viapars <- .mixture_spec(.mixture_noise_model('PARS[1,1]', matrix('exp(v)')), d, 7)
  expect_equal(value(viapars), value(seven), tolerance = 1e-12)
  expect_equal(grad(viapars), r$gradient, tolerance = 1e-10)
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
    WIENER = c('exp(lb)', 'tau', 'w', 'st0', 'sz'),
    TDrandom = list(name = 'contaminated', manifest = 'rt', proportion = 'pc',
      density = 'uniform', maxrt = 3)))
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

test_that("a mixture node evaluates only the update cells it can change", {
  skip_on_cran()
  skip_without_julia()
  # The nondecision time and the manifest mean read a TD predictor and no
  # state, so they take one value at every node of a row.
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'rt', latentNames = c('v', 'lb'),
    manifesttype = 5, LAMBDA = matrix(c(1, 0), 1), TDpredNames = 'cond',
    TDPREDEFFECT = matrix(0, 2, 1),
    DRIFT = matrix(c('vdrift', 0, 0, 'lbdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('vdiff', 0, 0, 'lbdiff'), 2, byrow = TRUE),
    CINT = matrix(c(0.2, 0.05), 2), T0MEANS = matrix(c(1, 0.18), 2),
    T0VAR = matrix(c(0.5, 0, 0, 0.3), 2), MANIFESTMEANS = matrix('vcond * cond'),
    MANIFESTVAR = matrix(0), PARS = c('tau|param|FALSE', 'taucond||FALSE', 'vcond||FALSE'),
    WIENER = c('exp(lb)', 'tau * exp(taucond * cond)', 'w', 'st0', 0),
    TDrandom = list(name = 'contaminated', manifest = 'rt', proportion = 'pc',
      density = 'uniform', maxrt = 3)))
  m$pars$transform[m$pars$param %in% c('vdrift', 'lbdrift', 'vdiff', 'lbdiff', 'w',
    'st0', 'pc')] <- 'param'
  m$pars$indvarying <- FALSE
  set.seed(6)
  d <- do.call(rbind, lapply(1:2, function(i) data.frame(id = i,
    time = cumsum(c(0, stats::rexp(11))), cond = stats::rbinom(12, 1, 0.5),
    rt = sample(c(-1, 1), 12, TRUE, prob = c(0.3, 0.7)) * stats::runif(12, 0.4, 1.4))))
  spec <- .mixture_spec(m, d, 3)
  x <- .mixture_at(spec, c(vdrift = -0.2, lbdrift = -0.3, vdiff = 0.3, lbdiff = 0.25,
    tau = 0.3, taucond = 0.2, vcond = 0.4, w = 0.5, st0 = 0.2, pc = 0.05))
  .mixture_helpers()
  invisible(.ctJuliaEval(paste0('ContinuousTimeSEM.eval(:(_mixture_test_cells(o) = ',
    '(ws = _init_continuous_ekf_workspace(Float64, o.params); ',
    '[length(ws.mix.cells), length(ws.update_param_indices)])))')))
  cells <- as.integer(.ctJuliaCall('ContinuousTimeSEM._mixture_test_cells',
    .ctJuliaObjective(spec)))
  expect_gt(cells[1], 0)
  expect_lt(cells[1], cells[2])
  r <- .mixture_derivatives(spec, x)
  expect_equal(r$gradient, r$forward, tolerance = 1e-9)
  # The whole group at every node, its components recorded in the forward
  # pass as well: the old path, the same derivatives.
  on.exit(.ctJuliaEval(paste0('ContinuousTimeSEM.ctsem_set_mixture_cells!(true); ',
    'ContinuousTimeSEM.ctsem_set_mixture_forward_records!(false)')), add = TRUE)
  .ctJuliaEval(paste0('ContinuousTimeSEM.ctsem_set_mixture_cells!(false); ',
    'ContinuousTimeSEM.ctsem_set_mixture_forward_records!(true)'))
  obj <- .ctJuliaObjective(spec)
  xj <- .ctJuliaNumericVector(unname(x))
  old <- list(value = as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_value', obj, xj)),
    gradient = as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad', obj, xj)),
    hessian = as.matrix(.ctJuliaCall('ContinuousTimeSEM.ctsem_hessian', obj, xj)))
  expect_identical(r$value, old$value)
  expect_equal(r$gradient, old$gradient, tolerance = 1e-12)
  expect_equal(r$hessian, old$hessian, tolerance = 1e-12)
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

# Two processes, each measured by an item whose sd is its own volatility
# state, and a plain item on the first; with `coupled` their noises covary.
.mixture_vol_model <- function(coupled) {
  chdiag <- function(x) {
    m <- matrix('0', length(x), length(x))
    diag(m) <- x
    m
  }
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = c('y1', 'y2', 'y3'),
    latentNames = c('x1', 'x2', 'v1', 'v2'),
    LAMBDA = rbind(c(1, 0, 0, 0), c(0, 1, 0, 0), c('l3', 0, 0, 0)),
    DRIFT = chdiag(c('xd', 'xd', 'vd', 'vd')),
    DIFFUSION = if (coupled) matrix(c('xs', 0, 0, 0, 'xc', 'xs', 0, 0, 0, 0, 'vs', 0,
      0, 0, 'vc', 'vs'), 4, byrow = TRUE) else chdiag(c('xs', 'xs', 'vs', 'vs')),
    CINT = matrix(0, 4), T0MEANS = matrix(0, 4), T0VAR = diag(c(1, 1, 0.5, 0.5)),
    MANIFESTMEANS = matrix(0, 3), MANIFESTVAR = chdiag(c('exp(v1)', 'exp(v2)', 'e3'))))
  m$pars$transform[m$pars$param %in% c('xd', 'vd', 'xs', 'vs', 'xc', 'vc', 'l3', 'e3')] <-
    'param'
  m$pars$indvarying <- FALSE
  m
}
.mixture_vol_data <- function() {
  set.seed(4)
  do.call(rbind, lapply(1:2, function(i) {
    v <- cumsum(stats::rnorm(15, 0, 0.3))
    data.frame(id = i, time = cumsum(c(0, stats::rexp(14))),
      y1 = stats::rnorm(15, 0, exp(v)), y2 = stats::rnorm(15, 0, exp(0.8 * v)),
      y3 = stats::rnorm(15))
  }))
}
.mixture_vol_values <- c(xd = -0.6, vd = -0.4, xs = 0.8, vs = 0.5, xc = 0.4, vc = 0.35,
  l3 = 0.7, e3 = 0.6)

test_that("items whose states never covary integrate apart, as one integral", {
  skip_on_cran()
  skip_without_julia()
  model <- .mixture_vol_model
  d <- .mixture_vol_data()
  vals <- .mixture_vol_values
  .mixture_helpers()
  on.exit(.ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_groups!(true)'), add = TRUE)
  joint <- function(spec, x, on) {
    .ctJuliaEval(sprintf('ContinuousTimeSEM.ctsem_set_mixture_groups!(%s)', tolower(!on)))
    obj <- .ctJuliaObjective(spec)
    xj <- .ctJuliaNumericVector(unname(x))
    k <- .ctJuliaGet(.ctJuliaCall('ContinuousTimeSEM.ctsem_kalman', obj, xj,
      subject_matrices = FALSE, fields = c('y', 'ycov', 'etacov')))
    list(value = as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_value', obj, xj)),
      gradient = as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad', obj, xj)),
      y = k$y, ycov = k$ycov, etacov = k$etacov)
  }
  apart <- .mixture_spec(model(FALSE), d, 3)
  x <- .mixture_at(apart, vals)
  expect_identical(as.integer(.ctJuliaCall('ContinuousTimeSEM._mixture_test_parts',
    .ctJuliaObjective(apart))), 2L)
  expect_equal(joint(apart, x, FALSE), joint(apart, x, TRUE), tolerance = 1e-12)
  r <- .mixture_derivatives(apart, x)
  expect_equal(r$hessian, r$differences, tolerance = 1e-6)
  # The reverse passes run each mixture update again from what its row kept;
  # with every component's records kept from the forward pass instead, the
  # same derivatives.
  on.exit(.ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_recompute!(true)'), add = TRUE)
  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_recompute!(false)')
  xj <- .ctJuliaNumericVector(unname(x))
  kept <- list(gradient = as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad',
    .ctJuliaObjective(apart), xj)), hessian = as.matrix(.ctJuliaCall(
    'ContinuousTimeSEM.ctsem_hessian', .ctJuliaObjective(apart), xj)))
  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_recompute!(true)')
  expect_equal(r$gradient, kept$gradient, tolerance = 1e-12)
  expect_equal(r$hessian, kept$hessian, tolerance = 1e-12)
  # Their forward passes run the components with no trace; recorded and
  # dropped, the same derivatives.
  on.exit(.ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_forward_records!(false)'),
    add = TRUE)
  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_forward_records!(true)')
  dropped <- list(gradient = as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_grad',
    .ctJuliaObjective(apart), xj)), hessian = as.matrix(.ctJuliaCall(
    'ContinuousTimeSEM.ctsem_hessian', .ctJuliaObjective(apart), xj)))
  .ctJuliaEval('ContinuousTimeSEM.ctsem_set_mixture_forward_records!(false)')
  expect_equal(r$gradient, dropped$gradient, tolerance = 1e-12)
  expect_equal(r$hessian, dropped$hessian, tolerance = 1e-12)
  coupled <- .mixture_spec(model(TRUE), d, 3)
  expect_identical(as.integer(.ctJuliaCall('ContinuousTimeSEM._mixture_test_parts',
    .ctJuliaObjective(coupled))), 1L)
})

test_that("coupled states take a lattice where the product rule has more points", {
  skip_on_cran()
  skip_without_julia()
  d <- .mixture_vol_data()
  m <- .mixture_vol_model(TRUE)
  # 'auto' starts the lattice at 16 points a shift, doubling with the levels.
  auto <- .mixture_spec(m, d)
  expect_identical(auto$measurement$points, 16L)
  expect_identical(ctsem:::.ctNodeMeshLevel(auto, 2L)$measurement$points, 64L)
  expect_match(ctsem:::.ctJuliaSubstepMessage(list(nodes = 5L, lattice = c(6L, 288L))),
    "5 nodes a state, and over 6 states together by a lattice of 288 points")
  expect_match(ctsem:::.ctJuliaSubstepMessage(list(nodes = 5L)), "at 5 nodes[.]")
  .mixture_helpers()
  .ctJuliaEval(paste0(
    'ContinuousTimeSEM.eval(:(function _mixture_test_rule(o)\n',
    '  ws = _init_continuous_ekf_workspace(Float64, o.params)\n',
    '  Z, lw = _mixture_rule!(ws.mix, o.params.measurement)\n',
    '  w = exp.(lw)\n',
    '  E = Z * w\n',
    '  C = (Z .* transpose(w)) * transpose(Z) - LinearAlgebra.I\n',
    '  [length(w), maximum(abs, E), maximum(abs, C), abs(sum(w) - 1)]\n',
    'end))'))
  rule <- function(spec) as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_rule',
    .ctJuliaObjective(spec)))
  value <- function(spec, x) as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_value',
    .ctJuliaObjective(spec), .ctJuliaNumericVector(unname(x))))
  exact <- .mixture_spec(m, d, 21)
  x <- .mixture_at(exact, .mixture_vol_values)
  # 15 nodes a state are 225 points, more than 16 a shift's lattice: it takes
  # the lattice, its 144 points with the normal's mean and covariance exactly.
  lat <- .mixture_spec(m, d, 15)
  lat$measurement$points <- 16L
  r <- rule(lat)
  expect_identical(r[1], 144)
  expect_lt(max(r[2:4]), 1e-12)
  expect_identical(as.integer(.ctJuliaCall('ContinuousTimeSEM.ctsem_mixture_lattice',
    .ctJuliaObjective(lat))), c(2L, 144L))
  # It removes nearly all of the plug-in update's error (its accuracy is
  # measured in CT-SEM/scripts/mixture-update-2026-12/35_coupled_generated.R).
  plug <- .mixture_spec(m, d, 1)
  expect_lt(abs(value(lat, x) - value(exact, x)), 0.1 * abs(value(plug, x) - value(exact, x)))
  # 9 nodes a state, 81 points, fewer than the lattice's: the product rule.
  prod <- .mixture_spec(m, d, 9)
  prod$measurement$points <- 16L
  expect_identical(rule(prod)[1], 81)
  expect_identical(as.integer(.ctJuliaCall('ContinuousTimeSEM.ctsem_mixture_lattice',
    .ctJuliaObjective(prod))), c(0L, 0L))
  expect_equal(value(prod, x), value(.mixture_spec(m, d, 9), x), tolerance = 1e-14)
  der <- .mixture_derivatives(lat, x)
  expect_equal(der$gradient, der$forward, tolerance = 1e-9)
  expect_equal(der$hessian, der$differences, tolerance = 1e-6)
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
  # The curvature sweeps keep their workspace between calls, and a mixture
  # row's components record through the engine's own steps: their records are
  # counted from each subject's start, so the tape stops growing, and the
  # reverse pass runs each row's update again, so it holds one row's
  # components, not every row's.
  invisible(.ctJuliaEval(paste0(
    'ContinuousTimeSEM.eval(:(_mixture_test_tape(o) = sum((length(c.awsW.tape.updates) ',
    'for st in o.workspaces for (k, c) in st if k isa Tuple && first(k) === :tan_curvature); ',
    'init = 0)))')))
  tape <- function() as.numeric(.ctJuliaCall('ContinuousTimeSEM._mixture_test_tape',
    .ctJuliaObjective(spec)))
  first <- tape()
  for (i in 1:3) ev(x)
  expect_gt(first, 0)
  expect_lt(first, 15)
  expect_equal(tape(), first)
})

test_that("the Kalman report of a mixture row is the mixture's", {
  skip_on_cran()
  skip_without_julia()
  kal <- function(spec, x, fields) .ctJuliaGet(.ctJuliaCall('ContinuousTimeSEM.ctsem_kalman',
    .ctJuliaObjective(spec), .ctJuliaNumericVector(unname(x)), subject_matrices = FALSE,
    fields = fields))
  m <- .mixture_noise_model()
  d <- .mixture_noise_data()
  seven <- .mixture_spec(m, d, 7)
  x <- .mixture_at(seven, .mixture_noise_values)
  # The predicted variance is the state's plus E[exp(2 v)] over v's prior,
  # which seven nodes take to 1e-6; one node takes exp(2 v) at its mean.
  k <- kal(seven, x, c('eta', 'etacov', 'ycov'))
  expected <- k$etacov[1, , 1, 1] + exp(2 * k$eta[1, , 2] + 2 * k$etacov[1, , 2, 2])
  expect_lt(max(abs(k$ycov[1, , 1, 1] / expected - 1)), 1e-5)
  k1 <- kal(.mixture_spec(m, d, 1), x, c('eta', 'etacov', 'ycov'))
  expect_equal(k1$ycov[1, , 1, 1], k1$etacov[1, , 1, 1] + exp(2 * k1$eta[1, , 2]),
    tolerance = 1e-12)
  # A choice and response time row with a latent boundary: its PIT bounds
  # are the node mixture of the item's own distribution function, which for
  # an item with a uniform component is the component's mixed with the
  # diffusion's.
  mb <- suppressMessages(ctModel(type = 'ct', manifestNames = 'rt', latentNames = c('v', 'lb'),
    manifesttype = 5, LAMBDA = matrix(c(1, 0), 1),
    DRIFT = matrix(c('vdrift', 0, 0, 'lbdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('vdiff', 0, 0, 'lbdiff'), 2, byrow = TRUE),
    CINT = matrix(c(0.2, 0.05), 2), T0MEANS = matrix(c(1, 0.18), 2),
    T0VAR = matrix(c(0.5, 0.1, 0, 0.3), 2), MANIFESTMEANS = matrix(0),
    MANIFESTVAR = matrix(0), WIENER = c('exp(lb)', 'tau', 'w', 'st0', 'sz'),
    TDrandom = list(name = 'contaminated', manifest = 'rt', proportion = 'pc',
      density = 'uniform', maxrt = 3)))
  mb$pars$transform[mb$pars$param %in% c('vdrift', 'lbdrift', 'vdiff', 'lbdiff', 'tau', 'w',
    'st0', 'sz', 'pc')] <- 'param'
  mb$pars$indvarying <- FALSE
  set.seed(5)
  db <- data.frame(id = 1, time = cumsum(c(0, stats::rexp(9))),
    rt = sample(c(-1, 1), 10, TRUE, prob = c(0.3, 0.7)) * c(0.33, 2.9,
      stats::runif(8, 0.36, 1.4)))
  sb <- .mixture_spec(mb, db, 5)
  xb <- .mixture_at(sb, c(vdrift = -0.2, lbdrift = -0.3, vdiff = 0.3, lbdiff = 0.25,
    tau = 0.3, w = 0.5, st0 = 0.2, sz = 0.3, pc = 0.05))
  kb <- kal(sb, xb, c('eta', 'etacov', 'pitlower', 'pitupper', 'pittime'))
  gh <- .ctJuliaGet(.ctJuliaEval('ContinuousTimeSEM._gauss_hermite(5)'))
  z <- sqrt(2) * as.numeric(gh[[1]])
  wz <- as.numeric(gh[[2]]) / sqrt(pi)
  calls <- unlist(lapply(seq_len(nrow(db)), function(r) {
    m0 <- kb$eta[1, r, ]
    P0 <- kb$etacov[1, r, , ]
    b <- P0[, 2] / sqrt(P0[2, 2])
    xq <- outer(b, z) + m0
    sprintf(paste0('collect(ContinuousTimeSEM._wiener_item_cdf(%.17e, %.17e, %.17e, ',
      '(0.0, %.17e, 0.3, 0.5, 0.2, 0.3, 5.0)))'), xq[1, ],
      P0[1, 1] - b[1]^2, db$rt[r], exp(xq[2, ]))
  }))
  f <- as.matrix(.ctJuliaEval(paste0('hcat(', paste(calls, collapse = ', '), ')')))
  # The component, at proportion 0.05: either response, at a time uniform up
  # to 3.
  rtq <- rep(db$rt, each = length(z))
  upper <- rtq > 0
  plower <- 0.95 * ifelse(upper, f[1, ], f[2, ]) + 0.05 * 0.5
  f <- rbind(ifelse(upper, plower, 0), ifelse(upper, 1, plower),
    0.95 * f[3, ] + 0.05 * 0.5 * pmin(abs(rtq) / 3, 1))
  ref <- t(vapply(seq_len(nrow(db)), function(r)
    f[, (r - 1) * length(z) + seq_along(z)] %*% wz, numeric(3)))
  expect_lt(max(abs(cbind(kb$pitlower[, 1], kb$pitupper[, 1], kb$pittime[, 1]) - ref)), 1e-9)
})

test_that("stan says it evaluates a MANIFESTVAR that reads the state at the prediction", {
  skip_on_cran()
  msgs <- function(m) {
    out <- character()
    withCallingHandlers(suppressWarnings(ctFit(.mixture_noise_data(), m, backend = 'stan',
      fit = FALSE)), message = function(e) {
        out <<- c(out, conditionMessage(e))
        invokeRestart('muffleMessage')
      })
    any(grepl('MANIFESTVAR depends on the latent state', out))
  }
  expect_true(msgs(.mixture_noise_model()))
  expect_true(msgs(.mixture_noise_model('PARS[1,1]', matrix('exp(v)'))))
  expect_false(msgs(.mixture_noise_model('mvar')))
})

test_that("the Laplace sequential predictions of a mixture row are the mixture's", {
  skip_on_cran()
  skip_without_julia()
  # With the random effect's sd near zero, each row's prediction from the
  # earlier rows is the filter's report for the model without it: over the
  # nodes for a Gaussian item whose variance reads a state, and mixed over the
  # components' predictors for a choice and response time item.
  check <- function(m, d, values, random) {
    m0 <- m
    m$pars$indvarying <- m$pars$param %in% random
    s <- .mixture_spec(m, d, 5)
    s0 <- .mixture_spec(m0, d, 5)
    x <- .mixture_at(s, values)
    x[is.na(x)] <- -12
    sq <- .ctBackendJuliaValue(.ctJuliaModule()$ctsem_laplace_sequential(
      .ctJuliaObjective(s), .ctJuliaNumericVector(unname(x))))
    k <- .ctJuliaGet(.ctJuliaCall('ContinuousTimeSEM.ctsem_kalman', .ctJuliaObjective(s0),
      .ctJuliaNumericVector(unname(.mixture_at(s0, values))), subject_matrices = FALSE,
      fields = c('y', 'ycov')))
    expect_lt(max(abs(sq$y[1, , 1] - k$y[1, , 1])), 1e-9)
    expect_lt(max(abs(sq$ycov[1, , 1, 1] - k$ycov[1, , 1, 1])), 1e-9)
  }
  check(.mixture_noise_model(), .mixture_noise_data(nsub = 4, nobs = 10),
    .mixture_noise_values, 'mm')
  mw <- suppressMessages(ctModel(type = 'ct', manifestNames = 'rt', latentNames = c('v', 'lb'),
    manifesttype = 5, LAMBDA = matrix(c(1, 0), 1),
    DRIFT = matrix(c('vdrift', 0, 0, 'lbdrift'), 2, byrow = TRUE),
    DIFFUSION = matrix(c('vdiff', 0, 0, 'lbdiff'), 2, byrow = TRUE),
    CINT = matrix(c('vint', 0.05), 2), T0MEANS = matrix(c(1, 0.18), 2),
    T0VAR = matrix(c(0.5, 0, 0, 0.3), 2), MANIFESTMEANS = matrix(0),
    MANIFESTVAR = matrix(0), WIENER = c('exp(lb)', 0.3, 0.5)))
  mw$pars$transform[mw$pars$param %in% c('vdrift', 'lbdrift', 'vdiff', 'lbdiff', 'vint')] <-
    'param'
  mw$pars$indvarying <- FALSE
  set.seed(5)
  dw <- do.call(rbind, lapply(1:4, function(i) data.frame(id = i,
    time = cumsum(c(0, stats::rexp(9))),
    rt = sample(c(-1, 1), 10, TRUE, prob = c(0.3, 0.7)) * stats::runif(10, 0.4, 1.4))))
  check(mw, dw, c(vdrift = -0.4, lbdrift = -0.3, vdiff = 0.4, lbdiff = 0.3, vint = 0.3),
    'vint')
})

test_that("a fit chooses its nodes by levels of their own and reports them", {
  skip_on_cran()
  skip_without_julia()
  m <- .mixture_noise_model()
  fit <- suppressWarnings(ctFit(.mixture_noise_data(nsub = 4, nobs = 30), m, cores = 2,
    nlcontrol = list(maxtimestep = Inf)))
  nodes <- fit$substeps$nodes
  expect_true(is.integer(nodes) && nodes >= 3L && nodes <= 11L)
  expect_identical(fit$model_spec$measurement$nodes, nodes)
  expect_true(is.finite(fit$substeps$nodeshift))
  expect_true(is.finite(fit$substeps$nodellshift) && fit$substeps$nodellshift >= 0)
  # No time mesh at maxtimestep = Inf, so no substep level or error.
  expect_null(fit$substeps$level)
  expect_null(fit$substeps$shift)
  expect_match(ctsem:::.ctJuliaSubstepMessage(fit$substeps), "log likelihood by about")
  expect_true(is.finite(fit$estimate$loglik))
})
