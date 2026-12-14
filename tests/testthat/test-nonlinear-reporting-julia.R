library(ctsem)
library(testthat)

context('nonlinearreportingjulia')

# Fitting is by far the expensive part of this file and none of the questions
# here are about fitting, so each model is built once, on first use, and shared.
# Two fits cover everything: one state dependent, one linear with correlated
# diffusion and unequal process scales -- the linear one has to be correlated,
# because a diagonal diffusion never exercises the companion-shock path at all
# and would let a wrong companion matrix pass every reduction check.
.ctTestFit <- local({
  store <- list()
  function(name, builder) {
    if (is.null(store[[name]])) store[[name]] <<- builder()
    store[[name]]
  }
})

.ctTestData <- function(seed, diffusion, nsubjects = 25, Tpoints = 12) {
  set.seed(seed)
  generating <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), DRIFT = matrix(c(-.4, .1, 0, -.3), 2, 2),
    CINT = matrix(c(.2, .1), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = diffusion))
  as.data.frame(suppressMessages(ctGenerate(generating, n = nsubjects,
    burnin = 5, dtmean = 1, logdtsd = .1, wide = FALSE, Tpoints = Tpoints)))
}

# State dependent: eta1's own decay depends on where eta2 is.
nonlinearFit <- function() .ctTestFit('nonlinear', function() {
  skip_without_julia()
  datalong <- .ctTestData(1, matrix(c(.5, 0, 0, .4), 2, 2))
  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), PARS = c('dr11|-log1p_exp(param)'),
    DRIFT = matrix(c('dr11 * (1 + 0.2 * eta2)', 'd21', 0, 'd22'), 2, 2),
    CINT = matrix(c('c1', 'c2'), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = matrix(c('df1', 0, 0, 'df2'), 2, 2)))
  model$pars$indvarying <- FALSE
  ctFit(datalong, model, backend = 'julia', cores = 1, verbose = 0)
})

# Linear, with correlated diffusion and processes on different scales.
linearFit <- function() .ctTestFit('linear', function() {
  skip_without_julia()
  datalong <- .ctTestData(5, matrix(c(1.0, 0.8, 0, 1.2), 2, 2), nsubjects = 30)
  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), DRIFT = matrix(c('d11', 'd21', 0, 'd22'), 2, 2),
    CINT = matrix(c('c1', 'c2'), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2),
    DIFFUSION = matrix(c('df11', 'df21', 0, 'df22'), 2, 2)))
  model$pars$indvarying <- FALSE
  ctFit(datalong, model, backend = 'julia', cores = 1, verbose = 0)
})

# State dependent, with a time independent predictor, for the covariate panel.
tipredFit <- function() .ctTestFit('tipred', function() {
  skip_without_julia()
  datalong <- .ctTestData(2, matrix(c(.5, 0, 0, .4), 2, 2), nsubjects = 30, Tpoints = 10)
  set.seed(3)
  values <- rnorm(length(unique(datalong$id)))
  datalong$TI1 <- values[match(datalong$id, unique(datalong$id))]
  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    n.TIpred = 1, manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    TIpredNames = 'TI1', tipredDefault = TRUE, LAMBDA = diag(2),
    PARS = c('dr11|-log1p_exp(param)'),
    DRIFT = matrix(c('dr11 * (1 + 0.2 * eta2)', 'd21', 0, 'd22'), 2, 2),
    CINT = matrix(c('c1', 'c2'), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = matrix(c('df1', 0, 0, 'df2'), 2, 2)))
  model$pars$indvarying <- FALSE
  ctFit(datalong, model, backend = 'julia', cores = 1, verbose = 0)
})


test_that('the state-dependent cell is found, and only it', {
  cells <- ctsem:::.ctFitContextDependentCells(nonlinearFit())
  expect_true(.ctModelIsContextDependent(nonlinearFit()))
  expect_true(all(cells$kind == 'state'))
  expect_true('DRIFT' %in% cells$matrix)
  expect_true(any(cells$matrix == 'DRIFT' & cells$row == 1 & cells$col == 1))
  # DRIFT[2,2] is a plain parameter and must not be swept in.
  expect_false(any(cells$matrix == 'DRIFT' & cells$row == 2 & cells$col == 2))
})

test_that('the evaluation point changes the dependent cell and nothing else', {
  t0 <- suppressMessages(ctSummaryMatrices(nonlinearFit()))
  mean <- suppressMessages(ctSummaryMatrices(nonlinearFit(), state = 'mean'))
  asymptotic <- suppressMessages(ctSummaryMatrices(nonlinearFit(), state = 'asymptotic'))
  explicit <- suppressMessages(ctSummaryMatrices(nonlinearFit(), state = c(0, 5)))

  expect_false(isTRUE(all.equal(t0$DRIFT[1, 1], mean$DRIFT[1, 1])))
  expect_false(isTRUE(all.equal(t0$DRIFT[1, 1], explicit$DRIFT[1, 1])))
  # Cells that do not depend on the state must be untouched by the choice.
  expect_equal(t0$DRIFT[2, 2], mean$DRIFT[2, 2])
  expect_equal(t0$DRIFT[2, 2], asymptotic$DRIFT[2, 2])
  expect_equal(t0$DIFFUSIONcov, mean$DIFFUSIONcov)

  # DRIFT[1,1] is dr11 * (1 + 0.2 * eta2), so doubling the multiplier by
  # setting eta2 = 5 must double the cell relative to eta2 = 0.
  atzero <- suppressMessages(ctSummaryMatrices(nonlinearFit(), state = c(0, 0)))
  expect_equal(explicit$DRIFT[1, 1], 2 * atzero$DRIFT[1, 1], tolerance = 1e-6)
})

# The julia half of ctExtract()'s state= argument; the stan half (which refuses
# it) is in test-context-dependence.R. Before this, the shorthands reached the
# engine as a bare string and died there with a Julia MethodError, an explicit
# vector worked but came back with nothing saying where it had been evaluated,
# and the stan method dropped the argument entirely.
test_that('ctExtract honours state= on julia and records the point', {
  fit <- nonlinearFit()
  default <- suppressMessages(ctExtract(fit))
  mean <- suppressMessages(ctExtract(fit, state = 'mean'))
  asymptotic <- suppressMessages(ctExtract(fit, state = 'asymptotic'))
  atzero <- suppressMessages(ctExtract(fit, state = c(0, 0)))
  atfive <- suppressMessages(ctExtract(fit, state = c(0, 5)))

  # Same words as ctSummaryMatrices() uses for the same points.
  expect_identical(attr(default, 'evaluatedAt'), ctsem:::.ctContextPopLabel)
  expect_identical(attr(mean, 'evaluatedAt'), "the estimate's mean smoothed latent state")
  expect_identical(attr(asymptotic, 'evaluatedAt'),
    "the system's asymptotic (fixed point) state")
  expect_identical(attr(atfive, 'evaluatedAt'), 'the supplied state')

  # The state dependent cell moves and the others do not -- the same claim
  # ctSummaryMatrices() makes, checked on the arrays it is computed from.
  expect_false(isTRUE(all.equal(default$pop_DRIFT[, 1, 1], mean$pop_DRIFT[, 1, 1])))
  expect_equal(default$pop_DRIFT[, 2, 2], mean$pop_DRIFT[, 2, 2])
  expect_equal(default$pop_DIFFUSION, mean$pop_DIFFUSION)
  # DRIFT[1,1] is dr11 * (1 + 0.2 * eta2): eta2 = 5 doubles it against eta2 = 0.
  expect_equal(atfive$pop_DRIFT[, 1, 1], 2 * atzero$pop_DRIFT[, 1, 1], tolerance = 1e-6)

  # Recorded, never messaged: ctExtract() is called repeatedly by the summaries.
  expect_no_message(ctExtract(fit))
  expect_no_message(ctExtract(fit, state = 'mean'))
})

test_that('the summary names the point, and does not name Jacobian blocks', {
  note <- summary(nonlinearFit())$parmatNote
  expect_match(note, 'DRIFT')
  expect_match(note, 'T0MEANS state')
  expect_false(grepl('JAx', note, fixed = TRUE))
})

test_that('a supplied state is one entry per latent process', {
  expect_error(suppressMessages(ctSummaryMatrices(nonlinearFit(), state = c(1, 2, 3, 4, 5))),
    'must have 2 entries')
  expect_length(ctsem:::.ctResolveState(nonlinearFit(), 'mean')$state,
    length(ctsem:::.ctContextBaseState(nonlinearFit())))
})

# An individually varying parameter is carried as a latent state with no
# dynamics, so a cell reading it is written from the state vector rather than
# from the parameter vector directly. An evaluation point that carried those
# entries pinned them to whatever raw vector built it, so every draw of a
# posterior swept through here reported the same value for such a cell -- and
# every uncertainty band around it was zero wide, with no error and no warning.
#
# Fit-free on purpose: nothing asked here needs an estimate, only the
# materialisation, so this runs in seconds and would have caught the defect.
carrierModel <- function() .ctTestFit('carrier', function() {
  skip_without_julia()
  datalong <- .ctTestData(7, matrix(c(.5, 0, 0, .4), 2, 2), nsubjects = 10,
    Tpoints = 6)
  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), DRIFT = matrix(c('d11', 'd21', 0, 'd22'), 2, 2),
    CINT = matrix(c('c1', 'c2'), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = matrix(c('df1', 0, 0, 'df2'), 2, 2)))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$matrix == 'DRIFT' & model$pars$row == 2 &
      model$pars$col == 2] <- TRUE
  # 'augmented' by name: the carrier state is that route's, and 'auto' takes
  # laplace for a DRIFT random effect.
  suppressMessages(ctFit(datalong, model, backend = 'julia', fit = FALSE,
    cores = 1, verbose = 0, intoverpop = 'augmented'))
})

test_that('a carrier cell follows raw whether or not a state is supplied', {
  fit <- carrierModel()
  expect_true(.ctModelIsContextDependent(fit))

  set.seed(4)
  npar <- ctsem:::.ctBackendNpar(fit)
  raw1 <- rnorm(npar, 0, .3)
  raw2 <- rnorm(npar, 0, .3)
  drift <- function(raw, ...) suppressMessages(
    ctBackendParMatrices(fit, raw = raw, trim = FALSE, ...))$DRIFT

  # DRIFT[2,2] is the individually varying parameter and DRIFT[1,1] is not, so
  # the two draws must differ in both, at the default point and at a supplied
  # one. This is the regression: DRIFT[2,2] used to be identical across draws
  # the moment a state was passed.
  state <- c(.3, -.2)
  expect_false(isTRUE(all.equal(drift(raw1, state = state)[2, 2],
    drift(raw2, state = state)[2, 2])))
  expect_false(isTRUE(all.equal(drift(raw1, state = state)[1, 1],
    drift(raw2, state = state)[1, 1])))

  # And no cell of this model depends on where the processes are, so naming a
  # point must not change any of it -- the state argument moves the dynamic
  # processes and nothing else.
  expect_equal(drift(raw1, state = state), drift(raw1))
  expect_equal(drift(raw2, state = state), drift(raw2))

  # A state at the augmented length is refused rather than quietly overwriting
  # the carriers, which is how the defect reached the engine.
  expect_error(drift(raw1, state = rep(0, 5)), 'must have 2 entries')
})

# The same model on its default route, laplace, where the random DRIFT effect
# is a coordinate of the parameter vector rather than a carrier state.
defaultDriftModel <- function() .ctTestFit('default-drift', function() {
  skip_without_julia()
  datalong <- .ctTestData(7, matrix(c(.5, 0, 0, .4), 2, 2), nsubjects = 10,
    Tpoints = 6)
  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), DRIFT = matrix(c('d11', 'd21', 0, 'd22'), 2, 2),
    CINT = matrix(c('c1', 'c2'), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = matrix(c('df1', 0, 0, 'df2'), 2, 2)))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$matrix == 'DRIFT' & model$pars$row == 2 &
      model$pars$col == 2] <- TRUE
  suppressMessages(ctFit(datalong, model, backend = 'julia', fit = FALSE,
    cores = 1, verbose = 0))
})

test_that('on the default route a varying DRIFT cell follows raw, and no state moves it', {
  fit <- defaultDriftModel()
  expect_false(is.null(fit$laplace))
  # Nothing here depends on where the processes are once the effect is not a
  # state, so the model is linear.
  expect_false(.ctModelIsContextDependent(fit))

  set.seed(4)
  npar <- ctsem:::.ctBackendNpar(fit)
  raw1 <- rnorm(npar, 0, .3)
  raw2 <- rnorm(npar, 0, .3)
  drift <- function(raw, ...) suppressMessages(
    ctBackendParMatrices(fit, raw = raw, trim = FALSE, ...))$DRIFT
  state <- c(.3, -.2)
  expect_false(isTRUE(all.equal(drift(raw1, state = state)[2, 2],
    drift(raw2, state = state)[2, 2])))
  expect_false(isTRUE(all.equal(drift(raw1, state = state)[1, 1],
    drift(raw2, state = state)[1, 1])))
  expect_equal(drift(raw1, state = state), drift(raw1))
  expect_equal(drift(raw2, state = state), drift(raw2))
  # Two latent processes and nothing else: a state is two entries long.
  expect_error(drift(raw1, state = rep(0, 3)), 'must have 2 entries')
})

test_that("method='simulate' reduces exactly to the linearised answer when linear", {
  linear <- linearFit()
  expect_false(.ctModelIsContextDependent(linear))

  times <- c(0, .5, 1, 2, 4)
  simulated <- suppressMessages(ctDiscretePars(linear, times = times,
    method = 'simulate', nsamples = 3))
  linearised <- suppressMessages(ctDiscretePars(linear, times = times, nsamples = 3))
  # Integrating a linear system and exponentiating its drift are the same
  # calculation; if they are not, the integrator is wrong.
  expect_equal(apply(simulated, c(3, 4, 5), median),
    apply(linearised, c(3, 4, 5), median), tolerance = 1e-10)

  # And the integrator against the closed form directly, at the point estimate.
  state <- ctsem:::.ctContextBaseState(linear)
  response <- ctsem:::.ctNonlinearImpulseResponse(linear, state, times)
  drift <- suppressMessages(ctBackendParMatrices(linear, trim = FALSE))$DRIFT
  for (k in seq_along(times)) {
    expect_equal(unname(response[k, , ]),
      unname(as.matrix(Matrix::expm(drift * times[k]))), tolerance = 1e-10)
  }
})

test_that("the linearised panel is the Jacobian's, which a small simulated shock tends to", {
  fit <- nonlinearFit()
  times <- c(0, 1, 4)
  state <- ctsem:::.ctResolveState(fit, 'asymptotic')$state
  mats <- suppressMessages(ctBackendParMatrices(fit, state = state))

  # eta1's decay rate depends on eta2: DRIFT[1,2] is fixed at 0, so DRIFT's
  # value at the state says eta2 cannot affect eta1, where the model linearised
  # there, the Jacobian, has 0.2 dr11 eta1 in that place. The panel used to
  # exponentiate DRIFT's value, and said it was the linearisation.
  expect_equal(unname(mats$DRIFT[1, 2]), 0)
  expect_gt(abs(mats$JAx[1, 2]), 1e-3)
  linearised <- suppressMessages(ctDiscretePars(fit, times = times,
    state = 'asymptotic', nsamples = 3))
  expect_true(attr(linearised, 'jacobian'))
  expect_gt(abs(apply(linearised, c(3, 4, 5), median)[3, 1, 2]), 1e-3)

  # At a fixed point the response to a shock shrinking to zero is the
  # linearisation's: an independent check of both the Jacobian the panel reads
  # and the engine's trajectories.
  eps <- 1e-5
  small <- ctsem:::.ctNonlinearImpulseResponse(fit, state, times,
    raw = fit$estimate$raw, shock = diag(eps, 2)) / eps
  for (k in seq_along(times)) expect_equal(unname(small[k, , ]),
    unname(as.matrix(Matrix::expm(mats$JAx * times[k]))), tolerance = 1e-4)

  # The simulated panel starts at the identity by construction and finds the
  # effect too, at a shock of one sd.
  simulated <- suppressMessages(ctDiscretePars(fit, times = times,
    method = 'simulate', nsamples = 3, state = 'asymptotic'))
  expect_equal(unname(apply(simulated, c(3, 4, 5), median)[1, , ]), diag(2),
    tolerance = 1e-8)
  expect_true(abs(apply(simulated, c(3, 4, 5), median)[3, 1, 2]) > 1e-3)
})

test_that("a fitted network's edges are the linearisation it says they are", {
  fit <- nonlinearFit()
  state <- ctsem:::.ctResolveState(fit, 'asymptotic')$state
  net <- ctNetwork(fit, dt = 1, standardise = FALSE, state = 'asymptotic',
    quiet = TRUE)
  expect_true(attr(net, 'jacobian'))
  expect_message(ctNetwork(fit, dt = 1, state = 'asymptotic'),
    'these edges are a linearisation', fixed = TRUE)
  # The Jacobian's medians over the draws, each at its own fixed point; a cell
  # that is one parameter has its median at the estimate, which ctSummaryMatrices()
  # gives in place of the draws' (test-ctCalcPerDraw.R).
  jac <- suppressMessages(ctSummaryMatrices(fit, state = 'asymptotic'))$JAx
  draws <- apply(ctsem:::.ctBackendPopArrays(fit, state = state)$pop_JAx, c(2, 3),
    stats::median)
  expect_equal(unname(jac), unname(draws), tolerance = 0.05)
  expect_equal(unname(net$DRIFT), unname(jac))
  expect_gt(abs(net$DRIFT[1, 2]), 1e-3)
  # The temporal network is the median of each draw's transition.
  pop <- ctsem:::.ctBackendPopArrays(fit, state = state)$pop_JAx
  transitions <- apply(pop, 1, function(d) as.matrix(Matrix::expm(d)))
  expect_equal(unname(c(net$temporal)), apply(transitions, 1, stats::median),
    tolerance = 0.05)
  # Where no cell reads the state the Jacobians are DRIFT and LAMBDA.
  linear <- linearFit()
  lnet <- ctNetwork(linear, dt = 1, standardise = FALSE, quiet = TRUE)
  mats <- suppressMessages(ctSummaryMatrices(linear))
  expect_equal(unname(lnet$DRIFT), unname(as.matrix(mats$DRIFT)))
  expect_equal(unname(lnet$measurement), unname(as.matrix(mats$LAMBDA)))
})

# The Jacobian at the estimate, against the slopes of the model's own drift
# written out by hand from summary()'s estimates: f1 = dr11 (1 + 0.2 eta2)
# eta1 + c1 and f2 = d21 eta1 + d22 eta2 + c2.
.handJacobian <- function(fit, s) {
  pm <- summary(fit, parmatrices = FALSE, digits = 12)$popmeans
  # The 50% column holds each parameter's estimate, its median under the
  # fit's normal draws; a fit without draws has its estimate as the mean.
  m <- stats::setNames(pm[[intersect(c("50%", "mean"), names(pm))[1L]]],
    rownames(pm))
  matrix(c(m[['dr11']] * (1 + 0.2 * s[2]), m[['d21']],
    0.2 * m[['dr11']] * s[1], m[['d22']]), 2, 2)
}

test_that("ctSummaryMatrices gives the Jacobians at the estimate, and its transition", {
  fit <- nonlinearFit()
  s <- c(eta1 = 0.7, eta2 = -1.3)
  J <- .handJacobian(fit, s)
  mats <- suppressMessages(ctSummaryMatrices(fit, state = s))
  expect_equal(unname(mats$estimate$JAx), J, tolerance = 1e-8)
  # DRIFT holds the cells' values there, not their slopes.
  expect_equal(unname(mats$estimate$DRIFT[1, 2]), 0)
  expect_equal(unname(mats$estimate$dtDRIFT), unname(as.matrix(Matrix::expm(J))),
    tolerance = 1e-8)
  # No measurement cell reads the state.
  expect_equal(unname(mats$estimate$Jy), unname(mats$estimate$LAMBDA))
  # The draws' summary carries them too, named as DRIFT and LAMBDA are.
  expect_identical(dimnames(mats$JAx), dimnames(mats$DRIFT))
  expect_identical(dimnames(mats$Jy), dimnames(mats$LAMBDA))
  # DRIFT is lower triangular here, so its exponential has no eta2 -> eta1
  # effect; the Jacobian's does.
  expect_gt(abs(mats$dtDRIFT[1, 2]), 1e-3)
  # summary() lists neither Jacobian: for a linear model they repeat DRIFT and
  # LAMBDA.
  table <- suppressMessages(summary(fit))$parmatrices
  expect_false(any(table$matrix %in% c('JAx', 'Jy')))
})

test_that("ctDiscretePars carries the effects at the estimate, which summary and the plot read", {
  fit <- nonlinearFit()
  s <- c(eta1 = 0.7, eta2 = -1.3)
  J <- .handJacobian(fit, s)
  times <- c(0, 1, 2.5)
  dp <- suppressMessages(ctDiscretePars(fit, times = times, state = s, nsamples = 5))
  estimate <- attr(dp, 'estimate')
  expect_identical(dimnames(estimate), dimnames(dp)[-1])
  for (k in seq_along(times)) expect_equal(unname(estimate[1, k, , ]),
    unname(as.matrix(Matrix::expm(J * times[k]))), tolerance = 1e-8)

  out <- summary(dp)
  peak <- out[out$row == 'eta1' & out$col == 'eta2' & out$quantity == 'peak', ]
  curve <- estimate[1, , 'eta1', 'eta2']
  expect_equal(peak$estimate, unname(curve[which.max(abs(curve))]))

  line <- ctDiscreteParsPlot(dp, indices = matrix(c(1, 2), 1), ggcode = TRUE)$dt
  expect_equal(line$value, unname(curve))
  median <- ctDiscreteParsPlot(dp, indices = matrix(c(1, 2), 1), ggcode = TRUE,
    line = 'median')$dt
  expect_equal(median$value, unname(apply(unclass(dp)[, 1, , 1, 2], 2, stats::median)))
  expect_equal(median$ymin, line$ymin)
})

test_that("the estimate's standardised effects and simulated response reduce when linear", {
  linear <- linearFit()
  mats <- suppressMessages(ctSummaryMatrices(linear))$estimate
  # The stationary covariance solved here, from DRIFT and DIFFUSIONcov at the
  # estimate: A S + S A' + Q = 0.
  A <- unname(as.matrix(mats$DRIFT))
  Q <- unname(as.matrix(mats$DIFFUSIONcov))
  S <- matrix(-solve(kronecker(diag(2), A) + kronecker(A, diag(2)), c(Q)), 2, 2)
  sd <- sqrt(diag(S))
  dp <- suppressMessages(ctDiscretePars(linear, times = 1, standardise = TRUE,
    nsamples = 5))
  expect_equal(unname(attr(dp, 'estimate')[1, 1, , ]),
    as.matrix(Matrix::expm(A)) * outer(1 / sd, sd), tolerance = 1e-8)

  times <- c(0, 1, 2.5)
  simulated <- suppressMessages(ctDiscretePars(linear, times = times,
    method = 'simulate', nsamples = 2))
  linearised <- suppressMessages(ctDiscretePars(linear, times = times, nsamples = 2))
  expect_equal(attr(simulated, 'estimate'), attr(linearised, 'estimate'),
    tolerance = 1e-8)
})

test_that("method='simulate' is refused where it cannot be honoured", {
  expect_error(ctDiscretePars(ctstantestfit, times = 1, method = 'simulate'),
    "backend='julia'")
})

# 'asymptotic' is each draw's own fixed point: checked against the drift's
# residual at it, and the draw's Jacobian there, each from a separate call per
# draw.
test_that("'asymptotic' evaluates each draw at its own fixed point", {
  fit <- nonlinearFit()
  rows <- round(seq(1, nrow(ctsem:::.ctBackendRawSamples(fit)), length.out = 5))
  draws <- ctsem:::.ctBackendRawSamples(fit)[rows, , drop = FALSE]
  start <- ctsem:::.ctContextAsymptoticState(fit)
  states <- ctsem:::.ctContextAsymptoticStates(fit, draws, start)
  expect_equal(attr(states, 'unresolved'), 0L)
  expect_true(all(apply(states, 2, stats::sd) > 1e-4))
  extracted <- suppressMessages(ctExtract(fit, state = 'asymptotic', nsamples = 5))
  for (d in seq_len(nrow(draws))) {
    m <- suppressMessages(ctBackendParMatrices(fit, raw = draws[d, ],
      state = states[d, ], trim = FALSE))
    expect_lt(max(abs(m$DRIFT[1:2, 1:2] %*% states[d, ] + m$CINT[1:2, 1])), 1e-6)
    expect_equal(unname(extracted$pop_JAx[d, , ]), unname(m$JAx[1:2, 1:2]),
      tolerance = 1e-10)
  }
  # At the estimate the estimate's own.
  mats <- suppressMessages(ctSummaryMatrices(fit, state = 'asymptotic'))$estimate
  at <- suppressMessages(ctBackendParMatrices(fit, state = start, trim = FALSE))
  expect_equal(unname(mats$JAx), unname(at$JAx[1:2, 1:2]), tolerance = 1e-10)
  # 'simulate' starts where 'linearise' evaluates: by default each draw's own
  # initial state, as the help says.
  sim <- suppressMessages(ctDiscretePars(fit, times = c(0, 1), method = 'simulate',
    nsamples = 2))
  expect_identical(attr(sim, 'stateLabel'), ctsem:::.ctContextPopLabel)
})

test_that('the covariate dynamics panel is built from each level\'s own state', {
  tipfit <- tipredFit()

  panel <- suppressMessages(ctsem:::.ctPredictTIPDynamics(tipfit, tipredIndex = 1,
    values = c(-1, 0, 1), times = c(0, 1, 2, 4), ntipred = 1, nsamples = 3,
    latentNames = c('eta1', 'eta2')))
  median <- apply(panel, c(2, 3, 4, 5), stats::median)

  # The reading the linear panel has, preserved: a one unit impulse starts at
  # one and decays to zero for a stable process -- at every covariate level,
  # even though each level is evaluated at a different state.
  for (level in 1:3) expect_equal(unname(median[level, 1, , ]), diag(2),
    tolerance = 1e-8)
  expect_true(all(abs(median[, 4, 1, 1]) < abs(median[, 1, 1, 1])))

  # And the levels differ, which is what the panel is for.
  expect_true(diff(range(median[, 3, 1, 1])) > 1e-6)
})

test_that('every impulseType and standardise combination reduces when linear', {
  # Correlated diffusion and unequal process scales: the case that exposes a
  # correlation being used where a regression coefficient belongs. Both earlier
  # test models have diagonal diffusion and never exercise the companion path.
  correlated <- linearFit()

  mats <- suppressMessages(ctSummaryMatrices(correlated))
  expect_gt(abs(stats::cov2cor(mats$DIFFUSIONcov)[2, 1]), .2)
  scales <- sqrt(diag(mats$asymDIFFUSIONcov))
  expect_gt(max(scales) / min(scales), 1.3)

  times <- c(0, .5, 1, 2, 4)
  # Every interpretation, both scalings. Simulating a linear system and
  # exponentiating its drift are the same calculation whichever companion
  # matrix is applied, so any of these failing means the two paths disagree
  # about what was asked for.
  for (impulseType in ctsem:::.ctCompanionTypes) for (standardise in c(FALSE, TRUE)) {
    simulated <- suppressMessages(ctDiscretePars(correlated, times = times,
      method = 'simulate', nsamples = 3, impulseType = impulseType,
      standardise = standardise))
    linearised <- suppressMessages(ctDiscretePars(correlated, times = times,
      nsamples = 3, impulseType = impulseType, standardise = standardise))
    expect_equal(apply(simulated, c(3, 4, 5), stats::median),
      apply(linearised, c(3, 4, 5), stats::median), tolerance = 1e-9)
  }
})

test_that('the phase portrait recovers the fixed point and the curved nullcline', {
  portrait <- suppressMessages(ctPhasePortrait(nonlinearFit(), latents = c('eta1', 'eta2'),
    gridsize = 11, extent = 'sd', plot = FALSE))
  expect_true(all(is.finite(portrait$field$dx)))

  # The marked point is where the field vanishes, to solver tolerance.
  field <- ctsem:::.ctFieldFunction(nonlinearFit())
  state <- ctsem:::.ctResolveState(nonlinearFit(), 'asymptotic')$state
  expect_lt(max(abs(field(state))), 1e-6)

  # DRIFT[1,1] depends on eta2 while DRIFT[2,] does not depend on anything, so
  # eta1's nullcline must bend and eta2's must not. Straightness is measured as
  # the residual of a straight line fit through the contour.
  straightness <- vapply(split(portrait$nullclines, portrait$nullclines$process),
    function(piece) {
      if (nrow(piece) < 4) return(NA_real_)
      max(abs(stats::residuals(stats::lm(y ~ x, data = piece)))) /
        max(diff(range(piece$y)), 1e-8)
    }, numeric(1))
  expect_lt(straightness[['eta2']], 1e-6)
  expect_gt(straightness[['eta1']], straightness[['eta2']])
})

test_that('the state dependence plot recovers the specified relationship', {
  # DRIFT[1,1] was specified as dr11 * (1 + 0.2 * eta2), so its value must be
  # exactly linear in eta2 with slope 0.2 * dr11. Recovering that from the
  # fitted engine is a check on the whole materialise-at-a-state path.
  values <- suppressMessages(ctStateDependencePlot(nonlinearFit(), along = 'eta2',
    gridsize = 11, nsamples = 5, plot = FALSE))
  expect_equal(unique(values$cell), 'DRIFT[1,1]')

  straight <- stats::lm(middle ~ along, data = values)
  # suppressWarnings: R objects to an essentially perfect fit, which is the
  # property being tested.
  expect_gt(suppressWarnings(summary(straight))$r.squared, 1 - 1e-9)
  intercept <- unname(stats::coef(straight)[1])
  slope <- unname(stats::coef(straight)[2])
  expect_equal(slope, 0.2 * intercept, tolerance = 1e-6)
})

test_that('the state dependence plot declines a linear model rather than drawing nothing', {
  linear <- linearFit()
  expect_error(ctStateDependencePlot(linear), 'nothing to plot')
})
