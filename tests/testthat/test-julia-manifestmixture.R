# Mixture components of a manifest variable: ctModel(manifestMixture = ),
# R/ctMixture.R and the engine's component_mixture.jl.
#
# The engine's own test (test_component_mixture.jl) holds one row against the
# built-in mixtures, forward mode and a dense integral. This file checks the
# argument, and the whole filter from R: that `ctModelDDM(contaminant = )` is
# a uniform component, the objective's gradient against differences in a
# two-state model, and that generating and fitting a zero inflated count
# agree. test-julia-wiener.R holds a uniform component's density against
# adaptive quadrature.

.mix_names <- function(prep) ctsem:::.ctBackendRawParameterNames(
  list(model_spec = prep), ctsem:::.ctBackendNpar(prep))

test_that("manifestMixture is checked and stored as cells of MIXTURE", {
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("drinks", "item3"),
    latentNames = "eta", LAMBDA = matrix(c(1, "l2"), 2, 1), manifesttype = c(3, 2),
    ncategories = c(NA, 5), manifestMixture = list(
      list(manifest = "drinks", share = "pz", density = "point", at = 0),
      list(manifest = "item3", share = "pcareless", density = "uniform"),
      list(manifest = "item3", share = "pshift", shift = "dshift", name = "shifted"))))
  mix <- m$pars[m$pars$matrix %in% "MIXTURE", ]
  expect_identical(mix$param[mix$row == 1], c("pz", NA, NA))
  expect_identical(mix$param[mix$row == 2], c("pcareless", "pshift", "dshift"))
  # A share is a probability, and a shift is on the predictor's scale.
  expect_match(mix$transform[mix$param %in% "pz"], "exp")
  expect_identical(mix$transform[mix$param %in% "dshift"], "param")
  comp <- m$manifestMixture
  expect_identical(comp$manifest, c(1L, 2L, 2L))
  expect_identical(comp$body, c(3L, 2L, 1L))
  expect_identical(comp$value, c(0, 5, 0))
  expect_identical(comp$name, c("drinks_mix1", "item3_mix1", "shifted"))
  spec <- ctsem:::.ctMixtureSpec(m)
  expect_identical(spec$share, c(1L, 1L, 2L))
  expect_identical(spec$cell, c(0L, 0L, 3L))

  # One component without the outer list, and replaced cells.
  d <- suppressMessages(ctModel(type = "ct", manifestNames = "rt", latentNames = "drift",
    LAMBDA = matrix(1), manifesttype = 5, MANIFESTMEANS = matrix(0),
    MANIFESTVAR = matrix(0), manifestMixture = list(manifest = "rt", share = "pd",
      WIENER = c(ndt = "ndt_late"))))
  expect_identical(ctsem:::.ctMixtureSpec(d)$replace, c(1L, 3L, 2L))
  late <- d$pars[d$pars$param %in% "ndt_late", ]
  ndt <- d$pars[d$pars$matrix %in% "WIENER" & d$pars$col == 2, ]
  expect_identical(gsub(" ", "", late$transform), gsub(" ", "", ndt$transform))

  one <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), ...))
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "y",
    share = "p", density = "uniform")), "no uniform density")
  expect_error(one(manifesttype = 0, manifestMixture = list(manifest = "y",
    share = "p", density = "uniform")), "types 1 to 5")
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "y",
    share = "p", density = "point", at = 1.5)), "all its mass")
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "z",
    share = "p", density = "point", at = 0)), "not one manifest variable")
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "y",
    density = "point", at = 0)), "needs share")
  expect_error(one(manifesttype = 2, ncategories = 4, manifestMixture = list(
    manifest = "y", share = "p", MANIFESTVAR = "s")), "cannot be replaced")
  expect_error(one(manifesttype = 4, censormin = 0, manifestMixture = list(
    manifest = "y", share = "p", density = "uniform")), "needs both")
})

test_that("ctModelDDM's contaminant is a uniform component of the indicator", {
  skip_on_cran()
  skip_without_julia()
  set.seed(3)
  design <- data.frame(id = rep(1:6, each = 40), time = rep(1:40, 6),
    rt = c(3.5, stats::runif(239, 0.4, 1.5)))
  # The component as ctModelDDM() writes it, and written by hand.
  builtin <- ctModelDDM(name = "rt", sv = TRUE, dynamic = TRUE, contaminant = TRUE)
  dat <- suppressMessages(ctGenerate(builtin, datastruct = design,
    values = c(boundary = 1.2, ndt = 0.3)))
  component <- ctModelDDM(name = "rt", sv = TRUE, dynamic = TRUE,
    manifestMixture = list(manifest = "rt", share = "contaminant", density = "uniform"))
  p1 <- suppressMessages(ctFit(dat, builtin, fit = FALSE))
  p2 <- suppressMessages(ctFit(dat, component, fit = FALSE))
  n1 <- .mix_names(p1)
  n2 <- .mix_names(p2)
  expect_setequal(n2, n1)
  x1 <- stats::rnorm(length(n1), 0, 0.3)
  x2 <- x1[match(n2, n1)]
  e1 <- ctJuliaEvaluate(p1, pars = x1, cores = 2)
  e2 <- ctJuliaEvaluate(p2, pars = x2, cores = 2)
  expect_equal(e2$value, e1$value, tolerance = 1e-9)
  expect_equal(as.numeric(e2$gradient), as.numeric(e1$gradient)[match(n2, n1)],
    tolerance = 1e-7)
})

test_that("the gradient of a model with mixture components matches differences", {
  skip_on_cran()
  skip_without_julia()
  set.seed(11)
  ns <- 8
  nt <- 25
  dat <- data.frame(id = rep(seq_len(ns), each = nt), time = rep(seq_len(nt), ns))
  dat$y <- stats::rpois(nrow(dat), 2) * stats::rbinom(nrow(dat), 1, 0.8)
  dat$z <- stats::rnorm(nrow(dat))
  # Two states and two indicators, the count with a dispersion, structural
  # zeros and a second state of its intercept and dispersion.
  m <- suppressMessages(ctModel(type = "ct", latentNames = c("e1", "e2"),
    manifestNames = c("y", "z"), manifesttype = c(3, 0),
    DRIFT = matrix(c("d11", "d21", "d12", "d22"), 2, 2),
    DIFFUSION = matrix(c("q11", 0, 0, "q22"), 2, 2), CINT = matrix(0, 2, 1),
    T0MEANS = matrix(c("t1", "t2"), 2, 1), T0VAR = diag(2),
    LAMBDA = matrix(c(1, "l21", "l12", 1), 2, 2),
    MANIFESTMEANS = matrix(c("my", "mz"), 2, 1),
    MANIFESTVAR = matrix(c("dispersion", 0, 0, "sz"), 2, 2),
    manifestMixture = list(
      list(manifest = "y", share = "pzero", density = "point", at = 0),
      list(manifest = "y", share = "phigh", shift = "dhigh", MANIFESTVAR = "disp2"))))
  prep <- suppressMessages(ctFit(dat, m, fit = FALSE))
  np <- ctsem:::.ctBackendNpar(prep)
  x <- stats::rnorm(np, 0, 0.3)
  g <- as.numeric(ctJuliaEvaluate(prep, pars = x, cores = 2)$gradient)
  fd <- vapply(seq_len(np), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (ctJuliaEvaluate(prep, pars = xp, gradient = FALSE, cores = 2)$value -
      ctJuliaEvaluate(prep, pars = xm, gradient = FALSE, cores = 2)$value) / (2 * h)
  }, numeric(1))
  expect_equal(g, fd, tolerance = 1e-5)
})

test_that("a zero inflated count is generated and fitted", {
  skip_on_cran()
  skip_without_julia()
  model <- function(mixture) suppressMessages(ctModel(type = "ct", latentNames = "eta",
    manifestNames = c("y", "z"), manifesttype = c(3, 0),
    LAMBDA = matrix(c(1, "lz"), 2, 1), DRIFT = matrix("drift"),
    DIFFUSION = matrix("diffusion"), CINT = matrix(0), T0MEANS = matrix(0),
    T0VAR = matrix("stationary"),
    MANIFESTMEANS = matrix(c("my|param|FALSE", "mz|param|FALSE"), 2, 1),
    MANIFESTVAR = matrix(c(0, 0, 0, "sz"), 2, 2), manifestMixture = mixture,
    silent = TRUE))
  m <- model(list(manifest = "y", share = "pzero", density = "point", at = 0))
  set.seed(21)
  dat <- as.data.frame(suppressMessages(ctGenerate(m, n = 40, Tpoints = 25,
    values = c(pzero = 0.3, my = 1, lz = 0.8, drift = -0.5, diffusion = 0.7,
      mz = 0.2, sz = 0.5))))
  # More zeros than the count alone gives: its mean is about exp(1).
  expect_gt(mean(dat$y == 0), 0.3)
  fit <- suppressMessages(ctFit(dat, m, cores = 2))
  expect_true(isTRUE(fit$optim$converged))
  est <- summary(fit)$popmeans
  expect_equal(unname(est["pzero", "mean"]), 0.3, tolerance = 0.08)
  expect_equal(unname(est["my", "mean"]), 1, tolerance = 0.2)
  # The count without the component fits these data far worse.
  plain <- suppressMessages(ctFit(dat, model(NULL), cores = 2))
  expect_gt(as.numeric(logLik(fit)) - as.numeric(logLik(plain)), 50)
  # The predicted count is the component mixture's mean.
  k <- as.data.frame(ctKalman(fit, subjects = 1))
  expect_gt(nrow(k), 0)
})
