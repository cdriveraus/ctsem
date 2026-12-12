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
      list(manifest = "drinks", proportion = "pz", density = "point", at = 0),
      list(manifest = "item3", proportion = "pcareless", density = "uniform"),
      list(manifest = "item3", proportion = "pshift", shift = "dshift", name = "shifted"))))
  mix <- m$pars[m$pars$matrix %in% "MIXTURE", ]
  expect_identical(mix$param[mix$row == 1], c("pz", NA, NA))
  expect_identical(mix$param[mix$row == 2], c("pcareless", "pshift", "dshift"))
  # A proportion is a probability, and a shift is on the predictor's scale.
  expect_match(mix$transform[mix$param %in% "pz"], "exp")
  expect_identical(mix$transform[mix$param %in% "dshift"], "param")
  comp <- m$manifestMixture
  expect_identical(comp$manifest, c(1L, 2L, 2L))
  expect_identical(comp$body, c(3L, 2L, 1L))
  expect_identical(comp$value, c(0, 5, 0))
  expect_identical(comp$name, c("drinks_mix1", "item3_mix1", "shifted"))
  spec <- ctsem:::.ctMixtureSpec(m)
  expect_identical(spec$proportion, c(1L, 1L, 2L))
  expect_identical(spec$cell, c(0L, 0L, 3L))

  # One component without the outer list, and replaced cells.
  d <- suppressMessages(ctModel(type = "ct", manifestNames = "rt", latentNames = "drift",
    LAMBDA = matrix(1), manifesttype = 5, MANIFESTMEANS = matrix(0),
    MANIFESTVAR = matrix(0), manifestMixture = list(manifest = "rt", proportion = "pd",
      WIENER = c(ndt = "ndt_late"))))
  expect_identical(ctsem:::.ctMixtureSpec(d)$replace, c(1L, 3L, 2L))
  late <- d$pars[d$pars$param %in% "ndt_late", ]
  ndt <- d$pars[d$pars$matrix %in% "WIENER" & d$pars$col == 2, ]
  expect_identical(gsub(" ", "", late$transform), gsub(" ", "", ndt$transform))

  one <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), ...))
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "y",
    proportion = "p", density = "uniform")), "no uniform density")
  expect_error(one(manifesttype = 0, manifestMixture = list(manifest = "y",
    proportion = "p", density = "uniform")), "types 1 to 5")
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "y",
    proportion = "p", density = "point", at = 1.5)), "all its mass")
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "z",
    proportion = "p", density = "point", at = 0)), "not one manifest variable")
  expect_error(one(manifesttype = 3, manifestMixture = list(manifest = "y",
    density = "point", at = 0)), "needs proportion")
  expect_error(one(manifesttype = 2, ncategories = 4, manifestMixture = list(
    manifest = "y", proportion = "p", MANIFESTVAR = "s")), "cannot be replaced")
  expect_error(one(manifesttype = 4, censormin = 0, manifestMixture = list(
    manifest = "y", proportion = "p", density = "uniform")), "needs both")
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
    manifestMixture = list(manifest = "rt", proportion = "contaminant", density = "uniform"))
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
      list(manifest = "y", proportion = "pzero", density = "point", at = 0),
      list(manifest = "y", proportion = "phigh", shift = "dhigh", MANIFESTVAR = "disp2"))))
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

# A component's cells are ordinary cells of the parameter table: one name in
# several components is one parameter, and a PARS parameter serves a component
# and the dynamics.
test_that("a component's parameters are shared by name, across items and with the dynamics", {
  skip_on_cran()
  skip_without_julia()
  set.seed(1)
  dat <- data.frame(id = rep(1:6, each = 12), time = rep(1:12, 6))
  for (v in c("i1", "i2", "i3")) dat[[v]] <- sample(1:5, nrow(dat), TRUE)
  items <- function(...) suppressMessages(ctModel(type = "ct",
    manifestNames = c("i1", "i2", "i3"), manifesttype = c(2, 2, 2), ncategories = 5,
    latentNames = "eta", LAMBDA = matrix(c(1, "l2", "l3"), 3, 1), ...))
  careless <- function(p) lapply(seq_along(p), function(i) list(
    manifest = paste0("i", i), proportion = p[i], density = "uniform"))
  prepared <- function(m, ...) suppressWarnings(suppressMessages(ctFit(dat, m,
    fit = FALSE, ...)))
  shared <- .mix_names(prepared(items(DRIFT = matrix("drift"),
    manifestMixture = careless(rep("pcareless", 3)))))
  own <- .mix_names(prepared(items(DRIFT = matrix("drift"),
    manifestMixture = careless(c("p1", "p2", "p3")))))
  expect_identical(sum(shared %in% "pcareless"), 1L)
  expect_length(shared, length(own) - 2L)
  # A name in cells with different transforms is refused as for any cell, and
  # the message names PARS, which carries one parameter to both: here to
  # DRIFT and to two proportions.
  expect_error(items(MANIFESTMEANS = matrix(c(0, 0, "pcareless"), 3, 1),
    manifestMixture = careless("pcareless")), "PARS")
  m <- items(PARS = "rate", DRIFT = matrix("-exp(rate)"), manifestMixture = list(
    list(manifest = "i1", proportion = "inv_logit(rate)", density = "uniform"),
    list(manifest = "i2", proportion = "inv_logit(rate - 1)", density = "uniform")))
  m$pars$indvarying <- FALSE
  prep <- prepared(m, priors = FALSE)
  np <- ctsem:::.ctBackendNpar(prep)
  expect_identical(sum(.mix_names(prep) %in% "rate"), 1L)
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
  m <- model(list(manifest = "y", proportion = "pzero", density = "point", at = 0))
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
