# Random effects the subject filter integrates given the unit's other effects
# (.ctJuliaLaplaceHybridGiven(), the engine's CTSEMHybrid `varying`): effects
# on PARS cells that mean calculations read, affine in them jointly once the
# coordinates are held. A latent interaction, `w * xi1 * xi2`, keeps xi1 as
# the Laplace coordinate and integrates xi2 and zt with slopes in xi1.

.hg_model <- function(interaction = TRUE) {
  eta <- if (interaction) "zt + w*xi1*xi2" else "zt + w*xi2"
  fixed <- paste0(c(paste0("nu", 1:6), "l2", "l4", "l6", "w"), ", indvarying=FALSE")
  suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = paste0("y", 1:6), latentNames = "dummy", LAMBDA = matrix(0, 6, 1),
    MANIFESTMEANS = matrix(c("nu1 + xi1", "nu2 + l2*xi1", "nu3 + xi2",
      "nu4 + l4*xi2", paste0("nu5 + ", eta), paste0("nu6 + l6*(", eta, ")")), 6, 1),
    # The residual sds fixed at the generating 0.5: with two indicators a
    # factor, a free one can run to zero at this sample size.
    MANIFESTVAR = diag(0.5, 6),
    PARS = c(paste0(c("xi1", "xi2", "zt"), ", indvarying=TRUE, mean=0"), fixed),
    T0MEANS = matrix(0), T0VAR = matrix(1), DRIFT = matrix(-1),
    DIFFUSION = matrix(0), CINT = matrix(0))))
}

# One row a person: xi correlated, zt regressed on them, eta = zt + w xi1 xi2.
.hg_data <- function(n = 40) {
  set.seed(4)
  xi1 <- stats::rnorm(n)
  xi2 <- 0.3 * xi1 + sqrt(1 - 0.09) * stats::rnorm(n)
  zt <- 0.4 * xi1 + 0.3 * xi2 + stats::rnorm(n, 0, 0.6)
  eta <- zt + 0.4 * xi1 * xi2
  f <- cbind(xi1, 0.8 * xi1, xi2, 1.2 * xi2, eta, 0.9 * eta)
  y <- f + matrix(stats::rnorm(6 * n, 0, 0.5), n, 6)
  colnames(y) <- paste0("y", 1:6)
  data.frame(id = seq_len(n), time = 0, y)
}

.hg_spec <- function(interaction = TRUE, layer = FALSE) {
  if (layer) withr::local_options(ctsem.laplace.hybrid = FALSE)
  suppressWarnings(suppressMessages(ctFit(.hg_data(), .hg_model(interaction),
    backend = "julia", intoverpop = "laplace", fit = FALSE)))
}

.hg_handle <- function(spec) structure(spec, class = c("ctJuliaModel", "ctFitModel"))

test_that("a latent interaction keeps one effect as the coordinate and integrates the rest", {
  skip_without_julia()
  spec <- .hg_spec()
  h <- spec$laplace$hybrid
  # xi1 the coordinate; xi2 and zt integrated, read by the means of y3 to y6.
  expect_identical(as.integer(h$veffect), 2:3)
  expect_identical(as.integer(h$effect), rep(0L, 4))
  expect_identical(as.integer(h$kind), rep(1L, 4))
  expect_identical(as.integer(h$target), 3:6)
  expect_identical(ctsem:::.ctLaplaceTerm(spec), "twostep")
  # The one-step term has no deviations of these to profile: the layer takes them.
  expect_null(ctsem:::.ctLaplaceOneStep(spec)$laplace$hybrid)
  # Without the product every effect enters affinely, and none is a coordinate.
  lin <- .hg_spec(interaction = FALSE)
  expect_identical(as.integer(lin$laplace$hybrid$veffect), 1:3)
})

test_that("without the product the filter's integral is the layer's exact one", {
  skip_without_julia()
  # Every effect affine: the layer's Laplace term and the filter's integral
  # are both the exact marginal, through slopes the filter computes from the
  # cells (l2, l4, l6, w).
  hy <- .hg_handle(.hg_spec(interaction = FALSE))
  la <- .hg_handle(.hg_spec(interaction = FALSE, layer = TRUE))
  set.seed(2)
  for (i in 1:2) {
    x <- stats::rnorm(ctsem:::.ctBackendNpar(hy), 0, 0.3)
    a <- ctJuliaEvaluate(hy, x, gradient = TRUE, cores = 1L)
    b <- ctJuliaEvaluate(la, x, gradient = TRUE, cores = 1L)
    expect_equal(a$value, b$value, tolerance = 1e-8)
    expect_equal(a$gradient, b$gradient, tolerance = 1e-6)
  }
})

test_that("the slopes' gradient agrees with forward mode and differences", {
  skip_without_julia()
  hy <- .hg_handle(.hg_spec())
  set.seed(3)
  np <- ctsem:::.ctBackendNpar(hy)
  x <- stats::rnorm(np, 0, 0.2)
  a <- ctJuliaEvaluate(hy, x, gradient = TRUE, cores = 1L)
  f <- ctJuliaEvaluate(hy, x, gradient = TRUE, gradient_method = "forward", cores = 1L)
  expect_equal(a$gradient, f$gradient, tolerance = 1e-6)
  h <- 1e-5
  fd <- vapply(seq_len(np), function(i) {
    e <- numeric(np); e[i] <- h
    (ctJuliaEvaluate(hy, x + e, gradient = FALSE, cores = 1L)$value -
      ctJuliaEvaluate(hy, x - e, gradient = FALSE, cores = 1L)$value) / (2 * h)
  }, numeric(1))
  expect_equal(a$gradient, fd, tolerance = 1e-5)
})

test_that("a fit's Hessian with slopes in the coordinate agrees with differences of its gradient", {
  skip_without_julia()
  fit <- suppressWarnings(suppressMessages(ctFit(.hg_data(), .hg_model(),
    backend = "julia", cores = 1)))
  est <- fit$estimate$raw
  # Formed afresh at the estimate: the fit may keep one from nearby.
  fresh <- fit
  fresh$uncertainty$hessian <- NULL
  H <- suppressMessages(ctsem:::.ctBackendHessian(fresh, est))
  np <- length(est)
  h <- 1e-5
  Hfd <- vapply(seq_len(np), function(i) {
    e <- numeric(np); e[i] <- h
    (ctJuliaEvaluate(fit, est + e, cores = 1L)$gradient -
      ctJuliaEvaluate(fit, est - e, cores = 1L)$gradient) / (2 * h)
  }, numeric(np))
  expect_equal(unname(H), (Hfd + t(Hfd)) / 2, tolerance = 1e-4)
})
