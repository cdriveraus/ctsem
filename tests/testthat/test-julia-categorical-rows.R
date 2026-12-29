# Rows with several categorical items: the categorical check after a fit, and
# the refined fit with each row's items conditioned on together
# (R/ctCategoricalCheck.R). Three ordinal items on one process, without random
# effects, so each fit takes seconds; the engine's own tests check the joint
# row update's value and derivatives (test_categorical_joint_row.jl and
# scripts/categorical-joint-row-update-all-kinds-2026-12/).

.jrows_draw <- function(eta, tau) {
  invlog <- function(x) 1 / (1 + exp(-x))
  cumulative <- sapply(seq_along(tau), function(k) invlog(tau[k] - eta))
  p <- cbind(cumulative, 1)
  p <- cbind(p[, 1, drop = FALSE], t(apply(p, 1, diff)))
  apply(p, 1, function(pr) sample.int(length(pr), 1, prob = pmax(pr, 0)))
}

# The process, generated in R so that the data do not follow the engine's
# draws; strong loadings, so that the items' joint update differs from the
# one at a time.
.jrows_data <- local({
  d <- NULL
  function() {
    if (is.null(d)) {
      set.seed(7)
      nsub <- 40; nobs <- 12
      gen <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
        manifestNames = "eta", latentNames = "eta1", LAMBDA = matrix(1),
        DRIFT = matrix(-0.3), DIFFUSION = matrix(0.8), MANIFESTVAR = matrix(0.001),
        T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0),
        MANIFESTMEANS = matrix(0), Tpoints = nobs))
      d <<- data.frame(ctGenerate(gen, n = nsub, Tpoints = nobs, backend = "r"))
      for (i in 1:3) d[[paste0("o", i)]] <<- .jrows_draw(1.5 * d$eta,
        c(-1.0, 0.4, 1.9))
      d$eta <<- NULL
    }
    d
  }
})

.jrows_model <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 1,
    n.manifest = 3, manifestNames = paste0("o", 1:3), latentNames = "eta1",
    manifesttype = rep(2L, 3), ncategories = rep(4, 3),
    LAMBDA = matrix(c(1, "l2", "l3"), 3, 1), CINT = matrix(0),
    T0MEANS = matrix(0), MANIFESTVAR = diag(0, 3))))
  m$pars$indvarying <- FALSE
  m
}

.jrows_fits <- local({
  fits <- NULL
  function() {
    if (is.null(fits)) {
      d <- .jrows_data(); m <- .jrows_model()
      fits <<- list(default = suppressMessages(ctFit(d, m, cores = 2)),
        refined = suppressMessages(ctFit(d, m, cores = 2, intoverpop = "quadrature")))
    }
    fits
  }
})

test_that("the categorical check adds the joint update's gap to the log likelihood", {
  skip_on_cran()
  skip_without_julia()
  fit <- .jrows_fits()$default
  r <- fit$categorical
  expect_identical(r$method, "check")
  expect_identical(r$rows, sum(rowSums(!is.na(.jrows_data()[paste0("o", 1:3)])) >= 2))
  expect_true(r$status %in% c("passed", "flagged"))
  # The gap is the two objectives' difference at the estimate, evaluated
  # here independently of the check.
  joint <- fit$model_spec
  joint$categorical_joint <- 3L
  joint <- structure(joint, class = c("ctJuliaModel", "ctFitModel"))
  one <- ctsem:::.ctJuliaEvaluate(fit, gradient = FALSE)$value
  both <- ctsem:::.ctJuliaEvaluate(joint, pars = fit$estimate$raw,
    gradient = FALSE)$value
  expect_equal(r$gap, both - one, tolerance = 1e-10)
  expect_equal(fit$estimate$loglik_categorical, r$gap)
  expect_equal(ctsem:::.ctFitOptimisedLoglik(fit), one, tolerance = 1e-8)
  expect_equal(fit$estimate$loglik, one + r$gap, tolerance = 1e-8)
  expect_equal(sum(fit$estimate$subject_loglik), fit$estimate$loglik,
    tolerance = 1e-8)
  expect_length(r$shift, length(fit$estimate$raw))
  expect_true(any(grepl("categorical check", capture.output(print(fit)))))
})

test_that("checks without 'categorical' make no categorical check, and ctFitUncertainty() makes it", {
  skip_on_cran()
  skip_without_julia()
  fit <- suppressMessages(ctFit(.jrows_data(), .jrows_model(), cores = 2,
    optimcontrol = list(checks = c("randomeffects", "intervals"))))
  expect_null(fit$categorical)
  expect_null(fit$estimate$loglik_categorical)
  checked <- suppressMessages(ctFitUncertainty(fit, checks = "categorical"))
  expect_equal(checked$categorical$gap, .jrows_fits()$default$categorical$gap,
    tolerance = 1e-6)
})

test_that("the refined fit conditions on each row's items together, at its own maximum", {
  skip_on_cran()
  skip_without_julia()
  fits <- .jrows_fits()
  fit <- fits$refined
  expect_identical(fit$model_spec$categorical_joint, 3L)
  expect_identical(fit$categorical$method, "refined")
  expect_null(fit$estimate$loglik_categorical)
  # It went on from the fit of the rows one item at a time.
  expect_equal(fit$categorical$start$estimate, as.numeric(fits$default$estimate$raw),
    tolerance = 1e-4)
  at <- ctsem:::.ctJuliaEvaluate(fit)
  expect_equal(fit$estimate$loglik, at$value, tolerance = 1e-8)
  expect_lt(max(abs(at$gradient)), 1e-3)
  # At least as high on the joint objective as the default fit's estimate,
  # which is what the check scored.
  expect_gte(fit$estimate$loglik, fits$default$estimate$loglik - 1e-6)
  # The same fit, made after the default one.
  after <- suppressMessages(ctFitUncertainty(fits$default, intoverpop = "quadrature"))
  expect_identical(after$model_spec$categorical_joint, 3L)
  expect_equal(after$estimate$loglik, fit$estimate$loglik, tolerance = 1e-4)
})

test_that("the refined fit needs random effects or rows of categorical items", {
  skip_on_cran()
  skip_without_julia()
  d <- .jrows_data()[, c("id", "time", "o1")]
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 1,
    n.manifest = 1, manifestNames = "o1", latentNames = "eta1",
    manifesttype = 2L, ncategories = 4, LAMBDA = matrix(1), CINT = matrix(0),
    T0MEANS = matrix(0), MANIFESTVAR = matrix(0))))
  m$pars$indvarying <- FALSE
  expect_error(suppressMessages(ctFit(d, m, cores = 2, intoverpop = "quadrature")),
    "needs random effects, or two or more categorical")
})
