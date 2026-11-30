# `ctFitUncertainty(fit, 'is' | 'checked', intoverpop = 'quadrature')`: the
# draws behind the intervals taken on the quadrature
# hybrid the continuation climbs (`.ctLaplaceContinue()`), by the method asked
# for.
#
# The engine's suite proves the rules and the climb. What is left for here is
# that the request changes the fit in the ways claimed and in no others: that
# a fit where Laplace is exact keeps its estimate and draws on it, that the
# record says what was done, and that each way of asking for something
# unsupported refuses rather than returning something that looks like an
# answer.

# A random effect on an identity-transformed parameter. Laplace is exact for
# that integrand, so there is nothing to correct -- which makes it the sharpest
# end-to-end check available: any movement here is the machinery inventing it.
.correct_test_model <- function() {
  model <- suppressWarnings(suppressMessages(ctModel(
    type = "ct", manifestNames = "Y1", latentNames = "eta1",
    LAMBDA = matrix(1), T0MEANS = matrix(0), CINT = matrix(0),
    T0VAR = matrix(0.5), MANIFESTMEANS = matrix("mmean"))))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$param %in% "mmean"] <- TRUE
  model
}

.correct_test_data <- function(nsubjects = 25, nobs = 6) {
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

.correct_cache <- new.env(parent = emptyenv())
.correct_fit <- function() {
  if (!exists("fit", envir = .correct_cache, inherits = FALSE)) {
    assign("fit", suppressMessages(ctFit(.correct_test_data(),
      .correct_test_model(), backend = "julia", intoverpop = "laplace",
      optimcontrol = list(finishsamples = 100))), envir = .correct_cache)
  }
  get("fit", envir = .correct_cache, inherits = FALSE)
}

# A short run: one round of 40 draws is enough to show the machinery working
# end to end, and not to pin a posterior.
.quadrature_is <- function(fit, method = "is", ...) {
  suppressWarnings(ctFitUncertainty(fit, method = method, intoverpop = "quadrature", finishsamples = 60,
    control = list(nodes = 5, isitersize = 40,
      imisMaxIter = 1L, isESS = 20, ...)))
}

test_that("a fit where Laplace is exact keeps its estimate, and records what was done", {
  skip_without_julia()
  skip_if_not_installed('mvtnorm'); skip_if_not_installed('diagis')
  fit <- .correct_fit()
  before <- as.numeric(fit$estimate$raw)

  set.seed(9)
  corrected <- .quadrature_is(fit)
  # The screen finds Laplace exact here (the file comment), so the hybrid is
  # the fit's own objective, nothing is continued, and the draws are taken on
  # it.
  record <- corrected$laplace$correction
  expect_identical(record$status, "exact")
  expect_equal(as.numeric(corrected$estimate$raw), before, tolerance = 1e-6)
  expect_equal(nrow(corrected$estimate$rawposterior), 60L)
  expect_equal(ncol(corrected$estimate$rawposterior), length(fit$estimate$raw))
  expect_false(is.null(corrected$uncertainty$imis))
  expect_equal(unname(corrected$estimate$se), unname(sqrt(diag(corrected$estimate$cov))))

  # The record every method writes, so summaries describe these draws.
  settings <- corrected$uncertainty$settings
  expect_identical(settings$method, "is")
  expect_identical(settings$draws, "imis")
  expect_identical(settings$control$likelihood, "quadrature")
  expect_identical(corrected$uncertainty$draws, "imis")
  expect_match(suppressMessages(summary(corrected))$uncertaintyNote,
    "method = 'is', intoverpop = 'quadrature'", fixed = TRUE)

  # And by 'checked', on the same density.
  set.seed(9)
  checked <- .quadrature_is(fit, method = "checked")
  expect_identical(checked$uncertainty$settings$method, "checked")
  expect_identical(checked$uncertainty$settings$control$likelihood, "quadrature")
  expect_equal(as.numeric(checked$estimate$raw), before, tolerance = 1e-6)
  expect_equal(nrow(checked$estimate$rawposterior), 60L)
})

test_that("correctEstimate = FALSE leaves the point where it was", {
  skip_without_julia()
  skip_if_not_installed('mvtnorm'); skip_if_not_installed('diagis')
  fit <- .correct_fit()
  set.seed(10)
  same <- .quadrature_is(fit, correctEstimate = FALSE)
  expect_equal(as.numeric(same$estimate$raw), as.numeric(fit$estimate$raw))
  expect_false(isTRUE(same$laplace$correction$applied))
  expect_identical(same$uncertainty$settings$control$likelihood, "quadrature")
})

test_that("requests it cannot serve are refused by name", {
  skip_without_julia()
  fit <- .correct_fit()
  # Only the methods that draw take the quadrature, and 'hessian' its
  # curvature, whose maximum the continuation certifies.
  expect_error(ctFitUncertainty(fit, "sandwich", intoverpop = "quadrature"),
    "applies to method = 'hessian', 'is' or 'checked'", fixed = TRUE)
  # Each density takes its own settings and the shared ones, nothing else.
  expect_error(ctFitUncertainty(fit, "is", intoverpop = "quadrature",
    control = list(particles = 100)),
    "control$particles is not used with intoverpop = 'quadrature'", fixed = TRUE)
  expect_error(ctFitUncertainty(fit, "is", intoverpop = "exact"),
    "intoverpop must be")
  # The names this took inside control before 4.0.0, refused with the
  # arguments that replace them.
  expect_error(ctFitUncertainty(fit, "is", control = list(likelihood = "quadrature")),
    "is now the argument intoverpop = 'quadrature' or filter = 'particle'", fixed = TRUE)
  expect_error(ctFitUncertainty(fit, uncertainty = "is"), "is now method")
  expect_error(ctFitUncertainty(fit, "is", draws = "normal"), "ctOptimUncertainty")
  # The quadrature and particle filter are the julia engine's.
  expect_error(ctFitUncertainty(ctstantestfit, "is", intoverpop = "quadrature"), "only available for backend='julia'")
  # The particle filter is sampled by 'is' alone.
  expect_error(ctFitUncertainty(fit, "checked", filter = "particle"), "sampled by method = 'is'")

  augmented <- suppressMessages(ctFit(.correct_test_data(),
    .correct_test_model(), backend = "julia", intoverpop = "augmented",
    optimcontrol = list(estonly = TRUE)))
  expect_error(ctFitUncertainty(augmented, "is", intoverpop = "quadrature"), "intoverpop = 'laplace'",
    fixed = TRUE)

  # Without uncertainty there is no curvature for the continuation's metric
  # or its certification, which is a different failure from the fit being
  # the wrong kind.
  estonly <- suppressMessages(ctFit(.correct_test_data(),
    .correct_test_model(), backend = "julia", intoverpop = "laplace",
    optimcontrol = list(estonly = TRUE)))
  expect_error(ctFitUncertainty(estonly, "is", intoverpop = "quadrature"), "covariance")
})

# How far the integration error can move the estimate: the refined fit's slope
# check where it read every flagged unit, the level read as a distance where it
# did not (`.ctLaplaceIntegrationError()`).
test_that("the integration error's se is the slope check's where one ran", {
  info <- list(error = 0.5, error_draws = 0.1, error_nodes = 0.3,
    error_residual = 0.1, centre_error = c(NaN, 0.2))
  slope <- ctsem:::.ctLaplaceIntegrationError(info, slope = 0.07)
  expect_equal(slope$se, 0.07)
  expect_identical(slope$se_from, "slope")
  level <- ctsem:::.ctLaplaceIntegrationError(info, slope = NA_real_)
  expect_equal(level$se, 1)
  expect_identical(level$se_from, "level")
  expect_identical(ctsem:::.ctLaplaceIntegrationError(info)$se_from, "level")
})

# The check's integral from its seeds (`.ctLaplaceCheckIntegral()`): each
# seed's log of its draws' mean is low by half its relative variance, so their
# mean over seeds is low by that, summed over units; the jackknife over the
# seeds is not. Fit-free: 20,000 units whose integral is 1, four seeds of 128
# lognormal weights of mean 1 each.
test_that("the check's integral takes the log's bias off over the seeds", {
  set.seed(3)
  n <- 20000L
  l <- matrix(0, n, 4L)
  for (s in 1:4) l[, s] <- log(rowMeans(matrix(exp(stats::rnorm(n * 128L) - 0.5), n)))
  r <- list(laplace_unit = numeric(n), check_unit = l)
  got <- ctsem:::.ctLaplaceCheckIntegral(r, rep(TRUE, 4L))
  # The mean of the logs is about n (e - 1) / 256, 134 nats, low; here 146,
  # where the total's standard error over the seeds is 19 and the
  # jackknife's -15.
  expect_lt(sum(rowMeans(l)), -100)
  expect_lt(abs(got$gap), 2 * got$gap_se)
  expect_equal(got$gap, sum(got$unit_gap))
  expect_equal(got$gap_se, stats::sd(colSums(l)) / 2)
  # One seed holding nearly all of a unit's mass: never above that seed's
  # estimate; a seed not finite, or one seed alone, keeps the mean.
  odd <- rbind(c(0, -10, -10, -10), c(0, NaN, -1, -1))
  j <- ctsem:::.ctSeedJackknife(odd)
  expect_lte(j[1], 0)
  expect_gt(j[1], mean(odd[1, ]))
  expect_true(is.nan(j[2]))
  expect_equal(ctsem:::.ctSeedJackknife(l[1:3, 1, drop = FALSE]), l[1:3, 1])
})

# The refined fit's pool is as wide as the call asks (`cores`), whatever
# width the fit itself ran at: read from `fit$optim$chunks`, a fit made at
# three cores was refined on three slots at `cores = 16`. Stopped at the
# point the width is set, so nothing here needs Julia.
test_that("the refined fit's pool is the call's cores, not the fit's", {
  width <- NULL
  testthat::local_mocked_bindings(
    .ctJuliaModule = function(...) NULL,
    .ctJuliaFitModes = function(...) NULL,
    .ctJuliaHoldModes = function(...) NULL,
    .ctBackendProgressSink = function(...) NULL,
    .ctBackendSetMaxChunks = function(n) {
      width <<- n
      stop("width set")
    })
  fit <- list(estimate = list(raw = c(0, 0)),
    model_spec = list(subject_starts = 1:4, project = NULL),
    optim = list(chunks = 3L))
  expect_error(ctsem:::.ctLaplaceContinue(fit, cores = 16L), "width set")
  expect_identical(width, 16L)
})

# `control$quadratureTolerance` sets how far the refined fit's rules may move
# an estimate, and the climb hands it to the engine (`slope_bar`). Mocked at
# the engine call and at the bridge, which the estimate crosses
# (`.ctJuliaNumericVector()`): with Julia on the machine an unmocked bridge
# starts a session and the test passes, and on the CRAN-mode runner, which
# has none, it errors. Any other call into Julia stops the test.
test_that("the refined fit's tolerance reaches the climb", {
  s <- ctsem:::.ctLaplaceRefineSettings(list())
  expect_identical(s$slope_bar, 0.5)
  s <- ctsem:::.ctLaplaceRefineSettings(list(quadratureTolerance = 0.1, nodes = 7))
  expect_identical(s$slope_bar, 0.1)
  expect_identical(s$nodes, 7L)
  expect_error(ctsem:::.ctLaplaceRefineSettings(list(quadratureTolerance = -1)),
    "quadratureTolerance")
  sent <- NULL
  testthat::local_mocked_bindings(
    .ctJuliaGet = function(x) x,
    .ctJuliaNumericVector = function(values) as.numeric(values),
    .ctJuliaPut = function(...) stop("no Julia here"),
    .ctJuliaEval = function(...) stop("no Julia here"),
    .ctJuliaCall = function(...) stop("no Julia here"))
  module <- list(ctsem_laplace_placed_optimize = function(...) {
    sent <<- list(...)
    list()
  })
  ctsem:::.ctLaplacePlacedClimb(module, NULL, c(0, 0), 1e-6, s)
  expect_identical(sent$slope_bar, 0.1)
  ctsem:::.ctLaplacePlacedClimb(module, NULL, c(0, 0), 1e-6, list())
  expect_identical(sent$slope_bar, 0.5)
})

# A refinement asked for after the fit forces the units the fit's own check
# carried, and climbs whatever the screen at the start says: where the screen
# found every unit's Laplace term within its tolerance it returned the fit
# untouched, forced units and all (anomS1 from a variational fit with 796
# units forced, 2026-11-27). Mocked at the engine, so nothing here needs Julia.
test_that("forced units are refined even where the screen passes", {
  climbed <- NULL
  testthat::local_mocked_bindings(
    .ctJuliaFitModes = function(...) NULL,
    .ctJuliaHoldModes = function(...) NULL,
    .ctBackendProgressSink = function(...) NULL,
    .ctBackendSetMaxChunks = function(n) 1L,
    .ctBackendRestoreMaxChunks = function(...) NULL,
    .ctJuliaObjective = function(...) NULL,
    .ctJuliaNumericVector = function(values) as.numeric(values),
    .ctJuliaVector = function(values) values,
    .ctJuliaGet = function(x) x,
    .ctBackendGapTolerance = function(...) 1e-6,
    .ctLaplacePlacedRefine = function(fit, module, cont, est, record, ...) {
      climbed <<- cont$force
      fit
    },
    .ctJuliaModule = function(...) list(
      ctsem_laplace_continuation = function(objective, values, ...) list(...),
      # The screen at the start: every unit within the tolerance.
      ctsem_laplace_continuation_info = function(cont) list(nodes = 5L,
        tolerance = 0.01, screen = 0.001, gap = 0.001, laplace_units = c(-1, -1),
        nflagged = length(cont$force), nunits = 2L, rule_failures = 0L,
        nlattice = 0L, error = 0)))
  fit <- list(estimate = list(raw = c(0, 0), loglik = -2),
    model_spec = list(subject_starts = 1:2, project = NULL))
  settings <- ctsem:::.ctLaplaceContinueDefaults
  settings$check <- FALSE
  out <- ctsem:::.ctLaplaceContinue(fit, control = settings)
  expect_null(climbed)
  expect_identical(out$laplace$correction$status, "exact")
  ctsem:::.ctLaplaceContinue(fit, control = settings, force = 2L)
  expect_identical(climbed, 2L)
})
