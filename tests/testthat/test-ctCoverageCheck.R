# ctCoverageCheck() fits the model to the data, takes the estimates as
# generating values and runs ctPower() with the data as the design.

.coverage_julia_model <- function() {
  suppressWarnings(ctModel(type = "ct", LAMBDA = matrix(1, 1, 1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diff", 1, 1),
    MANIFESTVAR = matrix("mvar", 1, 1), MANIFESTMEANS = matrix("mmean||FALSE", 1, 1),
    T0VAR = matrix("t0v", 1, 1), T0MEANS = matrix(0, 1, 1), CINT = matrix(0, 1, 1)))
}

.coverage_julia_data <- function() {
  set.seed(11)
  times <- c(0, .5, 1, 1.7, 2.5, 3.4)
  drift <- -0.8; diffusion <- 0.5
  data <- do.call(rbind, lapply(seq_len(20), function(i) {
    state <- stats::rnorm(1, 0, .6)
    y <- numeric(length(times))
    for (t in seq_along(times)) {
      if (t > 1) {
        dt <- times[t] - times[t - 1]
        state <- exp(drift * dt) * state +
          stats::rnorm(1, 0, diffusion * sqrt((1 - exp(2 * drift * dt)) / (-2 * drift)))
      }
      y[t] <- state + stats::rnorm(1, 0, .3) + 1.2
    }
    data.frame(id = i, time = times, Y1 = y)
  }))
  data
}

test_that("ctCoverageCheck generates at the fit's estimates and reports coverage", {
  skip_without_julia()

  dat <- .coverage_julia_data()
  model <- .coverage_julia_model()

  res <- suppressWarnings(suppressMessages(ctCoverageCheck(
    initialData = dat, fittingModel = model, niter = 2,
    fitArgs = list(hess = list(verbose = 0)), cores = 1)))

  expect_s3_class(res, "ctPower")
  s <- summary(res)
  expect_setequal(s$target, c("drift", "diff", "mvar", "mmean", "t0v"))
  expect_true(all(s$attempted == 2))
  expect_true(all(c("truth", "bias", "coverage", "coverage_se") %in% names(s)))
  # The generating values are the initial fit's estimates, and the truth of
  # each target is its value there.
  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1)))
  pm <- summary(fit, parmatrices = FALSE)$popmeans
  est <- stats::setNames(pm[["50%"]], rownames(pm))
  expect_equal(res$settings$values$popmeans[names(est)], est, tolerance = 1e-3)
  expect_equal(s$truth[match(names(est), s$target)], unname(est), tolerance = 1e-3)
})
