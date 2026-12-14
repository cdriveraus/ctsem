library(ctsem)
library(testthat)

# ---------------------------------------------------------------------------
# Arithmetic, seeds and argument checks: no fits, no engine.

test_that("ctPower's summary counts a rule's successes out of the datasets it judged", {
  # 100 datasets: 5 fits failed, the rule held in 76 of the 95 others.
  n <- 100L
  estimate <- c(rep(NA_real_, 5L), seq(0.1, 0.9, length.out = 95L))
  lower <- estimate - 0.2
  upper <- estimate + 0.2
  success <- c(rep(NA, 5L), rep(TRUE, 76L), rep(FALSE, 19L))
  estimates <- data.frame(design = "d", analysis = "fit", replicate = seq_len(n),
    target = "x", estimate = estimate, lower = lower, upper = upper,
    truth = 0.5, covered = ifelse(is.na(lower), NA, lower <= 0.5 & 0.5 <= upper),
    success = success, note = "", stringsAsFactors = FALSE)
  s <- ctsem:::.ctPowerSummarise(estimates, list(x = function(x) TRUE))
  expect_equal(nrow(s), 1L)
  expect_equal(s$attempted, 100L)
  expect_equal(s$estimated, 95L)
  expect_equal(s$evaluated, 95L)
  expect_equal(s$successes, 76L)
  expect_equal(s$rate, 76 / 95)
  expect_equal(s$yield, 0.76)
  expect_equal(s$rate_se, sqrt((76 / 95) * (19 / 95) / 95))
  wilson <- stats::prop.test(76, 95, correct = FALSE)$conf.int
  expect_equal(c(s$rate_lower, s$rate_upper), as.numeric(wilson), tolerance = 1e-10)
  error <- estimate[-(1:5)] - 0.5
  expect_equal(s$bias, mean(error))
  expect_equal(s$rmse, sqrt(mean(error^2)))
  expect_equal(s$sd, stats::sd(estimate[-(1:5)]))
  expect_equal(s$intervals, 95L)
  expect_equal(s$width, 0.4)
  expect_equal(s$coverage, mean(abs(error) <= 0.2))
})

test_that("ctPower's summary leaves rule columns empty for a target without a rule", {
  estimates <- data.frame(design = "d", analysis = "fit", replicate = 1:3,
    target = rep(c("x", "y"), each = 3L), estimate = 1, lower = 0, upper = 2,
    truth = 1, covered = TRUE, success = c(TRUE, FALSE, TRUE, NA, NA, NA),
    note = "", stringsAsFactors = FALSE)
  s <- ctsem:::.ctPowerSummarise(estimates, list(x = function(x) TRUE))
  expect_equal(s$rate[s$target == "x"], 2 / 3)
  expect_true(is.na(s$rate[s$target == "y"]))
  expect_true(is.na(s$evaluated[s$target == "y"]))
  expect_true(is.na(s$rate_lower[s$target == "y"]))
  # No rule at all: no rule columns.
  expect_false("rate" %in% names(ctsem:::.ctPowerSummarise(estimates, list())))
})

test_that("each dataset and fit gets its own seed from its position", {
  grid <- expand.grid(d = 1:10, r = 1:100, a = 0:3)
  seeds <- mapply(function(d, r, a) ctsem:::.ctPowerSeed(7, d, r, a),
    grid$d, grid$r, grid$a)
  expect_false(anyDuplicated(seeds) > 0L)
  expect_true(all(is.finite(seeds)) && is.integer(seeds))
  expect_identical(ctsem:::.ctPowerSeed(7, 2, 3, 0), seeds[grid$d == 2 &
      grid$r == 3 & grid$a == 0])
  expect_false(identical(ctsem:::.ctPowerSeed(7, 2, 3, 0),
    ctsem:::.ctPowerSeed(8, 2, 3, 0)))
})

test_that("ctPower refuses malformed arguments before generating anything", {
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = "y1", latentNames = "eta1", LAMBDA = matrix(1),
    CINT = matrix("cint"))))
  # Any model not identical to the generating one is another model.
  other <- model
  attr(other, "different") <- TRUE
  local_mocked_bindings(.ctPowerTruthFit = function(...) stop("reached the engine"),
    .package = "ctsem")
  design <- list(a = list(n = 10, Tpoints = 5))
  expect_error(ctPower(model, list(list(n = 10))), "named list of designs")
  expect_error(ctPower(model, list(a = list(n = 10, values = 1))),
    "Design a gives values")
  expect_error(ctPower(model, list(a = data.frame(x = 1))),
    "datastruct needs the column")
  expect_error(ctPower(model, design, fitArgs = list(priors = TRUE)),
    "named list of analyses")
  expect_error(ctPower(model, design, fitArgs = list(a = list(cores = 4))),
    "Analysis a gives cores")
  expect_error(ctPower(model, design, fitArgs = list(a = list(model = other))),
    "give targets and their true values")
  expect_error(ctPower(model, design, targets = c(x = "cint"),
    fitArgs = list(a = list(model = other))), "truth needs a value for x")
  expect_error(ctPower(model, design, targets = c(x = "cint"), truth = c(y = 1)),
    "truth names y, which is not a target")
  expect_error(ctPower(model, design, targets = c(x = "cint"),
    rule = list(y = function(x) TRUE)), "rule names y")
  expect_error(ctPower(model, design, targets = list(function(m) 1)),
    "needs a name")
  expect_error(ctPower(model, design, targets = c(x = "cint", x = "drift_eta1")),
    "must differ")
  # Valid arguments reach the true values' fit, which is mocked here.
  expect_error(ctPower(model, design, targets = c(x = "cint")),
    "reached the engine")
})

test_that("ctPower names summary() rows as its targets do", {
  skip_on_cran()
  s <- summary(ctsemtestfit)
  rows <- ctsem:::.ctPowerRows(s)
  expect_false(anyDuplicated(rows$name) > 0L)
  expect_equal(rows$estimate[rows$name == "drift_eta1"],
    s$popmeans["drift_eta1", "50%"])
  expect_equal(rows$upper[rows$name == "popsd_mm_Y1"], s$popsd["mm_Y1", "97.5%"])
  expect_equal(rows$lower[rows$name == "mm_Y2__mm_Y1"],
    s$rawpopcorr["mm_Y2__mm_Y1", "2.5%"])
  cell <- s$parmatrices[s$parmatrices$matrix == "DIFFUSIONcor" &
      s$parmatrices$row == 2 & s$parmatrices$col == 1, ]
  expect_equal(rows$estimate[rows$name == "DIFFUSIONcor[2,1]"], cell[["50%"]])
  defaults <- names(ctsem:::.ctPowerDefaultTargets(s))
  expect_true(all(c("drift_eta1", "popsd_mm_Y1", "mm_Y2__mm_Y1") %in% defaults))
  expect_false(any(grepl("[", defaults, fixed = TRUE)))
})

test_that("ctPower names each level's sds and correlations with the level", {
  # summary() of a fit with random effects at two levels: a table per level.
  row <- function(names) matrix(c(1, 0.5, 2), length(names), 3, byrow = TRUE,
    dimnames = list(names, c("2.5%", "50%", "97.5%")))
  s <- list(popmeans = row(c("mm1", "drift_eta1")),
    popsd.id = row(c("mm1", "T0m_eta1")), popsd.study = row("drift_eta1"),
    rawpopcorr.id = row("T0m_eta1__mm1"),
    popsd.idNote = "a note, not a table")
  rows <- ctsem:::.ctPowerRows(s)
  expect_setequal(rows$name, c("mm1", "drift_eta1", "popsd_mm1.id",
    "popsd_T0m_eta1.id", "popsd_drift_eta1.study", "T0m_eta1__mm1.id"))
  expect_equal(rows$estimate, rep(0.5, 6L))
  expect_equal(rows$lower, rep(1, 6L))
  expect_equal(rows$upper, rep(2, 6L))
  # One level with random effects: summary()'s tables carry no level.
  single <- ctsem:::.ctPowerRows(list(popsd = row("mm1"),
    rawpopcorr = row("T0m_eta1__mm1")))
  expect_setequal(single$name, c("popsd_mm1", "T0m_eta1__mm1"))
})

# ---------------------------------------------------------------------------
# One small run, shared: the image model, two designs, two datasets each, a
# working analysis and one whose every fit fails.

.power_values <- list(popmeans = c(cint = 1, drift_eta1 = -0.5),
  popsd = c(cint = 0.5))

.power_run <- function() fit_cached("ctPower two designs", {
  ctPower(image_model(),
    designs = list(short = list(n = 15, Tpoints = 8),
      long = list(n = 15, Tpoints = 16)),
    values = .power_values,
    targets = list(cint = "cint", spread = "popsd_cint", a = "DRIFT[1,1]",
      half = function(m) log(2) / -m$DRIFT[1, 1],
      broken = function(m) stop("deliberately")),
    rule = list(cint = function(x) x$lower > 0,
      spread = function(x) x$upper - x$lower < 1),
    fitArgs = list(fit = list(), failing = list(intoverpop = "nonsense")),
    reps = 2, seed = 5, cores = 1)
})

test_that("ctPower computes true values at the generating values", {
  skip_without_julia()
  p <- suppressWarnings(suppressMessages(.power_run()))
  truth <- p$settings$truth[p$settings$truth$analysis == "fit", ]
  expect_equal(truth$truth[truth$target == "cint"], 1, tolerance = 1e-10)
  expect_equal(truth$truth[truth$target == "spread"], 0.5, tolerance = 1e-10)
  expect_equal(truth$truth[truth$target == "a"], -0.5, tolerance = 1e-10)
  expect_equal(truth$truth[truth$target == "half"], log(2) / 0.5, tolerance = 1e-10)
  expect_true(is.na(truth$truth[truth$target == "broken"]))
  expect_true(all(truth$source == "computed"))
})

test_that("ctPower keeps every attempt, and a failed target or fit leaves the rest", {
  skip_without_julia()
  p <- suppressWarnings(suppressMessages(.power_run()))
  expect_s3_class(p, "ctPower")
  expect_equal(nrow(p$fits), 2L * 2L * 2L)
  expect_true(all(p$fits$status[p$fits$analysis == "fit"] == "fitted"))
  failing <- p$fits[p$fits$analysis == "failing", ]
  expect_true(all(failing$status == "fit failed"))
  expect_true(all(nzchar(failing$error)))

  e <- p$estimates
  expect_equal(nrow(e), 2L * 2L * 2L * 5L)
  ok <- e$analysis == "fit" & e$target != "broken"
  expect_true(all(is.finite(e$estimate[ok])))
  expect_true(all(grepl("deliberately",
    e$note[e$target == "broken" & e$analysis == "fit"])))
  expect_true(all(is.na(e$estimate[e$analysis == "failing"])))
  expect_true(all(e$note[e$analysis == "failing"] == "fit failed"))
  # A rule's result is TRUE, FALSE or NA, and only where the target has a rule.
  expect_true(all(is.na(e$success[!e$target %in% c("cint", "spread")])))
  judged <- e$target == "cint" & ok & is.finite(e$lower)
  expect_identical(e$success[judged], e$lower[judged] > 0)

  s <- summary(p)
  expect_equal(nrow(s), 2L * 2L * 5L)
  failed <- s[s$analysis == "failing" & s$target == "cint", ]
  expect_equal(failed$attempted, c(2L, 2L))
  expect_equal(failed$estimated, c(0L, 0L))
  expect_equal(failed$yield, c(0, 0))
  expect_true(all(is.na(failed$rate)))
  expect_output(print(p), "datasets per design")
})

test_that("a ctPower dataset and fit are replayed from their recorded seeds", {
  skip_without_julia()
  p <- suppressWarnings(suppressMessages(.power_run()))
  row <- p$fits[p$fits$design == "long" & p$fits$analysis == "fit" &
      p$fits$replicate == 2L, ]
  ctsem:::.ctPowerSetSeed(row$data_seed)
  data <- suppressMessages(as.data.frame(ctGenerate(image_model(),
    values = .power_values, n = 15, Tpoints = 16, backend = "julia")))
  ctsem:::.ctPowerSetSeed(row$fit_seed)
  fit <- suppressWarnings(suppressMessages(ctFit(data, image_model(), cores = 1)))
  s <- summary(fit)
  e <- p$estimates[p$estimates$design == "long" & p$estimates$analysis == "fit" &
      p$estimates$replicate == 2L, ]
  expect_equal(e$estimate[e$target == "cint"], s$popmeans["cint", "50%"],
    tolerance = 1e-8)
  expect_equal(e$upper[e$target == "spread"], s$popsd["cint", "97.5%"],
    tolerance = 1e-8)
})

test_that("ctPower leaves the caller's random stream as it was", {
  skip_without_julia()
  set.seed(99)
  expected <- runif(1)
  set.seed(99)
  suppressWarnings(suppressMessages(ctPower(image_model(),
    designs = list(one = list(n = 10, Tpoints = 6)), values = .power_values,
    targets = c(cint = "cint"), reps = 1, seed = 3, cores = 1)))
  expect_identical(runif(1), expected)
})

test_that("ctPower's default targets are every population row, and a misspelt one is refused", {
  skip_without_julia()
  p <- suppressWarnings(suppressMessages(ctPower(image_model(),
    designs = list(one = list(n = 10, Tpoints = 6)), values = .power_values,
    rule = function(x) x$lower > 0, reps = 1, seed = 4, cores = 1)))
  targets <- unique(p$estimates$target)
  expect_true(all(c("cint", "drift_eta1", "mvar", "popsd_cint") %in% targets))
  # One rule for every target.
  expect_true(all(!is.na(p$summary$evaluated)))
  expect_error(suppressMessages(ctPower(image_model(),
    designs = list(one = list(n = 10, Tpoints = 6)), values = .power_values,
    targets = c(x = "cnit"), reps = 1, cores = 1)), "not a row of summary")
})

# ---------------------------------------------------------------------------
# ctPower(fit): the fit's estimates as generating values, its data as the
# design.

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

test_that("ctPower(fit) generates at the fit's estimates with its data's design", {
  skip_without_julia()

  dat <- .coverage_julia_data()
  model <- .coverage_julia_model()
  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1)))

  res <- suppressWarnings(suppressMessages(ctPower(fit, reps = 2,
    fitArgs = list(hess = list(verbose = 0)), cores = 1)))

  expect_s3_class(res, "ctPower")
  s <- summary(res)
  expect_setequal(s$target, c("drift", "diff", "mvar", "mmean", "t0v"))
  expect_true(all(s$attempted == 2))
  expect_true(all(c("truth", "bias", "coverage", "coverage_se") %in% names(s)))
  # The generating values are the fit's estimates, and the truth of each
  # target is its value there.
  pm <- summary(fit, parmatrices = FALSE)$popmeans
  est <- stats::setNames(pm[["50%"]], rownames(pm))
  expect_equal(res$settings$values$popmeans[names(est)], est, tolerance = 1e-3)
  expect_equal(s$truth[match(names(est), s$target)], unname(est), tolerance = 1e-3)
})
