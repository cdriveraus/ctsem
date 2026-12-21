# R/ctReportedIntervals.R: the medians and intervals every report takes from a
# fit's draws, and which quantities have no interval.

test_that("a computed quantity has no width where it moves along a flat direction", {
  at <- c(0.4, -0.3, 1.1)
  step <- 1e-3
  raw <- matrix(at, 6, 3, byrow = TRUE) + step * rbind(diag(3), -diag(3))
  values <- cbind(own = exp(raw[, 1]), product = exp(raw[, 1] + raw[, 2]),
    ratio = exp(raw[, 1] - raw[, 2]), other = raw[, 3]^2, fixed = 1,
    # What a covariance's zero cell does under rounding, along each coordinate.
    rounding = c(1, -1, 1, -1, 1, 1) * 1e-17, missing = NaN,
    # A parameter small beside the others is still one.
    small = 1e-6 * exp(raw[, 1]))
  # Coordinates one and two are identified by their sum alone.
  flat <- cbind(c(1, -1, 0) / sqrt(2))
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, flat),
    c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  # A coordinate's own transform has the coordinate's share.
  tilted <- cbind(c(sqrt(2e-3), 0, sqrt(1 - 2e-3)))
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, tilted, bar = 1.9e-3)[1], TRUE)
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, tilted, bar = 2.1e-3)[1], FALSE)
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, matrix(0, 3, 0)),
    rep(FALSE, 8))
  expect_false(ctsem:::.ctBackendNoWidthValues(NULL, flat))
})

test_that("the shared summary keeps a point value and drops a width", {
  set.seed(1)
  raw <- cbind(a = stats::rnorm(200), b = stats::rnorm(200))
  points <- list(centred = raw, directions = cbind(c(0, 1)), unidentified = "b")
  step <- 1e-3 * rbind(diag(2), -diag(2))
  values <- list(draws = raw, estimate = rbind(c(0, 0)), displaced = step)
  out <- ctsem:::.ctReportSummary(values, points)
  expect_identical(rownames(out), c("a", "b"))
  expect_equal(out$mean, unname(colMeans(raw)))
  # Each is one coordinate, so its median is the estimate's value.
  expect_equal(out[["50%"]], c(0, 0))
  expect_true(all(is.na(out["b", c("sd", "2.5%", "97.5%")])))
  expect_equal(out["a", "sd"], stats::sd(raw[, 1]))
  expect_equal(unlist(out["a", c("2.5%", "97.5%")], use.names = FALSE),
    unname(stats::quantile(raw[, 1], c(.025, .975))))
  # An array's elements are in column-major order, whatever its shape.
  square <- array(raw, c(100, 2, 2))
  expect_equal(ctsem:::.ctReportSummary(list(draws = square))$mean,
    as.numeric(apply(square, 2:3, mean)))

  # A table whose rows are parameters also goes by the coordinates' names,
  # where the transform is too flat at the estimate to show a gradient.
  values$displaced <- NULL
  table <- ctsem:::.ctBackendSampleSummary(values, points, z = TRUE,
    coordinates = c("a", "b"))
  expect_equal(is.na(table$z), c(FALSE, TRUE))
  expect_equal(is.na(table$sd), c(FALSE, TRUE))
  expect_equal(table$mean, out$mean)
})

# Scaling the first process by c, with its loading divided by c, leaves the
# likelihood as it is. So exactly the quantities that change under that have no
# interval, in every report, and the others keep theirs.
test_that("no report gives an interval for what the data do not identify", {
  skip_without_julia()
  set.seed(1)
  # Persons differ in mm1 (natural sd 0.8), as the fitted model has it: without
  # that its population sd goes to zero, where the between person share of Y1 has
  # no interval either.
  generating <- suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
    DRIFT = matrix(c(-.6, .3, .4, -.9), 2, 2), DIFFUSION = matrix(c(.8, .3, 0, .7), 2, 2),
    MANIFESTVAR = diag(.3, 2), CINT = matrix(0, 2, 1), T0VAR = diag(1, 2),
    MANIFESTMEANS = matrix(c("mm1||TRUE|.08", 0)), T0MEANS = matrix(0, 2, 1)))
  data <- as.data.frame(suppressWarnings(suppressMessages(ctGenerate(generating,
    n = 60, Tpoints = 12, burnin = 5))))
  data$TI1 <- stats::rnorm(60)[data$id]
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 2,
    n.manifest = 2, TIpredNames = "TI1", LAMBDA = matrix(c("lambda", 0, 0, 1), 2, 2),
    DRIFT = matrix(c("auto1", "cross21", "cross12", "auto2"), 2, 2),
    MANIFESTMEANS = matrix(c("mm1||TRUE", "mm2||FALSE")), CINT = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1))))
  model$pars$TI1_effect <- model$pars$param %in% c("auto1", "cross12")
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    optimcontrol = list(finishsamples = 100))))
  named <- fit$uncertainty$intervalcheck$unidentified
  expect_true(all(c("lambda", "cross12", "cross21", "diff_eta1") %in% named))
  expect_false(any(c("auto1", "auto2", "mm1", "mm2") %in% named))

  # The power of c each cell is multiplied by.
  power <- function(matrix, row, col) {
    one <- function(i) as.numeric(i == 1)
    ifelse(matrix == "LAMBDA", -one(col),
      ifelse(matrix %in% c("DRIFT", "dtDRIFT"), one(row) - one(col),
        ifelse(matrix %in% c("DIFFUSIONcov", "T0cov", "asymDIFFUSIONcov"),
          one(row) + one(col), 0)))
  }
  said <- "parameters the data do not identify"

  out <- summary(fit)
  cells <- out$parmatrices
  moves <- power(cells$matrix, cells$row, cells$col) != 0 & cells$Mean != 0
  expect_equal(is.na(cells$sd), moves)
  expect_equal(is.na(cells[["2.5%"]]), moves)
  # The point values stay.
  expect_true(all(is.finite(cells$Mean)) && all(is.finite(cells[["50%"]])))
  expect_setequal(intersect(rownames(out$popmeans)[is.na(out$popmeans$sd)],
    model$pars$param), intersect(named, model$pars$param))
  expect_equal(is.na(out$tipreds$sd), grepl("cross12", rownames(out$tipreds)))
  expect_match(out$parmatNote, said)

  # ctSummaryMatrices() at one quantile, and its median as before.
  expect_message(lower <- ctSummaryMatrices(fit,
    calcfuncargs = list(probs = .025)), said)
  expect_silent(suppressMessages(middle <- ctSummaryMatrices(fit)))
  at <- function(matrices, rows) vapply(rows, function(i)
    matrices[[cells$matrix[i]]][cells$row[i], cells$col[i]], numeric(1L))
  rows <- which(cells$matrix %in% names(lower))
  expect_equal(at(lower, rows), cells[["2.5%"]][rows])
  expect_equal(at(middle, rows), cells[["50%"]][rows])

  # A quantity of the user's own, the identified product among them.
  own <- summary(ctCalcPerDraw(fit, function(m) c(cross = m$DRIFT[1, 2],
    variance = m$LAMBDA[1, 1]^2 * m$DIFFUSIONcov[1, 1])))
  expect_equal(is.na(own$sd), c(TRUE, FALSE))
  # A cross effect in sds of the processes is identified, and on their own
  # scale it is not.
  edges <- function(standardise) suppressMessages(ctNetwork(fit, plot = FALSE,
    networks = "temporal", standardise = standardise))$edges
  expect_true(all(is.finite(unlist(edges(TRUE)[c("lower", "upper")]))))
  expect_equal(is.na(edges(FALSE)$lower), !edges(FALSE)$self)

  # The regressions over an interval, for the population and for a person.
  for (subjects in list("popmean", 1)) {
    curves <- suppressMessages(ctDiscretePars(fit, subjects = subjects,
      times = c(0, 1, 2), plot = FALSE))
    table <- summary(curves)
    crossing <- table$row != table$col
    expect_equal(is.na(table$sd[table$quantity == "area"]),
      crossing[table$quantity == "area"])
    drawn <- ctDiscreteParsPlot(curves, ggcode = TRUE)
    expect_equal(is.na(drawn$dt$ymin), drawn$dt$row != drawn$dt$col &
      drawn$dt$Time > 0)
    expect_true(all(is.finite(drawn$dt$value)))
    expect_match(drawn$ggcode, said)
  }

  # The matrices at covariate values.
  expect_message(effects <- ctTIpredEffects(fit, whichTIpreds = 1, nsubjects = 2,
    includeMeanUncertainty = TRUE, whichpars = c("DRIFT", "LAMBDA"),
    plot = FALSE), said)
  # Covariate value x cell x quantile.
  values <- effects$y
  parts <- regmatches(dimnames(values)$param,
    regexec("(.*)\\[(\\d),(\\d)\\]", dimnames(values)$param))
  moves <- vapply(parts, function(p)
    power(p[2], as.numeric(p[3]), as.numeric(p[4])) != 0, logical(1L)) &
    values[1, , 2] != 0
  expect_equal(unname(is.na(values[1, , 1])), unname(moves))
  expect_true(all(is.finite(values[, , 2])))

  # Shares of variance: the first process's own scale, and nothing observed.
  parts <- attr(suppressMessages(ctVarianceDecomposition(fit, nsamples = 50)),
    "intervals")
  without <- is.na(parts[["2.5%"]]) & is.finite(parts[["50%"]])
  expect_true(any(without))
  expect_setequal(unique(parts$variable[without]), "eta1")

  # A fit that stops just below the maximum has curvature along the scale's
  # curve that the data do not, and names the same parameters.
  stopped <- fit
  at <- match("lambda", names(fit$estimate$se))
  stopped$estimate$raw[at] <- stopped$estimate$raw[at] - 5e-4
  stopped$uncertainty <- NULL
  again <- function() suppressWarnings(suppressMessages(
    ctFitUncertainty(stopped, "hessian")))
  measured <- again()
  expect_setequal(measured$uncertainty$intervalcheck$unidentified, named)
  expect_setequal(measured$identifiability$parameters, named)
  apart <- setdiff(names(fit$estimate$se), named)
  expect_equal(measured$estimate$se[apart], fit$estimate$se[apart], tolerance = .02)
  # The fit keeps its own curvature, at its own estimate, which names nothing.
  kept <- eigen(-measured$uncertainty$hessian, symmetric = TRUE)$values
  expect_gt(min(kept) / max(kept), 1e-7)
  expect_equal(measured$uncertainty$evaluated_at, as.numeric(stopped$estimate$raw))

  # The stored fit reports the same with no engine.
  local_mocked_bindings(.ctJuliaCall = function(...) stop("engine called"),
    .ctJuliaModule = function(...) stop("engine called"), .package = "ctsem")
  expect_equal(summary(fit)$parmatrices, cells)
})

# Two routes that need a state dependent model, and the names of a nested
# fit's population coordinates. The directions are set by hand, so neither
# needs an optimisation.
test_that("state dependent cells and simulated responses follow the same rule", {
  skip_without_julia()
  set.seed(1)
  data <- data.frame(id = rep(1:4, each = 4), time = rep(0:3, 4),
    Y1 = stats::rnorm(16), Y2 = stats::rnorm(16))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 2,
    LAMBDA = diag(2), MANIFESTMEANS = matrix(0, 2, 1), T0MEANS = matrix(0, 2, 1),
    PARS = matrix(c("base", "slope")), CINT = matrix(0, 2, 1),
    DRIFT = matrix(c("-1 - log1p_exp(PARS[1,1]) - .1 * eta1^2", 0,
      "slope * eta1", "auto2"), 2, 2))))
  model$pars$indvarying <- FALSE
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE))
  p <- ctsem:::.ctBackendNpar(spec)
  names <- ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), p)
  fit <- structure(list(model_spec = spec, model = model, backend = "julia",
    estimate = list(raw = rep(.1, p), loglik = NA_real_,
      rawposterior = matrix(.1 + stats::rnorm(20 * p, 0, .05), 20, p)),
    uncertainty = list(settings = list(draws = "normal"),
      intervalcheck = list(unidentified = "slope",
        directions = cbind(as.numeric(names == "slope"))))),
    class = c("ctJuliaFit", "ctFit"))

  values <- suppressMessages(ctStateDependencePlot(fit, extent = c(-1, 1.2),
    gridsize = 3, state = c(0, 0), plot = FALSE))
  expect_true(all(c("DRIFT[1,1]", "DRIFT[1,2]") %in% values$cell))
  drift <- values[values$matrix == "DRIFT", ]
  expect_equal(is.na(drift$lower), drift$cell == "DRIFT[1,2]")
  expect_true(all(is.finite(drift$middle)))
  figure <- suppressMessages(ctStateDependencePlot(fit, extent = c(-1, 1.2),
    gridsize = 3, state = c(0, 0)))
  expect_match(gsub("\n", " ", figure$labels$caption),
    "parameters the data do not identify")

  curves <- summary(suppressMessages(ctDiscretePars(fit, times = c(0, .5, 1),
    method = "simulate", state = c(1, 1), plot = FALSE)))
  area <- curves[curves$quantity == "area", ]
  # From a state where both are 1, the first process's own response reads the
  # slope as well.
  expect_equal(is.na(area$sd), area$row == "eta1")
})

test_that("a nested fit's unidentified sds and correlations are matched by level", {
  skip_without_julia()
  set.seed(4)
  data <- data.frame(id = rep(1:8, each = 4), study = rep(1:2, each = 16),
    time = rep(0:3, 8), Y1 = stats::rnorm(32), Y2 = stats::rnorm(32))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 2,
    LAMBDA = diag(2), id = c("id", "study"), CINT = matrix(0, 2, 1),
    MANIFESTMEANS = matrix(c("m1||TRUE", "m2||TRUE")), T0MEANS = matrix(0, 2, 1))))
  spec <- suppressMessages(ctFit(data, model, backend = "julia",
    intoverpop = "laplace", fit = FALSE))
  p <- ctsem:::.ctBackendNpar(spec)
  named <- c("popsd_m1.study", "rawcor_m2__m1.id")
  expect_true(all(named %in%
    ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), p)))
  fit <- structure(list(model_spec = spec, model = model, backend = "julia",
    estimate = list(raw = rep(.1, p), loglik = NA_real_,
      rawposterior = matrix(.1 + stats::rnorm(20 * p, 0, .05), 20, p)),
    uncertainty = list(settings = list(draws = "normal"),
      intervalcheck = list(unidentified = named))),
    class = c("ctJuliaFit", "ctFit"))
  out <- suppressMessages(summary(fit, parmatrices = FALSE, residualcov = FALSE))
  without <- function(table) rownames(table)[is.na(table$sd)]
  expect_identical(without(out$popsd.study), "m1")
  expect_length(without(out$popsd.id), 0L)
  expect_identical(without(out$rawpopcorr.id), "m2__m1")
  expect_length(without(out$rawpopcorr.study), 0L)
})
