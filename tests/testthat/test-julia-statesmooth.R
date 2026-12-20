# Smooth functions of states, s() in a cell's expression (R/ctStateSmooth.R).
#
# The basis and the written-out cells are checked first, fitting nothing: the
# penalty is the integrated squared second derivative with a line as its null
# space, and the expression a cell is written as is the basis's columns. Then
# one fit of a cubic drift written as a linear drift beside s(eta1), against a
# fit of the line alone, and its report.

.statesmooth_model <- function(cint = "s(eta1, k = 8)") {
  pars <- if (grepl("cint", cint)) "cint"
  suppressMessages(ctModel(type = "ct", manifestNames = "Y1", latentNames = "eta1",
    LAMBDA = matrix(1), DRIFT = matrix("a"), CINT = matrix(cint), PARS = pars,
    MANIFESTMEANS = matrix("mm||FALSE"), T0MEANS = matrix("t0m||FALSE"),
    silent = TRUE))
}

test_that("s() terms are read from cells, with their argument and basis size", {
  m <- .statesmooth_model("cint + s(eta1, k = 6) - 0.5 * s(eta1^2)")
  terms <- ctsem:::.ctStateSmoothTerms(m)
  expect_equal(vapply(terms, `[[`, "", "x"), c("eta1", "eta1^2"))
  expect_equal(vapply(terms, `[[`, 0L, "k"), c(6L, 10L))
  expect_equal(terms[[1]]$cell, "CINT[1,1]")
  # A name ending in s is no term.
  expect_false(ctsem:::.ctStateSmoothHas(.statesmooth_model("tens")))
  expect_error(ctsem:::.ctStateSmoothTerms(.statesmooth_model("s(eta1, k = 3)")),
    "at least 4")
  expect_error(ctsem:::.ctStateSmoothArgs(quote(s(k = 5)), "CINT[1,1]"),
    "variable to smooth")
})

test_that("the basis has no line and an identity penalty", {
  set.seed(5)
  basis <- ctsem:::.ctStateSmoothBuild(rnorm(500), 8, "x")
  fine <- seq(basis$range[1], basis$range[2], length.out = 20001)
  X <- ctsem:::.ctStateSmoothColumns(basis, fine)
  expect_equal(ncol(X), 8L)
  # Each column's least-squares line over the range is zero.
  expect_equal(unname(qr.coef(qr(cbind(1, fine)), X)), matrix(0, 2, 8),
    tolerance = 1e-3)
  # The integrated squared second derivative, by second differences: the
  # identity up to one scale.
  d2 <- diff(X, differences = 2) / (fine[2] - fine[1])^2
  S <- crossprod(d2) * (fine[2] - fine[1])
  expect_equal(unname(S / S[1, 1]), diag(8), tolerance = 1e-3)
  # Beyond the range the bumps vanish and the curve goes on along its line.
  far <- ctsem:::.ctStateSmoothColumns(basis, basis$range[2] + c(20, 21, 22))
  expect_equal(unname(far[2, ] - far[1, ]), unname(far[3, ] - far[2, ]),
    tolerance = 1e-8)
  expect_error(ctsem:::.ctStateSmoothBuild(rep(1:3, 10), 5, "x"), "distinct")
})

test_that("a kept basis is written into its cell and refitted without a pilot", {
  set.seed(6)
  m <- .statesmooth_model("cint + s(eta1, k = 6)")
  expect_error(ctsem:::.ctStateSmoothExpand(m), "no basis yet")
  terms <- ctsem:::.ctStateSmoothTerms(m)
  terms[[1]]$basis <- ctsem:::.ctStateSmoothBuild(rnorm(300), 6, "x")
  m$statesmooths <- terms
  # A model that has its basis is not placed again.
  placed <- ctsem:::.ctStateSmoothPlace(m, data.frame())
  expect_null(attr(placed, "pilot"))
  expanded <- ctsem:::.ctStateSmoothExpand(m)
  coefs <- paste0("smooth1_", 1:6)
  expect_equal(expanded$statesmooths[[1]]$coefs, coefs)
  pars <- expanded$pars
  expect_true(all(coefs %in% pars$param[pars$matrix %in% "PARS"]))
  expect_false(any(pars$indvarying[pars$param %in% coefs]))
  # The cell's expression is the intercept plus the basis's columns.
  cell <- pars$param[pars$matrix %in% "CINT"]
  b <- runif(6, -1, 1)
  x <- c(-2, -0.3, 0.4, 1.7)
  values <- vapply(x, function(v) eval(str2lang(cell),
    c(list(eta1 = v, cint = 0.2), stats::setNames(as.list(b), coefs))), 0)
  expect_equal(values, 0.2 + as.numeric(
    ctsem:::.ctStateSmoothColumns(terms[[1]]$basis, x) %*% b), tolerance = 1e-6)
  expect_error(suppressMessages(ctFit(data.frame(id = 1, time = 0, Y1 = 0), m,
    backend = "stan", fit = FALSE)), "backend='julia'")
})

test_that("named terms share one curve and ds() is its slope", {
  set.seed(7)
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = c("eta1", "eta2"), LAMBDA = diag(2), DRIFT = c("a1", 0, 0, "a2"),
    CINT = c("s(eta1, k = 6, name = 'f')", "s(eta2, name = 'f')"),
    MANIFESTVAR = c("mv1 * exp(ds(eta1, name = 'f'))", 0, 0, "mv2"), PARS = "mv1",
    silent = TRUE))
  terms <- ctsem:::.ctStateSmoothTerms(m)
  expect_equal(vapply(terms, `[[`, 0L, "k"), c(6L, 6L, 6L))
  deriv <- vapply(terms, `[[`, logical(1), "deriv")
  expect_equal(vapply(terms, `[[`, "", "cell")[deriv], "MANIFESTVAR[1,1]")
  bad <- m
  bad$pars$param[bad$pars$matrix %in% "CINT" & bad$pars$row == 2] <-
    "s(eta2, k = 8, name = 'f')"
  expect_error(ctsem:::.ctStateSmoothTerms(bad), "different k")
  expect_error(ctsem:::.ctStateSmoothArgs(quote(ds(eta1)), "CINT[1,1]"), "named")
  basis <- ctsem:::.ctStateSmoothBuild(rnorm(400), 6, "x")
  for (i in seq_along(terms)) terms[[i]]$basis <- basis
  m$statesmooths <- terms
  expanded <- ctsem:::.ctStateSmoothExpand(m)
  coefs <- paste0("f_", 1:6)
  expect_equal(expanded$statesmooths[[1]]$coefs, coefs)
  pars <- expanded$pars
  expect_equal(sum(pars$matrix %in% "PARS" & pars$param %in% coefs), 6L)
  b <- stats::setNames(as.list(runif(6, -1, 1)), coefs)
  at <- function(cell, v) eval(str2lang(pars$param[pars$matrix %in% cell[1] &
    pars$row == cell[2] & pars$col == cell[3]]), c(list(eta1 = v, eta2 = v,
      mv1 = 1), b))
  # The two intercepts are one curve, and the variance reads its slope.
  expect_equal(at(c("CINT", 1, 1), 0.7), at(c("CINT", 2, 1), 0.7))
  h <- 1e-5
  slope <- (at(c("CINT", 1, 1), 0.7 + h) - at(c("CINT", 1, 1), 0.7 - h)) / (2 * h)
  expect_equal(log(at(c("MANIFESTVAR", 1, 1), 0.7)), slope, tolerance = 1e-6)
  penalty <- ctsem:::.ctStateSmoothPenalty(expanded, data.frame(matrix = "PARS",
    param = coefs, parnumber = 1:6))
  expect_equal(nrow(penalty), 1L)
  expect_equal(penalty$term, "s(eta1, eta2, name = 'f')")
})

test_that("a monotone curve rises or falls with any coefficients, as written out", {
  set.seed(8)
  v <- rnorm(500)
  basis <- ctsem:::.ctStateSmoothBuildMonotone(v, 7, "x")
  expect_equal(dim(basis$transform), c(7L, 5L))
  # The penalised directions leave out a constant and a line in the knots.
  knots <- ctsem:::.ctMonotoneKnots(basis)
  expect_equal(unname(crossprod(cbind(1, knots), basis$transform)),
    matrix(0, 2, 5), tolerance = 1e-6)
  term <- list(x = "eta1", basis = basis, monotone = TRUE)
  coefs <- c("f_scale", "f_trend", paste0("f_", 1:5))
  value <- ctsem:::.ctStateSmoothMonotoneCall(term, coefs)
  slope <- ctsem:::.ctStateSmoothMonotoneCall(term, coefs, slope = TRUE)
  env <- function(x, b) c(list(eta1 = x, log1p_exp = function(z) log1p(exp(z)),
    inv_logit = stats::plogis), stats::setNames(as.list(b), coefs))
  grid <- seq(-6, 6, length.out = 241)
  for (rep in 1:5) {
    b <- c(if (rep %% 2) 1.3 else -0.7, runif(1, -1, 1), rnorm(5, 0, 2))
    f <- vapply(grid, function(x) eval(value, env(x, b)), 0)
    g <- vapply(grid, function(x) eval(slope, env(x, b)), 0)
    expect_true(all(sign(b[1]) * g > 0))
    expect_true(all(sign(b[1]) * diff(f) > 0))
    # The slope is the value's derivative, and the curve is zero at its anchor.
    num <- (f[-1] - f[-length(f)]) / diff(grid)
    mid <- (g[-1] + g[-length(g)]) / 2
    expect_equal(num, mid, tolerance = 1e-3)
    expect_equal(eval(value, env(basis$anchor, b)), 0, tolerance = 1e-9)
  }
  # At trend 0 and no shape the curve is the line through the anchor.
  b <- c(2, 0, rep(0, 5))
  expect_equal(vapply(grid, function(x) eval(value, env(x, b)), 0),
    2 * (grid - basis$anchor), tolerance = 1e-10)
})

test_that("s() in RESPONSE is a monotone transform whose knots join RESPONSE", {
  set.seed(9)
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2", "Y3"),
    latentNames = "eta1", LAMBDA = matrix(c(1, "l2", "l3")), manifesttype = c(4, 4, 0),
    censormin = c(0, 1, -Inf), censormax = c(10, 10, Inf),
    RESPONSE = matrix(c(0.5, "s(k = 5, name = 'face')", 0, "s(name = 'face')",
      0, 1), 3, 2, byrow = TRUE), silent = TRUE))
  terms <- ctsem:::.ctStateSmoothTerms(m)
  expect_true(all(vapply(terms, `[[`, logical(1), "response")))
  expect_true(all(vapply(terms, `[[`, logical(1), "monotone")))
  expect_error(ctsem:::.ctStateSmoothArgs(quote(s(monotone = FALSE)), "RESPONSE[1,2]"),
    "must be monotone")
  expect_error(ctsem:::.ctStateSmoothArgs(quote(s(eta1)), "RESPONSE[1,2]"),
    "takes no variable")
  expect_error(ctsem:::.ctStateSmoothArgs(quote(s()), "RESPONSE[1,1]"),
    "power column")
  data <- data.frame(id = rep(1:20, each = 10), time = rep(0:9, 20),
    Y1 = pmax(rnorm(200, 2, 2), 0), Y2 = pmax(rnorm(200, 3, 2), 1), Y3 = rnorm(200))
  placed <- ctsem:::.ctStateSmoothPlace(m, data)
  # Placed from the recorded values on the transform's scale, with no fit.
  expect_null(attr(placed, "pilot"))
  basis <- placed$statesmooths[[1]]$basis
  u <- c(log1p(data$Y1), log1p(data$Y2 - 1))
  expect_equal(basis$range, as.numeric(stats::quantile(u, c(0.005, 0.995))) +
    c(-0.1, 0.1) * diff(stats::quantile(u, c(0.005, 0.995))))
  expect_equal(basis$anchor, 0)
  expanded <- ctsem:::.ctStateSmoothExpand(placed)
  pars <- expanded$pars
  r <- pars[pars$matrix %in% "RESPONSE", ]
  expect_equal(r$param[r$col == 2 & r$row %in% 1:2], c("face_trend", "face_trend"))
  expect_equal(max(r$col), 2L + 5L)
  # The third item keeps its defaults, 0 in the knot columns.
  expect_true(all(r$value[r$row == 3 & r$col > 2] == 0))
  expect_equal(pars$transform[pars$matrix %in% "PARS" & pars$param %in% "face_trend"],
    "1 + param")
  shape <- ctsem:::.ctStateSmoothResponse(expanded)
  expect_equal(shape$knots, c(5L, 5L, 0L))
  expect_equal(shape$start[1:2], rep(basis$start, 2))
  # The knot cells are the penalised coefficients' directions.
  b <- stats::setNames(as.list(rnorm(3)), paste0("face_", 1:3))
  knot <- vapply(1:5, function(j) eval(str2lang(r$param[r$row == 1 & r$col == 2 + j]), b), 0)
  expect_equal(knot, as.numeric(basis$transform %*% unlist(b)), tolerance = 1e-6)
})

# A cubic drift, f(x) = -0.5 x - x^3, observed with error at irregular
# intervals.
.statesmooth_data <- function() {
  set.seed(11)
  f <- function(x) -0.5 * x - x^3
  rows <- lapply(seq_len(60), function(i) {
    times <- cumsum(c(0, stats::rexp(19) + 0.05))
    x <- stats::rnorm(1, 0, 1.2)
    xs <- numeric(20)
    xs[1] <- x
    for (t in 2:20) {
      steps <- ceiling((times[t] - times[t - 1]) / 0.005)
      h <- (times[t] - times[t - 1]) / steps
      for (s in seq_len(steps)) x <- x + f(x) * h + 1.5 * sqrt(h) * stats::rnorm(1)
      xs[t] <- x
    }
    data.frame(id = i, time = times, Y1 = xs + 2 + stats::rnorm(20, 0, 0.3))
  })
  list(data = do.call(rbind, rows), f = f)
}

.statesmooth_fit <- function() fit_cached("statesmooth_fit", {
  suppressWarnings(suppressMessages(ctFit(.statesmooth_data()$data,
    .statesmooth_model(), backend = "julia", cores = 1)))
})

.statesmooth_linear <- function() fit_cached("statesmooth_linear", {
  suppressWarnings(suppressMessages(ctFit(.statesmooth_data()$data,
    .statesmooth_model("0"), backend = "julia", cores = 1)))
})

test_that("a cubic drift is fitted as a line and a smooth, and reported", {
  skip_without_julia()
  fit <- .statesmooth_fit()
  expect_true(fit$optim$converged)
  # The basis is kept on the fit's model, with its smoothing parameter.
  kept <- fit$modelbase$statesmooths
  expect_length(kept, 1L)
  expect_true(is.finite(kept[[1]]$lambda) && kept[[1]]$lambda > 0)
  s <- summary(fit)
  expect_equal(rownames(s$smooths), "s(eta1) in CINT[1,1]")
  expect_gt(s$smooths$edf, 1.5)
  expect_lt(s$smooths$edf, 7)
  # No test of an s() term: the summary's would read its tails.
  expect_true(is.na(s$smooths$p))
  # Its coefficients are no population means of their own.
  expect_false(any(grepl("^smooth1_", rownames(s$popmeans))))
  # Above the linear model by several nats (6.3 when written), for under
  # three degrees of freedom. The curve itself is no check against the cubic
  # at fixed states: the latent's level trades with the manifest mean, and
  # the penalty shrinks the curve where few states go.
  expect_gt(fit$estimate$loglik - .statesmooth_linear()$estimate$loglik, 3)
})

test_that("a monotone curve is the whole drift of a fit, from a start whose first pass overshoots", {
  skip_without_julia()
  data <- .statesmooth_data()$data
  data <- data[data$id <= 30, ]
  model <- suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta1", LAMBDA = matrix(1), DRIFT = matrix(0),
    CINT = "s(eta1, k = 8, monotone = TRUE)", MANIFESTMEANS = matrix("mm||FALSE"),
    T0MEANS = matrix("t0m||FALSE"), silent = TRUE))
  # From this start the step after the first pass gives explosive dynamics,
  # where the engine has no value to start from (`.ctTIsmoothStart()`).
  # The filter's levels are judged where the passes have settled, at the last on
  # the fit's curve: at the starting smoothing parameter of 10 it is nearly a
  # line, which needs no substeps.
  judged <- numeric()
  move <- ctsem:::.ctJuliaSubstepMove
  testthat::local_mocked_bindings(.ctJuliaSubstepMove = function(coarse, ...) {
    judged <<- c(judged, coarse$penalty$lambda)
    move(coarse, ...)
  }, .package = "ctsem")
  set.seed(4)
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    cores = 1)))
  expect_true(fit$optim$converged)
  expect_true(fit$model_spec$penalty$settled)
  expect_gte(length(judged), 1L)
  expect_false(any(judged == 10))
  expect_lt(judged[length(judged)], 10)
  # A refit goes on from the smoothing parameter the fit kept and lands where
  # the fit did: 0.13 standard errors away at most when written.
  set.seed(5)
  again <- suppressWarnings(suppressMessages(ctFitUpdate(fit, refit = TRUE,
    cores = 1)))
  expect_true(again$model_spec$penalty$settled)
  expect_lt(max(abs(again$estimate$raw - fit$estimate$raw) /
    sqrt(diag(fit$estimate$cov))), 0.5)
  linear <- suppressWarnings(suppressMessages(ctFit(data, .statesmooth_model("0"),
    backend = "julia", cores = 1, optimcontrol = list(estonly = TRUE))))
  expect_gt(fit$estimate$loglik, linear$estimate$loglik)
  s <- summary(fit)
  expect_equal(rownames(s$smooths), "s(eta1, monotone = TRUE) in CINT[1,1]")
  # The scale is negative, so the process returns to its mean.
  table <- fit$model_spec$parameter_table
  scale <- table$parnumber[table$matrix %in% "PARS" & table$param %in% "smooth1_scale"]
  expect_lt(fit$estimate$raw[scale], 0)
  # Prediction and generation evaluate the curve kept on the fit.
  expect_s3_class(suppressWarnings(suppressMessages(ctPredict(fit, subjects = 1))),
    "data.frame")
  expect_length(dim(suppressMessages(ctGenerateFromFit(fit, nsamples = 2,
    cores = 1))$generated$Y), 3L)
})

test_that("a shared curve and its slope are fitted together", {
  skip_without_julia()
  # eta1 follows the cubic and eta2 is driven by the cubic term's slope.
  set.seed(12)
  data <- do.call(rbind, lapply(1:25, function(i) {
    times <- cumsum(c(0, stats::rexp(14, 2) + 0.05))
    x <- stats::rnorm(2, 0, 0.8)
    y <- matrix(x, 15, 2, byrow = TRUE)
    for (t in 2:15) {
      steps <- ceiling((times[t] - times[t - 1]) / 0.01)
      h <- (times[t] - times[t - 1]) / steps
      for (s in seq_len(steps)) x <- x + c(-0.5 * x[1] - x[1]^3,
        -0.6 * x[2] - 3 * x[1]^2) * h + sqrt(h) * stats::rnorm(2)
      y[t, ] <- x
    }
    y <- y + stats::rnorm(30, 0, 0.2)
    data.frame(id = i, time = times, Y1 = y[, 1], Y2 = y[, 2])
  }))
  fit <- function(cint2) suppressWarnings(suppressMessages(ctFit(data, ctModel(
    type = "ct", manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), DRIFT = c("a1", 0, 0, "a2"),
    CINT = c("c1 + s(eta1, k = 5, name = 'f')", cint2), PARS = c("c1", "c2"),
    DIFFUSION = c("d1", 0, 0, "d2"), MANIFESTVAR = c("r1", 0, 0, "r2"),
    T0VAR = c("v1", 0, 0, "v2"), MANIFESTMEANS = matrix(0, 2, 1),
    T0MEANS = matrix(c("m1||FALSE", "m2||FALSE"), 2), silent = TRUE),
    backend = "julia", cores = 1, nlcontrol = list(maxtimestep = Inf),
    optimcontrol = list(estonly = TRUE))))
  with <- fit("c2 + ds(eta1, name = 'f')")
  without <- fit("c2")
  expect_length(unique(with$model_spec$penalty$term), 1L)
  # One set of coefficients either way, and the slope explains eta2.
  expect_length(with$estimate$raw, length(without$estimate$raw))
  expect_gt(with$estimate$loglik - without$estimate$loglik, 10)
})

test_that("a censored item's response transform is fitted with its shape", {
  skip_without_julia()
  # Integers 0 to 10 whose distance on the latent scale bends with the value.
  latent <- function(r) (r + 1.5 * sin(r / 2)) / 1.75
  grid <- seq(0, 30, 0.01)
  set.seed(13)
  data <- do.call(rbind, lapply(1:40, function(i) {
    eta <- as.numeric(stats::filter(stats::rnorm(15, 0, 1), 0.6, method = "recursive"))
    y <- vapply(c(2.5, 2), function(m) {
      l <- m + eta + stats::rnorm(15, 0, 0.4)
      pmin(round(ifelse(l <= 0, 0, stats::approx(latent(grid), grid, l, rule = 2)$y)), 10)
    }, numeric(15))
    data.frame(id = i, time = 0:14, Y1 = y[, 1], Y2 = y[, 2])
  }))
  fit <- function(power, ...) suppressWarnings(suppressMessages(ctFit(data, ctModel(
    type = "ct", manifestNames = c("Y1", "Y2"), latentNames = "eta1",
    LAMBDA = matrix(c("1", "l2"), 2), CINT = matrix(0), T0MEANS = matrix(0),
    MANIFESTMEANS = matrix(c("mm1||FALSE", "mm2||FALSE"), 2),
    MANIFESTVAR = c("r1", 0, 0, "r2"), manifesttype = c(4, 4), censormin = c(0, 0),
    censormax = c(10, 10), RESPONSE = matrix(c(0.5, 0.5, power, power), 2),
    silent = TRUE), backend = "julia", cores = 1, ...)))
  shaped <- fit("s(k = 5, name = 'face')")
  expect_true(shaped$optim$converged)
  expect_equal(rownames(summary(shaped)$smooths),
    "s(Y1, Y2, name = 'face') in RESPONSE[1,2], RESPONSE[2,2]")
  power <- fit("power", optimcontrol = list(estonly = TRUE))
  expect_gt(shaped$estimate$loglik - power$estimate$loglik, 5)
})
