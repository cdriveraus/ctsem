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
