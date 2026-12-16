# A default start the engine refuses (`.ctStartFallback()`, R/ctDataStart.R).
# Where a fit was given no inits it starts from a changed start the engine
# takes; inits are used as given.

# A cubic drift whose coefficient is free in sign, on data with an sd of about
# 4. The default start leaves the coefficient positive half the time, and the
# moments are then infinite.
.startfallback_data <- function(n = 12, nt = 12) {
  set.seed(4)
  do.call(rbind, lapply(seq_len(n), function(i) {
    gap <- stats::runif(nt, 0.5, 2)
    x <- numeric(nt)
    state <- stats::rnorm(1)
    for (j in seq_len(nt)) {
      for (k in 1:50) state <- state + (0.6 * state - 0.6 * state^3) * gap[j] / 50 +
        0.5 * sqrt(gap[j] / 50) * stats::rnorm(1)
      x[j] <- state
    }
    y <- function() 3 * (x + stats::rnorm(1, 0, 0.8) + stats::rnorm(nt, 0, 0.3))
    data.frame(id = i, time = 4 * cumsum(gap), Y1 = y(), Y2 = y())
  }))
}
.startfallback_model <- function() suppressMessages(ctModel(type = "ct",
  manifestNames = c("Y1", "Y2"), latentNames = "eta1", LAMBDA = matrix(1, 2, 1),
  DRIFT = matrix("b1 + b3 * eta1^2"), PARS = matrix(c("b1", "b3")),
  CINT = matrix(0), T0MEANS = matrix(0), silent = TRUE))

test_that("the changed start moves the sds, the loadings and the state dependent terms", {
  index <- list(sds = 2:3, loadings = 5L, states = 1L)
  start <- c(0.01, 0, 0.4, 0.3, 1)
  sd <- function(x) log1p(exp(2 * x - 1))
  out <- ctsem:::.ctStartChanged(start, index, 1e-6, 1 / 16)
  expect_equal(sd(out[2:3]), sd(start[2:3]) / 16, tolerance = 1e-6)
  expect_equal(out[c(1, 4, 5)], c(1e-8, 0.3, 1 / 16))
  # With the sds at their default only the state dependent terms move.
  expect_equal(ctsem:::.ctStartChanged(start, index, -1), c(-0.01, start[-1]))
})

test_that("the first changed start the engine takes is used", {
  start <- c(0.01, 0, 1)
  table <- data.frame(matrix = "DRIFT", row = 1L, col = 1L,
    predicttransform = "PARS[1,1]*state[1]^2", updatetransform = NA, tdtransform = NA)
  run <- function(index, takes, ...) {
    seen <- list()
    said <- character()
    value <- with_mocked_bindings(withCallingHandlers(
      ctsem:::.ctStartFallback(list(parameter_table = table), start, "adjoint", 1L, ...),
      message = function(m) {
        said <<- c(said, conditionMessage(m))
        invokeRestart("muffleMessage")
      }),
      .ctStartFallbackIndex = function(spec) index,
      .ctStartUsable = function(model_spec, start, ...) {
        seen[[length(seen) + 1L]] <<- start
        length(seen) %in% takes
      })
    list(value = value, seen = seen, said = said)
  }
  both <- list(sds = 2L, loadings = 3L, states = 1L)
  # The refused start is asked about first: one the engine takes was not what
  # stopped the fit.
  expect_null(run(both, 1L)$value)
  # The state dependent terms with their signs reversed, then near zero, then
  # the sds down with them.
  signs <- run(both, 2L)
  expect_equal(signs$value, c(-0.01, 0, 1))
  expect_match(signs$said, "signs of state dependent terms reversed")
  zero <- run(both, 3L)
  expect_equal(zero$value, c(1e-8, 0, 1))
  expect_match(zero$said, "state dependent terms near zero")
  expect_no_match(zero$said, "random effect")
  sds <- run(both, 5L)
  expect_equal(sds$value[c(1, 3)], c(1e-8, 1 / 16))
  expect_match(sds$said, "random effect sds at 0.062")
  # The signs the prior warm-up ended with are kept.
  expect_equal(run(both, 2L, warmed = TRUE)$value, c(1e-8, 0, 1))
  # Without state dependent terms, the sds alone.
  linear <- run(modifyList(both, list(states = integer(0))), 2L)
  expect_equal(linear$value[c(1, 3)], c(0.01, 1 / 4))
  expect_no_match(linear$said, "state dependent")
  # A check that could not run says nothing about the start.
  with_mocked_bindings(.ctStartUsable = function(...) NA,
    expect_null(ctsem:::.ctStartFallback(list(), start, "adjoint", 1L)))
  # Nothing to reduce, or nothing that helps: the error names the cells that
  # read a state.
  expect_error(run(list(sds = integer(0), loadings = integer(0),
    states = integer(0)), 99L), "default starting values")
  expect_error(run(both, 99L), "cells that read a state \\(DRIFT\\[1,1\\]\\)")
})

test_that("the positions changed are the population sds and the state dependent cells", {
  skip_without_julia()
  d <- .startfallback_data()
  m <- .startfallback_model()
  for (route in c("laplace", "augmented")) {
    spec <- suppressWarnings(suppressMessages(ctFit(d, m, backend = "julia",
      fit = FALSE, intoverpop = route)))
    index <- ctsem:::.ctStartFallbackIndex(spec)
    names <- ctsem:::.ctBackendRawParameterNames(
      structure(list(model_spec = spec), class = "ctJuliaFit"),
      ctsem:::.ctBackendNpar(spec))
    expect_setequal(names[index$states], c("b1", "b3"))
    expect_setequal(names[index$sds], c("popsd_mm_Y1", "popsd_mm_Y2"))
    expect_length(index$loadings, 0L)
  }
  reduced <- suppressWarnings(suppressMessages(ctFit(d, m, backend = "julia",
    fit = FALSE, intoverpop = "laplace", poprank = 1)))
  index <- ctsem:::.ctStartFallbackIndex(reduced)
  expect_identical(index$loadings, as.integer(reduced$laplace$levels[[1]]$load_index))
  expect_gt(length(index$loadings), 0L)
  linear <- suppressMessages(ctFit(d, suppressMessages(ctModel(type = "ct",
    manifestNames = c("Y1", "Y2"), latentNames = "eta1", LAMBDA = matrix(1, 2, 1),
    silent = TRUE)), backend = "julia", fit = FALSE))
  expect_length(ctsem:::.ctStartFallbackIndex(linear)$states, 0L)
})

test_that("a fit from a refused default start reaches the optimum, and inits are kept", {
  skip_without_julia()
  d <- .startfallback_data()
  m <- .startfallback_model()
  spec <- suppressWarnings(suppressMessages(ctFit(d, m, backend = "julia", fit = FALSE)))
  # A growing cubic at a value the random start gives, with the variances read
  # off the data: refused.
  table <- spec$parameter_table
  b3 <- table$parnumber[table$param %in% "b3"]
  start <- rep(0.01, ctsem:::.ctBackendNpar(spec))
  start[b3] <- 0.02
  derived <- ctsem:::.ctDataStart(d, m, spec, length(start))
  refused <- ifelse(is.finite(derived), derived, start)
  expect_false(ctsem:::.ctStartUsable(spec, refused, "adjoint", 1L))
  # `default` stands in for the fit's own default start.
  fit <- function(default = start, inits = NULL, ...) {
    said <- character()
    value <- with_mocked_bindings(withCallingHandlers(
      ctFit(d, m, backend = "julia", cores = 2, inits = inits,
        optimcontrol = list(checks = FALSE, estonly = TRUE), ...),
      message = function(e) {
        said <<- c(said, conditionMessage(e))
        invokeRestart("muffleMessage")
      }, warning = function(w) invokeRestart("muffleWarning")),
      .ctJuliaInitialValues = function(npar, inits = NULL, ...)
        if (is.null(inits)) default else inits)
    list(fit = value, said = said)
  }
  from <- fit()
  expect_true(any(grepl("state dependent terms", from$said)))
  expect_true(isTRUE(from$fit$optim$converged))
  # The same maximum from a default start inside the stable region.
  good <- fit(replace(start, b3, -0.01))
  expect_false(any(grepl("state dependent", good$said)))
  expect_equal(from$fit$estimate$loglik, good$fit$estimate$loglik, tolerance = 1e-3)
  # The refused point given as inits is not moved.
  expect_error(fit(inits = refused), "cannot be evaluated at the point")
  # With priors there is no warm-up, and the mesh is chosen at the changed start.
  prior <- fit(priors = TRUE)
  expect_true(any(grepl("state dependent terms", prior$said)))
  expect_true(isTRUE(prior$fit$optim$converged))
})

test_that("a fit whose start is taken never asks for another", {
  skip_without_julia()
  d <- .startfallback_data()
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = "eta1", LAMBDA = matrix(1, 2, 1), CINT = matrix(0), silent = TRUE))
  f <- with_mocked_bindings(suppressWarnings(suppressMessages(ctFit(d, m,
    backend = "julia", cores = 2, optimcontrol = list(checks = FALSE, estonly = TRUE)))),
    .ctStartFallback = function(...) stop("asked for a fallback"))
  expect_true(is.finite(f$estimate$loglik))
})

test_that("a model no start can serve says what to look at", {
  skip_without_julia()
  d <- .startfallback_data()
  d$time <- d$time * 100
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = "eta1", LAMBDA = matrix(1, 2, 1), DRIFT = matrix(2),
    CINT = matrix(0), silent = TRUE))
  expect_error(suppressWarnings(suppressMessages(ctFit(d, m, backend = "julia",
    cores = 1))), "grow without bound.*DRIFT")
})
