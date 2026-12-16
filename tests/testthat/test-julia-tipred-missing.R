# Sampling missing time-invariant (TI) predictor values, julia backend.
#
# SPEC-tipred-sampling.md (review/, not shipped with the package) is the
# design document and carries Charles's 2026-09-03 decisions, which this file
# verifies directly. The engine-side correctness argument -- the closed-form
# check at two draw counts, the gradient against an analytic derivative and
# against FiniteDiff, the adjoint guard -- lives in
# inst/julia/ContinuousTimeSEM/test/test_ti_missing_predictor.jl; this file is
# the R side: that `.ctJuliaPrepare()` builds the right spec, that the
# fallback rule and its warning fire correctly, that `optimcontrol$tipredMissing`
# chooses between imputing and sampling on every route, that `ctFit()`
# actually samples end to end, and one targeted comparison against Stan's
# independent implementation on the smallest model that exercises the path.

# Gauss-Hermite nodes and weights for a standard normal (Golub-Welsch).
statmod_free_gh <- function(n) {
  J <- matrix(0, n, n)
  J[cbind(1:(n - 1), 2:n)] <- J[cbind(2:n, 1:(n - 1))] <- sqrt(1:(n - 1))
  e <- eigen(J, symmetric = TRUE)
  list(nodes = e$values, weights = e$vectors[1, ]^2)
}

.tipred_missing_model <- function() {
  model <- suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix(.2, 1, 1), MANIFESTVAR = matrix(.1, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix("t0m", 1, 1), n.TIpred = 1, TIpredNames = "group",
    tipredDefault = FALSE
  ))
  model$pars$group_effect[model$pars$param == "t0m"] <- TRUE
  model
}

test_that("a sampled fit places with a missing TI predictor imputed, then samples it", {
  model <- .tipred_missing_model()
  dat <- data.frame(id = rep(1:3, each = 3), time = rep(0:2, 3), Y1 = 0,
    group = rep(c(-1, 2, NA), each = 3))

  prepped <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, fit = FALSE, intoverpop = "augmented")))
  expect_s3_class(prepped, "ctJuliaModel")
  # The placement optimises with the value at its imputed mean. A single
  # predictor and the data left out leave nothing to condition on: the
  # marginal, mean and SD of the two complete cases.
  expect_null(prepped$ti_missing)
  expect_equal(nrow(prepped$ti_imputed), 1L)
  expect_equal(prepped$ti_imputed$subject, 3L)
  expect_equal(prepped$ti_imputed$predictor, 1L)
  expect_equal(prepped$ti_imputed$mu, mean(c(-1, 2)), tolerance = 1e-8)
  expect_equal(prepped$ti_imputed$sigma, sd(c(-1, 2)), tolerance = 1e-8)
  expect_equal(unname(prepped$tipred_data[3, 1]), mean(c(-1, 2)))

  # The sample makes it a parameter, its raw index past every other block:
  # the model parameters (t0m is indvarying, so the augmented route also
  # carries its population SD), then the one TI-effect coefficient, then this.
  sampled <- ctsem:::.ctJuliaTIMissingSampled(prepped)
  expect_null(sampled$ti_imputed)
  expect_equal(sampled$ti_missing$parameter, max(prepped$ti_effects$coefficient) + 1L)
  expect_equal(sampled$ti_missing$mu, prepped$ti_imputed$mu)
  # Never NA in what reaches the engine -- the missing cell holds the
  # placeholder, always overwritten before it is read.
  expect_false(anyNA(sampled$tipred_data))
  expect_equal(unname(sampled$tipred_data[3, 1]), 99999)

  # Complete data still prepares on the same path with nothing new, so the
  # new machinery is about the missing cell specifically.
  dat$group[dat$id == 3] <- .5
  prepared <- suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, fit = FALSE, intoverpop = "augmented"))
  expect_null(prepared$ti_missing)
  expect_null(prepared$ti_imputed)
  expect_equal(as.numeric(prepared$tipred_data), c(-1, 2, .5))
})

test_that("fitting a missing TI predictor with the default (adjoint) gradient now works, same as explicit forward", {
  skip_without_julia()
  # The reverse pass initially had no cotangent for a sampled TI predictor
  # value, so a fit here briefly refused unless gradient='forward' was
  # requested by name (see the git history of .ctFitJuliaBackendImpl). The
  # Julia engine's adjoint now covers this (test_ti_missing_predictor.jl,
  # cross-checked against ForwardDiff and FiniteDiff), so ctFit() no longer
  # singles this model out: the default 'adjoint' and an explicit 'forward'
  # both fit it without error, and are two gradient methods for the same
  # posterior rather than one being the only offer.
  model <- .tipred_missing_model()
  dat <- data.frame(id = rep(1:3, each = 3), time = rep(0:2, 3),
    Y1 = rnorm(9), group = rep(c(-1, 2, NA), each = 3))

  fit_default <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, intoverpop = "augmented", chains = 1, iter = 10,
    cores = 1, sampleControl = list(warmup = 5))))
  expect_s3_class(fit_default, "ctJuliaFit")

  fit_forward <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, intoverpop = "augmented", chains = 1, iter = 10,
    cores = 1, sampleControl = list(warmup = 5),
    optimcontrol = list(gradient = "forward"))))
  expect_s3_class(fit_forward, "ctJuliaFit")
})

# A predictor with no effect, which no cell reads, moves nothing, so its
# missing values are held and not integrated or sampled; observed once, it is
# not refused. Without random effects, only an acting predictor's missing
# values take the fit to a Laplace term.
test_that("a missing value of a predictor that acts nowhere is held", {
  model <- suppressWarnings(suppressMessages(ctModel(
    type = "ct", LAMBDA = diag(1), DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix(.2, 1, 1), MANIFESTVAR = matrix(.1, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix("t0m", 1, 1), n.TIpred = 2,
    TIpredNames = c("group", "idle"), tipredDefault = FALSE)))
  model$pars$group_effect[model$pars$param == "t0m"] <- TRUE
  dat <- data.frame(id = rep(1:4, each = 3), time = rep(0:2, 4), Y1 = 0,
    group = rep(c(-1, 2, NA, 1), each = 3), idle = rep(c(NA, 1, NA, NA), each = 3))
  prep <- function(model, dat) suppressWarnings(suppressMessages(ctFit(dat, model,
    backend = "julia", fit = FALSE)))

  spec <- prep(model, dat)
  expect_identical(spec$tipredMissing, "integrate")
  expect_equal(spec$ti_imputed$subject, 3L)
  expect_equal(spec$ti_imputed$predictor, 1L)
  expect_false(anyNA(spec$tipred_data))
  expect_equal(unname(spec$tipred_data[c(1, 3, 4), 2]), c(0, 0, 0))

  fixed <- model
  fixed$pars$indvarying <- FALSE
  observed <- dat
  observed$group[observed$id == 3] <- 0
  held <- prep(fixed, observed)
  expect_false(identical(held$intoverpop, "laplace"))
  expect_null(held$ti_imputed)
  expect_identical(prep(fixed, dat)$intoverpop, "laplace")
})

# Missing TI predictor values are integrated with the random effects where
# the route integrates them, sampled when sampling, and held at their imputed
# means elsewhere, unless `optimcontrol$tipredMissing = 'impute'` holds them
# throughout.
test_that("optimcontrol$tipredMissing chooses integrating or imputing, on every route", {
  model <- .tipred_missing_model()
  dat <- data.frame(id = rep(1:3, each = 3), time = rep(0:2, 3), Y1 = 0,
    group = rep(c(-1, 2, NA), each = 3))
  prep <- function(...) suppressWarnings(suppressMessages(ctFit(dat, model,
    backend = "julia", fit = FALSE, ...)))

  # Sampling needs no particular route: the joint posterior is sampled (here
  # with the random initial mean integrated exactly by the Kalman filter), the
  # values with it.
  defaulted <- prep(optimize = FALSE)
  expect_identical(defaulted$args$resolved$intoverpop, "none")
  expect_identical(defaulted$tipredMissing, "integrate")
  expect_true(ctsem:::.ctJuliaTIMissingSamples(defaulted))
  expect_false(ctsem:::.ctJuliaTIMissingSamples(defaulted, "impute"))
  expect_false(ctsem:::.ctJuliaTIMissingSamples(prep(optimize = FALSE,
    optimcontrol = list(tipredMissing = "impute"))))

  # Optimising on Laplace integrates them by default; 'auto' and 'sample', the
  # earlier names, mean the same. The values are never estimated. A spec whose
  # values a sample made parameters cannot be sampled again with them imputed.
  for (named in list(NULL, "auto", "sample", "integrate")) {
    spec <- prep(intoverpop = "laplace", optimcontrol = list(tipredMissing = named))
    expect_identical(spec$tipredMissing, "integrate")
    expect_null(spec$ti_missing)
    expect_false(is.null(ctsem:::.ctJuliaTIIntegrated(spec)))
  }
  expect_identical(prep(intoverpop = "laplace",
    optimcontrol = list(laplace_onestep = TRUE))$tipredMissing, "integrate")
  held <- prep(intoverpop = "laplace", optimcontrol = list(tipredMissing = "impute"))
  expect_identical(held$tipredMissing, "impute")
  expect_null(ctsem:::.ctJuliaTIIntegrated(held))
  sampled <- ctsem:::.ctJuliaTIMissingSampled(defaulted)
  expect_equal(nrow(sampled$ti_missing), 1L)
  expect_null(ctsem:::.ctJuliaTIIntegrated(sampled))
  expect_error(ctsem:::.ctJuliaTIMissingSamples(sampled, "impute"),
    "sampled its missing TI")

  # A route that cannot integrate them holds them at their means when
  # optimising, and says so, and samples them when sampling. Named, the
  # setting stops an optimising fit there instead.
  expect_warning(augmented <- suppressMessages(ctFit(dat, model, backend = "julia",
    fit = FALSE, intoverpop = "augmented")), "this route cannot integrate")
  expect_identical(augmented$tipredMissing, "auto")
  expect_null(ctsem:::.ctJuliaTIIntegrated(augmented))
  expect_true(ctsem:::.ctJuliaTIMissingSamples(augmented))
  expect_error(prep(intoverpop = "augmented",
    optimcontrol = list(tipredMissing = "integrate")), "not by intoverpop = 'augmented'")
  expect_identical(prep(intoverpop = "augmented", optimize = FALSE,
    optimcontrol = list(tipredMissing = "integrate"))$tipredMissing, "auto")

  # Refused by name: a value that is not one, the setting on stan, and the
  # setting in the sampler's list, where ctFit() does not read it.
  expect_error(prep(optimcontrol = list(tipredMissing = "drop")),
    "must be 'integrate' or 'impute'")
  expect_error(suppressWarnings(suppressMessages(ctFit(dat, model,
    backend = "stan", fit = FALSE, optimcontrol = list(tipredMissing = "sample")))),
    "tipredMissing")
  expect_error(ctsem:::.ctBackendSampleCheckControl(list(tipredMissing = "impute"),
    "sampleControl"), "optimcontrol$tipredMissing", fixed = TRUE)
})

test_that("the Laplace objective's gradient carries a sampled TI predictor value", {
  skip_without_julia()
  # The value moves the subject's raw parameters through its TI effect, and
  # with them the subject's mode and curvature: central differences against
  # the engine's gradient, on every coordinate, at a point off the imputed
  # mean so the imputation density's own term is not zero.
  model <- .tipred_missing_model()
  model$pars$group_effect[model$pars$param == "drift"] <- TRUE
  set.seed(5)
  dat <- data.frame(id = rep(1:5, each = 4), time = rep(c(0, .7, 1.9, 3.2), 5),
    Y1 = rnorm(20), group = rep(c(-1, .4, NA, 1.2, -.3), each = 4))
  spec <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    intoverpop = "laplace", fit = FALSE)))
  spec <- ctsem:::.ctJuliaTIMissingSampled(spec)
  npar <- ctsem:::.ctBackendNpar(spec)
  x <- seq(-.2, .2, length.out = npar)
  cell <- spec$ti_missing$parameter
  x[cell] <- spec$ti_missing$mu + .8
  value <- function(x) ctFitObjective(spec, x, gradient = FALSE, cores = 1L)$value
  g <- as.numeric(ctFitObjective(spec, x, gradient = TRUE, cores = 1L)$gradient)
  h <- 1e-5
  fd <- vapply(seq_len(npar), function(j) {
    e <- replace(numeric(npar), j, h)
    (value(x + e) - value(x - e)) / (2 * h)
  }, numeric(1))
  expect_equal(g, fd, tolerance = 1e-5)
  # And not the imputation term alone: the effect reaches the likelihood.
  expect_gt(abs(g[cell] + .8 / spec$ti_missing$sigma^2), 1e-3)
})

test_that("a sampled cell's metric rows are its Hessian columns, coupling included", {
  skip_without_julia()
  # Sampling places with the cells imputed, so their rows of the metric are
  # added afterwards (`.ctJuliaTIMissingSampleFit()`): the Hessian's columns
  # for them alone, which must be the full Hessian's, and reach past the
  # cell's own prior to the effects that read it.
  model <- .tipred_missing_model()
  model$pars$group_effect[model$pars$param == "drift"] <- TRUE
  set.seed(5)
  dat <- data.frame(id = rep(1:5, each = 4), time = rep(c(0, .7, 1.9, 3.2), 5),
    Y1 = rnorm(20), group = rep(c(-1, .4, NA, 1.2, -.3), each = 4))
  for (route in c("laplace", "augmented")) {
    spec <- ctsem:::.ctJuliaTIMissingSampled(suppressWarnings(suppressMessages(
      ctFit(dat, model, backend = "julia", intoverpop = route, fit = FALSE))))
    npar <- ctsem:::.ctBackendNpar(spec)
    x <- seq(-.2, .2, length.out = npar)
    cell <- spec$ti_missing$parameter
    x[cell] <- spec$ti_missing$mu
    full <- ctsem:::.ctBackendHessianAt(spec, x)
    added <- ctsem:::.ctBackendHessianColumns(spec, x, cell)
    expect_equal(dim(added), c(npar, length(cell)), info = route)
    expect_equal(added[, 1], full[, cell], tolerance = 1e-4, info = route)
    others <- setdiff(seq_len(npar), cell)
    expect_gt(max(abs(added[others, 1])), 1e-3, label = paste(route, "coupling"))
  }
})

# `tipredMissing = 'integrate'`: each missing value a coordinate of its
# subject's Laplace unit. The engine's own checks (test_laplace_ti.jl) cover
# every route a unit's term and gradient take; these cover what R builds and
# sends, and a fit end to end.
test_that("'integrate' sends each missing value to its subject's unit", {
  model <- .tipred_missing_model()
  dat <- data.frame(id = rep(1:4, each = 3), time = rep(0:2, 4), Y1 = 0,
    group = rep(c(-1, 2, NA, .5), each = 3))
  prep <- function(m, ...) suppressWarnings(suppressMessages(ctFit(dat, m,
    backend = "julia", fit = FALSE, optimcontrol = list(tipredMissing = "integrate"),
    ...)))
  spec <- prep(model)
  tiint <- ctsem:::.ctJuliaTIIntegrated(spec)
  expect_equal(tiint$cells$subject, 3L)
  expect_equal(tiint$nslot, 1L)
  # One position past the free parameters, held at zero, which the unit writes.
  npar <- ctsem:::.ctBackendNpar(spec)
  expect_equal(tiint$position, npar + 1L)
  expect_equal(ctsem:::.ctBackendSubjectWidth(spec), npar + 1L)
  inputs <- ctsem:::.ctJuliaObjectiveInputs(spec)
  expect_equal(inputs$ekf$nfree, npar)
  expect_equal(unclass(inputs$ekf$anchor_values)[[1]], 0)
  expect_equal(unclass(inputs$objective$ti_integrate_position)[[1]], npar + 1L)
  expect_equal(unclass(inputs$laplace$ti_mu)[[1]], spec$ti_imputed$mu)
  # An effect on an initial mean is affine; one on the drift is not, which
  # leaves the effects' quadratic flag for the engine and lowers the one R
  # reads as the integrand being Gaussian.
  expect_true(spec$ti_imputed$affine)
  expect_true(isTRUE(spec$laplace$quadratic))
  drifted <- model
  drifted$pars$group_effect[drifted$pars$param == "drift"] <- TRUE
  dspec <- prep(drifted)
  expect_false(dspec$ti_imputed$affine)
  expect_false(isTRUE(dspec$laplace$quadratic))
  expect_true(isTRUE(dspec$laplace$quadratic_effects))
  expect_true(isTRUE(ctsem:::.ctJuliaObjectiveInputs(dspec)$laplace$quadratic))
  # Holding them sends nothing of it.
  plain <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    fit = FALSE, optimcontrol = list(tipredMissing = "impute"))))
  expect_null(ctsem:::.ctJuliaTIIntegrated(plain))
  expect_null(ctsem:::.ctJuliaObjectiveInputs(plain)$objective$ti_integrate_subject)
})

test_that("an integrated missing value is the plug-in term integrated over its imputation", {
  skip_without_julia()
  # The random initial mean is integrated by the filter and the predictor
  # moves it affinely, so Laplace is exact and the integrated objective is the
  # plug-in objective integrated over the value's normal: Gauss-Hermite on the
  # plug-in, with the value set at each node.
  model <- .tipred_missing_model()
  set.seed(3)
  dat <- data.frame(id = rep(1:5, each = 4), time = rep(c(0, .7, 1.9, 3.2), 5),
    Y1 = rnorm(20), group = rep(c(-1, .4, NA, 1.2, -.3), each = 4))
  spec <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    fit = FALSE, optimcontrol = list(tipredMissing = "integrate"))))
  held <- spec
  held$tipredMissing <- "impute"
  npar <- ctsem:::.ctBackendNpar(spec)
  x <- seq(-.3, .3, length.out = npar)
  integrated <- ctFitObjective(spec, x, gradient = FALSE, cores = 1L)$value
  cell <- spec$ti_imputed
  gh <- statmod_free_gh(30)
  values <- vapply(gh$nodes, function(z) {
    held$tipred_data[cell$subject, cell$predictor] <- cell$mu + cell$sigma * z
    ctFitObjective(held, x, gradient = FALSE, cores = 1L)$value
  }, numeric(1))
  m <- max(values)
  expect_equal(integrated, m + log(sum(gh$weights * exp(values - m))), tolerance = 1e-8)
})

test_that("an integrated fit's gradient, and a fit end to end", {
  skip_without_julia()
  model <- .tipred_missing_model()
  model$pars$group_effect[model$pars$param == "drift"] <- TRUE
  set.seed(5)
  dat <- data.frame(id = rep(1:6, each = 4), time = rep(c(0, .7, 1.9, 3.2), 6),
    Y1 = rnorm(24), group = rep(c(-1, .4, NA, 1.2, -.3, NA), each = 4))
  spec <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    fit = FALSE, optimcontrol = list(tipredMissing = "integrate"))))
  npar <- ctsem:::.ctBackendNpar(spec)
  x <- seq(-.2, .2, length.out = npar)
  value <- function(x) ctFitObjective(spec, x, gradient = FALSE, cores = 1L)$value
  g <- as.numeric(ctFitObjective(spec, x, gradient = TRUE, cores = 1L)$gradient)
  h <- 1e-5
  fd <- vapply(seq_len(npar), function(j) {
    e <- replace(numeric(npar), j, h)
    (value(x + e) - value(x - e)) / (2 * h)
  }, numeric(1))
  expect_equal(g, fd, tolerance = 1e-5)

  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1,
    optimcontrol = list(tipredMissing = "integrate"))))
  expect_s3_class(fit, "ctJuliaFit")
  s <- summary(fit)
  expect_true(all(is.finite(s$tipreds[, "50%"])))
  sp <- ctSubjectPars(fit)
  expect_equal(dim(sp)[2], 6L)
  expect_true(all(is.finite(sp)))
  k <- suppressWarnings(suppressMessages(ctKalman(fit, subjects = c(1, 3))))
  smoothed <- k$value[k$Element %in% "etasmooth"]
  expect_gt(length(smoothed), 0)
  expect_true(all(is.finite(smoothed)))
})

test_that("the variational bound integrates missing values too", {
  skip_without_julia()
  # With the value on an initial mean and Gaussian units the bound is the
  # integral, as Laplace's term is there.
  model <- .tipred_missing_model()
  set.seed(3)
  dat <- data.frame(id = rep(1:6, each = 4), time = rep(c(0, .7, 1.9, 3.2), 6),
    Y1 = rnorm(24), group = rep(c(-1, .4, NA, 1.2, -.3, NA), each = 4))
  prep <- function(...) suppressWarnings(suppressMessages(ctFit(dat, model,
    backend = "julia", fit = FALSE, ...)))
  vspec <- prep(intoverpop = "variational")
  lspec <- prep()
  expect_identical(vspec$tipredMissing, "integrate")
  expect_false(is.null(ctsem:::.ctJuliaTIIntegrated(vspec)))
  x <- seq(-.3, .3, length.out = ctsem:::.ctBackendNpar(lspec))
  expect_equal(ctFitObjective(vspec, x, gradient = FALSE, cores = 1L)$value,
    ctFitObjective(lspec, x, gradient = FALSE, cores = 1L)$value, tolerance = 1e-6)

  # A fit end to end, the value on the drift.
  model$pars$group_effect[model$pars$param == "drift"] <- TRUE
  vf <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1,
    intoverpop = "variational")))
  expect_s3_class(vf, "ctJuliaFit")
  expect_identical(vf$estimate$loglik_method, "variational")
  expect_false(is.null(ctsem:::.ctJuliaTIIntegrated(vf$model_spec)))
  expect_true(all(is.finite(ctSubjectPars(vf))))
})

test_that("a model without random effects integrates its missing values, and samples them", {
  skip_without_julia()
  model <- .tipred_missing_model()
  model$pars$indvarying <- FALSE
  model$pars$group_effect[model$pars$param == "drift"] <- TRUE
  set.seed(5)
  dat <- data.frame(id = rep(1:6, each = 4), time = rep(c(0, .7, 1.9, 3.2), 6),
    Y1 = rnorm(24), group = rep(c(-1, .4, NA, 1.2, -.3, NA), each = 4))
  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1)))
  expect_identical(ctsem:::.ctBackendIntOverPop(fit$model_spec), "laplace")
  expect_false(is.null(ctsem:::.ctJuliaTIIntegrated(fit$model_spec)))
  expect_true(is.finite(fit$estimate$loglik))
  sampled <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1,
    optimize = FALSE, chains = 1, sampleControl = list(iter = 300L, warmup = 150L))))
  cells <- sampled$model_spec$ti_missing$parameter
  expect_length(cells, 2L)
  draws <- sampled$estimate$rawposterior[, cells, drop = FALSE]
  expect_true(all(is.finite(draws)))
  expect_true(all(apply(draws, 2, stats::sd) > 0))
})

test_that("a sample starts missing values at their posterior modes, the Hessian there", {
  skip_without_julia()
  # From the imputed means, where a value moves the drift, the Hessian the
  # sampler's metric came from was not negative definite and NUTS on the
  # marginal did not converge (review/TIPRED-imputation-outcome-2026-12.md).
  # Data simulated from the model, so that no parameter runs off along a
  # ridge where the Hessian is flat whatever the start.
  model <- .tipred_missing_model()
  model$pars$group_effect[model$pars$param == "drift"] <- TRUE
  set.seed(7)
  group <- c(-1, .4, NA, 1.2, -.3, NA, .8, -.6, .1, -1.4, .9, NA)
  truth <- ifelse(is.na(group), stats::rnorm(length(group), 0, .8), group)
  times <- c(0, .6, 1.5, 2.9, 4, 5.2)
  dat <- do.call(rbind, lapply(seq_along(group), function(i) {
    a <- -exp(log(.6) + .4 * truth[i])
    eta <- numeric(length(times))
    eta[1] <- 1.5 * truth[i] + stats::rnorm(1, 0, .5)
    for (t in 2:length(times)) {
      dt <- times[t] - times[t - 1]
      eta[t] <- exp(a * dt) * eta[t - 1] +
        stats::rnorm(1, 0, sqrt(.04 * (exp(2 * a * dt) - 1) / (2 * a)))
    }
    data.frame(id = i, time = times, Y1 = eta + stats::rnorm(length(times), 0, .1),
      group = group[i])
  }))
  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, cores = 1)))
  cells <- fit$model_spec$ti_imputed
  sf <- ctsem:::.ctJuliaTIMissingSampleFit(fit)
  npar <- length(fit$estimate$raw)
  start <- sf$estimate$raw[npar + seq_len(nrow(cells))]
  expect_equal(sf$estimate$raw[seq_len(npar)], as.numeric(fit$estimate$raw))
  expect_false(isTRUE(all.equal(start, cells$mu)))
  # Each start is its person's mode: the value's gradient is zero there with
  # the parameters held.
  g <- as.numeric(ctFitObjective(structure(sf$model_spec, class = c("ctJuliaModel",
    "ctFitModel")), sf$estimate$raw, cores = 1L)$gradient)
  expect_lt(max(abs(g[npar + seq_len(nrow(cells))])), 1e-4)
  e <- eigen(sf$uncertainty$hessian, symmetric = TRUE, only.values = TRUE)$values
  expect_true(all(e < 0))
})

# The warning says what was done with the values: integrated by default,
# held at their means where asked, and the value held is the imputation's
# mean, neither the sentinel nor missing.
test_that("the julia optimising path says what it does with a missing TI predictor", {
  model <- .tipred_missing_model()
  set.seed(20260902)
  dat <- data.frame(id = rep(1:4, each = 3), time = rep(0:2, 4),
    Y1 = stats::rnorm(12), group = rep(c(-1, 2, NA, .5), each = 3))
  told <- function(...) {
    warned <- character()
    prepped <- withCallingHandlers(suppressMessages(ctFit(dat, model,
      backend = "julia", optimize = TRUE, fit = FALSE, ...)),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(spec = prepped, said = grep("TIpreds", warned, value = TRUE))
  }

  integrated <- told()
  expect_length(integrated$said, 1L)
  expect_match(integrated$said, "1 in group", fixed = TRUE)
  expect_match(integrated$said, "integrated over their distribution", fixed = TRUE)

  held <- told(optimcontrol = list(tipredMissing = "impute"))
  expect_length(held$said, 1L)
  expect_match(held$said, "set to their mean", fixed = TRUE)
  prepped <- held$spec
  expect_null(prepped$ti_missing)
  values <- as.numeric(prepped$tipred_data)
  expect_equal(values[c(1, 2, 4)], c(-1, 2, .5))
  expect_true(is.finite(values[3]))
  expect_false(values[3] == 99999)
})

test_that("julia optimises with the imputed TI predictor values", {
  skip_without_julia()

  model <- suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), DRIFT = matrix(-.4, 1, 1),
    DIFFUSION = matrix(.5, 1, 1), MANIFESTVAR = matrix(.1, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix("t0m", 1, 1), n.TIpred = 1, TIpredNames = "group",
    tipredDefault = FALSE
  ))
  model$pars$group_effect[model$pars$param == "t0m"] <- TRUE
  set.seed(20260902)
  group <- c(-1, -.5, 0, .5, 1, NA)
  dat <- do.call(rbind, lapply(seq_along(group), function(i) {
    data.frame(id = i, time = 0:3,
      Y1 = stats::rnorm(4, ifelse(is.na(group[i]), .5, group[i]), .5),
      group = group[i])
  }))

  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = TRUE, cores = 1, savescores = FALSE,
    optimcontrol = list(tipredMissing = "impute"))))
  expect_s3_class(fit, "ctJuliaFit")
  expect_true(is.finite(fit$estimate$loglik))
  # The imputed value is what the fit conditioned on -- not a sentinel, and not
  # dropped.
  expect_false(any(fit$model_spec$tipred_data == 99999))
  expect_false(anyNA(fit$model_spec$tipred_data))
  expect_equal(as.numeric(fit$model_spec$tipred_data)[1:5], group[1:5])
})

test_that("the imputation fallback rule warns naming the fallback taken, and only when it fires", {
  model <- suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix(.2, 1, 1), MANIFESTVAR = matrix(.1, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix("t0m", 1, 1), n.TIpred = 2,
    TIpredNames = c("group", "age"), tipredDefault = FALSE
  ))
  model$pars$group_effect[model$pars$param == "t0m"] <- TRUE
  set.seed(7)
  n <- 13
  dat <- data.frame(id = rep(1:n, each = 3), time = rep(0:2, n),
    Y1 = rnorm(3 * n),
    group = rep(c(rnorm(n - 1), NA), each = 3),
    age = rep(rnorm(n), each = 3))

  # `n - 1` = 12 complete cases. With the data included, the "full" tier
  # needs one coefficient per other predictor plus per-subject manifest mean
  # and SD (3 here), so ~15 complete cases by the ~5-per-coefficient rule --
  # 12 is short, so it falls back (to "predictors": 2 coefficients, ~10
  # needed, 12 available, which succeeds) and warns naming that.
  warned <- character()
  withCallingHandlers({
    prepped <- suppressMessages(ctFit(dat, model, backend = "julia",
      optimize = FALSE, fit = FALSE, intoverpop = "augmented",
      optimcontrol = list(tipredMissingIncludeOutcome = TRUE)))
  }, warning = function(w) { warned[[length(warned) + 1L]] <<- conditionMessage(w); invokeRestart("muffleWarning") })
  fallback_warning <- grep("not enough complete cases", warned, value = TRUE)
  expect_length(fallback_warning, 1L)
  expect_match(fallback_warning, "TI predictor 'group'", fixed = TRUE)

  # By default the data are left out, so the "full" tier is never attempted,
  # and the "predictors" tier (12 complete cases for 2 coefficients,
  # comfortably over the ~5-per-coefficient rule) succeeds outright -- no
  # warning.
  warned2 <- character()
  withCallingHandlers({
    prepped2 <- suppressMessages(ctFit(dat, model, backend = "julia",
      optimize = FALSE, fit = FALSE, intoverpop = "augmented"))
  }, warning = function(w) { warned2[[length(warned2) + 1L]] <<- conditionMessage(w); invokeRestart("muffleWarning") })
  expect_length(grep("not enough complete cases", warned2, value = TRUE), 0L)
  expect_equal(prepped2$ti_imputed[, c("subject", "predictor")],
    prepped$ti_imputed[, c("subject", "predictor")])
})

test_that("the joint posterior with missing TI predictor values sampled is drawn by the map", {
  skip_without_julia()
  # A random drift keeps the Laplace term inexact, so the sample is of the
  # joint posterior over parameters and random effects; the predictor
  # reaches the drift and the initial mean, which rides at the end of the
  # subject's parameter vector. Simulated by hand: a per-subject AR(1) whose
  # coefficient and start move with the predictor.
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 1,
    n.manifest = 1, LAMBDA = diag(1), DRIFT = matrix("drift"), CINT = matrix(0),
    T0MEANS = matrix("t0m"), DIFFUSION = matrix("diff"), MANIFESTVAR = matrix("mvar"),
    MANIFESTMEANS = matrix(0), n.TIpred = 1, TIpredNames = "x")))
  model$pars$indvarying[model$pars$param %in% c("drift", "t0m")] <- TRUE
  model$pars$x_effect[model$pars$param %in% c("drift", "t0m")] <- TRUE
  set.seed(4)
  nsub <- 16
  x <- stats::rnorm(nsub)
  dat <- do.call(rbind, lapply(seq_len(nsub), function(i) {
    a <- exp(-exp(log(0.5) + 0.3 * x[i] + 0.2 * stats::rnorm(1)))
    eta <- numeric(8)
    eta[1] <- 0.5 * x[i] + stats::rnorm(1)
    for (t in 2:8) eta[t] <- a * eta[t - 1] + stats::rnorm(1, 0, 0.6)
    data.frame(id = i, time = 0:7, Y1 = eta + stats::rnorm(8, 0, 0.5), x = x[i])
  }))
  dat$x[dat$id %in% c(2, 9, 15)] <- NA
  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    priors = TRUE, cores = 2)))
  npar <- length(fit$estimate$raw)
  u <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, "sample",
    intoverpop = "none", cores = 2,
    control = list(chains = 2, draws = 150, minESS = 0, seed = 1L))))
  expect_identical(u$sample$sampler, "nuts")
  draws <- u$estimate$rawposterior
  expect_equal(ncol(draws), npar + 3L)
  ti <- draws[, npar + seq_len(3), drop = FALSE]
  expect_true(all(is.finite(ti)))
  expect_true(all(apply(ti, 2, stats::sd) > 0))
  # The check for a higher maximum is of the parameters, and what it would
  # climb is the fit's own objective, which integrates the values.
  expect_equal(u$sample$maximumcheck$bar, ctsem:::.ctMaximumBar(npar))
  expect_identical(ctsem:::.ctJuliaObjective(ctsem:::.ctJuliaTIMissingHeld(u)),
    ctsem:::.ctJuliaObjective(fit))
})

# The small sampled fit the three tests below ask things of: that it samples
# the missing cell at all, and that two consumers handle it. It was
# fitted three times, identically -- same seed, data and settings -- and is
# fitted once now (`fit_cached()`, helper-julia.R).
.tipred_missing_sampled <- function() fit_cached("tipred_missing_sampled", {
  model <- .tipred_missing_model()
  set.seed(1)
  dat <- data.frame(id = rep(1:6, each = 4), time = rep(0:3, 6),
    Y1 = rnorm(24, 0, 1),
    group = rep(c(-1, 2, 0.3, -0.7, 1.5, NA), each = 4))
  suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, intoverpop = "augmented", chains = 1, iter = 60,
    cores = 1, sampleControl = list(warmup = 30),
    optimcontrol = list(gradient = "forward"))))
})

test_that("a small julia fit actually samples a missing TI predictor value end to end", {
  skip_without_julia()
  fit <- .tipred_missing_sampled()
  expect_s3_class(fit, "ctJuliaFit")
  idx <- fit$model_spec$ti_missing$parameter
  expect_length(idx, 1L)
  draws <- fit$estimate$rawposterior[, idx]
  expect_true(all(is.finite(draws)))
  # Not asserting a tight value -- the closed-form check for the sampler's
  # correctness lives in the julia engine suite. This just confirms the R
  # side actually reaches a real posterior over the sampled cell, with
  # variation across draws (a mean-imputation bug would collapse this to a
  # single repeated number).
  expect_gt(sd(draws), 0)
  # The check for a higher maximum is made here too, of the parameters alone.
  mc <- fit$sample$maximumcheck
  expect_length(mc$distance, 1L)
  expect_equal(mc$bar, ctsem:::.ctMaximumBar(length(fit$estimate$raw) - 1L))
})

test_that("a profile of a sampled fit holds its missing TI predictor value at its imputed mean", {
  # Missing TI predictor values are never optimised; the optimiser refuses
  # them, so this profile runs only if the sampled cell is held.
  skip_without_julia()
  fit <- .tipred_missing_sampled()
  cell <- fit$model_spec$ti_missing
  held <- ctsem:::.ctJuliaTIMissingHeld(fit)
  expect_null(held$model_spec$ti_missing)
  expect_equal(held$model_spec$ti_imputed$mu, cell$mu)
  expect_length(held$estimate$raw, length(fit$estimate$raw) - 1L)
  prof <- suppressWarnings(suppressMessages(ctFitProfile(fit, parameters = 1L,
    points = 2L, cores = 1)))
  expect_s3_class(prof, "ctFitProfile")
  expect_true(all(is.finite(prof$profile$loglik)))
})

test_that("a sampled fit holds the missing value of a predictor with no effect", {
  skip_without_julia()
  # No TI effect at all (the `group_effect` column is never set), so the value
  # moves nothing: it stays at its imputed mean and is not sampled. `t0m` is
  # left free, since a model with no free parameter stops `.ctModelMatSetup()`.
  model <- suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), DRIFT = matrix(-1.5, 1, 1),
    DIFFUSION = matrix(.3, 1, 1), MANIFESTVAR = matrix(.4, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(.5, 1, 1),
    T0MEANS = matrix("t0m", 1, 1), n.TIpred = 1, TIpredNames = "group",
    tipredDefault = FALSE
  ))
  set.seed(3)
  dat <- data.frame(id = rep(1:6, each = 4), time = rep(0:3, 6),
    Y1 = rnorm(24, 0, 1),
    group = rep(c(-2, -1, 1, 2, 0.5, NA), each = 4))
  fit <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, chains = 1, cores = 1,
    sampleControl = list(iter = 300L, warmup = 150L))))
  expect_null(fit$model_spec$ti_missing)
  expect_null(fit$model_spec$ti_imputed)
  expect_equal(unname(fit$model_spec$tipred_data[6, 1]), mean(c(-2, -1, 1, 2, 0.5)))
  expect_equal(ncol(fit$estimate$rawposterior), ctsem:::.ctBackendNpar(fit$model_spec))
})

test_that("targeted stan comparison: same model, same gap, agreeing posteriors", {
  skip_without_julia()
  # The smallest model that exercises the path: one latent, one manifest, one
  # TI predictor with one missing cell, a TI effect on T0MEANS. Symmetric
  # complete-case predictor values (mean exactly 0) and tipredsimputedscale
  # set to their SD make Stan's own imputation prior -- fixed at
  # Normal(0, tipredsimputedscale) -- coincide with this feature's marginal
  # fallback conditional (single predictor, includeOutcome=FALSE), so the two
  # backends are targeting the same posterior rather than two different
  # priors by construction.
  model <- .tipred_missing_model()
  groupvals <- c(-2, -1, 1, 2, NA)
  sigma0 <- sd(groupvals[!is.na(groupvals)])
  model$tipredsimputedscale <- sigma0
  set.seed(42)
  dat <- data.frame(id = rep(1:5, each = 4), time = rep(0:3, 5),
    Y1 = rnorm(20, 0, 1), group = rep(groupvals, each = 4))

  jfit <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    optimize = FALSE, intoverpop = "augmented",
    cores = 1, sampleControl = list(chains = 1, iter = 800L, warmup = 300L),
    optimcontrol = list(gradient = "forward",
      tipredMissingIncludeOutcome = FALSE))))
  jidx <- jfit$model_spec$ti_missing$parameter
  jdraws <- jfit$estimate$rawposterior[, jidx]

  sfit <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "stan",
    optimize = FALSE, iter = 800L, chains = 1, cores = 1, verbose = 0)))
  sdraws <- as.numeric(rstan::extract(sfit$stanfit$stanfit)$tipredsimputed)

  # Observed on this machine: julia mean 0.150 sd 1.738 (500 draws), stan
  # mean 0.556 sd 1.452 (400 draws) -- both centred near the shared
  # Normal(0, 1.826) prior with a similar, modest pull from the process
  # likelihood, and within single-chain Monte Carlo noise of one another.
  # The tolerance below is wide enough to absorb that noise but would still
  # catch a genuinely wrong conditional: a wrong sign, a mean many SDs off,
  # or a scale wrong by a factor of two.
  expect_lt(abs(mean(jdraws) - mean(sdraws)), 1.2)
  expect_gt(sd(jdraws) / sd(sdraws), 0.5)
  expect_lt(sd(jdraws) / sd(sdraws), 2.0)
})

# Auxiliary/uncertainty functions on this same sampled-missing-TI-predictor
# fit -- the 2026-09 sampled-fit review (review/J7-sampled-fit-support.md).
test_that("per-subject scores carry a sampled TI predictor value on its own subject's row", {
  skip_without_julia()
  fit <- .tipred_missing_sampled()
  cells <- fit$model_spec$ti_missing
  expect_equal(nrow(cells), 1L)
  est <- as.numeric(fit$estimate$raw)
  scores <- ctsem:::.ctBackendScoreMatrix(fit, est)
  gradient <- as.numeric(ctFitObjective(fit, est, gradient = TRUE, cores = 1L)$gradient)
  expect_equal(colSums(scores), gradient, tolerance = 1e-8)
  expect_equal(which(scores[, cells$parameter] != 0), cells$subject)
})

test_that("ctGenerateFromFit() generates from a fit that sampled a TI predictor value", {
  skip_without_julia()
  fit <- .tipred_missing_sampled()
  expect_no_error(suppressMessages(ctGenerateFromFit(fit, nsamples = 5, cores = 1)))
})

test_that("a rebuild over some subjects takes the fit's values for its missing TI predictors", {
  model <- .tipred_missing_model()
  dat <- data.frame(id = rep(1:4, each = 3), time = rep(0:2, 4), Y1 = 0,
    group = rep(c(-1, 2, NA, .5), each = 3))
  fitted <- suppressWarnings(suppressMessages(ctFit(dat, model,
    backend = "julia", fit = FALSE)))
  # Subjects 3 and 4: one observed value, too few to impute from on its own.
  rebuild <- function() suppressMessages(ctsem:::.ctJuliaPrepare(
    dat[dat$id %in% 3:4, ], fitted$model, intoverpop = fitted$intoverpop))
  expect_true(is.na(rebuild()$ti_imputed$mu))

  carried <- ctsem:::.ctJuliaCarryTIMissing(rebuild(), fitted)
  expect_equal(carried$tipred_data[, 1], c(fitted$ti_imputed$mu, .5))
  expect_null(carried$ti_missing)

  # From a fit that sampled it: the same raw parameter, so the fit's raw
  # vectors apply to the rebuild unchanged.
  sampled <- ctsem:::.ctJuliaTIMissingSampled(fitted)
  carried <- ctsem:::.ctJuliaCarryTIMissing(rebuild(), sampled)
  expect_null(carried$ti_imputed)
  expect_equal(carried$ti_missing$parameter, sampled$ti_missing$parameter)
  expect_equal(carried$ti_missing$subject, 1L)
  expect_equal(unname(carried$tipred_data[1, 1]), 99999)

  # A subject the fit never had, with nothing to impute from, is refused.
  stranger <- dat[dat$id %in% 3:4, ]
  stranger$id <- stranger$id + 10
  expect_error(ctsem:::.ctJuliaCarryTIMissing(suppressMessages(
    ctsem:::.ctJuliaPrepare(stranger, fitted$model, intoverpop = fitted$intoverpop)),
    fitted), "fewer than two subjects")
})
