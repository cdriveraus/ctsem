# Transformed-parameter summaries for backend='julia'.
#
# The load-bearing claim of this architecture is that the engines produce the
# *same* pop_* arrays Stan does, so that ctSummaryMatrices(), summary() and
# ctDiscretePars() can be one implementation rather than three. The first test
# checks exactly that, at a fixed raw parameter vector, against Stan's own
# constrain step -- which is a much sharper check than comparing two fits, since
# it removes the optimizer from the comparison entirely.
#
# pop_T0VAR is in that comparison, and its being there is the point of the
# population covariance having become a matrix of its own. It used to be
# excluded: the engines folded the population scale into the augmented T0VAR
# cells, so their T0VAR was the matrix whose sdcovsqrt2cov equalled the reported
# T0cov, and stan's was the model's own -- two different quantities under one
# name, comparable only through T0cov. Both sides now report the model's own
# T0VAR and agree to machine precision.

.summary_model <- function() {
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 2, LAMBDA = diag(2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1), T0VAR = diag(2),
    T0MEANS = c("t0a||TRUE", "t0b||TRUE"), CINT = c("B1||TRUE", "B2||TRUE"),
    DRIFT = matrix(c("auto1", "cross21||TRUE", "cross21||TRUE", "auto2"), 2, 2,
      byrow = TRUE),
    DIFFUSION = diag(c(.2, .15)),
    n.TIpred = 1, TIpredNames = "group", tipredDefault = FALSE))
  model$pars$group_effect[model$pars$param == "B1"] <- TRUE
  model
}

.summary_data <- function() {
  set.seed(5)
  do.call(rbind, lapply(1:12, function(i) data.frame(id = i, time = c(0, .5, 1.5, 2.4),
    Y1 = stats::rnorm(4, 0, .5), Y2 = stats::rnorm(4, 0, .5),
    group = rep(stats::rnorm(1), 4))))
}

.summary_pointfit <- function(spec, model, raw, backend) {
  structure(list(model_spec = spec, model = model, backend = backend,
    estimate = list(raw = raw, loglik = NA_real_)),
    class = c("ctJuliaFit", "ctFit"))
}

test_that("Julia pop_* arrays match Stan's constrained parameters", {
  skip_if_not_installed("rstan")
  skip_without_julia()
  model <- .summary_model()
  data <- .summary_data()

  # Augmented by name: compared with stan, or about carrier states, and 'auto' takes laplace for this model's random DRIFT.
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    intoverpop = "augmented"))
  npar <- max(c(spec$parameter_table$parnumber, spec$ti_effects$coefficient), na.rm = TRUE)
  set.seed(8)
  raw <- stats::rnorm(npar, 0, .3)

  stan_spec <- suppressMessages(ctFit(data, model, backend = "stan", fit = FALSE))
  stan_pop <- suppressMessages(ctsem:::stan_constrainsamples(sm = ctsem:::stanmodels$ctsm,
    standata = stan_spec$standata, samples = matrix(raw, nrow = 1), cores = 1,
    pcovn = 500, dokalman = FALSE, savesubjectmatrices = FALSE))

  fit <- .summary_pointfit(spec, model, raw, "julia")
  backend_pop <- ctsem:::.ctBackendPopArrays(fit)

  compared <- intersect(grep("^pop_", names(stan_pop), value = TRUE),
    names(backend_pop))
  # A model with an intoverpop augmentation, TI predictors and a state-dependent
  # DRIFT: if this list ever shrinks, the comparison below has stopped covering
  # the interesting matrices and the test has quietly weakened.
  expect_true(all(c("pop_DRIFT", "pop_DIFFUSIONcov", "pop_T0cov", "pop_T0VAR",
    "pop_asymCINT", "pop_asymDIFFUSIONcov", "pop_CINT", "pop_LAMBDA") %in%
    compared))
  for (name in compared) {
    expect_equal(dim(backend_pop[[name]]), dim(stan_pop[[name]]), info = name)
    expect_equal(as.numeric(backend_pop[[name]]), as.numeric(stan_pop[[name]]),
      tolerance = 1e-8, info = name)
  }

  # A state whose T0MEANS is a random effect has no initial covariance of its
  # own: T0VAR's row and column for it are disabled, and its entry in T0cov
  # comes from the population block. Both T0MEANS are individually varying
  # here, so both latent rows are disabled, and so is every carrier state --
  # which leaves T0VAR entirely zero and T0cov entirely population. Asserting
  # it this way rather than by index keeps the test honest if the fixture
  # changes: `random_effects` is where the population rows are named.
  population_rows <- sort(unique(spec$random_effects$row[
    spec$random_effects$type %in% "sd"]))
  t0var <- drop(backend_pop$pop_T0VAR)
  t0cov <- drop(backend_pop$pop_T0cov)
  expect_gt(length(population_rows), 0)
  expect_equal(as.numeric(t0var[population_rows, ]),
    rep(0, length(population_rows) * ncol(t0var)))
  expect_equal(as.numeric(t0var[, population_rows]),
    rep(0, nrow(t0var) * length(population_rows)))
  # And the block T0VAR does not state is a covariance nonetheless, so the
  # zeros above are a reparameterisation and not a lost variance.
  expect_true(all(diag(t0cov)[population_rows] > 0))

  # The state-unit conversion, at the one point it happens. A carrier state
  # holds its effect in the units the consuming cell reads, so T0cov's
  # diagonal for a carrier is that effect's raw population sd times the
  # carrier factor: the cell multiplier*meanscale for an individually varying
  # T0MEANS, whose carrier is the model latent itself, and one for an appended
  # carrier, whose T0MEANS uses the identity transform. Exact arithmetic, so no
  # tolerance, and fit-free -- which is the point, because the failure mode
  # here leaves the fit correct and only what a user reads is wrong.
  sds <- spec$random_effects$type %in% "sd"
  scales <- as.numeric(spec$random_effects$scale[sds])
  carrier_rows <- as.integer(spec$random_effects$row[sds])
  rawsd <- as.numeric(drop(stan_pop$rawpopsd))
  # Without a factor other than one the two assertions below say nothing.
  expect_true(any(scales != 1))
  expect_equal(sqrt(diag(drop(stan_pop$pop_T0cov))[carrier_rows]),
    rawsd * scales)

  # And it is applied once. `popsd` is the spread of the *transformed*
  # parameter, drawn from rawpopmeans and the factorisation of the population
  # covariance, and a varying T0MEANS has a linear cell transform whose slope
  # is exactly that factor -- so its reported spread is the raw sd times the
  # factor and not the factor twice. Loose because it is a standard deviation
  # over pcovn draws; the quantity being ruled out is an order of magnitude,
  # which is what this reported when the factorisation was taken from the
  # scaled block rather than the raw one.
  varying_t0 <- which(scales != 1)
  expect_equal(as.numeric(drop(stan_pop$popsd))[varying_t0],
    (rawsd * scales)[varying_t0], tolerance = 0.1)
})

test_that("every covmattransform means the same thing on both backends", {
  skip_if_not_installed("rstan")
  skip_without_julia()
  data <- .summary_data()

  # The integer the two backends have to agree on, so a mismatch is reported as
  # the code rather than as a pile of differing arrays.
  wanted <- c(rawcorr = 0L, cholesky = 1L, z = 2L)

  for (transform in names(wanted)) {
    model <- .summary_model()
    model$covmattransform <- transform
    # Augmented by name: compared with stan, or about carrier states, and 'auto' takes laplace for this model's random DRIFT.
    spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
      intoverpop = "augmented"))
    stan_spec <- suppressMessages(ctFit(data, model, backend = "stan",
      fit = FALSE))
    expect_equal(as.integer(spec$covmatcode), wanted[[transform]],
      info = transform)
    expect_equal(as.integer(stan_spec$standata$choleskymats),
      wanted[[transform]], info = transform)

    npar <- max(c(spec$parameter_table$parnumber, spec$ti_effects$coefficient),
      na.rm = TRUE)
    set.seed(8)
    raw <- stats::rnorm(npar, 0, .3)

    stan_pop <- suppressMessages(ctsem:::stan_constrainsamples(
      sm = ctsem:::stanmodels$ctsm, standata = stan_spec$standata,
      samples = matrix(raw, nrow = 1), cores = 1, pcovn = 10,
      dokalman = FALSE, savesubjectmatrices = FALSE))
    backend_pop <- ctsem:::.ctBackendPopArrays(
      .summary_pointfit(spec, model, raw, "julia"))

    compared <- intersect(grep("^pop_", names(stan_pop), value = TRUE),
      names(backend_pop))
    # The covariances are the arrays a construction can differ on, so require
    # them by name: a layout change that dropped one would otherwise leave the
    # loop comparing only the matrices no construction touches.
    expect_true(all(c("pop_T0cov", "pop_DIFFUSIONcov", "pop_MANIFESTcov") %in%
      compared), info = transform)
    for (name in compared) {
      expect_equal(as.numeric(backend_pop[[name]]),
        as.numeric(stan_pop[[name]]), tolerance = 1e-10,
        info = paste(transform, name))
    }
  }
})

# summary() printed `+Inf` and `NaN` in the rawpopcorr mean column on a
# degenerate fit. `popsd` and `rawpopcorr` report the spread of the
# *transformed* parameter by quadrature, so a population sd estimated large
# enough to push its parameter onto the flat part of its own transform gives a
# transformed spread of numerically zero -- and then the correlation is 0/0.
# Observed on a 6-subject, 5-random-effect fit whose optimiser walked one drift
# sd to about 13 on the raw scale.
#
# An estimate of positive infinity is worse than a blank, because a blank with
# a sentence beside it sends the reader to fit$identifiability and an Inf sends
# them nowhere. `.ctBackendMarkNoWidth` already makes the same judgement one
# column over, for a parameter whose width the curvature cannot supply.
#
# Unit and julia-free: arranging a fit that lands somewhere degenerate is
# neither cheap nor reliable, and the decision is what matters.
test_that("a reported value that is not a number is blanked and explained", {
  ordinary <- data.frame(mean = c(0.4, -0.2), sd = c(0.1, 0.2),
    `2.5%` = c(0.2, -0.6), `97.5%` = c(0.6, 0.2), check.names = FALSE,
    row.names = c("rawcor_a__b", "rawcor_c__b"))

  # Untouched, and no note: every entry is a number.
  clean <- ctsem:::.ctBackendMarkNotFinite(ordinary)
  expect_equal(clean, ordinary, ignore_attr = TRUE)
  expect_null(attr(clean, "nonfinite"))
  expect_null(ctsem:::.ctBackendNotFiniteNote(clean, "correlation"))

  # Inf and NaN both go, in every numeric column of the affected row, and NA
  # that was already there is left as it was -- a blanked width is not a
  # non-finite value and must not be counted as one.
  degenerate <- ordinary
  degenerate$mean <- c(Inf, -0.2)
  degenerate$sd <- c(NA_real_, NaN)
  marked <- ctsem:::.ctBackendMarkNotFinite(degenerate)
  expect_true(is.na(marked$mean[1]))
  expect_false(is.nan(marked$sd[2]))
  expect_true(is.na(marked$sd[2]))
  # Both rows carried a non-finite entry, so both are counted.
  expect_equal(attr(marked, "nonfinite"), 2L)
  # And the untouched row's own numbers survive.
  expect_equal(marked$mean[2], -0.2)

  note <- ctsem:::.ctBackendNotFiniteNote(marked, "correlation")
  expect_true(is.character(note))
  expect_match(note, "^2 correlations are not reported")
  expect_match(note, "fit$identifiability", fixed = TRUE)
  # Singular agreement, since a one-row note reading "1 correlations are" is
  # the kind of thing nobody fixes later.
  one <- ctsem:::.ctBackendMarkNotFinite(
    data.frame(mean = c(Inf, 0.3), row.names = c("rawcor_a__b", "rawcor_c__b")))
  expect_equal(attr(one, "nonfinite"), 1L)
  expect_match(ctsem:::.ctBackendNotFiniteNote(one, "correlation"),
    "^1 correlation is not reported")

  # A table with no numeric column at all, and an empty one: both return
  # unchanged rather than erroring, since this runs on every summary.
  expect_silent(ctsem:::.ctBackendMarkNotFinite(
    data.frame(label = "a", stringsAsFactors = FALSE)))
  expect_silent(ctsem:::.ctBackendMarkNotFinite(ordinary[0, , drop = FALSE]))
})

test_that("a matrix whose first cell is not a number keeps its rows, and the rest stay put", {
  # An asymptote a latent without an equilibrium does not have is NaN. Such a
  # matrix was skipped whole when its first cell was the NaN, leaving rows with
  # no matrix, row or col; summary() fills each column by a call of its own,
  # so a column whose matrix was not skipped also put every later value on the
  # wrong cell.
  means <- list(asymCINT = matrix(c(NaN, 1.5), 2, 1),
    DRIFT = matrix(c(-1, 0.2, 0, -2), 2))
  u <- ctsem:::ctModelUnlist(means, names(means))
  expect_equal(u$matrix, rep(c("asymCINT", "DRIFT"), c(2, 4)))
  expect_equal(u$row, c(1L, 2L, 1L, 1L, 2L, 2L))
  expect_equal(u$col, c(1L, 1L, 1L, 2L, 1L, 2L))
  expect_true(is.nan(u$value[1]))
  expect_equal(u$value[-1], c(1.5, as.vector(t(means$DRIFT))))
  expect_true(all(is.na(u$param)))
  sds <- list(asymCINT = matrix(c(0.1, 0.2), 2, 1),
    DRIFT = matrix(c(0, 0.05, 0, 0.1), 2))
  s <- ctsem:::ctModelUnlist(sds, names(sds))
  expect_equal(s[c("matrix", "row", "col")], u[c("matrix", "row", "col")])
  expect_equal(s$value, c(0.1, 0.2, as.vector(t(sds$DRIFT))))
  # Text cells name their parameter; a number, or an NA, names none.
  cells <- ctsem:::ctModelUnlist(list(DRIFT = matrix(c("a", "0", NA, "b"), 2)), "DRIFT")
  expect_equal(cells$param, c("a", NA, NA, "b"))
  expect_equal(cells$value, c(NA, NA, 0, NA))
  # A matrix with no cells lists nothing, and no blank row stands in for it.
  none <- ctsem:::ctModelUnlist(list(TDPREDEFFECT = matrix(0, 2, 0), DRIFT = diag(1)),
    c("TDPREDEFFECT", "DRIFT"))
  expect_equal(nrow(none), 1L)
  expect_false(anyNA(none$matrix))
})

test_that("summary of a julia fit whose first latent is a trend labels every row", {
  skip_without_julia()
  # The trend has no equilibrium, so its asymptotic intercept is NaN, and it
  # is the first cell of asymCINT.
  model <- suppressWarnings(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = c("trend", "eta"), LAMBDA = diag(2),
    DRIFT = matrix(c(0, 0, 0, "auto"), 2, 2),
    DIFFUSION = matrix(c(0, 0, 0, "diff"), 2, 2),
    T0VAR = matrix(c(0, 0, 0, "t0v"), 2, 2),
    CINT = matrix(c("slope||FALSE", 0), 2, 1),
    T0MEANS = matrix(c("start||FALSE", 0), 2, 1),
    MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = matrix(c("e1", 0, 0, "e2"), 2, 2)))
  set.seed(3)
  data <- do.call(rbind, lapply(1:10, function(i) {
    eta <- numeric(8)
    for (k in 2:8) eta[k] <- 0.6 * eta[k - 1] + stats::rnorm(1, 0, 0.5)
    data.frame(id = i, time = 0:7, Y1 = 1 + 0.3 * (0:7) + stats::rnorm(8, 0, 0.2),
      Y2 = eta + stats::rnorm(8, 0, 0.2))
  }))
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    cores = 1, verbose = 0)))
  pm <- summary(fit)$parmatrices
  expect_false(anyNA(pm$matrix))
  expect_false(anyNA(pm$row))
  expect_false(anyNA(pm$col))
  asym <- pm[pm$matrix %in% "asymCINT", ]
  expect_equal(asym$row, 1:2)
  expect_true(is.na(asym$Mean[1]))
  expect_true(is.finite(asym$Mean[2]))
  # The columns filled after it are on their own cells: the fixed auto effect
  # of 0 has no spread.
  drift <- pm[pm$matrix %in% "DRIFT", ]
  expect_equal(nrow(drift), 4L)
  fixed <- drift$row == 1 & drift$col == 1
  expect_equal(drift$Mean[fixed], 0)
  if (!is.null(drift$sd)) expect_equal(drift$sd[fixed], 0)
  expect_true(drift$Mean[drift$row == 2 & drift$col == 2] < 0)
})

test_that("ctTIpredEffects reports a julia fit's own TI predictor effect (parmatrices=TRUE)", {
  skip_without_julia()
  # .summary_model() gives 'group' (TIpred 1) an effect on B1 only, and B1 is
  # the CINT[1,1] cell with the model's default meanscale=10 transform
  # (10*param), so the effect on CINT[1,1] is analytically 10*coefficient*tipred
  # -- checked exactly below, not just "runs without error".
  model <- .summary_model()
  data <- .summary_data()
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE))
  npar <- max(c(spec$parameter_table$parnumber, spec$ti_effects$coefficient), na.rm = TRUE)
  raw <- rep(0.1, npar)
  fit <- .summary_pointfit(spec, model, raw, "julia")

  b1parnum <- spec$parameter_table$parnumber[spec$parameter_table$param %in% "B1"][1]
  coefrow <- spec$ti_effects[spec$ti_effects$parameter == b1parnum, ]
  expect_equal(nrow(coefrow), 1L)
  coefval <- raw[coefrow$coefficient]

  res <- suppressMessages(ctTIpredEffects(fit, parmatrices = TRUE,
    whichpars = "CINT", nsubjects = 5, whichTIpreds = 1))

  expect_named(res, c("y", "x"))
  expect_equal(dim(res$y), c(5L, 2L, 3L))
  expect_equal(dimnames(res$y)[[2]], c("CINT[1,1]", "CINT[2,1]"))
  expected <- 10 * (raw[b1parnum] + coefval * res$x[, 1])
  expect_equal(unname(res$y[, "CINT[1,1]", "Quantile0.5"]), unname(expected))
  # B2 has no TI-predictor effect in this model, so it does not move with the
  # covariate at all.
  expect_equal(unname(res$y[, "CINT[2,1]", "Quantile0.5"]),
    rep(10 * raw[spec$parameter_table$parnumber[spec$parameter_table$param %in% "B2"][1]], 5))
})

test_that("ctTIpredEffects reports a julia fit's own TI predictor effect (parmatrices=FALSE)", {
  skip_without_julia()
  model <- .summary_model()
  data <- .summary_data()
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE))
  npar <- max(c(spec$parameter_table$parnumber, spec$ti_effects$coefficient), na.rm = TRUE)
  raw <- rep(0.1, npar)
  fit <- .summary_pointfit(spec, model, raw, "julia")

  b1parnum <- spec$parameter_table$parnumber[spec$parameter_table$param %in% "B1"][1]
  coefrow <- spec$ti_effects[spec$ti_effects$parameter == b1parnum, ]
  coefval <- raw[coefrow$coefficient]

  abs <- suppressMessages(ctTIpredEffects(fit, parmatrices = FALSE,
    whichpars = b1parnum, nsubjects = 4, whichTIpreds = 1))
  expected <- 10 * (raw[b1parnum] + coefval * abs$x[, 1])
  expect_equal(unname(abs$y[, 1, "Quantile0.5"]), unname(expected))

  # returndifference=TRUE subtracts the no-effect (population) value, leaving
  # exactly the covariate's own contribution.
  diff <- suppressMessages(ctTIpredEffects(fit, parmatrices = FALSE,
    whichpars = b1parnum, nsubjects = 4, whichTIpreds = 1, returndifference = TRUE))
  expect_equal(unname(diff$y[, 1, "Quantile0.5"]), unname(10 * coefval * diff$x[, 1]))
})

test_that("ctTIpredEffects on a julia fit still explains a model with no TI predictors", {
  skip_without_julia()
  nopred <- suppressWarnings(ctModel(type = "ct", n.latent = 1,
    LAMBDA = matrix(1), MANIFESTVAR = matrix(.5)))
  data <- data.frame(id = rep(1:3, each = 2), time = rep(c(0, 1), 3),
    Y1 = stats::rnorm(6))
  spec <- suppressMessages(ctFit(data, nopred, backend = "julia", fit = FALSE))
  fit <- .summary_pointfit(spec, nopred, rep(0.1, 3), "julia")

  expect_error(ctTIpredEffects(fit), "no time independent predictors")
})

test_that("the constrain step's values do not depend on its blocks of draws", {
  skip_without_julia()
  # Random initial means, intercepts and drift, and two predictors acting on
  # overlapping parameters: every displaced read the constrain step makes.
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 2, LAMBDA = diag(2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1), T0VAR = diag(2),
    T0MEANS = c("t0a||TRUE", "t0b||TRUE"), CINT = c("B1||TRUE", "B2||TRUE"),
    DRIFT = matrix(c("auto1", "cross21||TRUE", "cross21||TRUE", "auto2"), 2, 2,
      byrow = TRUE),
    DIFFUSION = diag(c(.2, .15)),
    n.TIpred = 2, TIpredNames = c("group", "age"), tipredDefault = FALSE))
  model$pars$group_effect[model$pars$param == "B1"] <- TRUE
  model$pars$age_effect[model$pars$param %in% c("B1", "t0b", "auto2")] <- TRUE
  data <- .summary_data()
  data$age <- rep(stats::rnorm(12), each = 4)
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE))
  npar <- .ctBackendNpar(spec)
  fit <- .summary_pointfit(spec, model, rep(0.1, npar), "julia")
  set.seed(11)
  draws <- matrix(stats::rnorm(37 * npar, 0, .3), 37, npar)

  real <- .ctBackendParMatricesFlat
  calls <- 0L
  local_mocked_bindings(.ctBackendParMatricesFlat = function(...) {
    calls <<- calls + 1L
    real(...)
  })
  whole <- .ctBackendConstrain(fit, draws)
  expect_equal(calls, 4L)
  expect_equal(ncol(whole$tipreds), 4L)
  # Two or three draws a block: 19 blocks for the quadrature's five nodes and
  # 13 for each of the four-set reads (two predictors, two initial means), the
  # last block short.
  calls <- 0L
  local_mocked_bindings(.ctBackendStackBytes = function() 14 * 8 * npar)
  blocked <- .ctBackendConstrain(fit, draws)
  expect_equal(calls, 1L + 19L + 13L + 13L)
  expect_identical(blocked, whole)
})

test_that("a Julia model with no state-dependent cells summarises", {
  skip_without_julia()
  skip_without_julia()
  # Regression: the engine used to return the state-dependent cells as vectors
  # from the layout call, and JuliaConnectoR *hangs* -- not errors -- marshalling
  # a zero-length one. A linear model with no random effects has no such cells,
  # which makes the simplest possible model the one that deadlocked.
  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = matrix(1, 1, 1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diff", 1, 1),
    MANIFESTVAR = matrix("mvar", 1, 1), MANIFESTMEANS = matrix("mmean||FALSE", 1, 1),
    T0VAR = matrix("t0v", 1, 1), T0MEANS = matrix(0, 1, 1), CINT = matrix(0, 1, 1)))
  data <- data.frame(id = rep(1:6, each = 4), time = rep(c(0, .5, 1.2, 2), 6),
    Y1 = stats::rnorm(24, 0, .5))
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE))
  fit <- .summary_pointfit(spec, model, rep(0.1, 5), "julia")

  matrices <- ctBackendParMatrices(fit)
  expect_equal(nrow(attr(matrices, "stateDependent")), 0L)
  expect_equal(dim(matrices$DRIFT), c(1L, 1L))
  expect_true(matrices$DRIFT[1, 1] < 0)
})

test_that("state-dependent cells are named and follow the state they are given", {
  skip_without_julia()
  model <- .summary_model()
  data <- .summary_data()
  # Augmented by name: compared with stan, or about carrier states, and 'auto' takes laplace for this model's random DRIFT.
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE,
    intoverpop = "augmented"))
  npar <- max(c(spec$parameter_table$parnumber, spec$ti_effects$coefficient), na.rm = TRUE)
  set.seed(8)
  raw <- stats::rnorm(npar, 0, .3)
  fit <- .summary_pointfit(spec, model, raw, "julia")

  at_default <- ctBackendParMatrices(fit)
  statedep <- attr(at_default, "stateDependent")
  # This model's DRIFT and CINT are individually varying, which is implemented
  # as a state dependence on the augmented carrier states -- so the cells must
  # be reported as conditional rather than as constants.
  expect_true(nrow(statedep) > 0)
  expect_true(all(c("DRIFT", "CINT") %in% statedep$matrix))

  augmented <- ctBackendParMatrices(fit, trim = FALSE)
  expect_equal(nrow(augmented$DRIFT), spec$nlatent_augmented)
  expect_equal(nrow(at_default$DRIFT), spec$nlatent)

  moved <- ctBackendParMatrices(fit, filterstate = rep(1, spec$nlatent_augmented))
  expect_false(isTRUE(all.equal(at_default$DRIFT, moved$DRIFT)))
  # A cell with no state dependence must not move.
  expect_equal(at_default$LAMBDA, moved$LAMBDA)
})

test_that("on the default route a random DRIFT effect is not reported as state dependence", {
  skip_without_julia()
  model <- .summary_model()
  data <- .summary_data()
  # The same model on its default route, laplace: the random effects are
  # coordinates of the parameter vector rather than carrier states, so no cell
  # depends on where the processes are and the reported DRIFT is the
  # population one, with its varying cross effect at the population mean.
  spec <- suppressMessages(ctFit(data, model, backend = "julia", fit = FALSE))
  expect_false(is.null(spec$laplace))
  set.seed(8)
  raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .3)
  fit <- .summary_pointfit(spec, model, raw, "julia")
  at_default <- ctBackendParMatrices(fit)
  statedep <- attr(at_default, "stateDependent")
  expect_true(is.null(statedep) || nrow(statedep) == 0L)
  expect_equal(nrow(at_default$DRIFT), 2L)
  tab <- spec$parameter_table
  cross <- tab$parnumber[tab$matrix == "DRIFT" & tab$row == 2 & tab$col == 1]
  expect_equal(unname(at_default$DRIFT[2, 1]), raw[cross])
  moved <- ctBackendParMatrices(fit, filterstate = c(1, 1))
  expect_equal(at_default$DRIFT, moved$DRIFT)
})

# J9/F1: `ctsem_parameter_matrices` (summary_matrices.jl) is an independent,
# hand-written copy of "apply predict, then td, then update, in that order"
# -- the same block that drifted from the filter's own row 1 three times
# (kalman_filters.jl, state_sampling.jl). It is currently correct, but nothing
# ties its group order to the filter's, so a future change to one would not
# fail anything. This is the model the review report itself probed: PARS is
# in the predict group and MANIFESTVAR reads it, so this can only agree if
# predict runs before update.
#
# This test is deliberately built to fail if the summary path's group order
# regresses: reordering `apply_complex_transforms_at_indices!` in
# `ctsem_parameter_matrices` (e.g. update before predict) makes MANIFESTVAR
# read PARS before it is materialized from `state`, which is the same
# UNSET_PARAMETER-sentinel failure mode the filter's row 1 bug had -- not a
# silent near-miss.
test_that("ctBackendParMatrices runs predict before update, so an update-group cell sees a predict-group value", {
  skip_without_julia()

  t0 <- 1.5
  pars_val <- 0.4

  .m <- function(manifestvar) suppressWarnings(ctModel(
    type = "ct",
    LAMBDA = diag(1),
    PARS = matrix("mvp||TRUE", 1, 1),
    DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix("diffusion", 1, 1),
    MANIFESTVAR = matrix(manifestvar, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1),
    T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix(t0, 1, 1)))

  model <- .m("PARS[1,1]")
  set.seed(11)
  dat <- data.frame(id = 1:8, time = 0, Y1 = stats::rnorm(8, t0, 1))
  # Augmented by name: the filter state passed below carries PARS as a
  # carrier, and 'auto' takes laplace for a varying parameter in MANIFESTVAR.
  spec <- suppressMessages(ctFit(dat, model, backend = "julia", fit = FALSE,
    intoverpop = "augmented"))
  npar <- max(spec$parameter_table$parnumber, na.rm = TRUE)
  fit <- .summary_pointfit(spec, model, rep(-0.5, npar), "julia")

  # `state` is given directly here (bypassing the raw-to-state materialization
  # ctFit's optimizer would do), so MANIFESTVAR's value depends only on
  # whether the predict group (which writes PARS from state[2]) ran before
  # the update group (which reads PARS[1,1] into MANIFESTVAR) -- exactly the
  # ordering this function must get right.
  matrices <- ctBackendParMatrices(fit, filterstate = c(t0, pars_val))
  expect_equal(unname(matrices$MANIFESTVAR[1, 1]), pars_val, tolerance = 1e-10)

  # And it has to actually move with PARS, or a bug that just returned a
  # constant would pass the check above too.
  other <- ctBackendParMatrices(fit, filterstate = c(t0, pars_val * 3))
  expect_false(isTRUE(all.equal(unname(matrices$MANIFESTVAR[1, 1]),
    unname(other$MANIFESTVAR[1, 1]))))
})

test_that("on the default route a varying PARS read by MANIFESTVAR reports its value", {
  skip_without_julia()
  .m <- function(manifestvar) suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), PARS = matrix("mvp||TRUE", 1, 1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diffusion", 1, 1),
    MANIFESTVAR = matrix(manifestvar, 1, 1), MANIFESTMEANS = matrix(0, 1, 1),
    T0VAR = matrix(1, 1, 1), T0MEANS = matrix(1.5, 1, 1)))
  model <- .m("PARS[1,1]")
  set.seed(11)
  dat <- data.frame(id = 1:8, time = 0, Y1 = stats::rnorm(8, 1.5, 1))
  # Laplace, where the varying PARS is an ordinary coordinate rather than a
  # carrier state: MANIFESTVAR has to report the value that coordinate holds.
  spec <- suppressMessages(ctFit(dat, model, backend = "julia", fit = FALSE))
  expect_false(is.null(spec$laplace))
  tab <- spec$parameter_table
  mvp <- tab$parnumber[tab$matrix == "PARS"][1]
  raw <- rep(-0.5, ctsem:::.ctBackendNpar(spec))
  raw[mvp] <- 0.4
  matrices <- ctBackendParMatrices(.summary_pointfit(spec, model, raw, "julia"))
  expect_equal(unname(matrices$MANIFESTVAR[1, 1]), 0.4, tolerance = 1e-10)
  raw[mvp] <- 1.2
  other <- ctBackendParMatrices(.summary_pointfit(spec, model, raw, "julia"))
  expect_equal(unname(other$MANIFESTVAR[1, 1]), 1.2, tolerance = 1e-10)
})

test_that("summary reports fixed effects and system matrices, with intervals only when earned", {
  skip_without_julia()
  set.seed(5)
  data <- do.call(rbind, lapply(1:30, function(i) data.frame(id = i,
    time = c(0, .5, 1.5, 2.4, 3.5), Y1 = stats::rnorm(5, 0, .5),
    Y2 = stats::rnorm(5, 0, .5))))
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 2, LAMBDA = diag(2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1), CINT = matrix(0, 2, 1),
    DRIFT = matrix(c("auto1", "cross12", "cross21", "auto2"), 2, 2, byrow = TRUE)))
  # Cholesky covariances: fitted to noise the diffusion loses rank, and since
  # 2026-11-08 a correlation construction holds its correlation at 0.999
  # (R/ctCorBound.R), where the wall's curvature gives it an interval. Under
  # Cholesky the loss of rank is the second diagonal running to zero along a
  # ray flat below, which is what this asks about.
  model$covmattransform <- "cholesky"
  # The fixture at a maximum, -207.019, which the default fit reached from
  # five seeds of five (2026-11-08); `test-ctFitProfile.R` profiles it.
  #
  # One diffusion diagonal is on a flat ray there: its raw coordinate sits far
  # out on its transform (about -4.6), and the log likelihood moves along the
  # direction by far less than the bar of 1.92. The curvature along
  # such a ray is a residue of the transform's own derivative rather than a
  # property of the model and the data -- how small it reads depends on how
  # far out the fit walked -- which is why the diagnosis is not left to an
  # eigenvalue: `.ctOptimFlatDirectionScreen()` lets the eigenvalue pick
  # candidates and the likelihood decide, against the likelihood-ratio bound.
  # It warns twice, about the flat ray by name -- the Hessian repair and the
  # identifiability report -- which is the finding checked field by field below.
  #
  # Started at the -207.019 maximum, since which maximum a start reaches is
  # the optimiser's business and this is about the report.
  fitted <- suppressWarnings(suppressMessages(ctFit(data, model,
    backend = "julia", verbose = 0,
    inits = c(-1.09, 8.17, -4.34, 0.34, -0.91, -0.54, -4.62, -1.07, -0.04, -1.22))))
  expect_equal(fitted$estimate$loglik, -207.019, tolerance = 1e-3)
  expect_identical(fitted$uncertainty$certification$status, "certified")
  # estonly: ctFit() finishes with ctOptimUncertainty() as the Stan path does,
  # and the first assertions are about the point-estimate-only fit -- the one
  # whose summary must not print an interval it has not earned. Started at the
  # maximum, so it is the same point.
  fit <- suppressMessages(ctFit(data, model, backend = "julia", verbose = 0,
    inits = fitted$estimate$raw, optimcontrol = list(estonly = TRUE)))

  point <- summary(fit)
  expect_s3_class(point, "summary.ctStanFit")
  expect_equal(nrow(point$popmeans), length(fit$estimate$raw))
  expect_identical(colnames(point$popmeans), "mean")
  # DIFFUSION and T0VAR are parameterisation, not result, and are dropped.
  expect_false(any(c("DIFFUSION", "T0VAR") %in% point$parmatrices$matrix))
  expect_true(all(c("DRIFT", "DIFFUSIONcov", "T0cov", "dtDRIFT") %in%
      point$parmatrices$matrix))
  expect_true(grepl("point estimates only", point$uncertaintyNote))
  expect_null(point$nsamples)

  # A summary must not print a zero-width interval as if it were an interval.
  expect_false("2.5%" %in% colnames(point$parmatrices))

  uncertain <- suppressWarnings(suppressMessages(
    ctOptimUncertainty(fit, uncertainty = "hessian", finishsamples = 100, verbose = 0)))
  interval <- summary(uncertain)
  expect_identical(colnames(interval$popmeans),
    c("mean", "sd", "2.5%", "50%", "97.5%"))
  # A single parameter's median under the normal draws is the estimate, so
  # the 50% column holds it: what the point-estimate summary reports.
  expect_equal(interval$popmeans[, "50%"], point$popmeans[, "mean"])
  expect_identical(colnames(interval$parmatrices)[4:8],
    c("Mean", "sd", "2.5%", "50%", "97.5%"))
  # The system matrices' cells that are single parameters too.
  drift <- interval$parmatrices$matrix == "DRIFT"
  expect_equal(interval$parmatrices[drift, "50%"],
    point$parmatrices$Mean[point$parmatrices$matrix == "DRIFT"])
  # `ndraws`, not `nsamples`: an optimised fit never sampled, and reporting a
  # sample count for uncertainty draws read as MCMC output.
  expect_equal(interval$ndraws, 100)
  expect_null(interval$nsamples)
  # The intervals come from the draws, so they must have width -- except along
  # a direction the data does not determine, which is not inverted at all and
  # so contributes none. This model, fitted to noise, drives its second
  # diffusion diagonal onto the boundary and gives exactly one such direction.
  # The covariance used to floor that eigenvalue at `ridge` instead, which put
  # a standard error of 1e4 on the coordinate and, through the draws, an
  # interval of [-1, 1] on a correlation estimated at -1 -- width invented by
  # the ridge.
  #
  # NA rather than zero, which is what this asserted before. A zero-width
  # interval is still an interval to read, and on a coordinate that only
  # partly lies in the flat direction the same projection gives a *small*
  # width instead of none -- measured elsewhere as sd 0.009 and z 65.3 on a
  # correlation whose profile likelihood is bit-identical from 0.60 to 0.998.
  # There is no width that reports that honestly, so none is reported; the
  # note and `fit$uncertainty$intervalcheck` say which coordinates and why.
  flat <- uncertain$identifiability$parameters
  expect_length(flat, 1L)
  widths <- stats::setNames(interval$popmeans[, "97.5%"] -
      interval$popmeans[, "2.5%"], rownames(interval$popmeans))
  expect_true(all(widths[setdiff(names(widths), flat)] > 0))
  expect_true(is.na(unname(widths[flat])))
  expect_true(is.na(interval$popmeans[flat, "sd"]))
  expect_equal(uncertain$uncertainty$intervalcheck$unidentified, flat)
  # And that it was dropped because the likelihood was measured flat along it,
  # not because an eigenvalue happened to underflow at this stopping point.
  # Without this a future change could restore the old accident and the
  # assertions above would still pass.
  measured <- uncertain$uncertainty$details$flatdirections
  expect_equal(measured$n, 1L)
  expect_lt(max(measured$change), measured$bar)
  # Walked by the engine (`_ctsem_flat_walk`), once, as the finish walks the
  # same directions, rather than again in R.
  expect_true(isTRUE(measured$walked))
  # And the reader is told, in the note that is always there rather than in a
  # section that comes and goes.
  expect_match(interval$uncertaintyNote, "No curvature at the estimate along")
  expect_match(interval$uncertaintyNote, flat, fixed = TRUE)

  expect_output(print(interval), "System Matrices")
  expect_output(print(interval), "Fixed-effects")
})

test_that("a default julia fit carries uncertainty, as an optimized Stan fit does", {
  skip_without_julia()
  set.seed(5)
  data <- do.call(rbind, lapply(1:30, function(i) data.frame(id = i,
    time = c(0, .5, 1.5, 2.4, 3.5), Y1 = stats::rnorm(5, 0, .5),
    Y2 = stats::rnorm(5, 0, .5))))
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 2, LAMBDA = diag(2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1), CINT = matrix(0, 2, 1),
    DRIFT = matrix(c("auto1", "cross12", "cross21", "auto2"), 2, 2, byrow = TRUE)))
  # No optimcontrol: the point of this test is what a user gets by default.
  fit <- suppressWarnings(suppressMessages(
    ctFit(data, model, backend = "julia", verbose = 0,
      optimcontrol = list(finishsamples = 50))))

  expect_equal(nrow(fit$estimate$rawposterior), 50L)
  # The curvature's normal, with the normal check made beside it and recorded.
  expect_equal(fit$uncertainty$settings$method, "hessian")
  expect_false(is.null(fit$uncertainty$details$normalcheck))
  expect_true(all(is.finite(fit$estimate$se)))

  out <- summary(fit, parmatrices = FALSE)
  expect_identical(colnames(out$popmeans),
    c("mean", "sd", "2.5%", "50%", "97.5%"))
  expect_false(is.null(out$residCovStd))
  expect_false(is.null(out$logposterior))
  # The filter output summary() reads for that is cached at fit time, as the
  # Only the prior prediction errors are cached now, not a whole filter pass:
  # every summary that reads one reads exactly `errprior`, and on the julia
  # backend the rest is a bridge transfer rather than a memory cost.
  expect_false(is.null(fit$priorerrors))
  expect_null(fit$kalman)
  expect_equal(dim(fit$priorerrors), dim(ctsem:::.ctFitObservedY(fit)))
  # The narrow path must agree with the filter it replaces, exactly. An
  # off-by-one in the prior/updated/smoothed stacking would otherwise show up
  # only as a quietly wrong residual covariance.
  full <- suppressMessages(ctKalmanArray(fit, pointest = TRUE))
  expect_equal(as.numeric(fit$priorerrors), as.numeric(full$errprior))
  # Every intercept is fixed, so nothing varies and there is no random effect
  # for the residuals to be conditional on.
  expect_null(attr(fit$priorerrors, "conditioning"))
  expect_null(out$residCovStdConditioning)
})

# An actual OU process, so the variance parameters sit in the interior. Fitting
# a continuous-time process model to white noise drives DIFFUSION to its zero
# boundary, which is the right answer for that data but a poor place to check
# that a summary reports transformed values.
.summary_ou_data <- function() {
  set.seed(11)
  times <- c(0, .5, 1, 1.7, 2.5, 3.4)
  drift <- -0.8
  diffusion <- 0.5
  do.call(rbind, lapply(seq_len(40), function(i) {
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
}

test_that("summary reports transformed values, not the raw parameters", {
  skip_without_julia()
  data <- .summary_ou_data()
  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = matrix(1, 1, 1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diff", 1, 1),
    MANIFESTVAR = matrix("mvar", 1, 1), MANIFESTMEANS = matrix("mmean||FALSE", 1, 1),
    T0VAR = matrix("t0v", 1, 1), T0MEANS = matrix(0, 1, 1), CINT = matrix(0, 1, 1)))
  fit <- suppressMessages(ctFit(data, model, backend = "julia", verbose = 0,
    optimcontrol = list(estonly = TRUE)))

  popmeans <- summary(fit)$popmeans
  expect_identical(rownames(popmeans), c("drift", "diff", "mvar", "mmean", "t0v"))
  # The transform is what makes these summaries worth having: drift is
  # -log1p_exp(raw), so it is negative whatever the raw value is, and the
  # variance parameters are positive. A summary that reported the raw vector
  # would fail both.
  expect_true(popmeans["drift", "mean"] < 0)
  expect_true(all(popmeans[c("diff", "mvar", "t0v"), "mean"] > 0))
  expect_false(isTRUE(all.equal(as.numeric(popmeans[, "mean"]), fit$estimate$raw)))
  # And it is the value the engine actually put in the matrix.
  expect_equal(popmeans["drift", "mean"], ctBackendParMatrices(fit)$DRIFT[1, 1])
})

test_that("ctSummaryMatrices and ctDiscretePars work on backend fits", {
  skip_without_julia()
  set.seed(5)
  data <- do.call(rbind, lapply(1:30, function(i) data.frame(id = i,
    time = c(0, .5, 1.5, 2.4, 3.5), Y1 = stats::rnorm(5, 0, .5),
    Y2 = stats::rnorm(5, 0, .5))))
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 2, LAMBDA = diag(2),
    MANIFESTVAR = diag(c(.1, .1)), MANIFESTMEANS = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1), CINT = matrix(0, 2, 1),
    DRIFT = matrix(c("auto1", "cross12", "cross21", "auto2"), 2, 2, byrow = TRUE)))
  # Fitted to noise, its diffusion correlation ends on its bound, and says so.
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    verbose = 0, optimcontrol = list(estonly = TRUE))))

  matrices <- ctSummaryMatrices(fit)
  expect_true(all(c("DRIFT", "DIFFUSIONcov", "T0cov", "asymDIFFUSIONcov", "dtDRIFT") %in%
      names(matrices)))
  expect_identical(dimnames(matrices$DRIFT), list(model$latentNames, model$latentNames))
  # MANIFESTVAR is dropped in favour of MANIFESTcov, as for Stan fits.
  expect_null(matrices$MANIFESTVAR)
  # The default calcfunc is the median over samples; with one sample it is that
  # sample, so this must equal the engine's own matrix rather than merely being
  # the right shape.
  expect_equal(unname(matrices$DRIFT), unname(ctBackendParMatrices(fit)$DRIFT),
    tolerance = 1e-10)

  discrete <- ctDiscretePars(fit, times = c(0, 1, 2))
  expect_equal(dim(discrete), c(1L, 1L, 3L, 2L, 2L))
  # A zero time interval is the identity: the regression of a process on itself
  # at no elapsed time.
  expect_equal(unname(drop(discrete[1, 1, 1, , ])), diag(2), tolerance = 1e-10)

  uncertain <- suppressWarnings(suppressMessages(
    ctOptimUncertainty(fit, uncertainty = "hessian", finishsamples = 60, verbose = 0)))
  sampled <- ctDiscretePars(uncertain, times = c(0, 1), nsamples = 20)
  expect_equal(dim(sampled)[1], 20L)
})

test_that("ctExtract returns pop_* arrays sized by the posterior", {
  skip_without_julia()
  data <- .summary_ou_data()
  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = matrix(1, 1, 1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diff", 1, 1),
    MANIFESTVAR = matrix("mvar", 1, 1), MANIFESTMEANS = matrix("mmean||FALSE", 1, 1),
    T0VAR = matrix("t0v", 1, 1), T0MEANS = matrix(0, 1, 1), CINT = matrix(0, 1, 1)))
  fit <- suppressMessages(ctFit(data, model, backend = "julia", verbose = 0,
    optimcontrol = list(estonly = TRUE)))

  point <- ctExtract(fit)
  expect_equal(dim(point$pop_DRIFT), c(1L, 1L, 1L))

  uncertain <- suppressWarnings(suppressMessages(
    ctOptimUncertainty(fit, uncertainty = "hessian", finishsamples = 100, verbose = 0)))
  posterior <- ctExtract(uncertain)
  expect_equal(dim(posterior$pop_DRIFT), c(100L, 1L, 1L))
  expect_equal(dim(posterior$popmeans), c(100L, 5L))
  expect_equal(dim(posterior$rawpars), c(100L, 5L))
  # Subsampling is honoured rather than ignored.
  expect_equal(dim(ctExtract(uncertain, nsamples = 25)$pop_DRIFT), c(25L, 1L, 1L))
})

test_that("a draw whose population covariance does not factor is left out", {
  skip_without_julia()
  # A normal approximation's draw far past the correlation bound: its
  # covariance is positive definite in exact arithmetic and rounds to singular.
  # One such draw in 1000 stopped ctPredictTIP() on the dynamic systems
  # tutorial's fit, at correlation coordinates of 11.
  fit <- ctsemtestfit
  draws <- ctsem:::.ctBackendRawSamples(fit)[1:4, , drop = FALSE]
  draws[2, grep("^rawcor_", ctsem:::.ctFitRawParNames(fit))] <- 40
  fit$estimate$rawposterior <- draws

  extract <- evaluate_promise(ctExtract(fit, subjectMatrices = TRUE))
  expect_true(any(grepl("25% of samples inadmissable", extract$messages)))
  expect_equal(unname(extract$result$rawpars), unname(draws[-2, ]))
  expect_equal(dim(extract$result$subj_DRIFT)[1], 3L)

  pars <- evaluate_promise(ctSubjectPars(fit, pointest = FALSE))
  expect_true(any(grepl("25% of samples inadmissable", pars$messages)))
  expect_equal(dim(pars$result)[1], 3L)
  expect_true(all(is.finite(pars$result)))
})

test_that("subject values at draws are those at each draw's modes", {
  skip_without_julia()
  # Each subject's values at a draw are linearised about the estimate and
  # checked against the modes at the draw. Over this fit's 1000 posterior
  # draws a subject's values move by up to 12, where the linearisation alone
  # was off by 7 (0.4 at the five draws here); its effects are Gaussian and
  # integrated by the filter, so the values at a draw are exact.
  fit <- ctsemtestfit
  pars <- ctSubjectPars(fit, pointest = FALSE, nsamples = 5,
    uncertainty = "population")
  draws <- ctsem:::.ctBackendRawSamples(fit)
  keep <- unique(round(seq(1, nrow(draws), length.out = 5)))
  exact <- vapply(keep, function(k) {
    at <- fit
    at$estimate$raw <- draws[k, ]
    at$estimate$rawposterior <- NULL
    ctSubjectPars(at)[1, , ]
  }, matrix(0, dim(pars)[2], dim(pars)[3]))
  exact <- aperm(exact, c(3, 1, 2))
  # The modes re-solved at the fit's own estimate, for the tests after this.
  invisible(ctSubjectPars(fit))
  expect_equal(unname(pars), unname(exact), tolerance = 1e-6)

  # The linearisation alone, which the check replaces.
  spec <- ctsem:::.ctBackendSpec(fit)
  module <- ctsem:::.ctJuliaModule(spec$project)
  objective <- ctsem:::.ctJuliaObjective(fit,
    layer = !ctsem:::.ctBackendHybridReports(spec))
  linear <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_subject_values(
    objective, ctsem:::.ctJuliaPut(as.matrix(draws[keep, , drop = FALSE])),
    ctsem:::.ctJuliaNumericVector(fit$estimate$raw), ti_effects = FALSE,
    tolerance = Inf))
  checked <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_subject_values(
    objective, ctsem:::.ctJuliaPut(as.matrix(draws[keep, , drop = FALSE])),
    ctsem:::.ctJuliaNumericVector(fit$estimate$raw), ti_effects = FALSE))
  expect_gt(max(abs(as.numeric(linear) - as.numeric(checked))), 0.1)
})

test_that("the Stan summary path is unchanged by the shared refactor", {
  skip_without_julia()
  # ctSummaryMatrices.ctStanFit and ctDiscretePars now route through shared
  # helpers; this is the regression guard that they still work for Stan fits.
  matrices <- ctSummaryMatrices(ctstantestfit)
  expect_true(all(c("DRIFT", "DIFFUSIONcov", "T0cov", "dtDRIFT") %in% names(matrices)))
  expect_equal(dim(matrices$DRIFT),
    rep(length(ctstantestfit$ctstanmodel$latentNames), 2))
  # The population, named by parameter, and the matrices at the estimate, as
  # on julia: the estimate's popsd is the summary's mode.
  popsd <- summary(ctstantestfit)$popsd
  expect_equal(dimnames(matrices$popcov), list(rownames(popsd), rownames(popsd)))
  expect_equal(unname(diag(matrices$rawpopcorr)), rep(1, nrow(popsd)))
  expect_equal(dim(matrices$estimate$DRIFT), dim(matrices$DRIFT))
  expect_true(all(is.finite(matrices$estimate$DRIFT)))
  expect_equal(dimnames(matrices$estimate$rawpopcorr), dimnames(matrices$popcov))
  # Stan simulates popcov at each point, so the estimate has none, and two
  # calls agree.
  expect_null(matrices$estimate$popcov)
  expect_identical(suppressMessages(ctSummaryMatrices(ctstantestfit)), matrices)

  discrete <- ctDiscretePars(ctstantestfit, times = c(0, 1), nsamples = 10)
  expect_equal(dim(discrete)[3], 2L)
  expect_equal(unname(drop(discrete[1, 1, 1, , ])),
    diag(length(ctstantestfit$ctstanmodel$latentNames)), tolerance = 1e-10)
})

# The constrain step asks the engine for the value of a handful of parameter
# cells, several times over -- five nodes of a Gauss-Hermite quadrature per
# random-effect level, two more per TI predictor. It used to ask for *every*
# cell each time and keep the two it wanted, which was ~97% waste on a bridge
# that moves about 1 MB/s: 3.7 s of a 16.7 s fit, transferring 3.3 MB to use
# 66 KB of it. `ctsem_parameter_matrices(rows = ...)` selects engine-side now.
#
# The risk in that change is an off-by-one in the flat position arithmetic,
# which would not error -- it would return a neighbouring cell's value and be
# visible only as a wrong number in a summary. So the test is that selecting
# engine-side gives bit-for-bit what selecting in R off the full array gives.
test_that("engine-side cell selection returns exactly what full transfer did", {
  skip_without_julia()
  set.seed(11)
  data <- do.call(rbind, lapply(1:15, function(i)
    data.frame(id = i, time = 0:5, Y1 = cumsum(stats::rnorm(6)) * .5)))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1))))
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    cores = 1, optimcontrol = list(finishsamples = 20))))

  cells <- ctsem:::.ctBackendFreeParameterCells(fit)
  layout <- ctsem:::.ctBackendSummaryLayout(fit)
  samples <- ctsem:::.ctBackendRawSamples(fit)
  full <- ctsem:::.ctBackendParMatricesFlat(fit, t(samples))

  # Every cell, and then a scattered subset -- a contiguous one would pass even
  # if the offsets were wrong by a constant.
  for (selection in list(cells, cells[c(2L, 5L), , drop = FALSE],
    cells[rev(seq_len(nrow(cells))), , drop = FALSE])) {
    expect_equal(
      ctsem:::.ctBackendPopCellValues(fit, samples, selection, layout),
      ctsem:::.ctBackendPopCellsFromFlat(full, selection, layout))
  }

  # And the narrowing is real, not just harmless.
  narrow <- ctsem:::.ctBackendParMatricesFlat(fit, t(samples),
    rows = ctsem:::.ctBackendCellPositions(cells[2L, , drop = FALSE], layout))
  expect_equal(nrow(narrow), 1L)
  expect_lt(nrow(narrow), nrow(full))
})

# A coordinate with no curvature reaches the reader through the summary tables,
# not through the diagnostics object, so the mapping from raw coordinate names
# to table row names is the part that has to be right. The two vocabularies
# differ by a prefix and, on a multilevel Laplace fit, by the level: the raw
# vector says `popsd_a.study` where the section is `popsd.study` and the row is
# `a`.
test_that("no-width coordinates are matched to the rows that report them", {
  expect_equal(
    ctsem:::.ctBackendNoWidthRows("popsd_diff_eta1",
      c("drift_eta1", "diff_eta1"), "popsd_"),
    c(FALSE, TRUE))
  expect_equal(
    ctsem:::.ctBackendNoWidthRows("rawcor_diff_eta1__drift_eta1",
      c("diff_eta1__drift_eta1"), "rawcor_"),
    TRUE)
  # The level travels on the raw name and in the section heading, so it has to
  # be put back before the comparison or a multilevel fit would match nothing.
  expect_equal(
    ctsem:::.ctBackendNoWidthRows("popsd_a.study", "a", "popsd_", "study"),
    TRUE)
  expect_equal(
    ctsem:::.ctBackendNoWidthRows("popsd_a.subject", "a", "popsd_", "study"),
    FALSE)
  # A model parameter is spelled the same way in both, so no prefix.
  expect_equal(ctsem:::.ctBackendNoWidthRows("lambda", c("lambda", "drift"), ""),
    c(TRUE, FALSE))
  expect_equal(ctsem:::.ctBackendNoWidthRows(character(), c("a", "b"), "popsd_"),
    c(FALSE, FALSE))
})

test_that("marking a row blanks its width and keeps its estimate", {
  table <- data.frame(mean = c(0.6, -0.4), sd = c(0.009, 0.02),
    `2.5%` = c(0.579, -0.44), `50%` = c(0.597, -0.4),
    `97.5%` = c(0.614, -0.36), z = c(65.3, -20),
    row.names = c("diff_eta1__drift_eta1", "drift_eta1"), check.names = FALSE)
  marked <- ctsem:::.ctBackendMarkNoWidth(table, c(TRUE, FALSE))
  # The point value stays (mean and median): an arbitrary point on the ridge,
  # but what the optimiser returned, and there is nothing else to print. The
  # sd, the interval and the z are the ones claiming something the data does
  # not say.
  expect_equal(marked$mean, c(0.6, -0.4))
  expect_equal(marked[["50%"]], c(0.597, -0.4))
  expect_true(all(is.na(unlist(marked[1, c("sd", "2.5%", "97.5%", "z")]))))
  # And the identified row is untouched, column for column.
  expect_equal(marked[2, ], table[2, ])
  # Nothing flagged, nothing changed.
  expect_equal(ctsem:::.ctBackendMarkNoWidth(table, c(FALSE, FALSE)), table)
})

test_that("a fit's note says where the check found the normal wrong, or the fit jumped", {
  note <- ctsem:::.ctUncertaintyCheckNote
  fit <- list(uncertainty = list(settings = list(method = "hessian"),
    details = list(normalcheck = list(directions = matrix(0, 3, 0)))))
  expect_null(note(fit))
  fit$uncertainty$details$normalcheck$directions <- matrix(1, 3, 2)
  expect_match(note(fit), "not normal in 2 directions", fixed = TRUE)
  # A jump's intervals are the Laplace curvature where it jumps, and the jump
  # says what a check there would.
  fit$laplace$jump <- list(units = 1L)
  expect_match(note(fit), "Laplace approximation jumps", fixed = TRUE)
  # Refined, the intervals and their check are the hybrid's, which does not
  # jump there.
  fit$laplace$correction <- list(applied = TRUE, draws = "redrawn")
  expect_match(note(fit), "not normal in 2 directions", fixed = TRUE)
  fit$laplace$correction$draws <- "recentred"
  expect_match(note(fit), "Laplace approximation jumps", fixed = TRUE)
  fit$uncertainty$details$normalcheck <- NULL
  # Only the curvature's normal gets the note: 'checked' samples what it finds.
  fit$uncertainty$settings$method <- "checked"
  expect_null(note(fit))
})

# A population summary's T0cov is all of the initial variation in the latent
# states: T0VAR plus the population covariance of the random T0MEANS (Charles,
# 2026-11-07). The augmented route's engine places that block in T0cov; on the
# Laplace route the engine's T0cov is T0VAR alone, the floor
# T0VARredundancies() leaves, and the summaries add the block
# (.ctBackendT0MeansPopulation()). The engine's own T0cov -- a subject's, the
# filter's -- stays the residual.

.t0cov_model <- function(...) {
  suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = c("eta1", "eta2"), LAMBDA = diag(2), MANIFESTVAR = diag(.2, 2),
    CINT = matrix(0, 2, 1), ...))
}

# Engine-side ingredients for an independent statement of the block: each
# level's raw covariance from `ctsem_laplace_popcov`, and the T0MEANS cells'
# slopes in their raw parameters by central differences (exact for their
# affine transforms).
.t0cov_expected <- function(fit, raw) {
  spec <- fit$model_spec
  module <- ctsem:::.ctJuliaModule(spec$project)
  objective <- ctsem:::.ctJuliaObjective(fit)
  tab <- spec$parameter_table
  t0 <- tab$parnumber[tab$matrix == "T0MEANS" & tab$row <= 2 & !is.na(tab$parnumber)]
  slope <- matrix(0, 2, length(t0))
  for (j in seq_along(t0)) {
    step <- replace(numeric(length(raw)), t0[j], 1e-3)
    slope[, j] <- (ctBackendParMatrices(fit, raw = raw + step)$T0MEANS -
      ctBackendParMatrices(fit, raw = raw - step)$T0MEANS) / 2e-3
  }
  block <- matrix(0, 2, 2)
  for (l in seq_along(spec$laplace$levels)) {
    level <- spec$laplace$levels[[l]]
    cov <- as.matrix(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_popcov(
      objective, ctsem:::.ctJuliaNumericVector(raw), as.integer(l))))
    at <- match(t0, level$re_index)
    present <- which(!is.na(at))
    block <- block + slope[, present, drop = FALSE] %*%
      cov[at[present], at[present], drop = FALSE] %*% t(slope[, present, drop = FALSE])
  }
  block
}

test_that("T0cov adds every level's random T0MEANS covariance on the Laplace route", {
  skip_without_julia()
  model <- .t0cov_model(id = c("id", "study"))
  set.seed(4)
  data <- data.frame(id = rep(1:8, each = 4), study = rep(1:2, each = 16),
    time = rep(0:3, 8), Y1 = stats::rnorm(32), Y2 = stats::rnorm(32))
  spec <- suppressMessages(ctFit(data, model, backend = "julia",
    intoverpop = "laplace", fit = FALSE))
  expect_length(spec$laplace$levels, 2L)
  raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .4)
  fit <- .summary_pointfit(spec, model, raw, "julia")

  engine <- unname(ctBackendParMatrices(fit)$T0cov)
  # The engine's is the residual: the floor on the T0VAR cells the random
  # T0MEANS make redundant.
  expect_equal(engine, diag(1e-6, 2), tolerance = 1e-8)
  reported <- unname(ctSummaryMatrices(fit)$T0cov)
  expect_equal(reported, engine + .t0cov_expected(fit, raw), tolerance = 1e-6)
  # summary() collapses the same arrays.
  pm <- summary(fit)$parmatrices
  rows <- pm[pm$matrix == "T0cov", ]
  expect_equal(rows$Mean[rows$row == 1 & rows$col == 2], reported[1, 2],
    tolerance = 1e-3)
  # And a subject's T0cov is still the residual, or a filter would count the
  # block twice.
  sm <- ctExtract(fit, subjectMatrices = TRUE)$subj_T0cov
  expect_equal(unname(sm[1, 1, , ]), engine, tolerance = 1e-8)

  # A draw whose population covariance is not finite -- one far along an
  # unidentified correlation, past where the 'z' construction's exponential
  # overflows -- reports NA there and leaves the others alone. It made eigen()
  # stop the whole fit.
  level <- spec$laplace$levels[[1]]
  far <- raw
  far[level$cor_index] <- rep_len(c(1000, -1000, 1000, 1000, -1000, 1000),
    length(level$cor_index))
  draws <- rbind(raw, far, raw)
  layout <- ctsem:::.ctBackendSummaryLayout(fit)
  flat <- ctsem:::.ctBackendParMatricesFlat(fit, t(draws))
  popcov <- ctsem:::.ctBackendRawPopCovMatrix(layout, flat,
    ctsem:::.ctBackendPopulationLevels(spec)[[1]]$matrix)
  expect_false(all(is.finite(popcov[2, , ])))
  block <- ctsem:::.ctBackendT0MeansPopulation(fit,
    ctsem:::.ctBackendRawFull(fit, draws), layout, flat)
  expect_true(all(is.na(block[2, , ])))
  expect_true(all(is.finite(block[c(1, 3), , ])))
  expect_equal(block[1, , ], block[3, , ])
  expect_equal(block[1, , ], .t0cov_expected(fit, raw), tolerance = 1e-6)
})

# The population of the varying parameters is read under 3.11.1's names --
# rawpopcov, rawpopcorr, popcov, popsd -- each level's with its name after a
# dot, never as a `pop_` matrix of the model; and ctSummaryMatrices() gives the
# matrices at the estimate beside the draws' summary.
test_that("ctExtract and ctSummaryMatrices give each level's population under 3.11.1's names", {
  skip_without_julia()
  model <- .t0cov_model(id = c("id", "study"))
  set.seed(4)
  data <- data.frame(id = rep(1:8, each = 4), study = rep(1:2, each = 16),
    time = rep(0:3, 8), Y1 = stats::rnorm(32), Y2 = stats::rnorm(32))
  spec <- suppressMessages(ctFit(data, model, backend = "julia",
    intoverpop = "laplace", fit = FALSE))
  raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .4)
  fit <- .summary_pointfit(spec, model, raw, "julia")
  e <- ctExtract(fit)
  expect_false(any(startsWith(names(e), "pop_rawpopcov")))
  # Two levels, so no plain name for `$` to match a level's by prefix.
  expect_null(e[["rawpopcov"]])
  module <- ctsem:::.ctJuliaModule(spec$project)
  objective <- ctsem:::.ctJuliaObjective(fit)
  for (l in 1:2) {
    level <- spec$laplace$levels[[l]]
    suffix <- paste0(".", level$name)
    names <- ctsem:::.ctBackendParamLabel(level$param, level$re_index)
    rawcov <- e[[paste0("rawpopcov", suffix)]]
    expect_equal(dimnames(rawcov), list(NULL, names, names))
    expect_equal(unname(rawcov[1, , ]), as.matrix(ctsem:::.ctBackendJuliaValue(
      module$ctsem_laplace_popcov(objective, ctsem:::.ctJuliaNumericVector(raw),
        as.integer(l)))), tolerance = 1e-10)
    expect_equal(e[[paste0("rawpopcorr", suffix)]][1, , ],
      stats::cov2cor(rawcov[1, , ]), tolerance = 1e-10)
    # popcov: summary()'s popsd with the raw correlations.
    sds <- e[[paste0("popsd", suffix)]][1, ]
    expect_equal(e[[paste0("popcov", suffix)]][1, , ],
      e[[paste0("rawpopcorr", suffix)]][1, , ] * outer(sds, sds), tolerance = 1e-10)
  }
  expect_equal(unname(e$popsd.id[1, ]),
    unname(ctsem:::.ctBackendConstrained(fit)$randomeffectlevels[[1]]$popsd[1, ]))

  m <- ctSummaryMatrices(fit)
  expect_equal(m$popcov.id, e$popcov.id[1, , ])
  expect_equal(m$rawpopcorr.study, e$rawpopcorr.study[1, , ])
  # A point fit's summary is its estimate.
  expect_equal(m$estimate$T0cov, m$T0cov)
  expect_equal(m$estimate$popcov.study, m$popcov.study)
  # The T0MEANS block of the natural-scale covariance, summed over the levels,
  # is what T0cov adds to the floor: the T0MEANS transforms are affine.
  t0 <- c("T0m_eta1", "T0m_eta2")
  expect_equal(unname(m$T0cov - diag(1e-6, 2)),
    unname(m$popcov.id[t0, t0] + m$popcov.study[t0, t0]), tolerance = 1e-8)
})

test_that("T0cov is unchanged without random T0MEANS, and on the augmented route", {
  skip_without_julia()
  set.seed(5)
  data <- data.frame(id = rep(1:10, each = 4), time = rep(0:3, 10),
    Y1 = stats::rnorm(40), Y2 = stats::rnorm(40))
  same <- function(model, route) {
    spec <- suppressMessages(ctFit(data, model, backend = "julia",
      intoverpop = route, fit = FALSE))
    fit <- .summary_pointfit(spec, model,
      stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .4), "julia")
    expect_null(ctsem:::.ctBackendConstrained(fit)$t0population)
    reported <- unname(ctSummaryMatrices(fit)$T0cov)
    # The augmented engine's T0cov has the carriers' rows too.
    expect_equal(reported, unname(ctBackendParMatrices(fit)$T0cov[1:2, 1:2]),
      tolerance = 1e-10)
    reported
  }
  # Random intercepts on the manifests only: T0VAR is free and is all of it.
  same(.t0cov_model(T0MEANS = c("t0a||FALSE", "t0b||FALSE")), "laplace")
  # The augmented engine's T0cov holds the block already, above the floor.
  expect_true(all(diag(same(.t0cov_model(), "augmented")) > 1e-3))
})

test_that("the residuals' note names random effects only where the model has them", {
  skip_without_julia()
  set.seed(5)
  data <- data.frame(id = rep(1:10, each = 4), time = rep(0:3, 10),
    Y1 = stats::rnorm(40), Y2 = stats::rnorm(40))
  note <- function(model, route) {
    spec <- suppressMessages(ctFit(data, model, backend = "julia",
      intoverpop = route, fit = FALSE))
    fit <- .summary_pointfit(spec, model,
      numeric(ctsem:::.ctBackendNpar(spec)), "julia")
    ctsem:::.ctFitResidualConditioning(fit)
  }
  # Free intercepts vary by default: carried as states, or each subject's
  # estimated from their whole record.
  expect_match(note(.t0cov_model(), "augmented"), "carried as states")
  expect_match(note(.t0cov_model(), "laplace"), "whole record")
  # Nothing varies (the book's N = 1 wearable model printed the first note).
  fixed <- .t0cov_model(T0MEANS = c("t0a||FALSE", "t0b||FALSE"),
    MANIFESTMEANS = c("mm1||FALSE", "mm2||FALSE"))
  expect_null(note(fixed, "augmented"))
  expect_null(note(fixed, "auto"))
})

test_that("an RI-CLPM reports the same T0cov on the Laplace and augmented routes", {
  skip_without_julia()
  set.seed(11)
  times <- 0:7
  discrete <- expm::expm(matrix(c(-.5, .2, .1, -.4), 2, 2))
  data <- do.call(rbind, lapply(seq_len(80), function(i) {
    intercept <- stats::rnorm(2, 0, c(1, .7))
    state <- stats::rnorm(2, 0, c(.8, .6))
    y <- matrix(NA, length(times), 2)
    for (t in seq_along(times)) {
      if (t > 1) state <- discrete %*% state + stats::rnorm(2, 0, sqrt(.3))
      y[t, ] <- intercept + state + stats::rnorm(2, 0, sqrt(.2))
    }
    data.frame(id = i, time = times, Y1 = y[, 1], Y2 = y[, 2])
  }))
  model <- .t0cov_model()
  t0cov <- lapply(c(laplace = "laplace", augmented = "augmented"), function(route) {
    # Every warning a fit and its summaries give, kept to be read below.
    warned <- character()
    keep <- function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
    fit <- withCallingHandlers(suppressMessages(ctFit(data, model,
      backend = "julia", intoverpop = route, verbose = 0, cores = 2)), warning = keep)
    s <- withCallingHandlers(summary(fit), warning = keep)
    estimate <- withCallingHandlers(ctSummaryMatrices(fit)$estimate, warning = keep)
    # At the estimate, so the comparison is of the two optima.
    fit$estimate$rawposterior <- NULL
    fit$transformedpars <- NULL
    T0cov <- withCallingHandlers(ctSummaryMatrices(fit)$T0cov, warning = keep)
    point <- withCallingHandlers(summary(fit), warning = keep)
    list(loglik = fit$estimate$loglik, warned = warned, T0cov = T0cov,
      estimate = estimate, summary = s, point = point)
  })
  # The estimate beside the draws: the 50% of each drift parameter, whose
  # median it is, and the same as the matrices of the fit without its draws.
  for (route in names(t0cov)) {
    estimate <- t0cov[[route]]$estimate
    pm <- t0cov[[route]]$summary$parmatrices
    drift <- pm[pm$matrix == "DRIFT", ]
    expect_equal(drift[["50%"]], estimate$DRIFT[cbind(drift$row, drift$col)],
      tolerance = 1e-3, label = route)
    expect_equal(estimate$T0cov, t0cov[[route]]$T0cov, tolerance = 1e-8, label = route)
    popsd <- t0cov[[route]]$point$popsd
    expect_equal(unname(sqrt(diag(estimate$popcov))[rownames(popsd)]),
      unname(popsd[, "mean"]), tolerance = 1e-3, label = route)
  }
  # The initial means' block of the random-effects covariance at the estimate
  # is T0cov there, the floor aside: one quantity, read two ways.
  t0 <- c("T0m_eta1", "T0m_eta2")
  expect_equal(unname(t0cov$laplace$estimate$T0cov - diag(1e-6, 2)),
    unname(t0cov$laplace$estimate$popcov[t0, t0]), tolerance = 1e-8)
  # A plain fit of a model with random T0MEANS, its summary and its matrices
  # warn of nothing from R itself: the block's draws were once filled from a
  # zero-row matrix, "non-empty data for zero-extent matrix", twice a fit.
  for (route in names(t0cov)) {
    expect_false(any(grepl("zero-extent", t0cov[[route]]$warned)), label = route)
  }
  expect_equal(t0cov$laplace$loglik, t0cov$augmented$loglik, tolerance = 1e-5)
  expect_true(all(diag(t0cov$laplace$T0cov) > .1))
  expect_equal(t0cov$laplace$T0cov, t0cov$augmented$T0cov, tolerance = 1e-3)
})

# Two processes with correlated system noise and initial states, simulated by
# hand (ctGenerate's draw stream moves), one time unit a step.
.covcor_data <- function() {
  set.seed(11)
  noise <- t(chol(.25 * matrix(c(1, .5, .5, 1), 2)))
  initial <- t(chol(matrix(c(1, .6, .6, 1), 2)))
  rows <- list()
  for (i in 1:40) {
    x <- c(initial %*% stats::rnorm(2))
    for (t in 1:8) {
      if (t > 1) x <- .6 * x + c(noise %*% stats::rnorm(2))
      y <- x + stats::rnorm(2, 0, .3)
      rows[[length(rows) + 1L]] <- data.frame(id = i, time = t - 1,
        Y1 = y[1], Y2 = y[2])
    }
  }
  do.call(rbind, rows)
}

test_that("the summaries give each covariance's correlations over the draws", {
  skip_without_julia()
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 2, LAMBDA = diag(2),
    DRIFT = matrix(c("a1", 0, 0, "a2"), 2, 2),
    DIFFUSION = matrix(c("d11", "d21", 0, "d22"), 2, 2),
    T0VAR = matrix(c("t11", "t21", 0, "t22"), 2, 2),
    MANIFESTVAR = diag(.3, 2), MANIFESTMEANS = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1), CINT = matrix(0, 2, 1)))
  fit <- suppressWarnings(suppressMessages(ctFit(.covcor_data(), model,
    backend = "julia", verbose = 0, cores = 2)))
  e <- ctExtract(fit)
  expect_gt(dim(e$pop_DIFFUSIONcov)[1L], 50L)
  correlation <- function(cov) cov[, 2, 1] / sqrt(cov[, 1, 1] * cov[, 2, 2])

  # Each draw's correlation, then the mean: cov2cor of the mean covariance is
  # no draw's correlation. For two processes under 'z' the off-diagonal
  # parameter is the correlation's Fisher z, an answer by another route.
  m <- suppressMessages(ctSummaryMatrices(fit, calcfunc = mean,
    calcfuncargs = list()))
  expect_equal(m$DIFFUSIONcor[2, 1], mean(correlation(e$pop_DIFFUSIONcov)),
    tolerance = 1e-10)
  expect_equal(m$DIFFUSIONcor[2, 1], mean(tanh(e$pop_DIFFUSION[, 2, 1])),
    tolerance = 1e-8)
  expect_equal(m$T0cor[2, 1], mean(tanh(e$pop_T0VAR[, 2, 1])), tolerance = 1e-8)
  expect_equal(unname(diag(m$DIFFUSIONcor)), c(1, 1))
  expect_identical(dimnames(m$DIFFUSIONcor), list(model$latentNames,
    model$latentNames))
  expect_equal(m$MANIFESTcor[2, 1], 0)
  expect_true(!is.null(m$asymDIFFUSIONcor))

  s <- summary(fit, digits = 12, residualcov = FALSE)
  rows <- s$parmatrices[s$parmatrices$matrix %in% "DIFFUSIONcor", ]
  expect_equal(nrow(rows), 1L)
  expect_equal(c(rows$row, rows$col), c(2, 1))
  expect_equal(rows[["2.5%"]], unname(stats::quantile(
    correlation(e$pop_DIFFUSIONcov), .025)), tolerance = 1e-8)
  # popmeans keeps the parameter, and the note says where its correlation is.
  expect_equal(s$popmeans["d21", "mean"], mean(e$pop_DIFFUSION[, 2, 1]),
    tolerance = 1e-8)
  expect_match(s$popNote, "parameters (d21, t21) are not correlations", fixed = TRUE)
  expect_match(s$popNote, "T0cor, DIFFUSIONcor under System Matrices", fixed = TRUE)
})

# The same rule for a quantity computed from several coordinates: its
# gradient's share of the directions left out, `.ctBackendNoWidthValues()`.
test_that("a computed quantity has no width where it moves along a flat direction", {
  at <- c(0.4, -0.3, 1.1)
  step <- 1e-3
  raw <- matrix(at, 6, 3, byrow = TRUE) + step * rbind(diag(3), -diag(3))
  values <- cbind(own = exp(raw[, 1]), product = exp(raw[, 1] + raw[, 2]),
    ratio = exp(raw[, 1] - raw[, 2]), other = raw[, 3]^2, fixed = 1,
    # What a covariance's zero cell does under rounding, along each coordinate.
    rounding = c(1, -1, 1, -1, 1, 1) * 1e-17, missing = NaN)
  # Coordinates one and two are identified by their sum alone.
  flat <- cbind(c(1, -1, 0) / sqrt(2))
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, flat),
    c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
  # A coordinate's own transform has the coordinate's share.
  tilted <- cbind(c(sqrt(2e-3), 0, sqrt(1 - 2e-3)))
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, tilted, bar = 1.9e-3)[1], TRUE)
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, tilted, bar = 2.1e-3)[1], FALSE)
  expect_equal(ctsem:::.ctBackendNoWidthValues(values, matrix(0, 3, 0)),
    rep(FALSE, 7))
  expect_false(ctsem:::.ctBackendNoWidthValues(NULL, flat))
})

# System Matrices printed an interval for a parameter whose own row in the
# population means said it had none. With the loading, the process sd and the
# initial sd all free, multiplying the loading by c and dividing both sds by c
# leaves the likelihood as it is, so exactly the cells that change under that
# have no width, and the others keep theirs.
test_that("System Matrices give no interval for what the data do not identify", {
  skip_without_julia()
  set.seed(2)
  data <- do.call(rbind, lapply(1:40, function(i) {
    x <- stats::rnorm(1)
    for (t in 2:8) x[t] <- .6 * x[t - 1] + stats::rnorm(1, 0, .8)
    data.frame(id = i, time = 0:7, Y1 = .5 + x + stats::rnorm(8, 0, .4))
  }))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", n.latent = 1,
    n.manifest = 1, LAMBDA = matrix("lambda"), DRIFT = matrix("auto"),
    MANIFESTMEANS = matrix("mm||FALSE"), CINT = matrix(0), T0MEANS = matrix(0))))
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    inits = c(1, 0, 0, 0, 0, 0), optimcontrol = list(finishsamples = 100))))
  named <- fit$uncertainty$intervalcheck$unidentified
  expect_setequal(named, c("lambda", "diff_eta1", "T0var_eta1"))

  out <- summary(fit)
  expect_setequal(rownames(out$popmeans)[is.na(out$popmeans$sd)], named)
  cells <- out$parmatrices
  scaled <- c("LAMBDA", "DIFFUSIONcov", "T0cov", "asymDIFFUSIONcov")
  expect_setequal(cells$matrix[is.na(cells$sd)], scaled)
  expect_true(all(is.na(cells[cells$matrix %in% scaled, c("2.5%", "97.5%")])))
  # The point values stay, and so do the widths of what the scale leaves alone.
  expect_true(all(is.finite(cells$Mean)))
  for (matrix in c("DRIFT", "dtDRIFT", "MANIFESTcov", "MANIFESTMEANS"))
    expect_gt(cells$sd[cells$matrix == matrix], 0)
  expect_match(out$parmatNote, "parameters the data do not identify")

  # The stored fit reports the same with no engine.
  local_mocked_bindings(.ctJuliaCall = function(...) stop("engine called"),
    .ctJuliaModule = function(...) stop("engine called"), .package = "ctsem")
  expect_equal(summary(fit)$parmatrices, cells)
  # One made before the directions were kept still blanks the parameters' own
  # cells.
  fit$transformedpars$displaced <- NULL
  fit$uncertainty$intervalcheck$directions <- NULL
  older <- summary(fit)$parmatrices
  expect_setequal(older$matrix[is.na(older$sd)], "LAMBDA")
})
