# ctFitUpdate() rebuilds a fit from its own call: the arguments it was made
# with, the model it was given and the data it was fitted to, or new data. Two
# ways that goes wrong without anything erroring, which is why most of what
# follows compares the rebuilt object against the original rather than only
# checking that a call returns:
#
#   * the call is replayed with a value that means something different from
#     what the fit ran with -- `priors = TRUE` for a julia fit made under
#     `'randomCorr'` is a prior on every coordinate, a different estimator, and
#     the refit would have moved to it without a word;
#   * a field of the updated fit is left describing the old data while the one
#     beside it describes the new.

suppressWarnings(suppressPackageStartupMessages(library(ctsem)))

.quietly <- function(expr) suppressWarnings(suppressMessages(expr))

# The warning for the deprecated `iter`/`chains`/`control` spellings is said
# once per session, so a test that asserts it is not drawn has to start from a
# session where it has not been.
.local_fresh_sample_deprecation <- function(env = parent.frame()) {
  flag <- ctsem:::.ct_sample_deprecation
  said <- flag$said
  flag$said <- NULL
  withr::defer(flag$said <- said, envir = env)
}

# Stan ------------------------------------------------------------------------
#
# `ctstantestfit` is optimised, so `refit = FALSE` rebuilds its data without
# fitting -- a second or two, and no compilation.
#
# What an update should rebuild is what ctFit() builds now from the call the
# fit was made with (R/ctdataupdate.R), not the stored fit's own `$standata`,
# whose layout is whatever the format was when the fixture was last saved.
.stan_rebuilt <- function() .quietly(ctFit(ctsemtestdat,
  ctstantestfit$ctstanmodelbase, priors = TRUE, fit = FALSE, backend = 'stan'))

test_that("a stan fit updates without refitting, unchanged and without warnings", {
  .local_fresh_sample_deprecation()
  updated <- NULL
  # The replayed `iter`, `chains` and `control` hold what the fit resolved
  # them to, and passed back as arguments they read as the deprecated
  # spellings -- a warning at a caller who never used them.
  suppressMessages(expect_no_warning(
    updated <- ctFitUpdate(ctstantestfit, refit = FALSE)))
  expect_s3_class(updated, "ctStanFit")
  rebuilt <- .stan_rebuilt()
  expect_equal(updated$standata, rebuilt$standata)
  expect_equal(updated$data, rebuilt$data)
})

test_that("replacement data is used, and the old data is not rebuilt first", {
  long <- ctsem:::.ctFitLongData(ctstantestfit)
  kept <- unique(long$id)[1:3]
  # `length(data==1)` was TRUE for any data set, so the old data was rebuilt on
  # every call and thrown away whenever new data came with it.
  testthat::local_mocked_bindings(standatatolong = function(...)
    stop("the old data was rebuilt"), .package = "ctsem")
  updated <- suppressMessages(ctFitUpdate(ctstantestfit,
    data = long[long$id %in% kept, ], refit = FALSE))
  expect_equal(updated$standata$nsubjects, 3L)
  # `$data` is `$standata` as a user reads it, and has to follow it.
  expect_equal(updated$data$nsubjects, 3L)
  observed <- updated$standata$Y
  observed[observed == 99999] <- NA
  expect_equal(updated$data$Y, observed)
})

test_that("an update keeps the subject ids the fit was given", {
  # As if the fit had been made with ids 101 to 130: they are recorded in the
  # id map and nowhere else. An update that rebuilt its data with the internal
  # 1:N ids replaced the map, and every subject was renamed.
  fit <- ctstantestfit
  fit$standata$idmap$original <- fit$standata$idmap$original + 100
  updated <- suppressMessages(ctFitUpdate(fit, refit = FALSE))
  expect_equal(updated$standata$idmap, fit$standata$idmap)
})

test_that("a fit saved by ctsem 3.11.1 is updated with its own arguments", {
  # 3.11.1 kept the call in `$args` itself rather than in `$args$input`, and
  # had no `backend`, `poprank` or `sampleControl`. It did have `vb`, which
  # every fit it made carries and ctFit() now refuses by name. With no
  # `backend` it is replayed on stan, which made it, not on today's default.
  v3111 <- c("stanmodeltext", "iter", "intoverstates", "binomial", "fit",
    "intoverpop", "sameInitialTimes", "stationary", "plot", "derrind",
    "optimize", "optimcontrol", "nlcontrol", "nopriors", "priors", "chains",
    "cores", "inits", "compileArgs", "forcerecompile", "saveCompile",
    "savescores", "savesubjectmatrices", "saveComplexPars", "gendata",
    "control", "verbose", "datavars")
  old <- ctstantestfit
  old$args <- c(ctstantestfit$args$input[v3111], list(vb = FALSE))
  expect_true(isTRUE(old$args$priors))

  updated <- suppressMessages(ctFitUpdate(old, refit = FALSE))
  # Replayed at their defaults, the priors this fit was estimated with would
  # be gone from the data it is evaluated against.
  expect_equal(updated$standata$priors, ctstantestfit$standata$priors)
  expect_equal(updated$standata, .stan_rebuilt()$standata)
})

# ctFit() sets a model up for one subject without random effects and with
# T0VAR fixed. An update with one subject was set up so, and read the fit's
# estimates as that smaller model's parameters: predictions from neither
# model, and no error. The subject's predictions are those it gets beside
# another.
.one_and_two <- function(fit, long, ids, ...) {
  one <- .quietly(ctFitUpdate(fit, data = long[long$id %in% ids[1], ], refit = FALSE))
  two <- .quietly(ctFitUpdate(fit, data = long[long$id %in% ids[1:2], ], refit = FALSE))
  predict <- function(f) .quietly(ctPredict(f, subjects = ids[1], ...))$value
  list(one = one, two = two, predicted = list(predict(one), predict(two)))
}

test_that("one subject updates under the fitted model, as it predicts beside another", {
  long <- ctsem:::.ctFitLongData(ctstantestfit)
  got <- .one_and_two(ctstantestfit, long, unique(long$id), timestep = 'asdata')
  expect_equal(got$one$standata$nsubjects, 1L)
  expect_equal(got$one$standata$nindvarying, ctstantestfit$standata$nindvarying)
  expect_equal(got$predicted[[1]], got$predicted[[2]])
})

test_that("an update that keeps the estimates keeps their backend", {
  expect_error(suppressMessages(ctFitUpdate(ctstantestfit, backend = "julia")),
    "refit=TRUE")
})

# Refusals that need no julia session --------------------------------------

test_that("a julia fit with nested ids keeps its group ids, and refits", {
  skip_without_julia()
  # A fit's long data are rebuilt from `standata`, which holds the subject's id
  # and not the ids of the levels above it: a refit of a model with nested ids
  # stopped at "Grouping id column 'study' not found in the data", and the
  # sampler's variational start with it. Ids that are not 1:N, so the group
  # ids are read through the subjects' own ids.
  data <- withr::with_seed(4, do.call(rbind, lapply(seq_len(12L), function(i) {
    data.frame(id = paste0("p", 100L + i), study = paste0("s", (i - 1L) %/% 4L + 1L),
      time = 0:4, Y1 = stats::rnorm(1) + stats::rnorm(5, 0, 0.5))
  })))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    id = c("id", "study"), time = "time")))
  model$pars$indvarying <- ifelse(model$pars$matrix %in% "MANIFESTMEANS",
    "id,study", FALSE)
  fit <- .quietly(ctFit(data, model, backend = "julia", cores = 1,
    optimcontrol = list(estonly = TRUE)))
  long <- as.data.frame(ctsem:::.ctFitLongData(fit))
  expect_true("study" %in% names(long))
  expect_equal(as.character(long$study),
    data$study[match(as.character(long$id), data$id)])
  refitted <- .quietly(ctFitUpdate(fit, refit = TRUE))
  expect_s3_class(refitted, "ctJuliaFit")
  expect_equal(refitted$estimate$loglik, fit$estimate$loglik, tolerance = 1e-3)
})

test_that("a julia fit refuses recompile by name", {
  # `model_spec`, not the class, is what marks a julia fit (.ctFitIsJulia).
  fit <- structure(list(modelbase = ctstantestfit$ctstanmodelbase,
    model_spec = list()), class = c("ctJuliaFit", "ctFit"))
  expect_error(ctFitUpdate(fit, recompile = TRUE), "recompile")
})

test_that("a julia fit without the model it was built from says how to refit", {
  # What a julia fit made before fits carried `$modelbase` looks like
  # to this function. Its `$model` is the prepared form, which ctFit() cannot
  # prepare again, so the only way on is the model the user still has.
  fit <- structure(list(estimate = list(raw = 0), model_spec = list()),
    class = c("ctJuliaFit", "ctFit"))
  expect_error(ctFitUpdate(fit), "ctFit\\(datalong, model, inits = fit\\$estimate\\$raw")
})

# Julia -----------------------------------------------------------------------

# Ids that are not 1:N, so an update that lost them would show.
.update_data <- function(nsub = 10L, tp = 6L) {
  withr::with_seed(11, do.call(rbind, lapply(seq_len(nsub), function(i) {
    intercept <- stats::rnorm(1, 0, 0.8)
    state <- stats::rnorm(1, 0, 0.5)
    y <- numeric(tp)
    for (t in seq_len(tp)) {
      state <- 0.75 * state + stats::rnorm(1, 0, 0.4)
      y[t] <- state + intercept + stats::rnorm(1, 0, 0.3)
    }
    data.frame(id = 100L + i, time = seq_len(tp) - 1, Y1 = y)
  })))
}

.update_model <- function(nonlinear = FALSE) {
  model <- suppressWarnings(suppressMessages(if (nonlinear) {
    ctModel(type = "ct", manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
      PARS = matrix("drift", 1, 1), DRIFT = matrix("PARS[1,1] * (1 + 0.5 * eta1)", 1, 1))
  } else {
    ctModel(type = "ct", manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1))
  }))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[match(TRUE, model$pars$matrix == "MANIFESTMEANS")] <- TRUE
  model
}

# Built once and reused. `optimised` takes every default but the prior, which
# is `'randomCorr'`: the scope a replay can mistake for `priors = TRUE`, since
# the logical it is reduced to reads TRUE. `meshed` chooses its substeps per
# row, which it does only where the drift or the noise reads the state
# (`.ctJuliaDynamicsNonlinear()`), so its model's drift does.
.update_fits <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    data <- .update_data()
    model <- .update_model()
    optimised <- .quietly(ctFit(data, model, backend = "julia", cores = 1,
      priors = "randomCorr",
      optimcontrol = list(finishsamples = 20)))
    sampled <- .quietly(ctFit(data, model, backend = "julia", cores = 1,
      sample = TRUE, sampleControl = list(chains = 1, draws = 25)))
    meshed <- .quietly(ctFit(data, .update_model(nonlinear = TRUE), backend = "julia",
      cores = 1, nlcontrol = list(maxtimestep = "auto"),
      optimcontrol = list(finishsamples = 20)))
    cached <<- list(optimised = optimised, sampled = sampled, meshed = meshed)
    cached
  }
})

test_that("a julia fit carries the model it was given", {
  skip_without_julia()
  fits <- .update_fits()
  for (k in names(fits)) {
    fit <- fits[[k]]
    expect_identical(ctsem:::.ctFitBaseModel(fit), .update_model(nonlinear = k == "meshed"))
    # And every reader of the model the fit runs still gets that one. Stored
    # as `$ctstanmodelbase`, the stan fit's name, it was what `fit$ctstanmodel`
    # returned on a julia fit -- `$` matches a unique prefix -- and
    # prediction was re-prepared from the unprepared model.
    expect_null(fit$ctstanmodel)
    expect_identical(ctsem:::.ctFitModelObject(fit), fit$model_spec$model)
  }
  # Which is not the model it was given: handing that back to ctFit() would
  # prepare it a second time.
  expect_gt(nrow(fits$optimised$model$pars), nrow(.update_model()$pars))
})

test_that("a prepared julia model keeps the data frame its accessors read", {
  skip_without_julia()
  data <- .update_data()
  spec <- .quietly(ctFit(data, .update_model(), backend = "julia", fit = FALSE))
  # `ctFit(fit = FALSE)` returns the specification itself, whose `$data` is
  # the long frame; it used to be overwritten with the prepared list.
  expect_s3_class(spec$data, "data.frame")
  expect_equal(unique(spec$data$id), unique(data$id))
  expect_equal(nrow(spec$data), nrow(data))
  expect_identical(ctsem:::.ctFitBaseModel(spec), .update_model())
})

test_that("a julia fit updates without refitting, unchanged", {
  skip_without_julia()
  fit <- .update_fits()$optimised
  updated <- .quietly(ctFitUpdate(fit, refit = FALSE))
  expect_s3_class(updated, "ctJuliaFit")
  expect_identical(names(updated), names(fit))
  # The specification is rebuilt from the call and compared whole. Its prior
  # is where a replayed `priors = TRUE` would show.
  expect_equal(updated$model_spec, fit$model_spec)
  expect_equal(updated$standata, fit$standata)
  expect_equal(updated$data, fit$data)
  expect_identical(updated$model, updated$model_spec$model)
  expect_identical(updated$estimate, fit$estimate)
})

test_that("new data replaces a julia fit's data and keeps its estimates", {
  skip_without_julia()
  fit <- .update_fits()$optimised
  data <- .update_data()
  kept <- c(101L, 104L, 107L)
  updated <- .quietly(ctFitUpdate(fit, data = data[data$id %in% kept, ],
    refit = FALSE))
  # Every description of the data moves together.
  expect_equal(length(updated$model_spec$subject_starts), 3L)
  expect_equal(updated$standata$nsubjects, 3L)
  expect_equal(updated$data$nsubjects, 3L)
  expect_equal(unique(ctsem:::.ctFitLongData(updated)$id), kept)
  expect_equal(ctsem:::.ctFitIdMap(updated)$original, kept)
  expect_identical(updated$estimate, fit$estimate)
  # The summary's residuals are the new data's.
  expect_equal(as.numeric(ctsem:::.ctFitPriorErrors(updated)),
    as.numeric(.quietly(ctKalmanArray(updated))$errprior), tolerance = 1e-6)
  # And the result is a fit the rest of the package can use, by the ids the
  # user knows its subjects by.
  predicted <- .quietly(ctKalman(updated, subjects = kept))
  expect_setequal(unique(as.character(predicted$Subject)), as.character(kept))
})

test_that("one subject updates a julia fit under its model, as beside another", {
  skip_without_julia()
  fit <- .update_fits()$optimised
  data <- .update_data()
  got <- .one_and_two(fit, data, c(103L, 106L), timerange = c(0, 7), timestep = 1)
  expect_equal(ctsem:::.ctBackendNpar(got$one$model_spec), length(fit$estimate$raw))
  expect_equal(got$predicted[[1]], got$predicted[[2]])
})

test_that("ctPredict(newdata) predicts new and cut-short records under the fit", {
  skip_without_julia()
  fit <- .update_fits()$optimised
  data <- .update_data()
  # A fitted subject's own rows as new data are that subject, predicted.
  own <- data[data$id == 104L, ]
  at <- function(k) k[k$Element %in% c('yprior', 'yupd', 'ysmooth'), 'value']
  expect_equal(at(.quietly(ctPredict(fit, newdata = own, timestep = 0.5))),
    at(.quietly(ctPredict(fit, subjects = 104L, timestep = 0.5))))
  # The same record cut short at time 2 and continued to 7, beside a new
  # subject with nothing observed: every subject in newdata by default, the
  # same predictions to time 2, and the population's for the new one.
  cut <- own[own$time <= 2, ]
  cut <- rbind(cut, transform(cut[1, ], time = 7, Y1 = NA))
  blank <- transform(cut, id = 999L, Y1 = NA)
  k <- .quietly(ctPredict(fit, newdata = rbind(cut, blank), timerange = c(0, 7),
    timestep = 0.5))
  expect_setequal(as.character(unique(k$Subject)), c('104', '999'))
  full <- .quietly(ctPredict(fit, newdata = own, timerange = c(0, 7), timestep = 0.5))
  early <- function(k) k[k$Subject == '104' & k$Element == 'yprior' & k$Time <= 2, 'value']
  expect_equal(early(k), early(full))
  population <- .quietly(ctPredict(fit, newdata = blank, timerange = c(0, 7),
    timestep = 0.5, randomEffects = 'population'))
  expect_equal(k[k$Subject == '999' & k$Element == 'ysmooth', 'value'],
    population[population$Element == 'ysmooth', 'value'])
  # And from the fit's draws, through ctKalmanArray.
  draws <- .quietly(ctKalmanArray(fit, newdata = blank, pointest = FALSE, nsamples = 5))
  expect_equal(dim(draws$yprior), c(5L, nrow(blank), 1L))
  expect_true(all(is.finite(draws$yprior)))
})

test_that("a julia refit starts from the estimate and keeps the estimator", {
  skip_without_julia()
  fit <- .update_fits()$optimised
  # Handed the fit itself as inits, so the first stage starts from the
  # estimate and its curvature; a fit given as inits is not kept in the call.
  seen <- list()
  optimise <- ctsem:::.ctJuliaOptimise
  testthat::local_mocked_bindings(.ctJuliaOptimise = function(model_spec, start,
    ..., inverse = NULL) {
    seen[[length(seen) + 1L]] <<- list(start = start, inverse = inverse)
    optimise(model_spec, start, ..., inverse = inverse)
  }, .package = "ctsem")
  refitted <- .quietly(ctFitUpdate(fit, refit = TRUE))
  expect_s3_class(refitted, "ctJuliaFit")
  expect_null(refitted$args$input$inits)
  # The inverse the fit's curvature gives, which the next test checks against
  # a Hessian at the estimate. The shared fit keeps a Hessian taken up to
  # `hessianreuse` standard errors away, which on one CI runner did not
  # factor, and then the inverse of its absolute value is handed.
  raw <- as.numeric(fit$estimate$raw)
  expect_equal(seen[[1L]]$inverse,
    ctsem:::.ctJuliaInverseFromFit(fit, fit$model_spec, length(raw), raw))
  expect_equal(as.numeric(seen[[1L]]$start), raw)
  # Starting values given to the update are the ones used.
  given <- as.numeric(fit$estimate$raw) + 0.05
  seen <- list()
  moved <- .quietly(ctFitUpdate(fit, refit = TRUE, inits = given))
  expect_equal(moved$args$input$inits, given)
  expect_equal(as.numeric(seen[[1L]]$start), given)
  expect_null(seen[[1L]]$inverse)
  # Starting values turn the prior warm-up off, as they do on stan.
  expect_false(isTRUE(refitted$optim$carefulfit))
  # The prior the fit was estimated under, not one on every coordinate.
  expect_identical(refitted$args$input$priorscope, "randomCorr")
  expect_equal(refitted$model_spec$priors, fit$model_spec$priors)
  # Same data, same objective, started at its optimum: each certified within
  # the bar's standard errors of the maximum (`.ctBackendGapSe`), so the two
  # within twice that of each other. A raw tolerance of 1e-6 held only while
  # the bar was a gap of 1e-6; at 0.01 se the refit moved 2e-5.
  expect_lt(ctsem:::.ctBackendHessianDistance(fit$uncertainty$hessian,
    fit$estimate$raw, refitted$estimate$raw), 2 * ctsem:::.ctBackendGapSe)
})

test_that("a julia fit started from another takes its curvature as the first metric", {
  skip_without_julia()
  # A fit of its own with its Hessian at the estimate. The shared fit keeps a
  # Hessian taken up to `hessianreuse` standard errors away, and on one CI
  # runner that Hessian did not factor, so its inverse was NULL.
  fit <- .quietly(ctFit(.update_data(), .update_model(), backend = "julia",
    cores = 1, priors = "randomCorr",
    optimcontrol = list(finishsamples = 20, hessianreuse = 0)))
  raw <- as.numeric(fit$estimate$raw)
  npar <- length(raw)
  expect_equal(as.numeric(fit$uncertainty$evaluated_at), raw)
  H <- fit$uncertainty$hessian
  expect_gt(min(eigen(-(H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values), 0)
  expected <- chol2inv(chol(-(H + t(H)) / 2))
  expect_equal(ctsem:::.ctJuliaInverseFromFit(fit, fit$model_spec, npar, raw),
    expected)
  # Only at the fit's estimate, from a Hessian taken there, on the same
  # parameters.
  expect_null(ctsem:::.ctJuliaInverseFromFit(fit, fit$model_spec, npar, raw + 0.1))
  away <- fit
  away$uncertainty$evaluated_at <- raw + 10 * sqrt(diag(expected))
  expect_null(ctsem:::.ctJuliaInverseFromFit(away, fit$model_spec, npar, raw))
  # A Hessian curved the wrong way along a direction gives the inverse of its
  # absolute value, each curvature floored at the smallest right-way one.
  e <- eigen(-(H + t(H)) / 2, symmetric = TRUE)
  values <- e$values
  values[npar] <- -0.5 * values[npar]
  bent <- fit
  bent$uncertainty$hessian <- -e$vectors %*% (values * t(e$vectors))
  floored <- pmax(abs(values), values[npar - 1L])
  expect_equal(ctsem:::.ctJuliaInverseFromFit(bent, fit$model_spec, npar, raw),
    e$vectors %*% (t(e$vectors) / floored))
  wider <- .update_model()
  wider$pars$indvarying[match(TRUE, wider$pars$matrix == "T0MEANS")] <- TRUE
  spec <- .quietly(ctFit(.update_data(), wider, backend = "julia",
    fit = FALSE))
  n2 <- ctsem:::.ctBackendNpar(spec)
  expect_gt(n2, npar)
  expect_null(ctsem:::.ctJuliaInverseFromFit(fit, spec, n2, numeric(n2)))
  # A model with other parameters as well takes the information of those it
  # shares, where they start at the estimate, and one unit in every direction.
  new <- match(ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), n2),
    ctsem:::.ctBackendRawParameterNames(fit, npar))
  from <- ifelse(is.na(new), 0, raw[new])
  from[1L] <- from[1L] + 0.1
  shared <- setdiff(which(!is.na(new)), 1L)
  information <- diag(n2)
  information[shared, shared] <- information[shared, shared] -
    ((H + t(H)) / 2)[new[shared], new[shared]]
  expect_equal(ctsem:::.ctJuliaInverseFromFit(fit, spec, n2, from), solve(information))
  # What the first stage is handed; the refit itself runs as usual.
  seen <- list()
  optimise <- ctsem:::.ctJuliaOptimise
  testthat::local_mocked_bindings(.ctJuliaOptimise = function(...) {
    seen[[length(seen) + 1L]] <<- list(...)[["inverse"]]
    optimise(...)
  }, .package = "ctsem")
  refit <- .quietly(ctFit(.update_data(), .update_model(), backend = "julia",
    cores = 1, priors = "randomCorr", inits = fit,
    optimcontrol = list(finishsamples = 20)))
  expect_equal(seen[[1L]], expected)
  expect_true(refit$optim$converged)
  expect_lt(ctsem:::.ctBackendHessianDistance(fit$uncertainty$hessian,
    fit$estimate$raw, refit$estimate$raw), 2 * ctsem:::.ctBackendGapSe)
})

test_that("a fit of the same model on the same triangles is a start as it is", {
  skip_without_julia()
  # Two drift and two intercept effects at rank 2. Carried through the level's
  # factor onto other leading effects, the raw loadings change, and a refit
  # that takes the fit's leaders (as the refined fit's rows do) starts at the
  # fit's raw values bit for bit, which its curvature needs.
  nl <- 2L
  drift <- matrix(0, nl, nl)
  diag(drift) <- paste0("dr", 1:nl)
  m <- suppressMessages(ctModel(type = "ct", n.latent = nl, n.manifest = nl,
    LAMBDA = diag(nl), manifestNames = paste0("Y", 1:nl),
    latentNames = paste0("eta", 1:nl), DRIFT = drift,
    DIFFUSION = diag(0.5, nl), MANIFESTVAR = diag(0.3, nl),
    CINT = matrix(paste0("cint", 1:nl), nl, 1), MANIFESTMEANS = matrix(0, nl, 1),
    T0MEANS = matrix(0, nl, 1), T0VAR = diag(1, nl)))
  m$pars$indvarying <- m$pars$matrix %in% c("DRIFT", "CINT") & !is.na(m$pars$param)
  set.seed(1)
  dat <- data.frame(id = rep(1:12, each = 5), time = rep(0:4, 12),
    Y1 = rnorm(60), Y2 = rnorm(60))
  spec <- .quietly(ctFit(dat, m, backend = "julia", fit = FALSE,
    intoverpop = "laplace", poprank = 2, cores = 1L))
  npar <- ctsem:::.ctBackendNpar(spec)
  level <- spec$laplace$levels[[1]]
  expect_true(ctsem:::.ctLoadingLed(spec))
  led <- ctsem:::.ctLoadingLeadersSet(spec,
    list(list(rev(as.character(level$param))[1:2])))
  raw <- stats::rnorm(npar, 0, 0.3)
  fit <- structure(list(model_spec = led, estimate = list(raw = raw)),
    class = c("ctJuliaFit", "ctFit"))
  start <- function(s) suppressMessages(ctsem:::.ctJuliaInitsFromFit(fit, s, npar))
  expect_identical(start(led), raw)
  expect_false(isTRUE(all.equal(start(spec), raw)))
  taken <- ctsem:::.ctJuliaStateTake(spec, ctsem:::.ctJuliaCheckpointState(led),
    ctsem:::.ctJuliaLoadingBlocks(led))
  expect_identical(start(taken), raw)
})

test_that("a sampled julia fit is updated rather than refitted", {
  skip_without_julia()
  fit <- .update_fits()$sampled
  updated <- NULL
  suppressWarnings(suppressMessages(expect_message(
    updated <- ctFitUpdate(fit, refit = TRUE), "not refitted")))
  expect_false(is.null(updated$sample))
  expect_equal(updated$model_spec, fit$model_spec)
  expect_identical(updated$estimate, fit$estimate)
})

test_that("an automatic substep mesh goes with the rows it was chosen for", {
  skip_without_julia()
  fit <- .update_fits()$meshed
  # One substep count per row, which a specification built fresh from the
  # call does not have: the fit chose it at its estimate.
  expect_true(is.integer(fit$model_spec$max_timestep))
  expect_length(fit$model_spec$max_timestep, length(fit$model_spec$times))

  same <- .quietly(ctFitUpdate(fit, refit = FALSE))
  expect_equal(same$model_spec, fit$model_spec)

  data <- .update_data()
  fewer <- .quietly(ctFitUpdate(fit, data = data[data$id %in% c(102L, 105L), ],
    refit = FALSE))
  expect_true(is.integer(fewer$model_spec$max_timestep))
  expect_length(fewer$model_spec$max_timestep, length(fewer$model_spec$times))
})

test_that("a julia fit keeps its estimates on its own backend", {
  skip_without_julia()
  fit <- .update_fits()$optimised
  expect_error(.quietly(ctFitUpdate(fit, refit = FALSE, backend = "stan")),
    "refit=TRUE")
})
