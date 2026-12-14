suppressWarnings(suppressPackageStartupMessages(library(ctsem)))

test_that("ctStanFit remains an alias for ctFit", {
  expect_identical(ctStanFit, ctFit)
  expect_identical(formals(ctStanFit), formals(ctFit))
})

test_that("ctFit accepts model argument and deprecates ctstanmodel", {
  model <- ctModel(type='ct',
    n.latent=1, latentNames='eta1',
    n.manifest=1, manifestNames='Y1',
    LAMBDA=matrix(1),
    silent=TRUE)
  dat <- data.frame(id=1, time=1:2, Y1=c(0, NA))

  expect_type(ctFit(datalong=dat, model=model, fit=FALSE), 'list')
  expect_warning(
    expect_type(ctFit(datalong=dat, ctstanmodel=model, fit=FALSE), 'list'),
    'ctstanmodel argument is deprecated')
  expect_error(
    ctFit(datalong=dat, model=model, ctstanmodel=model, fit=FALSE),
    'Use only one')
})

test_that("arguments the signature no longer lists are still honoured by name", {
  model <- ctModel(type='ct',
    n.latent=1, latentNames='eta1',
    n.manifest=1, manifestNames='Y1',
    LAMBDA=matrix(1),
    silent=TRUE)
  dat <- data.frame(id=1, time=1:2, Y1=c(0, NA))
  warned <- function(expr) {
    seen <- character()
    withCallingHandlers(suppressMessages(expr), warning = function(w) {
      seen <<- c(seen, conditionMessage(w)); invokeRestart('muffleWarning')
    })
    seen
  }
  expect_length(intersect(ctsem:::.ctFitOldArgs, names(formals(ctFit))), 0L)

  # nopriors = FALSE is priors = TRUE, with its warning.
  spec <- NULL
  seen <- warned(spec <- ctFit(dat, model, fit = FALSE, nopriors = FALSE))
  expect_true(any(grepl('nopriors argument is deprecated', seen)))
  expect_identical(spec$args$resolved$priors, TRUE)
  expect_true(any(grepl('derrind', warned(ctFit(dat, model, fit = FALSE,
    derrind = 1)))))

  # The old sampling settings take effect, and a replay carries them as
  # sampleControl rather than as the old spellings.
  sampled <- NULL
  warned(sampled <- ctFit(dat, model, fit = FALSE, optimize = FALSE,
    iter = 400, chains = 3, control = list(maxdepth = 8)))
  replay <- ctsem:::.ctFitReplayArgs(sampled)
  expect_false(any(c('iter', 'chains', 'control') %in% names(replay)))
  expect_equal(replay$sampleControl[c('iter', 'chains', 'maxdepth')],
    list(iter = 400L, chains = 3L, maxdepth = 8))
  # A chain count left to the default is not frozen at stan's 2.
  plain <- NULL
  warned(plain <- ctFit(dat, model, fit = FALSE, optimize = FALSE, iter = 400))
  expect_equal(ctsem:::.ctFitReplayArgs(plain)$sampleControl$iter, 400L)
  expect_null(ctsem:::.ctFitReplayArgs(plain)$sampleControl$chains)
})

test_that("ctFit stan backend rejects the retired optimcontrol$is flag with a clear error", {
  model <- ctModel(type='ct',
    n.latent=1, latentNames='eta1',
    n.manifest=1, manifestNames='Y1',
    LAMBDA=matrix(1),
    silent=TRUE)
  dat <- data.frame(id=1, time=1:2, Y1=c(0, NA))

  expect_error(
    ctFit(datalong=dat, model=model, fit=FALSE, backend='stan',
      optimcontrol=list(is=TRUE)),
    regexp="optimcontrol\\$uncertainty")
})

test_that("ctStan-prefixed helper names remain aliases", {
  expect_identical(ctStanModel, ctModelConvertOMX)
  expect_identical(ctStanContinuousPars, ctSummaryMatrices)
  expect_identical(ctStanDiscretePars, ctDiscretePars)
  expect_identical(ctStanDiscreteParsPlot, ctDiscreteParsPlot)
  expect_identical(ctStanFitUpdate, ctFitUpdate)
  expect_identical(ctStanGenerate, ctGenerateFromPriors)
  expect_identical(ctStanGenerateFromFit, ctGenerateFromFit)
  expect_identical(ctStanKalman, ctKalmanArray)
  expect_identical(ctStanParnames, ctRawParnames)
  expect_identical(ctStanPlotPost, ctPlotPosterior)
  expect_identical(ctStanPostPredict, ctPostPredict)
  expect_identical(ctStanSubjectPars, ctSubjectPars)
  expect_identical(ctStanTIpredeffects, ctTIpredEffects)
})

test_that("the defunct model-update stubs error and name their replacement", {
  # Both are exported, so both are reachable from user code that has not been
  # updated. What matters is that they stop rather than return something, and
  # that the message says where to go.
  expect_error(ctFitUpdateModel(), 'ctFitUpdate')
  expect_error(ctStanUpdModel(), 'ctFitUpdate')
  expect_error(ctFitUpdateModel(), 'defunct')
  expect_error(ctStanUpdModel(), 'defunct')
})

test_that("ctCheckFit, ctModelCoverage_check and ctEmpiricalBayesFit, exported in 3.11.1, stop and name their replacements", {
  expect_error(ctCheckFit(ctstantestfit), 'defunct')
  expect_error(ctCheckFit(ctstantestfit), 'ctPostPredPlots')
  expect_error(ctModelCoverage_check(), 'defunct')
  expect_error(ctModelCoverage_check(), 'ctPower(fit)', fixed = TRUE)
  expect_error(ctEmpiricalBayesFit(), 'defunct')
  expect_error(ctEmpiricalBayesFit(), 'ctSubjectPars')
})
