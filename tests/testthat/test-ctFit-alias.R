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
  warned(sampled <- ctFit(dat, model, fit = FALSE, sample = TRUE,
    iter = 400, chains = 3, control = list(maxdepth = 8)))
  replay <- ctsem:::.ctFitReplayArgs(sampled)
  expect_false(any(c('iter', 'chains', 'control') %in% names(replay)))
  expect_equal(replay$sampleControl[c('iter', 'chains', 'maxdepth')],
    list(iter = 400L, chains = 3L, maxdepth = 8))
  # A chain count left to the default is not frozen at stan's 2.
  plain <- NULL
  warned(plain <- ctFit(dat, model, fit = FALSE, sample = TRUE, iter = 400))
  expect_equal(ctsem:::.ctFitReplayArgs(plain)$sampleControl$iter, 400L)
  expect_null(ctsem:::.ctFitReplayArgs(plain)$sampleControl$chains)
})

test_that("optimize and sample say whether a fit is optimised, sampled, both or neither", {
  model <- ctModel(type='ct',
    n.latent=1, latentNames='eta1',
    n.manifest=1, manifestNames='Y1',
    LAMBDA=matrix(1),
    silent=TRUE)
  dat <- data.frame(id=rep(1:2, each=3), time=rep(0:2, 2), Y1=c(0, 1, 0, 1, 1, 0))
  expect_identical(formals(ctFit)$optimize, TRUE)
  expect_identical(formals(ctFit)$sample, quote(!optimize))
  prep <- function(...) suppressMessages(ctFit(dat, model, ...))

  # Neither: the model unfitted, as fit = FALSE returns it.
  for (backend in c('julia', 'stan')) {
    plain <- prep(fit = FALSE, backend = backend)
    expect_warning(neither <- prep(optimize = FALSE, sample = FALSE, backend = backend),
      'optimize=FALSE and sample=FALSE, so the model is not fitted')
    plain$args <- neither$args <- NULL
    expect_equal(neither, plain)
  }
  expect_no_warning(prep(optimize = FALSE, sample = TRUE, fit = FALSE))
  expect_error(prep(optimize = NULL, fit = FALSE), 'optimize must be')
  expect_error(prep(sample = NA, fit = FALSE), 'sample must be')
  expect_error(prep(sample = 'nuts', fit = FALSE), 'sample must be')

  # Priors follow sampling, whichever way the chains start.
  priors <- function(...) prep(fit = FALSE, ...)$args$resolved$priors
  expect_identical(priors(), FALSE)
  expect_identical(priors(sample = TRUE), TRUE)
  expect_identical(priors(optimize = FALSE), TRUE)
  expect_identical(priors(sample = TRUE, optimize = FALSE), TRUE)

  # `optimize = FALSE` alone samples, as in 3.11.1. A `sample` left out is
  # replayed as left out, so that changing `optimize` changes it too, and a fit
  # from before the argument existed replays the same way.
  how <- function(fit) unlist(fit$args$resolved[c('optimize', 'sample')])
  updated <- function(fit, ...) {
    args <- utils::modifyList(ctsem:::.ctFitReplayArgs(fit), list(...))
    how(do.call(prep, args[setdiff(names(args), c('datalong', 'model'))]))
  }
  optimised <- prep(fit = FALSE)
  sampled <- prep(optimize = FALSE, fit = FALSE)
  old <- sampled
  old$args$input[['sample']] <- old$args$input$samplegiven <- NULL
  expect_identical(how(optimised), c(optimize = TRUE, sample = FALSE))
  for (fit in list(sampled, old)) {
    expect_identical(how(fit), c(optimize = FALSE, sample = TRUE))
    expect_false('sample' %in% names(ctsem:::.ctFitReplayArgs(fit)))
    expect_identical(updated(fit), c(optimize = FALSE, sample = TRUE))
    expect_identical(updated(fit, optimize = TRUE), c(optimize = TRUE, sample = FALSE))
  }
  # The optimised fit's priors, off, are replayed as they were.
  expect_warning(now <- updated(optimised, optimize = FALSE), 'priors')
  expect_identical(now, c(optimize = FALSE, sample = TRUE))
  both <- prep(sample = TRUE, fit = FALSE)
  expect_identical(updated(both), c(optimize = TRUE, sample = TRUE))
  expect_identical(updated(both, optimize = FALSE), c(optimize = FALSE, sample = TRUE))

  # A smooth's smoothness is estimated by the fit before sampling.
  smooth <- ctModel(type='ct', latentNames='eta1', manifestNames='Y1',
    TIpredNames= ~ s(x, k = 5), LAMBDA=matrix(1), CINT=matrix('cint||||x'),
    silent=TRUE)
  smoothdat <- data.frame(id=rep(1:12, each=3), time=rep(0:2, 12),
    Y1=rep(c(0, 1, 0), 12), x=rep(seq(-1, 1, length.out=12), each=3))
  expect_error(suppressMessages(ctFit(smoothdat, smooth, sample = TRUE,
    optimize = FALSE)), 'Smooth terms, s(), need optimize=TRUE with sample=TRUE', fixed = TRUE)
})

test_that("ctFit rejects the retired optimcontrol$is flag with a clear error", {
  model <- ctModel(type='ct',
    n.latent=1, latentNames='eta1',
    n.manifest=1, manifestNames='Y1',
    LAMBDA=matrix(1),
    silent=TRUE)
  dat <- data.frame(id=1, time=1:2, Y1=c(0, NA))

  for(backend in c('stan', 'julia')) expect_error(
    ctFit(datalong=dat, model=model, fit=FALSE, backend=backend,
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
