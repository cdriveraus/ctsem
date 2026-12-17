# ctGenerateFromPriors(), and the faults behind its intermittent failure.
#
# The \donttest example on its help page failed under `R CMD check --as-cran`
# on roughly two runs in three, with a raw stan exception -- `quad_form_sym: A
# is not symmetric. A[1,2] = nan` -- and no seed suppressed it. Two independent
# faults produced that, and each is pinned separately below, because either one
# alone leaves a hole.
#
#   1. This function fitted the model to an empty dataset so that the posterior
#      it optimised would be the prior. The priors then failed to reach that
#      fit, leaving an objective flat in every direction, and the optimiser
#      wandered until the model overflowed.
#   2. `flexlapplytext()` dropped and permuted its results at `cores > 1`, so
#      one inadmissible draw among them ended the whole call instead of being
#      skipped.
#
# The fit is gone now -- the prior is sampled directly -- so (1) cannot recur in
# that form. What replaced it is asserted here too: that the draws really are
# the prior, and that both generators turn them into data.

test_that("flexlapplytext() returns results in input order and keeps NULLs", {
  skip_on_cran()
  # The mechanism, with no stan in the way. `stan_constrainsamples()` reads
  # both properties of this list: it locates the first admissible sample by
  # position, and it uses NULL to mean "this draw was rejected". At cores > 1
  # the results used to come back concatenated in worker order with every NULL
  # silently removed by unlist(), so a rejected first draw was invisible and
  # the position no longer named the sample it came from.
  cl <- ctsem:::makeClusterID(2)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  ctsem:::clusterIDeval(cl, list('tfun <- function(i) if(i %% 3 == 0) NULL else i * 10'))

  n <- 10
  out <- ctsem:::flexlapplytext(cl, 1:n, 'tfun', cores = 2)
  expected <- lapply(1:n, function(i) if(i %% 3 == 0) NULL else i * 10)

  expect_equal(length(out), n)
  expect_equal(out, expected)
  # Stated separately from the equality above: this is the property the caller
  # actually depends on, and an off-by-one in the reassembly would satisfy
  # neither but is easiest to read here.
  expect_equal(which(vapply(out, is.null, logical(1))), c(3L, 6L, 9L))

  # cores = 1 was always correct; it is the reference the parallel branch has
  # to match, so say so rather than assuming it. That branch evaluates the
  # function name in the caller's frame rather than in a worker, so it needs
  # the definition here.
  tfun <- function(i) if(i %% 3 == 0) NULL else i * 10
  expect_equal(ctsem:::flexlapplytext(cl, 1:n, 'tfun', cores = 1), expected)
})

test_that("stan_constrainsamples() skips an inadmissible first draw at cores>1", {
  skip_on_cran()
  # The user-facing consequence. A draw the stan program refuses -- here a raw
  # vector far enough out that the filter covariance stops being positive
  # definite -- must be dropped and reported, not thrown. Row 1 in particular,
  # because that is the row the skeleton was built from unprotected: with the
  # NULLs dropped, `which(!nulls)[1]` was always 1 no matter which draw failed.
  fit <- ctstantestfit
  npar <- length(fit$stanfit$rawest)
  standata <- fit$standata
  standata$savescores <- 0L
  standata$savesubjectmatrices <- 0L

  smf <- ctsem:::stan_reinitsf(fit$stanmodel, standata)
  bad <- rep(20, npar)
  skip_if_not(inherits(try(rstan::constrain_pars(smf, upars = bad), silent = TRUE),
    'try-error'), 'no inadmissible raw vector available for this model')

  samples <- rbind(bad, matrix(fit$stanfit$rawest, nrow = 4, ncol = npar, byrow = TRUE))
  out <- suppressMessages(suppressWarnings(ctsem:::stan_constrainsamples(
    sm = fit$stanmodel, standata = standata, samples = samples, cores = 2,
    savescores = FALSE, savesubjectmatrices = FALSE, dokalman = TRUE,
    onlyfirstrow = FALSE)))

  # Four of the five survive, and the returned draws are the admissible ones.
  expect_equal(dim(out$rawpopmeans)[1], 4L)

  # verboseErrors runs a failed draw again and says which it was.
  fit$stanfit$rawposterior <- samples
  set.seed(1)
  shown <- testthat::capture_messages(utils::capture.output(gen <- suppressWarnings(
    ctGenerateFromFit(fit, nsamples = 5, fullposterior = TRUE, cores = 1,
      verboseErrors = TRUE))))
  expect_match(shown, 'Draw [1-5] could not be computed', all = FALSE)
  expect_equal(dim(gen$generated$Y)[1], 4L)
  expect_error(ctGenerateFromFit(ctsemtestfit, verboseErrors = TRUE),
    "backend='stan' option", fixed = TRUE)
})

test_that("stan_constrainsamples() simulates popcov from the draws asked for", {
  skip_on_cran()
  fit <- ctstantestfit
  popcov <- function(...) {
    set.seed(1)
    suppressMessages(ctsem:::stan_constrainsamples(sm = fit$stanmodel,
      standata = fit$standata, samples = matrix(fit$stanfit$rawest, 1), cores = 1,
      dokalman = FALSE, savesubjectmatrices = FALSE, ...))$popcov[1, , ]
  }
  # Two draws make a covariance of rank one, every correlation 1 or -1.
  expect_equal(abs(cov2cor(popcov(pcovn = 2))), matrix(1, 4, 4), tolerance = 1e-6)
  expect_identical(popcov(), popcov(pcovn = 1000))
  expect_error(popcov(pcovn = 0), 'at least 2')
})

test_that("the draws are the prior, drawn rather than approximated", {
  skip_on_cran()
  # What the fit-to-empty-data route existed to produce, asserted on the thing
  # that replaced it. ctsem's raw priors are independent standard normals, so
  # this is testable as a distribution rather than as a mechanism: 200 draws,
  # checked for location, spread and independence.
  #
  # Distributional, because the failure it guards against was distributional
  # and silent. With the priors not reaching the fit, every draw came back
  # within 5e-4 of the raw origin -- the "prior predictive" was one parameter
  # vector repeated, which looks like data.
  pp <- suppressMessages(suppressWarnings(ctGenerateFromPriors(cts = ctstantestfit,
    cores = 1, nsamples = 200, parsonly = TRUE)))
  draws <- pp$stanfit$rawposterior

  expect_equal(dim(draws), c(200L, 28L))
  expect_equal(mean(draws), 0, tolerance = 0.05)
  expect_equal(stats::sd(as.numeric(draws)), 1, tolerance = 0.1)
  # Independent, not merely spread out. The largest of the 378 off-diagonal
  # correlations over 200 draws sits well inside this.
  offdiag <- abs(stats::cor(draws)[upper.tri(diag(ncol(draws)))])
  expect_lt(max(offdiag), 0.45)
})

test_that("the prior is what the model's own density says it is", {
  skip_on_cran()
  # The claim the direct draw rests on, checked against the stan program rather
  # than against a comment: with the likelihood switched off, the log density
  # over the raw parameters is the standard normal one, at the origin and away
  # from it. If a change ever gives this model a prior that is not that, this
  # fails and .ctPriorRawDraws() needs revisiting.
  #
  # `dokalman = 0` is how the likelihood is switched off; the prepared data
  # here carries the real row structure with -99 placeholders in Y, so leaving
  # it on would have the filter condition on those placeholders as if they were
  # observations. (That is what the fit-to-empty-data route arranged the long
  # way round, by handing the optimiser a dataset with nothing in it.)
  pp <- suppressMessages(suppressWarnings(ctGenerateFromPriors(cts = ctstantestfit,
    cores = 1, nsamples = 5, parsonly = TRUE)))
  npar <- ncol(pp$stanfit$rawposterior)
  prioronly <- pp$standata
  prioronly$dokalman <- 0L
  smf <- ctsem:::stan_reinitsf(pp$stanmodel, prioronly)

  expect_equal(pp$standata$priors, 1L)
  expect_equal(rstan::log_prob(smf, rep(0, npar)), npar * log(1 / sqrt(2 * pi)),
    tolerance = 1e-6)
  v <- seq(-1, 1, length.out = npar)
  expect_equal(rstan::log_prob(smf, v), sum(stats::dnorm(v, log = TRUE)),
    tolerance = 1e-6)
})

test_that("ctGenerateFromPriors() honours nsamples, and refuses `is`", {
  skip_on_cran()
  # nsamples used to be dropped on the floor: the function built an optimcontrol
  # carrying it, then overwrote the whole list two lines later, so the fit
  # always drew the stanoptimis default of 1000 however few were asked for.
  pp <- suppressMessages(suppressWarnings(ctGenerateFromPriors(cts = ctstantestfit,
    cores = 1, nsamples = 20, parsonly = TRUE)))
  expect_equal(nrow(pp$stanfit$rawposterior), 20L)
  expect_equal(nrow(pp$stanfit$transformedpars$popmeans), 20L)

  # `is` is deprecated rather than rewired, because nothing here approximates
  # anything for importance sampling to correct. It says so instead of
  # accepting quietly.
  expect_warning(
    suppressMessages(ctGenerateFromPriors(cts = ctstantestfit, cores = 1,
      nsamples = 5, parsonly = TRUE, is = TRUE)),
    regexp = 'deprecated and ignored')
})

test_that("both backends generate from the same prior draws", {
  skip_on_cran()
  # `backend` chooses the generator, not the draws. Whatever turns a parameter
  # vector into data, the shape and the completeness of the result are the
  # same, and both routes vary the dataset with the draw -- which is the point,
  # and exactly what the degenerate prior predictive did not do.
  nsamples <- 6L
  stangen <- suppressMessages(suppressWarnings(ctGenerateFromPriors(
    cts = ctstantestfit, cores = 1, nsamples = nsamples, backend = 'stan')))

  expect_equal(dim(stangen$Y)[1], nsamples)
  expect_equal(names(dimnames(stangen$Y))[1:2], c('sample', 'row'))
  expect_true(all(is.finite(stangen$Y)))
  expect_equal(length(unique(round(apply(stangen$Y, 1, mean), 9))), nsamples)
  expect_equal(dim(stangen$llrow), dim(stangen$Y)[1:2])

  skip_without_julia()
  juliagen <- suppressMessages(suppressWarnings(ctGenerateFromPriors(
    cts = ctstantestfit, cores = 1, nsamples = nsamples, backend = 'julia')))

  expect_equal(dim(juliagen$Y), dim(stangen$Y))
  expect_equal(names(dimnames(juliagen$Y))[1:2], c('sample', 'row'))
  expect_true(all(is.finite(juliagen$Y)))
  expect_equal(length(unique(round(apply(juliagen$Y, 1, mean), 9))), nsamples)
})

test_that("backend='auto' takes julia when a session is available", {
  skip_without_julia()
  # Stated as the observable consequence rather than by reading a flag: with
  # julia available, the default runs and produces what backend='julia' does.
  auto <- suppressMessages(suppressWarnings(ctGenerateFromPriors(
    cts = ctstantestfit, cores = 1, nsamples = 4)))
  expect_equal(dim(auto$Y)[c(1, 3)], c(4L, 2L))
  expect_true(all(is.finite(auto$Y)))
  expect_true(isTRUE(ctJuliaStatus()$available))
})

test_that("laplace priors are refused rather than quietly drawn as normal", {
  skip_on_cran()
  # The one thing the direct draw cannot do, and the one place it is louder
  # than what it replaced rather than merely faster. The old route drew these
  # from a gaussian approximation, so a laplaceprior parameter's "prior" draws
  # came back normal whatever laplaceprior said, and nothing reported it.
  standata <- ctstantestfit$standata
  standata$laplaceprior <- rep(1L, length(standata$laplaceprior))
  expect_error(ctsem:::.ctPriorRawDraws(standata, 28L, 5L),
    regexp = 'not a density it can draw from')
})

test_that("a model on its own is enough -- no fit, and no data either", {
  skip_on_cran()
  # The prior predictive is the question you ask *before* fitting anything, so
  # needing a fit to ask it was backwards. A fit is now unwrapped to the two
  # things this uses -- the model, and a design -- and both can be supplied
  # directly. Without a design at all, a balanced one is built from the model's
  # own Tpoints.
  model <- suppressWarnings(ctModel(type = 'ct', n.latent = 1, n.manifest = 1,
    Tpoints = 5, LAMBDA = matrix(1), DRIFT = matrix('drift'),
    DIFFUSION = matrix('diff'), MANIFESTVAR = matrix('mvar'),
    MANIFESTMEANS = matrix('mmean'), T0VAR = matrix('t0v'),
    T0MEANS = matrix(0), CINT = matrix(0)))

  bare <- suppressMessages(suppressWarnings(ctGenerateFromPriors(model,
    n.subjects = 6, nsamples = 3, cores = 1, backend = 'stan')))
  expect_equal(dim(bare$Y), c(3L, 30L, 1L))
  expect_true(all(is.finite(bare$Y)))

  # Tpoints as an argument overrides the model's.
  arg <- suppressMessages(suppressWarnings(ctGenerateFromPriors(model,
    Tpoints = 4, n.subjects = 6, nsamples = 3, cores = 1, backend = 'stan')))
  expect_equal(dim(arg$Y)[2], 24L)

  # An explicit design is used as given, unbalanced rows and all.
  ds <- data.frame(id = rep(1:4, each = 3), time = rep(0:2, 4), Y1 = NA_real_)
  given <- suppressMessages(suppressWarnings(ctGenerateFromPriors(model,
    datastruct = ds, nsamples = 3, cores = 1, backend = 'stan')))
  expect_equal(dim(given$Y)[2], 12L)
})

test_that("a model with no Tpoints and no datastruct says what is missing", {
  skip_on_cran()
  model <- suppressWarnings(ctModel(type = 'ct', n.latent = 1, n.manifest = 1,
    LAMBDA = matrix(1), MANIFESTMEANS = matrix('mmean')))
  expect_error(ctGenerateFromPriors(model, nsamples = 2, cores = 1, backend = 'stan'),
    regexp = 'no design to generate over')
})

test_that("a model with nothing free says there is no prior to draw from", {
  skip_on_cran()
  # It used to fail inside the model setup with "undefined columns selected",
  # because a model with no transforms never gained the transform value
  # columns; past that, julia said to use stan and stan threw a raw exception.
  model <- suppressMessages(ctModel(type = 'ct', manifestNames = 'Y1',
    latentNames = 'e', LAMBDA = matrix(1), DRIFT = matrix(-.3),
    DIFFUSION = matrix(1), CINT = matrix(0), MANIFESTMEANS = matrix(0),
    T0MEANS = matrix(0), T0VAR = matrix(1), MANIFESTVAR = matrix(.3)))
  expect_error(suppressMessages(ctGenerate(model, n = 3, Tpoints = 4,
    fromPriors = TRUE, nsamples = 2, cores = 1, backend = 'stan')),
    regexp = 'no free parameters, so there is no prior')
})

test_that("a julia fit is generated from through the model it was given", {
  skip_without_julia()
  # A julia fit used to be refused: it carried only the form
  # .ctModelIntOverPop() produced, and re-preparing from that would augment it
  # twice and renumber the raw vector the prior indices refer to. It now keeps
  # the model it was given, and this reads that one.
  model <- suppressWarnings(ctModel(type = 'ct', n.latent = 1, n.manifest = 1,
    Tpoints = 5, LAMBDA = matrix(1), DRIFT = matrix('drift'),
    DIFFUSION = matrix('diff'), MANIFESTVAR = matrix('mvar'),
    MANIFESTMEANS = matrix('mmean'), T0VAR = matrix('t0v'),
    T0MEANS = matrix(0), CINT = matrix(0)))
  data <- suppressMessages(ctGenerate(model, n = 8, burnin = 2))
  fit <- suppressMessages(suppressWarnings(ctFit(data, model, backend = 'julia',
    verbose = 0)))

  out <- suppressMessages(suppressWarnings(ctsem:::.ctGenerateFromPriors(fit,
    nsamples = 2, cores = 1, backend = 'julia')))
  # The fit's design, not the model's balanced default of n.subjects = 20.
  expect_equal(dim(out$Y), c(2L, nrow(data), 1L))
  expect_true(all(is.finite(out$Y)))

  # Without the model it was given there is only the augmented form, and the
  # refusal names the way past it -- which works.
  old <- fit
  old[c('modelbase', 'ctstanmodelbase')] <- NULL
  expect_error(ctsem:::.ctGenerateFromPriors(old), regexp = 'does not carry')
  ok <- suppressMessages(suppressWarnings(ctsem:::.ctGenerateFromPriors(model,
    n.subjects = 4, nsamples = 2, cores = 1)))
  expect_equal(dim(ok$Y)[1], 2L)
})

test_that("a fit made with less than the full prior warns rather than refusing", {
  skip_on_cran()
  # It used to be refused -- 'Priors disabled, cannot sample from prior!'. That
  # belonged to the route that fitted the model to an empty dataset, which had
  # nothing to optimise without a prior. The draws come from the model's full
  # prior whatever the fit used, so a fit with less is generated from, and the
  # difference is said.
  #
  # As a fit made now records it -- `priorscope` beside the logical ctFit()
  # reduced it to -- and as one made before `priorscope` was recorded, which has
  # only the logical. The second kind first, made by removing the record.
  fit <- ctstantestfit
  fit$args$resolved$priors <- fit$args$input$priors <- FALSE
  fit$args$input$priorscope <- NULL
  expect_warning(out <- suppressMessages(ctsem:::.ctGenerateFromPriors(fit,
    nsamples = 2, cores = 1, backend = 'stan')), regexp = 'priors=FALSE')
  expect_equal(dim(out$Y)[1:2], c(2L, nrow(ctsem:::.ctFitLongData(fit))))
  fit$args$input$priorscope <- 'none'
  expect_warning(suppressMessages(ctsem:::.ctGenerateFromPriors(fit,
    nsamples = 2, cores = 1, backend = 'stan')), regexp = 'priors=FALSE')

  # A fit with the full prior is what the draws describe, so it says nothing.
  expect_no_warning(suppressMessages(ctsem:::.ctGenerateFromPriors(ctstantestfit,
    nsamples = 2, cores = 1, backend = 'stan')), message = 'specified with')
})
