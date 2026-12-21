suppressWarnings(suppressPackageStartupMessages(library(ctsem)))
library(testthat)

test_that("ctModelLatex subject distribution excludes calculated pars", {
  m <- suppressWarnings(suppressMessages(ctModel(
    type='ct',
    manifestNames=c('response', 'log_rt'),
    latentNames=c('ddm_drift', 'ddm_boundary_raw', 'ddm_ndt_raw'),
    TDpredNames=c('condition_num', 'stimulus_direction'),
    TDPREDEFFECT=matrix(0, nrow=3, ncol=2),
    LAMBDA=matrix(0, nrow=2, ncol=3),
    manifesttype=c(1, 0),
    MANIFESTMEANS=matrix(c(0, 0), nrow=2),
    MANIFESTVAR=matrix(c(0, 0, 0, 'rt_residual_sd'), nrow=2, byrow=TRUE),
    DRIFT=matrix(0, nrow=3, ncol=3),
    CINT=matrix(0, nrow=3, ncol=1),
    DIFFUSION=matrix(0, nrow=3, ncol=3),
    T0MEANS=matrix(c(
      'drift_t0||TRUE',
      'boundary_raw_t0||TRUE',
      'ndt_raw_t0 | 0.1 + param | TRUE'
    ), nrow=3),
    T0VAR=diag(1e-5, 3),
    PARS=c('gamma_v'),
    silent=TRUE)))
  
  m$pars$param[m$pars$matrix == 'PARS'] <- 'exp(gamma_v)'
  m$pars$indvarying[m$pars$matrix == 'PARS'] <- TRUE
  
  latex <- ctModelLatex(m, tex=FALSE, compile=FALSE, open=FALSE)
  
  expect_match(latex, 'drift\\\\_t0')
  expect_match(latex, 'boundary\\\\_raw\\\\_t0')
  expect_match(latex, 'ndt\\\\_raw\\\\_t0')
  expect_no_match(latex, 'exp\\\\(gamma_v\\\\).*_i')
})

test_that("ctModelLatex handles scalar numeric T0VAR display covariance", {
  m <- suppressMessages(ctModel(type='ct', manifestNames='Y1', LAMBDA=diag(1)))
  expect_error(ctModelLatex(m, tex=FALSE, compile=FALSE, open=FALSE), NA)
})


# A julia fit gets its estimates substituted into the equations, exactly as a
# stan fit does. The check is the two backends against each other: for the same
# model and the same data they converge to the same place, so the documents
# they write are the same document, and any difference is a difference in how
# ctModelLatex reads the two layouts rather than in the fits.
test_that("ctModelLatex substitutes a julia fit's estimates, as stan's", {
  skip_without_julia()

  generating <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('L1', 'L2'),
    LAMBDA = diag(2),
    DRIFT = matrix(c(-.5, .1, 0, -.3), 2, 2, byrow = TRUE),
    DIFFUSION = matrix(c(.8, 0, .2, .6), 2, 2, byrow = TRUE),
    MANIFESTVAR = diag(.3, 2), MANIFESTMEANS = matrix(0, 2, 1),
    CINT = matrix(c(.2, -.1), 2, 1),
    T0MEANS = matrix(0, 2, 1), T0VAR = diag(1, 2)))
  set.seed(7)
  datalong <- suppressMessages(ctGenerate(generating, n = 30,
    Tpoints = 20, burnin = 5, dtmean = 1, logdtsd = 0, wide = FALSE))

  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('L1', 'L2'),
    LAMBDA = diag(2), MANIFESTMEANS = matrix(0, 2, 1),
    CINT = matrix(c('cint1', 'cint2'), 2, 1),
    T0MEANS = matrix(0, 2, 1), T0VAR = diag(1, 2)))
  model$pars$indvarying <- FALSE

  # Held far inside the default gap (0.01 se): the equations are compared as
  # text at two decimals, and a julia fit that stops at its tolerance printed
  # -0.71 where stan's printed -0.72.
  fitjulia <- suppressWarnings(suppressMessages(ctFit(datalong, model,
    backend = 'julia', cores = 1,
    optimcontrol = list(estonly = TRUE, gaptol = 1e-8))))
  fitstan <- suppressWarnings(suppressMessages(ctFit(datalong, model,
    backend = 'stan', cores = 1, optimcontrol = list(estonly = TRUE))))

  latex <- function(fit) paste(as.character(suppressMessages(ctModelLatex(fit,
    equationonly = TRUE, compile = FALSE, open = FALSE, tex = FALSE,
    digits = 2))), collapse = '')

  # Estimates, not labels: no free parameter name survives into the equations,
  # and the numbers that replaced them are the ones the fit reports elsewhere.
  expect_false(grepl('cint1', latex(fitjulia), fixed = TRUE))
  drift <- suppressMessages(ctSummaryMatrices(fitjulia)$DRIFT)
  for (cell in as.character(round(diag(drift), 2))) {
    expect_true(grepl(cell, latex(fitjulia), fixed = TRUE))
  }
  # And the same estimates stan writes. Two decimals because the two optimisers
  # stop in slightly different places, not because either is approximate.
  expect_identical(latex(fitjulia), latex(fitstan))
})

# A cell written over the latent state keeps its structure on this backend too:
# the julia parameter table spells the reference `PARS[1,1] * (1 + 0.2 *
# state[2])` where the stan branch reads `dr11 * (1 + 0.2 * eta2)` from the
# base model, and both have to come out as the same equation.
test_that("a state dependent cell keeps its expression for a julia fit", {
  skip_without_julia()

  generating <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), DRIFT = matrix(c(-.4, .1, 0, -.3), 2, 2),
    CINT = matrix(c(.2, .1), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = matrix(c(.5, 0, 0, .4), 2, 2)))
  set.seed(1)
  datalong <- suppressMessages(ctGenerate(generating, n = 25,
    Tpoints = 12, burnin = 5, dtmean = 1, logdtsd = .1, wide = FALSE))

  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
    LAMBDA = diag(2), PARS = c('dr11|-log1p_exp(param)'),
    DRIFT = matrix(c('dr11 * (1 + 0.2 * eta2)', 'd21', 0, 'd22'), 2, 2),
    CINT = matrix(c('c1', 'c2'), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.2, 2), DIFFUSION = matrix(c('df1', 0, 0, 'df2'), 2, 2)))
  model$pars$indvarying <- FALSE

  fit <- suppressWarnings(suppressMessages(ctFit(datalong, model,
    backend = 'julia', cores = 1, optimcontrol = list(estonly = TRUE))))
  tex <- paste(as.character(suppressMessages(ctModelLatex(fit,
    equationonly = TRUE, compile = FALSE, open = FALSE, tex = FALSE,
    digits = 2))), collapse = '')

  expect_true(grepl('eta_{2}', tex, fixed = TRUE))
  expect_true(grepl('keeps its expression', tex, fixed = TRUE))
  # The coordinate the parameter table holds is resolved to the parameter, and
  # then to its estimate, rather than being printed as `PARS[1,1]`.
  expect_false(grepl('PARS[', tex, fixed = TRUE))
  expect_false(grepl('dr11', tex, fixed = TRUE))
  # The estimate is the PARS cell's value, its own transform applied, since
  # that is what the drift multiplies: not the raw value under it.
  raw <- ctsem:::.ctLatexRawEstimates(fit)[['dr11']]
  expect_true(grepl(paste0(format(round(-log1p(exp(raw)), 2), trim = TRUE),
    ' \\cdot (1+0.2 \\cdot \\eta_{2})'), tex, fixed = TRUE))
})

# An intoverpop fit is written over an augmented state -- one extra latent per
# individually varying parameter -- and the equations are of the system the
# user wrote, not of that. The parameters that vary belong in the subject
# distribution, which is a separate line, and not in the dynamics.
test_that("an intoverpop julia fit writes the unaugmented system", {
  skip_without_julia()

  set.seed(11)
  n <- 12; tp <- 8
  datalong <- data.frame(id = rep(1:n, each = tp), time = rep(0:(tp - 1), n),
    Y1 = rnorm(n * tp), Y2 = rnorm(n * tp))
  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1', 'Y2'), latentNames = c('L1', 'L2'),
    LAMBDA = diag(2), MANIFESTMEANS = matrix(0, 2, 1),
    CINT = matrix(c('cint1', 'cint2'), 2, 1),
    T0MEANS = matrix(0, 2, 1), T0VAR = diag(1, 2)))
  expect_true(sum(model$pars$indvarying) > 0)

  fit <- suppressWarnings(suppressMessages(ctFit(datalong, model,
    backend = 'julia', cores = 1, optimcontrol = list(estonly = TRUE))))
  tex <- paste(as.character(suppressMessages(ctModelLatex(fit,
    equationonly = TRUE, compile = FALSE, open = FALSE, tex = FALSE))),
    collapse = '')

  # Two latent processes, not four: no carrier state reaches the equations.
  expect_false(grepl('eta_{3}', tex, fixed = TRUE))
  # The varying parameters are named once, in the subject distribution.
  expect_true(grepl('vect{\\phi}(i)', tex, fixed = TRUE))
  expect_equal(lengths(regmatches(tex, gregexpr('cint1', tex, fixed = TRUE))), 1L)
})


# The subject parameter distribution and the covariate effects, for a julia
# fit. Not a comparison against stan for the numbers, deliberately: the raw
# population covariance of a weakly identified random effect is where the two
# optimisers most easily land in different places, and a test that needs them
# to agree there is testing the optimisers. The population is set to a known
# value instead, and the equation has to show that value.
test_that("a julia fit's subject distribution is the one it holds", {
  skip_on_cran()
  skip_without_julia()

  generating <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1','Y2'), latentNames = c('L1','L2'), LAMBDA = diag(2),
    DRIFT = matrix(c(-.5,.1,0,-.3), 2, 2, byrow = TRUE),
    DIFFUSION = matrix(c(.8,0,.2,.6), 2, 2, byrow = TRUE),
    MANIFESTVAR = diag(.3,2), MANIFESTMEANS = matrix(0,2,1),
    CINT = matrix(c(.2,-.1),2,1), T0MEANS = matrix(0,2,1), T0VAR = diag(1,2)))
  set.seed(7)
  datalong <- as.data.frame(suppressMessages(ctGenerate(generating,
    n = 20, Tpoints = 10, burnin = 5, dtmean = 1, logdtsd = 0,
    wide = FALSE)))
  ids <- unique(datalong$id)
  set.seed(9)
  datalong$Z1 <- rnorm(length(ids))[match(datalong$id, ids)]
  datalong$Z2 <- rnorm(length(ids))[match(datalong$id, ids)]

  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1','Y2'), latentNames = c('L1','L2'), LAMBDA = diag(2),
    n.TIpred = 2, TIpredNames = c('Z1','Z2'), tipredDefault = TRUE,
    MANIFESTMEANS = matrix(0,2,1), CINT = matrix(c('cint1','cint2'),2,1),
    T0MEANS = matrix(0,2,1), T0VAR = diag(1,2)))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$matrix %in% 'CINT'] <- TRUE

  # The augmented route by name, whose carrier block the covariance is checked
  # against below.
  fit <- suppressWarnings(suppressMessages(ctFit(datalong, model,
    backend = 'julia', cores = 1, optimcontrol = list(estonly = TRUE),
    intoverpop = 'augmented')))

  # A population the data need not have located: what is under test is whether
  # the equation reports the covariance the fit holds, on the right scale.
  effects <- as.data.frame(ctsem:::.ctBackendSpec(fit)$random_effects)
  raw <- ctsem:::.ctFitRawEstimate(fit)
  raw[effects$parameter[effects$type %in% 'sd']] <- c(-0.5, 0.3)
  raw[effects$parameter[effects$type %in% 'correlation']] <- 0.4
  fit$estimate$raw <- raw
  fit$estimate$rawposterior <- NULL
  fit$transformedpars <- NULL

  # The covariance is the engine's own T0 covariance of the carrier states,
  # which for this representation *is* the population covariance -- so the
  # accessor is checked against the filter rather than against a second copy
  # of the same arithmetic.
  popcov <- ctsem:::.ctBackendRawPopCov(fit)[[1]]$cov
  carrier <- ctCollapse(ctExtract(fit)$pop_T0cov, 1, mean)[3:4, 3:4]
  expect_equal(unname(popcov), unname(carrier))
  expect_true(all(diag(popcov) > 0))

  # A covariate coefficient is a free parameter; `coefficient` is where it sits
  # in the raw vector.
  effects <- as.data.frame(ctsem:::.ctBackendSpec(fit)$ti_effects)
  timat <- ctsem:::.ctBackendRawTipredEffects(fit)
  expect_equal(dim(timat), c(11L, 2L))
  expect_equal(timat[cbind(match(effects$parameter, sort(unique(effects$parameter))),
    effects$predictor)], unname(raw[effects$coefficient]))

  tex <- paste(as.character(suppressMessages(ctModelLatex(fit,
    equationonly = TRUE, compile = FALSE, open = FALSE, tex = FALSE,
    digits = 3))), collapse = '')
  for (cell in unique(ctsem:::.ctLatexNumber(c(popcov[1,1], popcov[2,2], popcov[2,1])))) {
    expect_true(grepl(cell, tex, fixed = TRUE))
  }
  expect_true(grepl('cint1', tex, fixed = TRUE))
  expect_true(grepl('\\text{Z1}', tex, fixed = TRUE))
  expect_true(grepl(ctsem:::.ctLatexNumber(timat[1,1]), tex, fixed = TRUE))
})

# `linearise` shows the distribution of the transformed parameters, and this
# backend has no covariance on that scale to show. Refused by name rather than
# accepted and quietly ignored.
test_that("linearise is refused for a julia fit rather than ignored", {
  skip_on_cran()
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'Y1', LAMBDA = diag(1)))
  fake <- structure(list(model = m), class = c('ctJuliaFit', 'ctFit'))
  expect_error(ctModelLatex(fake, linearise = TRUE, compile = FALSE, open = FALSE),
    'linearise = TRUE is not available')
  # And the default is the scale this backend does have.
  expect_equal(formals(ctModelLatex)$linearise, quote(inherits(x, 'ctStanFit')))
})

# The union of the covariance, the covariate effects and the initial state is
# ordered by where a parameter first appears, which is not parameter order.
# Both halves have to carry names for the equation to line up, and for a while
# neither did: the raw covariance was dropped and the linearised means were
# rendered against the wrong labels.
test_that("population means and covariance are matched by name, not position", {
  skip_on_cran()
  # The shape the union above produces: parameters ordered by where they first
  # appear -- the covariance first, then whatever only the covariates touch --
  # while the means arrive in parameter order. Position matching sends every
  # mean to the wrong label; both halves carry names so that it cannot.
  pars <- c('b', 'c', 'a')
  popcov <- matrix(0, 3, 3, dimnames = list(pars, pars))
  popcov['b','b'] <- 4; popcov['c','c'] <- 9; popcov['b','c'] <- popcov['c','b'] <- 1
  timat <- matrix(1:6, 3, 2, dimnames = list(pars, c('Z1','Z2')))
  popmeans <- c(a = 10, b = 20, c = 30)
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'Y1', LAMBDA = diag(1)))
  m <- c(m, ctsem:::listOfMatrices(m$pars))
  out <- ctsem:::ctModelLatexAugmentT0(popmeans = popmeans, popcov = popcov,
    timat = timat, ctm = m)
  # Character, because the initial state it merges in is the model's own
  # symbolic T0VAR; the point here is which label each number lands on.
  expect_equal(as.numeric(out$popmeans[c('a','b','c')]), c(10, 20, 30))
  expect_equal(as.numeric(out$popcov['b','c']), 1)
})

# The label a population mean is printed under has to be its own.
#
# The parameters are listed in the order they first appear -- the covariance
# first, then whatever only the covariates touch -- and the means arrive in
# parameter order, so the two orders differ as soon as a model has both random
# effects and covariates. Both halves have to carry names. Neither did: the
# linearised means were rendered against the wrong labels, and the raw
# covariance was dropped for zeros.
test_that("each population mean is printed under its own parameter", {
  skip_on_cran()

  generating <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1','Y2'), latentNames = c('L1','L2'), LAMBDA = diag(2),
    DRIFT = matrix(c(-.5,.1,0,-.3), 2, 2, byrow = TRUE),
    DIFFUSION = matrix(c(.8,0,.2,.6), 2, 2, byrow = TRUE),
    MANIFESTVAR = diag(.3,2), MANIFESTMEANS = matrix(0,2,1),
    CINT = matrix(c(.2,-.1),2,1), T0MEANS = matrix(0,2,1), T0VAR = diag(1,2)))
  set.seed(7)
  datalong <- as.data.frame(suppressMessages(ctGenerate(generating,
    n = 20, Tpoints = 10, burnin = 5, dtmean = 1, logdtsd = 0,
    wide = FALSE, backend = 'r')))
  ids <- unique(datalong$id)
  set.seed(9)
  datalong$Z1 <- rnorm(length(ids))[match(datalong$id, ids)]

  model <- suppressMessages(ctModel(type = 'ct', n.latent = 2, n.manifest = 2,
    manifestNames = c('Y1','Y2'), latentNames = c('L1','L2'), LAMBDA = diag(2),
    n.TIpred = 1, TIpredNames = 'Z1',
    MANIFESTMEANS = matrix(0,2,1), CINT = matrix(c('cint1','cint2'),2,1),
    T0MEANS = matrix(0,2,1), T0VAR = diag(1,2)))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$matrix %in% 'CINT'] <- TRUE

  fit <- suppressWarnings(suppressMessages(ctFit(datalong, model,
    backend = 'stan', cores = 1)))

  # The two vectors of the subject distribution line, in the order they are
  # printed: the labels, then the means.
  open <- '\\begin{bmatrix}'
  close <- '\\end{bmatrix}'
  block <- function(tex, from) {
    at <- regexpr(open, substring(tex, from), fixed = TRUE) + from - 1L
    to <- regexpr(close, substring(tex, at), fixed = TRUE) + at - 1L
    cells <- strsplit(substring(tex, at + nchar(open), to - 1L), '\\\\',
      fixed = TRUE)[[1]]
    trimws(cells[nzchar(trimws(cells))])
  }

  for (linearise in c(TRUE, FALSE)) {
    tex <- paste(as.character(suppressMessages(ctModelLatex(fit,
      equationonly = TRUE, compile = FALSE, open = FALSE, tex = FALSE,
      digits = 4, linearise = linearise))), collapse = '')
    labels <- block(tex, 1L)
    means <- block(tex, regexpr('\\mathrm{N} \\left(', tex, fixed = TRUE))
    labels <- sub('_i$', '', sub('\\text{', '', labels, fixed = TRUE))
    labels <- gsub('\\_', '_', sub('}$', '', labels), fixed = TRUE)
    expect_equal(length(labels), length(means))

    ms <- ctsem:::ctMatsetupFreePars(fit$setup$matsetup)
    keep <- as.logical(ms$indvarying + ms$tipred)
    e <- ctExtract(fit)
    truth <- ctsem:::.ctLatexNumber(ctCollapse(if (linearise) e$popmeans else
      e$rawpopmeans, 1, mean), 4)[keep]
    names(truth) <- ms$parname[keep]

    named <- labels %in% names(truth)
    expect_true(any(named))
    expect_equal(means[named], unname(truth[labels[named]]))
  }
})

test_that("ctModelLatex shows every level of a nested model", {
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = c("a", "b"), id = c("person", "couple"), LAMBDA = diag(2),
    TIpredNames = "ctx", tipredDefault = FALSE,
    MANIFESTMEANS = c("m1||TRUE", "m2||person"),
    DRIFT = c("d1", "c12||couple||ctx", "c21||||ctx=0.3", "d2")))
  tex <- paste(as.character(suppressMessages(ctModelLatex(m, tex = FALSE,
    compile = FALSE, open = FALSE))), collapse = "\n")
  # A deviation term per level, the subject's included -- an unfitted model
  # showed the subject level alone -- subscripted by the nesting.
  expect_match(tex, "\\vect{u}^{\\textrm{person}}_{ij}", fixed = TRUE)
  expect_match(tex, "\\vect{u}^{\\textrm{couple}}_{j}", fixed = TRUE)
  expect_match(tex, "\\text{c12}_{ij}", fixed = TRUE)
  # Each level's covariance over its own parameters, numbered as shown: the
  # couple level spans the intercepts (TRUE by default, every level), m1 and
  # c12, so four -- not a matrix over every parameter padded with zeros.
  expect_match(tex, "rawCovcouple\\_4\\_4", fixed = TRUE)
  expect_false(grepl("rawCovcouple\\_5", tex, fixed = TRUE))
  # T0VAR cells the random T0MEANS make redundant are not parameters here,
  # as they are not in a fit.
  expect_false(grepl("T0var", tex, fixed = TRUE))
  # The covariate effects act on each subject; an absent effect is a zero and
  # a fixed one its value, neither a raw_ label.
  expect_match(tex, "raw\\_c12\\_ctx", fixed = TRUE)
  expect_false(grepl("raw\\_0", tex, fixed = TRUE))
  expect_match(tex, "A level's random effects are shared")
})

# A T0VAR of fixed numbers is shown as the covariance the model's covmattransform
# makes of them. It was shown through the version 3 partial correlation
# construction under every one of them, which differs from the model's under
# 'z' (0.40 for a covariance of 0.37 between two of three variables). ctCov()
# writes the cells that give a covariance under each construction, so the
# covariance is what must come back.
test_that("the T0 covariance shown is the one the model's covmattransform gives", {
  C <- matrix(c(1, 0.371, 0, 0.371, 1.5, 0.613, 0, 0.613, 2), 3, 3)
  for (tf in c('z', 'cholesky', 'rawcorr')) {
    shown <- ctsem:::ctModelLatexT0DisplayCov(ctCov(C, tf),
      covmattransform = tf)
    expect_equal(shown, C, ignore_attr = TRUE, tolerance = 1e-5, info = tf)
  }

  # Through the equation: the covariance appears in the subject distribution
  # of a model with a random effect and the initial state not varying.
  m <- suppressMessages(ctModel(type = 'ct', n.latent = 3, n.manifest = 3,
    LAMBDA = diag(3), latentNames = c('a', 'b', 'c'),
    manifestNames = c('A', 'B', 'C'), T0VAR = ctCov(C),
    T0MEANS = matrix(c('m1', 'm2', 'm3'), 3, 1),
    CINT = matrix(c('k1', 'k2', 'k3'), 3, 1)))
  m$pars$indvarying <- FALSE
  m$pars$indvarying[m$pars$matrix %in% 'CINT'] <- TRUE
  tex <- paste(as.character(suppressMessages(ctModelLatex(m, equationonly = TRUE,
    compile = FALSE, open = FALSE, tex = FALSE))), collapse = '\n')
  expect_match(tex, '1 & 0.371 & 0', fixed = TRUE)
  expect_match(tex, '0.371 & 1.5 & 0.613', fixed = TRUE)
})

# Where some cells are parameters, a covariance is shown as 0 only where the
# construction makes it zero whatever the parameters are. A fixed 0 below the
# diagonal is a zero covariance under 'z', and under 'cholesky' where it is in
# the first column; under 'rawcorr' it is not, since the other cells connect
# the two variables.
test_that("a T0 covariance is shown as zero only where the construction makes it zero", {
  t0 <- matrix(c('s1', '0', '0',
                 'c21', 's2', '0',
                 '0', 'c32', 's3'), 3, 3, byrow = TRUE)
  zeroat <- function(tf) {
    shown <- ctsem:::ctModelLatexT0DisplayCov(t0, covmattransform = tf)
    which(shown == '0', arr.ind = TRUE)
  }
  expect_equal(unname(zeroat('z')), unname(rbind(c(3, 1), c(1, 3))))
  expect_equal(unname(zeroat('cholesky')), unname(rbind(c(3, 1), c(1, 3))))
  expect_equal(nrow(zeroat('rawcorr')), 0L)

  # A standard deviation fixed at 0 leaves no covariance with the variable.
  t0[1, 1] <- '0'
  t0[2, 1] <- 'c21'
  t0[3, 1] <- 'c31'
  shown <- ctsem:::ctModelLatexT0DisplayCov(t0, covmattransform = 'z')
  expect_true(all(shown[1, ] == '0') && all(shown[, 1] == '0'))
  expect_false(any(shown[-1, -1] == '0'))
})

test_that("values drawn at each row are shown where they act, with their distributions", {
  tex <- function(m, ...) ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE, ...)
  base <- function(...) suppressMessages(ctModel(type = "ct", latentNames = "eta",
    DRIFT = matrix("drift"), T0MEANS = matrix(0), T0VAR = matrix("stationary"),
    silent = TRUE, ...))
  # A value a cell reads has no effect on the processes: it is in its cell and
  # in the block of values, and is no input to the dynamics. The mark of the
  # data's rows is nowhere.
  read <- tex(base(manifestNames = "y", LAMBDA = matrix(1), PARS = c("sd", "extra"),
    MANIFESTVAR = matrix("sd + extra * outlier"), TDrandom = list(name = "outlier")))
  expect_match(read, "Values drawn", fixed = TRUE)
  expect_match(read, "\\mathrm{Bernoulli}\\left(\\text{proportion\\_outlier}\\right)",
    fixed = TRUE)
  expect_match(read, "\\text{sd}+\\text{extra} \\cdot \\text{outlier}", fixed = TRUE)
  expect_no_match(read, "TDrandomRow", fixed = TRUE)
  expect_no_match(read, "TDPREDEFFECT", fixed = TRUE)
  expect_no_match(read, "textrm{where }", fixed = TRUE)
  # A value with an effect stands beside the observed predictors.
  jump <- tex(base(manifestNames = "y", LAMBDA = matrix(1), TDpredNames = "dose",
    PARS = "jumpsd", TDrandom = list(
      list(name = "shock", proportion = "pshock", TDPREDEFFECT = c(eta = "jump")),
      list(name = "size", distribution = "normal",
        TDPREDEFFECT = c(eta = "jumpsd * shock")),
      list(name = "quiet", proportion = 0.2))))
  expect_match(jump, "TDPREDEFFECT", fixed = TRUE)
  expect_match(jump, "\\text{jumpsd} \\cdot \\text{shock}", fixed = TRUE)
  expect_match(jump, "\\text{dose}\\\\ \n\\text{shock}\\\\ \n\\text{size}\n", fixed = TRUE)
  expect_match(jump, "\\mathrm{N}\\left(0,1\\right)", fixed = TRUE)
  expect_match(jump, "\\mathrm{Bernoulli}\\left(0.2\\right)", fixed = TRUE)
  expect_no_match(jump, "TDrandomRow", fixed = TRUE)
  # A value that names variables is in their cells of the measurement
  # equations, as a value a cell reads is in its cell: with z the value,
  # (1 - z) times the cell as specified plus z times what the value makes it.
  named <- tex(base(manifestNames = c("i1", "i2", "drinks", "rating"),
    manifesttype = c(2, 2, 3, 4), ncategories = c(5, 5, NA, NA),
    censormin = c(NA, NA, NA, 1), censormax = c(NA, NA, NA, 7),
    LAMBDA = matrix(c(1, "l2", "l3", "l4"), 4, 1),
    MANIFESTMEANS = matrix(c("m1", "m2", "m3", "m4"), 4, 1), TDrandom = list(
      list(name = "careless", manifest = c("i1", "i2", "rating"), density = "uniform"),
      list(name = "zero", manifest = "drinks", proportion = "pzero", density = "point",
        at = 0),
      list(name = "tired", manifest = "i1", shift = "dshift"))))
  # An ordinal item's uniform density, in its cumulative probability.
  expect_match(named, paste0("\\Pr\\left(Y_{2}(t)\\leq k\\right)=\\left(1-\\text{careless}\\right)",
    "\\operatorname{logit}^{-1}\\left(\\tau_{2,k}-\\nu_{2}(t)\\right)+\\text{careless}\\,",
    "\\tfrac{k}{5}"), fixed = TRUE)
  # A count's structural zero, in its rate.
  expect_match(named, "\\left(1-\\text{zero}\\right)\\exp\\left(\\nu_{3}(t)+\\xi_{3}(t)\\right)",
    fixed = TRUE)
  # A censored variable's uniform density: a uniform draw in place of its
  # mean, and no error with it.
  expect_match(named, "\\left(1-\\text{careless}\\right)\\nu_{4}(t)+\\text{careless}\\,u_{4}(t)",
    fixed = TRUE)
  expect_match(named, "& u_{4}(t) \\sim \\mathrm{Uniform}\\left(1,7\\right)", fixed = TRUE)
  expect_match(named, "\\left(1-\\text{careless}\\right)\\left[", fixed = TRUE)
  # A shift, in the intercept.
  expect_match(named, "\\text{m1}+\\text{dshift} \\cdot \\text{tired}", fixed = TRUE)
  expect_no_match(named, "textrm{where }", fixed = TRUE)
  # Where two values name a variable the one listed first applies, so it is
  # the outermost; a fixed value other than a count's zero leaves no error.
  both <- tex(base(manifestNames = "drinks", manifesttype = 3, LAMBDA = matrix(1),
    TDrandom = list(
      list(name = "none", manifest = "drinks", density = "point", at = 0),
      list(name = "three", manifest = "drinks", density = "point", at = 3))))
  expect_match(both, paste0("\\left(1-\\text{none}\\right)\\left[\\left(1-\\text{three}\\right)",
    "\\exp\\left(\\nu_{1}(t)+\\xi_{1}(t)\\right)+\\text{three}\\,3\\right]"), fixed = TRUE)
  expect_match(both, "\\left(1-\\text{three}\\right)\\hat{Y}_{1}(t)", fixed = TRUE)
  # A replaced error sd, in its cell of the error; a cell these equations do
  # not hold, in a line of its own.
  replaced <- tex(base(manifestNames = c("rating", "drinks"), manifesttype = c(4, 3),
    censormin = c(1, NA), censormax = c(7, NA), LAMBDA = matrix(c(1, "l2"), 2, 1),
    MANIFESTVAR = matrix(c("sd", 0, 0, "disp"), 2, 2), TDrandom = list(
      list(name = "rushed", manifest = "rating", MANIFESTVAR = "sdrushed"),
      list(name = "binge", manifest = "drinks", MANIFESTVAR = "dispbinge"))))
  expect_match(replaced, paste0("\\left[\\left(1-\\text{rushed}\\right)\\text{sd}+",
    "\\text{rushed}\\,\\text{sdrushed}\\right]^2"), fixed = TRUE)
  expect_match(replaced, paste0("& \\text{drinks}(t)\\textrm{: MANIFESTVAR} = ",
    "\\text{dispbinge} \\quad \\textrm{where } \\text{binge} = 1"), fixed = TRUE)
  # On one line too.
  expect_match(tex(base(manifestNames = "drinks", manifesttype = 3, LAMBDA = matrix(1),
    TDrandom = list(name = "zero", manifest = "drinks", density = "point", at = 0)),
    splitMeasurement = FALSE), "\\left(1-\\text{zero}\\right)\\exp\\left(\\nu_{1}(t)+\\xi_{1}(t)\\right)",
    fixed = TRUE)
  # The reduced form counts the predictors that are shown.
  expect_no_match(tex(base(manifestNames = "y", LAMBDA = matrix(1),
    TDrandom = list(name = "outlier")), minimal = TRUE), "chi", fixed = TRUE)
  # A model without values is as it was.
  expect_no_match(tex(base(manifestNames = "y", LAMBDA = matrix(1))), "Values drawn",
    fixed = TRUE)
})

# The equations hold the whole model: each indicator's own observation model
# with the matrices that belong to it, and what `tform` does to the parameters
# that vary.
test_that("the equations of indicators that are not Gaussian hold their matrices", {
  tex <- function(m, ...) ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE, ...)
  # A choice and response time: the cells of WIENER, the decision process and
  # the signed response time, and no prediction plus error.
  ddm <- ctModelDDM(name = "rt", drift = ~ hard, boundary = ~ speed)
  out <- tex(ddm)
  expect_match(out, paste0("\\text{boundary} \\cdot \\mathrm{exp}(\\text{boundary\\_speed} \\cdot ",
    "\\text{speed})\\\\ \n\\text{ndt}\\\\ \n0.5"), fixed = TRUE)
  expect_match(out, "\\textrm{WIENER}", fixed = TRUE)
  expect_match(out, "X(0) = w_{1}(t)\\,a_{1}(t)", fixed = TRUE)
  expect_match(out, "\\text{rt}(t) = \\begin{cases}", fixed = TRUE)
  expect_no_match(out, "hat{Y}", fixed = TRUE)
  expect_no_match(out, "effective measurement covariance", fixed = TRUE)
  # Predictors that only other cells read are not inputs to the dynamics.
  expect_no_match(out, "TDPREDEFFECT", fixed = TRUE)
  # Trial to trial variability, where the model has it.
  expect_no_match(out, "Uniform", fixed = TRUE)
  varied <- tex(ctModelDDM(name = "rt", sv = TRUE, ndtrange = TRUE, biasrange = 0.1,
    contaminant = TRUE))
  expect_match(varied, "\\epsilon_{1}(t) \\sim \\mathrm{N}\\left(0,\\left[\\text{sv}\\right]^2",
    fixed = TRUE)
  expect_match(varied, "T_{1}(t) \\sim \\mathrm{Uniform}\\left(\\bar{T}_{1}(t) \\pm \\tfrac{1}{2}\\,\\text{ndtrange}",
    fixed = TRUE)
  expect_match(varied, "w_{1}(t) \\sim \\mathrm{Uniform}\\left(\\bar{w}_{1}(t) \\pm \\tfrac{1}{2}\\,0.1",
    fixed = TRUE)
  expect_match(varied, "either response, at a time", fixed = TRUE)

  mixed <- suppressMessages(ctModel(type = "ct", latentNames = "eta", silent = TRUE,
    manifestNames = c("b1", "b2", "o1", "x1", "x2", "rt"),
    manifesttype = c(1, 1, 2, 4, 4, 5), ncategories = c(0, 0, 4, 0, 0, 0),
    censormin = c(NA, NA, NA, 0, 1, NA), censormax = c(NA, NA, NA, NA, 7, NA),
    ASYMPTOTES = rbind(c("guess", NA), c(NA, 0.9)),
    RESPONSE = rbind(NA, NA, NA, NA, c(0.5, "power"), NA),
    LAMBDA = matrix(1, 6, 1), T0MEANS = matrix(0)))
  for (split in c(TRUE, FALSE)) {
    out <- tex(mixed, splitMeasurement = split)
    expect_match(out, "\\text{guess}+\\left(1-\\text{guess}\\right)\\operatorname{logit}^{-1}\\left(\\nu_{1}(t)\\right)",
      fixed = TRUE)
    expect_match(out, "0.9\\,\\operatorname{logit}^{-1}\\left(\\nu_{2}(t)\\right)", fixed = TRUE)
    expect_match(out, "0 & \\text{threshold\\_o1\\_2} & \\text{threshold\\_o1\\_3}", fixed = TRUE)
    expect_match(out, "\\text{x1}(t) = \\max\\left(\\hat{Y}_{4}(t)+\\epsilon_{4}(t),0\\right)",
      fixed = TRUE)
    expect_match(out, "G\\left(r-0.5\\right) < \\hat{Y}_{5}(t)+\\epsilon_{5}(t)", fixed = TRUE)
    expect_match(out, "\\textrm{WIENER}", fixed = TRUE)
    # The choice and response time is in no row of the others' equations.
    expect_no_match(out, "hat{Y}_{6}", fixed = TRUE)
  }
  # A count's MANIFESTVAR is the sd of a normal term on its log rate.
  counts <- function(sd) tex(ctModel(type = "ct", latentNames = "eta", silent = TRUE,
    manifestNames = "c1", manifesttype = 3, LAMBDA = matrix(1), MANIFESTVAR = matrix(sd)))
  expect_match(counts("disp"), "\\exp\\left(\\nu_{1}(t)+\\xi_{1}(t)\\right)", fixed = TRUE)
  expect_match(counts("disp"), "\\xi_{1}(t) \\sim \\mathrm{N}\\left(0,\\left[\\text{disp}\\right]^2\\right)",
    fixed = TRUE)
  expect_no_match(counts(0), "xi_{1}", fixed = TRUE)
})

test_that("the transforms of the varying parameters are written out on the raw scale", {
  ddm <- ctModelDDM(name = "rt")
  tex <- function(...) ctModelLatex(ddm, tex = FALSE, compile = FALSE, open = FALSE, ...)
  # Inline, each parameter is its transform of a raw value on the same row,
  # and those values are what the normal distributes.
  expect_match(tex(), paste0("}_{\\vect{\\phi}(i)} = \\begin{bmatrix}\n10 \\cdot \\tilde{\\phi}_{1}\\\\ \n",
    "\\mathrm{exp}(\\tilde{\\phi}_{2})\\\\ \n\\mathrm{exp}(\\tilde{\\phi}_{3}-2.303)\n\\end{bmatrix}, \\quad ",
    "\\tilde{\\vect{\\phi}}(i) \\sim \\mathrm{N}"), fixed = TRUE)
  expect_no_match(tex(), "tform", fixed = TRUE)
  # Below, named by parameter.
  expect_match(tex(transforms = "below"), paste0("\\begin{aligned}\\text{drift\\_mean} &= 10 \\cdot r \\\\ ",
    "\\text{boundary} &= \\mathrm{exp}(r) \\\\ \\text{ndt} &= \\mathrm{exp}(r-2.303)\\end{aligned}"),
    fixed = TRUE)
  expect_match(tex(transforms = "below"), "&r\\textrm{: the parameter's value before its transform",
    fixed = TRUE)
  # Or left out, with a note on tform in their place.
  expect_no_match(tex(transforms = "none"), "transforms:", fixed = TRUE)
  expect_match(tex(transforms = "none"), "applies each parameter's transform", fixed = TRUE)
  # The linearised distribution is of the transformed parameters.
  expect_no_match(tex(linearise = TRUE), "transforms", fixed = TRUE)
  # Which of them the process starts at.
  expect_match(tex(), "(t_0\\big)}_{\\vect{\\eta} (t_0)} = \\underbrace{\\begin{bmatrix}\n\\text{drift\\_mean}",
    fixed = TRUE)

  render <- function(transform, raw) ctsem:::.ctLatexMath(transform, c(param = raw), digits = 3)
  expect_equal(render("param", "r"), "r")
  expect_equal(render("-(1e-06 + 2 * log1p_exp(-(2 * param)))", "r"),
    "-(10^{-6}+2 \\cdot \\mathrm{log1p\\_exp}(-(2 \\cdot r)))")
  expect_equal(render("0.00025 * param + other", "r"),
    "2.5 \\cdot 10^{-4} \\cdot r+\\text{other}")
})

# A stationary start is no parameter of the subject's: as a row of the
# distribution it read as a random effect with a mean called 'stationary'.
test_that("a stationary start is written beside the parameter distribution", {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
    manifestNames = c("a", "b"), latentNames = c("x", "y"), silent = TRUE,
    T0MEANS = matrix("stationary", 2, 1), T0VAR = matrix("stationary", 2, 2))))
  tex <- ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE)
  expect_no_match(tex, "T0MEANS\\_", fixed = TRUE)
  expect_no_match(tex, "\\text{stationary}", fixed = TRUE)
  expect_match(tex, "Subject\\linebreak parameter", fixed = TRUE)
  expect_match(tex, "\\sim \\mathrm{N} \\left(\\vect{\\eta}_{\\infty}, \\vect{\\Sigma}_{\\infty}\\right)", fixed = TRUE)
  expect_match(tex, "the mean and covariance the processes settle into", fixed = TRUE)
  # Some initial conditions stationary: those cells say so, the others are
  # as written.
  part <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
    manifestNames = c("a", "b"), latentNames = c("x", "y"), silent = TRUE,
    T0MEANS = matrix(c("stationary", "t0y"), 2, 1))))
  tex <- ctModelLatex(part, tex = FALSE, compile = FALSE, open = FALSE)
  expect_match(tex, "\\text{stationary}\\\\ \n\\text{t0y}", fixed = TRUE)
  expect_no_match(tex, "T0MEANS\\_x", fixed = TRUE)
  expect_no_match(tex, "\\vect{\\eta}_{\\infty}", fixed = TRUE)
  expect_match(tex, "stationary: the processes start from the distribution they settle into", fixed = TRUE)
})

# T0MEANS holds the transformed value, and a varying initial state's mean
# stands beside a raw covariance: it was written over the raw mean.
test_that("a varying initial state keeps its raw mean on the raw scale", {
  m <- suppressMessages(ctModel(type = "ct", manifestNames = "Y1", latentNames = "x",
    LAMBDA = matrix(1), silent = TRUE))
  tex <- ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE)
  expect_match(tex, "\\text{raw\\_T0m\\_x}", fixed = TRUE)
  mats <- c(m, ctsem:::listOfMatrices(m$pars))
  mats$T0MEANS <- matrix(3)
  out <- ctsem:::ctModelLatexAugmentT0(popmeans = c(T0m_x = 0.3), ctm = mats,
    popcov = matrix(0.01, 1, 1, dimnames = list("T0m_x", "T0m_x")), timat = diag(0, 0))
  expect_equal(unname(out$popmeans["T0m_x"]), 0.3)
})

# A cell written as an expression is math, whoever wrote it and whatever it
# holds: as text, `<` printed as another character and `%%` stopped LaTeX.
test_that("expressions are shown as math", {
  render <- function(expression, known = character()) ctsem:::.ctLatexMath(expression,
    ctsem:::.ctLatexNumber(known, 3), latentNames = c("x", "y"), TDpredNames = "td",
    TIpredNames = "age")
  expect_equal(render("ifelse(x >= 0 && y < 1, a, b %% 2)"),
    "\\mathrm{ifelse}(\\eta_{1} \\geq 0 \\wedge \\eta_{2}<1, \\text{a}, \\text{b} \\bmod 2)")
  # All of a power is raised.
  expect_equal(render("a^(1 + b) * x^10"), "\\text{a}^{1+\\text{b}} \\cdot \\eta_{1}^{10}")
  # An estimate keeps its sign where it stands in for a name.
  expect_equal(render("a^2 - b * a + b", c(a = -0.5, b = -2)),
    "(-0.5)^{2}-(-2 \\cdot (-0.5))-2")
  expect_equal(render("a^2", c(a = 2.1e-5)), "(2.1 \\cdot 10^{-5})^{2}")
  # By place, and an element of another matrix.
  expect_equal(render("tipreds[1] + tdpreds[rowi, 1] + state[2] / expm1(DRIFT[2,1])"),
    "\\text{age}+\\text{td}+\\eta_{2}/\\mathrm{expm1}(\\vect{A}_{2,1})")
  expect_equal(render("b0 + s(x, k = 10)"), "\\text{b0}+\\mathrm{s}(\\eta_{1})")
})

test_that("a small estimate is not shown as zero", {
  number <- ctsem:::.ctLatexNumber
  expect_equal(number(c(12.34567, -0.0123456, 0.000123456, 0, 1e-12)),
    c("12.346", "-0.0123", "1.23 \\cdot 10^{-4}", "0", "0"))
  expect_equal(number(matrix(c("a", "0.5"), 1)), matrix(c("a", "0.5"), 1))
  # As written, for a model's own numbers.
  expect_equal(number(c("0.123456", "1e-05"), digits = NULL), c("0.123456", "10^{-5}"))
})

test_that("the cells of a model say all that the model does", {
  tex <- function(m, ...) ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE, ...)
  model <- function(...) suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta", LAMBDA = matrix(1), silent = TRUE, ...)))
  # References by place, resolved through as many cells as they go.
  expect_match(tex(model(PARS = c("a", "-exp(PARS[1,1]) * eta^2"), DRIFT = "2 * PARS[2,1]")),
    "2 \\cdot (-\\mathrm{exp}(\\text{a}) \\cdot \\eta_{1}^{2})", fixed = TRUE)
  # A transform that reads a state.
  expect_match(tex(model(DRIFT = "dr | -exp(param) * eta")),
    "-\\mathrm{exp}(\\text{dr}) \\cdot \\eta_{1}", fixed = TRUE)
  expect_match(tex(model(CINT = "ci", driftScaled = "CINT")),
    "\\text{ci} \\cdot \\vect{A}_{1,1}/\\mathrm{expm1}(\\vect{A}_{1,1})", fixed = TRUE)
  # A stated population mean is a number, on the scale of the distribution.
  expect_match(tex(model(CINT = "ci=2||TRUE", MANIFESTMEANS = 0)),
    "\\text{raw\\_T0m\\_eta}\\\\ \n0.2", fixed = TRUE)

  # Effects that share a name are one coefficient for a predictor, and a fixed
  # effect is its value.
  effects <- ctModelBuildTIeffects(model(TIpredNames = c("age", "sex"),
    CINT = "ci||||age=shared, sex=0.5", T0MEANS = "t0||||age=shared, sex",
    MANIFESTMEANS = 0))
  expect_equal(effects[c("t0", "ci"), "age"], c(t0 = "shared_age", ci = "shared_age"))
  expect_equal(effects[c("t0", "ci"), "sex"], c(t0 = "t0_sex", ci = "0.5"))

  # A predictor acts at an instant in continuous time.
  impulse <- "\\sum_{u} \\vect{x}(u) \\, \\delta(t-u)"
  expect_match(tex(model(TDpredNames = "dose")), impulse, fixed = TRUE)
  expect_no_match(tex(suppressMessages(ctModel(type = "dt", manifestNames = "Y1",
    latentNames = "eta", LAMBDA = matrix(1), TDpredNames = "dose", silent = TRUE))),
    impulse, fixed = TRUE)
})

# An initial state has a T0VAR of its own unless its mean varies over subjects.
# With a covariate effect on that mean its variance was shown as 0, and two
# processes with one mean had one row, and one variance, between them.
test_that("the initial variance of each process is shown", {
  tex <- function(m) ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE)
  one <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta", LAMBDA = matrix(1), silent = TRUE, ...))
  for (m in list(one(TIpredNames = "age", T0MEANS = "t0||FALSE||age"),
      one(id = c("id", "study"), T0MEANS = "t0||study"))) {
    out <- tex(m)
    expect_match(out, "\\sim \\mathrm{N} \\left(\n              \\underbrace{\n        \\begin{bmatrix}\n\\text{t0}\n",
      fixed = TRUE)
    expect_match(out, "\\text{T0var\\_eta}", fixed = TRUE)
    expect_match(out, "centering{Subject\\linebreak parameter", fixed = TRUE)
  }
  two <- tex(suppressMessages(ctModel(type = "ct", manifestNames = c("a", "b"),
    latentNames = c("x", "y"), LAMBDA = diag(2), silent = TRUE,
    T0MEANS = matrix("t0||FALSE", 2, 1))))
  expect_match(two, "\\text{T0MEANS\\_x}_i\\\\ \n\\text{T0MEANS\\_y}_i", fixed = TRUE)
  expect_match(two, "\\text{t0}\\\\ \n\\text{t0}", fixed = TRUE)
  expect_match(two, "\\text{T0cov\\_2\\_1} & \\text{T0cov\\_2\\_2}", fixed = TRUE)
})

# A fit's T0 cells are placeholders; its model carries what ctFit's setup
# marked: every initial condition under stationary = TRUE, single cells in
# t0stationary, whose T0VAR blocks are marked throughout.
test_that("a fit's stationary marks are read from its model", {
  all <- ctsem:::.ctLatexStationaryMarks(list(n.latent = 2, stationary = 1L))
  expect_true(all$full)
  part <- ctsem:::.ctLatexStationaryMarks(list(n.latent = 3, stationary = 0L,
    t0stationary = list(means = c(TRUE, FALSE, FALSE), block = c(1L, 1L, 0L))))
  expect_false(part$full)
  expect_equal(part$mean, c(TRUE, FALSE, FALSE))
  expect_equal(which(part$cov, arr.ind = TRUE), cbind(row = c(1L, 2L, 2L), col = c(1L, 1L, 2L)))
})

test_that("a fit's stationary start is not shown as the placeholder it holds", {
  fit <- ctstantestfit
  start <- fit$ctstanmodelbase$pars$matrix %in% c("T0MEANS", "T0VAR")
  fit$ctstanmodelbase$pars$param[start] <- "stationary"
  fit$ctstanmodelbase$pars$value[start] <- NA
  tex <- ctModelLatex(fit, linearise = FALSE, tex = FALSE, compile = FALSE, open = FALSE)
  expect_match(tex, "\\vect{\\eta}_{\\infty}, \\vect{\\Sigma}_{\\infty}", fixed = TRUE)
  expect_no_match(tex, "T0MEANS\\_", fixed = TRUE)
})

test_that("the reduced form has the model's time, dimensions and indicators", {
  tex <- function(...) ctModelLatex(suppressMessages(ctModel(silent = TRUE, ...)),
    minimal = TRUE, tex = FALSE, compile = FALSE, open = FALSE)
  ct <- tex(type = "ct", manifestNames = c("a", "b", "c"), latentNames = c("x", "y"),
    LAMBDA = cbind(c(1, "l2", 0), c(0, 0, 1)), TDpredNames = "dose")
  expect_match(ct, "d\\eta(t) &= \\left(\\mathbf{A} \\eta(t)+\\mathbf{M} \\chi(t)\\right) dt+\\mathbf{G} d\\mathbf{W}(t)",
    fixed = TRUE)
  # Lambda has a row a manifest and a column a process.
  expect_match(ct, paste0("\\eta(t) & \\mathbf{A} & \\mathbf{M} & \\chi(t) & \\mathbf{G} & ",
    "d\\mathbf{W}(t) & \\Lambda & \\tau & \\mathbf{y}(t) & \\epsilon(t) & \\Theta \\\\\n\\hline\n",
    "2 & 2 \\times 2 & 2 \\times 1 & 1 & 2 \\times 2 & 2 & 3 \\times 2 & 3 & 3 & 3 & 3 \\times 3"),
    fixed = TRUE)
  expect_match(ct, "\\chi(t) &= \\sum_{u}", fixed = TRUE)
  # The document shows displayed equations, so the table is in one.
  expect_match(ct, "\\begin{equation*}\n\\begin{gathered}\n\\begin{array}", fixed = TRUE)

  dt <- tex(type = "dt", manifestNames = "a", latentNames = "x", LAMBDA = matrix(1))
  expect_match(dt, "\n\\eta(t) &= \\mathbf{A} \\eta(t-1)+\\mathbf{G} \\mathbf{W}(t)", fixed = TRUE)
  expect_no_match(dt, "d\\mathbf{W}(t)", fixed = TRUE)

  # A choice and response time has no error term; a count's MANIFESTVAR is on
  # its log rate.
  choice <- tex(type = "ct", manifestNames = "rt", latentNames = "x", LAMBDA = matrix(1),
    manifesttype = 5)
  expect_match(choice, "Wiener", fixed = TRUE)
  expect_no_match(choice, "epsilon", fixed = TRUE)
  count <- tex(type = "ct", manifestNames = c("a", "n"), latentNames = "x",
    LAMBDA = matrix(1, 2, 1), manifesttype = c(0, 3), MANIFESTVAR = matrix(c("e", 0, 0, "disp"), 2))
  expect_match(count, "\\exp(\\nu_{2}(t)+\\xi_{2}(t))", fixed = TRUE)
})

test_that("named curves, their slopes and a shaped response transform are written", {
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("a", "b"),
    latentNames = c("eta1", "eta2"), LAMBDA = diag(2), manifesttype = c(4, 0),
    censormin = c(0, -Inf), censormax = c(100, Inf),
    RESPONSE = matrix(c("0.5", "s(k = 6)", "0", "1"), 2, 2, byrow = TRUE),
    CINT = c("s(eta1, name = 'f')", "2 * ds(eta1, name = 'f') + s(eta2, monotone = TRUE)")))
  tex <- ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE)
  expect_match(tex, "\\mathrm{f}(\\eta_{1})", fixed = TRUE)
  expect_match(tex, "2 \\cdot \\mathrm{f}'(\\eta_{1})+\\mathrm{s}(\\eta_{2})", fixed = TRUE)
  expect_match(tex, "\\mathrm{s}(), \\mathrm{f}()\\textrm{ are smooth functions", fixed = TRUE)
  expect_match(tex, "G\\left(0\\right) = 0, \\; G \\textrm{ smooth and increasing}", fixed = TRUE)
})

# One fit for the cells a fit has to be asked about: a covariate in a cell, a
# cell reached through another, a smooth, and a fixed effect on an initial mean.
test_that("a julia fit's cells keep what they read", {
  skip_on_cran()
  skip_without_julia()
  set.seed(3)
  n <- 12
  d <- do.call(rbind, lapply(seq_len(n), function(i) data.frame(id = i, time = 0:9,
    Y1 = as.numeric(stats::arima.sim(list(ar = 0.5), 10)), age = stats::rnorm(1),
    sex = i %% 2)))
  m <- suppressMessages(ctModel(type = "ct", manifestNames = "Y1", latentNames = "eta",
    LAMBDA = matrix(1), TIpredNames = c("age", "sex"), silent = TRUE,
    PARS = c("b0", "b1", "a", "-log1p_exp(a) * (1 + 0.1 * eta^2)"), DRIFT = "PARS[4,1]",
    CINT = "s(eta, k = 4)", MANIFESTMEANS = "b0 + b1 * age",
    T0MEANS = "t0||FALSE||sex=0.5"))
  fit <- suppressWarnings(suppressMessages(ctFit(d, m, backend = "julia", cores = 1,
    priors = TRUE, optimcontrol = list(estonly = TRUE))))
  tex <- ctModelLatex(fit, tex = FALSE, compile = FALSE, open = FALSE)
  est <- ctsem:::.ctLatexRawEstimates(fit)
  shown <- function(x) ctsem:::.ctLatexNumber(unname(x), 3)
  b1 <- shown(est["b1"])
  expect_match(tex, paste0(shown(est["b0"]), if (!startsWith(b1, "-")) "+", b1,
    " \\cdot \\text{age}"), fixed = TRUE)
  expect_match(tex, paste0("-\\mathrm{log1p\\_exp}(", shown(est["a"]),
    ") \\cdot (1+0.1 \\cdot \\eta_{1}^{2})"), fixed = TRUE)
  expect_match(tex, "\\mathrm{s}(\\eta_{1})", fixed = TRUE)
  expect_no_match(tex, "PARS", fixed = TRUE)
  expect_equal(ctsem:::.ctBackendRawTipredEffects(fit),
    matrix(c(0, 0.5), 1, dimnames = list("t0", c("age", "sex"))))
  # Its initial variance, beside a mean that depends on a covariate: as a
  # variance, and as the standard deviation the model holds.
  sd <- ctCollapse(ctExtract(fit)$pop_T0VAR, 1, mean)
  expect_match(tex, paste0("\\begin{bmatrix}\n", shown(sd^2), "\n\\end{bmatrix}"), fixed = TRUE)
  expect_match(tex, "\\textrm{T0cov}", fixed = TRUE)
  cells <- ctModelLatex(fit, tex = FALSE, compile = FALSE, open = FALSE, covariances = FALSE)
  expect_match(cells, paste0("\\mathrm{cov}\\left\\{\\begin{bmatrix}\n", shown(sd)), fixed = TRUE)
})

test_that("covariance matrices are shown as covariances where their cells are numbers", {
  tex <- function(m, ...) ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE, ...)
  fixed <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = c("e1", "e2"), LAMBDA = diag(2), silent = TRUE,
    DIFFUSION = matrix(c(1, 0.3, 0, 0.5), 2), MANIFESTVAR = diag(0.5, 2),
    MANIFESTMEANS = matrix(0, 2, 1), T0MEANS = matrix(0, 2, 1), T0VAR = diag(2)))
  diffusion <- ctsem:::.ctCovForward(matrix(c(1, 0.3, 0, 0.5), 2), fixed$covmattransform,
    matrix(FALSE, 2, 2))
  out <- tex(fixed)
  expect_match(out, paste0("\\mathrm{root}\\left\\{\n      \\begin{bmatrix}\n1 & ",
    ctsem:::.ctLatexNumber(diffusion[1, 2])), fixed = TRUE)
  expect_match(out, "\\textrm{DIFFUSIONcov}", fixed = TRUE)
  expect_match(out, "\\vect{\\epsilon}(t) \\sim \\mathrm{N}\\left(\\mathbf{0}, \\vect{\\Theta}\\right)",
    fixed = TRUE)
  expect_match(out, "0.25 & 0\\\\ \n0 & 0.25", fixed = TRUE)
  expect_match(out, "\\textrm{MANIFESTcov}", fixed = TRUE)
  expect_match(out, "\\textrm{T0cov}", fixed = TRUE)
  # Only the operators shown are defined.
  expect_no_match(out, "mathrm{cov}", fixed = TRUE)
  expect_match(out, "\\mathrm{root}\\textrm{ gives", fixed = TRUE)
  # The cells as specified.
  cells <- tex(fixed, covariances = FALSE)
  expect_match(cells, "\\mathrm{root}\\left\\{\n      \\mathrm{cov}\\left\\{", fixed = TRUE)
  expect_match(cells, "\\textrm{MANIFESTVAR}", fixed = TRUE)
  expect_match(cells, "\\mathrm{cov}\\textrm{ gives", fixed = TRUE)
  # Parameters: as specified, inside cov{}.
  free <- tex(suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta", LAMBDA = diag(1), silent = TRUE)))
  expect_match(free, "\\vect{\\Theta} = \\underbrace{\\mathrm{cov}\\left\\{", fixed = TRUE)
  expect_no_match(free, "MANIFESTcov", fixed = TRUE)
  # A stan fit's covariances are its own.
  fit <- ctstantestfit
  shown <- ctsem:::.ctLatexNumber(ctCollapse(ctExtract(fit)$pop_DIFFUSIONcov, 1, mean), 3)
  expect_match(tex(fit), paste0("\\begin{bmatrix}\n", shown[1, 1], " & ", shown[1, 2],
    "\\\\ \n", shown[2, 1], " & ", shown[2, 2], "\n\\end{bmatrix}"), fixed = TRUE)
})

test_that("parameters that only covariates change are not in the covariances", {
  tex <- function(m, ...) ctModelLatex(m, tex = FALSE, compile = FALSE, open = FALSE, ...)
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta", LAMBDA = diag(1), TIpredNames = c("age", "sex"),
    MANIFESTMEANS = 0, CINT = "ci", tipredDefault = TRUE, silent = TRUE)))
  out <- tex(m, transforms = "below")
  # The distribution is over the two varying parameters; the others have a
  # line of their own, with their covariate effects.
  expect_match(out, "rawPCov\\_2\\_2}\n\\end{bmatrix}", fixed = TRUE)
  expect_match(out, "Parameters\\linebreak given by\\linebreak covariates", fixed = TRUE)
  expect_match(out, paste0("\\text{drift\\_eta}_i\\\\ \n\\text{diff\\_eta}_i\\\\ \n",
    "\\text{mvarY1}_i\n\\end{bmatrix}"), fixed = TRUE)
  expect_match(out, "\\text{raw\\_drift\\_eta\\_age} & \\text{raw\\_drift\\_eta\\_sex}",
    fixed = TRUE)
  # One line for each transform, naming the parameters that share it, on both
  # lines.
  expect_match(out, "\\text{T0m\\_eta}, \\text{ci} &= 10 \\cdot r", fixed = TRUE)
  expect_match(out, "\\text{mvarY1} &= 10^{-10}", fixed = TRUE)
  # Inline, their raw values are a vector of their own.
  expect_match(tex(m), "10^{-10}+5 \\cdot \\mathrm{log1p\\_exp}(2 \\cdot \\tilde{\\psi}_{3})", fixed = TRUE)
  expect_match(tex(m), "\\tilde{\\vect{\\psi}}(i) =", fixed = TRUE)
  # A covariate with no effect on the varying parameters is not beside them.
  some <- suppressWarnings(suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta", LAMBDA = diag(1), TIpredNames = c("age", "sex"),
    MANIFESTMEANS = 0, CINT = "ci||TRUE||age", DRIFT = "dr||FALSE||sex", silent = TRUE)))
  out <- tex(some)
  expect_match(out, "\\text{raw\\_ci\\_age}", fixed = TRUE)
  expect_match(out, "\\begin{bmatrix}\n\\text{age}\n\\end{bmatrix}", fixed = TRUE)
  expect_match(out, "\\begin{bmatrix}\n\\text{sex}\n\\end{bmatrix}", fixed = TRUE)
  # Without random effects, the distribution is of the initial state alone.
  none <- suppressWarnings(suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta", LAMBDA = diag(1), TIpredNames = "age", MANIFESTMEANS = 0,
    T0MEANS = 0, DRIFT = "dr||FALSE||age", silent = TRUE)))
  out <- tex(none, transforms = "below")
  expect_match(out, "\\begin{bmatrix}\n\\text{T0MEANS\\_eta}_i\n\\end{bmatrix}", fixed = TRUE)
  expect_match(out, "\\begin{bmatrix}\n\\text{dr}_i\n\\end{bmatrix}}_{\\vect{\\psi}(i)}", fixed = TRUE)
  expect_match(out, "\\text{dr} &= -(10^{-6}+2 \\cdot \\mathrm{log1p\\_exp}(-(2 \\cdot r)))",
    fixed = TRUE)
  expect_match(out, "\\text{T0MEANS\\_eta} &= r", fixed = TRUE)
})

test_that("a fitted cell keeps its expression where it reads a parameter that varies", {
  fit <- ctstantestfit
  pars <- fit$ctstanmodelbase$pars
  cell <- which(pars$matrix == "CINT" & pars$row == 1)
  expect_true(pars$param[cell] %in% rownames(ctCollapse(ctExtract(fit)$rawpopcov, 1, mean)) ||
    isTRUE(pars$indvarying[cell]))
  name <- pars$param[cell]
  pars$param[cell] <- paste0(name, " * DRIFT[1,1] / expm1(DRIFT[1,1])")
  pars$transform[cell] <- NA
  fit$ctstanmodelbase$pars <- pars
  found <- ctsem:::.ctLatexDistributionCells(pars, name)
  expect_equal(found[, c("matrix", "row", "col")],
    data.frame(matrix = "CINT", row = 1L, col = 1L, stringsAsFactors = FALSE))
  expect_equal(nrow(ctsem:::.ctLatexDistributionCells(pars, "other")), 0L)
  tex <- ctModelLatex(fit, linearise = FALSE, tex = FALSE, compile = FALSE, open = FALSE)
  raw <- ctsem:::.ctLatexRawEstimates(fit)[[name]]
  expect_match(tex, paste0(ctsem:::.ctLatexNumber(raw), " \\cdot \\vect{A}_{1,1}/\\mathrm{expm1}(\\vect{A}_{1,1})"),
    fixed = TRUE)
  expect_match(tex, "keeps its expression", fixed = TRUE)
})
