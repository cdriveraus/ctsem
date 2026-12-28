# covmattransform reaching the engine, and meaning the same thing on both
# backends.
#
# This setting has a history: it was validated in R and then ignored by the
# julia path, which reads as support -- a 'cholesky' model sat 3.76 log units
# from the same model on stan with no error and no warning. So the assertions
# here are mostly about the setting actually changing the answer, not about the
# answer itself.

if (requireNamespace('testthat', quietly = TRUE)) {

  covmat_model <- function(tf, k = 2L) {
    DR <- matrix(0, k, k); diag(DR) <- paste0('dr', 1:k, '|-log1p_exp(param)')
    DF <- matrix(0, k, k)
    for (i in 1:k) for (j in 1:i) {
      DF[i, j] <- if (i == j) paste0('df', i, '|log1p_exp(param)')
      else paste0('dfc', i, '_', j)
    }
    MV <- matrix(0, k, k); diag(MV) <- paste0('mv', 1:k, '|log1p_exp(param)')
    m <- suppressMessages(ctModel(type = 'ct', n.latent = k, n.manifest = k,
      LAMBDA = diag(k), manifestNames = paste0('Y', 1:k),
      latentNames = paste0('eta', 1:k), DRIFT = DR, DIFFUSION = DF,
      MANIFESTVAR = MV, CINT = matrix(0, k, 1), MANIFESTMEANS = matrix(0, k, 1),
      T0MEANS = matrix(0, k, 1), T0VAR = diag(1, k)))
    m$covmattransform <- tf
    m
  }
  covmat_data <- function(k = 2L, nsub = 12L, nt = 6L) {
    set.seed(4)
    d <- data.frame(id = rep(seq_len(nsub), each = nt),
      time = rep(seq_len(nt) - 1, nsub))
    for (i in 1:k) d[[paste0('Y', i)]] <- rnorm(nsub * nt)
    d
  }

  test_that("the covariance construction code is the same on both backends", {
    expect_equal(ctsem:::.ctCovMatCode(covmat_model('rawcorr')), 0L)
    expect_equal(ctsem:::.ctCovMatCode(covmat_model('z')), 2L)
    # and the stan path derives the same code from the same setting
    for (tf in c('rawcorr', 'z')) {
      m <- covmat_model(tf)
      expect_equal(ctsem:::.ctCovMatCode(m),
        if (identical(tf, 'z')) 2L else 0L)
    }
  })

  # 'cholesky' used to be here: the engine could not build the factor form, so
  # it was refused by name. It builds it now, and what is left refused is
  # 'rawcorr_indep' -- not because the engine cannot build it but because it
  # selects the same construction as 'rawcorr' and differs only in the prior,
  # so accepting it would accept a setting that does nothing.
  test_that("an unsupported covmattransform is refused by name", {
    skip_on_cran()
    expect_error(suppressMessages(ctFit(datalong = covmat_data(),
      model = covmat_model('rawcorr_indep'), backend = 'julia', fit = FALSE,
      cores = 1L)), 'rawcorr_indep')
  })

  test_that("covmattransform reaches the julia spec", {
    skip_on_cran()
    codes <- c(rawcorr = 0L, cholesky = 1L, z = 2L)
    for (tf in names(codes)) {
      p <- suppressWarnings(suppressMessages(ctFit(datalong = covmat_data(),
        model = covmat_model(tf), backend = 'julia', fit = FALSE, cores = 1L)))
      expect_equal(p$covmatcode, codes[[tf]], info = tf)
      # The engine builds 'z' where a call names no construction, so the call
      # names it for every model, 'rawcorr' (0) among them.
      expect_identical(ctsem:::.ctJuliaObjectiveInputs(p)$ekf$covmatcode,
        codes[[tf]], info = tf)
    }
    # A specification from before the setting existed is a 'rawcorr' model.
    p$covmatcode <- NULL
    expect_identical(ctsem:::.ctJuliaObjectiveInputs(p)$ekf$covmatcode, 0L)
  })

  # The one that would have caught the bug this test file was written for: the
  # objective cache keyed on everything except the construction, so a 'z' model
  # built after a 'rawcorr' one was handed the earlier objective and returned
  # the earlier likelihood, identical to eight decimal places.
  test_that("the objective cache distinguishes the constructions", {
    skip_on_cran()
    p0 <- suppressWarnings(suppressMessages(ctFit(datalong = covmat_data(),
      model = covmat_model('rawcorr'), backend = 'julia', fit = FALSE,
      cores = 1L)))
    pz <- suppressWarnings(suppressMessages(ctFit(datalong = covmat_data(),
      model = covmat_model('z'), backend = 'julia', fit = FALSE, cores = 1L)))
    expect_false(identical(ctsem:::.ctJuliaObjectiveKey(p0),
      ctsem:::.ctJuliaObjectiveKey(pz)))
  })

  test_that("covmattransform='z' changes the likelihood and keeps its gradient", {
    skip_on_cran()
    dat <- covmat_data()
    got <- list()
    for (tf in c('rawcorr', 'z')) {
      p <- suppressWarnings(suppressMessages(ctFit(datalong = dat,
        model = covmat_model(tf), backend = 'julia', fit = FALSE, cores = 1L)))
      np <- ctsem:::.ctBackendNpar(p)
      set.seed(7); pars <- rnorm(np, 0, 0.05)
      g <- ctsem:::ctFitObjective(p, pars = pars, gradient = TRUE)
      got[[tf]] <- g$value
      # the reverse pass has to honour the same setting the forward did, or the
      # gradient describes a different model than the likelihood
      ll <- function(q) ctsem:::ctFitObjective(p, pars = q,
        gradient = FALSE)$value
      h <- 1e-5
      idx <- unique(round(seq(1, np, length.out = 4)))
      fd <- vapply(idx, function(i) {
        a <- pars; a[i] <- a[i] + h; b <- pars; b[i] <- b[i] - h
        (ll(a) - ll(b)) / (2 * h) }, numeric(1))
      expect_equal(g$gradient[idx], fd, tolerance = 1e-4)
    }
    expect_false(isTRUE(all.equal(got$rawcorr, got$z)))
  })

  # With every covariance diagonal, 'z' and 'cholesky' are one model: both are
  # D^2 exactly ('cholesky' is the factor's tcrossprod). 'z' then skips its
  # matrix exponential and the exponential's Frechet derivative (cov_expm.jl,
  # `_expm_cov_diagonal`), so this compares that shortcut against other code,
  # value and gradient. Not 'rawcorr': its correlation square root carries a
  # 1e-5 regulariser, so its D^2 is only approximate (1.7e-4 in the log
  # likelihood here).
  test_that("diagonal covariances give the same model under 'z' and 'cholesky'", {
    skip_on_cran()
    k <- 5L
    set.seed(4)
    dat <- data.frame(id = rep(1:10, each = 6), time = rep(0:5, 10))
    for (i in 1:k) dat[[paste0('Y', i)]] <- rnorm(60)
    dat$Y5[dat$id > 5] <- NA
    got <- list()
    for (tf in c('cholesky', 'z')) {
      m <- suppressMessages(ctModel(type = 'ct', n.latent = 1, n.manifest = k,
        manifestNames = paste0('Y', 1:k), latentNames = 'eta',
        LAMBDA = matrix(c(1, paste0('l', 2:k)), k, 1),
        DRIFT = matrix('dr|-log1p_exp(param)'), DIFFUSION = matrix('df'),
        MANIFESTMEANS = matrix(paste0('mm', 1:k), k, 1),
        CINT = matrix(0), T0MEANS = matrix(0), T0VAR = matrix(1)))
      # No random effects: ctModel lets the intercepts vary by default, and
      # their population covariance has free correlations, where the two
      # constructions are different models.
      m$pars$indvarying <- FALSE
      m$covmattransform <- tf
      p <- suppressWarnings(suppressMessages(ctFit(datalong = dat, model = m,
        backend = 'julia', fit = FALSE, cores = 1L)))
      set.seed(9); pars <- rnorm(ctsem:::.ctBackendNpar(p), 0, 0.3)
      got[[tf]] <- ctsem:::ctFitObjective(p, pars = pars, gradient = TRUE)
    }
    expect_equal(got$z$value, got$cholesky$value, tolerance = 1e-12)
    expect_equal(as.numeric(got$z$gradient), as.numeric(got$cholesky$gradient),
      tolerance = 1e-10)
  })

  # A model or fit saved by ctsem 3.x carries the (-1, 1) map on a
  # covariance off-diagonal in its own parameter table. Used as saved, it is
  # applied twice: correlations come back shrunk towards zero with nothing
  # raised, which is how it went unnoticed on a shipped fixture here. The old
  # default is replaced by this version's; a 3.11.1 fit read whole is in
  # test-ctsem3-saved-fit.R.
  test_that('a covariance off-diagonal carrying the old transform is converted', {
    skip_on_cran()
    m <- covmat_model('rawcorr')
    off <- m$pars$matrix %in% c('DIFFUSION', 'MANIFESTVAR', 'T0VAR') &
      m$pars$row != m$pars$col & is.na(m$pars$value)
    expect_true(sum(off) > 0)

    # A model built by this version is left alone.
    expect_identical(ctsem:::.ctLegacyCovTransformDrop(m$pars), m$pars)

    # One carrying the old expression gets this version's.
    legacy <- m
    legacy$pars$transform[off] <- ctsem:::.CT_LEGACY_COR_TRANSFORM
    expect_identical(ctsem:::.ctLegacyCovTransformDrop(legacy$pars)$transform,
      m$pars$transform)

    # A hand-written transform on the same cell is kept.
    custom <- m
    custom$pars$transform[off] <- 'tanh(param)'
    expect_identical(ctsem:::.ctLegacyCovTransformDrop(custom$pars), custom$pars)

    # And the stored-standata shape, which is where a saved stan fit carries
    # it: transform code 3 with multiplier 2 and offset -1 on an off-diagonal
    # of matrix 4, 5 or 8. Columns are positional -- 1 row, 2 col, 4
    # transform, 7 matrix.
    p <- suppressWarnings(suppressMessages(ctFit(datalong = covmat_data(),
      model = m, fit = FALSE, cores = 1L, verbose = 0L, backend = 'stan')))
    sdat <- p$standata
    ms <- sdat$matsetup
    soff <- ms[, 7] %in% c(4, 5, 8) & ms[, 1] != ms[, 2] & ms[, 3] > 0
    expect_true(sum(soff) > 0)
    expect_identical(ctsem:::.ctStandataUpgrade(sdat), sdat)
    old <- sdat
    old$matsetup[soff, 4] <- 3L
    old$matvalues[soff, 'multiplier'] <- 2
    old$matvalues[soff, 'offset'] <- -1
    expect_identical(ctsem:::.ctStandataUpgrade(old), sdat)

    # A transform written by hand in 3.x into (-1, 1) cannot be converted:
    # a 3.x layout (nine columns) carrying one is reported, once.
    reset <- function() rm(list = ls(envir = ctsem:::.ct_legacy_covtransform),
      envir = ctsem:::.ct_legacy_covtransform)
    hand <- old
    hand$matvalues[soff, 'multiplier'] <- 1.8
    hand$matsetup <- hand$matsetup[, 1:9]
    reset()
    expect_warning(up <- ctsem:::.ctStandataUpgrade(hand), 'ctsem 3.x')
    expect_identical(up$matsetup[soff, 4], rep(3L, sum(soff)))
    expect_silent(ctsem:::.ctStandataUpgrade(hand))
    reset()
  })
}
