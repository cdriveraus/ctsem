# A fit saved by ctsem 3.11.1, read by this version.
#
# 3.11.1 wrote matsetup with nine columns, the index of a state a cell reads
# in `param`, and the (-1, 1) map on a covariance off-diagonal as a transform
# in the parameter table. This version reads a tenth column, `stateref`, and
# applies the map inside the covariance construction. A saved fit is brought
# to this layout where the stan program is set up (`.ctStandataUpgrade()`),
# and a saved model where ctFit() sets it up (`.ctLegacyCovTransformDrop()`).
#
# The fixture is a fit made by ctsem 3.11.1 on ctstantestdat, with a drift
# that reads a state (so its matsetup holds state references) and the 3.11.1
# default transform on DIFFUSION[2,1]. The compiled program object, rstan's
# fit object, the generated data and most stored draws were removed to keep
# the file small; `kalman` holds 3.11.1's own ctKalman() priors for subjects
# 1 and 2. How it was made: CT-SEM/scripts/ctsem3-saved-fit-fixture-2026-12/.

if (requireNamespace('testthat', quietly = TRUE)) {

  saved_3x_fit <- function() {
    fx <- readRDS(testthat::test_path('fixtures', 'ctsem-3.11.1-fit.rds'))
    # A saved stanmodel runs the installed package's compiled program, found
    # by name, so the program put back here is the one it would have run.
    fx$fit$stanmodel <- ctsem:::stanmodels$ctsm
    fx$fit$stanfit$stanfit <- methods::new('stanfit')
    fx
  }

  test_that('a fit saved by ctsem 3.11.1 computes what 3.11.1 computed', {
    skip_on_cran()
    fx <- saved_3x_fit()
    fit <- fx$fit
    expect_identical(class(fit), 'ctStanFit')
    expect_equal(ncol(fit$standata$matsetup), 9L)

    # At the estimate, the stan program reproduces the quantities 3.11.1
    # stored: the state-dependent drift per subject, the covariances built
    # with the old transform, and each row's log likelihood.
    sd <- ctsem:::.ctStandataUpgrade(fit$standata)
    expect_equal(ncol(sd$matsetup), 10L)
    tp <- ctsem:::stan_constrainsamples(sm = fit$stanmodel, standata = sd,
      samples = matrix(fit$stanfit$rawest, nrow = 1), cores = 1, quiet = TRUE)
    stored <- fit$stanfit$transformedparsfull
    for (m in c('pop_DRIFT', 'pop_DIFFUSIONcov', 'pop_MANIFESTcov',
      'pop_asymDIFFUSIONcov', 'subj_DRIFT', 'subj_T0MEANS', 'llrow')) {
      expect_equal(tp[[m]], stored[[m]], tolerance = 1e-8, info = m)
    }

    # The functions that run the stan program on the fit.
    k <- as.data.frame(suppressMessages(ctKalman(fit, subjects = 1:2)))
    k <- k[k$Element %in% 'yprior', names(fx$kalman)]
    rownames(k) <- NULL
    expect_equal(k$value, fx$kalman$value, tolerance = 1e-8)
    expect_equal(k$sd, fx$kalman$sd, tolerance = 1e-8)
    drift <- suppressMessages(ctCalcPerDraw(fit, function(m) m$DRIFT[1, 2],
      nsamples = 3))
    expect_true(all(is.finite(unlist(drift))))
  })

  test_that('a model saved by ctsem 3.11.1 is fitted with one covariance map', {
    skip_on_cran()
    base <- saved_3x_fit()$fit$ctstanmodelbase
    cell <- base$pars$matrix %in% 'DIFFUSION' & base$pars$param %in% 'diff21'
    expect_identical(base$pars$transform[cell], ctsem:::.CT_LEGACY_COR_TRANSFORM)
    dat <- ctstantestdat[, c('id', 'time', 'Y1', 'Y2')]
    p <- suppressWarnings(suppressMessages(ctFit(datalong = dat, model = base,
      fit = FALSE, cores = 1L, verbose = 0L, backend = 'stan')))
    ms <- p$standata$matsetup
    row <- ms[, 7] == 4 & ms[, 1] == 2 & ms[, 2] == 1
    expect_equal(unname(ms[row, 4]), 0)
    expect_equal(unname(p$standata$matvalues[row, 'multiplier']), 1)
    expect_equal(unname(p$standata$matvalues[row, 'offset']), 0)
  })
}
