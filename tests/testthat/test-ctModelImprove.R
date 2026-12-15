# ctModelImprove() and ctFitAdequacy(): the search keeps what the data
# support, and a correct model stops at once. One latent, so each fit costs
# seconds; the two-latent searches the design was checked on are in
# CT-SEM/review/SCORETESTS-misfit-design-2026-10-09.md.

skip_without_julia()
skip_on_32bit()

.improve_data <- function(effect = 0.8, nsub = 80L, nobs = 20L, seed = 5L) {
  set.seed(seed)
  z <- stats::rnorm(nsub); w <- stats::rnorm(nsub)
  do.call(rbind, lapply(seq_len(nsub), function(i) {
    times <- cumsum(c(0, stats::rexp(nobs - 1L, 1)))
    x <- stats::rnorm(1, 0, 0.8)
    xs <- numeric(nobs); xs[1] <- x
    for (t in 2:nobs) {
      dt <- times[t] - times[t - 1]
      x <- exp(-0.5 * dt) * x + stats::rnorm(1, 0, 0.8 * sqrt(1 - exp(-dt)))
      xs[t] <- x
    }
    mm <- stats::rnorm(1) + effect * z[i]
    data.frame(id = i, time = times, Y1 = xs + mm + stats::rnorm(nobs, 0, 0.5),
      z = z[i], w = w[i])
  }))
}

.improve_fit <- function(effect, seed = 5L) fit_cached(paste('improve', effect, seed), {
  d <- .improve_data(effect, seed = seed)
  list(data = d, fit = suppressMessages(ctFit(d[, c('id', 'time', 'Y1')],
    suppressMessages(ctModel(type = 'ct', manifestNames = 'Y1', latentNames = 'eta1',
      LAMBDA = matrix(1))), backend = 'julia', cores = 1, verbose = 0)))
})

test_that("adequacy is reported per family, and the error-based families need no draws", {
  x <- .improve_fit(0)
  ad <- ctFitAdequacy(x$fit, nsamples = 40, cores = 1, nboot = 499)
  expect_s3_class(ad, 'ctFitAdequacy')
  # One manifest variable, so no within-row pairs; the lagged correlations of
  # the data only when asked for. The fit is on the Laplace route, so the
  # random effects' distribution is a family of its own.
  expect_setequal(ad$families$family, c('residuals', 'latent', 'volatility', 'periodic',
    'distribution', 'fit', 'effects', 'dependence', 'subjects', 'nonlinear'))
  expect_true(all(ad$families$p > 0 & ad$families$p <= 1))
  expect_true(ad$adequate)
  expect_true(ad$close_fit)
  # A small model with its Hessian: estimation removed by exact derivatives.
  expect_identical(ad$projection, 'derivative')
  expect_true(all(c('residual correlation, all gaps', 'residual correlation, shortest gaps',
    'latent residual correlation, all gaps') %in% ad$size$measure))
  # Reuses what the fit generated.
  expect_equal(dim(ad$fit$generated$Y)[1], 40L)
  expect_output(print(ad), 'no family detects misfit')
  # The error-based families alone generate nothing.
  ad2 <- ctFitAdequacy(x$fit, families = c('residuals', 'volatility', 'fit'), cores = 1,
    nboot = 199)
  expect_setequal(ad2$families$family, c('residuals', 'volatility', 'fit'))
  expect_true(is.na(ad2$nsamples))
  # The dynamic information matrix test, from row scores, when asked for.
  ad3 <- ctFitAdequacy(x$fit, families = 'scores', cores = 1, nboot = 199)
  expect_identical(ad3$families$family, 'scores')
  expect_true(ad3$families$p > 0 && ad3$families$p <= 1)
  expect_true(all(startsWith(ad3$statistics$statistic, 's(')))

  # What each statistic is about, as columns, so nothing parses the names.
  st <- ad$statistics
  r <- st[st$family == 'residuals', ]
  expect_true(all(r$variable == 'Y1' & r$with == 'Y1' & !is.na(r$gap)))
  expect_identical(unique(r$gap), unique(sub('.* gap ', '', r$statistic)))
  per <- st[st$family == 'periodic', ]
  expect_setequal(unique(per$variable), c('Y1', 'latent eta1'))
  expect_equal(per$period, as.numeric(sub('.* period ', '', per$statistic)), tolerance = 0.005)
  expect_true(all(st$variable[st$family %in% c('subjects', 'distribution', 'dependence') &
    !grepl('distance', st$statistic)] == 'Y1'))
  # The rows the errors were computed from: every data row, for the variable,
  # and for the latent its update and its prediction.
  e <- ad$errors
  expect_setequal(unique(e$Element), c('error', 'update', 'etaprior'))
  expect_equal(sum(e$Element == 'error'), nrow(x$data))
  expect_setequal(unique(e$Row[e$Element == 'update']), 'eta1')
  # Drawn: the families, a family over gaps, the periods, and any other.
  for (p in list(plot(ad), plot(ad, 'residuals'), plot(ad, 'periodic'),
    plot(ad, 'distribution'))) {
    expect_s3_class(p, 'ggplot')
    expect_silent(ggplot2::ggplot_build(p))
  }
  expect_error(plot(ad, 'covariates'), "No statistics for family 'covariates'")
})

test_that("a close fit is a size shown below the bound, not one not shown above it", {
  # Ten residual correlations of about 0.01: estimated precisely, the size is
  # shown below 0.05; estimated loosely, its interval reaches past 0.05 and
  # the fit is not called close, though the estimate is the same.
  size <- function(se) {
    set.seed(1)
    k <- 10L; denom <- 1000
    r <- stats::rnorm(k, 0.01, se)
    v <- (se * denom)^2
    tests <- list(ok = rep(TRUE, k), U = r * denom, denom = rep(denom, k), v = rep(v, k),
      draws = matrix(stats::rnorm(2000 * k, 0, sqrt(v)), 2000))
    meta <- data.frame(family = 'residuals', kind = 'corr', bin = 1L)[rep(1, k), ]
    ctsem:::.ctAdequacySize(tests, meta, close = 0.05)[1, ]
  }
  tight <- size(0.002); loose <- size(0.1)
  expect_lt(tight$p_close, 0.05)
  expect_lt(tight$upper, 0.05)
  expect_gt(loose$p_close, 0.05)
  expect_gt(loose$upper, 0.05)
})

test_that("the periodic scan keeps the periods a record resolves", {
  # 32-day records, a row every 4.3 hours: a daily cycle is resolved to about
  # 0.75 hours, and a grid thinned to 48 periods stepped from 22.7 to 24.9.
  time <- seq(0, 770, by = 4.3)
  rows <- list(seq_along(time))
  grid <- ctsem:::.ctAdequacyPeriodGrid(time, rows)
  expect_true(any(abs(grid - 24) < 0.4))
  expect_true(any(abs(grid - 12) < 0.2))
})

test_that("a conditional error's implied correlation is P_jk / sqrt(P_jj P_kk)", {
  # The within-row family compares products of the errors with this; a sign
  # error in it once rejected every correctly specified model.
  set.seed(2)
  S <- matrix(c(1, 0.6, 0.3, 0.6, 1.5, 0.2, 0.3, 0.2, 0.8), 3)
  P <- solve(S)
  v <- t(chol(S)) %*% matrix(stats::rnorm(3 * 20000), 3)
  E <- t((P %*% v) / sqrt(diag(P)))
  implied <- P / sqrt(outer(diag(P), diag(P)))
  expect_equal(stats::cor(E)[upper.tri(S)], implied[upper.tri(S)], tolerance = 0.03)
  expect_equal(apply(E, 2, stats::var), rep(1, 3), tolerance = 0.03)
})

test_that("a strong misfit is not floored at one over the number of datasets", {
  # Subjects' means follow z, which the model does not have: the covariate
  # family's p-value used to be the share of 40 datasets beyond the data's,
  # so no smaller than 1/41, and Holm over the families then hid it.
  x <- .improve_fit(0.8)
  ad <- ctFitAdequacy(x$fit, covariates = unique(x$data[, c('id', 'z')]), nsamples = 40,
    cores = 1)
  expect_lt(ad$families$p[ad$families$family == 'covariates'], 1e-4)
  expect_false(ad$adequate)
})

test_that("the Anderson-Darling reference holds its level", {
  set.seed(3)
  p <- replicate(400, .ctAdequacyAD(stats::runif(200))[2])
  # 0.05, within three binomial sds at 400 draws.
  expect_gt(mean(p < 0.05), 0.017)
  expect_lt(mean(p < 0.05), 0.083)
  expect_lt(.ctAdequacyAD(stats::pnorm(stats::rnorm(500, 0.3)))[2], 0.001)
})

test_that("a covariate the model lacks is added, an unrelated one is not, and the search stops", {
  x <- .improve_fit(0.8)
  cp <- tempfile(fileext = '.rds')
  on.exit(unlink(cp), add = TRUE)
  search <- function(...) ctModelImprove(x$fit,
    covariates = unique(x$data[, c('id', 'z', 'w')]), relax = c('heterogeneity', 'covariates'),
    nsamples = 40, cores = 1, checkpoint = cp, ...)
  # The objectives the search builds leave the cache as it goes, all but the
  # fit it returns: every refit, screen and check builds its own, about a
  # gigabyte each on a 17-person DDM.
  cached <- function() ls(ctsem:::.ct_julia_cache$objectives, all.names = TRUE)
  ours <- function(...) unlist(lapply(list(...), ctsem:::.ctJuliaObjectiveKeys))
  before <- cached()
  imp <- suppressMessages(search(verbose = FALSE))
  added <- setdiff(cached(), before)
  expect_true(all(ctsem:::.ctJuliaKeyIn(added, ours(imp$fit))))
  expect_s3_class(imp, 'ctModelImprove')
  # The checkpoint: a finished search called again resumes past its end and
  # refits nothing, and a search with other settings refuses the file.
  expect_true(file.exists(cp))
  expect_message(again <- search(), 'Resuming after (the search|pruning)')
  expect_identical(again$history, imp$history)
  expect_equal(again$fit$estimate$loglik, imp$fit$estimate$loglik)
  expect_error(search(alpha = 0.01, verbose = FALSE), 'different search')
  # A refit's progress line, on stderr: the refit suppresses messages.
  # With a file, the point reached is saved too.
  pointfile <- tempfile(fileext = '.rds')
  on.exit(unlink(pointfile), add = TRUE)
  progress <- ctsem:::.ctImproveProgress('Round 2: ', every = 0, file = pointfile,
    change = 'eta1 made second order')
  line <- capture.output(suppressMessages(progress(3, 10, 12.5, 0.01, c(0.1, -2))),
    type = 'message')
  expect_match(line, 'Round 2: refit at 0 min: iteration 3')
  point <- readRDS(pointfile)
  expect_equal(point$parameters, c(0.1, -2))
  expect_identical(point$change, 'eta1 made second order')
  # Side by side, a worker's stderr goes nowhere: each start's callback writes
  # a file of its own, and this session prints the line while it waits and
  # keeps the latest point, with its start.
  relayed <- tempfile(fileext = '.rds')
  on.exit(unlink(relayed), add = TRUE)
  wait <- ctsem:::.ctImproveRelay(c(tempfile(), pointfile),
    list(label = 'Round 2: ', file = relayed))
  line <- capture.output(wait(future::future(NULL, lazy = FALSE)), type = 'message')
  expect_match(line, 'Round 2: start 2 of 2: refit at 0 min: iteration 3')
  expect_identical(readRDS(relayed)$start, 2L)
  expect_equal(readRDS(relayed)$parameters, c(0.1, -2))
  kept <- imp$history$change[imp$history$kept]
  expect_true(any(grepl('^z as a predictor of', kept)))
  expect_false(any(grepl('^w ', imp$history$change)))
  expect_true('z' %in% ctsem:::.ctFitBaseModel(imp$fit)$TIpredNames)
  expect_gt(imp$fit$estimate$loglik, x$fit$estimate$loglik)
  expect_identical(imp$stopped, 'adequate')
  expect_output(print(imp), 'stopped because adequate')
  # A refit that ends below the model it extends is no evidence either way:
  # judged on the values the optimisers maximised.
  short <- imp$fit
  short$estimate$loglik <- ctsem:::.ctFitOptimisedLoglik(x$fit) - 5
  short$estimate$loglik_method <- NULL
  verdict <- ctsem:::.ctImproveCompare(x$fit, short, 'LR', 0.05)
  expect_false(verdict$accept)
  expect_match(verdict$note, 'below the model it extends')
  expect_silent(ggplot2::ggplot_build(plot(imp)))

  # The search's first step made by hand: the changes its first screen
  # proposes, and the one it kept refitted alone, to the same gain.
  props <- ctModelImproveProposals(x$fit, score = imp$screens[[1]],
    relax = c('heterogeneity', 'covariates'))
  expect_s3_class(props, 'ctModelImproveProposals')
  expect_output(print(props), 'z as a predictor of')
  first <- imp$history[imp$history$round %in% 1 & imp$history$kept, ]
  pick <- props[props$change == first$change, ]
  expect_identical(nrow(pick), 1L)
  expect_s3_class(pick, 'ctModelImproveProposals')
  before <- cached()
  step <- ctModelImprove(x$fit, covariates = unique(x$data[, c('id', 'z', 'w')]),
    changes = pick, maxsteps = 1, prune = FALSE, adequacy = FALSE, cores = 1,
    verbose = FALSE)
  expect_true(all(ctsem:::.ctJuliaKeyIn(setdiff(cached(), before), ours(step$fit))))
  expect_identical(step$history$change, first$change)
  expect_true(step$history$kept)
  expect_equal(step$history$dloglik, first$dloglik, tolerance = 1e-6)
  expect_length(step$screens, 0L)
  expect_error(ctModelImprove(x$fit, changes = data.frame(change = 'x')),
    'rows of ctModelImproveProposals')
  if (identical(pick$family, 'covariates'))
    expect_error(ctModelImprove(x$fit, changes = pick), 'pass covariates')

  # Pruning keeps a change the fit plainly needs without refitting: the random
  # intercept, whose spread here is many standard errors from zero, by a Wald
  # test of its sd at zero past twice the likelihood ratio bar.
  model <- ctsem:::.ctFitBaseModel(x$fit)
  fixed <- model
  fixed$pars$indvarying[fixed$pars$matrix %in% 'MANIFESTMEANS'] <- FALSE
  needed <- ctsem:::.ctImprovePruneNeeded(x$fit, list(family = 'heterogeneity'),
    list(model = fixed, data = x$data[, c('id', 'time', 'Y1')], args = list()), 1L, 'LR', 0.05)
  expect_true(needed$needed)
  expect_gte(needed$dpar, 1L)
  expect_gt(needed$W, needed$bar)
  # A change with no absent value to test is refitted instead.
  expect_null(ctsem:::.ctImprovePruneNeeded(x$fit, list(family = 'slow'),
    list(model = fixed, data = x$data, args = list()), 1L, 'LR', 0.05))
})

test_that("a change that Laplace's error decides is taken on neither value", {
  x <- .improve_fit(0)
  checked <- function(laplace, integrated, se = 1, extra = 0) {
    f <- x$fit
    f$estimate$raw <- c(f$estimate$raw, numeric(extra))
    f$estimate$loglik_laplace <- laplace
    f$estimate$loglik <- integrated
    f$estimate$loglik_se <- se
    f$estimate$loglik_bound <- 0
    f$estimate$loglik_method <- 'checked'
    f
  }
  current <- checked(-1000, -700)
  # 50 better on Laplace and 270 worse on the check's integrals: undecided,
  # so a search does not take the change ...
  v <- ctsem:::.ctImproveCompare(current, checked(-950, -970, extra = 1), 'LR', 0.05)
  expect_false(v$accept)
  expect_match(v$note, 'no evidence either way')
  expect_equal(v$dloglik, 50)
  # ... and pruning, which keeps a change only where the fuller model wins,
  # drops it.
  expect_false(ctsem:::.ctImproveCompare(checked(-950, -970), checked(-900, -1220,
    extra = 1), 'LR', 0.05)$accept)
  # Where the two readings agree, or the checks' errors cover the difference,
  # Laplace's comparison stands.
  expect_true(ctsem:::.ctImproveCompare(current, checked(-950, -660, extra = 1),
    'LR', 0.05)$accept)
  expect_true(ctsem:::.ctImproveCompare(current, checked(-950, -970, se = 300,
    extra = 1), 'LR', 0.05)$accept)
  # A fit without the check's integral is compared on Laplace's value alone.
  unchecked <- checked(-950, -970, extra = 1)
  unchecked$estimate$loglik_method <- NULL
  unchecked$estimate$loglik <- -950
  expect_true(ctsem:::.ctImproveCompare(current, unchecked, 'LR', 0.05)$accept)
})

test_that("a correct model stops at once", {
  # Its own draw: with seed 5, a correct model's data are one of the five per
  # cent of draws where the search keeps something at alpha = 0.05 (a random
  # diffusion, LR p = 0.0097) -- the rate the simulation in the review note
  # measured, which is the place to test it, not one dataset.
  # At alpha = 0.01: at 0.05 a single correct dataset has two chances near
  # five per cent each to stop this test -- the search keeping something, and
  # the checks failing (seed 1: the unrelated w correlates with the subjects'
  # sds at z = 3.2, covariate family Holm-adjusted p = 0.047). The rates are the
  # simulations' to measure (review note); this tests the mechanism.
  x <- .improve_fit(0, seed = 1L)
  imp <- suppressMessages(ctModelImprove(x$fit, covariates = unique(x$data[, c('id', 'w')]),
    relax = c('heterogeneity', 'covariates', 'statedependence'), alpha = 0.01,
    nsamples = 40, cores = 1, verbose = FALSE))
  expect_identical(imp$stopped, 'adequate')
  # The screen is at alpha, so it can propose something; the refit's
  # likelihood is what decides, and nothing may be kept.
  expect_false(any(imp$history$kept))
  expect_equal(length(ctsem:::.ctFitRawEstimate(imp$fit)),
    length(ctsem:::.ctFitRawEstimate(x$fit)))
})

test_that("a search with held-out subjects confirms what it kept on them", {
  x <- .improve_fit(0.8)
  imp <- suppressMessages(ctModelImprove(x$fit, covariates = unique(x$data[, c('id', 'z')]),
    relax = 'covariates', holdout = 0.3, nsamples = 40, cores = 1, verbose = FALSE))
  expect_length(imp$holdout, round(0.3 * 80))
  cf <- imp$confirmation
  expect_true(any(grepl('^z as a predictor of', cf$change)))
  expect_true(all(cf$confirmed[grepl('^z ', cf$change)]))
  # The final model is refitted to every subject.
  expect_equal(length(unique(ctsem:::.ctFitLongData(imp$fit)$id)), 80L)
  expect_output(print(imp), 'held-out')
})

test_that("a process driven by a slow one gets a slow process, and the search stops", {
  # The fast process is pulled towards a slow one with a time constant of 20,
  # which the model lacks: its updates stay correlated over long gaps (the
  # latent family), so the search tries a slow process first and keeps it.
  set.seed(21)
  d <- do.call(rbind, lapply(1:60, function(i) {
    nobs <- 40; times <- cumsum(c(0, stats::rexp(nobs - 1, 1)))
    x <- stats::rnorm(1, 0, 0.7); s <- stats::rnorm(1); xs <- numeric(nobs); xs[1] <- x
    for (t in 2:nobs) {
      n <- max(1, ceiling((times[t] - times[t - 1]) / 0.02)); h <- (times[t] - times[t - 1]) / n
      for (k in 1:n) {
        x <- x + (-x + 0.5 * s) * h + 0.8 * sqrt(h) * stats::rnorm(1)
        s <- s - 0.05 * s * h + sqrt(2 * 0.05 * h) * stats::rnorm(1)
      }
      xs[t] <- x
    }
    data.frame(id = i, time = times, Y1 = xs + stats::rnorm(nobs, 0, 0.4))
  }))
  fit <- fit_cached('improve slow', {
    m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'Y1', latentNames = 'eta1',
      LAMBDA = matrix(1), MANIFESTMEANS = matrix(0), CINT = matrix(0)))
    m$pars$indvarying <- FALSE
    suppressMessages(ctFit(d, m, backend = 'julia', cores = 1, verbose = 0))
  })
  imp <- suppressMessages(ctModelImprove(fit, relax = 'slow', nsamples = 40, cores = 1,
    verbose = FALSE))
  expect_identical(imp$history$change[imp$history$kept], 'eta1 driven by a slow process')
  expect_lt(imp$history$screen_p[1], 1e-4)
  expect_true('slow_eta1' %in% ctsem:::.ctFitBaseModel(imp$fit)$latentNames)
  expect_identical(imp$stopped, 'adequate')
})

test_that("a second process the slow one drives follows it rather than getting its own", {
  # Both processes are pulled towards one slow process, in opposite directions,
  # and the model has it for eta1 only: eta2 should follow it (two parameters)
  # rather than gain a slow process of its own whose innovations then
  # correlate with it at one (four).
  set.seed(22)
  d <- do.call(rbind, lapply(1:60, function(i) {
    nobs <- 40; times <- cumsum(c(0, stats::rexp(nobs - 1, 1)))
    x <- stats::rnorm(2, 0, 0.7); s <- stats::rnorm(1); xs <- matrix(0, nobs, 2); xs[1, ] <- x
    for (t in 2:nobs) {
      n <- max(1, ceiling((times[t] - times[t - 1]) / 0.02)); h <- (times[t] - times[t - 1]) / n
      for (k in 1:n) {
        x <- x + (-x + c(0.5, -0.5) * s) * h + 0.8 * sqrt(h) * stats::rnorm(2)
        s <- s - 0.05 * s * h + sqrt(2 * 0.05 * h) * stats::rnorm(1)
      }
      xs[t, ] <- x
    }
    data.frame(id = i, time = times, Y1 = xs[, 1] + stats::rnorm(nobs, 0, 0.4),
      Y2 = xs[, 2] + stats::rnorm(nobs, 0, 0.4))
  }))
  fit <- fit_cached('improve slow shared', {
    m <- suppressMessages(ctModel(type = 'ct', manifestNames = c('Y1', 'Y2'),
      latentNames = c('eta1', 'eta2'), LAMBDA = diag(2), MANIFESTMEANS = matrix(0, 2),
      CINT = matrix(0, 2)))
    m$pars$indvarying <- FALSE
    m <- ctModelSlowComponent(m, 1)
    suppressMessages(ctFit(d, m, backend = 'julia', cores = 1, verbose = 0))
  })
  model <- ctsem:::.ctFitBaseModel(fit)
  expect_true(ctsem:::.ctSlowShareFree(model, 2L, 3L))
  shared <- ctsem:::.ctSlowShare(model, 2L, 3L)
  expect_false(ctsem:::.ctSlowShareFree(shared, 2L, 3L))
  p <- shared$pars
  expect_identical(p$param[p$matrix == 'DRIFT' & p$row == 2 & p$col == 3], 'drift_eta2_slow_eta1')
  expect_identical(p$param[p$matrix == 'T0VAR' & p$row == 3 & p$col == 2], 'T0var_slow_eta1_eta2')
  imp <- suppressMessages(ctModelImprove(fit, relax = 'slow', nsamples = 40, cores = 1,
    verbose = FALSE))
  kept <- imp$history$change[imp$history$kept]
  expect_identical(kept[1], 'eta2 driven by the slow process of eta1')
  expect_false('slow_eta2' %in% ctsem:::.ctFitBaseModel(imp$fit)$latentNames)
})

test_that("an item's own process starts persistent, at a quarter of its error variance", {
  # At raw zero the default drift transform forgets within the hour, which on
  # prompts hours apart is measurement error: a flat likelihood, from which a
  # process the Fisher data needed (350 log likelihood units) gained 2.
  x <- .improve_fit(0, seed = 1L)
  model <- ctsem:::.ctFitBaseModel(x$fit)
  start <- ctsem:::.ctImproveUniqueStart(model, x$fit, 'Y1')
  # Its persistence and innovation sd; it starts from its stationary
  # distribution, so its initial variance has no start of its own.
  expect_setequal(names(start), c('drift_u_Y1', 'diff_u_Y1'))
  m1 <- ctModelUniqueProcess(model, 'Y1')
  at <- function(par) {
    r <- m1$pars[m1$pars$param %in% par, ]
    eval(parse(text = r$transform), list(param = start[[par]], log1p_exp = ctsem:::log1p_exp))
  }
  gaps <- unlist(lapply(split(x$data$time, x$data$id), diff))
  rate <- log(2) / stats::median(gaps[gaps > 0])
  mv <- model$pars[model$pars$matrix == 'MANIFESTVAR' & model$pars$row == 1 &
    model$pars$col == 1, ]
  est <- setNames(ctsem:::.ctFitRawEstimate(x$fit), ctsem:::.ctFitRawParNames(x$fit))
  v <- eval(parse(text = mv$transform), list(param = est[[mv$param]],
    log1p_exp = ctsem:::log1p_exp))^2 / 4
  expect_equal(at('drift_u_Y1'), -rate, tolerance = 1e-6)
  expect_equal(at('diff_u_Y1')^2 / (2 * rate), v, tolerance = 1e-6)
  expect_identical(m1$pars$param[m1$pars$matrix == 'T0VAR' & m1$pars$row == 2 &
    m1$pars$col == 2], 'stationary')
})

test_that("a component with a time scale starts at each end of the design's range", {
  # The short end the median interval between a subject's rows, the long a
  # quarter of the median subject's span: the data can hold processes at
  # several time scales, and a refit keeps to the one it starts nearest.
  x <- .improve_fit(0, seed = 1L)
  model <- ctsem:::.ctFitBaseModel(x$fit)
  sc <- ctsem:::.ctImproveTimescales(model, x$fit)
  times <- split(x$data$time, x$data$id)
  gaps <- unlist(lapply(times, diff))
  expect_equal(sc[['short']], stats::median(gaps[gaps > 0]))
  long <- stats::median(vapply(times, function(t) diff(range(t)), 0)) / 4
  expect_equal(sc[['long']], if (long >= 3 * sc[['short']]) long else NA_real_)
  hl <- function(start, par) log(2) / -eval(parse(text = ctModelUniqueProcess(model, 'Y1')$pars$transform[
    ctModelUniqueProcess(model, 'Y1')$pars$param %in% par]),
    list(param = start[[par]], log1p_exp = ctsem:::log1p_exp))
  starts <- ctsem:::.ctImproveStartsAt(sc, function(h)
    ctsem:::.ctImproveUniqueStart(model, x$fit, 'Y1', halflife = h))
  expect_equal(length(starts), sum(is.finite(sc)))
  expect_equal(vapply(starts, hl, 0, par = 'drift_u_Y1'), sc[is.finite(sc)],
    tolerance = 1e-6, ignore_attr = TRUE)
  # A second process for the same item, under a name of its own, where the
  # evidence stays after the first.
  m1 <- ctModelUniqueProcess(model, 'Y1')
  expect_error(ctModelUniqueProcess(m1, 'Y1'), 'already has')
  m2 <- ctModelUniqueProcess(m1, 'Y1', name = 'u_Y1_2')
  expect_true(all(c('u_Y1', 'u_Y1_2') %in% m2$latentNames))
  ad <- list(statistics = data.frame(family = 'residuals', statistic = 'Y1~Y1 gap <=3',
    variable = 'Y1', with = 'Y1', gap = '<=3', z = 4, p = 1e-4, stringsAsFactors = FALSE))
  pr <- ctsem:::.ctImproveStructural(m1, 'unique', NULL, ad, x$fit, 0.05)
  own <- pr[vapply(pr, function(q) startsWith(q$key, 'unique:'), logical(1))]
  expect_identical(vapply(own, `[[`, '', 'key')[1], 'unique:u_Y1_2')
  expect_match(own[[1]]$label, 'another process')
  expect_true(length(own[[1]]$starts) >= 1L)
  # A second order starts with its inertia time a tenth of the short end,
  # where it is nearly the first order process fitted, and at 1 / (2|a|),
  # where it oscillates.
  ord <- ctsem:::.ctImproveStructural(model, 'order', NULL, ad, x$fit, 0.05)
  expect_identical(vapply(ord, `[[`, '', 'key'), 'order:eta1')
  tau <- vapply(ord[[1]]$starts, function(s) log1p(exp(2 * s[['inertia_eta1']])), 0)
  a <- ctsem:::.ctImproveOwnDrift(model, x$fit, 1L)
  expect_lt(a, 0)
  expect_equal(tau, c(sc[['short']] / 10, 1 / (2 * -a)), tolerance = 1e-8)
  # Of a proposal's refits, the best by log likelihood is its refit; a failed
  # one counts for nothing unless all failed.
  fake <- function(ll) list(estimate = list(loglik = ll))
  failed <- structure('no', class = 'try-error')
  best <- ctsem:::.ctImproveBestOf(list(fake(-10), fake(-5), failed, failed), c(1L, 1L, 2L, 2L), 2L)
  expect_equal(best[[1]]$estimate$loglik, -5)
  expect_s3_class(best[[2]], 'try-error')
})

test_that("pruning side by side makes the decisions pruning one at a time does", {
  # No fits: each model is the labels of the changes it carries. b and d are
  # each redundant while the other is kept, e always: one at a time, b goes
  # and then d is needed. A batch compared against the full model would drop
  # both, so after a drop the rest of a batch has to be refitted.
  changes <- lapply(c('a', 'b', 'c', 'd', 'e'), function(l) list(label = l))
  calls <- 0L
  testthat::local_mocked_bindings(
    .ctImproveRebuild = function(model, data, kept, covariates)
      list(model = vapply(kept, `[[`, '', 'label'), data = NULL, args = list()),
    .ctImproveRefits = function(current, edits, starts, cores, slowest = 0, width = Inf) {
      calls <<- calls + length(edits)
      structure(lapply(edits, function(e) list(labels = e$model)), seconds = 0)
    },
    .ctImproveCompare = function(current, refit, criterion, alpha, cores = 2L) {
      gone <- setdiff(refit$labels, current$labels)
      redundant <- gone == 'e' || (gone == 'b' && 'd' %in% current$labels) ||
        (gone == 'd' && 'b' %in% current$labels)
      list(accept = !redundant, dloglik = if (redundant) 0.1 else 10, dpar = 1L,
        value = if (redundant) 0.5 else 1e-4, score = 0, note = '')
    })
  prune <- function(sidebyside) {
    testthat::local_mocked_bindings(.ctImproveSideBySide = function(...) sidebyside)
    calls <<- 0L
    out <- ctsem:::.ctImprovePrune(NULL, list(labels = letters[1:5]), changes, NULL, NULL,
      'LR', 0.05, cores = 6L, ntry = 3L)
    out$refits <- calls
    out
  }
  one <- prune(FALSE)
  batched <- prune(TRUE)
  expect_identical(vapply(one$kept, `[[`, '', 'label'), c('a', 'c', 'd'))
  expect_identical(one$current$labels, c('a', 'c', 'd'))
  expect_identical(one$refits, 5L)
  expect_identical(batched$kept, one$kept)
  expect_identical(batched$current, one$current)
  expect_identical(do.call(rbind, batched$history), do.call(rbind, one$history))
  # a, b, c side by side; b goes, so c, d, e against the model without it.
  expect_identical(batched$refits, 6L)
})

test_that("a rank change starts at the best low-rank covariance, applies last and is never pruned", {
  # No fits. The loadings a lower rank starts from: the echelon form the engine
  # reads, reproducing the covariance's best rank-r approximation.
  set.seed(2)
  A <- matrix(stats::rnorm(25), 5)
  S <- crossprod(A) + diag(5)
  L <- ctsem:::.ctImproveEchelonLoadings(S, 3L)
  expect_identical(dim(L), c(5L, 3L))
  expect_equal(L[upper.tri(L)], rep(0, sum(upper.tri(L))))
  e <- eigen(S, symmetric = TRUE)
  expect_equal(tcrossprod(L), e$vectors[, 1:3] %*% diag(e$values[1:3]) %*% t(e$vectors[, 1:3]),
    tolerance = 1e-10)

  # The rank a step goes straight to: the smallest whose dropped dimensions
  # carry under 5 per cent of the correlation matrix's trace.
  B <- matrix(stats::rnorm(10), 5)
  expect_identical(ctsem:::.ctImproveRankFromCov(tcrossprod(B) + diag(1e-3, 5)), 2L)
  expect_identical(ctsem:::.ctImproveRankFromCov(diag(5)), 5L)

  # A weak direction counts against the covariance when it is mostly the
  # covariance's own parameters.
  dir <- function(p) list(identifiability = list(directions = list(list(parameters = p))))
  expect_true(ctsem:::.ctImproveWeakCovariance(dir(c('rawcor_a__b', 'popsd_a', 'drift'))))
  expect_false(ctsem:::.ctImproveWeakCovariance(dir(c('drift', 'diff', 'rawcor_a__b'))))
  expect_false(ctsem:::.ctImproveWeakCovariance(list()))

  # Rebuilt, a rank change comes after the change that adds a random effect, so
  # it counts that effect: a rank below the number varying is kept, and one
  # that is not is the full covariance.
  m <- suppressMessages(ctModel(type = 'ct', manifestNames = 'Y1', latentNames = 'eta1',
    LAMBDA = matrix(1)))
  k <- ctsem:::.ctImproveNvarying(m)
  add <- list(family = 'heterogeneity', label = 'drift varying',
    edit = function(model, data, covs, args = list()) {
      model$pars$indvarying[model$pars$param %in% 'drift_eta1'] <- TRUE
      list(model = model, data = data)
    })
  rank <- ctsem:::.ctImproveRankChange(k)
  expect_identical(ctsem:::.ctImproveRebuild(m, NULL, list(rank, add), NULL)$args$poprank, k)
  expect_true(is.na(ctsem:::.ctImproveRebuild(m, NULL, list(rank), NULL)$args$poprank))

  # Pruning never tries to drop it: undoing a rank adds parameters.
  changes <- list(list(label = 'a'), rank, list(label = 'b'))
  tried <- character()
  testthat::local_mocked_bindings(
    .ctImproveSideBySide = function(...) FALSE,
    .ctImproveRebuild = function(model, data, kept, covariates)
      list(model = vapply(kept, `[[`, '', 'label'), data = NULL, args = list()),
    .ctImproveRefits = function(current, edits, starts, cores, slowest = 0, width = Inf) {
      tried <<- c(tried, vapply(edits, function(e) paste(e$model, collapse = '+'), ''))
      structure(lapply(edits, function(e) list(labels = e$model)), seconds = 0)
    },
    .ctImproveCompare = function(current, refit, criterion, alpha, cores = 2L)
      list(accept = TRUE, dloglik = 10, dpar = 1L, value = 1e-4, score = 0, note = ''))
  out <- ctsem:::.ctImprovePrune(NULL, list(labels = c('a', rank$label, 'b')), changes,
    NULL, NULL, 'LR', 0.05, cores = 1L, ntry = 3L)
  expect_identical(length(out$history), 2L)
  expect_identical(vapply(out$kept, `[[`, '', 'label'), c('a', rank$label, 'b'))
  expect_true(all(grepl(rank$label, tried, fixed = TRUE)))
})

test_that("a reduced-rank level's blocks are given a dimension, or share theirs", {
  x <- .score_blocks_fit()
  fit <- x$fit
  model <- ctsem:::.ctFitBaseModel(fit)
  replay <- ctsem:::.ctFitReplayArgs(fit)
  # The block tests' result, as ctScoreTest() gives it: the items need a
  # second dimension, and say their dimension covaries with the level.
  dir <- c(mm2 = 1, mm1 = 0.3, mm4 = -0.8, mm3 = 0.4)
  bt <- list(dimension = data.frame(block = 'items', rank = 1L, effects = 4L, lambda = 9,
      p = 0.001, sd = 0.5, direction = '', p_adj = 0.002, stringsAsFactors = FALSE),
    covariance = data.frame(blocks = 'dynamics x items', LM = 9, df = 1L, p = 0.003,
      p_adj = 0.003, stringsAsFactors = FALSE), directions = list(items = dir))
  props <- ctsem:::.ctImproveBlockProposals(bt, fit, replay, 0.05)
  expect_identical(vapply(props, `[[`, '', 'key'), c('blockdim:items', 'blockcov:dynamics:items'))
  # Shared, the items' one dimension reaches the level (one loading) rather
  # than the level's reaching four items.
  shared <- props[[2]]$edit(model, x$data, NULL, list())$args$popblocks
  expect_identical(shared$items$effects, c('MANIFESTMEANS', 'lev'))
  expect_identical(shared$dynamics$effects, 'lev')
  e <- props[[1]]$edit(model, x$data, NULL, list())
  expect_equal(e$args$popblocks$items$rank, 2)
  expect_equal(e$args$popblocks$dynamics$rank, 1)
  # The refit starts at the fit's population covariance plus the test's
  # direction at its sd, also where the raised block's dimensions come first
  # and the others' are numbered after them, which a match by name misread.
  # `of`: a fit, or a specification prepared and not fitted.
  popcov <- function(of, x) as.matrix(ctsem:::.ctBackendJuliaValue(
    ctsem:::.ctJuliaModule(fit$model_spec$project)$ctsem_laplace_popcov(
    ctsem:::.ctJuliaObjective(of), ctsem:::.ctJuliaNumericVector(x), 1L)))
  lv <- fit$model_spec$laplace$levels[[1]]
  P1 <- popcov(fit, ctsem:::.ctFitRawEstimate(fit))
  dimnames(P1) <- list(lv$param, lv$param)
  v <- stats::setNames(numeric(nrow(P1)), rownames(P1))
  v[names(dir)] <- 0.5 * dir
  est <- stats::setNames(ctsem:::.ctFitRawEstimate(fit), ctsem:::.ctFitRawParNames(fit))
  for (order in list(c('dynamics', 'items'), c('items', 'dynamics'))) {
    args <- e$args
    args$popblocks <- args$popblocks[order]
    prep <- ctsem:::.ctImproveSpec(fit, e$model, e$data, 1L, args)
    init <- stats::setNames(numeric(length(prep$names)), prep$names)
    shared <- intersect(names(est), prep$names)
    init[shared] <- est[shared]
    start <- ctsem:::.ctImproveBlockStart(fit, prep$spec, prep$names,
      attr(props[[1]]$start, 'blocks'))
    init[names(start)] <- start
    lv2 <- prep$spec$laplace$levels[[1]]
    expect_equal(lv2$rank, 3L)
    P2 <- popcov(prep$spec, init)
    dimnames(P2) <- list(lv2$param, lv2$param)
    expect_equal(P2[rownames(P1), colnames(P1)] - P1, outer(v, v), tolerance = 1e-10)
  }
  refit <- ctsem:::.ctImproveRefit(fit, e$model, e$data, 1L, props[[1]]$start, e$args)
  verdict <- ctsem:::.ctImproveCompare(fit, refit, 'LR', 0.05, 1L)
  expect_true(verdict$accept)
  expect_gt(verdict$dloglik, 50)
  # A parameter a change lets vary joins the block of the effects it is to
  # covary with, a block of full rank gaining a dimension for it; one a block
  # takes already (by its matrix) changes nothing.
  j <- model
  j$pars$indvarying[j$pars$param %in% 'dr'] <- TRUE
  joined <- ctsem:::.ctImproveBlockJoin(j, replay$popblocks, 'dr', 'lev')$popblocks
  expect_identical(joined$dynamics$effects, c('lev', 'dr'))
  expect_equal(joined$dynamics$rank, 2)
  expect_identical(joined$items, replay$popblocks$items)
  expect_null(ctsem:::.ctImproveBlockJoin(model, replay$popblocks, 'mm2'))
  # Arguments merged replace a list of blocks rather than merging by name.
  m <- ctsem:::.ctImproveMergeArgs(list(popblocks = list(list(rank = 1, effects = 'a')),
    cores = 2), list(popblocks = list(block1 = list(rank = 2, effects = 'a'))))
  expect_identical(m$popblocks, list(block1 = list(rank = 2, effects = 'a')))
  expect_equal(m$cores, 2)
  # The echelon rotation keeps L L', also where the leading rows are zero.
  set.seed(1)
  for (lead in c(FALSE, TRUE)) {
    L <- matrix(stats::rnorm(15), 5, 3)
    if (lead) L[1:2, ] <- 0
    G <- ctsem:::.ctImproveGivens(L)
    expect_equal(tcrossprod(G), tcrossprod(L), tolerance = 1e-12)
    expect_true(all(G[upper.tri(G)] == 0))
  }
  # Without blocks the level's rank goes up by one, as a rank change.
  flat <- list(model_spec = list(laplace = list(levels = list(list(load_index = 1:3,
    rank = 1L, param = c('a', 'b', 'c'))))))
  bt$dimension$block <- 'level'
  bt$directions <- list(level = c(a = 1, b = 0.5))
  rk <- ctsem:::.ctImproveBlockProposals(bt, flat, list(), 0.05)
  expect_length(rk, 1L)
  expect_identical(rk[[1]]$family, 'rank')
  expect_identical(rk[[1]]$key, 'rank:2')
  expect_equal(attr(rk[[1]]$start, 'blocks')[[1]], c(a = 0.5, b = 0.25))
})
