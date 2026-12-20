# Adequacy of a fitted model, as tests.
#
# Two kinds of family. Most are built on the one-step-ahead prediction errors:
# a row's errors, each variable's taken given the row's others and
# standardised (variable-labelled conditional residuals, from the SEM misfit
# work in ../papers/2025 SEM misfit), are standard normal and independent of
# every other row of the unit under the model, whatever the spacing -- the
# prediction-error decomposition is the time-series form of whitening. So any
# per-unit sum of products of them has mean zero, and is a conditional moment
# test (Newey 1985; Tauchen 1985): its estimation effect is removed by
# projecting each unit's contribution on the per-unit scores, and its variance
# is the spread of the projected contributions over units, as the score tests
# do (R/ctScoreTest.R). The rest compare statistics of the data with the same
# statistics of datasets generated from the fit, which uses the data twice
# and is conservative (Robins, van der Vaart & Ventura 2000); the lagged
# correlations of the data never rejected in 300 simulated datasets under any
# departure, and are no longer run unless asked for.
#
# A statistic's variance is the model's own -- the errors are independent over
# rows, so a sum of products over row pairs has the sum of their squares as
# its variance -- less what estimation took. Within a family, many correlated
# statistics: their largest |z|, calibrated with the statistics' correlation,
# and their sum of squares, from the units' cross terms (or the bootstrap, for
# unit-level statistics), combined with any exact p-values the family has by
# the Cauchy combination (Liu & Xie 2020), whose tail is approximately standard
# Cauchy whatever the p-values' dependence, for small p; that its p-values hold
# their level here is checked by simulation (the adequacy tutorial).
# The sum has the power against many small departures -- a flat residual
# autocorrelation -- and the max against a few large ones. Holm across
# families. Design and simulations in
# review/MISFIT-multivariate-literature-2026-10-10.md (CT-SEM).

#' Adequacy of a fitted model, as tests
#'
#' Tests a fitted model in families, each aimed at one way a continuous time
#' model can fall short, and gives each family a p-value. Most families use the
#' one-step-ahead prediction errors, which under the model are independent and
#' standard normal however the observations are spaced. Each variable's error
#' is taken given the others observed at the same time, so a result can be
#' tied to a variable.
#'
#' \describe{
#'   \item{residuals}{Correlations between the errors of a subject's rows, for
#'     every pair of rows, by time gap (\code{gaps}): the residual
#'     autocorrelation and cross-correlation in continuous time. Slow structure
#'     missing from the model shows as correlation over the gaps it spans.}
#'   \item{latent}{The same for each latent process, using the standardised
#'     update each row makes to the predicted state. There is one set per
#'     process, so misfit in the dynamics is not diluted by item specific
#'     structure.}
#'   \item{volatility}{The same for the squared errors of each variable:
#'     variance that clusters in time.}
#'   \item{pairs}{The correlation of each pair of variables' errors in the same
#'     row, against the correlation the model implies. This detects a wrong
#'     measurement error covariance or loading.}
#'   \item{periodic}{A cycle missing from the model, such as a daily rhythm.
#'     Each variable's errors, and each latent's updates, are correlated with
#'     the same subject's at other times, weighted by the cosine of the time
#'     between them over the period. This is the periodogram of the errors at
#'     that period. It depends only on the time between rows, so it finds a
#'     cycle whatever its phase in each subject. It uses the given
#'     \code{periods}, or by default scans from twice the typical interval
#'     between rows to half the typical record length. The estimate is the
#'     errors' autocorrelation at the period, and a cycle with amplitude a, in
#'     error standard deviations, gives a^2 / 2.}
#'   \item{distribution}{Skewness and kurtosis of each variable's errors, and
#'     each row's squared standardised distance against the mean and variance
#'     of its chi-square distribution, with Anderson-Darling tests against the
#'     normal and chi-square.}
#'   \item{fit}{How unevenly subjects are fitted: the spread of each subject's
#'     summed distance against the chi-square's, and the worst subject.}
#'   \item{dependence}{The distance correlation of each variable's error, and
#'     of its square, with the predicted latent states, the previous errors and
#'     the time interval, tested by permutation. This detects a conditional
#'     mean or variance the model gets wrong, in any form.}
#'   \item{effects}{On a single level Laplace fit, whether a normal
#'     distribution suits the random effects. At cuts along each axis, each
#'     subject's smoothed posterior probability that its standardised effect
#'     lies below the cut is compared with the normal's. Under the model these
#'     differences have mean zero, and a skewed or bimodal distribution, or a
#'     subgroup, moves them (based on the gradient function of Verbeke &
#'     Molenberghs, 2013, and Drikvandi, Verbeke & Molenberghs, 2017). An
#'     effect the data leave at its prior in every subject is left out
#'     (\code{degenerate}). Fits with more than four random effects per subject
#'     are not tested, with a message.}
#'   \item{tvcovariates}{With \code{tvcovariates}, whether time varying
#'     variables not in the model predict its errors. Each variable's error,
#'     and each latent's update, is regressed on each standardised covariate at
#'     the same row and at the subject's previous row. The previous row tests
#'     prediction, in Granger's sense. The same row tests association, which
#'     also shows when the outcome itself moves the covariate. A correct model
#'     of the outcomes fails this test when a covariate is another measure of
#'     the same latent states, since it sharpens the estimate of the state. So
#'     a failure says that a model using these variables would predict better,
#'     and not that the model of the outcomes is wrong. This family is not
#'     counted in \code{adequate}.}
#'   \item{scores}{Run only when named in \code{families}. White's (1987)
#'     dynamic information matrix test: the score of each row's one-step log
#'     likelihood for the dynamic and measurement parameters
#'     (\code{parameters}), correlated with the scores of the same subject's
#'     other rows, by time gap. Under the model these are uncorrelated, so
#'     this checks for dynamic misspecification of any kind. Because it is so
#'     broad, it is the least powerful family, and \code{\link{ctScoreTest}}
#'     detects the departures it covers far more often. It can take hours on
#'     large data.}
#'   \item{subjects, nonlinear, covariates, lagged}{Statistics of the data
#'     compared with datasets generated from the fit: how much subjects differ
#'     in mean, standard deviation and lag one correlations, whether change
#'     depends nonlinearly on level, with \code{covariates} whether subjects'
#'     statistics depend on them, and the data's own lagged correlations
#'     (\code{lags}). These use the data twice and are conservative. The lagged
#'     correlations are usually reproduced by the fit, so \code{lagged} runs
#'     only when named in \code{families}.}
#' }
#'
#' The tests based on the errors account for the estimation of the parameters
#' (\code{projection}), and take their variance from the errors themselves, so
#' they hold with heavy tails or changing variance. The \code{periodic}
#' statistics are skewed, and are referred to a chi-square matched to their
#' skewness. The \code{distribution} and \code{fit} families use a
#' studentised bootstrap over subjects. Within a family, the largest
#' statistic and the sum of the squared statistics are each tested, taking
#' the statistics' correlation into account, and combined with the Cauchy
#' combination test. Families are combined by Holm's method, and
#' \code{adequate} is \code{TRUE} when no family's adjusted p-value is below
#' \code{alpha}. The \code{tvcovariates} family is left out of this, and its
#' p-value is reported in \code{informative}.
#'
#' On a Laplace fit (\code{intoverpop = 'laplace'}) whose random effects
#' affect the dynamics or the variances, each row's error comes from the
#' model's predictive distribution given the subject's earlier rows, with the
#' random effects integrated by importance sampling
#' (\code{getOption('ctsem.sequential.particles', 512)} quasi-random draws per
#' subject). The draws are fixed by
#' \code{getOption('ctsem.sequential.seed')}, so a call can be repeated, and
#' another seed or more draws shows how much of a result is due to the
#' sampling. With random effects at more than one level this is not
#' available, so the row distances are left out and the latent family's
#' p-values are approximate, with a message.
#'
#' For a binary, ordinal, count or censored item, the error is replaced by
#' its randomised probability integral transform, mapped through the normal
#' quantile function. Under the model these are independent standard normal,
#' so every family uses them as it uses Gaussian errors. A choice and response
#' time item (\code{\link{ctModelDDM}}) has two errors: its choice, transformed
#' in the same way, and its response time given the choice, reported as a
#' variable named with \code{_rt} added. The latent family's
#' updates on such rows rest on the filter's Gaussian approximation for the
#' item, so its p-values are approximate there, with a message. The
#' \code{pairs} family does not pair a non-Gaussian item with a Gaussian one.
#'
#' With many observations every misfit becomes significant, so the size of
#' the residual, latent and within row correlations the model leaves is
#' reported too, as a bias corrected root mean square (as for the SRMR,
#' Maydeu-Olivares 2017), with a 95 per cent interval and \code{p_close}, the
#' p-value for the test that it is at least \code{close}. \code{close_fit} is
#' \code{TRUE} when every failing family is one of these three, and each of
#' their sizes is shown to be below \code{close} at \code{alpha}. A size
#' whose interval reaches \code{close} is not a close fit. A close fit refers
#' to these averages over many correlations, and one large discrepancy, or a
#' biased estimate of a quantity of interest, can still hide under a small
#' average.
#'
#' A failure in one variable's equation also shows in the other variables'
#' errors, so a failing statistic does not always point to where the problem
#' is. \code{\link{ctScoreTest}} is more sensitive to the departures it
#' covers, and \code{\link{ctModelImprove}} uses both.
#'
#' @param fit A fit from \code{\link{ctFit}}, either backend. The
#'   \code{projection} needs \code{backend = 'julia'}.
#' @param covariates Optional subject level covariates, as for
#'   \code{\link{ctScoreTest}}, for the \code{covariates} family.
#' @param families Which families to run; see Details. \code{scores} and
#'   \code{lagged} run only when named here.
#' @param gaps Break points, in the data's time units, for the time gap bins
#'   of the residual correlations. By default the eighth, quarter and half
#'   quantiles of the time between every pair of a subject's rows.
#' @param periods Periods, in the data's time units, for the \code{periodic}
#'   family, such as 24 for a daily cycle with time in hours. By default a
#'   range of periods is scanned.
#' @param tvcovariates Optional time varying covariates for the
#'   \code{tvcovariates} family: a data frame with the model's subject id and
#'   time columns and one or more numeric columns, matched to the fit's rows
#'   by id and time.
#' @param close The root mean square residual correlation regarded as a close
#'   fit.
#' @param alpha Level for \code{adequate} and \code{close_fit}.
#' @param projection How the tests based on the errors account for the
#'   estimation of the parameters. \code{'derivative'} differentiates the
#'   statistics with respect to every parameter (two passes of the filter per
#'   parameter) and uses the fit's Hessian. \code{'plugin'}, on a Laplace fit,
#'   does the same more cheaply, with each subject's random effects estimated
#'   once from the whole record, and is approximate. \code{'opg'} uses the
#'   outer product of the scores, which needs many more subjects than
#'   parameters. \code{'none'} ignores estimation, which is conservative and
#'   can hide a strong misfit in the \code{distribution} family. When random
#'   effects affect the dynamics or the variances, \code{'derivative'} and
#'   \code{'plugin'} correct only the \code{distribution}, \code{fit},
#'   \code{effects} and \code{scores} families. \code{'auto'} (the default)
#'   takes the first that is affordable: \code{'derivative'} when the fit has
#'   a Hessian and the passes take under
#'   \code{getOption('ctsem.adequacy.budget', 120)} seconds, then
#'   \code{'plugin'} on the same terms, \code{'opg'} with at least ten
#'   subjects per parameter, and otherwise \code{'none'}.
#' @param parameters For the \code{scores} family, the raw parameters whose
#'   row scores are used. By default up to 16 of the dynamic and measurement
#'   parameters, those in DRIFT, DIFFUSION and CINT first.
#' @param nsamples Number of generated datasets, for the families that need
#'   them. Generated data already on \code{fit} are reused if there are
#'   enough.
#' @param lags Observation lags for the \code{lagged} family.
#' @param nboot Bootstrap draws for each family's calibration.
#' @param cores Cores for the engine and for generating data.
#' @return An object of class \code{ctFitAdequacy}, containing:
#'   \code{families}, one row per family with the number of statistics, the
#'   worst one, its z, the family's p-value and the Holm adjusted p-value;
#'   \code{statistics}, every statistic, with what it is about in the columns
#'   \code{variable}, \code{with} (the other variable of a pair, or what the
#'   variable is correlated with), \code{gap} (the time gap bin or lag),
#'   \code{period} and \code{covariate}, each NA where it does not apply, and
#'   its observed value, z and two-sided p; \code{size}, the root mean square
#'   residual correlations with their intervals and close fit tests;
#'   \code{errors}, the rows the error based families use, in long form, with
#'   \code{Subject}, \code{Time}, \code{Element} (\code{'error'} for each
#'   variable's standardised one-step-ahead error, \code{'update'} for each
#'   latent's standardised update, \code{'etaprior'} for its predicted mean),
#'   \code{Row}, the variable and \code{value}, or NULL when no such family
#'   ran; \code{adequate}; \code{close_fit}; \code{informative}, whether the
#'   \code{tvcovariates} predict the errors at \code{alpha} (NA without
#'   them); \code{projection}, the method used; \code{degenerate}, the axes
#'   the \code{effects} family left out; and \code{fit}, with any generated
#'   data, for reuse. \code{plot()} draws the families, or one family's
#'   statistics.
#' @references Newey, W. K. (1985). Maximum likelihood specification testing
#'   and conditional moment tests. \emph{Econometrica, 53}, 1047-1070.
#'
#'   White, H. (1987). Specification testing in dynamic models. In T. Bewley
#'   (Ed.), \emph{Advances in Econometrics: Fifth World Congress}. Cambridge
#'   University Press.
#'
#'   Verbeke, G., & Molenberghs, G. (2013). The gradient function as an
#'   exploratory goodness-of-fit assessment of the random-effects distribution
#'   in mixed models. \emph{Biostatistics, 14}, 477-490.
#'
#'   Drikvandi, R., Verbeke, G., & Molenberghs, G. (2017). Diagnosing
#'   misspecification of the random-effects distribution in mixed models.
#'   \emph{Biometrics, 73}, 63-71.
#'
#'   Chang, J., Yao, Q., & Zhou, W. (2017). Testing for high-dimensional white
#'   noise using maximum cross-correlations. \emph{Biometrika, 104}, 111-127.
#'
#'   Chen, S. X., & Qin, Y.-L. (2010). A two-sample test for high-dimensional
#'   data with applications to gene-set testing. \emph{The Annals of
#'   Statistics, 38}, 808-835.
#'
#'   Liu, Y., & Xie, J. (2020). Cauchy combination test. \emph{Journal of the
#'   American Statistical Association, 115}, 393-402.
#'
#'   Maydeu-Olivares, A. (2017). Assessing the size of model misfit in
#'   structural equation models. \emph{Psychometrika, 82}, 533-558.
#' @seealso \code{\link{ctPostPredPlots}} and \code{\link{ctFitCheckCov}} to
#'   see the data against the fit.
#' @examples
#' \donttest{
#' if (isTRUE(ctJuliaStatus()$available)) {
#' model <- ctModel(LAMBDA = diag(2),
#'   manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
#'   TDpredNames = 'TD1')
#' fit <- ctFit(ctsemtestdat, model, priors = TRUE)
#' adequacy <- ctFitAdequacy(fit)
#' print(adequacy)     # one row per family of tests
#' print(plot(adequacy))
#' ctJuliaKill("session")
#' }
#' }
#' @export
ctFitAdequacy <- function(fit, covariates = NULL,
  families = c('residuals', 'latent', 'volatility', 'pairs', 'periodic', 'distribution',
    'fit', 'dependence', 'effects', 'tvcovariates', 'subjects', 'nonlinear', 'covariates'),
  gaps = NULL, periods = NULL, tvcovariates = NULL, close = 0.05, alpha = 0.05,
  projection = c('auto', 'derivative', 'plugin', 'opg', 'none'), parameters = NULL,
  nsamples = 100, lags = 0:3, nboot = 1999L, cores = getOption('mc.cores', 2L)) {
  .ctWeightsRefuse(fit, 'ctFitAdequacy()')
  if (!.ctFitIsJulia(fit) && !inherits(fit, 'ctStanFit')) stop('Not a ctsem fit.',
    call. = FALSE)
  asked <- !missing(families)
  families <- match.arg(families, c('residuals', 'latent', 'volatility', 'pairs',
    'periodic', 'distribution', 'fit', 'dependence', 'effects', 'scores', 'tvcovariates',
    'subjects', 'nonlinear', 'covariates', 'lagged'), several.ok = TRUE)
  if (is.null(covariates)) families <- setdiff(families, 'covariates')
  if (is.null(tvcovariates)) families <- setdiff(families, 'tvcovariates')
  # The effect distribution needs effects held as Laplace coordinates at one
  # level; by default it is run where that is so, and said where it is not
  # whenever the fit has random effects on that route: dropped without a word,
  # a fit whose units carry more effects than the quadrature takes lost the
  # family with nothing to say why.
  if ('effects' %in% families) {
    why <- .ctAdequacyEffectsUnavailable(fit)
    if (!is.null(why)) {
      if (asked || !isTRUE(attr(why, 'quiet'))) message("effects not tested: ", why)
      families <- setdiff(families, 'effects')
    }
  }
  if ('scores' %in% families && !.ctFitIsJulia(fit)) {
    message("scores not tested: row scores need backend = 'julia'.")
    families <- setdiff(families, 'scores')
  }
  projection <- match.arg(projection)
  if (.ctFitIsJulia(fit)) .ctBackendResolveThreads(cores)
  restore <- .ctStreamKeep(20261010L)
  on.exit(restore(), add = TRUE)

  statistics <- list(); fams <- list(); size <- NULL; used <- NA_character_
  errors <- NULL; degenerate <- character()
  moments <- intersect(families, c('residuals', 'latent', 'volatility', 'pairs',
    'periodic', 'distribution', 'fit', 'effects', 'scores', 'tvcovariates'))
  if (length(moments) || 'dependence' %in% families) {
    # The errors (on the Laplace route a sequential pass, the expensive part)
    # only for the families that read them: the effect distribution does not.
    neederr <- length(setdiff(c(moments, intersect(families, 'dependence')), 'effects')) > 0
    t0 <- proc.time()[['elapsed']]
    err <- if (neederr) .ctAdequacyErrors(fit, cores = cores) else NULL
    if (!is.null(err)) {
      errors <- .ctAdequacyErrorRows(err)
      none <- err$vars[colSums(is.finite(err$E)) == 0 & colSums(!is.na(err$Y)) > 0]
      if (length(none)) warning("No errors for ", paste(none, collapse = ', '),
        "; the families that read errors leave ", if (length(none) > 1) 'them' else 'it',
        " out.", call. = FALSE)
    }
    setup <- if (neederr) .ctAdequacySetup(err, gaps, periods,
      if ('tvcovariates' %in% moments) .ctAdequacyTVCovariates(fit, err, tvcovariates)) else NULL
    if (!is.null(err$ess) && any(is.finite(err$ess)) && min(err$ess, na.rm = TRUE) < 20)
      message("The importance sampling behind the errors was thin for some subjects ",
        "(effective sample size ", round(min(err$ess, na.rm = TRUE)), "); ",
        "options(ctsem.sequential.particles = ) raises the draws.")
    if (isTRUE(err$latentapprox) && !isTRUE(err$approximate) && 'latent' %in% moments)
      message("With non-Gaussian items the latent family's p-values are approximate: ",
        "each update rests on the filter's Gaussian projection of the item.")
    if (isTRUE(err$approximate) && any(c('distribution', 'latent') %in% moments))
      message("On this fit each row's predictive covariance is an approximation ",
        "(random effects in the dynamics or variances at more than one level): ",
        if ('distribution' %in% moments) "the row distances are not tested",
        if (all(c('distribution', 'latent') %in% moments)) ", and ",
        if ('latent' %in% moments) "the latent family's p-values are approximate", ".")
    if (length(moments)) {
      est <- if (.ctFitIsJulia(fit)) .ctFitRawEstimate(fit) else NULL
      extra <- list(
        directions = if ('scores' %in% moments) .ctAdequacyScoreDirections(fit, parameters) else NULL)
      # Every family's statistics at any parameter vector, so that the
      # projection can difference them all; at the estimate the errors are
      # already in hand.
      momentsAt <- function(x, errx = NULL, sequential = TRUE) {
        if (is.null(errx) && neederr) errx <- .ctAdequacyErrors(fit, x, sequential = sequential,
          cores = cores)
        .ctAdequacyMomentsAll(fit, x, errx, setup, moments, extra, cores)
      }
      mom <- momentsAt(est, err)
      tpass <- proc.time()[['elapsed']] - t0
      degenerate <- as.character(mom$degenerate)
      if (length(degenerate)) message("effects: ", paste(degenerate,
        collapse = ', '), " not tested; the data leave ",
        if (length(degenerate) > 1L) "their" else "its",
        " posterior at the prior in every unit, so there is nothing to compare.")
      # Plug-in passes differ from the sequential ones only where the effects
      # are re-solved row by row: the Laplace route.
      laplace <- .ctFitIsJulia(fit) && identical(.ctBackendIntOverPop(fit$model_spec), 'laplace')
      proj <- .ctAdequacyProject(fit, mom, function(x) colSums(momentsAt(x)$M),
        projection, tpass, cores, plugin = if (laplace)
          function(x) colSums(momentsAt(x, sequential = FALSE)$M))
      used <- proj$method
      tests <- .ctAdequacyMomentTests(proj$Mstar, mom$V0, proj$reduction, mom$meta,
        nboot, raw = mom$M)
      extras <- .ctAdequacyExtras(err, moments)
      statistics[[length(statistics) + 1L]] <- data.frame(family = mom$meta$family,
        statistic = mom$meta$name, mom$meta[names(.ctAdequacyAbout(0L))],
        observed = tests$estimate, z = tests$z, p = tests$p, stringsAsFactors = FALSE)
      if (nrow(extras$statistics)) statistics[[length(statistics) + 1L]] <- extras$statistics
      for (f in moments) {
        r <- tests$families[[f]]
        if (is.null(r)) next
        ex <- extras$p[[f]]
        fams[[length(fams) + 1L]] <- data.frame(family = f,
          statistics = r$k + length(ex), worst = r$worst, worst_z = r$worst_z,
          p = .ctCauchyCombine(c(r$pmax, r$psum, ex)), stringsAsFactors = FALSE)
      }
      size <- .ctAdequacySize(tests, mom$meta, close)
    }
    if ('dependence' %in% families) {
      dep <- .ctAdequacyDependence(err)
      if (!is.null(dep)) {
        statistics[[length(statistics) + 1L]] <- dep$statistics
        fams[[length(fams) + 1L]] <- dep$family
      }
    }
  }

  generated <- intersect(families, c('subjects', 'nonlinear', 'covariates', 'lagged'))
  if (length(generated)) {
    gen <- .ctAdequacyGenerated(fit, covariates, generated, nsamples, lags, cores)
    fit <- gen$fit
    statistics[[length(statistics) + 1L]] <- gen$statistics
    fams <- c(fams, list(gen$families))
  }
  statistics <- do.call(rbind, statistics)
  families_out <- do.call(rbind, fams)
  rownames(statistics) <- rownames(families_out) <- NULL
  # The tvcovariates family tests the errors against an information set larger
  # than the model's, which a correct model of the outcomes can fail (see
  # Details), so it stays out of Holm's set and of the verdict.
  own <- families_out$family != 'tvcovariates'
  families_out$p_adj <- families_out$p
  families_out$p_adj[own] <- stats::p.adjust(families_out$p[own], 'holm')
  failing <- families_out$family[own & families_out$p_adj < alpha]
  sized <- if (is.null(size)) character() else
    size$family[!is.na(size$p_close) & size$p_close < alpha & size$overall]
  structure(list(families = families_out, statistics = statistics, size = size,
    errors = errors, adequate = !length(failing), close_fit = all(failing %in% sized),
    informative = if (any(!own)) any(families_out$p[!own] < alpha) else NA,
    alpha = alpha, close = close, projection = used, degenerate = degenerate,
    nsamples = if (length(generated)) nsamples else NA_integer_, fit = fit),
    class = 'ctFitAdequacy')
}

# What each statistic is about, beside its name, so that a reader selects by
# variable, pair, gap, period or covariate rather than parsing names -- which
# variable names with '_', ':' or ' period ' in them would defeat, and which
# rounded a period to three figures. NA where a statistic has no such part.
.ctAdequacyAbout <- function(n, variable = NA_character_, with = NA_character_,
  gap = NA_character_, period = NA_real_, covariate = NA_character_) {
  data.frame(variable = rep_len(as.character(variable), n),
    with = rep_len(as.character(with), n), gap = rep_len(as.character(gap), n),
    period = rep_len(as.numeric(period), n), covariate = rep_len(as.character(covariate), n),
    stringsAsFactors = FALSE)
}

# The description of a block of moment statistics: what the tests need of each
# (family, name, the count its estimate is over, its kind, its gap bin) and
# what it is about.
.ctAdequacyMeta <- function(family, name, count, kind, bin = NA_integer_, skew = NA_real_,
  ...) {
  cbind(data.frame(family = family, name = name, count = count, kind = kind, bin = bin,
    skew = rep_len(as.numeric(skew), length(name)), stringsAsFactors = FALSE),
    .ctAdequacyAbout(length(name), ...))
}

# The errors' rows, in the long form ctKalman's are melted to: each
# variable's conditional error, each latent's update and its predicted mean.
.ctAdequacyErrorRows <- function(err) {
  n <- length(err$unit)
  part <- function(element, X) {
    X <- as.matrix(X)
    if (!ncol(X)) return(NULL)
    data.frame(Subject = factor(rep(err$labels[err$unit], ncol(X)), levels = err$labels),
      Time = rep(err$time, ncol(X)), Element = element,
      Row = rep(colnames(X), each = n), value = as.numeric(X), stringsAsFactors = FALSE)
  }
  E <- err$E; colnames(E) <- err$vars
  eta <- as.matrix(err$eta)
  if (ncol(eta) == ncol(err$Z)) colnames(eta) <- colnames(err$Z) else eta <- eta[, 0]
  do.call(rbind, list(part('error', E), part('update', err$Z), part('etaprior', eta)))
}

# The one-step-ahead errors at a raw parameter vector (the estimate unless
# given): each variable's error given the row's other observed errors,
# standardised -- (P v)_j / sqrt(P_jj), P the inverse of the observed block of
# the predicted covariance -- the row's squared whitened distance v' P v, its
# dimension, and the correlation the model implies between two variables'
# conditional errors in the row: P v has covariance P, so it is
# P_jk / sqrt(P_jj P_kk) -- the partial correlation of the observations with
# its sign reversed, which a first version used and which rejected every
# correctly specified model. On the Laplace route
# the predictions are each unit's from its earlier rows alone (sequential), as
# the errors must be for their independence over rows to hold.
.ctAdequacyErrors <- function(fit, raw = NULL, sequential = TRUE,
  cores = getOption('mc.cores', 2L)) {
  # Where the delta-method sequential predictions are approximate and the
  # model's exact predictive can be had instead, the latter
  # (.ctAdequacyApproximate).
  model <- .ctFitModelObject(fit)
  vars <- model$manifestNames
  m <- length(vars)
  types <- if (is.null(model$manifesttype)) rep(0L, m) else as.integer(model$manifesttype)
  categorical <- .ctFitIsJulia(fit) && any(types > 0L)
  # Non-Gaussian items' transforms need each row's predictive distribution, which
  # on the Laplace route only the exact predictive gives.
  laplace <- .ctFitIsJulia(fit) && identical(.ctBackendIntOverPop(fit$model_spec), 'laplace')
  mixture <- isTRUE(sequential) && (.ctAdequacyApproximate(fit, mixture = FALSE) ||
    (laplace && categorical))
  if (.ctFitIsJulia(fit)) {
    if (is.null(raw)) raw <- .ctFitRawEstimate(fit)
    spec <- .ctBackendSpec(fit)
    k <- suppressMessages(.ctBackendWithMaxChunks(cores, .ctBackendKalmanRaw(fit, raw,
      subjectmatrices = FALSE,
      fields = if (categorical) c('pitlower', 'pitupper', 'pittime') else 'subject',
      sequential = if (mixture) 'mixture' else sequential, compact = TRUE)))
    nrows <- length(spec$times)
    Y <- matrix(t(spec$manifest_data), nrows, m)
    yp <- matrix(k$y1, nrows, m)
    yc <- array(k$ycov1, c(nrows, m, m))
    naug <- dim(k$eta12)[3]
    nl <- spec$nlatent
    eta <- matrix(k$eta12[1, , , drop = FALSE], nrows, naug)[, seq_len(nl), drop = FALSE]
    etaupd <- matrix(k$eta12[2, , , drop = FALSE], nrows, naug)[, seq_len(nl), drop = FALSE]
    covdiff <- vapply(seq_len(nl), function(j) k$etavar12[1, , j] - k$etavar12[2, , j],
      numeric(nrows))
    priorvar <- vapply(seq_len(nl), function(j) k$etavar12[1, , j], numeric(nrows))
    unit <- as.integer(k$subject)
    time <- as.numeric(spec$times)
  } else {
    if (!is.null(raw)) stop('Stan fits are tested at their estimate only.', call. = FALSE)
    k <- suppressMessages(ctKalmanArray(fit))
    nrows <- nrow(k$y)
    Y <- matrix(k$y, nrows, m)
    yp <- matrix(k$yprior[1, , , drop = FALSE], nrows, m)
    yc <- array(k$ypriorcov[1, , , , drop = FALSE], c(nrows, m, m))
    eta <- matrix(k$etaprior[1, , , drop = FALSE], nrows)
    nl <- ncol(eta)
    etaupd <- matrix(k$etaupd[1, , , drop = FALSE], nrows)[, seq_len(nl), drop = FALSE]
    covdiff <- vapply(seq_len(nl), function(j) k$etapriorcov[1, , j, j] -
      k$etaupdcov[1, , j, j], numeric(nrows))
    priorvar <- vapply(seq_len(nl), function(j) k$etapriorcov[1, , j, j], numeric(nrows))
    unit <- as.integer(factor(k$id, levels = unique(k$id)))
    time <- as.numeric(k$time)
  }
  Y[!is.finite(Y) | Y == 99999] <- NA
  G <- Gs <- NULL
  if (.ctFitIsJulia(fit) && mixture && length(k$pitgauss) == nrows * m) {
    G <- matrix(k$pitgauss, nrows, m); Gs <- matrix(k$pitseq, nrows, m)
  }
  # A choice-RT item has two errors: its choice, in the item's own column, and
  # its response time given the choice, in a column of its own after the
  # items (`<item>_rt`).
  wiener <- which(types == 5L)
  vars <- c(vars, if (length(wiener)) paste0(vars[wiener], '_rt'))
  p <- length(vars)
  E <- matrix(NA_real_, nrows, p, dimnames = list(NULL, vars))
  R <- array(NA_real_, c(nrows, p, p))
  Q <- rep(NA_real_, nrows); d <- integer(nrows)
  gauss <- types == 0L
  # A non-Gaussian item's error is its randomised probability integral
  # transform, through the normal quantile: the predictive distribution
  # function's bounds just below and at what was observed, taken by the filter
  # given the earlier rows and the items it had already applied in the row
  # (item_pit.jl), and a fixed uniform between them, the same at every
  # parameter value so the statistics stay smooth in them. Standard normal
  # and independent of every other such value under the model; independent
  # of the row's Gaussian errors only once those condition on it, which the
  # prior prediction does not, so a mixed pair's correlation is left unknown.
  if (categorical) {
    lo <- matrix(k$pitlower, nrows, m); hi <- matrix(k$pitupper, nrows, m)
    # Pseudo-random, from a fixed stream, so every pass draws the same; the
    # caller's stream is left where it was. A lattice in the row index was
    # tried first and correlated each row's draw with the next one's, which
    # put a lag-one correlation of 0.11 into a binary item's transforms.
    restore <- .ctStreamKeep(20261012L)
    draw <- matrix(stats::runif(nrows * m), nrows, m)
    restore()
    U <- lo + draw * (hi - lo)
    # A choice-RT item's response time given its choice: the probability of
    # the boundary reached within the decision time over the boundary's
    # probability (`_wiener_item_cdf`). Uniform under the model given the
    # choice, so independent of the choice's transform.
    if (length(wiener)) {
      J <- matrix(k$pittime, nrows, m)[, wiener, drop = FALSE]
      U2 <- J / (hi[, wiener, drop = FALSE] - lo[, wiener, drop = FALSE])
    }
  }
  for (r in seq_len(nrows)) {
    obs <- which(!is.na(Y[r, ]) & gauss)
    cats <- if (categorical) which(!is.na(Y[r, ]) & !gauss & is.finite(U[r, ])) else integer()
    rts <- if (length(wiener))
      which(!is.na(Y[r, wiener]) & is.finite(U2[r, ])) else integer()
    if (length(cats)) E[r, cats] <- stats::qnorm(pmin(pmax(U[r, cats], 1e-12), 1 - 1e-12))
    if (length(rts)) E[r, m + rts] <- stats::qnorm(pmin(pmax(U2[r, rts], 1e-12), 1 - 1e-12))
    nongauss <- c(cats, m + rts)
    if (length(nongauss)) {
      R[r, nongauss, nongauss] <- diag(1, length(nongauss))
      if (!length(obs)) { Q[r] <- sum(E[r, nongauss]^2); d[r] <- length(nongauss) }
    }
    if (!length(obs)) next
    v <- Y[r, obs] - yp[r, obs]
    P <- try(solve(matrix(yc[r, obs, obs], length(obs))), silent = TRUE)
    if (inherits(P, 'try-error') || any(!is.finite(P))) next
    Pv <- as.numeric(P %*% v)
    s <- sqrt(diag(P))
    E[r, obs] <- Pv / s
    R[r, obs, obs] <- P / outer(s, s)
    Q[r] <- sum(v * Pv); d[r] <- length(obs)
    # From the exact predictive, a mixture over the random effects: the error is
    # the normal quantile of the mixture's own distribution function at what was
    # observed, each item given the row's others, and the row distance the sum
    # of squares of each item's given those before it. Standardised by the
    # mixture's mean and covariance instead they are not normal -- heavier
    # tailed -- and the distribution family read their kurtosis and the
    # distance's spread as misfit, a correct model rejected 37 per cent of the
    # time at 120 people, whatever the number of draws. With one component the
    # two are the same.
    if (!is.null(G)) {
      g <- G[r, obs]; sq <- Gs[r, obs]
      if (all(is.finite(g))) E[r, obs] <- stats::qnorm(pmin(pmax(g, 1e-12), 1 - 1e-12))
      if (all(is.finite(sq))) Q[r] <- sum(stats::qnorm(pmin(pmax(sq, 1e-12), 1 - 1e-12))^2)
    }
  }
  # Each latent's update by the row, standardised: the state moved by K v,
  # whose covariance under the model is the prior less the updated -- a
  # function of the row's innovation alone given the past, so uncorrelated
  # across rows like the errors, but one per latent process rather than one
  # per item, which is where a structural misfit shows.
  #
  # On a row with a non-Gaussian item the variance the update removes depends on
  # what was observed -- far less at a floor than above it -- so dividing by it
  # gives the update a mean the past predicts, which the latent family found as
  # a correlation over long gaps (z 4.3 on a correctly specified censored
  # model). So it does on every row of the mixture predictive, whose updated
  # covariance is the draws' weighted spread given the row: on fits with random
  # dynamics, to data generated from them, the lag-one statistics' z averaged
  # 1.7 at 120 people and the family rejected 17 per cent at .05. There the
  # update is divided by the prior variance instead, which the past fixes,
  # times one factor per latent that matches the variance removed on average
  # over those rows: mean zero and uncorrelated across rows, its variance one on
  # average (z mean 0.05, sd 0.94 on the same fits).
  covdiff <- matrix(covdiff, nrows)
  scale <- covdiff
  moved <- if (mixture) rep(TRUE, nrows) else if (categorical)
    rowSums(!is.na(Y[, !gauss, drop = FALSE])) > 0 else rep(FALSE, nrows)
  if (any(moved)) {
    pv <- matrix(priorvar, nrows)
    for (j in seq_len(ncol(pv))) {
      ok <- moved & is.finite(pv[, j]) & is.finite(covdiff[, j]) & covdiff[, j] > 0
      f <- if (any(ok)) sum(covdiff[ok, j]) / sum(pv[ok, j]) else 1
      scale[moved, j] <- pv[moved, j] * f
    }
  }
  Z <- (etaupd - eta) / sqrt(pmax(scale, 0))
  Z[!is.finite(Z) | covdiff <= 1e-12 * pmax(1, abs(covdiff))] <- NA
  colnames(Z) <- model$latentNames[seq_len(ncol(Z))]
  labels <- tryCatch(as.character(.ctFitIdMap(fit)$original), error = function(e) NULL)
  if (length(labels) < max(unit)) labels <- as.character(seq_len(max(unit)))
  list(E = E, R = R, Q = Q, d = d, Z = Z, unit = unit, nunits = max(unit), time = time,
    eta = eta, vars = vars, labels = labels,
    # What was observed, per error column, so a caller can tell an item
    # without errors from one not observed.
    Y = cbind(Y, Y[, wiener, drop = FALSE]),
    approximate = isTRUE(sequential) && !mixture && .ctAdequacyApproximate(fit),
    # With non-Gaussian items a latent update rests on the filter's Gaussian
    # projection after each of them, so its reference is approximate: on
    # correctly specified interval-censored models (half the responses at the
    # floor, 100 people, 20 rows) the latent family rejected 3 of 12 at .05,
    # where the items' transforms rejected at about the nominal rate.
    latentapprox = categorical,
    ess = if (.ctFitIsJulia(fit) && mixture) k$ess else NULL)
}

# Whether the delta-method sequential predictions are approximate: on the
# Laplace route, where the subject's random effects are integrated by their
# posterior given the earlier rows, they add that posterior's uncertainty by
# the delta method, exact only where the effects enter the predictions
# linearly -- intercepts, initial means, predictor effects. Where they reach
# the dynamics or the variances the true predictive is a mixture, a little
# wider and a little off centre. Generated from a pilot-shaped model (random
# drift and diffusion, 4500 rows), the row distances ran 1.5 per cent high,
# and with the estimation removed their mean rejected the correct model at
# z = 6.0 (z = 1.7 without removing it); the latent family rejected 8 to 12
# per cent at .05. There the errors come from the exact predictive instead
# (ctsem_laplace_sequential_mixture), which also gives non-Gaussian items'
# transforms; `mixture = TRUE` asks whether what remains is still approximate.
.ctAdequacyApproximate <- function(fit, mixture = TRUE) {
  if (!.ctFitIsJulia(fit) || !identical(.ctBackendIntOverPop(fit$model_spec), 'laplace'))
    return(FALSE)
  pars <- .ctFitModelObject(fit)$pars
  varying <- pars$matrix[as.logical(pars$indvarying) %in% TRUE & !is.na(pars$param)]
  nonlinear <- any(!varying %in% c('MANIFESTMEANS', 'CINT', 'T0MEANS', 'TDPREDEFFECT'))
  nonlinear && !mixture
}

# What stays fixed when the statistics are recomputed at other parameter
# values: the gap bins, the periods, the time varying covariates, and the mean
# the squared errors are centred on. Centring each variable's squares on their
# overall mean leaves the volatility statistic about clustering in time -- a
# variance the model gets wrong everywhere is the distribution family's -- and
# costs no estimation effect, as the statistic's derivative in that mean is
# zero under the model.
.ctAdequacySetup <- function(err, gaps = NULL, periods = NULL, tv = NULL) {
  rows <- split(seq_along(err$unit), err$unit)
  if (is.null(gaps)) {
    g <- unlist(lapply(rows, function(r) {
      if (length(r) < 2L) return(numeric())
      t <- err$time[r]
      o <- outer(t, t, function(a, b) b - a)
      o[upper.tri(o)]
    }), use.names = FALSE)
    gaps <- if (length(g) > 10L) unique(stats::quantile(g, c(1 / 8, 1 / 4, 1 / 2),
      names = FALSE)) else numeric()
    gaps <- gaps[gaps > 0]
  }
  gaps <- sort(unique(as.numeric(gaps)))
  edges <- c(-Inf, gaps, Inf)
  fmt <- function(x) format(signif(x, 3))
  labels <- if (!length(gaps)) 'all' else c(paste0('<=', fmt(gaps[1])),
    if (length(gaps) > 1L) paste0(fmt(gaps[-length(gaps)]), '-', fmt(gaps[-1])),
    paste0('>', fmt(gaps[length(gaps)])))
  list(edges = edges, labels = labels,
    centre = colMeans(err$E^2, na.rm = TRUE),
    periods = if (is.null(periods)) .ctAdequacyPeriodGrid(err$time, rows) else
      sort(unique(as.numeric(periods[is.finite(periods) & periods > 0]))),
    tv = tv)
}

# The periods the periodic family scans when none are named: the Fourier
# frequencies of the typical record, k / T for T its median span, from two
# cycles a record to one every two typical intervals between rows -- beyond
# that a cycle is not resolved -- thinned evenly in log period only past 200.
# A frequency is resolved to about 1 / T, so a thinner grid steps over cycles:
# thinned to 48 on the 32-day records of the adequacy tutorial's Fisher data,
# it went from 22.7 to 24.9 hours and showed a daily rhythm at z 15 as
# nothing. In the data's own time units, so nothing about the units is
# assumed.
.ctAdequacyPeriodGrid <- function(time, rows, most = 200L) {
  span <- vapply(rows, function(r) if (length(r) > 1L) diff(range(time[r])) else NA_real_, 0)
  step <- unlist(lapply(rows, function(r) diff(sort(time[r]))), use.names = FALSE)
  span <- stats::median(span, na.rm = TRUE); step <- stats::median(step[step > 0])
  if (!is.finite(span) || !is.finite(step) || span <= 0) return(numeric())
  k <- seq.int(2L, max(1L, floor(span / (2 * step))))
  k <- k[k >= 2L]
  if (length(k) > most) k <- unique(round(exp(seq(log(min(k)), log(max(k)),
    length.out = most))))
  sort(span / k)
}

# Time varying covariates for the tvcovariates family, matched to the errors'
# rows by subject and time: a rows x covariates matrix, each covariate centred
# and scaled over every row it is observed on, and the same at each unit's
# previous row. Matched rows that are missing, and rows not matched, are NA.
.ctAdequacyTVCovariates <- function(fit, err, tvcovariates) {
  model <- .ctFitModelObject(fit)
  tvc <- as.data.frame(tvcovariates)
  idn <- model$subjectIDname; tn <- model$timeName
  if (!all(c(idn, tn) %in% names(tvc))) stop("tvcovariates needs the model's '", idn,
    "' and '", tn, "' columns.", call. = FALSE)
  cols <- setdiff(names(tvc), c(idn, tn))
  cols <- cols[vapply(tvc[cols], function(v) is.numeric(v) || is.logical(v), TRUE)]
  if (!length(cols)) stop("tvcovariates has no numeric columns besides '", idn, "' and '",
    tn, "'.", call. = FALSE)
  key <- function(id, time) paste(id, format(signif(as.numeric(time), 12), scientific = TRUE))
  at <- match(key(err$labels[err$unit], err$time), key(as.character(tvc[[idn]]), tvc[[tn]]))
  if (all(is.na(at))) stop("No row of tvcovariates matched a row of the fit by '", idn,
    "' and '", tn, "'.", call. = FALSE)
  W <- vapply(cols, function(cn) {
    v <- as.numeric(tvc[[cn]])[at]
    s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(rep(NA_real_, length(v)))
    (v - mean(v, na.rm = TRUE)) / s
  }, numeric(length(at)))
  W <- matrix(W, length(at), dimnames = list(NULL, cols))
  n <- length(err$unit)
  prev <- c(NA_integer_, seq_len(n - 1L))
  prev[c(TRUE, err$unit[-1] != err$unit[-n])] <- NA_integer_
  list(W = W, Wprev = W[prev, , drop = FALSE], names = cols,
    unmatched = sum(is.na(at)))
}

# Each unit's contribution to every moment statistic, a units x statistics
# matrix, and what each column is. Missing errors contribute nothing, which
# leaves every contribution's mean at zero under the model.
#
# `V0` holds each unit's contribution to the statistic's variance under the
# model, from the rows and row pairs themselves: the errors are independent
# over rows, so a sum of products over pairs of rows has variance the sum of
# the products' squares (the form Escanciano & Lobato 2009 use, robust to
# heavy tails and to variance that changes over time), and a sum over rows the
# sum of the terms' squares. The spread of the units' totals estimates the
# same thing under the model, but it also allows the dependence within a unit
# that the null rules out, so under the alternative it grows with exactly the
# clustering being tested: a volatility family on it found state-dependent
# diffusion 16 times in 100 where the pairwise variance finds it 88. The
# unit spread is kept where the unit is the statistic's grain (`fit`, NA here)
# and for the statistics' correlation.
.ctAdequacyMoments <- function(err, setup, which) {
  E <- err$E; p <- ncol(E); n <- err$nunits; vars <- err$vars
  unitsum <- function(v) {
    out <- matrix(0, n, NCOL(v))
    s <- rowsum(as.matrix(v), err$unit, reorder = TRUE)
    out[as.integer(rownames(s)), ] <- s
    out
  }
  blocks <- list()
  addblock <- function(M, V0, family, name, count, kind, bin = NA_integer_, ...)
    blocks[[length(blocks) + 1L]] <<- list(M = M, V0 = V0,
      meta = .ctAdequacyMeta(family, name, count, kind, bin, ...))
  if (any(c('residuals', 'volatility') %in% which)) {
    B <- length(setup$labels)
    if ('residuals' %in% which) {
      blk <- .ctAdequacyPairBlock(E, err$unit, err$time, n, setup)
      grid <- expand.grid(j = seq_len(p), k = seq_len(p), b = seq_len(B))
      addblock(blk$M, blk$V0, 'residuals', paste0(vars[grid$j], '~', vars[grid$k], ' gap ',
        setup$labels[grid$b]), blk$N, 'corr', grid$b, variable = vars[grid$j],
        with = vars[grid$k], gap = setup$labels[grid$b])
    }
    if ('volatility' %in% which) {
      E2 <- sweep(E^2, 2, setup$centre)
      blk <- .ctAdequacyPairBlock(E2, err$unit, err$time, n, setup)
      grid <- expand.grid(j = seq_len(p), k = seq_len(p), b = seq_len(B))
      own <- grid$j == grid$k
      addblock(blk$M[, own, drop = FALSE], blk$V0[, own, drop = FALSE], 'volatility',
        paste0(vars[grid$j[own]], '^2 gap ', setup$labels[grid$b[own]]), blk$N[own],
        'square', grid$b[own], variable = vars[grid$j[own]], with = vars[grid$j[own]],
        gap = setup$labels[grid$b[own]])
    }
  }
  if ('latent' %in% which) {
    q <- ncol(err$Z)
    blk <- .ctAdequacyPairBlock(err$Z, err$unit, err$time, n, setup)
    grid <- expand.grid(j = seq_len(q), k = seq_len(q), b = seq_len(length(setup$labels)))
    lat <- colnames(err$Z)
    addblock(blk$M, blk$V0, 'latent', paste0(lat[grid$j], '~', lat[grid$k], ' gap ',
      setup$labels[grid$b]), blk$N, 'corr', grid$b, variable = lat[grid$j],
      with = lat[grid$k], gap = setup$labels[grid$b])
  }
  if ('pairs' %in% which && p > 1L) {
    pr <- which(upper.tri(diag(p)), arr.ind = TRUE)
    pr <- pr[order(pr[, 1], pr[, 2]), , drop = FALSE]
    V <- sapply(seq_len(nrow(pr)), function(a) {
      v <- E[, pr[a, 1]] * E[, pr[a, 2]] - err$R[, pr[a, 1], pr[a, 2]]
      v[!is.finite(v)] <- 0
      v
    })
    V <- matrix(V, nrow(E))
    N <- colSums(!is.na(E[, pr[, 1], drop = FALSE]) & !is.na(E[, pr[, 2], drop = FALSE]))
    addblock(unitsum(V), unitsum(V^2), 'pairs', paste0(vars[pr[, 1]], ':', vars[pr[, 2]]),
      N, 'corr', variable = vars[pr[, 1]], with = vars[pr[, 2]])
  }
  if ('periodic' %in% which && length(setup$periods)) {
    X <- cbind(E, err$Z)
    lab <- c(vars, paste('latent', colnames(err$Z)))
    blk <- .ctAdequacyPeriodBlock(X, err$unit, err$time, n, setup$periods)
    grid <- expand.grid(j = seq_len(ncol(X)), f = seq_along(setup$periods))
    # Skewed: a unit's periodogram ordinate is roughly exponential, and the
    # sum over 60 units had z skewness 0.25; read against the Gaussian, the
    # largest of some three hundred such statistics rejected a correct model
    # 9.4 per cent of the time at .05 (500 null datasets). Each z is read
    # through a chi-square of its exact skewness (.ctAdequacySkewZ); the
    # family then rejected 5.0 per cent (200 null datasets) and found a daily
    # cycle in 48 (50). Made unit-level instead -- the units' spread and a
    # studentised bootstrap -- it rejected 2 per cent, and found the cycle in
    # 4: with hundreds of statistics over sixty units, the bootstrap's maximum
    # is ruled by the resamples whose spread is tiny.
    addblock(blk$M, blk$V0, 'periodic', paste0(lab[grid$j], ' period ',
      as.character(signif(setup$periods[grid$f], 3))), blk$N, 'corr',
      variable = lab[grid$j], period = setup$periods[grid$f], skew = blk$skew)
  }
  # Each variable's error, and each latent's update, against each time varying
  # covariate at the row and at the unit's previous row. A covariate that is
  # known before the row is predicted, or unrelated to the row's innovation,
  # leaves the product with mean zero under the model; one that carries
  # information the model lacks moves it. Row-level, like the errors.
  if ('tvcovariates' %in% which && !is.null(setup$tv)) {
    X <- cbind(E, err$Z)
    lab <- c(vars, paste('latent', colnames(err$Z)))
    Xz <- X; Xz[!is.finite(Xz)] <- 0
    for (lag in 0:1) {
      W <- if (lag == 0L) setup$tv$W else setup$tv$Wprev
      Wz <- W; Wz[!is.finite(Wz)] <- 0
      grid <- expand.grid(j = seq_len(ncol(X)), c = seq_len(ncol(W)))
      P <- Xz[, grid$j, drop = FALSE] * Wz[, grid$c, drop = FALSE]
      N <- colSums((is.finite(X[, grid$j, drop = FALSE]) * Wz[, grid$c, drop = FALSE])^2)
      addblock(unitsum(P), unitsum(P^2), 'tvcovariates', paste0(lab[grid$j], '~',
        setup$tv$names[grid$c], if (lag == 1L) ' (previous row)'), N, 'corr',
        variable = lab[grid$j], covariate = setup$tv$names[grid$c],
        gap = if (lag == 1L) 'previous row' else 'same row')
    }
  }
  if ('distribution' %in% which) {
    E3 <- E^3; E3[is.na(E3)] <- 0
    E4 <- E^4 - 3; E4[is.na(E4)] <- 0
    q1 <- err$Q - err$d; q1[!is.finite(q1)] <- 0
    q2 <- (err$Q - err$d)^2 - 2 * err$d; q2[!is.finite(q2)] <- 0
    nobs <- colSums(!is.na(E))
    # The row distances test the predictive covariance's level and spread,
    # which on an approximate route (.ctAdequacyApproximate) they find wrong
    # in the approximation rather than the model.
    distances <- !isTRUE(err$approximate)
    terms <- if (distances) cbind(E3, E4, q1, q2) else cbind(E3, E4)
    # Unit-level variance and the studentised bootstrap: a sum of fourth powers
    # has a pairwise-style variance in eighth powers, too noisy for a normal
    # reference (4.7 per cent of correct models rejected at .01), and rows stay
    # independent under the departures this family is for, so nothing is lost.
    addblock(unitsum(terms), matrix(NA_real_, n, ncol(terms)), 'distribution',
      c(paste0('skew(', vars, ')'), paste0('kurtosis(', vars, ')'),
        if (distances) c('distance', 'distance spread')),
      c(nobs, nobs, if (distances) rep(sum(err$d > 0), 2)), 'moment',
      variable = c(vars, vars, if (distances) rep(NA_character_, 2)))
  }
  if ('fit' %in% which) {
    Q <- err$Q; Q[!is.finite(Q)] <- 0
    qi <- unitsum(Q); di <- unitsum(err$d)
    addblock((qi - di)^2 - 2 * di, matrix(NA_real_, n, 1), 'fit', 'spread of unit fit',
      n, 'moment')
  }
  list(M = do.call(cbind, lapply(blocks, `[[`, 'M')),
    V0 = do.call(cbind, lapply(blocks, `[[`, 'V0')),
    meta = do.call(rbind, lapply(blocks, `[[`, 'meta')))
}

# Sums over each unit's pairs of rows s < t, binned by the time between them,
# of products of the columns of X (rows by K, in the units' row order): the
# statistic for every column pair and bin, per unit (`M`, units by K*K*B, the
# first index fastest), its variance under the model from the products'
# squares (`V0`), and the number of pairs that contribute (`N`). Missing
# values contribute nothing.
.ctAdequacyPairBlock <- function(X, unit, time, n, setup) {
  X <- as.matrix(X)
  K <- ncol(X)
  B <- length(setup$labels)
  Xz <- X; Xz[!is.finite(Xz)] <- 0
  O <- is.finite(X) * 1
  X2 <- Xz^2
  M <- V0 <- matrix(0, n, K * K * B); N <- numeric(K * K * B)
  rows <- split(seq_along(unit), factor(unit, levels = seq_len(n)))
  for (i in seq_len(n)) {
    r <- rows[[i]]
    if (length(r) < 2L) next
    t <- time[r]
    bin <- matrix(.bincode(outer(t, t, function(a, b) b - a), setup$edges, right = TRUE,
      include.lowest = TRUE), length(r))
    bin[lower.tri(bin, diag = TRUE)] <- 0L
    x <- Xz[r, , drop = FALSE]; x2 <- X2[r, , drop = FALSE]; o <- O[r, , drop = FALSE]
    for (b in seq_len(B)) {
      W <- (bin == b) * 1
      if (!any(W > 0)) next
      cols <- (b - 1L) * K * K + seq_len(K * K)
      M[i, cols] <- as.numeric(crossprod(x, W %*% x))
      V0[i, cols] <- as.numeric(crossprod(x2, W %*% x2))
      N[cols] <- N[cols] + as.numeric(crossprod(o, W %*% o))
    }
  }
  list(M = M, V0 = V0, N = N)
}

# The periodogram of each column of X (rows by K) at each period, within
# units, as a sum over row pairs: sum over s < t of x_s x_t cos(w (t_t - t_s)),
# w = 2 pi / period. It depends only on the time between rows, so a cycle is
# found whatever its phase in each unit, and needs no clock. Expanding the
# cosine of the difference makes it half of (sum x cos(w t))^2 +
# (sum x sin(w t))^2 - sum x^2, linear in the rows, and the variance under the
# model -- the products' squares, sum of x_s^2 x_t^2 cos^2, with cos^2 = (1 +
# cos 2 w gap) / 2 -- and the count of contributing pairs follow the same way.
# `M`, `V0` are units by K * F (the column index fastest), `N` the summed
# squared weights over observed pairs. Missing values contribute nothing.
.ctAdequacyPeriodBlock <- function(X, unit, time, n, periods) {
  X <- as.matrix(X)
  K <- ncol(X); nf <- length(periods)
  Xz <- X; Xz[!is.finite(Xz)] <- 0
  O <- is.finite(X) * 1
  w <- 2 * pi / periods
  ang <- outer(time - min(time), w)
  C1 <- cos(ang); S1 <- sin(ang); C2 <- cos(2 * ang); S2 <- sin(2 * ang)
  usum <- function(v) {
    out <- matrix(0, n, NCOL(v))
    s <- rowsum(as.matrix(v), unit, reorder = TRUE)
    out[as.integer(rownames(s)), ] <- s
    out
  }
  # sum over pairs s < t of a_s a_t cos(f (t_t - t_s)), per unit and frequency.
  pairsum <- function(a, Cm, Sm) (usum(a * Cm)^2 + usum(a * Sm)^2 -
      matrix(usum(a^2), n, ncol(Cm))) / 2
  plain <- function(a) {
    s <- usum(a)
    matrix((s^2 - usum(a^2)) / 2, n, nf)
  }
  # The skewness of each statistic under the model, from the unit's times. On
  # a unit's observed rows the statistic is a'Aa, A = (W - I) / 2, W = cc' +
  # ss' with c, s the cosines and sines of the rows' times at the frequency;
  # with standard normal, independent errors its variance is 2 tr(A^2) and
  # its third cumulant 8 tr(A^3), and the traces of W's powers are those of
  # the 2 x 2 matrix G of the sums of c^2, cs and s^2 (tr W = the rows).
  third <- function(o) {
    gcc <- usum(o * C1^2); gcs <- usum(o * C1 * S1); gss <- usum(o * S1^2)
    nobs <- matrix(usum(o), n, nf)
    w2 <- gcc^2 + 2 * gcs^2 + gss^2
    w3 <- gcc^3 + 3 * gcc * gcs^2 + 3 * gcs^2 * gss + gss^3
    k2 <- colSums(2 * (w2 - nobs) / 4)
    k3 <- colSums(8 * (w3 - 3 * w2 + 2 * nobs) / 8)
    ifelse(k2 > 0, k3 / k2^1.5, NA_real_)
  }
  M <- V0 <- matrix(0, n, K * nf); N <- skew <- numeric(K * nf)
  for (k in seq_len(K)) {
    cols <- k + K * (seq_len(nf) - 1L)
    a <- Xz[, k]; b <- a^2; o <- O[, k]
    M[, cols] <- pairsum(a, C1, S1)
    V0[, cols] <- (plain(b) + pairsum(b, C2, S2)) / 2
    N[cols] <- colSums((plain(o) + pairsum(o, C2, S2)) / 2)
    skew[cols] <- third(o)
  }
  list(M = M, V0 = V0, N = N, skew = skew)
}

# A standardised statistic of skewness g > 0 read through the chi-square of
# that skewness, (X - nu) / sqrt(2 nu) with nu = 8 / g^2, onto the normal:
# the z a Gaussian statistic with the same tail probability would have. Left
# as it is where g is unknown or nil. Below the chi-square's lower bound the
# statistic is beyond anything the model gives, and the most negative z
# the normal's double precision holds is taken.
.ctAdequacySkewZ <- function(z, g) {
  out <- z
  use <- is.finite(z) & is.finite(g) & g > 1e-6
  if (!any(use)) return(out)
  nu <- 8 / g[use]^2
  q <- nu + z[use] * sqrt(2 * nu)
  lower <- stats::qnorm(stats::pchisq(pmax(q, 0), nu, log.p = TRUE), log.p = TRUE)
  upper <- -stats::qnorm(stats::pchisq(pmax(q, 0), nu, lower.tail = FALSE, log.p = TRUE),
    log.p = TRUE)
  out[use] <- ifelse(z[use] < 0, pmax(lower, -37), upper)
  out
}

# Every requested family's per-unit statistics at the parameters `x` (NULL:
# the estimate of a fit that has no other), from the errors `err` there.
.ctAdequacyMomentsAll <- function(fit, x, err, setup, which, extra, cores) {
  parts <- list()
  errfams <- intersect(which, c('residuals', 'latent', 'volatility', 'pairs', 'periodic',
    'distribution', 'fit', 'tvcovariates'))
  if (length(errfams)) parts[[length(parts) + 1L]] <- .ctAdequacyMoments(err, setup, errfams)
  if ('scores' %in% which) parts[[length(parts) + 1L]] <- .ctAdequacyScoreMoments(fit, x,
    err, setup, extra$directions, cores)
  if ('effects' %in% which) parts[[length(parts) + 1L]] <- .ctAdequacyEffectMoments(fit,
    x, cores)
  list(M = do.call(cbind, lapply(parts, `[[`, 'M')),
    V0 = do.call(cbind, lapply(parts, `[[`, 'V0')),
    meta = do.call(rbind, lapply(parts, `[[`, 'meta')),
    degenerate = unlist(lapply(parts, `[[`, 'degenerate')))
}

# Why the effect distribution cannot be tested on this fit, or NULL.
.ctAdequacyEffectsUnavailable <- function(fit) {
  quiet <- function(why) structure(why, quiet = TRUE)
  if (!.ctFitIsJulia(fit)) return(quiet("it needs backend = 'julia'."))
  if (!identical(.ctBackendIntOverPop(fit$model_spec), 'laplace'))
    return(quiet("it needs random effects integrated by intoverpop = 'laplace'."))
  dims <- try(.ctBackendUnitDims(fit), silent = TRUE)
  if (inherits(dims, 'try-error')) return("the effects are not at a single level.")
  if (!length(dims) || all(dims == 0)) return(quiet("the model has no random effects."))
  if (length(unique(dims)) > 1L) return("the units differ in their number of effects.")
  if (dims[1] > 4L) return(paste0(dims[1], " effects a unit; the posterior by ",
    "quadrature would take ", 4^dims[1], " evaluations a unit."))
  NULL
}

# The effects' distribution, unit by unit: the posterior expectation of
# Phi((c - u_k) / h) along each axis k of the unit's standardised effects, less
# the prior's, Phi(c / sqrt(1 + h^2)) -- a smoothed posterior probability below
# each cut. Averaged over units each has mean zero under the model, since the
# posterior averages to the prior, and each is bounded. The gradient function
# these integrate, f(y | u) / m(y) at a point u, is not: in the tail it is near
# zero for almost every unit and huge for the rare one near the point, and a
# studentised mean of it rejected a correct model a third of the time at .05.
# The posterior is the quadrature's own rule, whose error for these at h = 0.75
# is at most 1e-4 a unit for one effect (nine nodes) and 3e-3 for three (five),
# even with a posterior as wide as the prior. Where every unit's posterior is
# normal (`quadratic`: Gaussian, linear, the effects in mean vectors) the
# expectation is Phi((c - m) / sqrt(h^2 + s^2)) for the axis's posterior mean m
# and sd s, which two nodes a dimension give exactly.
#
# The rule's own error is taken out. It is a product Gauss-Hermite rule placed
# at the unit's mode and curvature (`_gh_grid`), whose weights for its own
# Gaussian are the product weights, the same in every unit: so each unit's
# value less that Gaussian's by the rule, plus that Gaussian's exactly, is
# exact wherever the posterior is that Gaussian, and errs elsewhere only by the
# rule's error on the departure from it. Uncorrected, an effect the data leave
# at its prior in every unit (a person-varying HC effect at low heterogeneity,
# one dimension of a reduced-rank level) put the rule's error of up to 0.0065
# in every unit with a spread of 4e-6 between them, and z reached 1e6. Such an
# effect carries nothing to test: its statistics are left out and it is named
# in `degenerate`.
.ctAdequacyEffectMoments <- function(fit, x, cores) {
  if (is.null(x)) x <- .ctFitRawEstimate(fit)
  d <- .ctBackendUnitDims(fit)[1]
  normal <- isTRUE(.ctBackendSpec(fit)$laplace$quadratic)
  nodes <- if (normal) 2L else c(9L, 7L, 5L, 4L)[min(d, 4L)]
  post <- .ctBackendPosteriorNodes(fit, x, nodes = nodes, cores)
  W <- post$weights
  h <- 0.75
  cuts <- c(-1.5, -0.75, 0, 0.75, 1.5)
  G <- if (!normal) {
    Reduce(`%o%`, rep(list(.ctBackendGaussHermite(nodes)$weight), d))
  }
  G <- rep_len(as.numeric(G), ncol(W))
  degenerate <- logical(d)
  C <- do.call(cbind, lapply(seq_len(d), function(k) {
    Pk <- matrix(post$points[, , k], nrow(W))
    m <- rowSums(W * Pk)
    s2 <- pmax(rowSums(W * Pk^2) - m^2, 0)
    degenerate[k] <<- all(is.finite(m) & is.finite(s2)) && max(abs(m)) < 1e-3 &&
      max(abs(sqrt(s2) - 1)) < 1e-3
    exact <- function(cc, m, s2) stats::pnorm((cc - m) / sqrt(h^2 + s2))
    prior <- function(cc) stats::pnorm(cc / sqrt(1 + h^2))
    if (normal) return(vapply(cuts, function(cc) exact(cc, m, s2) - prior(cc),
      numeric(nrow(W))))
    mg <- as.numeric(Pk %*% G)
    s2g <- pmax(as.numeric(Pk^2 %*% G) - mg^2, 0)
    vapply(cuts, function(cc) {
      f <- stats::pnorm((cc - Pk) / h)
      rowSums(W * f) - as.numeric(f %*% G) + exact(cc, mg, s2g) - prior(cc)
    }, numeric(nrow(W)))
  }))
  C[!is.finite(C)] <- 0
  dims <- paste0('u', rep(seq_len(d), each = length(cuts)))
  degenerate <- paste0('u', seq_len(d))[degenerate]
  C[, dims %in% degenerate] <- 0
  n <- nrow(C)
  list(M = C, V0 = matrix(NA_real_, n, ncol(C)), meta = .ctAdequacyMeta('effects',
    paste0('P(', dims, ' < ', cuts, ')'), n, 'moment', variable = dims),
    degenerate = degenerate)
}

# The raw parameters whose row scores the scores family uses: named, or up to
# 16 of the fit's dynamic and measurement parameters, DRIFT, DIFFUSION and
# CINT first. As unit directions, columns named.
.ctAdequacyScoreDirections <- function(fit, parameters = NULL) {
  ptab <- .ctScoreParameterTable(fit)
  keep <- ptab$kind == 'model' & !ptab$matrix %in% c('T0MEANS', 'T0VAR')
  if (!is.null(parameters)) {
    unknown <- setdiff(parameters, ptab$name)
    if (length(unknown)) stop("Unknown parameters: ", paste(unknown, collapse = ', '),
      call. = FALSE)
    keep <- ptab$name %in% parameters
  }
  idx <- which(keep)
  first <- ptab$matrix[idx] %in% c('DRIFT', 'DIFFUSION', 'CINT')
  idx <- utils::head(c(idx[first], idx[!first]), if (is.null(parameters)) 16L else length(idx))
  D <- diag(nrow(ptab))[, idx, drop = FALSE]
  colnames(D) <- ptab$name[idx]
  D
}

# White's dynamic information matrix test: each row's score for the chosen
# parameters, multiplied by the scores of the same unit's later rows, by
# time gap. Under the model a unit's row scores are a martingale difference
# sequence, so every such product has mean zero.
#
# Unit-level, like the distribution family, rather than with the pairwise
# variance the errors use. A row score's variance given the past is not
# constant -- a drift score scales with the predicted state -- and the per-pair
# variance, which assumes it is, rejected a correct model a quarter of the time
# at .05. The form that needs only the martingale property, each later row's
# squared score times its earlier partners' summed score squared, got the
# median variance right (ratio to the projected spread 0.96-1.05 over six null
# fits) but not the tails: products of chi-square-like variance scores over
# long gaps are far from normal, and where estimation takes half a statistic's
# variance the difference of two noisy terms is fragile, so the largest of 64
# |z| reached 3.5-4.7. The units' spread and the studentised bootstrap over
# units see both.
.ctAdequacyScoreMoments <- function(fit, x, err, setup, directions, cores) {
  if (is.null(x)) x <- .ctFitRawEstimate(fit)
  R <- .ctBackendRowScores(fit, x, directions, cores)
  blk <- .ctAdequacyPairBlock(R, err$unit, err$time, err$nunits, setup)
  K <- ncol(R)
  grid <- expand.grid(j = seq_len(K), k = seq_len(K), b = seq_len(length(setup$labels)))
  par <- colnames(directions)
  list(M = blk$M, V0 = matrix(NA_real_, nrow(blk$M), ncol(blk$M)),
    meta = .ctAdequacyMeta('scores',
    paste0('s(', par[grid$j], ')~s(', par[grid$k], ') gap ', setup$labels[grid$b]),
    blk$N, 'moment', grid$b, variable = par[grid$j], with = par[grid$k],
    gap = setup$labels[grid$b]))
}

# Each unit's contribution with the estimation effect removed:
# m_i + Gamma I^-1 s_i, Gamma the derivative of the summed statistics in the
# parameters, I the information, s_i the unit's scores (Newey 1985). Summed,
# the contributions also correct for an estimate that is not exactly a root of
# the scores, as a quadrature-continued Laplace estimate is not. Estimating
# the parameters takes Gamma I^-1 Gamma' out of each statistic's variance under
# the model (`reduction`; Box & Pierce's correction for residual
# autocorrelations is the special case).
#
# Gamma by central differences of the statistics along every parameter is
# exact, and costs two filter passes a parameter -- seconds on a small model,
# hours on the SNSF pilot, where one sequential Laplace pass took 30 minutes.
# The outer-product form, Gamma = -sum m_i s_i' with I = sum s_i s_i', needs
# nothing more than the scores, but regresses each statistic on the p scores
# over n units, which with p near n removes variance that is not the
# estimation's; it is used only at ten units a parameter.
.ctAdequacyProject <- function(fit, mom, sums, projection, tpass, cores, plugin = NULL) {
  n <- nrow(mom$M)
  none <- function(note = NULL) {
    if (!is.null(note)) message(note)
    list(Mstar = mom$M, reduction = numeric(ncol(mom$M)), method = 'none')
  }
  if (identical(projection, 'none')) return(none())
  if (!.ctFitIsJulia(fit)) return(none(if (projection != 'auto')
    "Stan fits are tested without projection; the references are conservative."))
  est <- .ctFitRawEstimate(fit)
  p <- length(est)
  S <- try(.ctBackendWithMaxChunks(cores, .ctBackendScoreMatrix(fit, est)), silent = TRUE)
  if (inherits(S, 'try-error') || nrow(S) != n) return(none(paste0("The units' ",
    "scores are not available for this model; the error-based tests ignore ",
    "estimation and are conservative.")))
  budget <- getOption('ctsem.adequacy.budget', 120)
  stored <- !is.null(.ctBackendStoredHessian(fit, est))
  method <- projection
  if (method == 'plugin' && is.null(plugin)) method <- 'derivative'
  # Gamma by central differences of `f` along every parameter, or NULL when
  # `auto` finds the first parameter's pair would put the whole over budget --
  # timed there rather than on the base pass, which pays the compile on a
  # session's first call.
  # `warm`: each point's random-effect modes start from the last point's, as
  # the Hessian's columns do, rather than from the origin with the probes for
  # another mode -- every point is within a step of the estimate, in the basin
  # the estimate's modes chose. For the plug-in passes, which solve every
  # unit's modes; the mixture passes keep their own starts.
  differences <- function(f, warm = FALSE) {
    if (warm && .ctFitIsJulia(fit)) {
      module <- .ctJuliaModule(fit$model_spec$project)
      previous <- module$`ctsem_set_warm_start!`(TRUE)
      on.exit(module$`ctsem_set_warm_start!`(isTRUE(previous)), add = TRUE)
    }
    G <- matrix(0, ncol(mom$M), p)
    for (k in seq_len(p)) {
      started <- proc.time()[['elapsed']]
      h <- 1e-3 * max(1, abs(est[k]))
      e <- est; e[k] <- est[k] + h
      plus <- f(e)
      e[k] <- est[k] - h
      minus <- f(e)
      G[, k] <- (plus - minus) / (2 * h)
      if (k == 1L && method == 'auto' &&
          (proc.time()[['elapsed']] - started) * p > budget) return(NULL)
    }
    G
  }
  Gamma <- NULL; used <- NA_character_
  if (method %in% c('auto', 'derivative') && (method == 'derivative' || stored)) {
    Gamma <- differences(sums); used <- 'derivative'
  }
  if (is.null(Gamma) && !is.null(plugin) && (method == 'plugin' ||
      (method == 'auto' && stored))) {
    Gamma <- differences(plugin, warm = TRUE); used <- 'plugin'
  }
  # Where the random effects reach the dynamics or the variances, the
  # row-level statistics are left unprojected, however Gamma was had, and the
  # unit-level ones keep the projection. The plug-in derivatives of the
  # row-level statistics are not the sequential ones': on two factors with
  # person-varying drift (59 correct models) the latent family rejected 15 per
  # cent at .05 projected with them, 5 unprojected. The exact ones fare no
  # better since the errors there come from the mixture predictive while the
  # scores and Hessian come from the Laplace objective, so the identity the
  # projected variance V0 - Gamma I^-1 Gamma' rests on need not hold: on 100
  # datasets from two processes with person-varying drift and innovations
  # fitted to 40 people (the adequacy tutorial's Fisher example), it left 66
  # per cent of the row-level statistics without a variance and put 19 per
  # cent of the rest beyond 1.96, where unprojected 5.2 per cent were. The
  # unit-level statistics, which take their variance from the units' spread,
  # held 5.0 per cent projected with the exact derivatives, 10.6 with the
  # plug-in ones, and 9 unprojected. Not when the budget stopped the
  # differences (`auto`), which leaves no Gamma.
  if (!is.null(Gamma) && .ctAdequacyApproximate(fit, mixture = FALSE)) {
    rowlevel <- is.finite(colSums(mom$V0))
    if (any(rowlevel)) {
      Gamma[rowlevel, ] <- 0
      used <- paste(used, '(unit-level families)')
    }
  }
  if (!is.null(Gamma)) {
    H <- .ctBackendWithMaxChunks(cores, .ctBackendHessian(fit, est))
    A <- Gamma %*% .ctScorePinv(-(H + t(H)) / 2)$inv
    return(list(Mstar = mom$M + S %*% t(A), reduction = rowSums(A * Gamma),
      method = used))
  }
  if (method %in% c('auto', 'opg') && (method == 'opg' || n >= 10L * p)) {
    coef <- .ctScorePinv(crossprod(S))$inv %*% crossprod(S, mom$M)
    fitted <- S %*% coef
    return(list(Mstar = mom$M - fitted, reduction = colSums(fitted * mom$M),
      method = 'opg'))
  }
  none(paste0("The error-based tests ignore estimation (", p, " parameters, ", n,
    " units; projection = 'derivative' would take about ", ceiling(2 * p * tpass / 60),
    " minutes", if (!is.null(plugin)) paste0(", 'plugin' several times less, and is ",
      "approximate") else "", ") and are conservative; the distribution family can miss ",
    "a strong misfit without it."))
}

# Every statistic's z, and each family's max and sum tests. A statistic's
# variance is its pairwise or row-wise variance under the model less what
# estimation took (`V0`, `reduction`), or for a unit-level statistic the
# spread of the units' projected contributions. A family's largest |z| is
# referred to draws of the statistics with their correlation, taken from the
# units' projected contributions: Gaussian draws where the variances are
# pairwise or row-wise, sums over thousands of nearly independent terms; for a
# unit-level statistic, which is a skewed sum over a few hundred units, a
# studentised bootstrap over units, which corrects the skewness to second
# order (a Gaussian one rejected a correct model 14 per cent of the time at
# .05). The sum of squares is tested by its terms between units where the
# variances are the model's (.ctAdequacySumP), and by the bootstrap's own sum
# where they are the units' spread.
.ctAdequacyMomentTests <- function(Mstar, V0, reduction, meta, nboot = 1999L,
  raw = Mstar) {
  n <- nrow(Mstar)
  U <- colSums(Mstar)
  C <- sweep(Mstar, 2, colMeans(Mstar))
  spread <- colSums(C^2) * n / (n - 1)
  v0 <- colSums(V0)
  rowlevel <- is.finite(v0)
  v <- ifelse(rowlevel, v0 - reduction, spread)
  # A statistic the scores already determine -- the summed row distance is
  # nearly the score of the variances' common scale -- keeps almost none of
  # its variance once estimation is taken out, and a near-zero sum over a
  # near-zero variance gave z = 10 on correctly specified models. Under one
  # per cent left, it says nothing the fit did not, and is dropped.
  rawspread <- colSums(sweep(raw, 2, colMeans(raw))^2) * n / (n - 1)
  base <- ifelse(rowlevel, v0, rawspread)
  ok <- is.finite(v) & is.finite(base) & base > 0 & v > 0.01 * base
  z <- ifelse(ok, U / sqrt(pmax(v, 0)), NA_real_)
  # A statistic whose skewness under the model is known (the periodic
  # family's) is read through it.
  skewread <- if (is.null(meta$skew)) logical(length(z)) else
    is.finite(meta$skew) & meta$skew > 1e-6
  if (any(skewread)) z <- .ctAdequacySkewZ(z, meta$skew)
  p <- 2 * stats::pnorm(-abs(z))
  okcols <- which(ok)
  Ub <- matrix(NA_real_, nboot, length(okcols))
  families <- lapply(stats::setNames(nm = unique(meta$family)), function(f) {
    idx <- okcols[meta$family[okcols] == f]
    if (!length(idx)) return(NULL)
    at <- match(idx, okcols)
    zf <- z[idx]
    if (all(rowlevel[idx])) {
      R <- stats::cov2cor(crossprod(C[, idx, drop = FALSE]) + diag(1e-12, length(idx)))
      A <- .ctCovRoot(R, 1e-8)
      Zb <- matrix(stats::rnorm(nboot * ncol(A)), nboot) %*% t(A)
    } else {
      Zb <- matrix(NA_real_, nboot, length(idx))
      Cf <- C[, idx, drop = FALSE]
      for (b in seq_len(nboot)) {
        X <- Cf[sample.int(n, n, replace = TRUE), , drop = FALSE]
        u <- colSums(X)
        vb <- (colSums(X^2) - u^2 / n) * n / (n - 1)
        Zb[b, ] <- ifelse(vb > 0, u / sqrt(pmax(vb, 0)), NA_real_)
      }
    }
    Ub[, at] <<- sweep(Zb, 2, sqrt(v[idx]), '*')
    # The max's draws made as its statistics are. A plain z is the summed
    # contributions over sqrt(v), so its draws are the units' summed
    # contributions over the same v: drawn with unit variance, they put the
    # residual family's largest |z| beyond its 5 per cent point 8 per cent of
    # the time on correct models (200 datasets), 5 per cent so. A z read
    # through its skewness is normal already, and its draws keep unit
    # variance: the periodogram's spread over units is too uneven to scale by.
    plain <- rowlevel[idx] & !skewread[idx]
    if (any(plain)) Zb[, plain] <- sweep(Zb[, plain, drop = FALSE], 2,
      sqrt(spread[idx][plain] / v[idx][plain]), '*')
    tmax <- max(abs(zf))
    bmax <- apply(abs(Zb), 1, max, na.rm = TRUE)
    w <- idx[which.max(abs(zf))]
    # The sum: for statistics with the model's variance, its terms between
    # units (.ctAdequacySumP); for studentised ones, the studentised
    # bootstrap's own sum, as for the max. The few unit-level statistics have
    # contributions too heavy tailed for a chi-square read of the cross terms:
    # the fit family's two put its p below .0045 -- what the whole check's
    # Holm step needs -- in 3 per cent of 200 correct models.
    psum <- if (all(rowlevel[idx])) .ctAdequacySumP(Mstar[, idx, drop = FALSE], v[idx]) else
      (1 + sum(rowSums(Zb^2, na.rm = TRUE) >= sum(zf^2))) / (nboot + 1)
    list(k = length(idx), worst = meta$name[w], worst_z = z[w],
      pmax = (1 + sum(bmax >= tmax)) / (nboot + 1), psum = psum)
  })
  # The estimate each statistic is about: a correlation for the residual and
  # within-row statistics (the projected sum over the pairs that contribute),
  # the unit mean otherwise.
  denom <- ifelse(meta$kind %in% c('corr', 'square'), pmax(meta$count, 1), n)
  list(z = z, p = p, estimate = U / denom, U = U, v = v, ok = ok, denom = denom,
    families = families, draws = Ub)
}

# The p-value of a family's sum of squared z, from its terms between units.
# With x_i a unit's projected contributions to the family's statistics and
# D = diag(1 / v), the sum is the sum over units of x_i' D x_i plus the sum
# over i != i' of x_i' D x_i'. The second (Chen & Qin 2010) has mean zero
# under the model whatever v is, and its variance 2 tr(A^2) and third
# cumulant 8 tr(A^3), A = X D X' with its diagonal zero, are unbiased from the
# units; it is read through the chi-square of that skewness, one sided, as a
# departure adds to it. It needs no correlation between the statistics. The
# reference before, draws with the units' correlation, carried that
# estimate's noise -- about k^2 / n added to tr(R^2), which sets the sum's
# variance -- and with k statistics not few beside n units was too wide: the
# periodic family's 320 statistics over 60 units, independent normal errors
# and nothing estimated, rejected 0 of 300 at .05, and the Cauchy combination
# with a test that never rejects halved the family's. There this rejects 4
# per cent, and finds a cycle of amplitude 0.4 in 77 per cent of datasets
# where the draws' moments less that noise found 55.
.ctAdequacySumP <- function(X, v) {
  X <- as.matrix(X)
  X[!is.finite(X)] <- 0
  A <- tcrossprod(sweep(X, 2, sqrt(v), '/'))
  diag(A) <- 0
  V <- 2 * sum(A^2)
  if (!is.finite(V) || V <= 0) return(NA_real_)
  g <- 8 * sum((A %*% A) * A) / V^1.5
  stats::pnorm(-.ctAdequacySkewZ(sum(A) / sqrt(V), g))
}

# P-values the Cauchy combination takes beside the bootstrap's: the
# Anderson-Darling tests of the errors against the normal and of the row
# distances against the chi-square, and the worst unit's distance. Their
# references ignore estimation, which only makes them conservative.
.ctAdequacyExtras <- function(err, which) {
  stats <- list(); p <- list()
  zp <- function(x) stats::qnorm(pmax(x, 1e-300) / 2, lower.tail = FALSE)
  add <- function(family, name, observed, pv, ...) {
    stats[[length(stats) + 1L]] <<- data.frame(family = family, statistic = name,
      .ctAdequacyAbout(1L, ...), observed = observed, z = zp(pv), p = pv,
      stringsAsFactors = FALSE)
    p[[family]] <<- c(p[[family]], pv)
  }
  if ('distribution' %in% which) {
    for (j in seq_along(err$vars)) {
      ad <- .ctAdequacyAD(stats::pnorm(err$E[, j]))
      if (!is.null(ad)) add('distribution', paste0('AD normal(', err$vars[j], ')'), ad[1], ad[2],
        variable = err$vars[j])
    }
    ok <- err$d > 0 & is.finite(err$Q)
    ad <- .ctAdequacyAD(stats::pchisq(err$Q[ok], err$d[ok]))
    if (!is.null(ad)) add('distribution', 'AD chisq(row distance)', ad[1], ad[2])
  }
  if ('fit' %in% which) {
    Q <- err$Q; Q[!is.finite(Q)] <- 0
    qi <- tapply(Q, err$unit, sum); di <- tapply(err$d, err$unit, sum)
    ok <- di > 0
    u <- stats::pchisq(qi[ok], di[ok])
    ext <- 2 * pmin(u, 1 - u)
    w <- which.min(ext)
    if (length(w)) add('fit', paste0('worst unit: ', err$labels[as.integer(names(u)[w])]),
      qi[ok][w] / di[ok][w],
      1 - (1 - ext[w])^length(u))
  }
  list(statistics = if (length(stats)) do.call(rbind, stats) else
    data.frame(family = character(), statistic = character(), .ctAdequacyAbout(0L),
      observed = numeric(), z = numeric(), p = numeric()), p = p)
}

# The size of what the model leaves in the error correlations: the root mean
# square residual correlation, bias-corrected (each squared correlation less
# its sampling variance, Maydeu-Olivares 2017, which makes the mean square
# unbiased and its truncated root not quite), with a delta-method interval and
# the one-sided test that it is at least `close` (an equivalence test: small
# p shows it below), the variance of the mean square from the bootstrap's
# draws of the summed contributions. For the residual correlations over all gaps, over
# the shortest gaps alone, and for the within-row correlations.
.ctAdequacySize <- function(tests, meta, close) {
  okcols <- which(tests$ok)
  measure <- function(label, family, cols) {
    cols <- intersect(cols, okcols)
    if (!length(cols)) return(NULL)
    r <- tests$U[cols] / tests$denom[cols]
    se <- sqrt(tests$v[cols]) / tests$denom[cols]
    k <- length(cols)
    ms <- mean(r^2 - se^2)
    # d(ms)/dU_k = 2 r_k / (k denom_k); the draws are U's null spread.
    at <- match(cols, okcols)
    lin <- tests$draws[, at, drop = FALSE] %*% (2 * r / (k * tests$denom[cols]))
    sems <- stats::sd(lin)
    est <- sqrt(max(ms, 0))
    data.frame(family = family, measure = label, estimate = est,
      lower = sqrt(max(ms - 1.96 * sems, 0)), upper = sqrt(max(ms + 1.96 * sems, 0)),
      close = close, p_close = stats::pnorm((ms - close^2) / sems),
      overall = !grepl('shortest', label), stringsAsFactors = FALSE)
  }
  res <- which(meta$family == 'residuals' & meta$kind == 'corr')
  lat <- which(meta$family == 'latent')
  out <- list(
    measure('residual correlation, all gaps', 'residuals', res),
    measure('residual correlation, shortest gaps', 'residuals',
      res[meta$bin[res] %in% 1L]),
    measure('latent residual correlation, all gaps', 'latent', lat),
    measure('latent residual correlation, shortest gaps', 'latent',
      lat[meta$bin[lat] %in% 1L]),
    measure('within-row correlation', 'pairs', which(meta$family == 'pairs')))
  out <- do.call(rbind, out)
  if (!is.null(out)) rownames(out) <- NULL
  out
}

# p-values combined by the Cauchy combination (Liu & Xie 2020): the mean of
# tan((0.5 - p) pi) has approximately a standard Cauchy tail whatever the
# dependence between the p-values, an approximation for small p.
.ctCauchyCombine <- function(p) {
  p <- p[is.finite(p)]
  if (!length(p)) return(NA_real_)
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  t <- mean(tan((0.5 - p) * pi))
  0.5 - atan(t) / pi
}

# Distance correlation of each variable's error, and of its square, with what
# came before -- the predicted states, the previous row's errors, the time
# since it -- by permutation over rows. Under the model each error is
# independent of all of that, so the permutation reference is exact for known
# parameters (checked on exact Kalman innovations: 3.4 per cent at .05).
.ctAdequacyDependence <- function(err, nperm = 299L, nmax = 800L) {
  E <- err$E; vars <- err$vars; p <- length(vars); n <- nrow(E)
  unit <- err$unit
  prev <- c(NA_integer_, seq_len(n - 1L))
  prev[c(TRUE, unit[-1] != unit[-n])] <- NA_integer_
  X <- cbind(err$eta, E[prev, , drop = FALSE], dt = err$time - err$time[pmax(prev, 1L)])
  use <- which(!is.na(prev) & stats::complete.cases(X) & stats::complete.cases(E))
  if (length(use) < 50L) return(NULL)
  if (length(use) > nmax) use <- sort(sample(use, nmax))
  Xs <- scale(X[use, , drop = FALSE])
  Xs <- Xs[, apply(Xs, 2, function(x) all(is.finite(x))), drop = FALSE]
  A <- .ctAdequacyCentredDistance(Xs)
  targets <- list(); tn <- character()
  for (j in seq_len(p)) {
    targets[[length(targets) + 1L]] <- .ctAdequacyCentredDistance(E[use, j, drop = FALSE])
    tn <- c(tn, paste0('dcor(', vars[j], ', past)'))
    targets[[length(targets) + 1L]] <- .ctAdequacyCentredDistance(E[use, j, drop = FALSE]^2)
    tn <- c(tn, paste0('dcor(', vars[j], '^2, past)'))
  }
  tv <- rep(vars, each = 2L)
  va <- mean(A * A)
  dcor <- function(B, idx = NULL) {
    Bp <- if (is.null(idx)) B else B[idx, idx]
    sqrt(max(0, mean(A * Bp)) / sqrt(va * mean(B * B)))
  }
  observed <- vapply(targets, dcor, 0)
  m <- length(use)
  perm <- vapply(seq_len(nperm), function(b) {
    idx <- sample.int(m)
    vapply(targets, dcor, 0, idx = idx)
  }, observed)
  perm <- matrix(perm, nrow = length(targets))
  pstat <- (1 + rowSums(perm >= observed)) / (1 + nperm)
  zp <- function(x) stats::qnorm(pmax(x, 1e-300) / 2, lower.tail = FALSE)
  ratio <- observed / rowMeans(perm)
  maxperm <- apply(perm / rowMeans(perm), 2, max)
  w <- which.max(ratio)
  list(statistics = data.frame(family = 'dependence', statistic = tn,
    .ctAdequacyAbout(length(tn), variable = tv), observed = observed,
    z = zp(pstat), p = pstat, stringsAsFactors = FALSE),
    family = data.frame(family = 'dependence', statistics = length(targets), worst = tn[w],
      worst_z = zp(pstat[w]), p = (1 + sum(maxperm >= max(ratio))) / (1 + nperm),
      stringsAsFactors = FALSE))
}

# The families compared with generated data. Each statistic is standardised
# by its generated mean and sd and referred to a t on the number of datasets;
# a family's p-value is its statistics' Cauchy combination.
.ctAdequacyGenerated <- function(fit, covariates, which, nsamples, lags, cores) {
  if (is.null(fit$generated) || dim(fit$generated$Y)[1] < nsamples) {
    fit <- suppressMessages(ctGenerateFromFit(fit, nsamples = nsamples, cores = cores))
  }
  model <- .ctFitModelObject(fit)
  vars <- model$manifestNames
  long <- as.data.frame(.ctFitLongData(fit))
  id <- long[[model$subjectIDname]]
  Y <- as.matrix(long[, vars, drop = FALSE])
  G <- fit$generated$Y
  if (dim(G)[2] != nrow(Y)) stop('The generated data do not have the data\'s rows.',
    call. = FALSE)
  G <- G[seq_len(nsamples), , match(vars, dimnames(G)[[3]]), drop = FALSE]
  covs <- if ('covariates' %in% which) .ctScoreCovariateValues(fit, covariates) else NULL
  ids <- unique(id)
  statfun <- function(Ymat) .ctAdequacyStats(Ymat, id, ids, vars, covs)
  observed <- statfun(Y)
  about <- attr(observed, 'about')
  attr(observed, 'about') <- NULL
  generated <- vapply(seq_len(nsamples), function(b) c(statfun(matrix(G[b, , ],
    nrow = nrow(Y), dimnames = list(NULL, vars)))), observed)
  generated <- matrix(generated, nrow = length(observed), dimnames = list(names(observed), NULL))
  if ('lagged' %in% which) {
    cc <- suppressMessages(ctFitCheckCov(fit, plot = FALSE, keep = 'samples',
      lags = lags, nsamples = nsamples, cores = cores))
    samples <- attr(cc, 'samples')
    cc <- cc[!(cc$lag == 0 & cc$rowvar == cc$colvar), ]
    cc <- cc[!(cc$lag == 0 & cc$rowvar > cc$colvar), ]
    label <- paste0('lagged:', cc$rowvar, '~', cc$colvar, '@', cc$lag)
    slab <- paste0('lagged:', samples$rowvar, '~', samples$colvar, '@', samples$lag)
    lagged <- vapply(seq_len(nsamples), function(b) {
      s <- samples[samples$sample == b, ]
      s$value[match(label, slab[samples$sample == b])]
    }, numeric(length(label)))
    observed <- c(setNames(cc$empirical, label), observed)
    about <- rbind(.ctAdequacyAbout(length(label), variable = cc$rowvar, with = cc$colvar,
      gap = paste('lag', cc$lag)), about)
    generated <- rbind(matrix(lagged, nrow = length(label), dimnames = list(label, NULL)),
      generated)
  }
  family <- sub(':.*', '', names(observed))
  keep <- family %in% which & is.finite(observed) & apply(generated, 1, function(g)
    sum(is.finite(g)) > 10 && stats::sd(g, na.rm = TRUE) > 0)
  observed <- observed[keep]; generated <- generated[keep, , drop = FALSE]
  family <- family[keep]; about <- about[keep, , drop = FALSE]
  m <- rowMeans(generated, na.rm = TRUE)
  s <- apply(generated, 1, stats::sd, na.rm = TRUE)
  ng <- rowSums(is.finite(generated))
  z <- (observed - m) / s
  pstat <- 2 * stats::pt(-abs(z) / sqrt(1 + 1 / ng), df = ng - 1)
  statistics <- data.frame(family = family, statistic = sub('^[^:]*:', '', names(observed)),
    about, observed = observed, z = z, p = pstat, stringsAsFactors = FALSE,
    row.names = NULL)
  families <- do.call(rbind, lapply(unique(family), function(f) {
    rows <- which(family == f)
    w <- rows[which.min(pstat[rows])]
    data.frame(family = f, statistics = length(rows), worst = statistics$statistic[w],
      worst_z = z[w], p = .ctCauchyCombine(pstat[rows]), stringsAsFactors = FALSE)
  }))
  list(fit = fit, statistics = statistics, families = families)
}

# The subject-level, nonlinearity and covariate statistics of one dataset
# (rows in the data's order, `id` per row).
.ctAdequacyStats <- function(Y, id, ids, vars, covs) {
  p <- length(vars)
  rows <- split(seq_len(nrow(Y)), factor(id, levels = ids))
  lag1 <- function(x, y) {
    n <- length(x)
    if (n < 4) return(NA_real_)
    a <- x[-n]; b <- y[-1]
    ok <- is.finite(a) & is.finite(b)
    if (sum(ok) < 3 || stats::sd(a[ok]) == 0 || stats::sd(b[ok]) == 0) return(NA_real_)
    stats::cor(a[ok], b[ok])
  }
  per <- lapply(rows, function(r) {
    y <- Y[r, , drop = FALSE]
    out <- c(colMeans(y, na.rm = TRUE), apply(y, 2, stats::sd, na.rm = TRUE))
    names(out) <- c(paste0('mean_', vars), paste0('sd_', vars))
    for (j in seq_len(p)) for (k in seq_len(p))
      out[paste0('lag1_', vars[j], '_', vars[k])] <- lag1(y[, j], y[, k])
    out
  })
  per <- do.call(rbind, per)
  # What each per-subject summary is about, in the order they were made.
  pabout <- .ctAdequacyAbout(2L * p + p * p, variable = c(vars, vars, rep(vars, each = p)),
    with = c(rep(NA_character_, 2L * p), rep(vars, times = p)),
    gap = c(rep(NA_character_, 2L * p), rep('lag 1', p * p)))
  out <- c()
  about <- list()
  # Keyed as `out` is, so that two summaries with one name stay paired.
  for (a in seq_len(ncol(per))) {
    key <- paste0('subjects:sd(', colnames(per)[a], ')')
    out[key] <- stats::sd(per[, a], na.rm = TRUE)
    about[[key]] <- pabout[a, ]
  }
  # Pooled within-subject change against products of deviations.
  dev <- Y; change <- Y; change[] <- NA_real_
  for (r in rows) {
    if (length(r) < 2) next
    dev[r, ] <- sweep(Y[r, , drop = FALSE], 2, colMeans(Y[r, , drop = FALSE], na.rm = TRUE))
    change[r[-length(r)], ] <- Y[r[-1], , drop = FALSE] - Y[r[-length(r)], , drop = FALSE]
  }
  pc <- function(a, b) {
    ok <- is.finite(a) & is.finite(b)
    if (sum(ok) < 10) return(NA_real_)
    stats::cor(a[ok], b[ok])
  }
  for (j in seq_len(p)) {
    for (k in seq_len(p)) for (m in k:p) {
      key <- paste0('nonlinear:cor(d', vars[j], ',', vars[k], '*', vars[m], ')')
      out[key] <- pc(change[, j], dev[, k] * dev[, m])
      about[[key]] <- .ctAdequacyAbout(1L, variable = vars[j],
        with = paste0(vars[k], '*', vars[m]))
    }
    for (k in seq_len(p)) {
      key <- paste0('nonlinear:cor(d', vars[j], '^2,', vars[k], ')')
      out[key] <- pc(change[, j]^2, dev[, k])
      about[[key]] <- .ctAdequacyAbout(1L, variable = vars[j], with = vars[k])
    }
  }
  if (length(covs)) for (cn in names(covs)) {
    z <- suppressWarnings(as.numeric(if (is.numeric(covs[[cn]])) covs[[cn]] else
      as.integer(as.factor(covs[[cn]]))))
    for (a in seq_len(ncol(per))) {
      key <- paste0('covariates:cor(', cn, ',', colnames(per)[a], ')')
      out[key] <- pc(z, per[, a])
      ab <- pabout[a, ]; ab$covariate <- cn
      about[[key]] <- ab
    }
  }
  attr(out, 'about') <- do.call(rbind, unname(about[names(out)]))
  out
}

#' Plot the adequacy checks
#'
#' Without \code{family}, plots each family's Holm adjusted p-value on a log
#' scale, against \code{alpha}. With a family, plots its statistics. For the
#' families over time gaps (\code{residuals}, \code{latent},
#' \code{volatility}, \code{scores}) this is each pair's estimate by gap with
#' a 95 per cent interval, for \code{periodic} each variable's z by period,
#' and for the others the 40 largest z. The intervals and z values are for
#' each statistic alone. The family's p-value, which allows for the number of
#' statistics, is the test.
#'
#' @param x A \code{ctFitAdequacy}.
#' @param family One family, or NULL for all of them.
#' @param ... Unused.
#' @return A ggplot.
#' @examples
#' \donttest{
#' if (isTRUE(ctJuliaStatus()$available)) {
#' model <- ctModel(LAMBDA = diag(2),
#'   manifestNames = c('Y1', 'Y2'), latentNames = c('eta1', 'eta2'),
#'   TDpredNames = 'TD1')
#' fit <- ctFit(ctsemtestdat, model, priors = TRUE)
#' adequacy <- ctFitAdequacy(fit)
#'
#' # One point per family of checks at its adjusted p-value. A family left of
#' # the dashed line at alpha, drawn in red, detects misfit.
#' print(plot(adequacy))
#'
#' # The correlations of the one-step-ahead errors of each pair of variables,
#' # by the time gap between rows, each with its 95 per cent interval.
#' # Correlations near zero mean the model accounts for how the variables
#' # follow each other over time. A red point's interval excludes zero, but
#' # the family's adjusted p-value, which allows for the number of
#' # correlations, is the test.
#' print(plot(adequacy, family = 'residuals'))
#' ctJuliaKill("session")
#' }
#' }
#' @export
plot.ctFitAdequacy <- function(x, family = NULL, ...) {
  flag <- scale_colour_manual(values = c(`FALSE` = 'grey35', `TRUE` = 'red3'), guide = 'none')
  if (is.null(family)) {
    f <- x$families
    label <- ifelse(f$family == 'tvcovariates', 'tvcovariates (not in verdict)', f$family)
    f$label <- factor(label, levels = rev(label))
    f$flagged <- f$p_adj < x$alpha
    return(ggplot(f, aes(x = pmax(.data$p_adj, 1e-12), y = .data$label)) +
      geom_vline(xintercept = x$alpha, linetype = 2, colour = 'grey50') +
      geom_point(aes(colour = .data$flagged), size = 2.5) + flag +
      scale_x_log10() +
      labs(x = 'Holm-adjusted p (dashed: alpha)', y = NULL,
        title = paste0(if (x$adequate) 'No family detects misfit' else
          'Misfit detected', ' at alpha = ', x$alpha,
          if (!x$adequate && isTRUE(x$close_fit)) ', shown within the close-fit bound'),
        subtitle = if (!is.na(x$projection)) paste0('Estimation removed by: ',
          x$projection)) +
      theme_bw() + theme(plot.title.position = 'plot'))
  }
  family <- as.character(family)[1]
  s <- x$statistics[x$statistics$family %in% family, , drop = FALSE]
  if (!nrow(s)) stop("No statistics for family '", family, "'. Checked: ",
    paste(x$families$family, collapse = ', '), call. = FALSE)
  fam <- x$families[x$families$family == family, , drop = FALSE]
  title <- if (nrow(fam)) sprintf('%s: p = %.2g, Holm-adjusted %.2g', family, fam$p[1],
    fam$p_adj[1]) else family
  s$beyond <- is.finite(s$z) & abs(s$z) > 1.96
  if (family %in% c('residuals', 'latent', 'volatility', 'scores') && any(!is.na(s$gap))) {
    s$gap <- factor(s$gap, levels = unique(s$gap))
    pair <- ifelse(s$variable == s$with, s$variable, paste(s$variable, s$with, sep = ' ~ '))
    s$pair <- factor(pair, levels = unique(pair))
    se <- ifelse(is.finite(s$z) & s$z != 0, abs(s$observed / s$z), NA_real_)
    s$lower <- s$observed - 1.96 * se
    s$upper <- s$observed + 1.96 * se
    ylab <- c(residuals = 'Correlation of errors', latent = 'Correlation of latent updates',
      volatility = 'Covariance of squared errors', scores = 'Mean product of row scores')
    return(ggplot(s, aes(x = .data$gap, y = .data$observed)) +
      geom_hline(yintercept = 0, colour = 'grey60') +
      geom_pointrange(aes(ymin = .data$lower, ymax = .data$upper, colour = .data$beyond),
        na.rm = TRUE) + flag +
      facet_wrap(~pair) +
      labs(x = 'Gap between rows', y = ylab[[family]], title = title,
        subtitle = 'Each with its 95% interval, before any adjustment') +
      theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  }
  if (family == 'periodic') {
    return(ggplot(s[is.finite(s$z), , drop = FALSE], aes(x = .data$period, y = .data$z,
      colour = .data$variable)) +
      geom_hline(yintercept = c(-1.96, 1.96), linetype = 2, colour = 'grey60') +
      geom_line() + geom_point(size = 1) + scale_x_log10() +
      labs(x = 'Period', y = 'z', colour = NULL, title = title) + theme_bw())
  }
  s <- s[is.finite(s$z), , drop = FALSE]
  shown <- utils::head(s[order(-abs(s$z)), , drop = FALSE], 40L)
  shown$statistic <- factor(make.unique(shown$statistic),
    levels = rev(make.unique(shown$statistic)))
  ggplot(shown, aes(x = .data$z, y = .data$statistic)) +
    geom_vline(xintercept = c(-1.96, 1.96), linetype = 2, colour = 'grey60') +
    geom_point(aes(colour = .data$beyond), size = 2) + flag +
    labs(x = 'z', y = NULL, title = title, subtitle = if (nrow(s) > nrow(shown))
      paste0('The ', nrow(shown), ' largest of ', nrow(s))) +
    theme_bw()
}

#' @export
print.ctFitAdequacy <- function(x, digits = 3, ...) {
  own <- x$families$family != 'tvcovariates'
  failing <- x$families$family[own & x$families$p_adj < x$alpha]
  cat("Adequacy: ", if (x$adequate) "no family detects misfit" else paste0("misfit ",
    "detected by ", length(failing), " of ", sum(own), " families"), " at alpha = ",
    x$alpha, if (!x$adequate && isTRUE(x$close_fit)) paste0(
      ", each shown within the close-fit bound (remaining correlations below ", x$close,
      ")"), "\n", sep = "")
  notes <- c(if (!is.na(x$projection)) paste0("estimation removed by: ", x$projection),
    if (!is.na(x$nsamples)) paste0(x$nsamples, " generated datasets"))
  if (length(notes)) cat("(", paste(notes, collapse = "; "), ")\n", sep = "")
  # A fit stored before the field existed has none: NULL, read as absent.
  if (isTRUE(x$informative) || isFALSE(x$informative))
    cat("The time varying covariates ", if (x$informative) "predict" else
      "do not detectably predict", " the errors (tvcovariates; not counted above, ",
      "as it tests information beyond the model's)\n", sep = "")
  cat("\n")
  f <- x$families
  f[c('worst_z', 'p', 'p_adj')] <- lapply(f[c('worst_z', 'p', 'p_adj')], signif, digits)
  print(f, row.names = FALSE)
  if (!is.null(x$size) && nrow(x$size)) {
    cat("\nSize of what remains (root mean square, bias-corrected; p_close tests",
      "that it is at least close):\n")
    s <- x$size[, c('measure', 'estimate', 'lower', 'upper', 'close', 'p_close')]
    s[c('estimate', 'lower', 'upper', 'p_close')] <-
      lapply(s[c('estimate', 'lower', 'upper', 'p_close')], signif, digits)
    print(s, row.names = FALSE)
  }
  invisible(x)
}

# Anderson-Darling against the uniform, for values already put through the
# reference distribution, with Marsaglia and Marsaglia's (2004) limiting
# distribution: c(statistic, p).
.ctAdequacyAD <- function(u) {
  u <- sort(u[is.finite(u)])
  n <- length(u)
  if (n < 10) return(NULL)
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  i <- seq_len(n)
  a2 <- -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u))))
  cdf <- if (a2 < 2) exp(-1.2337141 / a2) / sqrt(a2) * (2.00012 + (0.247105 -
    (0.0649821 - (0.0347962 - (0.011672 - 0.00168691 * a2) * a2) * a2) * a2) * a2) else
    exp(-exp(1.0776 - (2.30695 - (0.43424 - (0.082433 - (0.008056 - 0.0003146 * a2) *
      a2) * a2) * a2) * a2))
  c(a2, min(1, max(0, 1 - cdf)))
}

# The double-centred Euclidean distance matrix of the rows of X, for the
# distance correlation.
.ctAdequacyCentredDistance <- function(X) {
  D <- as.matrix(stats::dist(X))
  D - outer(rowMeans(D), colMeans(D), '+') + mean(D)
}
