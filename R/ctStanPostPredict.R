# Posterior predictive checking -------------------------------------------
#
# One entry point, ctPostPredPlots(), producing two families of panel:
#
#   structure   -- does the model reproduce the joint shape of the data?
#                  Marginal densities, the mean trajectory over time, the
#                  value/time and value/occasion clouds, the phase plane (rate
#                  of change against current value) that reveals nonlinear
#                  dynamics a linear drift cannot produce, and the lagged
#                  covariance structure. Most came from the old
#                  ctPostPredict(); the lagged covariances are ctFitCheckCov(),
#                  which used to be reachable only on its own or through the
#                  since-removed ctFitCheck() dashboard.
#
#   calibration -- is the predictive distribution the right width, in the right
#                  place, everywhere? Predicted interval against observed
#                  value, interval coverage, the probability integral
#                  transform, and the PIT resolved by time interval and by
#                  subject. These came from the old ctPostPredPlots().
#
# ctPostPredict() and ctStanPostPredict() remain as aliases.
#
# Colour convention, used by every panel here: the model is blue and the
# observed data is black. The two functions merged here disagreed about which
# was which -- and the bivariate panels had the two data sources swapped
# outright, so a plot labelled 'Observed' was showing model draws.

.ctPostPredCols <- c(Model = "#2166AC", Observed = "#111111")

# Panel groups. 'all' is both, in this order.
.ctPostPredGroups <- list(
  structure = c('Density', 'QuantileProbability', 'MeanTrajectory', 'ValueByTime',
    'ValueByOccasion', 'ChangeByValue', 'ChangeByTime', 'LaggedCovariance'),
  calibration = c('PredictedVsObserved', 'IntervalCoverage', 'PIT',
    'CalibrationByInterval', 'CalibrationBySubject', 'SubjectLogLik')
)

# The explanatory notes. Each panel carries one as a ggplot caption unless
# `notes=FALSE`. They say what the panel is and, more usefully, what a
# departure from the reference means -- a plot that only says 'here is a
# number' leaves the reader to guess which direction is bad.
.ctPostPredNotes <- function(interval, ndraws) {
  pc <- paste0(round(interval * 100, 1), '%')
  outpc <- round((1 - interval) * 100, 1)
  list(
    Density = paste0(
      'Marginal distribution of each variable. Blue: values generated from the ',
      'fitted model (', ndraws, ' draws). Black: the observed data. A shift in ',
      'location or width means the model does not reproduce the marginal, ',
      'before any question of dynamics arises. A binary, ordinal or count ',
      'variable is shown as the proportion at each value.'),
    MeanTrajectory = paste0(
      'Mean over subjects at each time, in equal-count bins of time. Dark ',
      'band: where the model puts ', pc, ' of the bin MEAN, across ', ndraws,
      ' generated datasets -- the reference the observed mean should sit ',
      'inside. Light band: where it puts ', pc, ' of individual observations, ',
      'which is the spread in the data rather than uncertainty about its ',
      'mean. The mean band is much the narrower of the two, which is the point ',
      'of the panel: a bias in the average level that disappears inside the ',
      'observation cloud of ValueByTime is plain against it.'),
    ValueByTime = paste0(
      'Shaded: the central 50, 80 and 95% of the model\'s predictive ',
      'distribution at each time, from ', ndraws, ' draws. Points: the observed ',
      'data, orange outside the 95% interval. Lines: the observed mean (solid) ',
      'and central 95% (dashed), smoothed over time as the shading is. A mean ',
      'line away from the middle of the shading means the trend is wrong; ',
      'dashed lines inside or outside the outer band mean the spread is.'),
    ValueByOccasion = paste0(
      'As the time panel, but against occasion number within subject rather ',
      'than elapsed time. Separates a misfit that follows measurement order ',
      '(fatigue, practice, panel conditioning) from one that follows time.'),
    ChangeByValue = paste0(
      'Phase plane: rate of change against the value it started from, shaded by ',
      'the 50, 80 and 95% predictive regions. A linear model implies a ',
      'band sloping down at the drift rate, the same everywhere. Observed points ',
      'that curve, or that flatten at the extremes while the regions do not, ',
      'indicate nonlinear dynamics. See ctPhasePortrait() for the model side of ',
      'this on its own.'),
    ChangeByTime = paste0(
      'Rate of change against time, plotted at the midpoint of each interval and ',
      'shaded by the 50, 80 and 95% predictive regions. A scatter that ',
      'widens or narrows over time while the regions do not points at the ',
      'diffusion rather than the drift.'),
    LaggedCovariance = paste0(
      'Lagged covariance or correlation of each variable with each other ',
      'variable, computed across subjects and averaged over matching ',
      'observation-index pairs. Points: the empirical value. Bars: the ',
      'central 95% of the same quantity over ', ndraws, ' generated datasets. ',
      'This is the panel that asks about dependence ACROSS time rather than ',
      'the marginal at each time, so it is where a wrong drift or diffusion ',
      'shows up even when every marginal matches. Computed by ',
      'ctFitCheckCov(), which can be called directly for splits by group.'),
    PredictedVsObserved = paste0(
      'Each observation against the central ', pc, ' predictive interval for ',
      'it, ordered along the x axis by predicted median so the interval reads ',
      'as a band. Orange points fall outside their own interval; about ',
      outpc, '% should.'),
    IntervalCoverage = paste0(
      'The same exceedances as a rate, in ten equal-count bins of predicted ',
      'median, so a misfit concentrated among high or low predictions is ',
      'visible. Dashed line: the nominal ', outpc, '%. Bars: 95% Wilson ',
      'interval for each bin.'),
    PIT = paste0(
      'Probability integral transform -- for each observation, the fraction of ',
      'the ', ndraws, ' generated values falling below it. Under a correctly ',
      'calibrated model this is uniform. A hump in the middle means the ',
      'predictive distribution is too wide, peaks at both ends mean it is too ',
      'narrow, and a tilt means a location bias. Grey lines: where 95% of bin ',
      'counts should fall under uniformity.'),
    CalibrationByInterval = paste0(
      'Mean PIT against the time interval since the previous observation, in ',
      'equal-count bins; 0.5 is correct. A departure that depends on the ',
      'interval implicates the dynamics -- drift or diffusion -- rather than ',
      'the measurement model, which cannot know the interval.'),
    CalibrationBySubject = paste0(
      'Mean PIT per subject, sorted; 0.5 is correct, and subjects at the ends ',
      'are the ones the model fits worst. Grey band: the range expected if a ',
      'subject\'s own observations were independent. They are not -- a random ',
      'effect or a persistent state makes them agree -- so the true band is ',
      'wider, and this one is a guide rather than a test.'),
    SubjectLogLik = paste0(
      'Distribution across subjects of each subject total log likelihood, as a ',
      'cumulative curve. Band: the same curve from ', ndraws, ' replicate ',
      'datasets the model generated, each with the same subjects and the same ',
      'observation schedule, so it is the right reference however few subjects ',
      'there are. The observed curve should sit inside it. Left of the band ',
      'means subjects are less likely under the model than it expects -- ',
      'systematic misfit spread across occasions; right means the model is ',
      'fitting them better than it should, which usually means overfitting or ',
      'a variance component absorbing the noise. The rug marks the individual ',
      'subjects; CalibrationBySubject names which are which. The observed ',
      'totals are evaluated at the point estimate, so they carry no parameter ',
      'uncertainty while the replicates do.'),
    QuantileProbability = paste0(
      'Quantiles .1, .3, .5, .7 and .9 of the values in each group of rows. ',
      'Black: the observed data. Blue bars: the central ', pc, ' of the same ',
      'quantile over ', ndraws, ' generated datasets. Where the groups split ',
      'rows by their own values, the x axis is a group\'s share of the rows that ',
      'agree with it on the other by terms, and the shaded column is the central ',
      pc, ' of the generated shares. Each generated dataset is split by its own ',
      'values. A ',
      'choice and response time variable shows the response time, split by the ',
      'boundary reached, which makes this the quantile probability plot of a ',
      'drift diffusion model.')
  )
}

# Added to the LaggedCovariance caption when `by` has terms it cannot apply:
# the lagged covariances are computed by ctFitCheckCov(), whose split is the
# observed data's for every generated dataset.
.ctPostPredByCovNote <- paste0(' The by terms that read a manifest variable ',
  'are not applied in this panel.')

# The observed row log-likelihood is evaluated at the point estimate while the
# generated ones vary over draws, so the LogLik facet is not symmetric between
# the two sides. Worth saying on the panels that show it rather than leaving
# the reader to assume otherwise.
.ctPostPredLLNote <- paste0(
  ' LogLik is each row\'s log-likelihood, and its distribution should match ',
  'like any other quantity -- but the observed side is evaluated at the point ',
  'estimate, so it carries no parameter uncertainty while the generated side does.')

.ctPostPredCaption <- function(g, key, notes, interval, ndraws, hasll = FALSE,
  extra = NULL) {
  if (!isTRUE(notes)) return(g)
  txt <- .ctPostPredNotes(interval, ndraws)[[key]]
  if (is.null(txt)) return(g)
  if (hasll) txt <- paste0(txt, .ctPostPredLLNote)
  if (!is.null(extra)) txt <- paste0(txt, extra)
  g + labs(caption = paste(strwrap(txt, width = 105), collapse = '\n')) +
    theme(plot.caption = element_text(hjust = 0, size = rel(.75),
      colour = 'grey25', margin = margin(t = 6)))
}


#' Create a data.table to compare data generated from a ctsem fit with the original data.
#'
#' This function allows for easy comparison of data generated from a fitted ctsem model
#' with the original data used to fit the model. It provides options to include residuals
#' in the comparison.
#'
#' @param fit A fitted ctsem model, from either backend.
#' @param residuals If set to TRUE, includes standardised prior residuals in the comparison,
#' as extra rows whose variable names are suffixed \code{' std. res.'}. Needs one Kalman
#' filter pass per generated dataset, so it is much slower than the default.
#' @param nsamples Integer or NA. Number of generated datasets to use. If the fit carries
#' more than this, draws are subsampled, and if it carries none, this many are generated.
#' NA uses the datasets the fit carries, or the \code{\link{ctGenerateFromFit}} default.
#'
#' @param by,bydata Groups of rows, as in \code{\link{ctPostPredPlots}}. When given, the
#' table has two more columns: \code{Group}, each row's group in the generated dataset it
#' belongs to, and \code{obsGroup}, its group in the observed data.
#'
#' @return A long data table with one row per generated draw x data row x variable, carrying
#' the generated \code{value}, the corresponding \code{obsValue}, and the \code{id},
#' \code{Time} and \code{TimeInterval} of that data row. \code{LogLik} appears as an extra
#' 'variable', holding the row-wise log likelihood.
#'
#' @seealso \code{\link{ctPostPredPlots}}, which turns this into diagnostic plots.
#'
#' @examples
#' data_comparison <- ctPostPredData(ctstantestfit)
#'
#' @export
ctPostPredData <- function(fit, residuals = FALSE, nsamples = NA, by = NULL,
  bydata = NULL){
  fit <- .ctPostPredGenerated(fit, nsamples)
  groups <- if(!is.null(by)) .ctPostPredBy(fit, by, bydata, parent.frame())
  .ctPostPredTable(fit, residuals, groups)
}

# The fit with its generated datasets: generated if it has none, and
# subsampled to `nsamples` if it has more. Every panel of ctPostPredPlots()
# reads the one set this returns.
.ctPostPredGenerated <- function(fit, nsamples = NA){
  if(is.null(fit$generated)){
    fit <- if(is.na(nsamples)) ctGenerateFromFit(fit) else
      ctGenerateFromFit(fit, nsamples = nsamples)
  }
  if(!is.na(nsamples) && dim(fit$generated$Y)[1] > nsamples){
    keep <- sort(sample.int(dim(fit$generated$Y)[1], nsamples))
    fit$generated$Y <- fit$generated$Y[keep, , , drop = FALSE]
    fit$generated$llrow <- fit$generated$llrow[keep, , drop = FALSE]
  }
  fit
}

# The long table of ctPostPredData(). `groups` is .ctPostPredBy()'s result or
# NULL; with it the table gains `Group` and `obsGroup`.
.ctPostPredTable <- function(fit, residuals = FALSE, groups = NULL){
  if(1 == 99) Group <- obsGroup <- NULL

  ll <- melt(
    data.table(sample=1:nrow(fit$generated$llrow),(fit$generated$llrow)),
    id.vars = c('sample'),variable.name = 'row')[order(sample),]
  ll[['row']] <- as.numeric(ll[['row']])
  ll <- cbind(ll[,1:2],variable='LogLik',ll[,3])

  dat=fit$generated$Y
  dat <- as.data.table(dat,na.rm = FALSE)
  v1name <- colnames(dat)[!colnames(dat) %in% c('sample','row','value')]
  data.table::setnames(dat,v1name,'variable')

  # `as.data.table()` on the generated array keys the result <sample,row,variable>
  # from the character dimnames, so the table arrives in LEXICOGRAPHIC row order
  # -- 1, 10, 11, 2, 3, ... `row` is retyped to numeric on the next line, but the
  # stale key survives the retype, and setorder() then sees a request it believes
  # is already satisfied and does nothing. Silently. The result was a TimeInterval
  # diffed across a scrambled sequence for every subject whose rows span a
  # digit-count boundary, surfacing as negative time intervals in the by-interval
  # panel. Values were never misplaced -- as.data.table carries each label with
  # its own value -- so TimeInterval was the whole of the damage. Drop the key first.
  setkey(dat, NULL)
  dat[['sample']] <- as.integer(dat[['sample']])
  dat[['row']] <- as.numeric(dat[['row']])
  setorder(dat,'sample','row')
  setkey(ll, NULL)
  setorder(ll,'sample','row')
  dat <- rbind(dat,ll)

  # The observed data, the row-to-subject map, the times and the fitted row
  # likelihoods, from whichever backend produced the fit.
  idmap <- .ctFitIdMap(fit)
  rowsubject <- .ctFitRowSubject(fit)
  rowtime <- .ctFitRowTime(fit)
  truedat <- .ctFitObservedY(fit)

  dat[,id:= rowsubject[row]]
  dat[,id:=idmap[[1]][match(id,idmap[[2]])]]
  dat[,Time:=rowtime[row]]
  dat[,TimeInterval:=c(NA,diff(Time)),by=.(sample,id,variable)]

  # The cheap guard for the ordering trap above: time runs forwards within a
  # subject, so a negative interval means the table was diffed out of order.
  if(any(dat$TimeInterval < 0, na.rm = TRUE)) stop(
    'ctPostPredData(): negative time intervals -- the generated data was ordered ',
    'by row label rather than row number. This is a bug, please report it.',
    call. = FALSE)

  truell <- .ctFitObservedRowLoglik(fit)
  truell[apply(truedat,1,function(x) all(is.na(x)))] <- NA #ensure missings propagate to likelihood also
  dat=merge(dat, #generated
    melt(data.table(row=1:max(dat$row),cbind(truedat, #true
      LogLik=truell)),#fitted
      id.vars='row',value.name = 'obsValue'),by=c('row','variable'),all=T)

  if(residuals){
    ft <- fit
    stderrprior <- list()
    for(i in 1:max(ll[['sample']])){
      ft <- .ctFitReplaceY(fit, matrix(fit$generated$Y[i,,],ncol=ncol(truedat)))
      stderrprior[[i]] <- data.table(sample=i,suppressMessages(meltkalman(ctKalmanArray(ft,standardisederrors = TRUE))))[Element %in% 'errstdprior',.(sample,Row,value,Obs)]
    }
    stderrprior <- rbindlist(stderrprior)
    stderrpriorObs<-data.table(suppressMessages(
      meltkalman(ctKalmanArray(fit,standardisederrors = TRUE))))[Element %in% 'errstdprior',.(Row,value,Obs)]
    setnames(stderrpriorObs,'value','obsValue')
    stderrprior<-merge(stderrprior,stderrpriorObs)
    setnames(stderrprior,c('Row','Obs'),c('variable','row'))
    stderrprior[,variable:=paste0(variable,' std. res.')]
    # The residual rows need the same id/time columns the rest of `dat` carries,
    # derived from the row index the same way. Without them the rbind below has
    # never been able to run -- this branch was broken for every backend,
    # including stan. Ordered explicitly before differencing, for the same
    # reason the generated block above is.
    stderrprior[,id:= rowsubject[row]]
    stderrprior[,id:=idmap[[1]][match(id,idmap[[2]])]]
    stderrprior[,Time:=rowtime[row]]
    setkey(stderrprior, NULL)
    setorder(stderrprior, sample, variable, row)
    stderrprior[,TimeInterval:=c(NA,diff(Time)),by=.(sample,id,variable)]
    dat <- rbind(dat,stderrprior[,colnames(dat),with=FALSE])
  }

  if(!is.null(groups)){
    gen <- if(is.null(groups$gen)) groups$obs[dat$row] else
      groups$gen[cbind(dat$sample, dat$row)]
    dat[, Group := factor(groups$labels[gen], levels = groups$labels)]
    dat[, obsGroup := factor(groups$labels[groups$obs[row]], levels = groups$labels)]
  }

  return(dat)
}


# Groups of rows for ctPostPredPlots(by=). `by` is a character vector of
# column names or a one-sided formula; each of its variables (formula terms
# in the sense of `terms()`'s `variables`) is evaluated on a data frame of the
# fitted rows -- id, time, manifest variables and predictors, plus the columns
# of `bydata` -- and every combination of their values is a group. A term
# that reads a manifest variable is evaluated again on each generated dataset,
# its manifest columns replaced by that dataset's values with the observed
# data's missingness, since a generated row's outcome is not the observed
# row's: copying the observed split onto generated rows would put generated
# correct responses in the error group. Returns
#   labels   the group labels, in the order of each term's values, first term
#            slowest
#   obs      each row's group in the observed data, as an index into labels,
#            NA where a term is NA
#   gen      draws x rows, each row's group in each generated dataset, or NULL
#            where no term reads a manifest variable (obs then holds for all)
#   cell     each row's group on the terms that read no manifest variable, as
#            a label: the rows a QuantileProbability share is taken over
#   cellterms  the labels of those terms
#   reads    the manifest variables the terms read
#   outcome  whether any term reads one
#   panels   per group, its QuantileProbability panel: its values of the terms
#            that read no manifest variable, after the first of them. NULL
#            where there is at most one such term.
#   shortlabels  per group, its label without the panel's terms, or NULL
.ctPostPredBy <- function(fit, by, bydata = NULL, env = parent.frame()){
  ctm <- .ctFitModelObject(fit)
  mans <- ctm$manifestNames
  Yobs <- .ctFitObservedY(fit)
  Ygen <- fit$generated$Y
  N <- nrow(Yobs)
  rows <- as.data.frame(.ctFitLongData(fit))
  if(nrow(rows) != N) stop('ctPostPredPlots(): the fitted data have ', nrow(rows),
    ' rows and the filter ', N, '. This is a bug, please report it.', call. = FALSE)
  rows[mans] <- as.data.frame(Yobs)
  if(!is.null(bydata)) rows <- .ctPostPredByData(rows, bydata, ctm)

  if(inherits(by, 'formula')){
    if(length(by) != 2L) stop('by must be a one-sided formula, such as ~ condition.',
      call. = FALSE)
    terms <- as.list(attr(stats::terms(by), 'variables'))[-1L]
    env <- environment(by)
  } else if(is.character(by) && length(by)){
    bad <- setdiff(by, names(rows))
    if(length(bad)) stop('by names columns that are not in the data: ',
      paste(bad, collapse = ', '), '. Available: ', paste(names(rows), collapse = ', '),
      '. Further columns can be supplied with bydata.', call. = FALSE)
    terms <- lapply(by, as.name)
  } else stop('by must be a character vector of column names or a one-sided formula.',
    call. = FALSE)
  if(!length(terms)) stop('by has no terms.', call. = FALSE)

  labs <- vapply(terms, function(e){
    if(is.call(e) && identical(e[[1L]], as.name('I'))) e <- e[[2L]]
    paste(deparse(e, width.cutoff = 500L), collapse = ' ')
  }, character(1))
  reads <- lapply(terms, function(e) intersect(all.vars(e), mans))
  outcome <- lengths(reads) > 0L

  evalterm <- function(k, data){
    v <- tryCatch(eval(terms[[k]], data, env), error = function(e) stop(
      'by term ', labs[k], ' could not be evaluated: ', conditionMessage(e),
      call. = FALSE))
    if(length(v) == 1L) v <- rep(v, N)
    if(length(v) != N) stop('by term ', labs[k], ' gave ', length(v),
      ' values for ', N, ' rows.', call. = FALSE)
    v
  }
  obsv <- lapply(seq_along(terms), evalterm, data = rows)
  # A term read on each generated dataset groups by its values there, so it
  # must take few: a group per value of a response time is not a grouping.
  for(k in which(outcome)){
    nv <- length(unique(obsv[[k]][!is.na(obsv[[k]])]))
    if(nv > 20) stop('by term ', labs[k], ' reads ', paste(reads[[k]], collapse = ', '),
      ' and takes ', nv, ' values in the data. Give it a few, for example with a ',
      'condition such as ', reads[[k]][1], ' > 0 or with cut() and fixed breaks.',
      call. = FALSE)
  }

  # Each generated dataset's values of the terms that read it, as character,
  # draws x rows.
  genv <- vector('list', length(terms))
  if(any(outcome)){
    S <- dim(Ygen)[1]
    missing <- is.na(Yobs)
    data <- as.list(rows)
    for(k in which(outcome)) genv[[k]] <- matrix(NA_character_, S, N)
    flevels <- vector('list', length(terms))
    for(s in seq_len(S)){
      ys <- matrix(Ygen[s, , ], nrow = N)
      ys[missing] <- NA
      for(j in seq_along(mans)) data[[mans[j]]] <- ys[, j]
      for(k in which(outcome)){
        v <- evalterm(k, data)
        if(is.factor(v)) flevels[[k]] <- union(flevels[[k]], levels(v))
        genv[[k]][s, ] <- as.character(v)
      }
    }
  }

  # Codes per term, over the values either side takes: a factor's levels in
  # its order, otherwise the values sorted.
  nlev <- numeric(length(terms))
  obsc <- genc <- levs <- vector('list', length(terms))
  for(k in seq_along(terms)){
    o <- obsv[[k]]
    if(is.factor(o)) lv <- levels(o) else {
      u <- unique(o[!is.na(o)])
      lv <- as.character(sort(u))
    }
    if(outcome[k]){
      g <- genv[[k]]
      extra <- setdiff(unique(c(flevels[[k]], g[!is.na(g)])), lv)
      if(length(extra) && !is.factor(o)){
        num <- suppressWarnings(as.numeric(c(lv, extra)))
        lgl <- c(lv, extra) %in% c('TRUE', 'FALSE')
        lv <- if(!anyNA(num)) c(lv, extra)[order(num)] else if(all(lgl))
          intersect(c('FALSE', 'TRUE'), c(lv, extra)) else sort(c(lv, extra))
      } else lv <- c(lv, extra)
      genc[[k]] <- matrix(match(g, lv), nrow(g))
    }
    obsc[[k]] <- match(as.character(o), lv)
    levs[[k]] <- lv
    nlev[k] <- length(lv)
  }

  # Combined codes, first term slowest, and labels for those that occur.
  combine <- function(ks, codes){
    out <- 0
    for(k in ks){
      mult <- prod(nlev[ks[ks > k]])
      out <- out + (codes[[k]] - 1) * mult
    }
    out + 1
  }
  # Labels of combined codes over the terms ks, naming the terms `show`.
  label <- function(ks, code, show = ks){
    vapply(code, function(cc){
      parts <- vapply(show, function(k){
        mult <- prod(nlev[ks[ks > k]])
        paste0(labs[k], ': ', levs[[k]][((cc - 1) %/% mult) %% nlev[k] + 1])
      }, character(1))
      paste(parts, collapse = ', ')
    }, character(1))
  }
  ks <- seq_along(terms)
  obscode <- combine(ks, obsc)
  gencode <- NULL
  if(any(outcome)){
    S <- dim(Ygen)[1]
    gcodes <- lapply(ks, function(k) if(outcome[k]) genc[[k]] else
      matrix(obsc[[k]], S, N, byrow = TRUE))
    gencode <- combine(ks, gcodes)
  }
  occur <- sort(unique(c(obscode, as.vector(gencode))))
  occur <- occur[!is.na(occur)]
  design <- which(!outcome)
  cell <- if(length(design)){
    cc <- combine(design, obsc)
    out <- rep(NA_character_, N)
    out[!is.na(cc)] <- label(design, cc[!is.na(cc)])
    out
  } else rep('All', N)
  # The first term that reads no manifest variable places the groups along a
  # QuantileProbability panel, and each combination of the later such terms
  # has a panel of its own, so that a panel's lines join groups that differ in
  # one condition.
  later <- design[-1L]

  list(labels = label(ks, occur), obs = match(obscode, occur),
    gen = if(!is.null(gencode)) matrix(match(gencode, occur), nrow(gencode)),
    cell = cell, cellterms = labs[design], reads = unique(unlist(reads)),
    outcome = any(outcome),
    panels = if(length(later)) label(ks, occur, later),
    shortlabels = if(length(later)) label(ks, occur, setdiff(ks, later)))
}

# The fitted rows with the columns of `bydata` they lack, matched by id and
# time. Columns the fitted data hold are read from the fitted data.
.ctPostPredByData <- function(rows, bydata, ctm){
  idn <- ctm$subjectIDname
  tn <- ctm$timeName
  bd <- as.data.frame(bydata)
  if(!all(c(idn, tn) %in% names(bd))) stop('bydata must hold the id and time ',
    'columns, ', idn, ' and ', tn, '.', call. = FALSE)
  extra <- setdiff(names(bd), names(rows))
  if(!length(extra)) return(rows)
  key <- function(d) paste(as.character(d[[idn]]), sprintf('%.15g', as.numeric(d[[tn]])),
    sep = '\r')
  bkey <- key(bd)
  if(anyDuplicated(bkey)) stop('bydata has more than one row for some id and time.',
    call. = FALSE)
  i <- match(key(rows), bkey)
  if(all(is.na(i))) stop('No row of bydata matches the fitted data by ', idn,
    ' and ', tn, '.', call. = FALSE)
  if(anyNA(i)) warning(sum(is.na(i)), ' of ', length(i), ' fitted rows have no row ',
    'in bydata, and are left out of the groups that read its columns.', call. = FALSE)
  rows[extra] <- bd[i, extra, drop = FALSE]
  rows
}


# The generated and observed data as aligned arrays, for the panels that need
# per-row structure rather than the long table -- the derivatives especially,
# where a row has to be differenced against the right neighbouring row.
.ctPostPredArrays <- function(fit, nsamples = NA, datarows = 'all', groups = NULL){
  fit <- .ctPostPredGenerated(fit, nsamples)
  Ygen <- fit$generated$Y
  Yobs <- .ctFitObservedY(fit)
  time <- .ctFitRowTime(fit)
  subject <- .ctFitRowSubject(fit)

  nrows <- nrow(Yobs)
  if(identical(datarows[1], 'all')) datarows <- seq_len(nrows)
  datarows <- as.integer(datarows)
  if(any(is.na(datarows) | datarows < 1 | datarows > nrows)) stop(
    'datarows must index rows of the data: 1 to ', nrows, call. = FALSE)

  # Subset ONCE. The old ctPostPredict() subset Ygen and Ydat and then indexed
  # the results by datarows a second time, so any actual subset threw
  # 'subscript out of bounds' -- the argument had never worked.
  # The groups are taken on every row first and subset after, so a term that
  # reads the whole dataset (a median, say) reads all of it.
  S <- dim(Ygen)[1]
  if(is.null(groups)) groups <- list(labels = 'All', obs = rep(1L, nrows),
    gen = NULL, cell = rep('All', nrows), cellterms = character(0))
  list(
    Ygen = Ygen[, datarows, , drop = FALSE],
    Yobs = Yobs[datarows, , drop = FALSE],
    time = time[datarows],
    subject = subject[datarows],
    varnames = colnames(Yobs),
    ndraws = S,
    labels = groups$labels,
    obsGroup = groups$obs[datarows],
    genGroup = if(is.null(groups$gen)) matrix(groups$obs[datarows], S,
      length(datarows), byrow = TRUE) else groups$gen[, datarows, drop = FALSE],
    cell = groups$cell[datarows],
    cellterms = groups$cellterms,
    panels = groups$panels,
    shortlabels = groups$shortlabels
  )
}


# A bivariate panel: the model's predictive region as shading, the observed data
# as points on top of it.
#
# The helper this replaces took the model as group 1 and the observed as group 2
# while labelling group 1 'Observed', so every panel it drew was reversed -- the
# red cloud was the data and the blue points were the model. It also estimated
# the model density from 300 subsampled draws (the group-1 cap) while giving the
# observed data the 50000 budget, which is backwards twice over.
#
# The shading is highest-density regions, not a raw density ramp. A ramp keyed to
# the normalised density fades the model's tails to invisible, so a model that
# does reach the outlying observations looks as though it cannot -- the reader
# sees a compact blob and points well outside it, and reads misfit that is not
# there. An HDR band says something a reader can act on instead: 95% of the
# model's predictive mass lies inside the outer band, so about 5% of the
# observations should fall outside it. That proportion goes in the subtitle,
# which turns the panel from an impression into a number.
.ctPostPredHDR <- function(mx, my, hx, hy, resolution, xlim, ylim,
  probs = c(.5, .8, .95)){
  k <- try(MASS::kde2d(mx, my, h = c(hx, hy), n = resolution,
    lims = c(xlim, ylim)), silent = TRUE)
  if(inherits(k, 'try-error') || !all(is.finite(k$z))) return(NULL)
  cell <- diff(k$x[1:2]) * diff(k$y[1:2])
  z <- as.vector(k$z)
  ord <- order(z, decreasing = TRUE)
  cum <- cumsum(z[ord]) * cell
  # Density height at which the enclosed mass first reaches each probability.
  # Anything at or above that height is inside the region.
  lev <- vapply(probs, function(p){
    i <- which(cum >= p)
    if(!length(i)) min(z) else z[ord][i[1]]
  }, numeric(1))
  list(k = k, lev = lev, probs = probs)
}

.ctPostPredDensity2d <- function(obsx, obsy, modx, mody, xlab, ylab,
  title = '', resolution = 100, maxobs = 4000, maxmod = 60000,
  trim = c(.005, .995), trimx = trim, probs = c(.5, .8, .95)){

  if(1 == 99) x <- y <- z <- Outside <- NULL

  keep <- function(a, b){ i <- which(is.finite(a) & is.finite(b)); list(x = a[i], y = b[i]) }
  o <- keep(obsx, obsy); m <- keep(modx, mody)
  if(length(o$x) < 2 || length(m$x) < 10) return(NULL)
  if(length(unique(m$x)) < 2 || length(unique(m$y)) < 2) return(NULL)

  # Limits from both sources together, so neither is clipped in favour of the
  # other. The old version set the model's values to NA outside its own 0.5/99.5
  # percentiles but left the observed untouched, which narrowed the model's
  # apparent spread relative to the data it was being compared against.
  # `trimx` is the identity for panels whose x axis is a design variable -- time,
  # or occasion number. Those are known, not generated, so there is nothing
  # extreme to clip, and trimming them drops the first and last measurement
  # occasion off the edge of the plot.
  lim <- function(a, b, tr) range(quantile(c(a, b), tr, na.rm = TRUE))
  xlim <- lim(o$x, m$x, trimx); ylim <- lim(o$y, m$y, trim)
  if(diff(xlim) <= 0 || diff(ylim) <= 0) return(NULL)

  if(length(m$x) > maxmod){ i <- sample.int(length(m$x), maxmod); m$x <- m$x[i]; m$y <- m$y[i] }

  bw <- function(v){
    h <- try(MASS::bandwidth.nrd(v), silent = TRUE)
    if(inherits(h, 'try-error') || !is.finite(h) || h <= 0) diff(range(v)) / 10 else h
  }
  hx <- bw(m$x); hy <- bw(m$y)
  if(!is.finite(hx) || hx <= 0 || !is.finite(hy) || hy <= 0) return(NULL)

  hdr <- .ctPostPredHDR(m$x, m$y, hx, hy, min(resolution, 200L), xlim, ylim, probs)
  if(is.null(hdr)) return(NULL)
  k <- hdr$k; lev <- hdr$lev

  # Filled contours of the density at those heights, rather than a raster of
  # binned cells -- the region boundary is a smooth curve, not a staircase.
  # Breaks must ascend, and the density heights descend as the enclosed mass
  # grows, so they go in reversed.
  labs_band <- paste0(round(probs * 100), '%')
  brk <- unique(c(rev(lev), max(k$z) * 1.001))
  if(length(brk) < 2) return(NULL)
  grid <- data.table(
    x = rep(k$x, times = length(k$y)),
    y = rep(k$y, each = length(k$x)),
    z = as.vector(k$z))

  gi <- pmin(pmax(findInterval(o$x, k$x), 1L), length(k$x))
  gj <- pmin(pmax(findInterval(o$y, k$y), 1L), length(k$y))
  ondens <- k$z[cbind(gi, gj)]
  ongrid <- o$x >= xlim[1] & o$x <= xlim[2] & o$y >= ylim[1] & o$y <= ylim[2]
  inside <- ongrid & ondens >= lev[length(lev)]
  pcout <- round(100 * mean(!inside), 1)
  # Derived from `probs`, not written in: the outer region is whatever the last
  # entry says it is, and so is the rate that should fall outside it.
  outerpc <- round(100 * probs[length(probs)], 1)
  nominalpc <- round(100 * (1 - probs[length(probs)]), 1)

  nobs <- length(o$x)
  od <- data.table(x = o$x, y = o$y, Outside = !inside)
  if(nobs > maxobs) od <- od[sample.int(nobs, maxobs)]

  # Light to dark with increasing density, so the 50% core reads as the centre.
  # geom_contour_filled hands back bands in ascending height, i.e. widest region
  # first, so the labels run the same way.
  fills <- grDevices::colorRampPalette(
    c('#DCE7F1', .ctPostPredCols[['Model']]))(length(brk) - 1L)

  ggplot() +
    geom_contour_filled(data = grid, aes(x = x, y = y, z = z), breaks = brk) +
    scale_fill_manual(name = 'Model predictive region', values = fills,
      labels = rev(labs_band)[seq_len(length(brk) - 1L)]) +
    geom_point(data = od, aes(x = x, y = y, colour = Outside), size = .8, alpha = .7) +
    scale_colour_manual(name = '', guide = 'none',
      values = c('FALSE' = .ctPostPredCols[['Observed']], 'TRUE' = '#D95F02')) +
    # Expanded rather than flush: a point sitting exactly on the limit -- every
    # occasion-1 observation does -- is half outside a flush panel and reads as
    # absent.
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = xlab, y = ylab, title = title,
      subtitle = paste0('Points: observed', if(nobs > maxobs)
        paste0(' (', maxobs, ' of ', nobs, ' shown)') else '',
        '. ', pcout, '% fall outside the ', outerpc, '% region (orange); about ',
        nominalpc, '% should.')) +
    theme_bw() +
    theme(legend.position = 'bottom',
      plot.subtitle = element_text(size = rel(.8), colour = 'grey30'))
}


# Smoothed mean and quantiles of y given x, at each value of `grid`: the mean
# by local linear regression, the quantiles as quantiles of the deviations from
# that mean, both weighted by a normal kernel in x with sd `h`. Taken from the
# deviations, a quantile follows a trend inside the kernel's window instead of
# widening by it, which at the first and last occasions of a rising series is
# most of the spread. `eff` is the kernel's effective number of points.
.ctPostPredSmooth <- function(x, y, grid, h, probs){
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  ng <- length(grid)
  m <- eff <- rep(NA_real_, ng)
  q <- matrix(NA_real_, ng, length(probs))
  if(length(x) < 2) return(list(mean = m, q = q, eff = rep(0, ng)))
  for(i in seq_len(ng)){
    d <- x - grid[i]
    w <- stats::dnorm(d / h)
    s0 <- sum(w); s1 <- sum(w * d); s2 <- sum(w * d^2)
    t0 <- sum(w * y); t1 <- sum(w * d * y)
    den <- s0 * s2 - s1^2
    m[i] <- if(den > 1e-10 * s0 * s2) (s2 * t0 - s1 * t1) / den else t0 / s0
    eff[i] <- s0^2 / sum(w^2)
  }
  r <- y - stats::approx(grid, m, xout = x, rule = 2)$y
  o <- order(r); r <- r[o]; x <- x[o]
  n <- length(r)
  for(i in seq_len(ng)){
    w <- stats::dnorm((x - grid[i]) / h)
    cw <- (cumsum(w) - w / 2) / sum(w)
    j <- findInterval(probs, cw)
    q[i, ] <- m[i] + vapply(seq_along(probs), function(k){
      jj <- j[k]
      if(jj < 1L) return(r[1L])
      if(jj >= n) return(r[n])
      f <- (probs[k] - cw[jj]) / (cw[jj + 1L] - cw[jj])
      if(!is.finite(f)) f <- 0
      r[jj] + f * (r[jj + 1L] - r[jj])
    }, numeric(1L))
  }
  list(mean = m, q = q, eff = eff)
}

# A panel against a design variable -- time, or occasion number: the model's
# central predictive intervals at each value of it as shading, the observed
# data as points, and the observed mean and central interval as lines. The
# bivariate density regions of .ctPostPredDensity2d treat x as random, which
# time is not: their regions narrow at the first and last occasions, where
# there is less x around, and a comparison at a given time is what the panel
# is read for. Both sides are smoothed on the same grid with the same kernel,
# so a gap between the lines and the shading is the data's and not the
# smoother's. The model's values are taken from the rows observed, as
# MeanTrajectory's are.
.ctPostPredBand <- function(obsx, obsy, modx, mody, xlab, ylab, title = '',
  resolution = 100, maxobs = 4000, maxmod = 60000, trim = c(.005, .995),
  probs = c(.5, .8, .95)){

  if(1 == 99) x <- y <- lo <- hi <- band <- line <- Outside <- NULL

  oi <- which(is.finite(obsx) & is.finite(obsy))
  mi <- which(is.finite(modx) & is.finite(mody))
  if(length(oi) < 2 || length(mi) < 10) return(NULL)
  ox <- obsx[oi]; oy <- obsy[oi]; mx <- modx[mi]; my <- mody[mi]
  xlim <- range(ox)
  if(diff(xlim) <= 0) return(NULL)
  if(length(mx) > maxmod){ i <- sample.int(length(mx), maxmod); mx <- mx[i]; my <- my[i] }

  h <- try(MASS::bandwidth.nrd(ox) / 4, silent = TRUE)
  if(inherits(h, 'try-error') || !is.finite(h) || h <= 0) h <- diff(xlim) / 20
  grid <- seq(xlim[1], xlim[2], length.out = max(20L, min(as.integer(resolution), 200L)))

  tails <- sort(unique(c((1 - probs) / 2, 1 - (1 - probs) / 2)))
  ms <- .ctPostPredSmooth(mx, my, grid, h, tails)
  os <- .ctPostPredSmooth(ox, oy, grid, h, tails)
  outer <- max(probs)
  lo <- function(p) match((1 - p) / 2, tails)
  hi <- function(p) match(1 - (1 - p) / 2, tails)

  labs_band <- paste0(round(probs * 100), '%')
  bands <- rbindlist(lapply(seq_along(probs), function(k) data.table(x = grid,
    lo = ms$q[, lo(probs[k])], hi = ms$q[, hi(probs[k])], band = labs_band[k])))
  bands[, band := factor(band, levels = rev(labs_band))]

  # The observed lines stop where the kernel holds too few observations for the
  # statistic: a few for the mean, and enough for the outer quantiles to be
  # more than the most extreme point.
  outerlab <- paste0(round(outer * 100), '%')
  obsl <- rbind(
    data.table(x = grid, y = os$mean, line = 'Mean', part = 'mean',
      enough = os$eff >= 5),
    data.table(x = grid, y = os$q[, lo(outer)], line = outerlab, part = 'lo',
      enough = os$eff >= 2 / (1 - outer)),
    data.table(x = grid, y = os$q[, hi(outer)], line = outerlab, part = 'hi',
      enough = os$eff >= 2 / (1 - outer)))
  obsl <- obsl[enough == TRUE & is.finite(y)]

  # Outside: beyond the model's outer interval at the observation's own x.
  blo <- stats::approx(grid, ms$q[, lo(outer)], xout = ox, rule = 2)$y
  bhi <- stats::approx(grid, ms$q[, hi(outer)], xout = ox, rule = 2)$y
  outside <- oy < blo | oy > bhi
  pcout <- round(100 * mean(outside), 1)
  outerpc <- round(100 * outer, 1)
  nominalpc <- round(100 * (1 - outer), 1)

  ylim <- range(quantile(c(oy, my), trim, na.rm = TRUE), obsl$y)
  nobs <- length(ox)
  od <- data.table(x = ox, y = oy, Outside = outside)
  if(nobs > maxobs) od <- od[sample.int(nobs, maxobs)]

  fills <- grDevices::colorRampPalette(
    c('#DCE7F1', .ctPostPredCols[['Model']]))(length(probs))

  ggplot() +
    geom_ribbon(data = bands, aes(x = x, ymin = lo, ymax = hi, fill = band)) +
    scale_fill_manual(name = 'Model', values = fills,
      breaks = rev(labs_band), guide = guide_legend(order = 1)) +
    geom_point(data = od, aes(x = x, y = y, colour = Outside), size = .8, alpha = .7) +
    scale_colour_manual(name = '', guide = 'none',
      values = c('FALSE' = .ctPostPredCols[['Observed']], 'TRUE' = '#D95F02')) +
    geom_line(data = obsl, aes(x = x, y = y, linetype = line,
      group = interaction(line, part)), colour = .ctPostPredCols[['Observed']],
      linewidth = .6) +
    scale_linetype_manual(name = 'Observed', values = stats::setNames(
      c('solid', 'dashed'), c('Mean', outerlab)), breaks = c('Mean', outerlab),
      guide = guide_legend(order = 2)) +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = xlab, y = ylab, title = title,
      subtitle = paste0('Points: observed', if(nobs > maxobs)
        paste0(' (', maxobs, ' of ', nobs, ' shown)') else '',
        '. ', pcout, '% fall outside the ', outerpc, '% interval (orange); about ',
        nominalpc, '% should.')) +
    theme_bw() +
    theme(legend.position = 'bottom', legend.box = 'horizontal',
      plot.subtitle = element_text(size = rel(.8), colour = 'grey30'))
}


# Difference quotients for the rate-of-change panels: for lag k, every position
# j whose partner j+k belongs to the same subject.
.ctPostPredDiff <- function(arr, v, lag, jitter = 0){
  n <- length(arr$time)
  if(n <= lag) return(NULL)
  j <- seq_len(n - lag)
  dt <- arr$time[j + lag] - arr$time[j]
  ok <- arr$subject[j] == arr$subject[j + lag] & is.finite(dt) & dt > 0
  j <- j[ok]
  if(!length(j)) return(NULL)
  dt <- arr$time[j + lag] - arr$time[j]

  obsy <- (arr$Yobs[j + lag, v] - arr$Yobs[j, v]) / dt
  obsx <- arr$Yobs[j, v]

  S <- dim(arr$Ygen)[1]
  gen <- arr$Ygen[, , which(arr$varnames == v)]
  if(is.null(dim(gen))) gen <- matrix(gen, nrow = S)
  # Divide by the intervals matched to the ACTUAL number of draws. The old code
  # built this divisor with ncol=nsamples, the requested count, so whenever the
  # fit already carried a different number the matrix recycled and the rates
  # came out scaled by the wrong intervals.
  mody <- (gen[, j + lag, drop = FALSE] - gen[, j, drop = FALSE]) /
    matrix(dt, nrow = S, ncol = length(j), byrow = TRUE)
  modx <- gen[, j, drop = FALSE]

  # Jitter, when asked for, goes on BOTH sides. The old code jittered the
  # observed rates only, which widened the data relative to the model it was
  # being compared against.
  if(jitter > 0){
    s <- sd(arr$Yobs[, v], na.rm = TRUE)
    if(is.finite(s) && s > 0){
      obsx <- obsx + rnorm(length(obsx), 0, jitter * s)
      modx <- modx + rnorm(length(modx), 0, jitter * s)
    }
  }

  mid <- (arr$time[j] + arr$time[j + lag]) / 2
  # A pair is in the group of its later row, in each dataset, as ctFitCheckCov
  # places a pair.
  list(obsx = obsx, obsy = obsy,
    modx = as.vector(modx), mody = as.vector(mody),
    midtime = mid, modmidtime = rep(mid, each = S),
    obsg = arr$obsGroup[j + lag],
    modg = as.vector(arr$genGroup[, j + lag, drop = FALSE]))
}


# The QuantileProbability panel for one variable: quantiles of its values in
# each group of rows, observed against the same quantiles of each generated
# dataset, on the observed rows. Where the groups split rows by their own
# values -- a term of `by` reads a manifest variable (`reads`), or the
# variable is a choice and response time, which is split by the boundary its
# value reached unless `by` already reads it -- each group sits at its share
# of the rows of its cell, the rows that agree with it on the terms that read
# no manifest variable. With accuracy coding and the condition as the cell,
# that is the quantile probability plot, with a panel for each combination of
# the cell's terms after the first (`arr$panels`). Otherwise the groups are
# placed on a discrete axis. A choice and response time shows the response
# time.
.ctPostPredQuantiles <- function(arr, v, wiener = FALSE, reads = NULL,
  interval = .95, probs = c(.1, .3, .5, .7, .9)){
  if(1 == 99) Group <- cell <- value <- share <- n <- q <- prob <- QLo <- NULL
  if(1 == 99) QMid <- QHi <- Share <- ShareLo <- ShareMid <- ShareHi <- NULL
  if(1 == 99) Observed <- x <- y <- label <- ly <- lvjust <- xmin <- xmax <- ymin <- ymax <- NULL
  if(1 == 99) Panel <- pan <- wide <- hj <- left <- right <- lrow <- XPos <- NULL

  S <- arr$ndraws
  N <- nrow(arr$Yobs)
  y <- arr$Yobs[, v]
  gen <- matrix(arr$Ygen[, , which(arr$varnames == v)], nrow = S)
  seen <- is.finite(y)
  if(!any(seen)) return(NULL)
  og <- arr$obsGroup
  mg <- arr$genGroup
  labels <- arr$labels
  panels <- arr$panels
  shortlabels <- arr$shortlabels
  split <- length(reads) > 0L
  if(wiener && !v %in% reads){
    side <- c('lower', 'upper')
    og <- (og - 1L) * 2L + (y > 0) + 1L
    mg <- (mg - 1L) * 2L + (gen > 0) + 1L
    labels <- if(identical(labels, 'All')) side else
      paste0(rep(labels, each = 2L), ', ', rep(side, length(labels)))
    if(!is.null(panels)){
      panels <- rep(panels, each = 2L)
      shortlabels <- paste0(rep(shortlabels, each = 2L), ', ',
        rep(side, length(shortlabels)))
    }
    split <- TRUE
  }
  facet <- split && !is.null(panels)
  if(wiener){
    y <- abs(y)
    gen <- abs(gen)
  }

  ok <- seen & !is.na(og)
  if(!any(ok)) return(NULL)
  od <- data.table(Group = og[ok], cell = arr$cell[ok], value = y[ok])
  gm <- matrix(seen, S, N, byrow = TRUE) & !is.na(mg)
  gd <- data.table(sample = rep(seq_len(S), N)[gm], Group = mg[gm],
    cell = rep(arr$cell, each = S)[gm], value = gen[gm])

  # Shares within each cell. A group a dataset has no row of has a share of 0
  # there, not none.
  oshare <- od[, .(n = .N), by = .(Group, cell)][, Share := n / sum(n), by = cell]
  gcell <- unique(rbind(od[, .(Group, cell)], gd[, .(Group, cell)]))
  gshare <- gd[, .(n = .N), by = .(sample, Group, cell)][
    , share := n / sum(n), by = .(sample, cell)]
  gshare <- gshare[CJ(sample = seq_len(S), Group = gcell$Group), on = .(sample, Group)]
  gshare[is.na(share), share := 0]
  qlo <- (1 - interval) / 2
  sband <- gshare[, .(ShareLo = quantile(share, qlo, names = FALSE),
    ShareMid = stats::median(share),
    ShareHi = quantile(share, 1 - qlo, names = FALSE)), by = Group]

  oq <- od[, .(prob = probs, Observed = quantile(value, probs, names = FALSE)),
    by = Group]
  gq <- gd[, .(prob = probs, q = quantile(value, probs, names = FALSE)),
    by = .(sample, Group)]
  qband <- gq[, .(QLo = quantile(q, qlo, names = FALSE), QMid = stats::median(q),
    QHi = quantile(q, 1 - qlo, names = FALSE)), by = .(Group, prob)]

  tab <- merge(oq, qband, by = c('Group', 'prob'), all = TRUE)
  tab <- merge(tab, oshare[, .(Group, n, Share)], by = 'Group', all.x = TRUE)
  tab <- merge(tab, sband, by = 'Group', all.x = TRUE)
  tab[is.na(n), n := 0L]
  tab[, variable := v]
  if(facet) tab[, Panel := factor(panels[Group], levels = unique(panels))]
  tab[, Group := factor(labels[Group], levels = labels)]
  setorder(tab, Group, prob)
  tab <- tab[, c('variable', 'Group', if(facet) 'Panel', 'prob', 'Observed', 'QLo',
    'QMid', 'QHi', 'n', 'Share', 'ShareLo', 'ShareMid', 'ShareHi'), with = FALSE]

  ylab <- if(wiener) paste0('Response time (', v, ')') else v
  cellterms <- arr$cellterms
  qnote <- paste0('Quantiles ', paste(sub('^0', '', probs), collapse = ', '),
    ' of each group of rows, n rows in brackets',
    if(split) paste0('.\nx: the group\'s share of ', if(length(cellterms))
      paste0('the rows with the same ', paste(cellterms, collapse = ' and ')) else
      'all rows'), '.')
  base <- theme_bw() + theme(legend.position = 'bottom',
    plot.subtitle = element_text(size = rel(.8), colour = 'grey30'))
  pc <- paste0(round(interval * 100, 1), '%')
  cols <- scale_colour_manual(name = '', values = .ctPostPredCols,
    breaks = c('Observed', 'Model'), labels = c('Observed',
      paste0('Model quantile, central ', pc)))
  # A panel's groups are labelled without the panel's terms, which its strip
  # names.
  glabels <- if(facet) shortlabels else labels
  glab <- tab[, .(label = paste0(glabels[as.integer(Group[1])], ' (', n[1], ')')),
    by = Group]

  if(split){
    # Each quantile's cross sits on its own bar, and a group's quantiles stand
    # side by side around its share, a small step apart, so that intervals of
    # neighbouring quantiles that overlap stay apart. The model's shares are
    # the shaded column behind the group. Lines join each quantile's model
    # median across the groups of a panel, in order of share, as a quantile
    # probability plot draws them.
    tab[, XPos := ifelse(is.na(Share), ShareMid, Share) +
      (match(prob, probs) - (length(probs) + 1) / 2) * .006]
    col <- tab[, .(xmin = ShareLo[1], xmax = ShareHi[1],
      x = if(is.na(Share[1])) ShareMid[1] else Share[1],
      ymin = min(c(QLo, Observed), na.rm = TRUE),
      ymax = max(c(QHi, Observed), na.rm = TRUE)),
      by = c('Group', if(facet) 'Panel')]
    col <- merge(col[is.finite(ymin) & is.finite(ymax)], glab, by = 'Group')
    # Labels go below the columns, in as many rows as keep them apart within
    # a panel, and run inward from a column near either edge. A label's width
    # in shares is a guess for a panel about six inches wide.
    col[, wide := nchar(label) * .009 + .01]
    col[, hj := ifelse(x - wide / 2 < 0, 0, ifelse(x + wide / 2 > 1, 1, .5))]
    col[, `:=`(left = x - wide * hj, right = x + wide * (1 - hj),
      pan = if(facet) as.character(Panel) else '')]
    setorder(col, left)
    pack <- function(left, right){
      ends <- numeric(0)
      r <- integer(length(left))
      for(i in seq_along(left)){
        k <- which(ends < left[i])[1]
        if(is.na(k)) k <- length(ends) + 1L
        ends[k] <- right[i]
        r[i] <- k
      }
      r
    }
    col[, lrow := pack(left, right), by = pan]
    col[, `:=`(ly = min(ymin), lvjust = 1.5 + 1.25 * (lrow - 1L))]
    ggplot(tab) +
      geom_rect(data = col, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
        fill = 'Model'), alpha = .12) +
      geom_line(aes(x = XPos, y = QMid, group = prob, colour = 'Model'),
        linewidth = .35, alpha = .6) +
      geom_linerange(aes(x = XPos, ymin = QLo, ymax = QHi, colour = 'Model'),
        linewidth = .7) +
      geom_point(aes(x = XPos, y = Observed, colour = 'Observed'), shape = 4,
        size = 1.6, stroke = .7) +
      geom_text(data = col, aes(x = x, y = ly, label = label, vjust = lvjust,
        hjust = hj), size = 2.6, colour = 'grey30') +
      (if(facet) facet_wrap(vars(Panel), ncol = 1)) +
      cols +
      scale_fill_manual(name = '', values = .ctPostPredCols['Model'],
        labels = paste0('Model share, central ', pc)) +
      coord_cartesian(xlim = c(0, 1)) +
      scale_y_continuous(expand = expansion(mult = c(.06 + .055 * max(col$lrow), .05))) +
      labs(x = 'Share of rows', y = ylab, title = v, subtitle = qnote) + base
  } else {
    dodge <- position_dodge(width = .5)
    ggplot(tab, aes(x = Group, group = prob)) +
      geom_linerange(aes(ymin = QLo, ymax = QHi, colour = 'Model'),
        position = dodge, linewidth = .7) +
      geom_point(aes(y = Observed, colour = 'Observed'), position = dodge,
        shape = 4, size = 1.6, stroke = .7) +
      cols +
      scale_x_discrete(labels = stats::setNames(glab$label, as.character(glab$Group))) +
      labs(x = if(identical(labels, 'All')) NULL else 'Group', y = ylab, title = v,
        subtitle = qnote) + base
  }
}


#' Posterior predictive checks for a ctsem fit
#'
#' Compares data generated from the fitted model against the data it was fitted to, as a
#' set of diagnostic plots. Works for both the stan and julia backends.
#' \code{ctPostPredict} and \code{ctStanPostPredict} are maintained as aliases.
#'
#' @param fit A fitted ctsem model.
#' @param panels Which panels to produce. \code{'all'} (the default), \code{'structure'},
#' \code{'calibration'}, or a character vector of panel names (see Details).
#' @param variables Character vector of variable names to restrict to, or NULL for all.
#' \code{'LogLik'} is a valid name here.
#' @param nsamples Integer or NA. Number of generated datasets to compare against. NA uses
#' the datasets the fit carries.
#' @param datarows Integer vector of data rows to use, or \code{'all'}.
#' @param diffsize Integer vector > 0. Lags, in observations, for the rate-of-change panels.
#' One pair of panels is produced per lag.
#' @param interval Numeric in (0,1). Width of the central predictive interval used by the
#' \code{PredictedVsObserved} and \code{IntervalCoverage} panels.
#' @param resolution Positive integer. Grid resolution of the shaded model regions in the
#' bivariate panels.
#' @param jitter Non-negative numeric. Jitter added to the values in the rate-of-change
#' panels, as a proportion of each variable's standard deviation, applied to observed and
#' generated alike. Useful when data are rounded or ordinal. 0, the default, adds none.
#' @param residuals Logical. Include standardised prior residuals as extra variables. Slow,
#' as it needs one Kalman filter pass per generated dataset.
#' @param timebins Positive integer. Number of equal-count bins of time for the
#' \code{MeanTrajectory} panel, which shows the mean within each bin.
#' @param lags Non-negative integer vector. Observation lags for the \code{LaggedCovariance}
#' panel, passed to \code{\link{ctFitCheckCov}}.
#' @param lagcor Logical. If TRUE (the default) the \code{LaggedCovariance} panel shows
#' correlations, which are usually easier to read; FALSE shows covariances.
#' @param notes Logical. If TRUE (the default), each panel carries a caption saying what it
#' shows and what a departure from its reference line means. Set FALSE for bare plots.
#' @param by Groups of rows to draw each panel for. Either a character vector of column
#' names, or a one-sided formula such as \code{~ condition + I(rt > 0)}. Each combination of the
#' values of the columns or formula terms is a group. Columns can be the id, time,
#' manifest variables and predictors of the fitted data, and the columns of \code{bydata}.
#' A term that reads a manifest variable is evaluated on each generated dataset as well as
#' on the observed data, so a generated row is in the group its own generated value puts
#' it in. Such a term can take at most 20 values. NULL, the default, draws each panel
#' once for all rows.
#' @param bydata Data frame with further columns for \code{by}, such as a condition the
#' model does not use. It must contain the id and time columns, and its rows are matched
#' to the fitted data by them. The fitted data's own columns are used where both have a
#' column, so the data the model was fitted to can be passed whole.
#' @param plot Logical. If TRUE, prints the panels and returns them invisibly. If FALSE (the
#' default) returns the list without printing.
#' @param wait Logical. If TRUE and \code{plot=TRUE}, waits for a keypress between panels.
#'
#' @details
#' Two families of panel are produced.
#'
#' \strong{structure} panels check whether the model reproduces the shape of
#' the data: \code{Density} (marginal distributions),
#' \code{QuantileProbability} (quantiles of each group's values),
#' \code{MeanTrajectory} (the mean over subjects against time), \code{ValueByTime} and
#' \code{ValueByOccasion} (the model's predictive intervals for each variable
#' at each time and occasion number, with the observed data as points and their
#' smoothed mean and central 95\% as lines),
#' \code{ChangeByValue} and \code{ChangeByTime} (rate of change against
#' current value and against time), and \code{LaggedCovariance} (the lagged
#' covariance or correlation structure). \code{ChangeByValue} is the phase
#' plane. A linear model implies a straight band with a constant slope there,
#' so curvature in the observed points relative to the model shading suggests
#' nonlinear dynamics.
#'
#' \code{QuantileProbability} shows the .1, .3, .5, .7 and .9 quantiles of each
#' variable's values in each group of rows, against the central interval of
#' the same quantiles over the generated datasets. Without \code{by} there is
#' one group. When \code{by} splits the rows by their values, the x axis is
#' each group's share of the rows that have the same values of the other
#' terms. If two or more terms do not read a manifest variable, the second and
#' later of these give one panel for each combination of their values, for
#' example one panel per instruction with \code{by = ~ difficulty + speed}.
#' For a choice and response time variable (\code{manifesttype = 5}) the
#' panel shows the response time, with the rows also split by the boundary
#' reached. With accuracy coding and \code{by} naming the condition, this is the
#' quantile probability plot of a drift diffusion model.
#'
#' With \code{by}, each panel is drawn for each group, in facets or as separate
#' plots whose names end in the group. A row's group can depend on its observed
#' value, and then each generated dataset is grouped by its own values. The
#' calibration panels then compare an observation with the generated values of
#' its row in the datasets where that row is in the same group. In the
#' rate of change panels a pair of observations is in the group of the later
#' one. \code{LaggedCovariance} applies only the terms that do not read a
#' manifest variable.
#'
#' \code{ValueByTime} shows where the model expects individual observations,
#' so its band is as wide as the data. \code{MeanTrajectory} shows where it
#' expects the mean of a bin of observations, which has a much narrower band,
#' so a bias in the average level is easier to see there.
#'
#' \code{LaggedCovariance} shows \code{\link{ctFitCheckCov}} as a panel, with
#' one plot per variable, faceted by the variable it is paired with, comparing
#' the empirical values to the central 95\% of the generated datasets at each
#' lag. It is the only panel that looks at dependence across time, and so the
#' one most likely to show a wrong drift or diffusion when the marginal
#' distributions match. Call \code{\link{ctFitCheckCov}} directly to split it
#' by a group or a predictor.
#'
#' \strong{calibration} panels check whether the predictive distribution has
#' the right width and location: \code{PredictedVsObserved},
#' \code{IntervalCoverage}, \code{PIT}, and the PIT split by
#' \code{CalibrationByInterval} and \code{CalibrationBySubject}. A problem that
#' depends on the time interval points to the dynamics, since the measurement
#' model does not depend on the interval.
#'
#' The row-wise log likelihood appears in most panels as an extra variable,
#' \code{LogLik}, whose distribution should match between model and data like
#' any other. It is left out of the rate-of-change panels. The observed log
#' likelihood is evaluated at the point estimate, so it has no parameter
#' uncertainty, while the generated one does.
#'
#' \code{SubjectLogLik} compares each subject's total log likelihood, as a
#' cumulative distribution across subjects, against the same curve from each
#' generated dataset. This shows subjects the model fits badly over many
#' occasions, which the row-wise panels can miss. The reference is the
#' generated datasets of the same size, so it is valid for any number of
#' subjects.
#'
#' The comparison is only as precise as the number of generated datasets
#' allows. With few draws the picture is coarse, and the PIT takes only
#' \code{nsamples + 1} distinct values.
#'
#' @return A named list of ggplot objects, invisibly if \code{plot=TRUE}.
#'
#' @seealso \code{\link{ctPostPredData}} for the underlying table,
#' \code{\link{ctFitCheckCov}} for the lagged covariance panel on its own, with splits by
#' group or predictor, and \code{\link{ctPhasePortrait}} for the model-implied phase plane
#' on its own.
#'
#' @export
#'
#' @examples
#' \donttest{
#' plots <- ctPostPredPlots(ctstantestfit)
#' print(plots$PIT)
#'
#' # Panels for rows with and without the time dependent predictor, and with Y1
#' # above and below 5 within each.
#' plots <- ctPostPredPlots(ctstantestfit, panels = c('Density', 'QuantileProbability'),
#'   by = ~ TD1 + I(Y1 > 5))
#' print(plots$QuantileProbability_Y1)
#' }
ctPostPredPlots <- function(fit, panels = 'all', variables = NULL,
  nsamples = NA, datarows = 'all', diffsize = 1, interval = .95,
  resolution = 100, jitter = 0, residuals = FALSE, timebins = 10,
  lags = 0:5, lagcor = TRUE, notes = TRUE, by = NULL, bydata = NULL,
  plot = FALSE, wait = FALSE){

  if(!inherits(fit, c('ctStanFit','ctJuliaFit'))) stop('Not a ctsem fit object', call.=FALSE)
  if(!is.numeric(interval) || length(interval) != 1 || interval <= 0 || interval >= 1)
    stop('interval must be a single number between 0 and 1', call. = FALSE)

  panels <- .ctPostPredResolvePanels(panels)

  if(1 == 99){
    value <- obsValue <- PIT <- med <- lo <- hi <- Outside <- DataType <- NULL
    Bin <- Rate <- RateLo <- RateHi <- Mid <- Expected <- Count <- NULL
    BandLo <- BandHi <- Rank <- SubjMean <- TimeInterval <- Time <- NULL
    mid <- obsF <- gensub <- obssub <- NULL
    variable <- row <- id <- nout <- Nobs <- se <- NULL
    MeanLo <- MeanMid <- MeanHi <- ObsLo <- ObsHi <- TimeMid <- NULL
    Observed <- m <- rowbin <- x <- Group <- obsGroup <- Panel <- NULL
  }

  # One set of generated datasets for every panel. Each part used to generate
  # its own where the fit carried none, so the panels compared different draws.
  fit <- .ctPostPredGenerated(fit, nsamples)
  groups <- if(!is.null(by)) .ctPostPredBy(fit, by, bydata, parent.frame())
  grouped <- !is.null(groups)
  dat <- .ctPostPredTable(fit, residuals, groups)
  if(!grouped) dat[, `:=`(Group = factor('All'), obsGroup = factor('All'))]
  if(!identical(datarows[1], 'all')) dat <- dat[row %in% as.integer(datarows)]
  ndraws <- length(unique(dat$sample))

  # Every facetted panel is split by group when there are groups.
  facet <- function(scales) if(grouped) facet_wrap(vars(variable, Group),
    scales = scales) else facet_wrap(vars(variable), scales = scales)

  # Manifest variables first, residuals next, LogLik last, so every facetted
  # panel orders its strips the same way and LogLik does not land in the middle.
  allvars <- unique(as.character(dat$variable))
  mans <- .ctFitModelObject(fit)$manifestNames
  lev <- c(intersect(mans, allvars),
    sort(setdiff(allvars, c(mans, 'LogLik'))),
    intersect('LogLik', allvars))
  if(!is.null(variables)){
    bad <- setdiff(variables, lev)
    if(length(bad)) stop('variables not present: ', paste(bad, collapse = ', '),
      '. Available: ', paste(lev, collapse = ', '), call. = FALSE)
    lev <- intersect(lev, variables)
    dat <- dat[as.character(variable) %in% lev]
  }
  dat[, variable := factor(as.character(variable), levels = lev)]
  hasll <- 'LogLik' %in% lev

  # Per-observation summaries. The PIT is a mid-rank fraction -- the old
  # `sum(obsValue > value)/.N` counted only strict exceedances, which is biased
  # downward whenever values tie (rounded, ordinal or binary data), and divided
  # by the group size including comparisons that were NA.
  # With groups that read the data, a row's predictive is its generated values
  # in the datasets where it fell in the group it fell in observed: the
  # predictive given the group, which the observed value is a draw from.
  qlo <- (1 - interval) / 2
  dat[, c('PIT','med','lo','hi') := {
    o <- obsValue[1L]
    keep <- is.finite(value)
    if(grouped && !is.na(obsGroup[1L])) keep <- keep & Group %in% obsGroup[1L]
    v <- value[keep]
    if(!length(v)) list(NA_real_, NA_real_, NA_real_, NA_real_) else
      list(if(is.finite(o)) (sum(v < o) + .5 * sum(v == o)) / length(v) else NA_real_,
        median(v), quantile(v, qlo, names = FALSE), quantile(v, 1 - qlo, names = FALSE))
  }, by = .(variable, row)]

  # One row per observation, which is the unit every calibration panel works
  # in, in its observed group.
  obs <- unique(dat[, .(variable, row, id, Time, TimeInterval, obsValue, PIT, med,
    lo, hi, Group = obsGroup)])[!is.na(Group)]
  obs[, Outside := is.finite(obsValue) & (obsValue > hi | obsValue < lo)]
  obs[, Rank := rank(med, ties.method = 'first'), by = .(variable, Group)]

  # Which variables have a predictive wide enough to make a shared axis
  # useless, and by how much -- see R/ctPlotView.R. Computed once over the
  # generated values against the observed ones, so every panel that draws a
  # value axis cuts it the same way and the panels stay comparable with each
  # other. NULL, and nothing below changes, for an ordinary fit.
  views <- .ctPlotViews(dat, 'value', 'obsValue')

  gglist <- list()
  llpanels <- c('Density','MeanTrajectory','PredictedVsObserved',
    'IntervalCoverage','PIT','CalibrationByInterval','CalibrationBySubject')
  cap <- function(g, key, extra = NULL) .ctPostPredCaption(g, key, notes,
    interval, ndraws, hasll = hasll && key %in% llpanels, extra = extra)

  # -- structure ----------------------------------------------------------

  if('Density' %in% panels){
    dd <- rbind(
      dat[!is.na(Group), .(value = value, variable, Group, DataType = 'Model')],
      obs[, .(value = obsValue, variable, Group, DataType = 'Observed')])
    # Filtered rather than clamped: a density has to be estimated on the values
    # it is drawn over, and clamping the tail onto the boundary would put a
    # spike there that the model does not have.
    dd <- .ctPlotViewFilter(dd, views, 'value')
    dd <- dd[is.finite(value)]
    # Proportions for a variable of separate values. A density's bandwidth falls
    # with the number of values, so the generated ones, many times the observed,
    # drew taller and narrower peaks at the same proportions.
    ctm <- .ctFitModelObject(fit)
    types <- rep_len(if(is.null(ctm$manifesttype)) 0L else ctm$manifesttype,
      length(mans))
    discrete <- mans[types %in% 1:3]
    props <- dd[as.character(variable) %in% discrete, .(m = as.numeric(.N)),
      by = .(variable, Group, DataType, value)]
    props[, m := m / sum(m), by = .(variable, Group, DataType)]
    curves <- dd[!as.character(variable) %in% discrete]
    g <- ggplot(dd, aes(x = value, colour = DataType, fill = DataType)) +
      (if(nrow(curves)) geom_density(data = curves, alpha = .25, linewidth = .8)) +
      (if(nrow(props)) geom_col(data = props, aes(y = m), alpha = .25,
        linewidth = .8, width = .9, position = 'identity')) +
      scale_colour_manual(name = '', values = .ctPostPredCols) +
      scale_fill_manual(name = '', values = .ctPostPredCols) +
      facet('free') +
      theme_bw() + labs(x = 'Value', y = 'Density') +
      theme(legend.position = 'bottom')
    gglist$Density <- cap(g, 'Density', .ctPlotViewNote(views))
  }

  if(any(c('QuantileProbability', 'ValueByTime', 'ValueByOccasion', 'ChangeByValue',
    'ChangeByTime') %in% panels)){
    arr <- .ctPostPredArrays(fit, datarows = datarows, groups = groups)
  }

  if('QuantileProbability' %in% panels){
    ctm <- .ctFitModelObject(fit)
    types <- rep_len(if(is.null(ctm$manifesttype)) 0L else ctm$manifesttype,
      length(mans))
    for(v in intersect(arr$varnames, lev)){
      g <- .ctPostPredQuantiles(arr, v, wiener = types[match(v, mans)] == 5,
        reads = if(grouped) groups$reads, interval = interval)
      if(!is.null(g)) gglist[[paste0('QuantileProbability_', v)]] <-
          cap(g, 'QuantileProbability')
    }
  }

  if('MeanTrajectory' %in% panels){
    # The mean over subjects against time, which is a different question from
    # ValueByTime's cloud of individual observations: the sampling distribution
    # of a bin mean is narrower than the data by about sqrt(n), so a bias in the
    # average level shows here while sitting inside the observation envelope
    # there. Both bands are drawn for exactly that reason -- the wide one is the
    # spread in the data, the narrow one is uncertainty about its mean, and
    # showing only one of them is what makes such a plot easy to misread.
    #
    # Binned time, not raw time. The panel this restores grouped by exact Time,
    # which is right for a balanced panel and wrong for anything else: with
    # continuous or unbalanced observation times most groups hold a single
    # observation, so the 'mean' is the raw data and the band has no width.
    # .ctPostPredBin is the equal-count binning the calibration panels already
    # use, so the time axis is cut the same way throughout.
    #
    # Both sides are restricted to rows that were actually observed, and to
    # rows every draw could evaluate. Generated values exist for every row
    # including the missing ones, so a model mean over more rows than the
    # observed mean is not a comparison; and a bin mean taken over a different
    # set of rows in each draw has a spread that is partly an artifact of which
    # rows dropped, which is the reason SubjectLogLik totals complete rows only.
    tj <- dat[is.finite(obsValue) & is.finite(Time)]
    tj <- tj[, if(all(is.finite(value))) .SD, by = .(variable, row)]
    if(nrow(tj)){
      tbins <- max(1L, as.integer(timebins))
      # Bin the observation schedule, not the draw-replicated table. dat holds
      # each row once per draw, and equal-count bins of a vector with every
      # value repeated ndraws times do not land in quite the same place as bins
      # of the values themselves -- so binning tj directly made the bin edges,
      # and with them the plotted x positions and bin counts, depend on how
      # many draws the fit happened to carry.
      rowbin <- unique(tj[, .(variable, row, Time)])
      rowbin[, Bin := .ctPostPredBin(Time, tbins), by = variable]
      tj <- merge(tj, rowbin[, .(variable, row, Bin)], by = c('variable','row'))

      # Reference for the observed bin mean: the bin mean of each generated
      # dataset. One value per draw, so the spread over draws is the model's
      # own predictive distribution for this statistic -- the same argument
      # SubjectLogLik makes for comparing against replicates.
      # With groups, the bins are the same for every group, and a dataset's bin
      # mean is over the rows in the group in that dataset.
      bmean <- tj[!is.na(Group), .(m = mean(value)), by = .(variable, Group, Bin, sample)][
        , .(MeanLo = quantile(m, qlo, names = FALSE),
            MeanMid = median(m),
            MeanHi = quantile(m, 1 - qlo, names = FALSE)), by = .(variable, Group, Bin)]

      # Spread of individual generated observations in the bin, pooled over
      # draws: the data variation, for scale.
      bobs <- tj[!is.na(Group), .(ObsLo = quantile(value, qlo, names = FALSE),
        ObsHi = quantile(value, 1 - qlo, names = FALSE)), by = .(variable, Group, Bin)]

      # One row per observation before averaging. dat holds each observed value
      # once per draw, so the repetition leaves the mean alone but would make n
      # a multiple of the real observation count -- and n is reported, in the
      # subtitle and to anyone reading the returned data.
      bemp <- unique(tj[!is.na(obsGroup), .(variable, row, Bin, Time, obsValue,
        Group = obsGroup)])[
        , .(Observed = mean(obsValue), TimeMid = mean(Time), n = .N),
        by = .(variable, Group, Bin)]

      tjs <- merge(merge(bemp, bmean, by = c('variable', 'Group', 'Bin')), bobs,
        by = c('variable', 'Group', 'Bin'))
      # Clamped rather than filtered: every bin keeps its point, and a band
      # running past the axis is drawn running past it. Dropping a bin would
      # take its observed mean with it, which is the one thing the panel is for.
      tjs <- .ctPlotViewClamp(tjs, views,
        c('MeanLo','MeanMid','MeanHi','ObsLo','ObsHi'))
      setorder(tjs, variable, Group, TimeMid)
      g <- ggplot(tjs, aes(x = TimeMid)) +
        geom_ribbon(aes(ymin = ObsLo, ymax = ObsHi,
          fill = 'Model, individual observations'), alpha = .5) +
        geom_ribbon(aes(ymin = MeanLo, ymax = MeanHi, fill = 'Model, mean'),
          alpha = .75) +
        geom_line(aes(y = MeanMid, colour = 'Model mean'), linewidth = .8) +
        geom_line(aes(y = Observed, colour = 'Observed mean'), linewidth = .8,
          linetype = 'dashed') +
        geom_point(aes(y = Observed, colour = 'Observed mean'), size = 1.6) +
        scale_fill_manual(name = '', values = c(
          'Model, individual observations' = '#C6DBEF',
          'Model, mean' = '#6BAED6')) +
        scale_colour_manual(name = '', values = c(
          'Model mean' = .ctPostPredCols[['Model']],
          'Observed mean' = .ctPostPredCols[['Observed']])) +
        facet('free_y') +
        theme_bw() +
        labs(x = 'Time (mean within bin)', y = 'Mean over subjects',
          subtitle = paste0(tbins, ' equal-count bins of time, ',
            min(bemp$n), '-', max(bemp$n), ' observations each')) +
        theme(legend.position = 'bottom',
          plot.subtitle = element_text(size = rel(.8), colour = 'grey30'))
      gglist$MeanTrajectory <- cap(g, 'MeanTrajectory', .ctPlotViewNote(views))
    }
  }

  if(any(c('ValueByTime','ValueByOccasion','ChangeByValue','ChangeByTime') %in% panels)){
    S <- dim(arr$Ygen)[1]
    occ <- stats::ave(seq_along(arr$subject), arr$subject, FUN = seq_along)
    dvars <- intersect(arr$varnames, lev)
    # One plot per variable and group, the group's name in the title and the
    # list name.
    gname <- function(gi) if(grouped) paste0('_', arr$labels[gi]) else ''
    gtitle <- function(t, gi) if(grouped) paste0(t, ', ', arr$labels[gi]) else t
    genlab <- as.vector(arr$genGroup)

    for(v in dvars){
      gen <- arr$Ygen[, , which(arr$varnames == v)]
      if(is.null(dim(gen))) gen <- matrix(gen, nrow = S)

      # The model's values on the observed rows only, as MeanTrajectory takes
      # them: generated values exist for every row, the missing ones too.
      seen <- rep(is.finite(arr$Yobs[, v]), each = S)
      for(gi in seq_along(arr$labels)){
        og <- arr$obsGroup %in% gi
        mg <- seen & genlab %in% gi
        if('ValueByTime' %in% panels){
          g <- .ctPostPredBand(arr$time[og], arr$Yobs[og, v],
            rep(arr$time, each = S)[mg], as.vector(gen)[mg],
            xlab = 'Time', ylab = v, title = gtitle(v, gi), resolution = resolution)
          if(!is.null(g)) gglist[[paste0('ValueByTime_', v, gname(gi))]] <-
              cap(g, 'ValueByTime')
        }
        if('ValueByOccasion' %in% panels){
          g <- .ctPostPredBand(occ[og], arr$Yobs[og, v],
            rep(occ, each = S)[mg], as.vector(gen)[mg],
            xlab = 'Occasion within subject', ylab = v, title = gtitle(v, gi),
            resolution = resolution)
          if(!is.null(g)) gglist[[paste0('ValueByOccasion_', v, gname(gi))]] <-
              cap(g, 'ValueByOccasion')
        }
      }

      for(k in diffsize){
        if(!any(c('ChangeByValue','ChangeByTime') %in% panels)) break
        d <- .ctPostPredDiff(arr, v, k, jitter = jitter)
        if(is.null(d)) next
        sfx <- if(length(diffsize) > 1) paste0('_lag', k) else ''
        for(gi in seq_along(arr$labels)){
          oi <- d$obsg %in% gi
          mi <- d$modg %in% gi
          if('ChangeByValue' %in% panels){
            g <- .ctPostPredDensity2d(d$obsx[oi], d$obsy[oi], d$modx[mi], d$mody[mi],
              xlab = v, ylab = paste0('d(', v, ')/dt'),
              title = gtitle(paste0(v, ', lag ', k), gi), resolution = resolution)
            if(!is.null(g)) gglist[[paste0('ChangeByValue_', v, sfx, gname(gi))]] <-
                cap(g, 'ChangeByValue')
          }
          if('ChangeByTime' %in% panels){
            g <- .ctPostPredDensity2d(d$midtime[oi], d$obsy[oi], d$modmidtime[mi],
              d$mody[mi], xlab = 'Time (interval midpoint)',
              ylab = paste0('d(', v, ')/dt'),
              title = gtitle(paste0(v, ', lag ', k), gi), resolution = resolution,
              trimx = c(0, 1))
            if(!is.null(g)) gglist[[paste0('ChangeByTime_', v, sfx, gname(gi))]] <-
                cap(g, 'ChangeByTime')
          }
        }
      }
    }
  }

  if('LaggedCovariance' %in% panels){
    # ctFitCheckCov() computes this, and ctFitCovCheckPlot() draws it -- one
    # ggplot per row variable, which is the same shape as the per-variable
    # panels above, so they go into gglist under the same suffixed naming.
    # Only manifest variables: the lagged covariance is defined against the
    # observed data, and LogLik and the residual pseudo-variables are neither.
    # Groups go to ctFitCheckCov()'s split, which takes the observed data's
    # split for every generated dataset, so only the terms that read no
    # manifest variable (the cells) are applied.
    lagvars <- intersect(mans, lev)
    if(length(lagvars)){
      split <- grouped && length(unique(stats::na.omit(groups$cell))) > 1L
      splitdata <- NULL
      if(split){
        ctm <- .ctFitModelObject(fit)
        long <- .ctFitLongData(fit)
        splitdata <- data.frame(long[[ctm$subjectIDname]], long[[ctm$timeName]],
          groups$cell)
        names(splitdata) <- c(ctm$subjectIDname, ctm$timeName, '.ctgroup')
      }
      cc <- ctFitCheckCov(fit, cor = lagcor, plot = FALSE, lags = lags,
        variables = lagvars, splitby = if(split) '.ctgroup',
        splitdata = splitdata, split = if(split) 'factor')
      ccg <- ctFitCovCheckPlot(cc, maxlag = max(lags), vars = lagvars,
        cor = lagcor)
      for(nm in names(ccg)){
        g <- ccg[[nm]]
        if(split) g <- g + guides(colour = guide_legend(title = 'Group', order = 1))
        gglist[[paste0('LaggedCovariance_', nm)]] <- cap(g, 'LaggedCovariance',
          if(grouped && groups$outcome) .ctPostPredByCovNote)
      }
    }
  }

  # -- calibration --------------------------------------------------------

  if('PredictedVsObserved' %in% panels){
    pv <- obs[is.finite(med)]
    pv[, DataType := ifelse(Outside, 'Observed, outside interval', 'Observed')]
    # Clamped, for the same reason as the trajectory bands. `Outside` was
    # decided against the true interval before this, so an observation keeps
    # its colour even where the interval it was judged against runs off the
    # axis: cutting the view changes what is visible, never what was tested.
    pv <- .ctPlotViewClamp(pv, views, c('lo','med','hi'))
    g <- ggplot(pv, aes(x = Rank)) +
      geom_ribbon(aes(ymin = lo, ymax = hi, fill = 'Model interval'), alpha = .3) +
      geom_line(aes(y = med, colour = 'Model median'), linewidth = .7) +
      geom_point(aes(y = obsValue, colour = DataType), size = .8, alpha = .65) +
      scale_fill_manual(name = '', values = c('Model interval' = .ctPostPredCols[['Model']])) +
      scale_colour_manual(name = '', values = c(
        'Model median' = .ctPostPredCols[['Model']],
        'Observed' = .ctPostPredCols[['Observed']],
        'Observed, outside interval' = '#D95F02')) +
      facet('free') +
      theme_bw() +
      labs(x = 'Observations, ordered by predicted median', y = 'Value') +
      theme(legend.position = 'bottom')
    gglist$PredictedVsObserved <- cap(g, 'PredictedVsObserved',
      .ctPlotViewNote(views))
  }

  if('IntervalCoverage' %in% panels){
    cv <- obs[is.finite(obsValue) & is.finite(med)]
    if(nrow(cv)){
      cv[, Bin := .ctPostPredBin(med, 10), by = .(variable, Group)]
      cs <- cv[, .(Mid = mean(med), n = .N, nout = sum(Outside)),
        by = .(variable, Group, Bin)]
      ci <- .ctPostPredBinomCI(cs$nout, cs$n)
      cs[, Rate := nout / n][, RateLo := ci[[1]]][, RateHi := ci[[2]]]
      g <- ggplot(cs, aes(x = Mid)) +
        geom_hline(aes(yintercept = 1 - interval, linetype = 'Nominal rate'), colour = 'grey20') +
        geom_linerange(aes(ymin = RateLo, ymax = RateHi), colour = .ctPostPredCols[['Model']]) +
        geom_point(aes(y = Rate), colour = .ctPostPredCols[['Model']], size = 1.8) +
        scale_linetype_manual(name = '', values = c('Nominal rate' = 'dashed')) +
        facet('free_x') +
        coord_cartesian(ylim = c(0, 1)) +
        theme_bw() +
        labs(x = 'Predicted median (bin mean)',
          y = paste0('Proportion outside the ', round(interval * 100, 1), '% interval')) +
        theme(legend.position = 'bottom')
      gglist$IntervalCoverage <- cap(g, 'IntervalCoverage')
    }
  }

  if('PIT' %in% panels){
    # The PIT is discrete on ndraws+1 values, so bin it on exactly that grid. A
    # kernel density with adjust=.25, which is what this panel used to be, turns
    # that discreteness into a comb of spurious peaks.
    nb <- max(2L, min(as.integer(ndraws) + 1L, 40L))
    p <- obs[is.finite(PIT)]
    if(nrow(p)){
      p[, Bin := pmin(floor(PIT * nb) + 1L, nb)]
      ps <- p[, .(Count = .N), by = .(variable, Group, Bin)]
      ps <- ps[unique(p[, .(variable, Group)])[, .(Bin = seq_len(nb)),
        by = .(variable, Group)], on = .(variable, Group, Bin)]
      ps[is.na(Count), Count := 0L]
      ps <- merge(ps, p[, .(Nobs = .N), by = .(variable, Group)],
        by = c('variable', 'Group'))
      ps[, Expected := Nobs / nb]
      ps[, BandLo := qbinom(.025, Nobs, 1 / nb)]
      ps[, BandHi := qbinom(.975, Nobs, 1 / nb)]
      ps[, Mid := (Bin - .5) / nb]
      # The band as two lines over the bars, not as a filled ribbon under them.
      # Under them it is hidden by every bar tall enough to matter; over them as
      # a fill it tints the bars inside the band, which reads as highlighting
      # exactly the ones that are fine. Lines leave the bars alone and still
      # show at a glance which ones break out.
      g <- ggplot(ps, aes(x = Mid)) +
        geom_col(aes(y = Count), fill = .ctPostPredCols[['Model']], width = 1 / nb) +
        geom_line(aes(y = BandLo), colour = 'grey25', linewidth = .4) +
        geom_line(aes(y = BandHi), colour = 'grey25', linewidth = .4) +
        geom_line(aes(y = Expected), colour = 'grey10', linetype = 'dashed') +
        facet('free_y') +
        theme_bw() +
        labs(x = 'PIT: fraction of generated values below the observed one',
          y = 'Observations') +
        theme(legend.position = 'none')
      gglist$PIT <- cap(g, 'PIT')
    }
  }

  if('CalibrationByInterval' %in% panels){
    di <- obs[is.finite(PIT) & is.finite(TimeInterval) & TimeInterval > 0]
    if(nrow(di)){
      di[, Bin := .ctPostPredBin(TimeInterval, 10), by = .(variable, Group)]
      ds <- di[, .(Mid = mean(TimeInterval), SubjMean = mean(PIT),
        se = sd(PIT) / sqrt(.N)), by = .(variable, Group, Bin)]
      ds[!is.finite(se), se := 0]
      g <- ggplot(ds, aes(x = Mid)) +
        geom_hline(aes(yintercept = .5, linetype = 'Correct (0.5)'), colour = 'grey20') +
        geom_linerange(aes(ymin = SubjMean - 1.96 * se, ymax = SubjMean + 1.96 * se),
          colour = .ctPostPredCols[['Model']]) +
        geom_point(aes(y = SubjMean), colour = .ctPostPredCols[['Model']], size = 1.8) +
        scale_linetype_manual(name = '', values = c('Correct (0.5)' = 'dashed')) +
        facet('free_x') +
        coord_cartesian(ylim = c(0, 1)) +
        theme_bw() +
        labs(x = 'Time interval since previous observation (bin mean)', y = 'Mean PIT') +
        theme(legend.position = 'bottom')
      gglist$CalibrationByInterval <- cap(g, 'CalibrationByInterval')
    }
  }

  if('CalibrationBySubject' %in% panels){
    sb <- obs[is.finite(PIT), .(SubjMean = mean(PIT), n = .N),
      by = .(variable, Group, id)]
    if(nrow(sb)){
      sb[, Rank := rank(SubjMean, ties.method = 'first'), by = .(variable, Group)]
      # Under independence the mean of n uniforms has sd sqrt(1/(12n)). Within a
      # subject the PITs are not independent -- a random effect or a persistent
      # state makes them agree -- so this band is narrower than the truth. Drawn
      # as a guide and labelled as one in the caption.
      sb[, BandLo := .5 - 1.96 * sqrt(1 / (12 * n))]
      sb[, BandHi := .5 + 1.96 * sqrt(1 / (12 * n))]
      g <- ggplot(sb, aes(x = Rank)) +
        geom_ribbon(aes(ymin = BandLo, ymax = BandHi), fill = 'grey70', alpha = .45) +
        geom_hline(aes(yintercept = .5, linetype = 'Correct (0.5)'), colour = 'grey20') +
        geom_point(aes(y = SubjMean), colour = .ctPostPredCols[['Model']], size = 1.4) +
        scale_linetype_manual(name = '', values = c('Correct (0.5)' = 'dashed')) +
        facet('free_x') +
        coord_cartesian(ylim = c(0, 1)) +
        theme_bw() +
        labs(x = 'Subjects, ordered by mean PIT', y = 'Mean PIT') +
        theme(legend.position = 'bottom')
      gglist$CalibrationBySubject <- cap(g, 'CalibrationBySubject')
    }
  }

  if('SubjectLogLik' %in% panels && hasll){
    # Each subject's total log likelihood, summed over that subject's rows. The
    # row-wise version is in every other panel; this one aggregates within a
    # subject first, so a subject the model fits badly across many occasions
    # shows up as one point in the tail rather than being spread thin.
    #
    # Compared as ECDFs against a band of replicate datasets rather than as
    # densities. Each generated draw supplies one total per subject, so its ECDF
    # is a replicate of the observed ECDF at the same number of subjects -- the
    # band is then the right reference at any n, where a kernel density over a
    # few dozen subjects is not.
    ll <- dat[as.character(variable) == 'LogLik' & is.finite(obsValue) & is.finite(value)]
    # Both sides must total the same rows, or the totals are not comparable.
    ll <- ll[, if(all(is.finite(value)) && is.finite(obsValue[1L])) .SD, by = .(row)]
    # With groups, a subject's total over its rows in the group, in each
    # dataset its rows in that dataset's group.
    gensub <- ll[!is.na(Group), .(ll = sum(value)), by = .(Group, sample, id)]
    obssub <- unique(ll[!is.na(obsGroup), .(row, id, obsValue, Group = obsGroup)])[
      , .(ll = sum(obsValue)), by = .(Group, id)]
    lband <- function(gs, os){
      grid <- seq(min(c(gs$ll, os$ll)), max(c(gs$ll, os$ll)), length.out = 200)
      ecdfs <- vapply(split(gs$ll, gs$sample),
        function(v) vapply(grid, function(g0) mean(v <= g0), numeric(1)),
        numeric(length(grid)))
      if(is.null(dim(ecdfs))) ecdfs <- matrix(ecdfs, nrow = length(grid))
      data.table(
        x = grid,
        lo = apply(ecdfs, 1, quantile, qlo, na.rm = TRUE),
        mid = apply(ecdfs, 1, median, na.rm = TRUE),
        hi = apply(ecdfs, 1, quantile, 1 - qlo, na.rm = TRUE),
        obsF = vapply(grid, function(g0) mean(os$ll <= g0), numeric(1)))
    }
    gl <- intersect(levels(droplevels(obssub$Group)), levels(droplevels(gensub$Group)))
    gl <- gl[vapply(gl, function(g0) sum(obssub$Group == g0) > 2, logical(1))]
    if(length(gl)){
      band <- rbindlist(lapply(gl, function(g0){
        b <- lband(gensub[Group == g0], obssub[Group == g0])
        b[, Group := factor(g0, levels = levels(obssub$Group))]
        b[, Panel := paste0(g0, ': outside the band over ',
          round(100 * mean(obsF < lo | obsF > hi), 1), '% of the range')]
      }))
      obssub <- merge(obssub[Group %in% gl], unique(band[, .(Group, Panel)]),
        by = 'Group')
      outside <- round(100 * mean(band$obsF < band$lo | band$obsF > band$hi), 1)
      g <- ggplot(band, aes(x = x)) +
        geom_ribbon(aes(ymin = lo, ymax = hi, fill = 'Model replicates'), alpha = .3) +
        geom_line(aes(y = mid, colour = 'Model median'), linewidth = .7) +
        geom_line(aes(y = obsF, colour = 'Observed'), linewidth = .9) +
        geom_rug(data = obssub, aes(x = ll), inherit.aes = FALSE,
          colour = .ctPostPredCols[['Observed']], alpha = .6) +
        scale_fill_manual(name = '', values = c('Model replicates' = .ctPostPredCols[['Model']])) +
        scale_colour_manual(name = '', values = c(
          'Model median' = .ctPostPredCols[['Model']],
          'Observed' = .ctPostPredCols[['Observed']])) +
        coord_cartesian(ylim = c(0, 1)) +
        theme_bw() +
        labs(x = 'Total log likelihood per subject', y = 'Cumulative proportion of subjects',
          subtitle = if(grouped) paste0(ndraws, ' replicate datasets.') else
            paste0(nrow(obssub), ' subjects, ', ndraws,
            ' replicate datasets. Observed curve outside the band over ',
            outside, '% of the range.')) +
        theme(legend.position = 'bottom',
          plot.subtitle = element_text(size = rel(.8), colour = 'grey30'))
      if(grouped) g <- g + facet_wrap(vars(Panel), scales = 'free_x')
      gglist$SubjectLogLik <- cap(g, 'SubjectLogLik')
    }
  }

  if(plot){
    first <- TRUE
    for(nm in names(gglist)){
      if(wait && !first) readline('Press [return] for next plot.')
      first <- FALSE
      suppressWarnings(print(gglist[[nm]]))
    }
    return(invisible(gglist))
  }
  gglist
}

.ctPostPredResolvePanels <- function(panels){
  known <- unlist(.ctPostPredGroups, use.names = FALSE)
  if(identical(panels, 'all')) return(known)
  out <- unlist(lapply(panels, function(p)
    if(p %in% names(.ctPostPredGroups)) .ctPostPredGroups[[p]] else p), use.names = FALSE)
  bad <- setdiff(out, known)
  if(length(bad)) stop('unknown panels: ', paste(bad, collapse = ', '),
    '. Use "all", "structure", "calibration", or any of: ',
    paste(known, collapse = ', '), call. = FALSE)
  out
}

# Equal-count bins, falling back to a single bin when there are not enough
# distinct values to cut.
.ctPostPredBin <- function(x, nbins){
  br <- unique(quantile(x, seq(0, 1, length.out = nbins + 1), na.rm = TRUE))
  if(length(br) < 3) return(rep(1L, length(x)))
  as.integer(cut(x, breaks = br, include.lowest = TRUE))
}

# Wilson interval -- behaves at 0 and 1, where the normal approximation behind
# the geom_smooth ribbon this replaces ran outside [0,1].
.ctPostPredBinomCI <- function(k, n, level = .95){
  z <- qnorm(1 - (1 - level) / 2)
  p <- k / n
  d <- 1 + z^2 / n
  c1 <- (p + z^2 / (2 * n)) / d
  c2 <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  list(pmax(0, c1 - c2), pmin(1, c1 + c2))
}


#' Posterior predictive checks for a ctsem fit
#'
#' \code{ctPostPredict} and \code{ctStanPostPredict} are aliases for
#' \code{\link{ctPostPredPlots}}, except that they print the panels by default.
#'
#' @param fit A fitted ctsem model.
#' @param ... Passed to \code{\link{ctPostPredPlots}}. Arguments given without
#'   names are read in the order of version 3's \code{ctPostPredict}:
#'   \code{diffsize}, \code{jitter}, \code{wait}, \code{probs},
#'   \code{datarows}, \code{nsamples}, \code{resolution}, \code{plot}.
#' @return A named list of ggplot objects, invisibly.
#' @aliases ctStanPostPredict
#' @export
#' @examples
#' \donttest{
#' ctPostPredict(ctstantestfit, wait = FALSE)
#' }
ctPostPredict <- function(fit, ...){
  args <- list(...)
  # Version 3's positions, so ctPostPredict(fit, 2) is still diffsize = 2 and
  # does not reach ctPostPredPlots() as panels = 2.
  old <- c('diffsize', 'jitter', 'wait', 'probs', 'datarows', 'nsamples',
    'resolution', 'plot')
  argnames <- if(is.null(names(args))) rep('', length(args)) else names(args)
  unnamed <- which(!nzchar(argnames))
  if(length(unnamed)){
    free <- setdiff(old, argnames)
    if(length(unnamed) > length(free)) stop('ctPostPredict(): too many ',
      'arguments without names. Name them; see ?ctPostPredPlots.', call. = FALSE)
    argnames[unnamed] <- free[seq_along(unnamed)]
    names(args) <- argnames
  }
  # Arguments the old ctPostPredict() took that the merged function cannot mean
  # the same thing by. Named rather than silently ignored -- an argument accepted
  # on one path and dropped on another is the trap this file has already had once.
  if('probs' %in% names(args)){
    warning('ctPostPredict(): `probs` is ignored. It never affected a plot -- it fed a ',
      'quantile array whose only use was to supply variable names. Use `interval` to set ',
      'the width of the predictive interval instead.', call. = FALSE)
    args$probs <- NULL
  }
  unknown <- setdiff(names(args), names(formals(ctPostPredPlots)))
  if(length(unknown)) stop('unused arguments: ', paste(unknown, collapse = ', '),
    '. See ?ctPostPredPlots for what this function now accepts.', call. = FALSE)
  if(is.null(args$plot)) args$plot <- TRUE
  do.call(ctPostPredPlots, c(list(fit = fit), args))
}

#' @export
ctStanPostPredict <- ctPostPredict
