# Medians and intervals of quantities computed from a fit's parameters --------
#
# Every report of such a quantity (a matrix cell, a threshold, a regression
# over an interval, a share of variance) is made in two steps. The quantity is
# computed at the raw parameter vectors `.ctReportPoints()` gives, and
# `.ctReportSummary()` summarises the values. The two rules every report
# shares are in the second step: which median is known without the draws'
# noise (`.ctExactMedians()`), and which quantities have no interval
# (`.ctBackendNoWidthValues()`). summary(), ctSummaryMatrices(),
# ctCalcPerDraw() and with it ctNetwork() and ctPower(), ctDiscretePars(),
# ctTIpredEffects(), ctStateDependencePlot() and ctVarianceDecomposition() use
# it. When each took its own quantiles, summary() gave no interval for a DRIFT
# cell the data do not identify and the others printed one.

# The raw parameter vectors a reported quantity is computed at, one a row:
#
#   draws      the fit's draws, or `samples`, some of them
#   estimate   the estimate, where the fit has one (`.ctFitEstimateRaw()`)
#   displaced  for a fit with directions left out of its covariance, the
#              estimate displaced by `step` raw units up along each coordinate
#              in turn and then down: what a gradient is taken from
#
# `centred` is the draws where they are symmetric about the estimate,
# `directions` an orthonormal basis of the directions left out, and
# `unidentified` the raw coordinates in them. A sampled fit's spread is its
# chains' and owes nothing to a covariance, so it has neither; there the same
# geometry shows as R-hat.
#
# A quantity is then a list with the same parts, `draws`, `estimate` and
# `displaced`, each an array with the vectors on its first axis:
# `lapply(points$raw, f)` for an `f` that computes it.
.ctReportPoints <- function(fit, samples = NULL, step = 1e-3) {
  julia <- .ctFitIsJulia(fit)
  if (is.null(samples)) samples <- if (julia) .ctBackendRawSamples(fit) else
    .ctFitRawPosterior(fit)
  estimate <- .ctFitEstimateRaw(fit)
  check <- if (julia && is.null(fit$sample)) fit$uncertainty$intervalcheck
  directions <- check$directions
  displaced <- NULL
  if (length(directions) && NROW(directions) == length(estimate)) {
    p <- length(estimate)
    displaced <- matrix(estimate, 2L * p, p, byrow = TRUE) +
      step * rbind(diag(p), -diag(p))
  }
  list(raw = Filter(length, list(draws = samples, estimate = estimate,
      displaced = displaced)),
    centred = .ctFitCentredDraws(fit, samples), directions = directions,
    unidentified = as.character(check$unidentified))
}

# For each element of a quantity computed at `points`: `known`, its median
# where that is the estimate's value and NA elsewhere, and `nowidth`, whether
# it has no interval. `coordinates` names the raw coordinate each element is,
# for a table whose rows are parameters: one the covariance has no width for
# has no interval, also where its transform is too flat there to show it.
.ctReportMarks <- function(values, points, coordinates = NULL) {
  flat <- function(x) if (!is.null(x)) matrix(x, nrow = NROW(x))
  draws <- flat(values$draws)
  estimate <- flat(values$estimate)
  known <- rep(NA_real_, ncol(draws))
  if (!is.null(points$centred) && !is.null(estimate))
    known <- .ctExactMedians(draws, points$centred, estimate[1L, ])
  nowidth <- rep_len(.ctBackendNoWidthValues(flat(values$displaced),
    points$directions), ncol(draws))
  if (length(coordinates)) nowidth <- nowidth | coordinates %in% points$unidentified
  list(known = known, nowidth = nowidth)
}

# The mean, sd and quantiles of each element of a quantity computed at
# `points`, one row an element, in column-major order for an array. An element
# with no interval keeps its mean and median, and its sd and other quantiles
# are NA. `marks` is for values whose marks were made before
# (`ctCalcPerDraw()`).
.ctReportSummary <- function(values, points = NULL, probs = c(.025, .5, .975),
  coordinates = NULL, marks = NULL) {
  if (is.null(marks)) marks <- .ctReportMarks(values, points, coordinates)
  labels <- if (length(dim(values$draws)) == 2L) colnames(values$draws)
  draws <- matrix(values$draws, nrow = NROW(values$draws))
  quantiles <- matrix(apply(draws, 2L, stats::quantile, probs = probs,
    na.rm = TRUE, names = FALSE), ncol(draws), length(probs), byrow = TRUE)
  middle <- abs(probs - .5) < 1e-12
  exact <- which(!is.na(marks$known))
  quantiles[exact, middle] <- marks$known[exact]
  spread <- as.numeric(apply(draws, 2L, stats::sd, na.rm = TRUE))
  nowidth <- which(marks$nowidth)
  quantiles[nowidth, !middle] <- NA_real_
  spread[nowidth] <- NA_real_
  colnames(quantiles) <- paste0(100 * probs, "%")
  data.frame(mean = colMeans(draws, na.rm = TRUE), sd = spread, quantiles,
    check.names = FALSE, row.names = labels)
}

# Which of a set of reported quantities have no interval. A parameter the data
# do not identify lies along a direction `ctOptimCovFromHessian()` leaves out
# of the covariance, so the draws hold it near the estimate and their quantiles
# are a tight interval around an arbitrary value. The same holds for whatever
# moves along such a direction. `values` holds the quantities at the estimate
# displaced along each raw coordinate in turn (`.ctReportPoints()`), 2p x m.
# A quantity's share of the directions left out (`directions`, p x k) is the
# squared length of its gradient there over its whole squared length, against
# `.ctNullMassBar()`, the bar a coordinate's own share is read at. For one
# coordinate's own transform the two shares are the same, so a DRIFT cell and
# the parameter it holds get one answer. A quantity that reads several
# coordinates and does not change along those directions, such as the variance
# a loading and a process sd make together, has a width and keeps it.
#
# A change below 1e-12 of the largest value is rounding: a covariance's zero
# cells have one. `values` NULL (no such table) is no quantity.
.ctBackendNoWidthValues <- function(values, directions, bar = .ctNullMassBar()) {
  if (is.null(values) || is.null(directions)) return(FALSE)
  p <- nrow(directions)
  up <- values[seq_len(p), , drop = FALSE]
  down <- values[p + seq_len(p), , drop = FALSE]
  change <- up - down
  size <- abs(values[is.finite(values)])
  change[is.finite(change) & abs(change) <= 1e-12 * max(size, 0)] <- 0
  whole <- colSums(change^2)
  held <- colSums(crossprod(directions, change)^2)
  (whole > 0 & held >= bar * whole) %in% TRUE
}

# The sentence beside a report with such a quantity, NULL without one: `x`
# says whether there is one, or is a table with the mean and sd columns
# `.ctReportSummary()` made.
.ctNoWidthNote <- function(x, what = "sd and interval are NA") {
  if (is.data.frame(x)) {
    point <- x[[intersect(c("mean", "Mean"), names(x))[1L]]]
    x <- !is.null(x[["sd"]]) && any(is.na(x[["sd"]]) & is.finite(point))
  }
  if (isTRUE(x)) paste(what, "where a value depends on parameters the data do",
    "not identify.")
}

# Where a median is known without the draws' noise. An optimised fit's draws
# from the normal at its estimate are symmetric about it in every raw
# coordinate, so a quantity that is a monotone function of one coordinate --
# a single parameter on its own scale, its exponential, its square where the
# parameter keeps one sign -- has its median exactly at the estimate's value.
# `values` are draws x quantities (rows the draws of `raw`), `at` the
# quantities at the estimate; returned is `at` where so and NA elsewhere.
# Monotone is read off the draws: ordered by the coordinate, the quantity never
# turns. One that also moves with any other coordinate turns somewhere among a
# few hundred draws. With `raw` NULL, all NA.
.ctExactMedians <- function(values, raw, at) {
  values <- as.matrix(values)
  out <- rep(NA_real_, ncol(values))
  if (is.null(raw) || nrow(values) != nrow(raw) || length(at) != ncol(values) ||
      nrow(values) < 3L) return(out)
  n <- nrow(raw)
  sub <- seq_len(min(n, 500L))
  ranked <- apply(raw[sub, , drop = FALSE], 2L, rank)
  moving <- which(apply(ranked, 2L, function(r) length(unique(r)) > 1L))
  if (!length(moving)) return(out)
  orders <- list()
  for (k in seq_len(ncol(values))) {
    v <- values[, k]
    if (!is.finite(at[k]) || !all(is.finite(v)) || length(unique(v[sub])) < 2L) next
    rho <- suppressWarnings(abs(stats::cor(rank(v[sub]), ranked[, moving, drop = FALSE])))
    if (!isTRUE(max(rho, na.rm = TRUE) > 0.999)) next
    best <- as.character(moving[which.max(rho)])
    if (is.null(orders[[best]])) orders[[best]] <- order(raw[, as.integer(best)])
    step <- diff(v[orders[[best]]])
    if (all(step >= 0) || all(step <= 0)) out[k] <- at[k]
  }
  out
}

# The fit's raw draws where every coordinate is symmetric about its estimate:
# an optimised julia fit whose draws are the normal there (`draws = 'normal'`:
# uncertainty 'hessian', 'opg' or 'sandwich'). NULL for a sampled fit, for
# draws reweighted or resampled ('checked', 'is', 'bootstrap'), and on stan.
.ctFitCentredDraws <- function(fit, samples) {
  if (!.ctFitIsJulia(fit) || !is.null(fit$sample)) return(NULL)
  if (!identical(fit$uncertainty$settings$draws, "normal")) return(NULL)
  raw <- .ctFitEstimateRaw(fit)
  if (is.null(raw) || !is.matrix(samples) || nrow(samples) < 3L ||
      ncol(samples) != ncol(raw)) return(NULL)
  samples
}

# The model's matrices ---------------------------------------------------------

# The matrices ctSummaryMatrices() reports and ctCalcPerDraw() hands a
# function, at each part of `points$raw`: a list of arrays a part, the
# vectors on each array's first axis. `...` goes to `.ctBackendPopArrays()`
# (`state`, resolved). A stan fit's are its saved draws and its estimate.
.ctReportArrays <- function(fit, points, timeinterval = 1, ...) {
  model <- .ctFitModelObject(fit)
  build <- function(e, population) c(.ctSummaryArrays(e,
    continuoustime = model$continuoustime, latentNames = model$latentNames,
    manifestNames = model$manifestNames, TDpredNames = model$TDpredNames,
    timeinterval = timeinterval,
    binaryNames = model$manifestNames[model$manifesttype %in% 1],
    jacobians = TRUE), .ctPopulationArrays(population))
  if (.ctFitIsJulia(fit)) return(lapply(points$raw, function(raw) {
    at <- .ctBackendDrawArrays(fit, raw, ...)
    build(at$e, at$population)
  }))
  # The population covariance and correlations are named by parameter, as a
  # julia fit's are.
  ms <- ctMatsetupFreePars(fit$setup$matsetup)
  ms <- ms[ms$indvarying > 0, , drop = FALSE]
  popnames <- ms$parname[order(ms$indvarying)]
  lapply(Filter(length, list(draws = ctExtract(fit, cores = 1),
    estimate = .ctFitArraysAt(fit, points$raw$estimate))), function(e) {
    for (name in c("popcov", "rawpopcorr")) {
      if (length(dim(e[[name]])) == 3L && dim(e[[name]])[2L] == length(popnames))
        dimnames(e[[name]]) <- list(NULL, popnames, popnames)
    }
    build(e, e)
  })
}

# ctSummaryMatrices() of either backend: each matrix's draws collapsed by
# `calcfunc`, and beside them the matrices at the estimate, unrounded, where
# the fit has one.
.ctSummaryMatricesReport <- function(fit, calcfunc, calcfuncargs, timeinterval,
  ...) {
  points <- .ctReportPoints(fit)
  arrays <- .ctReportArrays(fit, points, timeinterval = timeinterval, ...)
  out <- .ctCollapseArrays(arrays, points, calcfunc, calcfuncargs)
  if (!is.null(arrays$estimate)) out$estimate <- .ctCollapseArrays(
    list(draws = arrays$estimate), NULL, mean, list())
  out
}

# Each array of draws collapsed over its draws by `calcfunc`, keeping its
# labels. The median takes the estimate's value where that is it exactly. The
# mean and median of a quantity with no interval are reported, and any other
# `calcfunc` describes its spread, so gives NA.
.ctCollapseArrays <- function(arrays, points, calcfunc, calcfuncargs) {
  median <- identical(calcfunc, stats::median) ||
    (identical(calcfunc, stats::quantile) && length(calcfuncargs$probs) == 1L &&
      isTRUE(all.equal(as.numeric(calcfuncargs$probs), 0.5)))
  out <- list()
  unreported <- FALSE
  for (name in names(arrays$draws)) {
    draws <- arrays$draws[[name]]
    if (length(dim(draws)) < 2L || !prod(dim(draws)[-1L])) next
    args <- calcfuncargs
    args$collapsemargin <- 1
    args$collapsefunc <- calcfunc
    args$na.rm <- TRUE
    args$inarray <- draws
    value <- try(array(do.call(ctCollapse, args), dim = dim(draws)[-1L],
      dimnames = dimnames(draws)[-1L]), silent = TRUE)
    if (inherits(value, "try-error")) next
    if (!is.null(points) && !identical(calcfunc, mean)) {
      marks <- .ctReportMarks(lapply(arrays, `[[`, name), points)
      if (median) {
        value[!is.na(marks$known)] <- marks$known[!is.na(marks$known)]
      } else if (any(marks$nowidth)) {
        value[marks$nowidth] <- NA
        unreported <- TRUE
      }
    }
    out[[name]] <- value
  }
  if (unreported) message(.ctNoWidthNote(TRUE, "Values are NA"))
  out
}

# summary()'s table of the model's matrices, a row a cell: its mean, and with
# more than one draw its sd and quantiles.
.ctReportCells <- function(arrays, points, probs = c(.025, .5, .975)) {
  draws <- Filter(function(a) length(dim(a)) == 3L && length(a), arrays$draws)
  stats <- lapply(stats::setNames(nm = names(draws)), function(name)
    if (dim(draws[[name]])[1L] < 2L) data.frame(mean = as.numeric(draws[[name]])) else
      .ctReportSummary(lapply(arrays, `[[`, name), points, probs))
  column <- function(k) ctModelUnlist(lapply(stats::setNames(nm = names(draws)),
    function(name) matrix(stats[[name]][[k]], dim(draws[[name]])[2L],
      dim(draws[[name]])[3L])), names(draws))
  out <- column(1L)[c("matrix", "row", "col", "value")]
  columns <- names(stats[[1L]])
  names(out)[4L] <- "Mean"
  for (k in seq_along(columns)[-1L]) out[[columns[k]]] <- column(k)$value
  out
}
