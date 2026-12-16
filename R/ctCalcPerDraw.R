#' Quantities computed from a fit's matrices, draw by draw
#'
#' Computes a quantity from the model's matrices for each of a fit's draws, so
#' that it has its own median and interval. Use it for quantities ctsem does
#' not report, such as an explained variance or an indirect effect.
#'
#' @param fit A fit from \code{\link{ctFit}}, on either backend.
#' @param FUN A function of a list of the model's matrices, named as
#'   \code{\link{ctSummaryMatrices}} names them (\code{DRIFT},
#'   \code{DIFFUSIONcov}, \code{asymDIFFUSIONcov}, \code{dtDRIFT},
#'   \code{popcov} and so on). It returns a number, a vector or a matrix, of
#'   the same size for every draw.
#' @param ... Further arguments passed to \code{FUN}.
#' @param timeinterval Time interval for \code{dtDRIFT}.
#' @param state The latent state at which state dependent matrix cells are
#'   evaluated, as in \code{\link{ctSummaryMatrices}}. Needs
#'   \code{backend='julia'}.
#' @param nsamples \code{'all'}, or the number of draws to use.
#' @return An array of class \code{ctCalcPerDraw}, with one row per draw and the
#'   quantity's own dimensions after it. For an optimised fit,
#'   \code{attr(x, 'estimate')} holds the quantity at the fit's estimate.
#'   \code{summary()} gives the mean, sd, 2.5\%, 50\% and 97.5\% of each
#'   element, and printing shows that summary.
#' @details The 50\% column is the point value. A quantity built from
#'   summaries of the matrices, such as the drift matrix of medians, is
#'   neither the median of that quantity nor a quantity of any one draw, so
#'   build it here instead. For an optimised fit whose draws come from the
#'   normal approximation at its estimate, an element that is a monotone
#'   function of a single parameter has its median at the estimate, and the
#'   50\% column holds that value. An element that depends on parameters the
#'   data do not identify has no sd or interval: those columns are \code{NA},
#'   as in \code{summary()} of the fit.
#' @examples
#' # The share of each process's stationary variance accounted for by the
#' # state one time unit earlier.
#' r2 <- ctCalcPerDraw(ctsemtestfit, function(m) {
#'   A <- m$dtDRIFT
#'   S <- m$asymDIFFUSIONcov
#'   diag(A %*% S %*% t(A)) / diag(S)
#' })
#' r2
#'
#' # The draws themselves, one row per draw.
#' dim(r2)
#' @export
ctCalcPerDraw <- function(fit, FUN, ..., timeinterval = 1, state = NULL,
  nsamples = 'all') {
  if (!inherits(fit, 'ctFit')) stop('fit must be a fit from ctFit().', call. = FALSE)
  FUN <- match.fun(FUN)
  samples <- NULL
  if (.ctFitIsJulia(fit)) {
    resolved <- .ctResolveState(fit, state)
    samples <- .ctBackendRawSamples(fit)
    if (!identical(nsamples, 'all')) samples <- samples[seq_len(min(nrow(samples),
      as.integer(nsamples))), , drop = FALSE]
    points <- .ctReportPoints(fit, samples)
    arrays <- .ctReportArrays(fit, points, timeinterval, state = resolved$state)
    .ctContextMessage(fit, resolved$label)
  } else {
    .ctContextRequireStateSupport(fit, state)
    points <- .ctReportPoints(fit)
    arrays <- .ctReportArrays(fit, points, timeinterval)
    if (!identical(nsamples, 'all')) {
      keep <- seq_len(min(dim(arrays$draws[[1L]])[1L], as.integer(nsamples)))
      arrays$draws <- lapply(arrays$draws, function(a)
        do.call(`[`, c(list(a, keep), rep(list(TRUE), length(dim(a)) - 1L),
          list(drop = FALSE))))
    }
  }

  value <- function(arrs, i) {
    n <- dim(arrs[[1L]])[1L]
    FUN(lapply(arrs, function(a) {
      d <- dim(a)
      array(a[i + n * (seq_len(prod(d[-1L])) - 1L)], dim = d[-1L],
        dimnames = dimnames(a)[-1L])
    }), ...)
  }
  first <- value(arrays$draws, 1L)
  if (!is.numeric(first) && !is.logical(first)) stop('FUN must return numbers.',
    call. = FALSE)
  shape <- if (length(dim(first)) == 2L) dim(first) else length(first)
  labels <- if (length(dim(first)) == 2L) dimnames(first) else
    list(names(first))
  # FUN at each parameter vector of one part of the report points, a row each.
  # One it fails at is NA.
  over <- function(arrs) {
    values <- lapply(seq_len(dim(arrs[[1L]])[1L]), function(i) {
      v <- tryCatch(value(arrs, i), error = function(err) NULL)
      if (length(v) == prod(shape)) as.numeric(v)
    })
    failed <- vapply(values, is.null, logical(1L))
    values[failed] <- list(rep(NA_real_, prod(shape)))
    structure(matrix(unlist(values), ncol = prod(shape), byrow = TRUE),
      failed = sum(failed))
  }
  values <- lapply(arrays, over)
  ndraws <- nrow(values$draws)
  failed <- attr(values$draws, 'failed')
  if (failed) message('FUN failed or changed size on ', failed, ' of ', ndraws,
    ' draws, which are NA.')
  out <- array(values$draws, dim = c(ndraws, shape),
    dimnames = c(list(NULL), if (is.null(labels)) rep(list(NULL), length(shape))
      else labels))
  if (!is.null(values$estimate) && !attr(values$estimate, 'failed')) {
    estimate <- as.numeric(values$estimate)
    attr(out, 'estimate') <- if (length(shape) == 2L) matrix(estimate, shape[1L],
      shape[2L], dimnames = labels) else stats::setNames(estimate, labels[[1L]])
  }
  attr(out, 'marks') <- .ctReportMarks(values, points)
  class(out) <- c('ctCalcPerDraw', 'array')
  out
}

#' Summarise a quantity computed by ctCalcPerDraw
#'
#' @param object Output of \code{\link{ctCalcPerDraw}}.
#' @param probs Quantiles of each element over draws.
#' @param ... Not used.
#' @return A data frame with one row per element of the quantity, giving the
#'   mean, sd and quantiles of its draws. For a matrix, the \code{row} and
#'   \code{col} columns name the element.
#' @export
summary.ctCalcPerDraw <- function(object, probs = c(.025, .5, .975), ...) {
  d <- dim(object)
  stats <- .ctReportSummary(list(draws = matrix(unclass(object), nrow = d[1L])),
    probs = probs, marks = attr(object, 'marks'))
  labels <- dimnames(object)[-1L]
  if (length(d) == 3L) {
    rows <- if (is.null(labels[[1L]])) seq_len(d[2L]) else labels[[1L]]
    cols <- if (is.null(labels[[2L]])) seq_len(d[3L]) else labels[[2L]]
    return(data.frame(row = rep(rows, d[3L]), col = rep(cols, each = d[2L]),
      stats, check.names = FALSE))
  }
  if (!is.null(labels[[1L]])) rownames(stats) <- labels[[1L]]
  stats
}

#' @export
print.ctCalcPerDraw <- function(x, digits = 4L, ...) {
  s <- summary(x)
  values <- vapply(s, is.numeric, logical(1L)) & !names(s) %in% c('row', 'col')
  s[values] <- lapply(s[values], round, digits)
  cat('Medians and 95% intervals over', dim(x)[1L], 'draws.\n')
  print(s)
  note <- .ctNoWidthNote(any(attr(x, 'marks')$nowidth))
  if (length(note)) cat(note, '\n', sep = '')
  invisible(x)
}
