# Choice and response time indicators (manifesttype 5): the drift diffusion
# model's Wiener first-passage density, integrated exactly by the julia filter
# (inst/julia/ContinuousTimeSEM/src/wiener_measurement.jl).
#
# The indicator's value is the signed response time in seconds: positive for a
# response at the upper boundary, negative at the lower. The drift is the
# indicator's linear predictor, LAMBDA eta + MANIFESTMEANS; trial to trial
# drift variability is the MANIFESTVAR diagonal (a standard deviation, as a
# count's dispersion is); boundary separation, nondecision time and relative
# start are the indicator's row of WIENER, and so are the widths of a uniform
# nondecision time and start, the share of contaminant trials, the largest
# response time a contaminant can have (`.ctWienerFillMaxrt()`), the share of
# delayed decisions among the other trials, and the longest delay.

.ctWienerColumns <- c('boundary', 'ndt', 'bias', 'ndtrange', 'biasrange',
  'contaminant', 'maxrt', 'delayed', 'maxdelay')
.ctWienerDefaults <- c('1', '0', '0.5', '0', '0', '0', '0', '0', '0')

#' Check the WIENER matrix argument.
#'
#' One row per manifest variable, columns `.ctWienerColumns`, so the engine
#' reads a row by the manifest's own index. The rows of other indicators are
#' unread and sit at fixed defaults. NA, or no matrix, gives a Wiener row a free
#' boundary and nondecision time, an unbiased start, and no variability,
#' contaminants or delayed decisions. A vector of length 3, 7 or 9 fills every
#' Wiener row, and a matrix may have 3 or 7 columns, the rest at their
#' defaults.
#' @noRd
.ctCheckWienerMatrix <- function(WIENER, manifesttype, manifestNames) {
  wiener <- manifesttype %in% 5L
  given <- !(is.null(WIENER) || all(is.na(WIENER)))
  if (!any(wiener)) {
    if (given) stop('WIENER applies to choice and response time indicators ',
      '(manifesttype 5), and this model has none', call. = FALSE)
    return(NULL)
  }
  n <- length(manifestNames)
  nc <- length(.ctWienerColumns)
  out <- matrix(.ctWienerDefaults, n, nc, byrow = TRUE,
    dimnames = list(manifestNames, .ctWienerColumns))
  out[wiener, 1] <- paste0('boundary_', manifestNames[wiener])
  out[wiener, 2] <- paste0('ndt_', manifestNames[wiener])
  widths <- paste0('3, 7 or ', nc, ' columns (', paste(.ctWienerColumns,
    collapse = ', '), ')')
  if (given) {
    if (!is.matrix(WIENER)) {
      if (!length(WIENER) %in% c(3L, 7L, nc)) stop('WIENER must be a matrix ',
        'with one row per manifest variable and ', widths, ', or a vector of ',
        'length 3, 7 or ', nc, ' applied to every choice and response time ',
        'indicator', call. = FALSE)
      k <- length(WIENER)
      fill <- matrix(as.character(WIENER), sum(wiener), k, byrow = TRUE)
      blank <- is.na(fill) | trimws(fill) %in% 'NA'
      part <- out[wiener, seq_len(k), drop = FALSE]
      part[!blank] <- fill[!blank]
      out[wiener, seq_len(k)] <- part
    } else {
      if (nrow(WIENER) != n || !ncol(WIENER) %in% c(3L, 7L, nc)) stop('WIENER needs ',
        'one row per manifest variable (', n, ') and ', widths, '; got ',
        paste(dim(WIENER), collapse = ' * '), call. = FALSE)
      k <- ncol(WIENER)
      given <- matrix(as.character(WIENER), n, k)
      blank <- is.na(given) | trimws(given) %in% 'NA'
      if (any(!blank[!wiener, ])) stop('WIENER applies to choice and response ',
        'time indicators only; leave the rows of ',
        paste(manifestNames[!wiener & rowSums(!blank) > 0], collapse = ', '),
        ' as NA', call. = FALSE)
      part <- out[, seq_len(k), drop = FALSE]
      part[!blank] <- given[!blank]
      out[, seq_len(k)] <- part
    }
  }
  .ctCheckWienerValues(out[wiener, , drop = FALSE])
  out
}

# Fixed values a Wiener row cannot take.
.ctCheckWienerValues <- function(cells) {
  num <- suppressWarnings(matrix(as.numeric(cells), nrow(cells), ncol(cells)))
  col <- function(k) if (ncol(num) >= k) num[, k] else numeric()
  if (any(col(1) <= 0, na.rm = TRUE)) stop('a fixed WIENER boundary ',
    'separation must be positive', call. = FALSE)
  if (any(col(2) < 0, na.rm = TRUE)) stop('a fixed WIENER nondecision time ',
    'cannot be negative', call. = FALSE)
  if (any(col(3) <= 0 | col(3) >= 1, na.rm = TRUE)) stop('a fixed WIENER ',
    'bias is the start as a share of the boundary separation, so lies ',
    'strictly between 0 and 1', call. = FALSE)
  if (any(col(4) < 0, na.rm = TRUE)) stop('a fixed WIENER ndtrange cannot be ',
    'negative', call. = FALSE)
  if (any(col(5) < 0 | col(5) >= 1, na.rm = TRUE)) stop('a fixed WIENER ',
    'biasrange is a width on the scale of the bias, so lies in [0, 1)',
    call. = FALSE)
  if (any(col(6) < 0 | col(6) >= 1, na.rm = TRUE)) stop('a fixed WIENER ',
    'contaminant share lies in [0, 1)', call. = FALSE)
  if (any(col(7) < 0, na.rm = TRUE)) stop('a fixed WIENER maxrt cannot be ',
    'negative', call. = FALSE)
  if (any(col(8) < 0 | col(8) >= 1, na.rm = TRUE)) stop('a fixed WIENER ',
    'delayed share lies in [0, 1)', call. = FALSE)
  if (any(col(9) < 0, na.rm = TRUE)) stop('a fixed WIENER maxdelay cannot be ',
    'negative', call. = FALSE)
  invisible(NULL)
}

#' The fit-time half of `.ctCheckWienerMatrix`: `pars` and `manifesttype` can
#' both be edited after ctModel.
#' @noRd
.ctCheckWienerPars <- function(pars, manifesttype) {
  wiener <- which(manifesttype %in% 5L)
  r <- pars[pars$matrix %in% 'WIENER', , drop = FALSE]
  if (!length(wiener)) {
    if (nrow(r) && any(!is.na(r$param))) stop('WIENER has free cells but the ',
      'model has no choice and response time indicators (manifesttype 5)',
      call. = FALSE)
    return(invisible(NULL))
  }
  if (!nrow(r) || max(r$row) != length(manifesttype) ||
      max(r$col) < length(.ctWienerColumns)) stop('choice and response time ',
    'indicators need a WIENER matrix with one row per manifest variable and ',
    length(.ctWienerColumns), ' columns; rebuild the model with ctModel()',
    call. = FALSE)
  if (any(!is.na(r$param) & !r$row %in% wiener)) stop('WIENER applies to choice ',
    'and response time indicators only (manifesttype 5); rows ',
    paste(unique(r$row[!is.na(r$param) & !r$row %in% wiener]), collapse = ', '),
    ' are not', call. = FALSE)
  fixed <- r[r$row %in% wiener & is.na(r$param), , drop = FALSE]
  if (nrow(fixed)) {
    cells <- matrix(NA_character_, length(manifesttype), max(r$col))
    cells[cbind(fixed$row, fixed$col)] <- as.character(fixed$value)
    .ctCheckWienerValues(cells[wiener, , drop = FALSE])
  }
  invisible(NULL)
}

#' Choice and response time data: each value the signed response time in
#' seconds, positive at the upper boundary.
#' @noRd
.ctDataWiener <- function(datalong, ctm) {
  for (name in ctm$manifestNames[ctm$manifesttype %in% 5L]) {
    y <- suppressWarnings(as.numeric(datalong[[name]]))
    y <- y[!is.na(y)]
    if (!length(y)) next
    if (any(!is.finite(y) | y == 0)) stop('choice and response time indicator ',
      name, ' has values that are zero or not finite; each value is the ',
      'response time in seconds, negative for a response at the lower ',
      'boundary', call. = FALSE)
    if (all(y > 0) || all(y < 0)) warning('every response of ', name, ' is at ',
      if (all(y > 0)) 'the upper' else 'the lower', ' boundary. Values are ',
      'signed response times: negative for a response at the lower boundary.',
      call. = FALSE)
    if (stats::median(abs(y)) > 20) warning('the median response time of ',
      name, ' is ', signif(stats::median(abs(y)), 3), '; response times are in ',
      'seconds', call. = FALSE)
  }
  invisible(NULL)
}

#' Per manifest variable, whether a choice and response time indicator has
#' variability of its nondecision time or start, contaminants or delayed
#' decisions: WIENER's ndtrange, biasrange, contaminant or delayed free or
#' fixed above zero. The engine then integrates them (`_wiener_mixture!`);
#' otherwise its rows take the plain density.
#' @noRd
.ctWienerHidden <- function(pars, manifesttype) {
  out <- logical(length(manifesttype))
  r <- pars[pars$matrix %in% 'WIENER' & pars$col %in% c(4:6, 8), , drop = FALSE]
  if (!nrow(r)) return(out)
  on <- !is.na(r$param) | (!is.na(r$value) & r$value != 0)
  out[unique(r$row[on])] <- TRUE
  out & manifesttype %in% 5L
}

#' A contaminant's response time is uniform up to WIENER's maxrt. Left at 0,
#' that is the largest response time of the indicator in the data, filled in
#' here before the model is set up for a fit, so the fit's model holds the
#' value it used.
#' @noRd
.ctWienerFillMaxrt <- function(model, datalong) {
  pars <- model$pars
  fill <- which(pars$matrix %in% 'WIENER' & pars$col %in% 7L & is.na(pars$param) &
    pars$value %in% 0 & model$manifesttype[pars$row] %in% 5L)
  for (i in fill) {
    y <- suppressWarnings(abs(as.numeric(datalong[[model$manifestNames[pars$row[i]]]])))
    y <- y[is.finite(y)]
    if (length(y)) pars$value[i] <- max(y)
  }
  model$pars <- pars
  model
}

#' Contaminant trials need the longest response time they can take: WIENER's
#' maxrt, filled from the data by `.ctWienerFillMaxrt()` where there are data.
#' Delayed decisions need the longest delay, WIENER's maxdelay, which has no
#' value from the data: at 0 the share of delayed decisions is not identified.
#' @noRd
.ctWienerCheckMaxrt <- function(model) {
  p <- model$pars
  w <- p[p$matrix %in% 'WIENER' & model$manifesttype[p$row] %in% 5L, , drop = FALSE]
  on <- function(col) w$row[w$col %in% col &
    (!is.na(w$param) | (!is.na(w$value) & w$value > 0))]
  unset <- function(col) w$row[w$col %in% col & is.na(w$param) & w$value %in% 0]
  missing <- intersect(on(6L), unset(7L))
  if (length(missing)) stop('contaminant trials of ',
    paste(model$manifestNames[missing], collapse = ', '), ' need the longest ',
    'response time they can take: set the maxrt column of WIENER, or give ',
    'datastruct the observed response times', call. = FALSE)
  missing <- intersect(on(8L), unset(9L))
  if (length(missing)) stop('delayed decisions of ',
    paste(model$manifestNames[missing], collapse = ', '), ' need the longest ',
    'delay: set the maxdelay column of WIENER', call. = FALSE)
  invisible(NULL)
}
