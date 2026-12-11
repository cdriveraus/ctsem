#' Drift diffusion model for choice and response time
#'
#' Builds a ctsem model of choices and response times by the drift diffusion
#' model, with the drift as a latent process. The model is an ordinary
#' \code{\link{ctModel}} with one choice and response time indicator
#' (\code{manifesttype = 5}), so it is fitted with \code{\link{ctFit}} and can
#' be changed or extended like any other model, for example with other
#' indicators of the same latent process.
#'
#' @param name Name of the data column holding each trial's response time in
#'   seconds, negative for a response at the lower boundary. With columns
#'   \code{rt} and \code{correct}, \code{dat$rt_signed <- ifelse(dat$correct ==
#'   1, dat$rt, -dat$rt)} makes it for accuracy coding.
#' @param drift,boundary,ndt One sided formulas of trial level predictors of
#'   the drift, the log boundary separation and the log nondecision time, such
#'   as \code{~ speed + difficulty}. \code{~ 1} for none. Predictors are numeric
#'   columns of the data, entered as time dependent predictors. A factor needs
#'   dummy columns. The drift's predictors shift the drift on their trial
#'   only.
#' @param bias The relative start point, as a proportion of the boundary
#'   separation from the lower boundary. A number fixes it, and a one sided
#'   formula estimates it, with predictors on the logit scale.
#' @param random Which of \code{'drift'}, \code{'boundary'}, \code{'ndt'} and
#'   \code{'bias'} vary over subjects.
#' @param dynamic Whether the drift changes over the session. \code{FALSE}
#'   keeps each subject's drift constant. \code{TRUE} makes it a mean
#'   reverting (Ornstein-Uhlenbeck) process in the data's time column around
#'   the subject's level, starting from its stationary distribution. The time
#'   column sets the scale of its rate: trial number, or seconds.
#' @param sv Whether to estimate trial to trial variability of the drift, as a
#'   standard deviation.
#' @param ndtrange,biasrange Trial to trial variability of the nondecision time
#'   and of the start point, each uniform over a range of this width around
#'   its mean. \code{TRUE} estimates the width, \code{FALSE} leaves it out, and
#'   a number fixes it. The start point's width is on the scale of
#'   \code{bias}.
#' @param contaminant The proportion of contaminant trials, which give either
#'   response at a time uniform between 0 and the largest response time in
#'   the data. \code{TRUE} estimates it, \code{FALSE} leaves it out, and a
#'   number fixes it. The model holds it as a uniform component of
#'   \code{manifestMixture} (see \code{\link{ctModel}}).
#' @param delayed The proportion of delayed decisions among the trials that
#'   are not contaminants. A delayed decision is a trial of the diffusion whose
#'   nondecision time is longer by a delay uniform between 0 and
#'   \code{maxdelay}, so it gives slow responses with the diffusion's
#'   accuracy. \code{TRUE} estimates it, \code{FALSE} leaves it out, and a
#'   number fixes it.
#' @param maxdelay The longest delay of a delayed decision, in seconds.
#'   \code{TRUE} estimates it and a number fixes it. Not used without
#'   \code{delayed}.
#' @param ... Passed to \code{\link{ctModel}}, such as \code{id}, \code{time}
#'   or \code{TIpredNames}.
#'
#' @return A \code{ctStanModel} object.
#' @details The drift's parameters are named \code{drift_mean} (its mean, or
#'   with \code{dynamic = TRUE} \code{drift_cint}, \code{drift_auto} and
#'   \code{drift_diffusion} for the process's intercept, auto effect and
#'   diffusion), \code{boundary}, \code{ndt}, \code{bias}, \code{ndtrange},
#'   \code{biasrange}, \code{contaminant}, \code{delayed} and
#'   \code{maxdelay}, and each predictor's effect
#'   \code{<parameter>_<predictor>}. The diffusion coefficient of the decision
#'   process is 1. The nondecision time and start point ranges and the delay
#'   are integrated by quadrature, set by \code{nlcontrol$measurementnodes} in
#'   \code{\link{ctFit}}.
#' @seealso \code{\link{ctModel}}, whose \code{WIENER} argument sets the
#'   boundary, nondecision time and bias of a choice and response time
#'   indicator directly.
#' @examples
#' m <- ctModelDDM(name = 'rt_signed', drift = ~ difficulty, boundary = ~ speed,
#'   dynamic = TRUE)
#' print(m)
#' @export
ctModelDDM <- function(name = 'rt', drift = ~ 1, boundary = ~ 1, ndt = ~ 1,
    bias = 0.5, random = c('drift', 'boundary', 'ndt'), dynamic = FALSE,
    sv = FALSE, ndtrange = FALSE, biasrange = FALSE, contaminant = FALSE,
    delayed = FALSE, maxdelay = TRUE, ...) {
  random <- match.arg(random, c('drift', 'boundary', 'ndt', 'bias'),
    several.ok = TRUE)
  biasformula <- inherits(bias, 'formula')
  if (!biasformula && !(is.numeric(bias) && length(bias) == 1L && bias > 0 &&
      bias < 1)) stop('bias is a number between 0 and 1, or a one sided formula',
    call. = FALSE)
  if (!biasformula && 'bias' %in% random) stop("a fixed bias cannot vary over ",
    "subjects; give bias = ~ 1 to estimate it", call. = FALSE)
  preds <- list(drift = .ctDDMPredictors(drift, 'drift'),
    boundary = .ctDDMPredictors(boundary, 'boundary'),
    ndt = .ctDDMPredictors(ndt, 'ndt'),
    bias = if (biasformula) .ctDDMPredictors(bias, 'bias') else character())
  shift <- function(par) {
    x <- preds[[par]]
    if (!length(x)) return('')
    paste(paste0(par, '_', x, ' * ', x), collapse = ' + ')
  }
  vary <- function(par) if (par %in% random) 'TRUE' else 'FALSE'
  pars <- character()
  cell <- function(par, transform) {
    if (!length(preds[[par]])) return(paste0(par, '|', transform, '|', vary(par)))
    pars <<- c(pars, paste0(par, '|', transform, '|', vary(par)))
    switch(par,
      bias = paste0('inv_logit(', par, ' + ', shift(par), ')'),
      paste0(par, ' * exp(', shift(par), ')'))
  }
  # A bias with predictors is on the logit scale in its cell; without them
  # the WIENER default transform is the inverse logit.
  # Variability and delayed decisions: estimated, left out, or fixed.
  hiddencell <- function(x, name, upper) {
    if (isTRUE(x)) return(paste0(name, '||FALSE'))
    if (isFALSE(x)) return('0')
    if (!(is.numeric(x) && length(x) == 1L && x >= 0 && x < upper))
      stop(name, ' is TRUE, FALSE, or a number from 0 to below ', upper,
        call. = FALSE)
    as.character(x)
  }
  delaycell <- hiddencell(delayed, 'delayed', 1)
  maxdelaycell <- if (identical(delaycell, '0')) '0' else if (isTRUE(maxdelay))
    'maxdelay||FALSE' else if (is.numeric(maxdelay) && length(maxdelay) == 1L &&
      maxdelay > 0) as.character(maxdelay) else stop('maxdelay is TRUE or a ',
        'positive number', call. = FALSE)
  wiener <- c(cell('boundary', 'exp(param)'),
    cell('ndt', paste0('exp(param + ', signif(log(0.1), 15), ')')),
    if (!biasformula) as.character(bias) else if (length(preds$bias))
      cell('bias', 'param') else paste0('bias||', vary('bias')),
    hiddencell(ndtrange, 'ndtrange', Inf), hiddencell(biasrange, 'biasrange', 1),
    delaycell, maxdelaycell)
  # Contaminant trials: a uniform mixture component of the indicator, before
  # any the caller gives.
  contaminantcell <- hiddencell(contaminant, 'contaminant', 1)
  mixture <- if (identical(contaminantcell, '0')) NULL else list(list(manifest = name,
    share = if (isTRUE(contaminant)) 'contaminant' else contaminant,
    density = 'uniform', name = 'contaminant'))
  effects <- unlist(lapply(names(preds), function(p) if (length(preds[[p]]))
    paste0(p, '_', preds[[p]], '||FALSE')))
  td <- unique(unlist(preds))
  args <- list(type = 'ct', manifestNames = name, manifesttype = 5,
    latentNames = 'drift', LAMBDA = matrix(1),
    MANIFESTMEANS = matrix(if (length(preds$drift)) shift('drift') else 0),
    MANIFESTVAR = matrix(if (sv) 'sv|log1p_exp(param)|FALSE' else 0),
    WIENER = wiener)
  if (length(td)) {
    args$TDpredNames <- td
    args$TDPREDEFFECT <- matrix(0, 1, length(td))
  }
  if (length(c(pars, effects))) args$PARS <- c(pars, effects)
  if (dynamic) {
    args$DRIFT <- matrix('drift_auto')
    args$DIFFUSION <- matrix('drift_diffusion')
    args$CINT <- matrix(paste0('drift_cint||', vary('drift')))
    args$T0MEANS <- matrix('stationary')
    args$T0VAR <- matrix('stationary')
  } else {
    args$DRIFT <- matrix(0)
    args$DIFFUSION <- matrix(0)
    args$CINT <- matrix(0)
    args$T0MEANS <- matrix(paste0('drift_mean||', vary('drift')))
    args$T0VAR <- matrix(1e-3)
  }
  extra <- list(...)
  given <- extra$manifestMixture
  extra$manifestMixture <- NULL
  if (!is.null(given) && !is.null(names(given)) && 'manifest' %in% names(given))
    given <- list(given)
  if (length(c(mixture, given))) args$manifestMixture <- c(mixture, given)
  clash <- intersect(names(extra), names(args))
  if (length(clash)) stop(paste(clash, collapse = ', '), ' is set by ',
    'ctModelDDM(); build the model with ctModel() to set it yourself',
    call. = FALSE)
  suppressMessages(do.call(ctModel, c(args, extra)))
}

# The predictor names of a one sided formula, main effects only.
.ctDDMPredictors <- function(f, what) {
  if (!inherits(f, 'formula') || length(f) != 2L) stop(what, ' must be a one ',
    'sided formula, such as ~ 1 or ~ speed', call. = FALSE)
  labels <- attr(stats::terms(f), 'term.labels')
  if (any(grepl(':', labels, fixed = TRUE))) stop('interactions in ', what,
    ' are not supported; make a column of the product', call. = FALSE)
  if (any(labels != make.names(labels))) stop(what, ' takes column names ',
    'only, not expressions: ', paste(labels[labels != make.names(labels)],
      collapse = ', '), call. = FALSE)
  labels
}
