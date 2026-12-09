#' Fit again from the other end of a flat parameter's range
#'
#' A fit can leave a parameter far out where the likelihood hardly changes with
#' it, such as an auto-effect so fast or so slow that its value no longer
#' matters, or a variance or random effect standard deviation at zero. A
#' higher maximum may then have that parameter elsewhere and the rest of the
#' model arranged around it. \code{\link{ctFit}} names such parameters in a
#' message. This function fits the model again from the default starting
#' values with each of them held at the other end of its range, then lets it
#' go, and keeps the better fit.
#'
#' @param fit A julia fit from \code{\link{ctFit}}.
#' @param cores Number of CPU cores to use. NULL uses the fit's own setting.
#' @param ... Other arguments passed to \code{\link{ctFit}}, as for
#'   \code{\link{ctFitUpdate}}.
#' @return The new fit where fitting again raised the log likelihood, otherwise
#'   \code{fit} unchanged.
#' @details Each parameter costs up to two more optimisations.
#'   \code{optimcontrol = list(flatretry = TRUE)} in \code{\link{ctFit}} does
#'   the same during the fit.
#' @examples
#' \dontrun{
#' fit <- ctFit(datalong, model)
#' fit <- ctFitFlatRetry(fit)
#' }
#' @export
ctFitFlatRetry <- function(fit, cores = NULL, ...) {
  if (!.ctFitIsJulia(fit)) stop("ctFitFlatRetry() applies to julia fits.",
    call. = FALSE)
  names <- as.character(fit$optim$flatretry_parameters)
  if (!length(names)) {
    message("No parameter of this fit ran off to where the data say little ",
      "about it, so the fit is returned unchanged.")
    return(fit)
  }
  dots <- list(...)
  # The fit's own call with the escape on, from its estimate (`ctFitUpdate()`):
  # the stage there ends at once, and its certification loop runs the escape
  # from the start the fit takes without `inits` (`.ctJuliaOptimiseFit()`).
  oc <- .ctJuliaOr(.ctFitReplayArgs(fit)$optimcontrol, list())
  if (!is.null(dots$optimcontrol)) oc <- utils::modifyList(oc, dots$optimcontrol)
  oc$flatretry <- TRUE
  dots$optimcontrol <- oc
  if (!is.null(cores)) dots$cores <- cores
  # The refit says again what the fit said; where nothing is kept, the fit is
  # returned as it was and so is what it said. Its stages' own run-off
  # messages are left out: the gain said here is the refit's against the fit.
  said <- list()
  newfit <- withCallingHandlers(do.call(ctFitUpdate, c(list(fit, refit = TRUE),
    dots)),
    message = function(m) {
      if (!inherits(m, "ctsemRunoffMessage")) said[[length(said) + 1L]] <<- m
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      said[[length(said) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
  # The maxima the two optimisations reached (`.ctFitOptimisedLoglik()`), and
  # the refit kept only where it is higher by a gain the fit resolves: under
  # it the escape came back to the same maximum.
  gain <- .ctFitOptimisedLoglik(newfit) - .ctFitOptimisedLoglik(fit)
  range <- paste0("Fitting again from the other end of the range of ",
    paste(names, collapse = ", "))
  if (isTRUE(gain >= .ctFlatRetryGain)) {
    for (s in said) if (inherits(s, "warning")) warning(s) else message(s)
    # Said as the change in what logLik() reports, which a Laplace fit's
    # check moves from the maximum compared above.
    shown <- as.numeric(newfit$estimate$loglik) - as.numeric(fit$estimate$loglik)
    if (!isTRUE(is.finite(shown))) shown <- gain
    message(range, " raised the log likelihood by ",
      format(round(shown, 2), nsmall = 2), ".")
    return(newfit)
  }
  message(range, " did not raise the log likelihood, so the fit is returned ",
    "unchanged.")
  fit
}

# A gain in the log likelihood the run-off escape counts as a higher maximum:
# a tenth of a standard error as a gap, the bar of a stage whose objective
# changes next (the engine's `_CTSEM_RESOLUTION_CAP`). Under it the escape came
# back to the maximum it left, and once said that it had "raised the log
# likelihood from -2030.89 to -2030.89".
.ctFlatRetryGain <- 0.005
