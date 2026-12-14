#' Check interval coverage by simulation
#'
#' Fits a model to a dataset, generates datasets from the fit's estimates with
#' the same subjects, times, predictor values and missing observations, fits
#' each with one or more sets of fit arguments, and reports how often each
#' interval covers the generating value. It runs \code{\link{ctPower}} with
#' the dataset as the design and the fit's estimates as the generating values.
#'
#' @param initialData A long format dataset. The model is fitted to it with
#'   the defaults of \code{\link{ctFit}}, and the estimates are the generating
#'   values.
#' @param fittingModel A \code{\link{ctModel}}, used to generate and to fit.
#' @param niter Number of datasets to generate.
#' @param fitArgs A named list of analyses, each a list of \code{\link{ctFit}}
#'   arguments, as in \code{\link{ctPower}}. Every analysis is fitted to every
#'   dataset.
#' @param targets The quantities to report, as in \code{\link{ctPower}}.
#'   \code{NULL} reports every population mean and sd, random effect
#'   correlation and TI predictor effect.
#' @param seed Random seed, as in \code{\link{ctPower}}.
#' @param cores The most CPU cores used at once. The fit to
#'   \code{initialData} uses all of them, and the generated datasets are fitted
#'   in up to \code{cores} worker sessions, one core each.
#'
#' @return A \code{\link{ctPower}} object. \code{summary()} gives, for each
#'   analysis and target, the generating value, bias, root mean squared error
#'   and interval coverage, with Monte Carlo standard errors.
#'   \code{$settings$values} holds the generating values.
#' @examples
#' \dontrun{
#' # Do the Hessian and bootstrap intervals cover as often as they say? 100
#' # datasets generated from the fit to ctsemtestdat, each fitted twice.
#' model <- ctModel(type = 'ct', manifestNames = c('Y1', 'Y2'),
#'   latentNames = c('eta1', 'eta2'), LAMBDA = diag(2))
#' check <- ctCoverageCheck(ctsemtestdat, model, niter = 100,
#'   fitArgs = list(
#'     hessian = list(),
#'     bootstrap = list(optimcontrol = list(uncertainty = 'bootstrap'))),
#'   cores = 4)
#' summary(check)
#' }
#' @export
ctCoverageCheck <- function(initialData, fittingModel, niter = 100,
  fitArgs = list(fit = list()), targets = NULL, seed = 1L,
  cores = getOption("mc.cores", 2L)) {
  if (!inherits(fittingModel, "ctStanModel")) stop("fittingModel must be a ctModel.",
    call. = FALSE)
  if (!is.data.frame(initialData)) stop("initialData must be a long format ",
    "data frame.", call. = FALSE)
  initial <- ctFit(datalong = initialData, model = fittingModel, cores = cores)
  ctPower(fittingModel, designs = list(data = initialData),
    values = .ctFitGenerateValues(initial), targets = targets,
    fitArgs = fitArgs, reps = niter, seed = seed, cores = cores)
}

# A fit's point values in the sections ctGenerate()'s `values` takes, named as
# summary() names their rows. The point is the 50% column, which holds the
# estimate for an optimised fit; a fit without draws reports its estimate as
# the mean.
.ctFitGenerateValues <- function(fit) {
  s <- summary(fit, parmatrices = FALSE)
  sections <- grep("^(popmeans|tipreds)$|^(popsd|rawpopcorr)(\\..+)?$",
    names(s), value = TRUE)
  out <- list()
  for (name in sections) {
    tab <- s[[name]]
    if (!(is.data.frame(tab) || is.matrix(tab)) || !nrow(tab)) next
    column <- intersect(c("50%", "mean"), colnames(tab))[1L]
    if (is.na(column)) next
    out[[name]] <- stats::setNames(as.numeric(tab[, column]), rownames(tab))
  }
  out
}
