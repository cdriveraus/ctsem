#' Simulate study designs to see what each can estimate
#'
#' Generates datasets from a model at given population values for each of
#' several study designs, fits each dataset, and reports how well chosen
#' quantities are estimated: bias, root mean squared error, interval coverage,
#' and how often a decision rule succeeds. For a rule that rejects a null
#' hypothesis, the success rate is the power.
#'
#' @param model A \code{\link{ctModel}} to generate data from. It is also the
#'   model fitted, unless an analysis in \code{fitArgs} gives another. Or a
#'   fit from \code{\link{ctFit}}: its model is used, \code{values} defaults to
#'   its estimates, and \code{designs} to the data it was fitted to.
#' @param designs A named list of study designs. Each is either a list of
#'   \code{\link{ctGenerate}} design arguments (\code{n}, \code{Tpoints},
#'   \code{dtmean}, \code{logdtsd}, \code{dtmat}, \code{burnin}), such as
#'   \code{list(n = 50, Tpoints = 20, dtmean = 1)}, or a long format data
#'   frame giving the subjects, times, predictor values and observations to
#'   generate, as \code{ctGenerate}'s \code{datastruct} argument.
#' @param values Population values to generate from, as in
#'   \code{\link{ctGenerate}}. Values not given are set as \code{ctGenerate}
#'   sets them.
#' @param targets The quantities to report, named. A target is a row of
#'   \code{summary(fit)}, written as:
#'   \itemize{
#'     \item a parameter name, for its population-level value;
#'     \item \code{popsd_} and a parameter name, for its population sd;
#'     \item \code{a__b}, for the correlation of two parameters' random effects;
#'     \item \code{tip_<predictor>_<parameter>}, for a TI predictor effect;
#'     \item a matrix cell such as \code{'DIFFUSIONcor[2,1]'} or
#'       \code{'dtDRIFT[2,1]'}, for any matrix in
#'       \code{summary(fit)$parmatrices}.
#'   }
#'   If random effects vary at more than one level, sd and correlation
#'   names end in \code{.<level>}, as in \code{'popsd_cint.couple'}.
#'   A list of targets may also hold functions of the model's matrices, which
#'   are computed for each draw by \code{\link{ctCalcPerDraw}} and must return
#'   one number, or a list of such a function and further
#'   \code{ctCalcPerDraw} arguments, such as \code{list(f, timeinterval = 5)}.
#'   \code{NULL} reports every population-level value and sd, random effect
#'   correlation and TI predictor effect.
#' @param rule A function of one target's result, returning \code{TRUE} when
#'   the rule succeeds, \code{FALSE} when it fails, or \code{NA}. It receives a
#'   one row data frame with \code{estimate}, \code{lower}, \code{upper} and
#'   \code{truth}, for example \code{function(x) x$lower > 0}. One function
#'   applies to every target. A named list applies each function to the
#'   target of that name.
#' @param truth True values of targets, named by target. Each target's true
#'   value is otherwise computed at the generating values, which needs the
#'   analysis to fit \code{model}. An analysis that fits another model needs a
#'   value here for every target.
#' @param fitArgs A named list of analyses, each a list of \code{\link{ctFit}}
#'   arguments. An analysis fits \code{model} unless it gives its own
#'   \code{model}. Every analysis is fitted to every dataset.
#' @param reps Number of datasets generated for each design.
#' @param seed Random seed. Each dataset and each fit has its own seed, made
#'   from this one and its position and listed in the \code{fits} table, so
#'   any one can be repeated alone.
#' @param cores The most CPU cores used at once. With two or more, datasets
#'   are fitted in up to \code{cores} worker sessions, one core each.
#'
#' @return A \code{ctPower} object, a list of:
#' \describe{
#'   \item{summary}{One row per design, analysis and target: the true value,
#'   the number of datasets attempted, estimated and with an interval, bias,
#'   root mean squared error, sd of the estimates, mean interval width and
#'   interval coverage, with Monte Carlo standard errors. If a rule is
#'   given, also the datasets where it gave \code{TRUE} or \code{FALSE}, its
#'   successes and success rate with Monte Carlo standard error and 95\%
#'   Wilson interval, and \code{yield}, the successes over every dataset
#'   attempted.}
#'   \item{estimates}{One row per dataset, analysis and target: the estimate
#'   and 95\% interval, the true value, whether the interval covers it, the
#'   rule's result, and a note where any of these is missing.}
#'   \item{fits}{One row per dataset and analysis: the seeds, status, seconds,
#'   convergence, warnings and any error.}
#'   \item{settings}{The call, package and Julia versions, models, values,
#'   designs, targets, rules, true values, fit arguments and seeds.}
#' }
#' \code{summary()} returns the summary table.
#'
#' @details The estimate is the median, the \code{50\%} column of
#' \code{summary(fit)}, and the interval its \code{2.5\%} and \code{97.5\%}
#' columns. Bias and RMSE are over the datasets with an estimate, and coverage
#' over those with an interval. Fits that warn are kept. A rule's success rate
#' is out of the datasets where it gave \code{TRUE} or \code{FALSE}. The yield
#' also counts datasets that failed to generate or fit, and those where the
#' rule gave \code{NA}.
#'
#' Changing \code{cores}, the targets or the rules leaves every dataset as it
#' was, and so does adding designs or analyses after the existing ones. To
#' repeat one dataset, call \code{set.seed(data_seed)} with R's default random
#' number generator and then \code{ctGenerate} with the model, values and
#' design. Its fit is repeated by \code{set.seed(fit_seed)} and then
#' \code{ctFit}. Fits on more than one core can differ in their last digits
#' between runs.
#'
#' To see how often a rule succeeds when an effect is absent, run it again
#' with that effect's generating value at zero.
#'
#' Given a fit as \code{model}, the data are generated at the fit's
#' estimates with the subjects, times, predictor values and missing
#' observations of the data it was fitted to, so the summary shows how often
#' each interval of a fit like it covers the generating value.
#' @examples
#' \dontrun{
#' model <- ctModel(type = 'ct', manifestNames = 'Y1', latentNames = 'eta1',
#'   LAMBDA = matrix(1), MANIFESTMEANS = matrix(0), TIpredNames = 'TI1',
#'   tipredDefault = FALSE, CINT = matrix('cint||TRUE||TI1'))
#' values <- list(popmeans = c(drift_eta1 = -0.5, cint = 1),
#'   popsd = c(cint = 0.5), tipreds = c(tip_TI1_cint = 0.3))
#' power <- ctPower(model,
#'   designs = list(short = list(n = 50, Tpoints = 10),
#'     long = list(n = 50, Tpoints = 30)),
#'   values = values,
#'   targets = c(effect = 'tip_TI1_cint', spread = 'popsd_cint'),
#'   rule = list(effect = function(x) x$lower > 0),
#'   reps = 100, cores = 4)
#' summary(power)
#'
#' # Do the Hessian and bootstrap intervals of a fit cover as often as they
#' # say? 100 datasets like ctsemtestdat, generated at the fit's estimates.
#' fit <- ctFit(ctsemtestdat, ctModel(type = 'ct', manifestNames = c('Y1', 'Y2'),
#'   latentNames = c('eta1', 'eta2'), LAMBDA = diag(2)))
#' check <- ctPower(fit,
#'   fitArgs = list(
#'     hessian = list(),
#'     bootstrap = list(optimcontrol = list(uncertainty = 'bootstrap'))),
#'   reps = 100, cores = 4)
#' summary(check)
#' }
#' @export
ctPower <- function(model, designs, values = NULL, targets = NULL, rule = NULL,
  truth = NULL, fitArgs = list(fit = list()), reps = 100, seed = 1L,
  cores = getOption("mc.cores", 2L)) {
  call <- match.call()
  # The caller's random stream is theirs: every dataset and fit below sets
  # its own seed, and the generator and stream are put back afterwards.
  kind <- RNGkind()
  stream <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(.ctPowerRestoreStream(kind, stream), add = TRUE)
  if (inherits(model, c("ctStanFit", "ctJuliaFit"))) {
    fit <- model
    model <- .ctFitBaseModel(fit)
    if (is.null(model)) stop("This fit does not carry the model it was built ",
      "from. Pass the model, and the values to generate at.", call. = FALSE)
    if (is.null(values)) values <- .ctFitGenerateValues(fit)
    if (missing(designs)) designs <- list(data = .ctFitLongData(fit))
  }
  if (!inherits(model, "ctStanModel")) stop("model must be a ctModel or a fit.",
    call. = FALSE)
  reps <- suppressWarnings(as.integer(reps)[1L])
  if (is.na(reps) || reps < 1L) stop("reps must be a positive whole number.",
    call. = FALSE)
  seed <- suppressWarnings(as.numeric(seed)[1L])
  if (!is.finite(seed)) stop("seed must be a number.", call. = FALSE)
  cores <- suppressWarnings(as.integer(cores)[1L])
  if (is.na(cores) || cores < 1L) cores <- 1L

  designs <- .ctPowerDesigns(model, designs)
  analyses <- .ctPowerAnalyses(model, fitArgs)
  parsed <- .ctPowerTargets(targets)
  if (!is.null(truth)) {
    if (!is.numeric(truth) || is.null(names(truth)) || any(!nzchar(names(truth))))
      stop("truth must be a named numeric vector.", call. = FALSE)
  }
  # An analysis of another model has no computed truth, so its targets and
  # their values must all be given before anything is generated.
  other <- names(analyses)[!vapply(analyses, `[[`, logical(1L), "generating")]
  if (length(other)) {
    if (is.null(parsed)) stop("The analys", if (length(other) > 1L) "es " else
      "is ", paste(other, collapse = ", "), " fit", if (length(other) == 1L) "s",
      " another model than the one generating the data, so give targets and ",
      "their true values in truth.", call. = FALSE)
    missing <- setdiff(names(parsed), names(truth))
    if (length(missing)) stop("truth needs a value for ", paste(missing,
      collapse = ", "), ", because the analys", if (length(other) > 1L) "es " else
      "is ", paste(other, collapse = ", "), " fit", if (length(other) == 1L) "s",
      " another model than the one generating the data.", call. = FALSE)
  }
  if (!is.null(parsed)) {
    unknown <- setdiff(names(truth), names(parsed))
    if (length(unknown)) stop("truth names ", paste(unknown, collapse = ", "),
      ", which ", if (length(unknown) > 1L) "are not targets." else
        "is not a target.", call. = FALSE)
  }
  rules <- .ctPowerRules(rule, if (is.null(parsed)) NULL else names(parsed))

  # True values: a fit of the generating model, moved to the generating
  # values, read the way each replicate's fit is read. This also puts in the
  # values ctGenerate fills in, such as a sd left at its prior's centre.
  message("Computing true values at the generating values.")
  truthfit <- .ctPowerTruthFit(model, values, designs[[1L]], seed, cores)
  if (is.null(parsed)) {
    parsed <- .ctPowerDefaultTargets(truthfit$summary)
    rules <- .ctPowerRules(rule, names(parsed))
    unknown <- setdiff(names(truth), names(parsed))
    if (length(unknown)) stop("truth names ", paste(unknown, collapse = ", "),
      ", which ", if (length(unknown) > 1L) "are not targets." else
        "is not a target.", call. = FALSE)
  }
  matrices <- .ctPowerNeedsMatrices(parsed)
  if (matrices) truthfit$summary <- suppressMessages(suppressWarnings(
    .ctPowerSummary(truthfit$fit, TRUE)))
  computed <- .ctPowerExtract(truthfit$fit, truthfit$summary, parsed, point = TRUE)
  # A row the generating model's summary lacks is a misspelling wherever an
  # analysis fits that model, and would be missing from every fit.
  if (any(vapply(analyses, `[[`, logical(1L), "generating"))) {
    unknown <- names(parsed)[computed$note == "not in this fit's summary"]
    if (length(unknown)) {
      rows <- .ctPowerRows(truthfit$summary)$name
      stop("Target", if (length(unknown) > 1L) "s", " ", paste(unknown,
        collapse = ", "), if (length(unknown) > 1L) " are not rows" else
        " is not a row", " of summary(fit). Its rows include ",
        paste(utils::head(rows[!grepl("[", rows, fixed = TRUE)], 12L),
          collapse = ", "), ", and matrix cells such as DRIFT[1,1].",
        call. = FALSE)
    }
  }
  truthtable <- do.call(rbind, lapply(names(analyses), function(a) {
    given <- if (is.null(truth)) rep(NA_real_, length(parsed)) else
      unname(truth[names(parsed)])
    from <- ifelse(!is.na(given), "given",
      if (analyses[[a]]$generating) "computed" else "missing")
    value <- ifelse(!is.na(given), given,
      if (analyses[[a]]$generating) computed$estimate else NA_real_)
    data.frame(analysis = a, target = names(parsed), truth = value,
      source = from, note = ifelse(from == "computed", computed$note, ""),
      stringsAsFactors = FALSE)
  }))
  absent <- truthtable$source == "computed" & !is.finite(truthtable$truth)
  if (any(absent)) warning("No true value for ", paste(unique(paste0(
    truthtable$target[absent], " (", truthtable$note[absent], ")")),
    collapse = ", "), "; give one in truth for bias and coverage.", call. = FALSE)

  jobs <- list()
  for (d in seq_along(designs)) for (r in seq_len(reps)) {
    jobs[[length(jobs) + 1L]] <- list(design = names(designs)[d], replicate = r,
      dataseed = .ctPowerSeed(seed, d, r, 0L),
      fitseeds = vapply(seq_along(analyses), function(a)
        .ctPowerSeed(seed, d, r, a), numeric(1L)),
      model = model, values = values, generate = designs[[d]],
      analyses = lapply(analyses, `[[`, "args"), targets = parsed,
      matrices = matrices, cores = 1L)
  }

  nfits <- length(jobs) * length(analyses)
  results <- NULL
  workers <- 0L
  # Separate fits go to separate processes, each on one core, as ctLOO's
  # folds do; the pool is warmed on the generating model's fit.
  if (cores >= 2L && length(jobs) >= 2L) {
    workers <- min(cores, length(jobs))
    message(nfits, " fits in ", workers, " worker sessions.")
    results <- .ctBackendWorkerMap(truthfit$fit, jobs, ".ctPowerJob",
      workers = workers, values = truthfit$fit$estimate$raw)
    if (is.null(results)) {
      workers <- 0L
      message("The worker sessions could not be used, so the fits run one at ",
        "a time in this session.")
    }
  } else message(nfits, " fits in this session.")
  if (is.null(results)) {
    results <- lapply(seq_along(jobs), function(i) {
      job <- jobs[[i]]
      job$cores <- cores
      if (job$replicate == 1L) message("Design ", job$design, ".")
      .ctPowerJob(job)
    })
  }

  fits <- do.call(rbind, lapply(results, `[[`, "fits"))
  estimates <- do.call(rbind, lapply(results, `[[`, "estimates"))
  rownames(fits) <- rownames(estimates) <- NULL
  estimates <- .ctPowerJudge(estimates, truthtable, rules)

  out <- list(
    summary = .ctPowerSummarise(estimates, rules),
    estimates = estimates,
    fits = fits,
    settings = list(call = call,
      ctsem = as.character(utils::packageVersion("ctsem")),
      julia = tryCatch(ctJuliaStatus()$julia, error = function(e) NA_character_),
      engine = tryCatch(.ctJuliaEngineVersion(), error = function(e) NA_character_),
      model = model, values = values, designs = designs,
      targets = parsed, rules = vapply(rules, .ctPowerLabel, character(1L)),
      truth = truthtable[, c("analysis", "target", "truth", "source")],
      fitArgs = lapply(analyses, `[[`, "args"), reps = reps, seed = seed,
      rng = "Mersenne-Twister, Inversion, Rejection",
      cores = cores, workers = workers))
  class(out) <- "ctPower"
  failed <- sum(fits$status != "fitted")
  if (failed) message(failed, " of ", nrow(fits), " fits did not give ",
    "estimates; see $fits.")
  out
}

#' @rdname ctPower
#' @param object A \code{ctPower} object.
#' @param ... Not used.
#' @export
summary.ctPower <- function(object, ...) object$summary

#' @rdname ctPower
#' @param x A \code{ctPower} object.
#' @param digits Significant digits to print.
#' @export
print.ctPower <- function(x, digits = 3, ...) {
  s <- x$settings
  fitted <- sum(x$fits$status == "fitted")
  cat("ctPower:", length(s$designs), if (length(s$designs) == 1L) "design," else
    "designs,", length(s$fitArgs), if (length(s$fitArgs) == 1L) "analysis," else
    "analyses,", s$reps, "datasets per design;", fitted, "of", nrow(x$fits),
    "fits gave estimates.\n\n")
  # The columns a reader compares designs by; summary() has the rest.
  shown <- intersect(c("design", "analysis", "target", "truth", "estimated",
    "bias", "rmse", "coverage", "rate", "rate_lower", "rate_upper"),
    names(x$summary))
  tab <- x$summary[, shown, drop = FALSE]
  numeric <- vapply(tab, is.numeric, logical(1L))
  tab[numeric] <- lapply(tab[numeric], signif, digits = digits)
  print(tab, row.names = FALSE)
  if (length(s$rules)) {
    cat("\nRules:\n")
    for (nm in names(s$rules)) cat(" ", nm, ":", s$rules[[nm]], "\n")
  }
  invisible(x)
}

# A seed for one stream of one dataset: the run's seed, the design's and the
# dataset's position, and the stream (0 generates, a fits analysis a). Built
# from those alone, so adding designs, analyses or replicates after the
# existing ones, or running them in another order or process, gives every
# existing dataset and fit the same seed. R scrambles a seed before using it,
# so neighbouring integers give unrelated streams.
#' @keywords internal
.ctPowerSeed <- function(seed, design, replicate, stream) {
  h <- 0
  for (v in c(seed, design, replicate, stream)) h <- (h * 1000003 + v) %% 2147483629
  as.integer(h)
}

# Every stream is Mersenne-Twister with inversion, whatever the session or a
# worker uses: future gives workers L'Ecuyer streams, and set.seed() under
# those would generate other data from the same seed.
#' @keywords internal
.ctPowerSetSeed <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
    sample.kind = "Rejection")
}

# The caller's generator and stream, put back.
#' @keywords internal
.ctPowerRestoreStream <- function(kind, stream) {
  do.call(RNGkind, as.list(kind))
  if (is.null(stream)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", stream, envir = globalenv())
  invisible(NULL)
}

# The designs, checked: each a list of ctGenerate's design arguments or a
# data frame for its datastruct.
#' @keywords internal
.ctPowerDesigns <- function(model, designs) {
  if (is.data.frame(designs) || !is.list(designs) || !length(designs) ||
      is.null(names(designs)) || any(!nzchar(names(designs))) ||
      anyDuplicated(names(designs))) {
    stop("designs must be a named list of designs, such as list(small = ",
      "list(n = 20, Tpoints = 10), large = list(n = 100, Tpoints = 10)).",
      call. = FALSE)
  }
  allowed <- c("n", "n.subjects", "Tpoints", "dtmean", "logdtsd", "dtmat", "burnin")
  for (nm in names(designs)) {
    d <- designs[[nm]]
    if (is.data.frame(d)) {
      # ctGenerate's own check of a datastruct, before anything is fitted.
      .ctGenerateDesign(model, d, quiet = TRUE)
      next
    }
    if (!is.list(d) || (length(d) && (is.null(names(d)) || any(!nzchar(names(d))))))
      stop("Design ", nm, " must be a named list of ctGenerate arguments or ",
        "a data frame.", call. = FALSE)
    bad <- setdiff(names(d), allowed)
    if (length(bad)) stop("Design ", nm, " gives ", paste(bad, collapse = ", "),
      ". A design may give ", paste(allowed, collapse = ", "), ", or be a ",
      "data frame of the subjects, times and observations to generate.",
      call. = FALSE)
  }
  designs
}

# The analyses: a named list of ctFit argument lists. Each is marked by
# whether it fits the generating model, which is what lets its targets'
# true values be computed.
#' @keywords internal
.ctPowerAnalyses <- function(model, fitArgs) {
  example <- "fitArgs must be a named list of analyses, each a list of ctFit arguments, such as list(fit = list()) or list(laplace = list(), sampled = list(sample = TRUE))."
  if (!is.list(fitArgs) || !length(fitArgs) || is.null(names(fitArgs)) ||
      any(!nzchar(names(fitArgs))) || anyDuplicated(names(fitArgs)) ||
      !all(vapply(fitArgs, is.list, logical(1L))) ||
      any(names(fitArgs) %in% c(setdiff(names(formals(ctFit)), "fit"),
        .ctFitOldArgs))) {
    stop(example, call. = FALSE)
  }
  out <- lapply(names(fitArgs), function(a) {
    args <- fitArgs[[a]]
    if (length(args) && (is.null(names(args)) || any(!nzchar(names(args)))))
      stop("Analysis ", a, ": every ctFit argument must be named.", call. = FALSE)
    refused <- intersect(names(args), c("datalong", "cores", "fit"))
    if (length(refused)) stop("Analysis ", a, " gives ", paste(refused,
      collapse = ", "), ". ctPower supplies the data and sets each fit's ",
      "cores from its own cores argument.", call. = FALSE)
    if (!is.null(args$model) && !inherits(args$model, "ctStanModel"))
      stop("Analysis ", a, ": model must be a ctModel.", call. = FALSE)
    list(args = args, generating = is.null(args$model) ||
      identical(args$model, model))
  })
  names(out) <- names(fitArgs)
  out
}

# The targets as one list: each a summary() row (`row`) or a function of the
# matrices with its ctCalcPerDraw arguments (`FUN`, `args`).
#' @keywords internal
.ctPowerTargets <- function(targets) {
  if (is.null(targets)) return(NULL)
  if (is.function(targets)) targets <- list(targets)
  if (!is.character(targets) && !is.list(targets))
    stop("targets must be a named character vector or list.", call. = FALSE)
  targets <- as.list(targets)
  labels <- names(targets)
  if (is.null(labels)) labels <- rep("", length(targets))
  out <- lapply(seq_along(targets), function(i) {
    t <- targets[[i]]
    if (is.character(t) && length(t) == 1L && nzchar(t)) {
      if (!nzchar(labels[i])) labels[i] <<- t
      return(list(row = t))
    }
    if (is.function(t)) t <- list(t)
    if (is.list(t) && length(t) && is.function(t[[1L]])) {
      if (!nzchar(labels[i])) stop("A target given as a function needs a name.",
        call. = FALSE)
      rest <- t[-1L]
      if (length(rest) && (is.null(names(rest)) || any(!nzchar(names(rest)))))
        stop("Target ", labels[i], ": the arguments after its function must be ",
          "named, as ctCalcPerDraw's are.", call. = FALSE)
      return(list(FUN = t[[1L]], args = rest))
    }
    stop("Target ", if (nzchar(labels[i])) labels[i] else i, " must be a ",
      "summary() row name, a function of the model's matrices, or a list of ",
      "such a function and ctCalcPerDraw arguments.", call. = FALSE)
  })
  if (anyDuplicated(labels)) stop("Target names must differ: ",
    paste(unique(labels[duplicated(labels)]), collapse = ", "), ".", call. = FALSE)
  names(out) <- labels
  out
}

# Rules by target: one function for all, or a named list.
#' @keywords internal
.ctPowerRules <- function(rule, targets) {
  if (is.null(rule)) return(list())
  if (is.function(rule)) {
    if (is.null(targets)) return(list(.all = rule))
    return(stats::setNames(rep(list(rule), length(targets)), targets))
  }
  if (!is.list(rule) || is.null(names(rule)) || any(!nzchar(names(rule))) ||
      !all(vapply(rule, is.function, logical(1L))))
    stop("rule must be a function, or a list of functions named by target.",
      call. = FALSE)
  if (!is.null(targets)) {
    unknown <- setdiff(names(rule), targets)
    if (length(unknown)) stop("rule names ", paste(unknown, collapse = ", "),
      ", which ", if (length(unknown) > 1L) "are not targets." else
        "is not a target.", call. = FALSE)
  }
  rule
}

#' @keywords internal
.ctPowerLabel <- function(rule) {
  paste(trimws(deparse(rule, width.cutoff = 500L)), collapse = " ")
}

#' @keywords internal
.ctPowerNeedsMatrices <- function(targets) {
  any(vapply(targets, function(t) !is.null(t$row) && grepl("[", t$row,
    fixed = TRUE), logical(1L)))
}

#' @keywords internal
.ctPowerSummary <- function(fit, matrices) {
  summary(fit, parmatrices = isTRUE(matrices), residualcov = FALSE,
    priorcheck = FALSE)
}

# The rows of a summary a target can name, with the point value (`50%`, or the
# one value where there is a single draw) and the 95% interval.
#' @keywords internal
.ctPowerRows <- function(s) {
  read <- function(tab, names) {
    if (is.null(tab) || !NROW(tab) || !length(names)) return(NULL)
    tab <- as.data.frame(tab, check.names = FALSE)
    column <- function(...) {
      for (nm in c(...)) if (nm %in% names(tab)) return(as.numeric(tab[[nm]]))
      rep(NA_real_, nrow(tab))
    }
    data.frame(name = names, estimate = column("50%", "mean", "Mean"),
      lower = column("2.5%"), upper = column("97.5%"), stringsAsFactors = FALSE)
  }
  tables <- names(s)[vapply(s, function(x) is.matrix(x) || is.data.frame(x),
    logical(1L))]
  out <- list(read(s$popmeans, rownames(s$popmeans)),
    read(s$tipreds, rownames(s$tipreds)))
  for (nm in tables) {
    level <- sub("^(popsd|rawpopcorr)\\.?", "", nm)
    suffix <- if (nzchar(level)) paste0(".", level) else ""
    if (grepl("^popsd(\\..+)?$", nm)) {
      out[[length(out) + 1L]] <- read(s[[nm]], paste0("popsd_", rownames(s[[nm]]),
        suffix))
    } else if (grepl("^rawpopcorr(\\..+)?$", nm)) {
      out[[length(out) + 1L]] <- read(s[[nm]], paste0(rownames(s[[nm]]), suffix))
    }
  }
  p <- s$parmatrices
  if (!is.null(p) && NROW(p)) out[[length(out) + 1L]] <- read(p,
    paste0(p$matrix, "[", p$row, ",", p$col, "]"))
  do.call(rbind, out)
}

# Every population mean and sd, random effect correlation and TI predictor
# effect of a summary, as targets.
#' @keywords internal
.ctPowerDefaultTargets <- function(s) {
  rows <- .ctPowerRows(s)
  rows <- rows[!grepl("[", rows$name, fixed = TRUE), , drop = FALSE]
  stats::setNames(lapply(rows$name, function(nm) list(row = nm)), rows$name)
}

# Each target's estimate, interval and a note on why any is missing, from one
# fit. `point`: the fit holds one draw, and its value is the estimate.
#' @keywords internal
.ctPowerExtract <- function(fit, s, targets, point = FALSE) {
  rows <- if (is.null(s)) NULL else tryCatch(.ctPowerRows(s),
    error = function(e) NULL)
  one <- function(t) {
    if (!is.null(t$row)) {
      if (is.null(rows)) return(list(NA_real_, NA_real_, NA_real_,
        "no summary"))
      hit <- which(rows$name == t$row)
      if (length(hit) > 1L) return(list(NA_real_, NA_real_, NA_real_,
        "names several summary rows"))
      if (!length(hit)) return(list(NA_real_, NA_real_, NA_real_,
        "not in this fit's summary"))
      # summary() gives some rows a median and no interval, such as a
      # population sd the data leave undetermined.
      note <- if (!point && is.finite(rows$estimate[hit]) &&
          !(is.finite(rows$lower[hit]) && is.finite(rows$upper[hit])))
        "no interval in summary(fit)" else ""
      return(list(rows$estimate[hit], rows$lower[hit], rows$upper[hit], note))
    }
    value <- tryCatch(suppressMessages(do.call(ctCalcPerDraw,
      c(list(fit, t$FUN), t$args))), error = function(e) e)
    if (inherits(value, "error")) return(list(NA_real_, NA_real_, NA_real_,
      paste("function failed:", conditionMessage(value))))
    if (prod(dim(value)[-1L]) != 1L) return(list(NA_real_, NA_real_, NA_real_,
      "function returned more than one number"))
    if (point) return(list(as.numeric(value)[1L], NA_real_, NA_real_, ""))
    st <- summary(value)
    list(as.numeric(st[["50%"]]), as.numeric(st[["2.5%"]]),
      as.numeric(st[["97.5%"]]), "")
  }
  values <- lapply(targets, one)
  data.frame(target = names(targets),
    estimate = vapply(values, `[[`, numeric(1L), 1L),
    lower = vapply(values, `[[`, numeric(1L), 2L),
    upper = vapply(values, `[[`, numeric(1L), 3L),
    note = vapply(values, `[[`, character(1L), 4L), stringsAsFactors = FALSE)
}

# A fit of the generating model holding the generating values as its estimate
# and only draw. The generation's own preparation gives the raw values, and a
# fit that stops at once lays them out as every fit of the model does.
#' @keywords internal
.ctPowerTruthFit <- function(model, values, design, seed, cores) {
  .ctPowerSetSeed(.ctPowerSeed(seed, 0, 0, 0))
  data <- .ctPowerGenerate(model, values, design, quiet = FALSE)
  prepared <- .ctGeneratePrepare(model, data, values = values, quiet = TRUE)
  raw <- prepared$raw
  names <- .ctBackendRawParameterNames(list(model_spec = prepared$handle),
    length(raw))
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, cores = cores,
    inits = raw, optimcontrol = list(estonly = TRUE, maxiter = 0L))))
  if (!identical(.ctFitRawParNames(fit), names)) stop("The generating model's ",
    "fit lays out its parameters differently from its generation, so true ",
    "values cannot be computed; give them in truth.", call. = FALSE)
  fit$estimate$raw <- raw
  fit$estimate$rawposterior <- matrix(raw, nrow = 1L,
    dimnames = list(NULL, names(fit$estimate$raw)))
  fit$transformedpars <- NULL
  fit$transformedpars <- .ctBackendConstrainCache(fit)
  list(fit = fit, summary = suppressMessages(suppressWarnings(
    .ctPowerSummary(fit, FALSE))))
}

#' @keywords internal
.ctPowerGenerate <- function(model, values, design, quiet = TRUE) {
  args <- if (is.data.frame(design)) list(datastruct = design) else design
  run <- function() do.call(ctGenerate, c(list(ctmodelobj = model,
    values = values, backend = "julia"), args))
  data <- if (quiet) suppressMessages(run()) else run()
  as.data.frame(data, stringsAsFactors = FALSE)
}

# One dataset: generated from its seed, fitted by each analysis from that
# analysis's seed, and each target read from each fit. Runs in a worker
# process or in this session; it catches its own failures, and leaves no
# objective behind in the Julia session.
#' @keywords internal
.ctPowerJob <- function(job) {
  # Each generation and fit caches its objective and layout, keyed by its
  # data; nothing reads them again, and over thousands of datasets they would
  # hold the session's memory.
  before <- .ctJuliaCacheKeys()
  on.exit(.ctJuliaCacheTrim(before), add = TRUE)

  analyses <- names(job$analyses)
  fitrow <- function(a, status, seconds = NA_real_, fit = NULL, warnings =
      character(), error = "") {
    data.frame(design = job$design, analysis = a, replicate = job$replicate,
      data_seed = job$dataseed, fit_seed = job$fitseeds[match(a, analyses)],
      status = status, seconds = seconds,
      converged = if (is.null(fit)) NA else isTRUE(fit[["optim"]][["converged"]]),
      certification = if (is.null(fit)) NA_character_ else {
        cert <- fit[["uncertainty"]][["certification"]][["status"]]
        if (is.character(cert) && length(cert) == 1L) cert else NA_character_
      },
      warnings = paste(unique(warnings), collapse = " | "), error = error,
      stringsAsFactors = FALSE)
  }
  empty <- function(a, note) data.frame(design = job$design, analysis = a,
    replicate = job$replicate, target = names(job$targets), estimate = NA_real_,
    lower = NA_real_, upper = NA_real_, note = note, stringsAsFactors = FALSE)

  .ctPowerSetSeed(job$dataseed)
  data <- tryCatch(.ctPowerGenerate(job$model, job$values, job$generate),
    error = function(e) e)
  if (inherits(data, "error")) {
    text <- conditionMessage(data)
    return(list(
      fits = do.call(rbind, lapply(analyses, fitrow, status = "generation failed",
        error = text)),
      estimates = do.call(rbind, lapply(analyses, empty, note = "generation failed"))))
  }

  fits <- list()
  estimates <- list()
  for (i in seq_along(analyses)) {
    a <- analyses[i]
    args <- job$analyses[[a]]
    model <- if (is.null(args$model)) job$model else args$model
    args$model <- NULL
    warnings <- character()
    .ctPowerSetSeed(job$fitseeds[i])
    start <- proc.time()[["elapsed"]]
    fit <- tryCatch(withCallingHandlers(
      suppressMessages(do.call(ctFit, c(list(datalong = data, model = model,
        cores = job$cores), args))),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - start
    if (inherits(fit, "error")) {
      fits[[i]] <- fitrow(a, "fit failed", seconds, warnings = warnings,
        error = conditionMessage(fit))
      estimates[[i]] <- empty(a, "fit failed")
      next
    }
    s <- tryCatch(withCallingHandlers(suppressMessages(
      .ctPowerSummary(fit, job$matrices)), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) e)
    if (inherits(s, "error")) {
      fits[[i]] <- fitrow(a, "summary failed", seconds, fit, warnings,
        conditionMessage(s))
      estimates[[i]] <- empty(a, "summary failed")
      next
    }
    fits[[i]] <- fitrow(a, "fitted", seconds, fit, warnings)
    found <- .ctPowerExtract(fit, s, job$targets)
    estimates[[i]] <- data.frame(design = job$design, analysis = a,
      replicate = job$replicate, found, stringsAsFactors = FALSE)[,
        c("design", "analysis", "replicate", "target", "estimate", "lower",
          "upper", "note")]
  }
  list(fits = do.call(rbind, fits), estimates = do.call(rbind, estimates))
}

# True values, coverage and each rule's result, added to the estimates.
#' @keywords internal
.ctPowerJudge <- function(estimates, truthtable, rules) {
  key <- paste(estimates$analysis, estimates$target, sep = "\r")
  truth <- truthtable$truth[match(key, paste(truthtable$analysis,
    truthtable$target, sep = "\r"))]
  estimates$truth <- truth
  estimates$covered <- ifelse(is.finite(estimates$lower) &
      is.finite(estimates$upper) & is.finite(truth),
    estimates$lower <= truth & truth <= estimates$upper, NA)
  estimates$success <- NA
  for (i in seq_len(nrow(estimates))) {
    rule <- rules[[estimates$target[i]]]
    if (is.null(rule)) next
    if (!is.finite(estimates$estimate[i]) && is.na(estimates$lower[i]) &&
        is.na(estimates$upper[i])) next
    x <- estimates[i, c("estimate", "lower", "upper", "truth")]
    rownames(x) <- NULL
    value <- tryCatch(rule(x), error = function(e) e)
    if (inherits(value, "error")) {
      estimates$note[i] <- .ctPowerNote(estimates$note[i],
        paste("rule failed:", conditionMessage(value)))
    } else if (!is.logical(value) || length(value) != 1L) {
      estimates$note[i] <- .ctPowerNote(estimates$note[i],
        "rule did not return one TRUE, FALSE or NA")
    } else estimates$success[i] <- value
  }
  estimates[, c("design", "analysis", "replicate", "target", "estimate",
    "lower", "upper", "truth", "covered", "success", "note")]
}

#' @keywords internal
.ctPowerNote <- function(note, add) {
  ifelse(nzchar(note), paste(note, add, sep = "; "), add)
}

# A 95% Wilson interval for `successes` out of `n`.
#' @keywords internal
.ctPowerWilson <- function(successes, n, z = stats::qnorm(0.975)) {
  if (!isTRUE(n > 0)) return(c(NA_real_, NA_real_))
  p <- successes / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(centre - half, centre + half)
}

# One row per design, analysis and target. Every rate's Monte Carlo standard
# error counts datasets, the unit that is replicated.
#' @keywords internal
.ctPowerSummarise <- function(estimates, rules) {
  groups <- unique(estimates[, c("design", "analysis", "target")])
  rows <- lapply(seq_len(nrow(groups)), function(g) {
    e <- estimates[estimates$design == groups$design[g] &
        estimates$analysis == groups$analysis[g] &
        estimates$target == groups$target[g], , drop = FALSE]
    truth <- e$truth[1L]
    finite <- is.finite(e$estimate)
    n <- sum(finite)
    error <- e$estimate[finite] - truth
    interval <- is.finite(e$lower) & is.finite(e$upper)
    covered <- e$covered[interval & !is.na(e$covered)]
    k <- length(covered)
    coverage <- if (k) mean(covered) else NA_real_
    out <- data.frame(design = groups$design[g], analysis = groups$analysis[g],
      target = groups$target[g], truth = truth, attempted = nrow(e),
      estimated = n,
      bias = if (n && is.finite(truth)) mean(error) else NA_real_,
      bias_se = if (n > 1L && is.finite(truth)) stats::sd(error) / sqrt(n) else NA_real_,
      rmse = if (n && is.finite(truth)) sqrt(mean(error^2)) else NA_real_,
      sd = if (n > 1L) stats::sd(e$estimate[finite]) else NA_real_,
      intervals = sum(interval),
      width = if (any(interval)) mean(e$upper[interval] - e$lower[interval]) else NA_real_,
      coverage = coverage,
      coverage_se = if (k) sqrt(coverage * (1 - coverage) / k) else NA_real_,
      stringsAsFactors = FALSE)
    if (length(rules)) {
      ruled <- !is.null(rules[[groups$target[g]]])
      judged <- e$success[!is.na(e$success)]
      m <- if (ruled) length(judged) else NA_integer_
      s <- if (ruled) sum(judged) else NA_integer_
      rate <- if (isTRUE(m > 0L)) s / m else NA_real_
      wilson <- if (isTRUE(m > 0L)) .ctPowerWilson(s, m) else c(NA_real_, NA_real_)
      out$evaluated <- m
      out$successes <- s
      out$rate <- rate
      out$rate_se <- if (isTRUE(m > 0L)) sqrt(rate * (1 - rate) / m) else NA_real_
      out$rate_lower <- wilson[1L]
      out$rate_upper <- wilson[2L]
      out$yield <- if (ruled) s / nrow(e) else NA_real_
    }
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# A fit's estimates as generating values: each population mean, sd and
# random effect correlation and TI predictor effect, at its median.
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
