# A Laplace fit's error by a quadrature independent of the fit's own checks.
#
# `intoverpop='laplace'` replaces each subject's integral over its random
# effects by a single Gaussian fitted at the mode. That is exact when the
# varying parameters have identity transforms and enter the state mean
# linearly, and it is not exact otherwise -- most visibly for a random effect on
# DRIFT, whose transform is `-log1p_exp`.
#
# The error matters because it is not constant. It grows with the population
# scale, so it tilts the profile in that direction and the maximum moves down.
# On a simulated 40-subject, 24-wave model with a random DRIFT, the Laplace
# profile peaks at a population sd of 0.67 where a nine-node adaptive
# Gauss-Hermite rule peaks at 0.89, against a generating 1.00 -- two thirds of
# the shortfall belongs to the approximation rather than to the data.
#
# The same quadrature that measures the error also corrects it, and to first
# order it does so without refitting: at the Laplace estimate the Laplace
# gradient is zero, so the quadrature objective's gradient there is the
# derivative of the *gap* between them, and one Newton step against the
# curvature already computed for the standard errors gives the shift. That
# costs `2 * npar` quadrature evaluations.
#
# What a user reads is the random-effects check every fit makes
# (`.ctLaplaceShiftCheck()`), which scores every unit at draws at any width,
# and the refined fit, `ctFitUncertainty(fit, intoverpop = 'quadrature')`. This
# was exported as `ctLaplaceCheck()` beside them until 2026-12-20, which left a
# user two checks of one thing (D02, CT-SEM/review/API-HELP-VIGNETTES-2026-12-11.md).
# It stays as the reference the tests and dev/optimbench compare those with: a
# product rule over every unit's effects, sharing neither the check's draws nor
# the refined fit's choice of units and rules.
#
# The rule is centred at each unit's mode and scaled by the curvature there,
# whose eigenvalues are floored at one, the prior's, so that its nodes stay
# within the prior where the likelihood is flat. It costs `nodes^k` filter
# passes a unit at `k` effects, and with nested levels recurses over them. The
# gap is against what the fit maximised, the Laplace objective or a variational
# fit's bound. `parameters` has one row a raw parameter: the step `delta`
# towards the quadrature's maximum, and `delta_se` the same in standard errors.
# On a refined fit (`at` 'corrected') that is a further step from its estimate.
# `dropped_directions` counts the directions the data do not identify, along
# which no step is taken.
.ctLaplaceQuadratureGap <- function(fit, nodes = 5L, correction = TRUE,
  step = 1e-3, cores = getOption("mc.cores", 2L)) {

  stopifnot(inherits(fit, "ctJuliaFit"), !is.null(fit$model_spec$laplace))
  est <- as.numeric(fit$estimate$raw)
  module <- .ctJuliaModule(fit$model_spec$project)
  # The objective the fit maximised: the quadrature integrates the deviations
  # its filter integrates exactly at every node, and spans only the rest.
  objective <- .ctJuliaObjective(fit)
  if (!is.null(cores)) {
    previous <- .ctBackendSetMaxChunks(max(1L, cores))
    on.exit(.ctBackendRestoreMaxChunks(previous), add = TRUE)
  }
  nsubjects <- length(fit$model_spec$subject_starts)
  hessian <- fit$uncertainty$hessian
  do_correction <- isTRUE(correction) && !is.null(hessian)

  # A fit the refinement already moved is not at a Laplace optimum, so
  # the gap gradient alone is not the quadrature objective's gradient there:
  # the Laplace gradient is added, and `delta` is a further step from the
  # corrected point rather than the step the fit has already taken. The metric
  # is still the fit's Hessian, which is at the Laplace optimum.
  corrected <- .ctLaplaceIsCorrected(fit)

  if (do_correction) {
    # `ctsem_laplace_correction` makes the quadrature and the Laplace
    # evaluation itself and returns both, along with their difference.
    result <- .ctJuliaGet(module$ctsem_laplace_correction(
      objective, .ctJuliaNumericVector(est),
      .ctJuliaPut(as.matrix(hessian)),
      nodes = as.integer(nodes), step = as.numeric(step),
      laplace_gradient = corrected))
    quadrature <- as.numeric(result$quadrature)
    laplacevalue <- as.numeric(result$laplace)
    gap <- as.numeric(result$gap)
    # The step on the directions the fit identifies, with the fit's own
    # identifiability rules, so that `dropped_directions` and `nweak` count
    # the same directions. See `.ctLaplaceIdentifiedStep()`.
    identified <- .ctLaplaceIdentifiedStep(hessian,
      as.numeric(result$gap_gradient),
      screen = fit$uncertainty$details$flatdirections)
  } else {
    quadrature <- .ctBackendJuliaValue(module$ctsem_laplace_quadrature(
      objective, .ctJuliaNumericVector(est), nodes = as.integer(nodes))$value)
    laplacevalue <- .ctBackendJuliaValue(module$ctsem_laplace_evaluate(
      objective, .ctJuliaNumericVector(est), gradient = FALSE)$value)
    gap <- quadrature - laplacevalue
  }

  out <- list(gap = gap, quadrature = quadrature, laplace = laplacevalue,
    approximation = if (.ctBackendVariational(fit$model_spec)) "variational" else
      "laplace",
    gap_per_subject = gap / max(1L, nsubjects),
    nodes = as.integer(nodes), nsubjects = nsubjects,
    at = if (corrected) "corrected" else "laplace")
  if (!do_correction) return(out)
  se <- sqrt(abs(diag(as.matrix(fit$estimate$cov))))
  delta <- identified$delta
  out$parameters <- data.frame(
    parameter = .ctBackendRawParameterNames(fit, length(est)),
    estimate = est, delta = delta, corrected = est + delta,
    se = se, delta_se = ifelse(se > 0, delta / se, NA_real_),
    stringsAsFactors = FALSE)
  out$gap_gradient <- as.numeric(result$gap_gradient)
  out$dropped_directions <- identified$dropped
  out
}

# The first-order correction's step on the directions the fit identifies.
#
# The engine solves `-H \ gap` along every direction the information matrix
# does not drop at `sqrt(eps)` of its largest eigenvalue. The identifiability
# report drops more -- a direction whose curvature is not positive, and one the
# likelihood was measured flat along even though its curvature has not decayed
# -- and the two counts were compared by a test that failed as soon as the
# report learned to ask the likelihood. So the step is taken here, on the
# complement of the directions `.ctBackendIdentifiability()` names from the
# same Hessian and the same flat-direction screen, and `dropped` is their
# number: `nweak` by construction.
.ctLaplaceIdentifiedStep <- function(hessian, gradient, screen = NULL,
  rtol = 1e-8) {
  hessian <- as.matrix(hessian)
  n <- nrow(hessian)
  report <- .ctBackendIdentifiability(hessian, screen = screen, rtol = rtol,
    vectors = TRUE)
  information <- -(hessian + t(hessian)) / 2
  projector <- diag(n)
  if (length(report$directions)) {
    flat <- do.call(cbind, lapply(report$directions, `[[`, "vector"))
    decomposition <- qr(flat)
    q <- qr.Q(decomposition)[, seq_len(decomposition$rank), drop = FALSE]
    projector <- projector - q %*% t(q)
  }
  kept <- projector %*% information %*% projector
  e <- eigen((kept + t(kept)) / 2, symmetric = TRUE)
  scale <- max(abs(e$values))
  keep <- if (is.finite(scale) && scale > 0) e$values > rtol * scale else
    rep(FALSE, n)
  v <- e$vectors[, keep, drop = FALSE]
  delta <- if (any(keep)) as.numeric(v %*% ((t(v) %*% (projector %*% gradient)) /
    e$values[keep])) else rep(0, n)
  list(delta = delta, dropped = as.integer(n - sum(keep)),
    nweak = as.integer(report$nweak))
}

# A name for every element of the raw (unconstrained) parameter vector.
#
# These names are what a user is shown when something has to point at one raw
# coordinate: the identifiability warning and `fit$identifiability`,
# `ctIdentify()`, the Laplace correction table, `ctReport()`'s profile
# component, the column names of `fit$estimate$rawposterior`. So the whole
# vector has to be namable, not most of it: a positional `raw[17]` in that
# list says nothing about which part of the model is involved, which is the
# one thing the reader needs.
#
# `.ctJuliaCheckLayout()` (R/ctJuliaBackend.R) enumerates the blocks the raw
# vector is made of, and they tile `1:npar`. Every block therefore has a name
# here, spelled to match what the same quantity is called elsewhere:
#
#   model parameters              the cell's own name         drift_eta2_eta1
#   population scales             popsd_<parameter>           popsd_drift_eta1
#   population correlations       rawcor_<par>__<par>         rawcor_a__b
#   TI-predictor coefficients     rawtipredeffect_<par>_<ti>  as stan's
#                                                             ctFitgetparnamesfromraw()
#   sampled TI-predictor values   tipredvalue_<ti>_<subject>
#
# Two of those need the spec rather than the parameter table. The augmented
# route (`intoverpop='augmented'`) keeps its population scales and correlations
# *in* the table, under internal cell names (`julia_popcov_3_3`), so they are
# relabelled from `random_effects` to the same `popsd_`/`rawcor_` spelling the
# Laplace route uses -- one conceptual parameter, one name, whichever route
# produced it. TI-predictor coefficients and sampled TI-predictor values are
# not matrix cells at all and appear only on the spec.
#
# A leftover `raw[i]` is therefore a block nobody named rather than a name, and
# is reported as such: see `.ctBackendReportUnnamedParameters()` below.
.ctBackendRawParameterNames <- function(fit, npar) {
  names <- paste0("raw[", seq_len(npar), "]")
  spec <- fit$model_spec
  table <- spec$parameter_table
  if (!is.null(table) && nrow(table)) {
    table <- as.data.frame(table, stringsAsFactors = FALSE)
    own <- .ctBackendOwnRows(table[!is.na(table$parnumber) & table$parnumber > 0, , drop = FALSE])
    number <- as.integer(own$parnumber)
    label <- .ctBackendParamLabel(own$param, number)
    keep <- number <= npar
    names[number[keep]] <- label[keep]
  }

  # The augmented route's population scales and correlations, which the loop
  # above just labelled with their internal cell names.
  effects <- spec$random_effects
  if (!is.null(effects) && length(effects) && nrow(effects)) {
    index <- as.integer(effects$parameter)
    label <- ifelse(effects$type %in% "correlation",
      paste0("rawcor_", as.character(effects$param)),
      paste0("popsd_", as.character(effects$param)))
    keep <- !is.na(index) & index >= 1L & index <= npar & !is.na(effects$param)
    names[index[keep]] <- label[keep]
  }

  laplace <- spec$laplace
  if (!is.null(laplace)) {
    for (level in laplace$levels) {
      varying <- as.character(level$param)
      suffix <- if (length(laplace$levels) > 1L) paste0(".", level$name) else ""
      sd_index <- as.integer(level$sd_index)
      if (length(sd_index) && length(varying) == length(sd_index)) {
        # Zero is a stated value with no raw position.
        free <- sd_index > 0L
        names[sd_index[free]] <- paste0("popsd_", varying[free], suffix)
      }
      # A reduced level has loadings instead, and they are neither a spread
      # nor a correlation: `poploading_<parameter>_<dimension>`. Naming them
      # `popsd_` because they sit where the scales used to would be the kind
      # of plausible mislabelling that survives review.
      load_index <- as.integer(level$load_index)
      if (length(load_index) && length(varying)) {
        # The triangle, or the level's blocks (`.ctJuliaLoadingEntries()`).
        entries <- .ctJuliaLoadingEntries(level)
        names[load_index] <- paste0("poploading_", varying[entries$row],
          "_dim", entries$col, suffix)
      }
      # Own variances (`popunique`): an sd, but only the effect's own part of
      # it, so not `popsd_`.
      unique_index <- as.integer(level$unique_index)
      if (length(unique_index) == length(varying)) {
        own <- unique_index > 0L
        names[unique_index[own]] <- paste0("popunique_", varying[own], suffix)
      }
      cor_index <- as.integer(level$cor_index)
      if (length(cor_index) && length(varying) > 1L) {
        pairs <- which(lower.tri(matrix(0, length(varying), length(varying))),
          arr.ind = TRUE)
        pairs <- pairs[order(pairs[, "col"], pairs[, "row"]), , drop = FALSE]
        n <- min(nrow(pairs), length(cor_index))
        # Two underscores between the pair, as `summary()`'s `rawpopcorr`
        # column names use: parameter names contain single underscores
        # themselves (`drift_eta2_eta1`), so a single one does not say where
        # the first name stops.
        free <- which(cor_index[seq_len(n)] > 0L)
        names[cor_index[free]] <- paste0("rawcor_",
          varying[pairs[free, "row"]], "__", varying[pairs[free, "col"]],
          suffix)
      }
    }
  }

  # TI-predictor coefficients, named after the parameter they act on and the
  # predictor they carry -- the same pair, in the same order, that the stan
  # path's `ctFitgetparnamesfromraw()` spells `rawtipredeffect_<par>_<ti>`.
  # Named last of the three parameter blocks because the target parameter's own
  # name has to be resolved first.
  tipred_names <- spec$TIpredNames
  if (is.null(tipred_names)) tipred_names <- spec$model$TIpredNames
  ti_effects <- spec$ti_effects
  if (!is.null(ti_effects) && length(ti_effects) && nrow(ti_effects)) {
    index <- as.integer(ti_effects$coefficient)
    target <- as.integer(ti_effects$parameter)
    predictor <- .ctBackendPredictorLabel(tipred_names, ti_effects$predictor)
    # A target may be a stated population mean (R/ctFixedPopMeans.R), past
    # the free parameters and named by its parameter.
    targets <- c(names, as.character(spec$anchors$param))
    keep <- !is.na(index) & index >= 1L & index <= npar &
      !is.na(target) & target >= 1L & target <= length(targets)
    names[index[keep]] <- paste0("rawtipredeffect_", targets[target[keep]], "_",
      predictor[keep])
  }

  # Sampled values for missing TI-predictor cells: one parameter per cell, so
  # the name says which subject's which predictor. The subject label is the
  # user's own id where the spec still carries the data (`ti_missing$subject`
  # indexes subjects in first-appearance order, as `.ctJuliaTIDataAllowMissing()` builds
  # them), and the position otherwise.
  ti_missing <- spec$ti_missing
  if (!is.null(ti_missing) && length(ti_missing) && nrow(ti_missing)) {
    index <- as.integer(ti_missing$parameter)
    predictor <- .ctBackendPredictorLabel(tipred_names, ti_missing$predictor)
    subject <- .ctBackendSubjectLabel(fit, ti_missing$subject)
    keep <- !is.na(index) & index >= 1L & index <= npar
    names[index[keep]] <- paste0("tipredvalue_", predictor[keep], "_",
      subject[keep])
  }

  .ctBackendReportUnnamedParameters(names, spec)
  names
}

# A predictor's own name, or its position when the spec carries no name for it.
.ctBackendPredictorLabel <- function(tipred_names, predictor) {
  predictor <- as.integer(predictor)
  label <- if (is.null(tipred_names)) rep(NA_character_, length(predictor)) else
    as.character(tipred_names)[predictor]
  ifelse(is.na(label) | !nzchar(label), paste0("TI", predictor), label)
}

# The subject id a raw-vector index belongs to, as the user wrote it.
#
# `.ctFitIdMap()` (R/ctBackendKalman.R) is the position-to-original-id mapping
# every other user-facing report speaks through, so the name here says the same
# id the rest of the output does. It needs the long data frame, which a fit
# carries on its spec and a *prepared* spec does not -- `ctFit()` overwrites
# the top-level `$data` of what it returns with the prepared standata -- so the
# position is the fallback, spelled so it cannot be mistaken for an id.
.ctBackendSubjectLabel <- function(fit, subject) {
  subject <- as.integer(subject)
  map <- try(.ctFitIdMap(fit), silent = TRUE)
  label <- if (inherits(map, "try-error") || !is.data.frame(map) || !nrow(map)) {
    rep(NA_character_, length(subject))
  } else as.character(map$original)[match(subject, map$new)]
  ifelse(is.na(label), paste0("subject", subject), label)
}

# Say so when a raw index had no name to give.
#
# `raw[17]` is a defensible last resort, but it is not a name, and shipping it
# inside a list of names reads as one. The blocks above cover every block
# `.ctJuliaCheckLayout()` knows about, so a gap here means the raw vector grew
# a block that nobody taught this function to name -- a developer's problem,
# and one that otherwise reaches a user as an unreadable identifiability
# warning. Reported only when the spec is complete enough to have been
# namable: a fit restored without its parameter table has no gap, it has no
# spec.
.ctBackendReportUnnamedParameters <- function(names, spec) {
  table <- spec$parameter_table
  if (is.null(table) || !nrow(table)) return(invisible(NULL))
  unnamed <- which(startsWith(names, "raw["))
  if (!length(unnamed)) return(invisible(NULL))
  warning("Raw parameter ", paste(unnamed, collapse = ", "),
    " could not be named, and is reported by position. This is a gap in ",
    "ctsem's parameter naming rather than a problem with the model; please ",
    "report it.", call. = FALSE)
  invisible(NULL)
}
