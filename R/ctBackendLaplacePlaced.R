# The refined fit with its flagged units' rules placed at every evaluation
# (`laplace_placed.jl`): `ctsem_laplace_placed_optimize` climbs the placed
# objective from the Laplace estimate, L-BFGS and then the Newton finish on
# the Laplace Hessian corrected by products of the placed objective's Hessian
# (`ctsem_laplace_placed_curvature`), and the uncertainty is drawn on that same
# objective, whose gradient is its value's. Option B of
# review/SURVEY-quadrature-2026-10-30.md, which replaced the rounds
# (review/PLACED-rules-race-2026-10-30.md).

# The climb alone, shared by the fit and `ctLaplaceCheck(refine = TRUE)`: the
# placed objective `placed` from `est`, to the fit's certification tolerance
# `tol`. `hessian`, the fit's curvature at `est` where it has one, lets the
# engine size each lattice rule for the estimate before it climbs
# (`ctsem_laplace_placed_optimize`'s slope check). Returns the engine's result
# (`ctsem_optimize`'s, with `restarts`).
.ctLaplacePlacedClimb <- function(module, placed, est, tol, control, verbose = 0L,
  sink = NULL, certify = TRUE, hessian = NULL) {
  climb_sink <- if (is.null(sink)) NULL else function(text, kind = "update")
    sink(text, if (identical(kind, "done")) "update" else kind)
  args <- list(placed, .ctJuliaNumericVector(est),
    maxiter = as.integer(.ctJuliaOr(control$maxiter, 1000L)),
    gap_tol = as.numeric(tol), converge_tol = as.numeric(tol), newton = TRUE,
    certify = isTRUE(certify), lbfgs_pairs = "objective",
    progress = !is.null(climb_sink), progress_sink = climb_sink,
    progress_overwrite = .ctProgressOverwrite(verbose),
    progress_label = "Refined fit, rules placed",
    slope_bar = as.numeric(.ctJuliaOr(control$slope_bar,
      .ctLaplaceContinueDefaults$slope_bar)))
  # Sent only where there is one: an optional argument is left out rather
  # than sent empty.
  if (is.matrix(hessian) && length(hessian) == length(est)^2 && all(is.finite(hessian))) {
    args$hessian <- hessian
  }
  .ctJuliaGet(do.call(module$ctsem_laplace_placed_optimize, args))
}

# Called by `.ctLaplaceContinue()` once the continuation `cont` is placed at the
# estimate `est` and `record` describes that placement; `report` writes the
# quadrature log likelihood into the fit and `timed` the wall seconds by stage.
# `stay` moves nothing: the rules placed at the estimate, its Hessian and the
# uncertainty drawn there. The guard reads the one objective at the start and
# the end: a change past `guard` nats,
# or `guard_per_subject` a subject, reverts the run, and an end lower than the
# start by `value_tol` keeps the Laplace optimum. Returns the fit.
.ctLaplacePlacedRefine <- function(fit, module, cont, est, record, control, tol,
  stay, chunks, verbose, sink, method, uncertaintycontrol, report, timed) {
  get <- .ctJuliaGet
  num <- .ctJuliaNumericVector
  npar <- length(est)
  nsubjects <- length(fit$model_spec$subject_starts)
  started <- proc.time()[["elapsed"]]
  since <- function(from) proc.time()[["elapsed"]] - from
  stages <- c()
  placed <- module$ctsem_laplace_placed(cont)
  start <- get(module$ctsem_laplace_placed_evaluate(placed, num(est), gradient = FALSE))
  # What a fit reports at a point: every unit by quadrature, the flagged units
  # by their rules and the rest by the rule the screen would place for each
  # (`ctsem_laplace_placed_quadrature`), as the rounds reported theirs.
  quadrature_at <- function(at) {
    e <- get(module$ctsem_laplace_placed_quadrature(placed, num(at)))
    list(quadrature_units = as.numeric(e$unit_loglik), quadrature = as.numeric(e$value),
      quadrature_subjects = as.numeric(e$subject_loglik))
  }
  # What the screen left on Laplace and what it flagged, from the placement.
  after <- get(module$ctsem_laplace_continuation_info(cont))
  record$route <- "placed"
  record$flagged_units <- as.integer(after$flagged)[seq_len(after$nflagged)]
  record$bar <- as.numeric(after$bar)
  record$residual <- as.numeric(after$residual)
  # The objective's error where the fit reports, read from the placed rules
  # as they were there (`ctsem_laplace_placed_error`), set where the
  # quadrature is reported: a lattice rule's error moves with where it sits,
  # and the placement's was the Laplace estimate's.
  errorat <- after
  errorhere <- function() get(module$ctsem_laplace_placed_error(placed))
  accounted <- function(record) {
    record$error <- .ctLaplaceIntegrationError(errorat, record$optimiser$slope_sd)
    info <- get(module$ctsem_laplace_placed_info(placed))
    record$placed <- info
    record$evaluations <- c(values = as.integer(info$value_calls),
      gradients = as.integer(info$gradient_calls),
      placements = as.integer(after$recentres))
    record$engine_seconds <- c(values = as.numeric(info$seconds_values),
      gradients = as.numeric(info$seconds_gradients),
      placements = as.numeric(after$seconds_placements),
      hessian = as.numeric(info$seconds_hessian))
    record$seconds <- c(timed(), stages)
    record
  }
  x <- est
  hc <- NULL
  # Where the Hessian was formed: the finish's own point, within the reuse
  # distance of the estimate, or the estimate.
  hessian_at <- est
  if (!stay) {
    res <- .ctLaplacePlacedClimb(module, placed, est, tol, control, verbose, sink,
      hessian = .ctBackendStoredHessian(fit, est))
    stages["climb"] <- since(started)
    x <- as.numeric(res$minimizer)
    reuse <- .ctBackendHessianReuse(.ctBackendFitOptimcontrol(fit))
    hc <- as.numeric(res$hessian)
    hc <- if (length(hc) == npar^2 && all(is.finite(hc)) &&
        isTRUE(as.numeric(res$hessian_distance) <= reuse)) matrix(hc, npar, npar)
    # Formed away from the end and not negative definite there, it is formed
    # again at the end. The placed rules' curvature can turn faster than the
    # reuse distance allows for: on gN1 refined from a variational fit, the
    # smallest eigenvalue was +1.03 where the finish formed its Hessian and
    # -3.96 at the end, 0.015 se away, and two standard errors came out zero.
    formed <- as.numeric(res$hessian_evaluated_at)
    if (!is.null(hc) && length(formed) == npar && max(abs(formed - x)) > 0) {
      top <- eigen((hc + t(hc)) / 2, symmetric = TRUE, only.values = TRUE)$values
      if (isTRUE(top[1L] > 1e-8 * max(abs(top)))) hc <- NULL
    }
    hessian_at <- if (is.null(hc)) x else as.numeric(res$hessian_evaluated_at)
    record$optimiser <- list(iterations = as.integer(res$iterations),
      f_calls = as.integer(res$f_calls), g_calls = as.integer(res$g_calls),
      converged = isTRUE(res$converged), hessians = as.integer(res$newton_hessians),
      restarts = as.integer(res$restarts),
      raised = as.integer(.ctJuliaOr(res$raised, 0L)),
      multimodal = as.integer(.ctJuliaOr(res$multimodal, 0L)),
      slope_sd = as.numeric(.ctJuliaOr(res$slope_sd, NA_real_)))
    record$continuation <- if (isTRUE(res$converged)) "converged" else "stopped"
  }
  # The start read again on the rules the climb ended with: its choice at the
  # start and its raises change them, by up to two nats on gA14, and the start
  # read on the rules it began with then made a climb that gained read as one
  # that ended lower.
  if (!stay) {
    start <- get(module$ctsem_laplace_placed_evaluate(placed, num(est),
      gradient = FALSE))
  }
  final <- get(module$ctsem_laplace_placed_evaluate(placed, num(x), gradient = TRUE))
  change <- as.numeric(final$value) - as.numeric(start$value)
  limit <- max(control$guard, control$guard_per_subject * nsubjects)
  record$guard <- list(limit = limit, change = change,
    fired = !stay && (!is.finite(change) || abs(change) > limit))
  worse <- !stay && is.finite(change) && change < -as.numeric(control$value_tol)
  record$ended_lower <- worse
  if (isTRUE(record$guard$fired) || worse) {
    if (isTRUE(record$guard$fired)) {
      if (!is.null(sink)) sink("", "break")
      warning(sprintf(paste0("The refined fit moved the quadrature objective by ",
        "%.3g nats, which no approximation error of this size explains; the fit ",
        "keeps the Laplace optimum, and the rejected point is ",
        "fit$laplace$correction$rejected_estimate."), change), call. = FALSE)
      record$rejected_estimate <- x
      record$status <- "reverted"
    } else {
      record$status <- "no_gain"
    }
    record$applied <- FALSE
    q <- quadrature_at(est)
    errorat <- errorhere()
    record$loglik_quadrature <- sum(q$quadrature_units)
    record$logposterior_quadrature <- q$quadrature
    record$gap_reported <- q$quadrature - as.numeric(after$laplace)
    fit <- report(fit, q)
    fit$laplace$correction <- accounted(record)
    return(fit)
  }
  if (is.null(hc)) {
    if (!is.null(sink)) sink("Refined fit, rules placed: hessian", "update")
    hessian_started <- proc.time()[["elapsed"]]
    # Through the engine's progress line, as a fit's own Hessian reports:
    # each product is a placed gradient, and the full Hessian before it ran
    # for hours on a 600-parameter fit of 23,000 people with nothing printed.
    hessian_sink <- if (is.null(sink)) NULL else function(text, kind = "update")
      sink(text, if (identical(kind, "done")) "update" else kind)
    hc <- try(matrix(as.numeric(.ctBackendJuliaValue(
      module$ctsem_hessian_progress(placed, num(x),
        progress = !is.null(hessian_sink), progress_sink = hessian_sink,
        progress_overwrite = .ctProgressOverwrite(verbose),
        progress_label = "Refined fit, rules placed: hessian"))), npar, npar),
      silent = TRUE)
    if (inherits(hc, "try-error")) hc <- NULL
    stages["hessian"] <- since(hessian_started)
  }
  # A run asked to stay placed its rules at the estimate and moved nothing.
  record$status <- if (stay) "placed" else "continued"
  record$applied <- !stay
  se <- as.numeric(fit$estimate$se)
  delta <- x - est
  delta_se <- if (length(se) == npar) ifelse(se > 0, delta / se, NA_real_) else
    rep(NA_real_, npar)
  names(delta) <- names(delta_se) <- names(fit$estimate$se)
  record$delta <- delta
  record$delta_se <- delta_se
  record$material <- any(is.finite(delta_se)) &&
    isTRUE(max(abs(delta_se), na.rm = TRUE) >= control$material)
  q <- quadrature_at(x)
  errorat <- errorhere()
  record$loglik_quadrature <- sum(q$quadrature_units)
  record$logposterior_quadrature <- q$quadrature
  record$gap_reported <- q$quadrature - as.numeric(after$laplace)
  record$objective <- as.numeric(final$value)
  fit$estimate$raw <- x
  fit <- report(fit, q)
  usable <- is.matrix(hc) && all(is.finite(hc))
  record["hessian"] <- list(NULL)
  certification <- NULL
  if (usable) {
    certification_started <- proc.time()[["elapsed"]]
    gradient <- as.numeric(final$gradient)
    gap <- .ctBackendOptimGap(hc, gradient)
    saddle <- NULL
    if (isTRUE(gap$ok) && isTRUE(gap$nnegative > 0L)) {
      saddle <- .ctBackendSaddleProbe(module, placed, x, hc, ascent = gradient)
    }
    probe <- NULL
    if (isTRUE(gap$ok) && isTRUE(gap$nflat > 0L || gap$nnegative > 0L) &&
        isTRUE(gap$residual_norm > 0)) {
      out <- try(get(module$ctsem_flat_probe(placed, num(x), num(gap$residual))),
        silent = TRUE)
      if (!inherits(out, "try-error")) probe <- .ctBackendProbeFields(out, npar)
    }
    parnames <- try(.ctBackendRawParameterNames(fit, npar), silent = TRUE)
    if (inherits(parnames, "try-error")) parnames <- NULL
    certification <- .ctBackendCertificationRecord(gap, probe, tolerance = tol,
      saturated = isTRUE(fit$optim$saturated), overshot = FALSE,
      parnames = parnames, saddle = saddle)
    record$certification <- certification
    record$hessian <- hc
    stages["certification"] <- since(certification_started)
  }
  method <- .ctJuliaOr(method, .ctJuliaOr(fit$uncertainty$settings$method, "hessian"))
  own <- usable && method %in% c("hessian", "checked", "is")
  record$hessian_at <- if (own) "estimate" else "laplace_estimate"
  if (own) {
    uncertainty_started <- proc.time()[["elapsed"]]
    settings <- fit$uncertainty$settings
    finishsamples <- .ctJuliaOr(settings$finishsamples,
      if (!is.null(fit$estimate$rawposterior)) nrow(fit$estimate$rawposterior) else 1000L)
    fit$uncertainty <- list(hessian = hc, evaluated_at = hessian_at,
      certification = certification)
    fit <- .ctBackendUncertainty(fit, uncertainty = method,
      draws = .ctResolveDraws(method, "auto"),
      finishsamples = finishsamples, cores = chunks,
      control = .ctJuliaOr(uncertaintycontrol, .ctJuliaOr(settings$control, list())),
      verbose = verbose,
      lpg = .ctLaplacePlacedLpg(module, placed))
    record$draws <- "redrawn"
    fit$uncertainty$details$laplace_correction <- list(
      draws = paste0("draws about the refined estimate, by '", method,
        "' on its objective with the rules placed at each point"),
      nodes = record$nodes,
      # What the density the draws came from is known to, in nats.
      error = .ctLaplaceIntegrationError(errorat, record$optimiser$slope_sd))
    stages["uncertainty"] <- since(uncertainty_started)
  } else {
    post <- fit$estimate$rawposterior
    if (!is.null(post) && ncol(post) == npar) {
      fit$estimate$rawposterior <- sweep(post, 2L, delta, "+")
    }
    record$draws <- "recentred"
  }
  fit$laplace$correction <- accounted(record)
  fit
}

# A log-posterior function on the placed objective `placed`, in the `lpgFunc`
# contract `.ctBackendUncertainty()` takes, with the engine, batch and
# gradient-batch attributes `.ctBackendLpgFunc()`'s density carries, so that
# 'checked' runs DAIS and its Stein check here too and draws cross the bridge
# a batch at a time. Every point is evaluated with the flagged units' rules
# placed there: read where they were placed at the estimate, the rules said
# less the further a draw moved, and gD1's draws put a population sd 2.9
# posterior sds high. It carries no 'unitsum' mark, so no coreset stands in
# for its units (`.ctCoresetLpg()`): the engine's coresets are the Laplace
# objective's.
.ctLaplacePlacedLpg <- function(module, placed) {
  function(fit, gradient = TRUE) {
    # The terms of a density that is integrated over (`.ctJuliaDensityPrior()`),
    # where the caller put them in the fit's specification.
    density <- fit$model_spec$densityprior
    objective <- if (NROW(density)) do.call(module$ctsem_laplace_placed_density,
      c(list(placed), unname(.ctJuliaDensityInputs(density)))) else placed
    engine <- function() list(module = module, objective = objective)
    batches <- .ctBackendEngineBatches(engine)
    wantgrad <- isTRUE(gradient)
    fn <- function(parm) {
      at <- matrix(as.numeric(parm), nrow = 1L)
      if (!wantgrad) return(batches$batch(at))
      result <- batches$gradbatch(at)
      value <- result$value[1L]
      grad <- as.numeric(result$gradient)
      # `.ctBackendLpgFunc()`'s guard: a point the objective cannot use is a
      # large finite penalty with no gradient.
      if (!is.finite(value) || value <= -1e100 || any(!is.finite(grad))) {
        value <- -1e100
        grad <- rep(0, length(parm))
      }
      attributes(value) <- list(gradient = grad)
      value
    }
    attr(fn, "engine") <- engine
    attr(fn, "batch") <- batches$batch
    attr(fn, "gradbatch") <- batches$gradbatch
    attr(fn, "gradvalues") <- batches$gradvalues
    fn
  }
}
