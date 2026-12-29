# The categorical check and the refined fit's categorical rows.
#
# A row with two or more categorical items is updated one item at a time by
# default, with a normal approximation of the state between items. The engine
# can instead condition on a row's items together, integrating over the
# states they load on a sparse grid (`categorical_joint`, the specification's
# grid level; inst/julia/ContinuousTimeSEM/src/categorical_joint_row.jl), at
# 3 to 18 times the cost of an evaluation on the affect pilot. So, as for
# Laplace's error (Charles, 2026-12-29), a default fit checks the one-at-a-time
# update at its estimate (`checks = 'categorical'`), and the refined fit
# (`intoverpop = 'quadrature'`) fits with the rows conditioned on together,
# from the one-at-a-time estimate and its curvature, before its random
# effects are refined (`.ctJuliaOptimiseFit()`). Measured on the affect pilot
# (review/CATEGORICAL-joint-row-update-in-engine-pilot-timing-2026-12-29.md):
# 61 nats at the estimate, and a step of up to 2.4 standard errors.

# The grid level a row conditioned on together takes: 3, or the largest level
# under it whose nodes fit the engine's budget of 400. On the pilot's rows,
# which load six or seven states, that is level 2 on most rows, which recovered
# 96% of the gap level 3 found where level 1 recovered 68%.
.ctCategoricalJointLevel <- 3L

# How many rows of the specification's data hold two or more categorical
# items observed: the rows the joint update changes.
.ctCategoricalJointRows <- function(spec) {
  type <- as.integer(spec$manifesttype)
  data <- spec$manifest_data
  categorical <- which(type > 0L)
  if (length(categorical) < 2L || !is.matrix(data) || nrow(data) < max(categorical))
    return(0L)
  observed <- !is.na(data[categorical, , drop = FALSE])
  sum(colSums(observed) >= 2L)
}

# Whether the specification conditions on a row's categorical items together.
.ctCategoricalJoint <- function(spec) isTRUE(spec$categorical_joint > 0L)

# Whether a refined fit of `spec` conditions on its categorical rows together:
# rows to change, not already joint, and an optimised estimate with a
# curvature to climb from.
.ctCategoricalRefines <- function(spec, intoverstates, optimcontrol) {
  isTRUE(intoverstates) && !isTRUE(optimcontrol$estonly) &&
    !.ctCategoricalJoint(spec) && .ctCategoricalJointRows(spec) > 0L
}

# Whether the fit should have a categorical check on record and has none.
.ctCategoricalCheckMissing <- function(fit) {
  is.null(fit$categorical) && .ctFitIsJulia(fit) && is.null(fit$sample) &&
    !.ctCategoricalJoint(fit$model_spec) &&
    .ctCategoricalJointRows(fit$model_spec) > 0L
}

# The Newton step a gradient `G` (a column a replicate) takes against the
# fit's curvature at its estimate, in each parameter's width along the
# directions the curvature identifies (`.ctLaplaceContinueBasis()`), the rest
# held at zero: the step the random-effects check and the categorical check
# measure. `project` and `se` are the step's parts; NULL where the fit has no
# curvature at its estimate.
.ctCheckStepper <- function(fit, rtol = .ctLaplaceContinueDefaults$rtol) {
  est <- as.numeric(fit$estimate$raw)
  hessian <- .ctBackendStoredHessian(fit, est)
  basis <- if (!is.null(hessian) && all(is.finite(hessian)))
    .ctLaplaceContinueBasis(hessian, fit$uncertainty$details$flatdirections$vectors,
      rtol = rtol)
  if (is.null(basis)) return(NULL)
  # In the curvature's widths along the directions it identifies. A coordinate
  # the fit reports with a near-zero standard error because it lies where
  # there is no curvature has no width here either, and no step: divided by
  # the reported one, a 20-effect fit with most directions held showed steps
  # of thousands of standard errors.
  B <- basis$basis
  se <- sqrt(rowSums(B^2))
  held <- !is.finite(se) | se <= 1e-8 * max(se[is.finite(se)], 0)
  se[held] <- 1
  project <- B %*% t(B)
  project[held, ] <- 0
  list(project = project, se = se,
    step = function(G) (project %*% as.matrix(G)) / se)
}

# The categorical check: at the estimate, the fit's objective with each row's
# categorical items conditioned on together against its own, which takes them
# one at a time. `gap` is the difference in log likelihood, which the fit's
# reported log likelihood takes (`loglik_categorical`); `shift` the Newton
# step the difference in gradients takes against the fit's curvature, in
# standard errors (`.ctCheckStepper()`), as the random-effects check measures
# its step. The joint update has no draws, so the step has no noise: `status`
# is "flagged" where a step reaches `bar` and "passed" where none does, or
# "unchecked" where the fit has no curvature, which keeps the gap alone. The
# fit's modes start the joint objective's (R/ctJuliaFitModes.R). `quiet`
# keeps the advice in the record alone.
.ctCategoricalCheck <- function(fit, cores = 1L, verbose = 0L, bar = 0.1,
  quiet = FALSE) {
  spec <- fit$model_spec
  rows <- .ctCategoricalJointRows(spec)
  if (!rows || .ctCategoricalJoint(spec)) return(fit)
  started <- proc.time()[["elapsed"]]
  est <- as.numeric(fit$estimate$raw)
  modes <- .ctJuliaFitModes(fit)
  joint <- spec
  joint$categorical_joint <- .ctCategoricalJointLevel
  joint <- structure(joint, class = c("ctJuliaModel", "ctFitModel"))
  sink <- .ctBackendProgressSink(verbose)
  if (!is.null(sink)) {
    sink("Checking the update of rows with several categorical items", "update")
    on.exit(sink("", "break"), add = TRUE)
  }
  evaluate <- function(object, handle) {
    .ctJuliaHoldModes(handle, modes)
    .ctJuliaEvaluate(object, pars = est, gradient = TRUE, contributions = TRUE,
      cores = cores)
  }
  one <- evaluate(fit, spec)
  both <- evaluate(joint, joint)
  gap <- as.numeric(both$value)[1L] - as.numeric(one$value)[1L]
  G <- as.numeric(both$gradient) - as.numeric(one$gradient)
  record <- list(method = "check", status = "unchecked", gap = gap, rows = rows,
    level = .ctCategoricalJointLevel, bar = bar)
  stepper <- if (length(G) == length(est) && all(is.finite(G))) .ctCheckStepper(fit)
  if (!is.null(stepper)) {
    shift <- as.numeric(stepper$step(G))
    names(shift) <- .ctBackendRawParameterNames(fit, length(shift))
    record$shift <- shift
    record$max_shift <- max(abs(shift))
    record$worst <- names(shift)[which.max(abs(shift))]
    record$status <- if (record$max_shift >= bar) "flagged" else "passed"
  }
  record$seconds <- proc.time()[["elapsed"]] - started
  record$units <- as.numeric(both$subject_loglik) - as.numeric(one$subject_loglik)
  fit$categorical <- record
  fit <- .ctCategoricalCheckedLoglik(fit, gap, record$units)
  if (!quiet && identical(record$status, "flagged")) {
    if (!is.null(sink)) sink("", "break")
    text <- .ctCategoricalShiftMessage(record$max_shift, record$worst)
    if (record$max_shift < 1) message(text) else warning(text, call. = FALSE)
  }
  fit
}

# The fit's log likelihood with the categorical check's gap: the joint
# update's at the estimate, kept apart in `loglik_categorical` so that what
# the optimiser maximised can still be read (`.ctFitOptimisedLoglik()`), and
# each subject's term likewise. Called wherever a reported value is written
# afresh, and after the random-effects check, whose uncorrected value
# (`loglik_laplace`) it leaves as it is.
.ctCategoricalCheckedLoglik <- function(fit, gap, units = NULL) {
  if (length(gap) != 1L || !is.finite(gap)) return(fit)
  fit$estimate$loglik_categorical <- gap
  fit$estimate$loglik <- as.numeric(fit$estimate$loglik) + gap
  if (!is.null(fit$estimate$logposterior)) {
    fit$estimate$logposterior <- as.numeric(fit$estimate$logposterior) + gap
  }
  if (length(units) && length(units) == length(fit$estimate$subject_loglik) &&
      all(is.finite(units))) {
    fit$estimate$subject_loglik <- fit$estimate$subject_loglik + units
  }
  fit
}

# What a fit the categorical check flagged says: how far the joint update
# would move the estimates, the parameter it moves most, and the refined fit.
# Below a standard error a message, at one or more a warning, as the
# random-effects check says its own (`.ctLaplaceShiftMessage()`).
.ctCategoricalShiftMessage <- function(shift, worst) {
  call <- "ctFitUncertainty(fit, intoverpop = 'quadrature')"
  if (shift < 1) return(paste0("Updating on several categorical items in a row ",
    "together would move some estimates by about ", format(shift, digits = 2),
    " standard errors (most: ", worst, "). ", call, " gives more accurate ",
    "estimates."))
  paste0("Updating on several categorical items in a row together would move ",
    "some estimates by a standard error or more (most: ", worst, "), so they ",
    "and their intervals are approximate. ", call, " gives more accurate ",
    "estimates.")
}

# The categorical check's line in print(): the gap in the log likelihood,
# and the step where it was flagged; on a refined fit, that its rows were
# updated together.
.ctCategoricalCheckText <- function(fit) {
  record <- fit$categorical
  if (identical(record$method, "refined"))
    return("  categorical items of each row updated together\n")
  if (!identical(record$method, "check") || !isTRUE(is.finite(record$gap)))
    return(NULL)
  paste0("  categorical check: log likelihood ", format(round(record$gap, 2)),
    " from updating each row's items together",
    if (identical(record$status, "flagged")) paste0(", estimates would move ",
      "up to ", format(record$max_shift, digits = 2), " standard errors"), "\n")
}

# The categorical check's sentence in summary() and ctCompare().
.ctCategoricalLoglikNote <- function(fit) {
  record <- fit$categorical
  if (identical(record$method, "refined")) return(paste0("The categorical ",
    "items of each row are updated together."))
  if (!identical(record$method, "check") || !isTRUE(is.finite(record$gap)))
    return(NULL)
  paste0("The log likelihood includes ", format(round(record$gap, 2)),
    " from updating the ",
    "categorical items of each row together (loglik_categorical).")
}

# `ctFitUncertainty(fit, intoverpop = 'quadrature')` on a fit whose rows were
# updated one item at a time: the fit again, from itself and its curvature,
# as `ctFit(intoverpop = 'quadrature')` refines it (`.ctJuliaOptimiseFit()`
# goes on to the joint rows at once from such a start), with the method and
# its settings asked for here.
.ctCategoricalRefit <- function(fit, uncertainty, finishsamples, cores, control,
  verbose) {
  oc <- .ctJuliaOr(.ctFitReplayArgs(fit)$optimcontrol, list())
  oc$uncertainty <- uncertainty
  if (!is.null(finishsamples)) oc$finishsamples <- finishsamples
  settings <- control[setdiff(names(control),
    c("likelihood", "check", "correctEstimate"))]
  if (length(settings)) oc$uncertaintyControl <- utils::modifyList(
    .ctJuliaOr(oc$uncertaintyControl, list()), settings)
  ctFitUpdate(fit, refit = TRUE, intoverpop = "quadrature", optimcontrol = oc,
    cores = cores, verbose = verbose)
}
