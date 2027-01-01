# Smooth effects of time-independent predictors --------------------------------
#
# `ctModel(TIpredNames = ~ s(age, k = 8) + female)`: a smooth term is a
# penalised spline of a person-level covariate, acting on each parameter it
# targets through the random effects' mean, as a linear TI predictor does.
#
# The term is a set of basis columns that the rest of ctsem treats as ordinary
# TI predictors -- named in `TIpredNames`, with `_effect` columns in `pars`,
# appended to the data before fitting -- so the engine, the transforms, the
# subject parameters and generation need nothing new. What is new is how the
# columns are built and how their coefficients are estimated:
#
# - The basis is a cubic B-spline over the covariate's values across persons
#   (one value per person, not per row), knots at their quantiles, with the
#   integrated squared second derivative as its penalty. It is centred to sum
#   to zero over persons, so the parameter's own value stays the population
#   value at the average person, and reparameterised so that the penalty is
#   the identity on all but one column: that one is the linear trend, which the
#   penalty cannot see and so stays unpenalised (`<covariate>_lin`), and the
#   others (`<covariate>_s1`, ...) are the curve's departures from a line. This
#   is the mixed-model form of a P-spline.
# - The basis is built once, from the data the model first meets, and stored on
#   the model (`$TIsmooths[[covariate]]$basis`), so a fit, its predictions and
#   generation from it evaluate the same function. Beyond the range it was
#   built on the curve continues as a straight line.
# - Each (term, target parameter) pair has its own smoothing parameter: the
#   penalised coefficients are `Normal(0, 1 / lambda)` in the objective
#   (`_ctsem_penalty`), and lambda is estimated by the generalised
#   Fellner-Schall update (Wood and Fasiolo, 2017) from the fit's Hessian:
#   `lambda <- (m - lambda tr(V_bb)) / |b|^2`, with `V` the inverse of the
#   penalised information and `m` the term's penalised dimension
#   (`.ctTIsmoothLambda()`). At its fixed point the effective degrees of
#   freedom `m - lambda tr(V_bb)` equal `lambda |b|^2`. The update is iterated
#   on the fit's quadratic model, and the fit re-optimised at the new lambdas
#   until they settle (`.ctJuliaOptimiseFit()`).
#
# A per-term lambda rather than one per covariate: the targets are on
# different raw scales, and a shared one would have to scale each by
# something -- its population sd, say -- that a target without random effects
# does not have, and that would make the penalty a function of other
# parameters. mgcv gives each linear predictor's smooth its own for the same
# reason.

# The default and smallest basis dimensions. Four is a cubic polynomial with no
# interior knots: after centring, a line and two penalised columns.
.ctTIsmoothDefaultK <- 10L
.ctTIsmoothMinK <- 4L
# Where a smoothing parameter starts: the penalised coefficients' sd 1/sqrt(10),
# in raw units of the target per unit of the basis.
.ctTIsmoothLambdaStart <- 10

# TIpredNames written as a formula: each term a plain covariate name (a linear
# predictor, as a character TIpredNames gives) or `s(covariate, k = )`. Returns
# the expanded predictor names and the smooth definitions, keyed by covariate.
.ctTIpredParseFormula <- function(formula) {
  if (length(formula) != 2L) stop("TIpredNames as a formula has no left side: ",
    "write it as ~ s(age) + female.", call. = FALSE)
  rhs <- formula[[2L]]
  terms <- list()
  collect <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
      for (part in as.list(e)[-1L]) collect(part)
    } else terms[[length(terms) + 1L]] <<- e
  }
  collect(rhs)
  names <- character()
  smooths <- list()
  for (term in terms) {
    if (is.name(term)) {
      names <- c(names, as.character(term))
      next
    }
    if (is.call(term) && identical(term[[1L]], as.name("s"))) {
      call <- match.call(function(x, k = .ctTIsmoothDefaultK) NULL, term)
      if (!is.name(call$x)) stop("s() takes a covariate's name as its first ",
        "argument: ", deparse(term), call. = FALSE)
      covariate <- as.character(call$x)
      k <- if (is.null(call$k)) .ctTIsmoothDefaultK else eval(call$k, baseenv())
      if (!is.numeric(k) || length(k) != 1L || k != round(k) ||
          k < .ctTIsmoothMinK) stop("k in ", deparse(term), " must be a whole ",
        "number of at least ", .ctTIsmoothMinK, ".", call. = FALSE)
      k <- as.integer(k)
      if (!is.null(smooths[[covariate]])) stop("s(", covariate, ") appears ",
        "twice in TIpredNames.", call. = FALSE)
      columns <- c(paste0(covariate, "_lin"),
        paste0(covariate, "_s", seq_len(k - 2L)))
      smooths[[covariate]] <- list(covariate = covariate, k = k,
        columns = columns, linear = columns[1L], penalised = columns[-1L],
        basis = NULL)
      names <- c(names, columns)
      next
    }
    stop("TIpredNames terms must be covariate names or s(covariate, k = ): ",
      deparse(term), call. = FALSE)
  }
  if (anyDuplicated(names)) stop("A covariate appears both as a linear term ",
    "and in s(), or twice: ", paste(unique(names[duplicated(names)]),
      collapse = ", "), ".", call. = FALSE)
  clash <- intersect(names(smooths), names)
  if (length(clash)) stop(clash[1L], " is both a linear term and a smooth.",
    call. = FALSE)
  list(names = names, smooths = if (length(smooths)) smooths)
}

# Which smooth a predictor column belongs to, or NA.
.ctTIsmoothOfColumn <- function(smooths, columns) {
  out <- rep(NA_character_, length(columns))
  for (s in smooths) out[columns %in% s$columns] <- s$covariate
  out
}

# The cells a smooth reaches when a cell does not say: every free parameter
# that varies between persons at some level, under `tipredDefault = TRUE`.
# Applied to rows whose `tipreds` field was not given (`explicit` FALSE).
.ctTIsmoothDefaultEffects <- function(ctspec, smooths, explicit, tipredDefault) {
  if (!length(smooths)) return(ctspec)
  iv <- toupper(trimws(as.character(ctspec$indvarying)))
  varies <- !is.na(ctspec$indvarying) & !iv %in% c("FALSE", "F", "")
  free <- !is.na(ctspec$param) & is.na(ctspec$value) &
    !grepl("[^[:alnum:]_.]", ctspec$param)
  on <- isTRUE(tipredDefault) & varies & free & !explicit
  for (s in smooths) for (column in s$columns) {
    name <- paste0(column, "_effect")
    ctspec[[name]][!explicit] <- ifelse(on[!explicit], "TRUE", "FALSE")
  }
  ctspec
}


# Basis ------------------------------------------------------------------------

# Cubic B-splines on `knots` at `x`, with their `derivs`-th derivative.
.ctTIsmoothBSpline <- function(knots, x, derivs = 0L) {
  splines::splineDesign(knots, x, ord = 4L, derivs = rep(derivs, length(x)),
    outer.ok = TRUE)
}

# The basis definition from one value per person: knots, and the k x (k - 1)
# map from the B-splines to the centred, reparameterised columns (linear
# first). See the notes at the top of the file.
.ctTIsmoothBuild <- function(x, k, covariate) {
  x <- as.numeric(x)
  distinct <- sort(unique(x))
  if (length(distinct) < k) stop("s(", covariate, ", k = ", k, ") needs at least ",
    k, " distinct values of ", covariate, " across persons, and the data have ",
    length(distinct), ". Lower k, or use ", covariate, " as a linear predictor.",
    call. = FALSE)
  range <- range(distinct)
  ninterior <- k - 4L
  interior <- if (ninterior > 0L) unname(stats::quantile(distinct,
    seq(0, 1, length.out = ninterior + 2L)[-c(1L, ninterior + 2L)], type = 7)) else
    numeric()
  knots <- c(rep(range[1L], 4L), interior, rep(range[2L], 4L))
  # The penalty, the integral of the squared second derivative over the range:
  # a cubic spline's second derivative is linear between knots, so a two-point
  # Gauss rule on each interval is exact.
  breaks <- unique(c(range[1L], interior, range[2L]))
  nodes <- c(-1, 1) / sqrt(3)
  S <- matrix(0, k, k)
  for (i in seq_len(length(breaks) - 1L)) {
    half <- (breaks[i + 1L] - breaks[i]) / 2
    if (half <= 0) next
    at <- breaks[i] + half * (nodes + 1)
    d2 <- .ctTIsmoothBSpline(knots, at, 2L)
    S <- S + half * crossprod(d2)
  }
  B <- .ctTIsmoothBSpline(knots, x)
  # Centred over persons: the constant is the parameter's own.
  Z <- qr.Q(qr(matrix(colMeans(B), ncol = 1L)), complete = TRUE)[, -1L, drop = FALSE]
  Sc <- crossprod(Z, S %*% Z)
  eig <- eigen((Sc + t(Sc)) / 2, symmetric = TRUE)
  m <- k - 2L
  null <- eig$values[k - 1L]
  if (abs(null) > 1e-8 * max(abs(eig$values))) stop("Internal: the smoothing ",
    "penalty of s(", covariate, ") does not have a line as its null space.",
    call. = FALSE)
  Bc <- B %*% Z
  linear <- Bc %*% eig$vectors[, k - 1L]
  slin <- sqrt(mean(linear^2))
  sign <- if (stats::cor(linear, x) < 0) -1 else 1
  pen <- eig$vectors[, seq_len(m), drop = FALSE] %*%
    diag(1 / sqrt(eig$values[seq_len(m)]), m)
  # One common scale for the penalised columns keeps the penalty the
  # identity: the smoothest of them has unit spread over persons.
  spread <- sqrt(colMeans((Bc %*% pen)^2))
  scale <- 1 / max(spread)
  transform <- Z %*% cbind(eig$vectors[, k - 1L] * sign / slin, pen * scale)
  list(knots = knots, range = range, transform = transform, k = k)
}

# The columns at covariate values `x`: linear beyond the range the basis was
# built on, continuing the curve from its end.
.ctTIsmoothEval <- function(basis, x) {
  x <- as.numeric(x)
  clamped <- pmin(pmax(x, basis$range[1L]), basis$range[2L])
  B <- .ctTIsmoothBSpline(basis$knots, clamped)
  outside <- which(x != clamped)
  if (length(outside)) B[outside, ] <- B[outside, , drop = FALSE] +
    (x[outside] - clamped[outside]) *
      .ctTIsmoothBSpline(basis$knots, clamped[outside], 1L)
  out <- B %*% basis$transform
  out
}

# The model with every smooth's basis built (from `data` where it has none) and
# the data with the basis columns added. One value of each covariate per
# person: a smooth explains differences between persons. A person without a
# value is held at the value the imputation model predicts for them
# (`.ctTIImpute()`: their other predictors and smooth covariates, their data's
# means and sds with `includeOutcome`, and their group), as a missing linear
# predictor is held at its imputed value when optimising. A smooth whose
# covariate the data lack and whose columns they hold, as the data a fit kept do
# (`.ctFitLongData()`, for a refit), keeps those columns.
.ctTIsmoothData <- function(model, data, includeOutcome = FALSE) {
  smooths <- model$TIsmooths
  evaluated <- vapply(smooths, function(s) !is.null(s$basis) &&
    !s$covariate %in% names(data) && all(s$columns %in% names(data)), logical(1))
  smooths <- smooths[!evaluated]
  if (!length(smooths)) return(list(model = model, data = data))
  ids <- data[[model$subjectIDname]]
  subjects <- unique(ids)
  row <- match(ids, subjects)
  perperson <- function(v) vapply(seq_along(subjects), function(i) {
    w <- v[row == i]
    w <- w[!is.na(w)]
    if (length(w)) w[1L] else NA_real_
  }, numeric(1))
  covariates <- vapply(smooths, `[[`, "", "covariate")
  for (covariate in covariates) if (is.null(data[[covariate]])) stop("Column ",
    covariate, " (the covariate of s(", covariate, ")) is not in the data.",
    call. = FALSE)
  # The imputation model's inputs, one row per person: the linear predictors
  # in the data and the smooths' covariates, as observed, and the time
  # dependent predictors' means (`.ctTISubjectInputs()`).
  linear <- intersect(setdiff(model$TIpredNames, .ctTIsmoothColumns(model)),
    names(data))
  observed <- vapply(linear, function(v)
    perperson(suppressWarnings(as.numeric(data[[v]]))), numeric(length(subjects)))
  observed <- if (length(linear)) matrix(observed, length(subjects),
    dimnames = list(NULL, linear)) else matrix(numeric(), length(subjects), 0L)
  inputs <- .ctTISubjectInputs(data, model, observed)
  summary <- NULL
  for (name in names(smooths)) {
    s <- smooths[[name]]
    covariate <- s$covariate
    x <- suppressWarnings(as.numeric(data[[covariate]]))
    spread <- tapply(x, row, function(v) if (all(is.na(v))) 0 else
      diff(range(v, na.rm = TRUE)))
    if (any(spread > 1e-12 * max(1, abs(x), na.rm = TRUE))) stop(covariate,
      " varies within persons; s() takes a person-level covariate, one value ",
      "per person.", call. = FALSE)
    value <- inputs[, covariate]
    observed <- value[!is.na(value)]
    # To build a basis; one kept from a fit evaluates at any number of persons,
    # one new patient's included.
    if (is.null(s$basis) && length(observed) < 2L) stop("s(", covariate,
      ") needs a value of ", covariate, " for at least two persons.", call. = FALSE)
    if (is.null(s$basis)) {
      s$basis <- .ctTIsmoothBuild(observed, s$k, covariate)
      smooths[[name]] <- s
    }
    if (anyNA(value)) {
      if (is.null(summary)) summary <- .ctJuliaTISubjectManifestSummary(data, model)
      imputed <- .ctTIImpute(covariate, value,
        inputs[, colnames(inputs) != covariate, drop = FALSE], summary$ybar,
        summary$ysd, includeOutcome, .ctTISubjectGroup(data, model))
      value[imputed$person] <- imputed$mu
      message("s(", covariate, "): ", nrow(imputed), " person",
        if (nrow(imputed) > 1L) "s have" else " has", " no value of ", covariate,
        "; ", if (nrow(imputed) > 1L) "each is" else "it is", " held at the ",
        "value an imputation model predicts from ",
        if (nrow(imputed) > 1L) "their" else "its", " other predictors, data",
        if (length(model$groupIDnames)) " and group", ".")
    }
    columns <- .ctTIsmoothEval(s$basis, value[row])
    for (j in seq_along(s$columns)) data[[s$columns[j]]] <- columns[, j]
  }
  model$TIsmooths[names(smooths)] <- smooths
  list(model = model, data = data)
}


# Penalty ----------------------------------------------------------------------

# One row per (smooth, target parameter): which raw coefficients it penalises
# (`index`, a list column) and its smoothing parameter. NULL without smooths.
# `lambda` comes from the model where a fit stored one for that pair, so a
# refit starts from it.
.ctTIsmoothPenalty <- function(model, ti_effects, table) {
  smooths <- model$TIsmooths
  if (!length(smooths) || is.null(ti_effects) || !nrow(ti_effects)) return(NULL)
  predictor <- model$TIpredNames[as.integer(ti_effects$predictor)]
  cells <- .ctBackendOwnRows(table[!is.na(table$parnumber), , drop = FALSE])
  parname <- stats::setNames(as.character(cells$param), cells$parnumber)
  rows <- list()
  for (s in smooths) {
    penalised <- predictor %in% s$penalised
    for (parameter in sort(unique(as.integer(ti_effects$parameter[penalised])))) {
      take <- penalised & as.integer(ti_effects$parameter) == parameter
      label <- unname(parname[as.character(parameter)])
      start <- if (label %in% names(s$lambda)) s$lambda[[label]]
      rows[[length(rows) + 1L]] <- data.frame(term = paste0("s(", s$covariate, ")"),
        covariate = s$covariate, parameter = parameter, param = label,
        m = sum(take), lambda = if (is.null(start)) .ctTIsmoothLambdaStart else
          as.numeric(start), kind = "ti", stringsAsFactors = FALSE)
      rows[[length(rows)]]$index <- list(as.integer(ti_effects$coefficient[take]))
      rows[[length(rows)]]$predictors <- list(as.integer(ti_effects$predictor[take]))
      line <- predictor %in% s$linear & as.integer(ti_effects$parameter) == parameter
      rows[[length(rows)]]$linear <- as.integer(ti_effects$coefficient[line])[1L]
      rows[[length(rows)]]$linearpredictor <- as.integer(ti_effects$predictor[line])[1L]
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out$group <- seq_len(nrow(out))
  out
}

# Every penalty row of a specification: the TI smooths' and the s() terms'
# (R/ctStateSmooth.R), `group` numbering them. NULL without either.
.ctSmoothPenalty <- function(model, ti_effects, table) {
  rows <- list(.ctTIsmoothPenalty(model, ti_effects, table),
    .ctStateSmoothPenalty(model, table))
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(NULL)
  rows <- lapply(rows, function(r) {
    r$group <- NULL
    r
  })
  out <- do.call(rbind, rows)
  out$group <- seq_len(nrow(out))
  out
}

# Which smooth each penalty row is: 'ti' or 'state'; a penalty from before
# s() terms has TI smooths alone.
.ctSmoothKind <- function(penalty) {
  if (is.null(penalty$kind)) rep("ti", nrow(penalty)) else as.character(penalty$kind)
}

# The engine's penalty vectors from the table: one entry per coefficient.
.ctTIsmoothPenaltyVectors <- function(penalty) {
  index <- unlist(penalty$index)
  list(index = as.integer(index),
    precision = as.numeric(rep(penalty$lambda, lengths(penalty$index))))
}

# The most a smoothing parameter is raised to: the largest eigenvalue of the
# information without the penalties (`data`), the sharpest thing the data and
# the other priors determine. A term at its linear limit has no fixed point
# short of infinity, so its parameter runs to whatever bounds it, and the
# bound is then an eigenvalue of every Hessian of the fit. ctsem's rules about
# a curvature are relative to its largest eigenvalue: which directions are
# flat or negative (the certification, the finish's ladder and saddle test,
# the pullback check, the flat-direction screen, the identifiability report),
# and the floors of the Krylov model's and the local curvature's eigenvalues.
# Bounded at 1e10, as it was, the affect pilot's tied fit (819 parameters,
# three of six terms at the limit, the data's largest eigenvalue 2.2e6) had
# 598 eigenvalues under the Krylov model's floor of 1e-6, which turned the
# exact smoothing step of 6.9, 3.1 and 205 into 25.7, 6.6 and 27540; 344
# directions under the ladder's and the screen's 1e-7, walked for ten hours;
# and 149 under the identifiability report's 1e-8, reported as directions the
# data do not identify (review/GRADIENT-cost-tied-2026-11-18.md). At the data's
# largest eigenvalue the Hessian's is at most twice the data's and every such
# rule reads what it was written to read; the terms at the limit there keep
# 0.005 to 0.08 of a degree of freedom between them. 1e10 where the
# information has no positive eigenvalue to measure against.
.ctTIsmoothLambdaMax <- function(data, values = NULL) {
  # `values`: the information's eigenvalues, where the caller has them.
  top <- if (!is.null(values)) max(values) else
    suppressWarnings(try(max(eigen((data + t(data)) / 2, symmetric = TRUE,
      only.values = TRUE)$values), silent = TRUE))
  if (inherits(top, "try-error") || !is.finite(top) || top <= 0) return(1e10)
  top
}

# The smoothing parameters' generalised Fellner-Schall fixed point on the
# quadratic model a fit's Hessian gives at its estimate. `hessian` is the log
# posterior's at `theta`, with the penalties at `penalty$lambda`, and
# `gradient` its gradient there. Returns the new lambdas, each term's
# effective degrees of freedom at them (`edf`) and at the lambdas it came
# with (`edf0`), where the quadratic model puts the optimum at them, what
# going there gains (`gain`, `.ctTIsmoothGain()`), and the terms the model's
# maximum stopped (`held`, below). A
# parameter stays between 1e-8 and the data's sharpest curvature
# (`.ctTIsmoothLambdaMax()`).
#
# The fixed point is taken on the data's information with each negative
# curvature read at its size (`.ctTIsmoothProper()`): the degrees of freedom,
# where the model puts the optimum and the gain are that model's. The update
# climbs the smoothing parameters' marginal likelihood where the information
# it reads is positive definite, which makes the quadratic model a proper
# density, and for an observed Hessian that is not, Wood and Fasiolo (2017,
# section 3) substitute a positive definite matrix near it. Along a direction
# of negative curvature the penalty alone holds the quadratic model up: the
# model's posterior for a term's coefficients there is wider than their
# prior, the term's degrees of freedom are negative, and the criterion grows
# without bound toward the smoothing parameter at which the model stops
# having a maximum, where its covariance does too, in every term the
# direction reaches. On the affect pilot's tied fit (819 parameters, six
# terms; the exact Hessian's data information has one negative direction, of
# -8.3 against a largest eigenvalue of 3.7e6) the fixed point on the data's
# own information went round from its fifth iteration, every seven: one term
# at that edge, between 14 and 44, and three others from their upper bound
# down to a few thousand and back. A step returned wherever its 200th
# iteration was, and the fit's passes had not settled after ten (dev1,
# 2026-12-26, CT-SEM review/REVIEW-gpu-laplace-units-report-2026-12-24.md,
# section 9). Read as 8.3, that curvature is nothing beside the penalty's,
# those terms' scores are small and all six go to their upper bound, straight
# lines.
#
# At its size and not as none, which is the nearest such matrix: a direction
# with no curvature in the data is held by the penalty's share of it alone,
# however small that share. On a monotone curve in a 57-parameter model with
# a random drift (CT-SEM scripts/smooth-refit-settles-2026-12/, case
# widestate, dev3, 2026-12-26), a pass ended short of a maximum, with a
# gradient of 7 and a direction of curvature -4.9 almost wholly outside the
# curve's coefficients: read as none, the model's optimum was 1,230 from the
# estimate, outside the population covariance's support, and the fit
# stopped. On the same model a direction of -0.002 against a largest of
# 16,000, 3e-5 of it on the curve's coefficients, took a quarter of a degree
# of freedom from the curve.
#
# The readings were compared on the log likelihood of 200 held-out persons,
# a monotone curve of a cubic drift fitted to 40 data sets of 30 persons and
# 40 of 60 (CT-SEM scripts/smooth-refit-settles-2026-12/
# smooth_heldout_likelihood.R, dev4, 2026-12-26): the data's own information,
# as none, at its size, and as none for the coefficients given the other
# parameters with the others' at its size. None differs from another by more
# than its standard error allows (at its size less the data's own, -0.5 with
# a standard error of 0.4 at 30 persons, 10 curves ending straight lines for
# 5, and -0.1 with 0.2 at 60). At its size the passes settled in 37 and 40 of
# the 40 fits where they settled in 30 and 33 on the data's own, in 3.9
# passes a fit for 5.6 to 5.7, and it is the least code.
#
# An update is still taken back toward the last one, half way in logs, while
# the quadratic model at it has no maximum, on the data's own information:
# where the data's curvature is negative along a term's coefficients, the
# penalty alone holds the model up, and below the parameter that does, the
# model says nothing. A term so stopped is `held`: the model has almost no
# curvature left along it, so a Hessian kept at these parameters measures no
# distance along it (`runpass()` in `.ctJuliaOptimiseFit()`). Unchecked, the
# fixed point of a monotone curve in a drift went from 0.1 to the floor of
# 1e-8, and the next passes started from there. On the recorded optima of five
# models, each with one term and the fixed point on the data's own information
# (CT-SEM scripts/smooth-refit-settles-2026-12/smoothing_rules.R), the passes
# so settled within 5 from every start between 1e-3 and 1e5; unchecked they
# cycled on one model from 13 starts of 17.
#
# The smoothing parameters enter the quadratic model on the smooths'
# coefficients alone, so the information is decomposed once a step and an
# iteration is algebra of the coefficients' size. With the information in
# blocks, the others' `A`, the coefficients' `D` and `B` between them, the
# coefficients' covariance at smoothing parameters `L` is the inverse of
# `D - B' A^-1 B + L`, the Schur complement with the penalties added, and
# where the model puts them solves the same matrix against their gradient
# with the others at their own optimum; the others follow from the
# coefficients once, at the end. `A`'s inverse is over the directions it has
# curvature in (`.ctTIsmoothInverse()`), as the whole information's was. The
# count of directions the model rises along is the number of the data's own
# eigenvalues below the rule's threshold `t`, plus the positive eigenvalues
# of `1 / L + E' (data - t)^-1 E` over the coefficients `E`, less their
# number (the inertia of the matrix bordered by the coefficients, taken both
# ways). Decomposed afresh each iteration, the whole information took 0.6 s
# an iteration on the affect pilot's tied fit (819 parameters, 36
# coefficients): a term going to its linear limit by 2.5% an iteration ran
# all of the 200 iterations a step then had in 116 s and was left at 5,370,
# for the passes after it to take further (dev1, 2026-12-27, CT-SEM
# review/SMOOTH-step-negative-curvature-at-its-size-2026-12-26.md).
#
# `loosen = FALSE` is for a `hessian` that is a model of the curvature, not
# the curvature (the finish's Krylov model with the smooths' own columns
# exact, `.ctTIsmoothExactColumns()`): the step then raises a term's parameter
# or leaves it, and never lowers it. A term's degrees of freedom rest on its
# coefficients' curvature given every other parameter, which a model has
# through its own account of the others, and where that account is short the
# coefficients look free, or their curvature negative. On the affect pilot's
# tied fit a 45-product model sent two terms the exact Hessian holds at
# their linear limit to 1e-8 and a third from 205 to 5.7 (run L,
# 2026-11-18); such a step lets the coefficients run in the pass that
# follows, and the passes before it had gone 20, 25390, 1e-8, 158. A term
# held too smooth costs the exact step a small move back.
.ctTIsmoothLambda <- function(penalty, hessian, theta, gradient = NULL,
  maxiter = 10000L, tol = 1e-6, loosen = TRUE) {
  npar <- length(theta)
  if (is.null(gradient)) gradient <- numeric(npar)
  index <- penalty$index
  old <- rep(penalty$lambda, lengths(index))
  at <- unlist(index)
  rest <- setdiff(seq_len(npar), at)
  # Each term's coefficients among all the terms' (`at`).
  ends <- cumsum(lengths(index))
  own <- Map(function(e, m) seq.int(e - m + 1L, length.out = m), ends, lengths(index))
  # The information without the penalties: what the data and any other prior
  # say. The penalties' own gradient comes out of `gradient` the same way.
  data <- -(hessian + t(hessian)) / 2
  data[cbind(at, at)] <- data[cbind(at, at)] - old
  datagradient <- gradient
  datagradient[at] <- datagradient[at] + old * theta[at]
  # No direction with curvature at all: the smoothing parameters stay, and so
  # does the point.
  stay <- list(lambda = penalty$lambda,
    edf = rep(NA_real_, length(penalty$lambda)),
    edf0 = rep(NA_real_, length(penalty$lambda)), point = theta,
    hessian = (hessian + t(hessian)) / 2, iterations = 0L, gain = 0,
    held = rep(FALSE, length(penalty$lambda)))
  whole <- .ctBackendInformationSplit(-data)
  if (is.null(whole)) return(stay)
  upper <- .ctTIsmoothLambdaMax(data, whole$values)
  # What the fixed point reads.
  proper <- .ctTIsmoothProper(data, whole)
  # The coefficients' information given every other parameter, and their
  # gradient with the others at the model's optimum for them (above).
  across <- given <- NULL
  if (length(rest)) {
    across <- proper[rest, at, drop = FALSE]
    given <- .ctTIsmoothInverse(proper[rest, rest, drop = FALSE])
  }
  if (is.null(given)) {
    conditional <- proper[at, at, drop = FALSE]
    reduced <- datagradient[at]
  } else {
    solved <- given %*% across
    conditional <- proper[at, at, drop = FALSE] - crossprod(across, solved)
    conditional <- (conditional + t(conditional)) / 2
    reduced <- datagradient[at] - as.numeric(crossprod(solved, datagradient[rest]))
  }
  # The quadratic model at `lambda`: the coefficients' covariance and where it
  # puts them.
  model <- function(lambda) {
    precision <- rep(lambda, lengths(index))
    V <- .ctTIsmoothInverse(conditional + diag(precision, length(at)))
    if (is.null(V)) return(NULL)
    list(V = V, coefficients = theta[at] +
      as.numeric(V %*% (reduced - precision * theta[at])))
  }
  degrees <- function(m, lambda) vapply(seq_along(lambda), function(g)
    length(own[[g]]) - lambda[g] * sum(diag(m$V)[own[[g]]]), numeric(1))
  # The directions the quadratic model rises without bound along, at `lambda`,
  # on the data's own information: how many of its eigenvalues with the
  # penalties are below `.ctBackendInformationSplit()`'s bar for a negative
  # one, counted from the coefficients' side (above). The bar is 1e-8 of the
  # data's own largest eigenvalue at every `lambda` of the step, where the
  # rule's own is of the penalised information's, between that and twice it:
  # on small random problems a held term then ended within 2e-4 of where it
  # did, in logs, in 9 of 1,022 (CT-SEM scripts/smooth-refit-settles-2026-12/
  # smoothing_step_on_coefficients_against_whole.R). An eigenvalue of the
  # data's at the bar itself is read as just above it.
  threshold <- -1e-8 * whole$scale
  gap <- whole$values - threshold
  gap[abs(gap) < 1e-6 * abs(threshold)] <- 1e-6 * abs(threshold)
  response <- whole$vectors[at, , drop = FALSE]
  response <- response %*% (t(response) / gap)
  response <- (response + t(response)) / 2
  below <- sum(gap < 0)
  rising <- function(lambda) {
    precision <- rep(lambda, lengths(index))
    values <- eigen(response + diag(1 / precision, length(at)), symmetric = TRUE,
      only.values = TRUE)$values
    below + sum(values > 0) - length(at)
  }
  lambda <- penalty$lambda
  edf <- edf0 <- rep(NA_real_, length(lambda))
  held <- rep(FALSE, length(lambda))
  most <- NULL
  for (iter in seq_len(maxiter)) {
    m <- model(lambda)
    if (is.null(m)) break
    edf <- degrees(m, lambda)
    size <- vapply(own, function(j) sum(m$coefficients[j]^2), numeric(1))
    updated <- ifelse(size > 0, pmax(edf, 0) / size, Inf)
    if (iter == 1L) edf0 <- edf
    if (!loosen) updated <- pmax(updated, penalty$lambda)
    updated <- pmin(pmax(updated, 1e-8), upper)
    held[] <- FALSE
    if (any(updated < lambda)) {
      if (is.null(most)) most <- rising(lambda)
      if (rising(updated) > most) {
        # Each term that comes down on its own, the rest where they were: to
        # the first of its halvings back toward where it was, in logs, at
        # which the model rises along no more directions than it did, and
        # where it was if at none of them. More precision takes directions away
        # and never adds one, so the halvings rise up to one of them and not
        # from it on, and that one is searched for (`.ctFirstFalse()`).
        taken <- pmax(updated, lambda)
        for (g in which(updated < lambda)) {
          tries <- updated[g]
          while (log(lambda[g]) - log(tries[length(tries)]) >= tol)
            tries <- c(tries, sqrt(tries[length(tries)] * lambda[g]))
          first <- .ctFirstFalse(length(tries), function(k) {
            taken[g] <- tries[k]
            rising(taken) > most
          })
          # The last of them is within `tol` of where the term was. Taken
          # there untried, two terms held along one direction went on down
          # together by less than `tol` an iteration each, and a third term
          # followed them through every iteration.
          if (first <= length(tries)) taken[g] <- tries[first]
        }
        held <- taken > updated & updated < lambda
        updated <- taken
      }
    }
    change <- max(abs(log(updated) - log(lambda)))
    lambda <- updated
    if (change < tol) break
  }
  m <- model(lambda)
  if (is.null(m)) return(stay)
  point <- theta
  point[at] <- m$coefficients
  if (!is.null(given)) point[rest] <- theta[rest] + as.numeric(given %*%
    (datagradient[rest] - across %*% (m$coefficients - theta[at])))
  # The objective's own Hessian at the new precisions: the penalty is
  # quadratic, so this one is exact where `hessian` was.
  precision <- rep(lambda, lengths(index))
  kept <- data
  kept[cbind(at, at)] <- kept[cbind(at, at)] + precision
  list(lambda = lambda, edf = degrees(m, lambda), edf0 = edf0, point = point,
    hessian = -kept, iterations = iter,
    gain = .ctTIsmoothGain(penalty, lambda, proper, datagradient, theta),
    held = held)
}

# The data's information with each negative curvature at its size, the
# eigenvalue's sign turned: what a smoothing step's fixed point reads
# (`.ctTIsmoothLambda()`). Negative by the rule every other reader of a
# curvature has (`.ctBackendInformationSplit()`), and `data` itself where it
# has none, which is the usual case.
.ctTIsmoothProper <- function(data, split = .ctBackendInformationSplit(-data)) {
  if (is.null(split) || !any(split$negative)) return(data)
  down <- split$vectors[, split$negative, drop = FALSE]
  proper <- data - 2 * down %*% (t(down) * split$values[split$negative])
  (proper + t(proper)) / 2
}

# The first of 1 to `n` at which `test` is FALSE, or `n + 1` where it is TRUE
# at all of them, for a `test` that is TRUE up to one of them and FALSE from
# there on. The last is asked first: one call where nothing passes, and
# otherwise about log2(n) more.
.ctFirstFalse <- function(n, test) {
  if (n < 1L || test(n)) return(n + 1L)
  low <- 1L
  high <- n
  while (low < high) {
    mid <- (low + high) %/% 2L
    if (test(mid)) low <- mid + 1L else high <- mid
  }
  low
}

# What a smoothing step gains, on the quadratic model: the log posterior at its
# optimum less half the log determinant of the information, which the fixed
# point climbs (the marginal likelihood of the smoothing parameters, by
# Laplace's approximation), at `lambda` less at the parameters the step came
# with, and with it what the fit's own optimum still had to gain at those.
.ctTIsmoothGain <- function(penalty, lambda, data, datagradient, theta) {
  at <- unlist(penalty$index)
  # A direction with less curvature than this is read as having none, at both.
  floor <- .ctFlatDirectionRtol() * .ctTIsmoothLambdaMax(data)
  criterion <- function(lambda) {
    precision <- rep(lambda, lengths(penalty$index))
    information <- data
    information[cbind(at, at)] <- information[cbind(at, at)] + precision
    gradient <- datagradient
    gradient[at] <- gradient[at] - precision * theta[at]
    split <- .ctBackendInformationSplit(-information)
    if (is.null(split)) return(NULL)
    keep <- split$values > floor
    along <- as.numeric(crossprod(split$vectors[, keep, drop = FALSE], gradient))
    c(value = sum(log(precision)) / 2 - sum(precision * theta[at]^2) / 2 -
      sum(log(pmax(split$values, floor))) / 2,
      gap = sum(along^2 / split$values[keep]) / 2)
  }
  from <- criterion(penalty$lambda)
  to <- criterion(lambda)
  if (is.null(from) || is.null(to)) return(0)
  to[["value"]] + to[["gap"]] - from[["value"]]
}

# Where the pass after a smoothing step starts: where the step's quadratic model
# puts the optimum (`point`), halved back toward the last pass's optimum
# (`theta`) while the new objective (`value`) is lower there than at `theta`.
# The model is the curvature at `theta`, and a term in the dynamics can leave it
# far behind: on a cubic drift fitted as one monotone curve the first pass's
# point gave explosive dynamics, a log posterior of -44149 against -1419 at
# `theta` from one random start and none at all from another, which stopped the
# fit. A point the objective stops at is one without a value: the Laplace
# objective raises an error where a population covariance does not factor
# (`_laplace_popchols`), which is outside its support. At `theta` an error is
# the fit's, and is not caught.
.ctTIsmoothStart <- function(theta, point, value, halvings = 10L) {
  least <- value(theta)
  for (h in 0:halvings) {
    start <- theta + (point - theta) / 2^h
    if (isTRUE(tryCatch(value(start), error = function(e) NA_real_) >= least))
      return(start)
  }
  theta
}

# Whether the smoothing parameters have settled: the step gains less than a tenth
# of a standard error on its objective, where an estimate's error stops being
# negligible against its uncertainty (`.ctSubstepRoughGap`, the engine's
# `_CTSEM_RESOLUTION_CAP`). The passes end at that bar too. Judged by the change
# in a term's effective degrees of freedom instead, at a hundredth, the passes
# were asked for more than they resolve: on a monotone drift one ended 0.001
# from its optimum read 0.1 degrees of freedom from the next, and the fit met
# the pass limit on steps that gained under 0.003 (CT-SEM
# scripts/smooth-refit-settles-2026-12/). Not the change in the smoothing
# parameters themselves: a term at its linear limit takes any value beyond it at
# the same curve.
.ctTIsmoothSettled <- function(gfs) isTRUE(abs(gfs$gain) < .ctSubstepRoughGap)

# The most passes a fit's smoothing parameters take to settle, after which it is
# certified at those it has and says so (`.ctTIsmoothUnsettledText()`).
.ctTIsmoothMaxPasses <- 10L

.ctTIsmoothUnsettledText <- function(penalty, gfs, passes) {
  moved <- abs(gfs$edf - gfs$edf0)
  at <- which.max(moved)
  paste0("The smoothing parameters had not settled after ", passes, " passes: ",
    "the next would move ", penalty$term[at], " on ", penalty$param[at], " by ",
    signif(moved[at], 2), " effective degrees of freedom. The estimates are a ",
    "maximum at the parameters reached; ctFitUpdate(fit, refit = TRUE) goes on ",
    "from them.")
}

# The parameters whose curvature a smoothing step rests on: the parameters the
# smooths act on and every predictor coefficient on those (the terms'
# penalised coefficients and lines, and the other predictors' coefficients
# there, which share the curve's uncertainty), as positions in the free
# parameter vector.
.ctTIsmoothOwnParameters <- function(spec, npar) {
  penalty <- spec$penalty
  targets <- suppressWarnings(as.integer(penalty$parameter))
  effects <- spec$ti_effects
  shared <- if (!is.null(effects) && NROW(effects)) as.integer(
    effects$coefficient[as.integer(effects$parameter) %in% targets])
  cols <- suppressWarnings(as.integer(c(unlist(penalty$index), penalty$linear,
    shared, targets)))
  sort(unique(cols[!is.na(cols) & cols >= 1L & cols <= npar]))
}

# A curvature model with the smooths' own columns exact
# (`.ctTIsmoothOwnParameters()`, `.ctBackendHessianColumns()`), for a smoothing
# step taken where the exact Hessian is dear and the matrix in hand is the
# finish's Krylov model. The step reads the coefficients' posterior variances
# and where they move to, and a model built from the units' scores is no
# Hessian there. On the affect pilot's tied fit (819 parameters, six terms),
# from smoothing parameters of 10 the exact Hessian's step is 138, 9.3 and 2.4
# with three terms at the linear limit; a Krylov model of ten products gave
# 5390, 29 and 5.9 with none at the limit, one of 48 products started from the
# exact step's values moved those three to the same, and the passes that followed moved one term from 20 to 25390 to 1e-8
# to 158, each pass one to three hours.
#
# The exact columns go into the model as a block BFGS update: the result has
# those columns exactly, keeps the model's covariance of the other parameters,
# and is positive definite where the model and the exact block are. Writing
# the columns over the model's keeps its conditional precision of the others
# instead, and where that is too small the coefficients' variances come out
# negative: on the tied fit's exact Hessian with every eigenvalue moved by a
# factor of two or so (sd 0.25 in log10), the update gave 119, 9.1 and 2.1
# with the same three terms at the limit, and overwriting gave 324, 16 and
# 3.2 with none. The other coefficients on the smooths' targets and the
# targets themselves are part of the block: with the penalised coefficients
# alone the same test gave negative degrees of freedom.
#
# The columns are cheap beside a pass: a coefficient's is its target's score
# differences weighted by the predictor (`_laplace_ti_derivable`), so two
# gradients a target. `hessian` comes back unchanged where the columns cannot
# be had or their own block is not a maximum's.
.ctTIsmoothExactColumns <- function(spec, hessian, theta, cores = NA_integer_,
  modes = NULL) {
  cols <- .ctTIsmoothOwnParameters(spec, length(theta))
  if (!length(cols)) return(hessian)
  # On the modes of the run that ended at `theta` (`.ctJuliaResultModes()`),
  # as the rest of the curvature is read.
  .ctJuliaHoldModes(spec, modes)
  exact <- try(.ctBackendWithMaxChunks(cores,
    .ctBackendHessianColumns(spec, theta, cols)), silent = TRUE)
  if (inherits(exact, "try-error") || !is.matrix(exact) ||
      !identical(dim(exact), c(length(theta), length(cols))) ||
      !all(is.finite(exact))) return(hessian)
  # As informations: the model's, and the exact columns with their own block
  # symmetric.
  model <- -(hessian + t(hessian)) / 2
  own <- -exact
  block <- (own[cols, , drop = FALSE] + t(own[cols, , drop = FALSE])) / 2
  own[cols, ] <- block
  blockroot <- tryCatch(chol(block), error = function(e) NULL)
  if (is.null(blockroot)) return(hessian)
  mine <- model[, cols, drop = FALSE]
  # The model's own block inverted over the directions it has curvature in.
  e <- eigen(model[cols, cols, drop = FALSE], symmetric = TRUE)
  keep <- e$values > max(e$values, 0) * 1e-12
  modelinverse <- e$vectors[, keep, drop = FALSE] %*%
    (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
  updated <- model - mine %*% modelinverse %*% t(mine) +
    own %*% chol2inv(blockroot) %*% t(own)
  -(updated + t(updated)) / 2
}

# The inverse of a penalised information over the directions the data give it
# curvature in, by the rule the certification and the intervals read
# (`.ctBackendInformationSplit()`); NULL where there are none. A large fit's
# information has directions without curvature: `solve()` refused the affect
# pilot's 903 parameters (reciprocal condition 1.5e-16, 2026-11-02) after an
# 11-hour optimisation, and the fit was lost. Those directions move neither
# the quadratic model's optimum nor its variances, as the certification's gap
# leaves them out.
.ctTIsmoothInverse <- function(information) {
  split <- .ctBackendInformationSplit(-information)
  if (is.null(split) || !any(split$trusted)) return(NULL)
  Q <- split$vectors[, split$trusted, drop = FALSE]
  Q %*% (t(Q) / split$values[split$trusted])
}

# The smooths with each target's smoothing parameter from `penalty`, by
# parameter name, for `.ctTIsmoothPenalty()` to start a refit from.
.ctTIsmoothKeepLambda <- function(smooths, penalty) {
  for (name in names(smooths)) {
    rows <- penalty$covariate %in% name
    if (any(rows)) smooths[[name]]$lambda <- stats::setNames(
      as.list(penalty$lambda[rows]), penalty$param[rows])
  }
  smooths
}

# The smooths' table a fit reports: per term and target, its smoothing
# parameter, the penalised coefficients' sd, and the effective degrees of
# freedom of the curve's departure from a line (the line adds one more).
.ctTIsmoothReport <- function(penalty, hessian = NULL, theta = NULL) {
  if (is.null(penalty) || !nrow(penalty)) return(NULL)
  edf <- penalty$edf
  if (is.null(edf) && !is.null(hessian) && !is.null(theta)) {
    information <- -(hessian + t(hessian)) / 2
    V <- tryCatch(solve(information), error = function(e) NULL)
    if (!is.null(V)) edf <- vapply(seq_len(nrow(penalty)), function(g)
      length(penalty$index[[g]]) - penalty$lambda[g] *
        sum(diag(V)[penalty$index[[g]]]), numeric(1))
  }
  # A TI smooth's line is a coefficient of its own, unpenalised; an s() term
  # has none.
  ti <- .ctSmoothKind(penalty) %in% "ti"
  data.frame(term = penalty$term, param = penalty$param,
    k = penalty$m + ifelse(ti, 2L, 0L), lambda = penalty$lambda,
    sd = 1 / sqrt(penalty$lambda),
    edf = if (is.null(edf)) NA_real_ else edf + ifelse(ti, 1, 0),
    stringsAsFactors = FALSE)
}

# The summary's table of smooth terms: per term and target, the effective
# degrees of freedom (the line included), the penalised coefficients' sd, and
# for a TI smooth an approximate test of the whole term, Wood's (2013): the
# Wald statistic of the curve's values at the persons' covariate values, on
# the leading `round(edf)` directions of their covariance, against a
# chi-square on as many. The coefficients' covariance is the fit's, inverse of
# the penalised curvature, taken on the directions that have curvature where
# the fit left some flat (`.ctTIsmoothCovariance()`); a term whose
# coefficients lie along a flat direction gets no test. An s() term in a cell
# gets no test: its curve is
# informed through the dynamics, weakly and only where the states spend time,
# so the directions the statistic keeps are its tails, left to the penalty. A
# cubic drift the data supported by 6.3 nats over a line (likelihood ratio p
# about 0.004) read p = 0.14 on the curve's values at the filtered states, and
# 0.99 on its coefficients. NULL without smooths.
.ctTIsmoothSummary <- function(object) {
  spec <- .ctBackendSpec(object)
  penalty <- spec$penalty
  if (is.null(penalty) || !nrow(penalty)) return(NULL)
  report <- .ctTIsmoothReport(penalty)
  raw <- as.numeric(.ctFitRawEstimate(object))
  hessian <- object$uncertainty$hessian
  covariance <- if (!is.null(hessian)) .ctTIsmoothCovariance(hessian)
  V <- covariance$V
  kind <- .ctSmoothKind(penalty)
  test <- t(vapply(seq_len(nrow(penalty)), function(g) {
    none <- c(NA_real_, NA_real_, NA_real_)
    if (is.null(V) || !kind[g] %in% "ti" || !is.finite(report$edf[g])) return(none)
    j <- c(penalty$linear[g], penalty$index[[g]])
    k <- c(penalty$linearpredictor[g], penalty$predictors[[g]])
    keep <- !is.na(j) & !is.na(k)
    if (!any(keep)) return(none)
    j <- j[keep]
    if (any(covariance$flat[j] > 1e-6)) return(none)
    X <- as.matrix(spec$tipred_data)[, k[keep], drop = FALSE]
    # The values' covariance X V X' has the eigenvalues of R V R', X = QR.
    q <- qr(X)
    R <- qr.R(q)[, order(q$pivot), drop = FALSE]
    W <- R %*% V[j, j] %*% t(R)
    eig <- eigen((W + t(W)) / 2, symmetric = TRUE)
    r <- max(1L, min(nrow(R), round(report$edf[g])))
    projected <- crossprod(eig$vectors[, seq_len(r), drop = FALSE], R %*% raw[j])
    statistic <- sum(projected^2 / pmax(eig$values[seq_len(r)],
      .Machine$double.eps * eig$values[1L]))
    c(statistic, r, stats::pchisq(statistic, r, lower.tail = FALSE))
  }, numeric(3)))
  # How much of the target's variance over persons the term accounts for, on
  # the raw scale: the spread of its values at the persons' covariate values,
  # against that plus the random effects' variance at every level.
  popcov <- tryCatch(.ctBackendRawPopCov(object, matrix(raw, nrow = 1L)),
    error = function(e) NULL)
  share <- vapply(seq_len(nrow(penalty)), function(g) {
    if (!kind[g] %in% "ti") return(NA_real_)
    j <- c(penalty$linear[g], penalty$index[[g]])
    k <- c(penalty$linearpredictor[g], penalty$predictors[[g]])
    keep <- !is.na(j) & !is.na(k)
    values <- as.numeric(as.matrix(spec$tipred_data)[, k[keep], drop = FALSE] %*%
      raw[j[keep]])
    explained <- mean((values - mean(values))^2)
    random <- sum(vapply(popcov, function(level) {
      at <- match(penalty$param[g], level$param)
      if (is.na(at)) 0 else level$cov[at, at]
    }, numeric(1)))
    explained / (explained + random)
  }, numeric(1))
  out <- data.frame(edf = report$edf, sd = report$sd, share = share,
    chisq = test[, 1L], df = test[, 2L], p = test[, 3L])
  rownames(out) <- paste0(report$term, ifelse(kind %in% "ti", " on ", " in "),
    report$param)
  out
}

# The covariance a smooth's test reads: the inverse of the penalised curvature
# `-hessian`. Where that is singular, the inverse on the directions with
# curvature, and `flat`, each parameter's share of the directions without. An
# error sd at zero is such a direction: it lies along that parameter alone, so
# the other parameters' covariance is the curvature's without it, and a
# smooth's test does not depend on it. NULL where the curvature is not finite.
.ctTIsmoothCovariance <- function(hessian) {
  A <- -(hessian + t(hessian)) / 2
  if (!all(is.finite(A))) return(NULL)
  V <- tryCatch(solve(A), error = function(e) NULL)
  if (!is.null(V)) return(list(V = V, flat = numeric(nrow(A))))
  eig <- eigen(A, symmetric = TRUE)
  keep <- abs(eig$values) > max(abs(eig$values)) * sqrt(.Machine$double.eps)
  if (!any(keep)) return(NULL)
  vectors <- eig$vectors[, keep, drop = FALSE]
  list(V = vectors %*% (t(vectors) / eig$values[keep]),
    flat = rowSums(eig$vectors[, !keep, drop = FALSE]^2))
}

# The prediction columns of every smooth, for the reports that list linear
# predictor effects and should not list these one column at a time.
.ctTIsmoothColumns <- function(model) {
  unlist(lapply(model$TIsmooths, `[[`, "columns"), use.names = FALSE)
}

# The smooth `whichTIpreds` selects in ctTIpredEffects(): by its covariate's
# name, or by any of its columns. NULL when it selects none; an error when it
# mixes a smooth with other predictors.
.ctTIsmoothSelected <- function(model, whichTIpreds) {
  smooths <- model$TIsmooths
  if (!length(smooths)) return(NULL)
  names <- if (is.character(whichTIpreds)) whichTIpreds else
    model$TIpredNames[whichTIpreds]
  hit <- unique(c(intersect(names, names(smooths)),
    stats::na.omit(.ctTIsmoothOfColumn(smooths, names))))
  if (!length(hit)) return(NULL)
  own <- c(hit, smooths[[hit[1L]]]$columns)
  if (length(hit) > 1L || !all(names %in% own)) stop("whichTIpreds selects a ",
    "smooth term with other predictors; select s(", hit[1L], ") alone by naming ",
    hit[1L], ".", call. = FALSE)
  smooths[[hit[1L]]]
}

# Each person's own value of the plotted parameters or matrix cells, at their
# covariate value: long format, `x`, `value`, `variable` as ctPlotArrayGG()
# names its lines.
.ctTIsmoothPersons <- function(fit, smooth, labels, parmatrices) {
  spec <- .ctBackendSpec(fit)
  model <- .ctBackendModel(fit)
  first <- !duplicated(spec$data[[model$subjectIDname]])
  x <- as.numeric(spec$data[[smooth$covariate]][first])
  values <- if (isTRUE(parmatrices)) {
    extracted <- suppressMessages(ctExtract(.ctTIsmoothPointFit(fit),
      subjectMatrices = TRUE))
    vapply(labels, function(label) {
      cell <- regmatches(label, regexec("^([A-Za-z]+)\\[([0-9]+),([0-9]+)\\]$", label))[[1L]]
      if (length(cell) != 4L) return(rep(NA_real_, length(x)))
      array <- extracted[[paste0("subj_", cell[2L])]]
      if (is.null(array)) return(rep(NA_real_, length(x)))
      as.numeric(array[1L, , as.integer(cell[3L]), as.integer(cell[4L])])
    }, numeric(length(x)))
  } else {
    pars <- suppressMessages(suppressWarnings(ctSubjectPars(fit)))
    vapply(labels, function(label) if (label %in% dimnames(pars)[[3L]])
      as.numeric(pars[1L, , label]) else rep(NA_real_, length(x)),
      numeric(length(x)))
  }
  values <- matrix(values, nrow = length(x))
  out <- data.frame(x = rep(x, ncol(values)), value = as.numeric(values),
    variable = factor(rep(labels, each = length(x)), levels = labels))
  # Persons without a value of the covariate have no place on its axis.
  out[is.finite(out$value) & is.finite(out$x), , drop = FALSE]
}

# The fit at its estimate alone, for a report that wants point values.
.ctTIsmoothPointFit <- function(fit) {
  fit$estimate$rawposterior <- NULL
  fit
}

# A line per target: the smooth's effective degrees of freedom and test.
.ctTIsmoothSubtitle <- function(fit, smooth) {
  table <- .ctTIsmoothSummary(fit)
  if (is.null(table)) return(NULL)
  rows <- grepl(paste0("^s\\(", smooth$covariate, "\\) on "), rownames(table))
  if (!any(rows)) return(NULL)
  paste(sprintf("%s: edf %.1f, p %s", rownames(table)[rows], table$edf[rows],
    format.pval(table$p[rows], digits = 2)), collapse = "; ")
}
