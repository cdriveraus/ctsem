# Smooth functions of states and time dependent predictors ---------------------
#
# `s(x)` or `s(x, k = 10)` in a cell's expression is a smooth curve in `x` -- a
# latent state, a time dependent predictor, or an expression of them -- with
# no constant or linear part: the cell's other parameters carry those, as in
# `CINT = 'cint + s(eta1)'` with `PARS = 'cint'`, beside a free drift. Any
# cell that can be an expression can hold one: a term becomes expression text
# and free parameters before the model is set up (`.ctStateSmoothExpand()`),
# and every reader after that -- the Jacobians, the filter, the Laplace route,
# generation -- takes it as any other expression.
#
# The curve is k Gaussian bumps spread evenly over where `x` goes, less their
# least-squares line over that range, reparameterised so that the penalty,
# the integrated squared second derivative over the range, is the identity on
# its coefficients: the TI smooth's mixed-model form (R/ctTIpredSmooth.R), so
# the Fellner-Schall passes that estimate a TI smooth's smoothing parameter
# estimate this one's unchanged. Bumps rather than B-splines: the Laplace
# gradient differentiates the dynamics three times in the state, and a cubic
# spline's third derivative jumps at its knots. Beyond the range the bumps
# vanish and the curve goes on along its line.
#
# Where `x` goes is read off the data the model first meets, by a fit with
# every term at its smoothest, whose filtered states `x` is evaluated at
# (`.ctStateSmoothPlace()`, `.ctStateSmoothPilot()`). The basis is then kept on the model
# (`$statesmooths`), so a refit, prediction and generation from the fit
# evaluate the same curve.
#
# `s(x, name = 'f')` names its curve: every s() of that name, in any cell and
# of any argument, is one curve -- one basis placed over all their arguments'
# values, one set of coefficients (`f_1`, `f_2`, ...) and one smoothing
# parameter -- so two partners can share a response curve, or a mean and a
# variance one shape. `ds(x, name = 'f')` is that curve's slope in its
# argument at `x`. An s() without a name is a curve of its own, with
# coefficients `smooth<i>_<m>` numbered by the term's place in the model.
# A free multiplier `b` of a named curve defeats the penalty, which holds the
# coefficients and leaves `b` free: on three processes with a cubic drift the
# smoothing passes took `b * ds(f)` from b = 4 to 236, still rising, the
# coefficients shrinking with it. With `priors = TRUE` it converged at 0.4 to
# 0.5 (0.3 in the data), which is what `?ctModel` says to use.
#
# `s(x, monotone = TRUE)` is a curve that only rises or only falls, with its
# own line: `scale * F(x)`, F rising, zero at the centre of the range, its
# slope a smooth blend of `exp(l_j)` at k knots over the range,
#
#   F'(v) = sum_j exp(l_j) w_j(v),   l_j = trend (t_j - c) + (Z b)_j,
#
# `w_j` the logistic partition of unity whose steps sit half way between the
# knots, each half a knot step wide. The `w_j` integrate to softplus terms, so
# F is a closed form in `log1p_exp`, smooth in `x` to every order, and rising
# whatever the coefficients. `scale` (any sign) and `trend` are unpenalised:
# the smoothest curve is `scale * (exp(trend (x - c)) - 1) / trend` across the
# knots, a straight line at trend 0. The penalty, the integrated squared second
# derivative of the log slope over the range, is the identity on `b`
# (coefficients `f_scale`, `f_trend`, `f_1`, ...). The engine's shaped
# response transform (`_ResponseSpline`, binary_measurement.jl) is the same
# curve.
#
# In RESPONSE's power column, `s(k = 6)` is a censored item's response
# transform with a shape: that curve in `u = log(1 + y - L)`, `y` the recorded
# value and `L` the floor, zero at `u = 0` with its slope there set to one, as
# the power transform's is, so the transform's scale stays fixed. Its trend is
# in the power column, so the smoothest transform is close to the power
# transform.
# Its knots are placed on the recorded values, its values sent to the engine
# as RESPONSE's columns past the power, and a transform is always monotone,
# since the likelihood needs it one to one.

.ctStateSmoothDefaultK <- 10L
.ctStateSmoothMinK <- 4L

# Text that calls s() or ds(), not a name ending in s.
.CT_STATESMOOTH_RE <- "(^|[^A-Za-z0-9_.])d?s\\s*\\("

.ctStateSmoothHas <- function(model) {
  any(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(model$pars$param), ""),
    perl = TRUE))
}

# `e` with `f` applied to each s() and ds() call, outermost first; the calls
# `f` returns are not searched again.
.ctStateSmoothWalk <- function(e, f) {
  if (!is.call(e)) return(e)
  if (identical(e[[1L]], as.name("s")) || identical(e[[1L]], as.name("ds")))
    return(f(e))
  for (j in seq_along(e)[-1L]) {
    if (identical(e[[j]], quote(expr = ))) next
    e[[j]] <- .ctStateSmoothWalk(e[[j]], f)
  }
  e
}

# One s() or ds() call's argument, as text (NULL in RESPONSE), its basis
# size, whether the size was given, its curve's name (NULL for none), whether
# it is the slope, whether it is monotone and whether it is a response
# transform.
.ctStateSmoothArgs <- function(call, cell) {
  deriv <- identical(call[[1L]], as.name("ds"))
  fn <- if (deriv) "ds()" else "s()"
  response <- startsWith(cell, "RESPONSE[")
  m <- tryCatch(match.call(function(x, k = .ctStateSmoothDefaultK, name = NULL,
    monotone = FALSE) NULL, call), error = function(e) stop(cell, ": ", fn,
      " takes the variable to smooth and optionally k, the size of its basis, ",
      "name, the curve's name, and monotone: ", deparse(call), call. = FALSE))
  monotone <- if (is.null(m$monotone)) response else eval(m$monotone, baseenv())
  if (!isTRUE(monotone) && !isFALSE(monotone)) stop(cell, ": monotone in ",
    deparse(call), " must be TRUE or FALSE.", call. = FALSE)
  if (response) {
    if (deriv) stop(cell, ": RESPONSE takes s(), the transform's shape; ds() ",
      "is a curve's slope in another cell.", call. = FALSE)
    if (!grepl(",2\\]$", cell)) stop(cell, ": s() in RESPONSE goes in the ",
      "power column, column 2.", call. = FALSE)
    if (!is.null(m$x)) stop(cell, ": s() in RESPONSE takes no variable, since ",
      "it is a curve in the item's recorded value, as in s(k = 6).", call. = FALSE)
    if (!monotone) stop(cell, ": a response transform must be monotone, ",
      "because each recorded value has to map to one latent response. For a ",
      "measurement that is not monotone in the latent state, put s() of the ",
      "state in MANIFESTMEANS.", call. = FALSE)
  } else if (is.null(m$x)) stop(cell, ": ", fn, " needs the variable to smooth, ",
    "as in ", if (deriv) "ds(eta1, name = 'f')." else "s(eta1).", call. = FALSE)
  k <- if (is.null(m$k)) .ctStateSmoothDefaultK else eval(m$k, baseenv())
  if (!is.numeric(k) || length(k) != 1L || k != round(k) ||
      k < .ctStateSmoothMinK) stop(cell, ": k in ", deparse(call), " must be a ",
    "whole number of at least ", .ctStateSmoothMinK, ".", call. = FALSE)
  name <- m$name
  if (is.name(name)) name <- as.character(name)
  if (!is.null(name) && !(is.character(name) && length(name) == 1L &&
      grepl("^[A-Za-z][A-Za-z0-9_]*$", name))) stop(cell, ": name in ",
    deparse(call), " must be a name of letters, digits and underscores, ",
    "starting with a letter.", call. = FALSE)
  if (deriv && is.null(name)) stop(cell, ": ds() is the slope of a named ",
    "curve, so it needs the curve's name, as in ds(eta1, name = 'f').",
    call. = FALSE)
  list(x = if (!response) paste(deparse(m$x, width.cutoff = 500L), collapse = ""),
    k = as.integer(k), kgiven = !is.null(m$k), name = name, deriv = deriv,
    monotone = monotone, response = response)
}

# The model's s() and ds() terms in order: each with its cell, argument, k,
# curve name and whether it is the slope. The terms of one name share the k
# any of them gives.
.ctStateSmoothTerms <- function(model) {
  pars <- model$pars
  rows <- which(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(pars$param), ""),
    perl = TRUE))
  out <- list()
  for (r in rows) {
    cell <- paste0(pars$matrix[r], "[", pars$row[r], ",", pars$col[r], "]")
    tree <- tryCatch(str2lang(as.character(pars$param[r])), error = function(e)
      stop(cell, " could not be read as an expression: ", pars$param[r],
        call. = FALSE))
    if (pars$matrix[r] %in% "RESPONSE" && !(is.call(tree) &&
        identical(tree[[1L]], as.name("s")))) stop(cell, ": s() in RESPONSE is ",
      "the whole cell, as in 's(k = 6)'.", call. = FALSE)
    .ctStateSmoothWalk(tree, function(call) {
      out[[length(out) + 1L]] <<- c(list(cell = cell), .ctStateSmoothArgs(call, cell))
      call
    })
  }
  names <- unique(unlist(lapply(out, `[[`, "name")))
  for (nm in names) {
    of <- which(vapply(out, function(t) identical(t$name, nm), logical(1)))
    given <- unique(vapply(out[of], function(t) if (t$kgiven) t$k else NA_integer_,
      integer(1)))
    given <- given[!is.na(given)]
    if (length(given) > 1L) stop("The curve '", nm, "' is given different k (",
      paste(given, collapse = ", "), "); give k once, or the same each time.",
      call. = FALSE)
    if (length(given)) for (i in of) out[[i]]$k <- given
    for (field in c("monotone", "response")) {
      if (length(unique(vapply(out[of], `[[`, logical(1), field))) > 1L) stop(
        "The curve '", nm, "' is ", if (field == "monotone") "monotone in some " else
          "a response transform in some ", "cells and not in others; a curve ",
        "is one kind throughout.", call. = FALSE)
    }
  }
  for (i in seq_along(out)) out[[i]]$kgiven <- NULL
  out
}

# Which curve each term belongs to: its name, or for an unnamed term its
# place among the terms.
.ctStateSmoothCurves <- function(terms) {
  vapply(seq_along(terms), function(i) if (is.null(terms[[i]]$name))
    paste0("smooth", i) else terms[[i]]$name, "")
}

.ctStateSmoothKey <- function(term) paste(term$cell, if (is.null(term$x)) "" else
  term$x, term$k, if (is.null(term$name)) "" else term$name, isTRUE(term$deriv),
  isTRUE(term$monotone), sep = "\r")

# The kept terms, where every term the model holds has one with its basis.
.ctStateSmoothKept <- function(model) {
  terms <- .ctStateSmoothTerms(model)
  kept <- model$statesmooths
  if (!length(terms) || length(kept) != length(terms)) return(NULL)
  if (!identical(vapply(kept, .ctStateSmoothKey, ""), vapply(terms, .ctStateSmoothKey, "")))
    return(NULL)
  if (any(vapply(kept, function(t) is.null(t$basis), logical(1)))) return(NULL)
  kept
}

# The basis for values `v` of the argument: centres, width, each bump's line
# over the range, and the map from the coefficients to the bumps' weights.
.ctStateSmoothBuild <- function(v, k, label) {
  v <- as.numeric(v)
  v <- v[is.finite(v)]
  if (length(unique(v)) < k) stop(label, " takes fewer than k = ", k,
    " distinct values in the data; lower k.", call. = FALSE)
  limits <- as.numeric(stats::quantile(v, c(0.005, 0.995)))
  span <- diff(limits)
  if (!(span > 0)) stop(label, " does not vary in the data.", call. = FALSE)
  limits <- limits + c(-0.1, 0.1) * span
  centres <- seq(limits[1L], limits[2L], length.out = k)
  width <- centres[2L] - centres[1L]
  grid <- seq(limits[1L], limits[2L], length.out = 401L)
  # Trapezoid weights: the curvature of a bump centred at an end is largest
  # there, and with the ends at full weight the penalty was 2.5% off.
  w <- rep(grid[2L] - grid[1L], length(grid))
  w[c(1L, length(grid))] <- w[1L] / 2
  z <- outer(grid, centres, "-") / width
  bump <- exp(-0.5 * z^2)
  curvature <- bump * (z^2 - 1) / width^2
  X <- cbind(1, grid)
  line <- qr.coef(qr(X * sqrt(w)), bump * sqrt(w))
  resid <- bump - X %*% line
  # The functions the bumps less their lines span, made orthonormal over the
  # range, then rotated and scaled so that the penalty is the identity.
  G <- crossprod(resid * sqrt(w))
  eg <- eigen((G + t(G)) / 2, symmetric = TRUE)
  keep <- eg$values > 1e-9 * max(eg$values)
  C <- eg$vectors[, keep, drop = FALSE] %*% diag(1 / sqrt(eg$values[keep]),
    sum(keep))
  S <- crossprod((curvature %*% C) * sqrt(w))
  es <- eigen((S + t(S)) / 2, symmetric = TRUE)
  pen <- es$values > 1e-8 * max(es$values)
  transform <- C %*% es$vectors[, pen, drop = FALSE] %*%
    diag(1 / sqrt(es$values[pen]), sum(pen))
  # One scale for all coefficients: the smoothest curve has unit spread over
  # the range, as a TI smooth's columns do over persons.
  spread <- sqrt(colMeans((resid %*% transform)^2))
  transform <- signif(transform / max(spread), 8)
  list(centres = signif(centres, 10), width = signif(width, 10),
    alpha = signif(line[1L, ], 10), beta = signif(line[2L, ], 10),
    transform = transform, range = limits, k = k)
}

# The curve's columns at values `x` of the argument: one row per value, one
# column per coefficient.
.ctStateSmoothColumns <- function(basis, x) {
  z <- outer(as.numeric(x), basis$centres, "-") / basis$width
  shape <- exp(-0.5 * z^2) - matrix(basis$alpha, length(x), basis$k, byrow = TRUE) -
    outer(as.numeric(x), basis$beta)
  shape %*% basis$transform
}

# The curve as an expression in `x` and coefficients `coefs`.
.ctStateSmoothCall <- function(term, coefs) {
  b <- term$basis
  x <- str2lang(term$x)
  plus <- function(a, c) call("+", a, c)
  bumps <- lapply(seq_len(b$k), function(j) {
    weight <- Reduce(plus, Map(function(t, nm) call("*", t, as.name(nm)),
      b$transform[j, ], coefs))
    shape <- call("-", call("-", call("exp", call("*", -0.5,
      call("^", call("/", call("(", call("-", x, b$centres[j])), b$width), 2))),
      b$alpha[j]), call("*", b$beta[j], call("(", x)))
    call("*", call("(", weight), call("(", shape))
  })
  call("(", Reduce(plus, bumps))
}

# The curve's slope in its argument, as columns like `.ctStateSmoothColumns()`.
.ctStateSmoothSlopes <- function(basis, x) {
  z <- outer(as.numeric(x), basis$centres, "-") / basis$width
  shape <- -z * exp(-0.5 * z^2) / basis$width -
    matrix(basis$beta, length(x), basis$k, byrow = TRUE)
  shape %*% basis$transform
}

# The curve's slope in its argument as an expression in `x` and `coefs`: each
# bump's derivative, less its line's slope.
.ctStateSmoothSlopeCall <- function(term, coefs) {
  b <- term$basis
  x <- str2lang(term$x)
  plus <- function(a, c) call("+", a, c)
  bumps <- lapply(seq_len(b$k), function(j) {
    weight <- Reduce(plus, Map(function(t, nm) call("*", t, as.name(nm)),
      b$transform[j, ], coefs))
    z <- call("(", call("/", call("(", call("-", x, b$centres[j])), b$width))
    shape <- call("-", call("*", call("/", call("-", z), b$width),
      call("exp", call("*", -0.5, call("^", z, 2)))), b$beta[j])
    call("*", call("(", weight), call("(", shape))
  })
  call("(", Reduce(plus, bumps))
}

# A monotone curve's transition width over its knot step: the engine's
# `_RS_WIDTH`.
.ctMonotoneWidth <- 0.5

# The basis of a monotone curve for values `v` of its argument: k knots evenly
# over the range, their step, the anchor where the curve is zero (the range's
# centre unless given) and the map from the penalised coefficients to the
# knots' log slopes, which leaves out a constant and a line in the knots.
.ctStateSmoothBuildMonotone <- function(v, k, label, anchor = NULL) {
  v <- as.numeric(v)
  v <- v[is.finite(v)]
  if (length(unique(v)) < k) stop(label, " takes fewer than k = ", k,
    " distinct values in the data; lower k.", call. = FALSE)
  limits <- as.numeric(stats::quantile(v, c(0.005, 0.995)))
  span <- diff(limits)
  if (!(span > 0)) stop(label, " does not vary in the data.", call. = FALSE)
  limits <- limits + c(-0.1, 0.1) * span
  start <- signif(limits[1L], 10)
  step <- signif(diff(limits) / (k - 1), 10)
  if (is.null(anchor)) anchor <- signif(mean(limits), 10)
  # The integrated squared second derivative of the log slope, from the knots'
  # second differences: its null space is a constant and a line, which the
  # scale and the trend carry.
  D <- diff(diag(k), differences = 2L) / step^2
  S <- crossprod(D) * step
  es <- eigen((S + t(S)) / 2, symmetric = TRUE)
  pen <- es$values > 1e-8 * max(es$values)
  transform <- es$vectors[, pen, drop = FALSE] %*% diag(1 / sqrt(es$values[pen]),
    sum(pen))
  # One scale for all coefficients: the smoothest shape moves the log slope by
  # one unit over the knots, root mean square.
  spread <- sqrt(colMeans(transform^2))
  transform <- signif(transform / max(spread), 8)
  list(start = start, step = step, anchor = anchor, transform = transform,
    range = limits, k = k, monotone = TRUE)
}

.ctMonotoneKnots <- function(basis) basis$start + (seq_len(basis$k) - 1L) * basis$step

# The curve's log slopes at its knots, as expressions in `trend` (a name, or
# NULL for none) and the penalised coefficients `shape`.
.ctMonotoneLogSlopes <- function(basis, trend, shape) {
  t <- .ctMonotoneKnots(basis) - basis$anchor
  plus <- function(a, c) call("+", a, c)
  lapply(seq_len(basis$k), function(j) {
    parts <- Map(function(w, nm) call("*", w, as.name(nm)), basis$transform[j, ], shape)
    if (!is.null(trend)) parts <- c(list(call("*", t[j], as.name(trend))), parts)
    Reduce(plus, parts)
  })
}

# A monotone curve as an expression in `x` and its coefficients `coefs`
# (scale, trend, then the penalised ones), or with `slope` its slope in `x`:
#
#   F(x) = E_1 (x - c) + sum_{j < k} (E_{j+1} - E_j) tau (sp((x - e_j) / tau)
#            - sp((c - e_j) / tau)),
#
# `E_j` the knots' slopes, `e_j` the edges half way between knots, `sp` the
# softplus `log1p_exp`, whose derivative `inv_logit` gives the slope.
.ctStateSmoothMonotoneCall <- function(term, coefs, slope = FALSE) {
  b <- term$basis
  x <- str2lang(term$x)
  plus <- function(a, c) call("+", a, c)
  E <- lapply(.ctMonotoneLogSlopes(b, coefs[2L], coefs[-(1:2)]),
    function(l) call("exp", call("(", l)))
  tau <- .ctMonotoneWidth * b$step
  knots <- .ctMonotoneKnots(b)
  first <- if (slope) E[[1L]] else call("*", E[[1L]], call("(", call("-", x, b$anchor)))
  steps <- lapply(seq_len(b$k - 1L), function(j) {
    edge <- knots[j] + b$step / 2
    z <- call("/", call("(", call("-", x, edge)), tau)
    shape <- if (slope) call("inv_logit", z) else {
      at <- (b$anchor - edge) / tau
      call("*", tau, call("(", call("-", call("log1p_exp", z),
        signif(max(at, 0) + log1p(exp(-abs(at))), 15))))
    }
    call("*", call("(", call("-", E[[j + 1L]], E[[j]])), shape)
  })
  call("(", call("*", as.name(coefs[1L]), call("(", Reduce(plus, steps, first))))
}

# `model` with every s() and ds() written out from its kept basis and each
# curve's coefficients declared once as PARS cells (`<name>_<m>`, or
# `smooth<i>_<m>` for an unnamed term), and each kept term told its
# coefficients' names (`coefs`).
.ctStateSmoothExpand <- function(model) {
  if (!.ctStateSmoothHas(model)) return(model)
  terms <- .ctStateSmoothKept(model)
  if (is.null(terms)) stop("The model's s() terms have no basis yet: their basis ",
    "is placed by ctFit() on the data it fits, so generate from or predict with ",
    "a fit of the model.", call. = FALSE)
  pars <- model$pars
  taken <- .ctSpecParsLabels(pars)
  curves <- .ctStateSmoothCurves(terms)
  rows <- which(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(pars$param), ""),
    perl = TRUE))
  i <- 0L
  # A response transform's knot cells, by manifest row.
  knotcells <- list()
  for (r in rows) {
    tree <- .ctStateSmoothWalk(str2lang(as.character(pars$param[r])), function(call) {
      i <<- i + 1L
      t <- terms[[i]]
      shape <- paste0(curves[i], "_", seq_len(ncol(t$basis$transform)))
      lead <- if (isTRUE(t$response)) "trend" else if (isTRUE(t$monotone))
        c("scale", "trend") else character(0)
      names <- c(if (length(lead)) paste0(curves[i], "_", lead), shape)
      if (any(names %in% taken)) stop("PARS already declares ",
        names[names %in% taken][1L], ", a name s() terms use.", call. = FALSE)
      terms[[i]]$coefs <<- names
      terms[[i]]$penalised <<- shape
      if (isTRUE(t$response)) {
        knotcells[[as.character(pars$row[r])]] <<- vapply(
          .ctMonotoneLogSlopes(t$basis, NULL, shape),
          function(l) paste(deparse(l, width.cutoff = 500L), collapse = ""), "")
        as.name(names[1L])
      } else if (isTRUE(t$monotone)) {
        .ctStateSmoothMonotoneCall(t, names, slope = isTRUE(t$deriv))
      } else if (isTRUE(t$deriv)) .ctStateSmoothSlopeCall(t, names) else
        .ctStateSmoothCall(t, names)
    })
    pars$param[r] <- paste(deparse(tree, width.cutoff = 500L), collapse = "")
  }
  coefs <- unique(unlist(lapply(terms, `[[`, "coefs"), use.names = FALSE))
  # A response transform's trend is its power, whose raw zero is 1, the
  # linear scale, as RESPONSE's own power cell has it.
  responsetrend <- unlist(lapply(terms, function(t) if (isTRUE(t$response))
    t$coefs[1L]))
  pars <- .ctStateSmoothDeclare(pars, coefs,
    ifelse(coefs %in% responsetrend, "1 + param", "param"))
  effects <- grep("_effect$", names(pars), value = TRUE)
  # The knot values of shaped response transforms, as RESPONSE's columns past
  # the power: expressions in their curve's coefficients for a shaped row, 0
  # for every other.
  if (length(knotcells)) {
    width <- max(lengths(knotcells))
    template <- pars[pars$matrix %in% "RESPONSE", , drop = FALSE][1L, ]
    nrow <- length(model$manifestNames)
    cells <- template[rep(1L, nrow * width), , drop = FALSE]
    cells$row <- rep(seq_len(nrow), each = width)
    cells$col <- 2L + rep(seq_len(width), nrow)
    cells$param <- NA_character_
    cells$value <- 0
    cells$transform <- NA
    cells$indvarying <- FALSE
    if (length(effects)) cells[effects] <- FALSE
    for (rr in names(knotcells)) {
      at <- which(cells$row == as.integer(rr))[seq_along(knotcells[[rr]])]
      cells$param[at] <- knotcells[[rr]]
      cells$value[at] <- NA
    }
    pars <- rbind(pars[!(pars$matrix %in% "RESPONSE" & pars$col > 2L), , drop = FALSE],
      cells)
  }
  rownames(pars) <- NULL
  model$pars <- pars
  model$statesmooths <- terms
  model
}

# `pars` with PARS cells declaring `names`, fixed effects with `transform`.
.ctStateSmoothDeclare <- function(pars, names, transform) {
  first <- max(c(0L, as.integer(pars$row[pars$matrix %in% "PARS"])))
  added <- pars[rep(1L, length(names)), , drop = FALSE]
  added[] <- NA
  added$matrix <- "PARS"
  added$row <- first + seq_along(names)
  added$col <- 1L
  added$param <- names
  added$transform <- transform
  added$indvarying <- FALSE
  if ("sdscale" %in% names(added)) added$sdscale <- 1
  effects <- grep("_effect$", names(added), value = TRUE)
  if (length(effects)) added[effects] <- FALSE
  rbind(pars, added)
}

# `model` with every s() term's basis placed: kept where the model already
# has one for each term, else from a fit of the model with every term at its
# smoothest (`.ctStateSmoothPilot()`), at whose filtered states each term's argument is evaluated. The fit is
# returned as the attribute `pilot`, for the full fit to start from.
.ctStateSmoothPlace <- function(model, datalong, cores = 1L, ...) {
  if (!.ctStateSmoothHas(model) || !is.null(.ctStateSmoothKept(model))) return(model)
  terms <- .ctStateSmoothTerms(model)
  response <- vapply(terms, function(t) isTRUE(t$response), logical(1))
  # A response transform's argument is its item's recorded value, on the
  # transform's own scale, so its knots need no fit.
  values <- vector("list", length(terms))
  for (i in which(response)) {
    row <- .ctStateSmoothRow(terms[[i]]$cell)
    name <- model$manifestNames[row]
    y <- as.numeric(datalong[[name]])
    lower <- model$censormin[row]
    if (is.null(lower) || !is.finite(lower)) lower <- 0
    # Values one unit or more below the anchor are refused by the data check
    # (`.ctDataCensored()`), which runs after this.
    above <- y[!is.na(y)] - lower
    values[[i]] <- log1p(above[above > -1])
  }
  fit <- NULL
  if (!all(response)) {
    fit <- .ctStateSmoothPilot(model, terms, datalong, cores = cores, ...)
    values[!response] <- .ctStateSmoothValues(model, terms[!response], fit)
  }
  # One basis a curve, over the values of every argument it is evaluated at.
  curves <- .ctStateSmoothCurves(terms)
  for (cv in unique(curves)) {
    of <- which(curves == cv)
    t <- terms[[of[1L]]]
    label <- if (is.null(t$name)) paste0("s(", if (isTRUE(t$response)) "" else t$x,
      ") in ", t$cell) else paste0("The curve '", t$name, "'")
    v <- unlist(values[of])
    basis <- if (isTRUE(t$response)) .ctStateSmoothBuildMonotone(v, t$k, label,
      anchor = 0) else if (isTRUE(t$monotone))
      .ctStateSmoothBuildMonotone(v, t$k, label) else .ctStateSmoothBuild(v, t$k, label)
    for (i in of) terms[[i]]$basis <- basis
  }
  model$statesmooths <- terms
  attr(model, "pilot") <- fit
  model
}

# A fit of `model` with each s() term at its smoothest: a plain term at zero, a
# monotone one as the line `<curve>_scale * x` (its slope `<curve>_scale`), and
# a response transform at the linear transform. A monotone curve's scale
# carries into the full fit's start by name. Started at zero, where its shape
# has no gradient, a cubic drift fitted as one monotone curve ended with its
# smoothing parameter at the floor of 1e-8, two shape coefficients near -15
# and the fit unconverged; from the pilot's slope it converged at a parameter
# of 1.7 (2026-12-10).
.ctStateSmoothPilot <- function(model, terms, datalong, cores = 1L, ...) {
  pilot <- model
  curves <- .ctStateSmoothCurves(terms)
  rows <- which(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(pilot$pars$param), ""),
    perl = TRUE))
  i <- 0L
  scales <- character(0)
  for (r in rows) {
    zeroed <- .ctStateSmoothWalk(str2lang(as.character(pilot$pars$param[r])),
      function(call) {
        i <<- i + 1L
        t <- terms[[i]]
        if (isTRUE(t$response)) return(1)
        if (!isTRUE(t$monotone)) return(0)
        scale <- paste0(curves[i], "_scale")
        scales <<- union(scales, scale)
        if (isTRUE(t$deriv)) as.name(scale) else
          call("*", as.name(scale), call("(", str2lang(t$x)))
      })
    # A cell that was a term alone is the number its terms leave; as text it
    # would be read as a free parameter named "0".
    constant <- tryCatch(eval(zeroed, baseenv()), error = function(e) NULL)
    if (is.numeric(constant) && length(constant) == 1L) {
      pilot$pars$value[r] <- constant
      pilot$pars$param[r] <- NA
      pilot$pars$transform[r] <- NA
    } else pilot$pars$param[r] <- paste(deparse(zeroed, width.cutoff = 500L),
      collapse = "")
  }
  if (length(scales)) pilot$pars <- .ctStateSmoothDeclare(pilot$pars, scales, "param")
  pilot$statesmooths <- NULL
  suppressMessages(suppressWarnings(ctFit(datalong, pilot, cores = cores,
    verbose = 0, optimcontrol = list(estonly = TRUE), ...)))
}

# The values of each term's argument at the pilot fit's filtered states.
.ctStateSmoothValues <- function(model, terms, fit) {
  spec <- .ctBackendSpec(fit)
  filtered <- .ctBackendKalmanRaw(fit, fit$estimate$raw, subjectmatrices = FALSE,
    compact = TRUE)
  eta <- filtered$eta12
  nlatent <- length(model$latentNames)
  env <- new.env(parent = asNamespace("ctsem"))
  for (j in seq_len(nlatent)) assign(model$latentNames[j], as.numeric(eta[2L, , j]),
    envir = env)
  for (td in model$TDpredNames) if (!is.null(spec$data[[td]]))
    assign(td, as.numeric(spec$data[[td]]), envir = env)
  for (j in seq_len(nlatent)) assign(paste0("eta__", j), get(model$latentNames[j],
    envir = env), envir = env)
  values <- lapply(terms, function(t) {
    label <- paste0("s(", t$x, ") in ", t$cell)
    text <- gsub("\\bstate\\[\\s*([0-9]+)\\s*\\]", "eta__\\1", t$x, perl = TRUE)
    tryCatch(as.numeric(eval(str2lang(text), env)), error = function(e) stop(label,
      ": its argument could not be evaluated at the filtered states (",
      conditionMessage(e), "). It may use latent states and time dependent ",
      "predictors.", call. = FALSE))
  })
}

# The engine's settings for shaped response transforms: per manifest the knot
# count (0 for none), the first knot and the step, on the transform's scale
# `log(1 + y - L)`. NULL where no row has a shape.
.ctStateSmoothResponse <- function(model) {
  terms <- Filter(function(t) isTRUE(t$response), model$statesmooths)
  if (!length(terms)) return(NULL)
  n <- length(model$manifestNames)
  out <- list(knots = integer(n), start = numeric(n), step = numeric(n))
  for (t in terms) {
    row <- .ctStateSmoothRow(t$cell)
    out$knots[row] <- t$basis$k
    out$start[row] <- t$basis$start
    out$step[row] <- t$basis$step
  }
  out
}

# The row of a term's cell, as `RESPONSE[2,2]` gives 2.
.ctStateSmoothRow <- function(cell) as.integer(sub("^[A-Za-z0-9_]+\\[([0-9]+),.*$",
  "\\1", cell))

# How a curve is named in reports: its arguments (a response transform's are
# its items), then monotone and its name where it has them.
.ctStateSmoothLabel <- function(of, manifestNames) {
  t <- of[[1L]]
  args <- unique(vapply(of, function(u) if (isTRUE(u$response))
    manifestNames[.ctStateSmoothRow(u$cell)] else u$x, ""))
  paste0("s(", paste(c(args, if (isTRUE(t$monotone) && !isTRUE(t$response))
    "monotone = TRUE", if (!is.null(t$name)) paste0("name = '", t$name, "'")),
    collapse = ", "), ")")
}

# The engine's penalty rows for the curves of an expanded model, in the columns
# `.ctTIsmoothPenalty()` gives its own (`kind` 'state'): one row a curve, in
# the order of the curves' first terms. Each curve's coefficients are the PARS
# cells `.ctStateSmoothExpand()` declared; its smoothing parameter is the one
# a fit kept on the model, else the TI smooths' start.
.ctStateSmoothPenalty <- function(model, table) {
  terms <- model$statesmooths
  if (!length(terms)) return(NULL)
  pars <- table[as.character(table$matrix) %in% "PARS", , drop = FALSE]
  curves <- .ctStateSmoothCurves(terms)
  rows <- lapply(unique(curves), function(cv) {
    of <- terms[curves == cv]
    t <- of[[1L]]
    index <- as.integer(pars$parnumber[match(t$penalised, as.character(pars$param))])
    if (anyNA(index)) stop("Internal: the coefficients of s(", t$x, ") in ",
      t$cell, " are not free parameters.", call. = FALSE)
    term <- .ctStateSmoothLabel(of, model$manifestNames)
    row <- data.frame(term = term, covariate = NA_character_,
      parameter = NA_integer_,
      param = paste(unique(vapply(of, `[[`, "", "cell")), collapse = ", "),
      m = length(index),
      lambda = if (is.null(t$lambda)) .ctTIsmoothLambdaStart else as.numeric(t$lambda),
      kind = "state", stringsAsFactors = FALSE)
    row$index <- list(index)
    row$predictors <- list(NA_integer_)
    row$linear <- NA_integer_
    row$linearpredictor <- NA_integer_
    row
  })
  do.call(rbind, rows)
}

# The terms with the smoothing parameters a fit estimated, for a refit to
# start from: each term its curve's.
.ctStateSmoothKeepLambda <- function(terms, penalty) {
  state <- penalty[penalty$kind %in% "state", , drop = FALSE]
  curves <- .ctStateSmoothCurves(terms)
  if (length(unique(curves)) != nrow(state)) return(terms)
  at <- match(curves, unique(curves))
  for (i in seq_along(terms)) terms[[i]]$lambda <- state$lambda[at[i]]
  terms
}
