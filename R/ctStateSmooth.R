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
# every term at zero, whose filtered states `x` is evaluated at
# (`.ctStateSmoothPlace()`). The basis is then kept on the model
# (`$statesmooths`), so a refit, prediction and generation from the fit
# evaluate the same curve.

.ctStateSmoothDefaultK <- 10L
.ctStateSmoothMinK <- 4L

# Text that calls s(), not a name ending in s.
.CT_STATESMOOTH_RE <- "(^|[^A-Za-z0-9_.])s\\s*\\("

.ctStateSmoothHas <- function(model) {
  any(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(model$pars$param), ""),
    perl = TRUE))
}

# `e` with `f` applied to each s() call, outermost first; the calls `f`
# returns are not searched again.
.ctStateSmoothWalk <- function(e, f) {
  if (!is.call(e)) return(e)
  if (identical(e[[1L]], as.name("s"))) return(f(e))
  for (j in seq_along(e)[-1L]) {
    if (identical(e[[j]], quote(expr = ))) next
    e[[j]] <- .ctStateSmoothWalk(e[[j]], f)
  }
  e
}

# One s() call's argument, as text, and its basis size.
.ctStateSmoothArgs <- function(call, cell) {
  m <- tryCatch(match.call(function(x, k = .ctStateSmoothDefaultK) NULL, call),
    error = function(e) stop(cell, ": s() takes the variable to smooth and ",
      "optionally k, the size of its basis: ", deparse(call), call. = FALSE))
  if (is.null(m$x)) stop(cell, ": s() needs the variable to smooth, as in ",
    "s(eta1).", call. = FALSE)
  k <- if (is.null(m$k)) .ctStateSmoothDefaultK else eval(m$k, baseenv())
  if (!is.numeric(k) || length(k) != 1L || k != round(k) ||
      k < .ctStateSmoothMinK) stop(cell, ": k in ", deparse(call), " must be a ",
    "whole number of at least ", .ctStateSmoothMinK, ".", call. = FALSE)
  list(x = paste(deparse(m$x, width.cutoff = 500L), collapse = ""),
    k = as.integer(k))
}

# The model's s() terms in order: each with its cell, argument and k.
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
    .ctStateSmoothWalk(tree, function(call) {
      out[[length(out) + 1L]] <<- c(list(cell = cell), .ctStateSmoothArgs(call, cell))
      call
    })
  }
  out
}

.ctStateSmoothKey <- function(term) paste(term$cell, term$x, term$k, sep = "\r")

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
  # The argument's distribution in the data, for the summary's test, which
  # reads the curve where the data are.
  values <- signif(as.numeric(stats::quantile(v, seq(0, 1, length.out = 201L))), 8)
  list(centres = signif(centres, 10), width = signif(width, 10),
    alpha = signif(line[1L, ], 10), beta = signif(line[2L, ], 10),
    transform = transform, range = limits, k = k, values = values)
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

# `model` with every s() written out from its kept basis and its coefficients
# declared as PARS cells (`smooth<i>_<m>`), and each kept term told its
# coefficients' names (`coefs`).
.ctStateSmoothExpand <- function(model) {
  if (!.ctStateSmoothHas(model)) return(model)
  terms <- .ctStateSmoothKept(model)
  if (is.null(terms)) stop("The model's s() terms have no basis yet: their basis ",
    "is placed by ctFit() on the data it fits, so generate from or predict with ",
    "a fit of the model.", call. = FALSE)
  pars <- model$pars
  taken <- .ctSpecParsLabels(pars)
  rows <- which(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(pars$param), ""),
    perl = TRUE))
  i <- 0L
  for (r in rows) {
    tree <- .ctStateSmoothWalk(str2lang(as.character(pars$param[r])), function(call) {
      i <<- i + 1L
      names <- paste0("smooth", i, "_", seq_len(ncol(terms[[i]]$basis$transform)))
      if (any(names %in% taken)) stop("PARS already declares ",
        names[names %in% taken][1L], ", a name s() terms use.", call. = FALSE)
      terms[[i]]$coefs <<- names
      .ctStateSmoothCall(terms[[i]], names)
    })
    pars$param[r] <- paste(deparse(tree, width.cutoff = 500L), collapse = "")
  }
  coefs <- unlist(lapply(terms, `[[`, "coefs"), use.names = FALSE)
  first <- max(c(0L, as.integer(pars$row[pars$matrix %in% "PARS"])))
  added <- pars[rep(1L, length(coefs)), , drop = FALSE]
  added[] <- NA
  added$matrix <- "PARS"
  added$row <- first + seq_along(coefs)
  added$col <- 1L
  added$param <- coefs
  added$transform <- "param"
  added$indvarying <- FALSE
  if ("sdscale" %in% names(added)) added$sdscale <- 1
  effects <- grep("_effect$", names(added), value = TRUE)
  if (length(effects)) added[effects] <- FALSE
  pars <- rbind(pars, added)
  rownames(pars) <- NULL
  model$pars <- pars
  model$statesmooths <- terms
  model
}

# `model` with every s() term's basis placed: kept where the model already
# has one for each term, else from a fit of the model with every term at zero,
# at whose filtered states each term's argument is evaluated. The fit is
# returned as the attribute `pilot`, for the full fit to start from.
.ctStateSmoothPlace <- function(model, datalong, cores = 1L, ...) {
  if (!.ctStateSmoothHas(model) || !is.null(.ctStateSmoothKept(model))) return(model)
  terms <- .ctStateSmoothTerms(model)
  pilot <- model
  rows <- which(grepl(.CT_STATESMOOTH_RE, .ctJuliaNoNA(as.character(pilot$pars$param), ""),
    perl = TRUE))
  for (r in rows) {
    zeroed <- .ctStateSmoothWalk(str2lang(as.character(pilot$pars$param[r])),
      function(call) 0)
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
  pilot$statesmooths <- NULL
  fit <- suppressMessages(suppressWarnings(ctFit(datalong, pilot, cores = cores,
    verbose = 0, optimcontrol = list(estonly = TRUE), ...)))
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
  for (i in seq_along(terms)) {
    label <- paste0("s(", terms[[i]]$x, ") in ", terms[[i]]$cell)
    text <- gsub("\\bstate\\[\\s*([0-9]+)\\s*\\]", "eta__\\1", terms[[i]]$x, perl = TRUE)
    for (j in seq_len(nlatent)) assign(paste0("eta__", j), get(model$latentNames[j],
      envir = env), envir = env)
    v <- tryCatch(eval(str2lang(text), env), error = function(e) stop(label,
      ": its argument could not be evaluated at the filtered states (",
      conditionMessage(e), "). It may use latent states and time dependent ",
      "predictors.", call. = FALSE))
    terms[[i]]$basis <- .ctStateSmoothBuild(v, terms[[i]]$k, label)
  }
  model$statesmooths <- terms
  attr(model, "pilot") <- fit
  model
}

# The engine's penalty rows for the terms of an expanded model, in the columns
# `.ctTIsmoothPenalty()` gives its own (`kind` 'state'). Each term's
# coefficients are the PARS cells `.ctStateSmoothExpand()` declared; its
# smoothing parameter is the one a fit kept on the model, else the TI smooths'
# start.
.ctStateSmoothPenalty <- function(model, table) {
  terms <- model$statesmooths
  if (!length(terms)) return(NULL)
  pars <- table[as.character(table$matrix) %in% "PARS", , drop = FALSE]
  rows <- lapply(seq_along(terms), function(i) {
    t <- terms[[i]]
    index <- as.integer(pars$parnumber[match(t$coefs, as.character(pars$param))])
    if (anyNA(index)) stop("Internal: the coefficients of s(", t$x, ") in ",
      t$cell, " are not free parameters.", call. = FALSE)
    row <- data.frame(term = paste0("s(", t$x, ")"), covariate = NA_character_,
      parameter = NA_integer_, param = t$cell, m = length(index),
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
# start from.
.ctStateSmoothKeepLambda <- function(terms, penalty) {
  state <- penalty[penalty$kind %in% "state", , drop = FALSE]
  if (length(terms) != nrow(state)) return(terms)
  for (i in seq_along(terms)) terms[[i]]$lambda <- state$lambda[i]
  terms
}
