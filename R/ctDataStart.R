# Starting values read off the data ------------------------------------------
#
# ctsem optimises on a raw, unconstrained scale, and every fit has started from
# the same fixed point on it -- `rnorm(npar, 0, 0.01)`, i.e. essentially raw
# zero. What raw zero *means* is decided by each parameter's transform, and for
# the variance family it means a lot: `10 * log1p_exp(2 * param)` puts DIFFUSION
# at 6.93 and `5 * log1p_exp(2 * param)` puts T0VAR and MANIFESTVAR at 3.47,
# whatever the data are measured in.
#
# That is a guess about the scale of the user's data, and it fails in one
# direction. Measured on a three-indicator factor model, 50 subjects x 10
# occasions, with the data multiplied by a constant:
#
#   scale x0.01   true DIFFUSION 0.015   fails: loadings -844 and -1242, |raw| 248
#   scale x1      true DIFFUSION 1.5     converges, loadings 0.808 / 1.150
#   scale x100    true DIFFUSION 150     converges, same loadings, |raw| 16
#
# Starting far above the data's scale lets the optimiser collapse the latent to
# zero variance and explain everything as measurement error, which is a real
# local optimum 216 log units below the answer. Seeding DIFFUSION alone at the
# data's scale takes that same fit from -1993.43 to -1777.27, converged, and
# exactly onto the optimum a DIFFUSION-anchored parameterisation finds.
#
# Recentring the transform instead was tried and rejected: shifting raw zero to
# 1.0 by an inner offset leaves the x0.01 case failing identically (the start is
# still 67x too large) and makes the x100 case land 186 log units worse. Any
# fixed constant only moves which scales are unlucky, because what matters is
# the ratio between the start and the data.
#
# What the manifest scale says about the latent scale depends on the link, and
# using the raw standard deviation for every type would be worse than the fixed
# default for two of them. Measured on one known latent process of sd 1.128:
#
#   indicator     sd(y)   the statistic that recovers the latent scale
#   continuous    1.268   sd(y)                        -> 1.015
#   censored      1.089   sd(y), attenuated            -> 0.871
#   count         3.919   sd(log1p(y)) / loading       -> 1.295
#   binary        0.497   nothing: the logit sets it
#   ordinal       1.192   nothing: the logit sets it
#
# A count's observations live on the rate scale while its latent lives on the
# log rate, so `sd(y)` overstates the latent scale by a factor of 6.9 here --
# in the one direction that fails. Binary and ordinal observations carry no
# scale information at all: the link fixes the latent scale, so a process
# measured only by them gets a constant instead. The ordinal figure above
# agreeing with the truth is an artefact of four categories, not signal.
#
# Deliberately modest in scope: diagonals only, of the four matrices whose
# defaults are scale guesses, by inverting each cell's own transform
# numerically so nothing here needs to know the transform's shape. Everything
# is clamped, and any cell that cannot be solved keeps the old default rather
# than getting an invented value.
#
# A start at the data's scale can be one the objective cannot evaluate where
# the default start can: on GitHub #87's EMA model (33 people, 11 random
# effects) slower dynamics left some units' Laplace curvature softer than the
# prior, the soft-direction quadrature's Newton step at one node ran 18 prior
# sds out on an indefinite complement, and the objective was NaN there. The
# derived values are kept then too, and the rest of the start is changed
# (`.ctStartFallback()`, below). Four of the survey's fits that gave them up
# for the default values had not ended after 45 minutes, where keeping them took
# 3 to 17, and a small example stopped 7.4 nats below the maximum.

# Where an unsolvable or absurd answer gets cut off. The raw bound is well
# inside the region where the standard transforms are well conditioned; the
# scale bound only excludes values that cannot be a measurement.
.ctDataStartRawBound <- 3
.ctDataStartScaleRange <- c(1e-3, 1e3)

# The share of an indicator's variance handed to the process rather than to
# measurement error. 0.8 and 0.6 because 0.8^2 + 0.6^2 = 1: a starting split of
# the observed variance, not an estimate of anything.
.ctDataStartSignal <- 0.8
.ctDataStartNoise <- 0.6

# A process measured only through a logit link has no scale in the data. The
# logistic distribution's own standard deviation is pi/sqrt(3) = 1.81; 1.5 is
# the same order and slightly conservative, which is the safe side here.
.ctDataStartLinkScale <- 1.5

#' The scale statistic for one manifest variable, by its type.
#'
#' NA means "this indicator says nothing about the latent scale", which is the
#' honest answer for binary and ordinal rather than a failure.
#' @keywords internal
.ctDataStartManifestScale <- function(y, manifesttype) {
  y <- y[is.finite(y)]
  if (length(y) < 3L) return(NA_real_)
  s <- switch(as.character(manifesttype),
    # Gaussian, and censored which is Gaussian inside its limits. Censoring
    # attenuates the spread, which errs low, which is the safe direction.
    "0" = stats::sd(y),
    "4" = stats::sd(y),
    # The latent is the log rate, so the spread has to be taken there.
    "3" = stats::sd(log1p(pmax(y, 0))),
    NA_real_)
  if (!is.finite(s) || s <= 0) return(NA_real_)
  s
}

#' Numeric LAMBDA, with free and state-dependent cells taken as 1.
#'
#' Only used to divide an indicator's spread back to its process, so a loading
#' that is not yet a number is better treated as unity than dropped.
#' @keywords internal
.ctDataStartLambda <- function(spec, nmanifest, nlatent) {
  out <- matrix(0, nmanifest, nlatent)
  rows <- spec$parameter_table[spec$parameter_table$matrix %in% "LAMBDA", , drop = FALSE]
  for (i in seq_len(nrow(rows))) {
    r <- rows$row[i]; cc <- rows$col[i]
    if (is.na(r) || is.na(cc) || r > nmanifest || cc > nlatent) next
    v <- rows$value[i]
    out[r, cc] <- if (is.na(v)) 1 else v
  }
  out
}

#' Pooled within-subject lag-1 correlation, and the median interval.
#'
#' Successive observations within a subject, pooled. Crude by design: it only
#' has to put the drift in the right decade, and it is clamped afterwards.
#' Rows where the column is missing are dropped first, so the pairs are the
#' same whatever rows with nothing observed the data hold: on a monthly grid
#' with three observations a person, pairs of neighbouring rows left none, and
#' the drift started at its default where the same data without the empty
#' rows started it from the data, in another basin, 70 nats lower.
#' @keywords internal
.ctDataStartAutocor <- function(datalong, column, idname, timename) {
  d <- datalong[order(datalong[[idname]], datalong[[timename]]), , drop = FALSE]
  y <- suppressWarnings(as.numeric(d[[column]]))
  d <- d[is.finite(y), , drop = FALSE]
  y <- y[is.finite(y)]
  id <- d[[idname]]
  t <- suppressWarnings(as.numeric(d[[timename]]))
  same <- c(FALSE, id[-1] == id[-length(id)])
  prev <- c(NA, utils::head(y, -1))
  dt <- c(NA, diff(t))
  keep <- same & is.finite(y) & is.finite(prev) & is.finite(dt) & dt > 0
  if (sum(keep) < 5L) return(NULL)
  r <- suppressWarnings(stats::cor(y[keep], prev[keep]))
  if (!is.finite(r)) return(NULL)
  list(r = r, dt = stats::median(dt[keep]))
}

#' Solve transform(raw) = target for raw, without knowing the transform.
#'
#' The transform arrives as text using `param[k]`, so it is evaluated rather
#' than inverted symbolically -- which means a transform this function has
#' never seen still works, and one it cannot bracket returns NA rather than a
#' guess.
#' @keywords internal
.ctDataStartInvert <- function(text, target, bound = .ctDataStartRawBound) {
  if (is.na(text) || !nzchar(text) || !is.finite(target)) return(NA_real_)
  expr <- try(parse(text = gsub("param\\s*\\[\\s*\\d+\\s*\\]", "param",
    as.character(text))), silent = TRUE)
  if (inherits(expr, "try-error")) return(NA_real_)
  # The package's own `log1p_exp` and `inv_logit`, which a transform names.
  env <- new.env(parent = asNamespace("ctsem"))
  f <- function(p) {
    env$param <- p
    v <- try(eval(expr[[1L]], envir = env), silent = TRUE)
    if (inherits(v, "try-error") || length(v) != 1L || !is.finite(v)) return(NA_real_)
    v - target
  }
  lo <- f(-bound); hi <- f(bound)
  if (!is.finite(lo) || !is.finite(hi) || is.na(lo) || is.na(hi)) return(NA_real_)
  # No sign change means the target is outside what this transform reaches
  # within the bound. Clamping to the nearer end is right: it moves the start
  # as far towards the data as the parameterisation allows.
  if (lo * hi > 0) return(if (abs(lo) < abs(hi)) -bound else bound)
  root <- try(stats::uniroot(f, lower = -bound, upper = bound, tol = 1e-8),
    silent = TRUE)
  if (inherits(root, "try-error")) return(NA_real_)
  max(-bound, min(bound, root$root))
}

#' Whether the optimiser would take `start`: the engine's own rule for its
#' first trial (`ctsem_start_usable`), on the objective it climbs (`objective`
#' where it is not the specification's own). NA where the check could not run.
#' @keywords internal
.ctStartUsable <- function(model_spec, start, gradient, cores,
  objective = NULL) {
  spec <- structure(model_spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- .ctJuliaModule(model_spec$project)
  ok <- try(.ctBackendWithMaxChunks(cores, module$ctsem_start_usable(
    if (is.null(objective)) .ctJuliaObjective(spec) else objective,
    .ctJuliaNumericVector(start), gradient_method = gradient)), silent = TRUE)
  if (inherits(ok, "try-error")) NA else isTRUE(ok)
}

# A refused default start ----------------------------------------------------
#
# Where the engine refuses the start of a fit given no `inits`, the fit starts
# from that start changed in steps until the engine takes it
# (`.ctStartFallback()`). Values read off the data are kept. The steps:
#
# - The coefficients in cells that read a latent state change sign, which the
#   random start was as likely to give. A cubic drift whose coefficient is free
#   in sign starts half the time with a positive one, and the moments of its
#   states are then infinite within an interval.
# - Those coefficients at a millionth of their raw values, where the dynamics
#   are close to linear.
# - With them there, the population sds, and the loadings of a reduced-rank
#   level, down by factors of four. A unit's search for its mode, and the
#   integral over its effects, fail where the effects' prior is wide against
#   what its likelihood can bear; as the sds go to zero the search ends where it
#   starts.
#
# In a survey of about 1,100 models (CT-SEM scripts/
# default-start-refusals-2026-12/, 2026-12-16) 155 starts were refused and every
# one was taken so: 112 of the 132 with such coefficients on the change of sign,
# and the smallest sds needed were 4^-5 of their default. The change of sign
# comes first because fits from coefficients near zero ended at a poorer maximum
# more often, on two binary models. The first start taken is used: loadings near
# zero are near a stationary point, and a small sd is on the flat end of its
# transform.
.ctStartSdFactors <- 4^-(1:6)
.ctStartStateFactor <- 1e-6

# The raw positions of what `.ctStartFallback()` changes: `sds` the population
# sds, on either route, `loadings` the reduced-rank loadings, `states` the
# coefficients in cells that read a latent state.
.ctStartFallbackIndex <- function(spec) {
  whole <- function(i) {
    i <- suppressWarnings(as.integer(i))
    unique(i[!is.na(i) & i > 0L])
  }
  table <- spec$parameter_table
  levels <- spec$laplace$levels
  if (length(levels)) {
    sds <- whole(unlist(lapply(levels, function(lv) c(lv$sd_index, lv$unique_index))))
    loadings <- whole(unlist(lapply(levels, `[[`, "load_index")))
  } else {
    effects <- spec$random_effects
    sds <- if (NROW(effects)) whole(effects$parameter[effects$type %in% "sd"])
    loadings <- whole(table$parnumber[as.character(table$param) %in%
      spec$model$popregression$loadings$loading])
  }
  text <- unlist(lapply(table[intersect(c("predicttransform", "updatetransform",
    "tdtransform"), names(table))], as.character))
  text <- unique(text[!is.na(text)])
  states <- lapply(regmatches(text, gregexpr("(?<=\\bstate\\[)\\s*\\d+", text,
    perl = TRUE)), as.integer)
  # Not a cell that reads only the states the augmented route adds for random
  # effects, which are constant in time.
  reads <- vapply(states, function(s) any(s <= spec$nlatent), logical(1))
  text <- text[reads]
  added <- setdiff(unlist(states[reads]), seq_len(spec$nlatent))
  cells <- c(gsub("\\s", "", unlist(regmatches(text,
    gregexpr("\\b[A-Z][A-Za-z0-9]*\\[\\s*\\d+\\s*,\\s*\\d+\\s*\\]", text)))),
    if (length(added)) paste0("T0MEANS[", added, ",1]"))
  direct <- unlist(regmatches(text, gregexpr("(?<=\\bparam\\[)\\s*\\d+", text,
    perl = TRUE)))
  key <- paste0(table$matrix, "[", table$row, ",", table$col, "]")
  list(sds = sds, loadings = loadings,
    states = whole(c(table$parnumber[key %in% cells], direct)))
}

# `start` with the parts `index` names changed: the coefficients multiplied by
# `states`, the population sds and the loadings by `sds`.
.ctStartChanged <- function(start, index, states = 1, sds = 1) {
  start[index$states] <- start[index$states] * states
  if (length(index$sds) && sds < 1) start[index$sds] <- .ctJuliaRawPopSd(
    log1p(exp(2 * start[index$sds] - 1)) * sds + 1e-10, 1)
  start[index$loadings] <- start[index$loadings] * sds
  start
}

# The start a fit given no `inits` takes where the engine refuses `start`: the
# first changed start it can begin from. NULL where the engine does not refuse
# `start`, so that something else stopped the fit; an error where it refuses
# them all. Called only once a start has failed, so an ordinary fit evaluates
# nothing here. `objective` is the one being climbed where it is not the
# specification's own, the state-explicit target's, whose states follow the
# parameters in `start`. `warmed`: `start` is where the prior warm-up ended, so
# the coefficients' signs come from the data and are kept.
.ctStartFallback <- function(model_spec, start, gradient, cores, objective = NULL,
  warmed = FALSE) {
  usable <- function(x) .ctStartUsable(model_spec, x, gradient, cores, objective)
  if (!isFALSE(usable(start))) return(NULL)
  index <- .ctStartFallbackIndex(model_spec)
  nonlinear <- length(index$states) > 0L
  low <- if (nonlinear) .ctStartStateFactor else 1
  steps <- c(
    if (nonlinear && !warmed) list(
      list(states = -1, sds = 1, said = "the signs of state dependent terms reversed")),
    if (nonlinear) list(
      list(states = low, sds = 1, said = "state dependent terms near zero")),
    if (length(index$sds) || length(index$loadings)) lapply(.ctStartSdFactors,
      function(f) list(states = low, sds = f, said = paste0(
        if (nonlinear) "state dependent terms near zero and ",
        "random effect sds at ", signif(f, 2), " of their default"))))
  for (step in steps) {
    changed <- .ctStartChanged(start, index, step$states, step$sds)
    if (!isTRUE(usable(changed))) next
    message("The log likelihood could not be evaluated at the starting values, ",
      "so the fit starts with ", step$said, ".")
    return(changed)
  }
  stop(.ctStartRefusedMessage(model_spec, steps), call. = FALSE)
}

# What is wrong where no changed start is taken either. With next to no random
# effects and the state dependent coefficients near zero, what is left is the
# model's fixed values and the transforms at raw zero.
.ctStartRefusedMessage <- function(model_spec, steps) {
  tried <- c(if (any(vapply(steps, `[[`, 0, "states") < 1)) "state dependent terms near zero",
    if (any(vapply(steps, `[[`, 0, "sds") < 1)) "random effect sds near zero")
  cells <- .ctJuliaRewrittenCells(model_spec$parameter_table)
  cells <- cells[!cells$matrix %in% c("JAx", "Jy", "JAy", "Jtd", "PARS"), , drop = FALSE]
  paste0("The log likelihood is not finite at the default starting values",
    if (length(tried)) paste0(", nor with ", paste(tried, collapse = " and ")),
    ". The usual cause is dynamics that grow without bound between observations: ",
    "check the fixed values of DRIFT",
    if (nrow(cells)) paste0(", the cells that read a state (", paste(unique(paste0(
      cells$matrix, "[", cells$row, ",", cells$col, "]")), collapse = ", "), ")"),
    " and the time unit. Otherwise check the scale of the data, the other fixed values ",
    "and the transforms, which should give workable values at a raw value of zero, or ",
    "supply inits.")
}

# `start` with the values read off the data in place of its own, where
# `optimcontrol$datastart` leaves them on and the data give any. Exactly, not
# jittered: where the data decided the value, two runs of the same fit should
# start in the same place.
.ctWithDataStart <- function(start, datalong, model, spec, optimcontrol,
  say = FALSE) {
  if (!isTRUE(.ctJuliaOr(optimcontrol$datastart, TRUE)) || is.null(datalong))
    return(start)
  derived <- try(.ctDataStart(datalong, model, spec, length(start)), silent = TRUE)
  if (inherits(derived, "try-error") || is.null(derived)) return(start)
  use <- is.finite(derived)
  start[use] <- derived[use]
  if (say) message("Starting values derived from the data for ", sum(use),
    " of ", length(start), " parameters.")
  start
}

#' Starting values derived from the data, on the raw scale.
#'
#' @return A numeric vector of length npar, NA wherever nothing was derived, or
#'   NULL when the data give nothing to work with.
#' @keywords internal
.ctDataStart <- function(datalong, model, spec, npar) {
  pt <- spec$parameter_table
  if (is.null(pt) || !npar || !all(c("matrix", "row", "col", "parnumber",
    "transform") %in% names(pt))) return(NULL)

  nlatent <- model$n.latent
  mnames <- model$manifestNames
  nmanifest <- length(mnames)
  idname <- if (!is.null(model$subjectIDname)) model$subjectIDname else "id"
  timename <- if (!is.null(model$timeName)) model$timeName else "time"
  if (!all(c(idname, timename) %in% names(datalong))) return(NULL)
  present <- mnames[mnames %in% names(datalong)]
  if (!length(present)) return(NULL)

  mtype <- spec$manifesttype
  if (is.null(mtype) || length(mtype) != nmanifest) mtype <- rep(0L, nmanifest)
  continuous <- !identical(spec$continuoustime, FALSE)

  # Per indicator: its spread on the scale its latent lives on.
  mscale <- rep(NA_real_, nmanifest)
  for (j in seq_len(nmanifest)) {
    if (!mnames[j] %in% names(datalong)) next
    mscale[j] <- .ctDataStartManifestScale(
      suppressWarnings(as.numeric(datalong[[mnames[j]]])), mtype[j])
  }

  lambda <- .ctDataStartLambda(spec, nmanifest, nlatent)

  # Per process: the spread of the indicators that load on it, divided back
  # through their loadings, then split with measurement error.
  latentsd <- rep(NA_real_, nlatent)
  anchor <- rep(NA_character_, nlatent)
  for (i in seq_len(nlatent)) {
    load <- lambda[, i]
    use <- which(load != 0 & is.finite(mscale))
    if (length(use)) {
      latentsd[i] <- stats::median(mscale[use] / abs(load[use])) * .ctDataStartSignal
      # Prefer a Gaussian indicator to read the autocorrelation from; a count
      # would have to be logged first and a censored one is clipped.
      pick <- use[order(mtype[use] != 0, -abs(load[use]))][1L]
      anchor[i] <- mnames[pick]
    } else {
      # Measured only through a link that sets the scale itself.
      latentsd[i] <- .ctDataStartLinkScale
    }
    latentsd[i] <- min(max(latentsd[i], .ctDataStartScaleRange[1L]),
      .ctDataStartScaleRange[2L])
  }

  # Per process: how much of itself survives one interval, and how long that
  # interval is. Clamped well away from a random walk and from white noise.
  ar <- rep(NA_real_, nlatent); dtmed <- rep(NA_real_, nlatent)
  for (i in seq_len(nlatent)) {
    if (is.na(anchor[i])) next
    a <- .ctDataStartAutocor(datalong, anchor[i], idname, timename)
    if (is.null(a)) next
    ar[i] <- min(max(a$r, 0.05), 0.95)
    dtmed[i] <- if (is.finite(a$dt) && a$dt > 0) a$dt else 1
  }

  target <- rep(NA_real_, npar)
  set <- function(parnumber, value) {
    if (is.na(parnumber) || parnumber < 1 || parnumber > npar) return(invisible())
    if (is.finite(value)) target[parnumber] <<- value
  }

  free <- pt[!is.na(pt$parnumber) & !is.na(pt$transform), , drop = FALSE]
  # `JAx` and `Jy` repeat DRIFT and LAMBDA under another name; setting a
  # parameter twice from two views of it is the same value, but reading the
  # model matrices only keeps this to the cells actually meant.
  free <- free[free$matrix %in% c("DRIFT", "DIFFUSION", "T0VAR", "MANIFESTVAR"), ,
    drop = FALSE]
  free <- free[!is.na(free$row) & !is.na(free$col) & free$row == free$col, ,
    drop = FALSE]
  if (!nrow(free)) return(NULL)

  for (k in seq_len(nrow(free))) {
    mat <- as.character(free$matrix[k]); i <- free$row[k]
    if (mat %in% "MANIFESTVAR") {
      # Only the types that have a residual at all; the rest are fixed to zero
      # and never reach here.
      if (i > nmanifest || !is.finite(mscale[i])) next
      set(free$parnumber[k], mscale[i] * .ctDataStartNoise)
      next
    }
    if (i > nlatent) next          # a carrier state, not a process
    if (mat %in% "T0VAR") { set(free$parnumber[k], latentsd[i]); next }
    if (is.na(ar[i])) next
    if (mat %in% "DRIFT") {
      value <- if (continuous) min(max(log(ar[i]) / dtmed[i], -3), -0.02) else ar[i]
      set(free$parnumber[k], value)
      next
    }
    if (mat %in% "DIFFUSION") {
      # Whatever makes the process's own stationary spread match the data:
      # sigma^2/(2|a|) in continuous time, sigma^2/(1-phi^2) in discrete.
      value <- if (continuous) {
        a <- min(max(log(ar[i]) / dtmed[i], -3), -0.02)
        latentsd[i] * sqrt(2 * abs(a))
      } else latentsd[i] * sqrt(max(1 - ar[i]^2, 1e-4))
      set(free$parnumber[k], value)
    }
  }

  # A drift-scaled diffusion (R/ctModelDriftScaled.R) is an expression of a
  # PARS cell, the sd accrued over one time unit, and is started where the
  # default parameterisation starts the diffusion: the process's stationary
  # spread at the data's, which over one time unit accrues
  # latentsd^2 (1 - exp(2 a)). Left at raw zero it starts at 6.93 whatever
  # the data's scale -- the failure the top of this file describes.
  if (continuous && "DIFFUSION" %in% model$driftScaled) {
    for (i in seq_len(nlatent)) {
      if (is.na(ar[i])) next
      cell <- model$pars$param[model$pars$matrix %in% "DIFFUSION" &
        model$pars$row == i & model$pars$col == i]
      k <- suppressWarnings(as.integer(sub("^PARS\\[([0-9]+),1\\].*$", "\\1",
        cell[1L])))
      if (!length(k) || is.na(k)) next
      row <- pt[pt$matrix %in% "PARS" & pt$row == k & pt$col == 1 &
        !is.na(pt$parnumber) & !is.na(pt$transform), , drop = FALSE]
      if (nrow(row) != 1L) next
      a <- min(max(log(ar[i]) / dtmed[i], -3), -0.02)
      set(row$parnumber, latentsd[i] * sqrt(1 - exp(2 * a)))
      free <- rbind(free, row[, names(free), drop = FALSE])
    }
  }

  if (!any(is.finite(target))) return(NULL)
  out <- rep(NA_real_, npar)
  for (k in seq_len(nrow(free))) {
    p <- free$parnumber[k]
    if (is.na(p) || p < 1 || p > npar || !is.finite(target[p])) next
    out[p] <- .ctDataStartInvert(free$transform[k], target[p])
  }
  if (!any(is.finite(out))) return(NULL)
  out
}
