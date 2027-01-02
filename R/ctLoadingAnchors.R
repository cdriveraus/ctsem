# The effects that lead a reduced-rank level's loading triangle, and where a
# fit's loadings start.
#
# A block of `r` shared dimensions is identified only up to a rotation of its
# dimensions, which the triangle removes: dimension `j` is loaded by the
# block's effects from its `j`-th on, so the first `j - 1` effects have zeros
# there. Those zeros hold the rotation only as far as the effects that lead
# load on their dimensions. Where the model's order of parameters puts first an
# effect that barely varies, its dimension turns from draw to draw: the
# hc-wellbeing response-style block, led by an initial level with 0.07 of its
# dimension's norm, turned with an sd of 62 degrees in the sample, and led by
# two thresholds it held to 12 at the same posterior
# (review/SAMPLING-map-horizon-form-2026-12-02.md). The intervals suffer as the
# sample does: on a 60-person fit the interval of a random intercept's sd, led
# by an effect that did not vary, was 0.34 to 2.01 where with the others
# leading it was 0.29 to 0.44, the estimate the same to four digits.
#
# The likelihood and the normal prior on the loadings depend on the covariance
# alone, so whichever effects lead, a fit's maximum is the same covariance
# (`.ctLoadingJacobian()` says what a density needs beside them). The leaders
# are chosen where a fit's own start puts the loadings
# (`.ctLoadingGradientStart()`), so that nothing in the fit follows the model's
# order of parameters, and again, if they are weak there, where the first stage
# ended and before the finish forms its Hessian (`.ctFitFromRoughStages()`):
# a rotation, which leaves the point where it is.
#
# The leaders are the greedy pivots of the block's covariance in raw loadings,
# `L L'` (a pivoted Cholesky): the effect with the largest variance leads the
# first dimension, the one with the most variance left given it the second,
# and so on, which makes each leading loading as large as the block allows.
# Raw loadings are the scale the prior and the samplers work on: a random
# drift whose spread the data leave to the prior can lead there with the
# largest loading although its spread on its own scale is the smallest.
# Nothing here is the user's to set: the choice changes how the parameters are
# written, not the model.

# The pivot below which a block's leader counts as weak in a fit under way: a
# quarter of the best pivot at its place, half its loading. L-BFGS's memory does
# not go with a block written again, so one is only where its leaders are weak,
# not wherever another order would be marginally better.
.ctLoadingAnchorBar <- 0.25

# A block's covariance from its raw loadings, and the greedy pivots of it:
# `rows` the positions within the block in pivot order, `pivots` their
# conditional variances.
.ctLoadingPivots <- function(L) {
  S <- L %*% t(L)
  k <- nrow(S)
  r <- ncol(L)
  chosen <- integer()
  pivots <- numeric()
  for (j in seq_len(r)) {
    left <- setdiff(seq_len(k), chosen)
    a <- left[which.max(diag(S)[left])]
    p <- S[a, a]
    chosen <- c(chosen, a)
    pivots <- c(pivots, p)
    if (p > 0) S <- S - outer(S[, a], S[a, ]) / p
  }
  list(rows = chosen, pivots = pivots)
}

# A block's raw loadings as an effects-by-dimensions matrix, its rows in the
# block's own order (`.ctLoadingBlocks()`).
.ctLoadingMatrix <- function(block, values) {
  M <- block$index
  L <- matrix(0, nrow(M), ncol(M))
  L[M > 0L] <- values[M[M > 0L]]
  L
}

# `L`'s columns rotated so that the rows `lead` lead a triangle: `L Q`, `Q`
# (`.ctLoadingTurn()`) from the LQ decomposition of those rows, so
# `L[lead, ] Q` is lower triangular. The same `L L'`.
.ctLoadingTurn <- function(L, lead) qr.Q(qr(t(L[lead, , drop = FALSE])))

.ctLoadingRotate <- function(L, lead) L %*% .ctLoadingTurn(L, lead)

# The loading blocks draws of a prior are made by (`.ctLoadingBlocks()`,
# `.ctPriorRawDraws()`), each with its level's place among the levels, written
# into a specification's prior where that prior holds the loadings. Levels
# whose effects each load on one dimension are left out: their loadings are
# independent normals.
.ctLoadingPriorRefresh <- function(spec) {
  if (is.null(spec$priors)) return(spec)
  blocks <- list()
  for (l in seq_along(spec$laplace$levels)) {
    level <- spec$laplace$levels[[l]]
    if (!length(level$load_index) || all(.ctLoadingSpan(level) < 2L) ||
        !all(as.integer(level$load_index) %in% spec$priors$index)) next
    blocks <- c(blocks, lapply(.ctLoadingBlocks(level), function(b) c(b, list(level = l))))
  }
  spec$priors$loadblocks <- if (length(blocks)) blocks
  spec
}

# `level` with its loading pattern written from `blocks`, each led by its
# `anchors` (`.ctJuliaBlockPattern()`): the same raw positions, the loadings'
# effects and dimensions laid out again. NULL where the count of loadings
# would change, which no choice of leading effects does.
.ctLoadingRelead <- function(level, blocks) {
  pattern <- .ctJuliaBlockPattern(blocks, as.character(level$param))
  if (length(pattern$row) != length(level$load_index)) return(NULL)
  level$blocks <- blocks
  level$load_row <- pattern$row
  level$load_col <- pattern$col
  level
}

# A level's blocks as the pattern reads them: its own, or for a level without
# any, one block naming every effect, the triangle it has.
.ctLoadingBlockList <- function(level) {
  if (length(level$blocks)) return(level$blocks)
  list(list(name = "all", rank = as.integer(level$rank),
    param = as.character(level$param), anchors = character(), implicit = TRUE))
}

# Whether a specification has a block of two or more dimensions, whose leading
# effects matter.
.ctLoadingLed <- function(spec) {
  any(vapply(spec$laplace$levels, function(level) length(level$load_index) > 0L &&
    any(vapply(.ctLoadingBlockList(level), function(b) as.integer(b$rank) >= 2L,
      logical(1))), logical(1)))
}

# The effects chosen to lead each level's blocks, a list by level and block;
# NULL where every block has the model's order. With `.ctLoadingLeadersSet()`,
# which writes a specification's triangles with them, for a checkpoint, whose
# raw loadings mean nothing without them.
.ctLoadingLeadersKept <- function(spec) {
  leaders <- lapply(spec$laplace$levels, function(level)
    lapply(.ctLoadingBlockList(level), function(b) as.character(b$anchors)))
  if (length(unlist(leaders))) unname(lapply(leaders, unname))
}

.ctLoadingLeadersSet <- function(spec, leaders) {
  if (!length(unlist(leaders))) return(spec)
  for (l in seq_along(spec$laplace$levels)) {
    if (!length(unlist(leaders[[l]]))) next
    level <- spec$laplace$levels[[l]]
    blocks <- .ctLoadingBlockList(level)
    for (b in seq_along(blocks)) blocks[[b]]$anchors <- leaders[[l]][[b]]
    spec$laplace$levels[[l]] <- .ctLoadingRelead(level, blocks)
  }
  .ctLoadingPriorRefresh(spec)
}

# The specification with its weakly led blocks anchored on their pivots, and
# `values` written on its triangles, each leading loading positive; NULL where
# no block's leaders are weak. `bar` is how far below the best pivot a leader's
# may be: `Inf` anchors every block of two or more dimensions. A level without blocks becomes one block
# naming every effect, the triangle it was, with anchors. `values` holds at
# least the free parameters.
#
# `turns` is what the rewriting does to a unit's coordinates, by level: the
# level's shared dimensions `u`, its blocks' one after another, become
# `turns[[l]] %*% u`, the same deviation under the new loadings; NULL for a
# level left as it was. The specification comes back without known modes,
# which are the old triangle's: `.ctLoadingModesTurned()` writes a fit's for
# the new one.
.ctLoadingAnchorsChoose <- function(spec, values, bar = .ctLoadingAnchorBar) {
  levels <- spec$laplace$levels
  if (!length(levels)) return(NULL)
  values <- as.numeric(values)
  out <- values
  changed <- FALSE
  turns <- vector("list", length(levels))
  for (l in seq_along(levels)) {
    level <- levels[[l]]
    if (!length(level$load_index)) next
    blocks <- .ctLoadingBlockList(level)
    lb <- .ctLoadingBlocks(level)
    if (length(lb) != length(blocks)) next
    names <- as.character(level$param)
    moved <- logical(length(blocks))
    rotated <- vector("list", length(blocks))
    for (b in seq_along(blocks)) {
      r <- as.integer(blocks[[b]]$rank)
      if (r < 2L) next
      L <- .ctLoadingMatrix(lb[[b]], values)
      if (!all(is.finite(L))) next
      best <- .ctLoadingPivots(L)
      current <- diag(L[seq_len(r), , drop = FALSE])^2
      if (is.finite(bar) && !any(current < bar * best$pivots)) next
      lead <- best$rows
      blocks[[b]]$anchors <- names[lb[[b]]$rows[lead]]
      Q <- .ctLoadingTurn(L, lead)
      L <- L %*% Q
      flip <- ifelse(diag(L[lead, , drop = FALSE]) < 0, -1, 1)
      L <- L %*% diag(flip, r)
      # The loadings are `L Q diag(flip)`, so a coordinate `u` on the block's
      # dimensions is `diag(flip) Q' u` on the new ones.
      rotated[[b]] <- list(L = L, rows = lb[[b]]$rows, turn = flip * t(Q))
      moved[b] <- TRUE
    }
    if (!any(moved)) next
    level <- .ctLoadingRelead(level, blocks)
    if (is.null(level)) next
    lb2 <- .ctLoadingBlocks(level)
    # The level's dimensions are its blocks' in turn (`.ctLoadingBlocks()`).
    ranks <- vapply(blocks, function(b) as.integer(b$rank), integer(1))
    turn <- diag(sum(ranks))
    for (b in which(moved)) {
      cols <- sum(ranks[seq_len(b - 1L)]) + seq_len(ranks[b])
      turn[cols, cols] <- rotated[[b]]$turn
    }
    turns[[l]] <- turn
    for (b in which(moved)) {
      M <- lb2[[b]]$index
      Lb <- rotated[[b]]$L[match(lb2[[b]]$rows, rotated[[b]]$rows), , drop = FALSE]
      out[M[M > 0L]] <- Lb[M > 0L]
      # Unmoved blocks keep their own loadings at their own positions, which
      # the pattern did not move.
    }
    levels[[l]] <- level
    changed <- TRUE
  }
  if (!changed) return(NULL)
  spec$laplace$levels <- levels
  # Each unit's coordinates turn with its level's dimensions, so the modes a
  # run kept as further starts are another layout's.
  spec$laplace$known <- NULL
  list(spec = .ctLoadingPriorRefresh(spec), values = out, turns = turns)
}

# Units' modes (`modes`: `units`, one per column of the NaN-padded `values`)
# found on `objective`, written for the specification
# `.ctLoadingAnchorsChoose()` gave with `turns`: every level's shared
# dimensions turned in each of a unit's blocks, by the engine, which lays the
# units out (`ctsem_laplace_turn_modes`). A maximum is the same deviation
# under either triangle, so a fit's known modes and those its last stage ended
# on stay maxima it holds. NULL where there are none, or the objective is not
# one whose units the engine lays out.
.ctLoadingModesTurned <- function(objective, turns, modes) {
  if (is.null(modes) || !length(modes$units) || !length(modes$values)) return(NULL)
  values <- as.matrix(modes$values)
  storage.mode(values) <- "double"
  units <- as.integer(modes$units)
  if (length(units) != ncol(values)) return(NULL)
  for (l in seq_along(turns)) {
    if (is.null(turns[[l]])) next
    turned <- .ctJuliaCall("ContinuousTimeSEM.ctsem_laplace_turn_modes", objective,
      .ctJuliaVector(units), values, as.integer(l), turns[[l]])
    if (is.null(turned) || length(turned) != length(values)) return(NULL)
    values <- matrix(as.numeric(turned), nrow(values), ncol(values))
  }
  modes$values <- values
  modes
}

# `spec` with each block of two or more dimensions led by its first effects by
# name, so that what is done block by block in its effects' order is done the
# same whatever the order of the model's effects. The raw positions stay; the
# loadings at them belong to other effects afterwards, so this is for a start
# that writes them all (`.ctLoadingGradientStart()`).
.ctLoadingLeadByName <- function(spec) {
  levels <- spec$laplace$levels
  changed <- FALSE
  for (l in seq_along(levels)) {
    level <- levels[[l]]
    if (!length(level$load_index)) next
    blocks <- .ctLoadingBlockList(level)
    lb <- .ctLoadingBlocks(level)
    if (length(lb) != length(blocks)) next
    names <- as.character(level$param)
    for (b in seq_along(blocks)) {
      r <- as.integer(blocks[[b]]$rank)
      if (r < 2L) next
      blocks[[b]]$anchors <- sort(names[lb[[b]]$rows], method = "radix")[seq_len(r)]
    }
    relead <- .ctLoadingRelead(level, blocks)
    if (is.null(relead)) next
    levels[[l]] <- relead
    changed <- TRUE
  }
  if (!changed) return(spec)
  spec$laplace$levels <- levels
  .ctLoadingPriorRefresh(spec)
}

# Where a fit's own start puts its reduced-rank loadings: for each block of `r`
# shared dimensions, the `r` leading eigenvectors of the log posterior's gradient
# in the effects' covariance, where the loadings are zero, each of length 1.
# Those are the directions along which covariance raises the log posterior
# fastest, whatever the order of the effects. The specification, each block led
# by its pivots there, and `values` with the loadings written in; NULL where the
# model has no loadings the engine builds, or the gradient is not finite.
#
# From loadings drawn at random, or the leading ones at 1 and the rest at zero,
# fits of one data set ended at maxima that differ: on a model of couples with
# ordinal items and 4 dimensions for 11 effects (30 occasions, 60 couples, 6
# simulated data sets), up to 35 and up to 19 log units below the best found,
# and from here within 1.5 of it on five and 14 below on the sixth.
#
# Zero loadings are a stationary point, and the gradient beside it gives this
# one: with the effects' loadings the rows of `L`, the log posterior changes by
# `tr(L' G L)`, so its gradient in dimension `q`, where one effect `j` alone
# loads `eps` on `q`, is column `j` of `2 eps G`. One pass takes one effect in
# each dimension of every block and level, which a block of `k` effects needs
# `k / r` of. The triangle's zeros leave out entries that symmetry fills. The
# next term of the gradient is of order `eps^3`, and depends on which effects
# a pass takes together. So the passes take effects in the order of their
# names, in every block and level at once, each block first led by its first
# effects by name (`.ctLoadingLeadByName()`): the same effects go together in
# any order of the model's effects, and the start is the same to rounding.
# Taken by position, the start's covariance moved with the order by 1e-3 at one
# step, and by about 1e-7 after the extrapolation; by name, the couples'
# model's two orders' start correlations agree to 4e-11. `G` is taken at `eps`
# and `2 eps` and extrapolated (Richardson), which leaves a term of order
# `eps^4` in the start.
.ctLoadingGradientStart <- function(spec, values, gradient, cores, eps = 0.02) {
  spec <- .ctLoadingLeadByName(spec)
  blocks <- unlist(lapply(spec$laplace$levels, function(level) {
    names <- as.character(level$param)
    lapply(.ctLoadingBlocks(level), function(b)
      c(b, list(byname = order(names[b$rows], method = "radix"))))
  }), recursive = FALSE)
  if (!length(blocks)) return(NULL)
  put <- function(values, block, L) {
    M <- block$index
    values[M[M > 0L]] <- L[M > 0L]
    values
  }
  for (b in blocks) values <- put(values, b, 0 * b$index)
  handle <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  passes <- max(vapply(blocks, function(b) ceiling(nrow(b$index) / ncol(b$index)),
    numeric(1)))
  # The effects of a block one pass takes, one for each of its dimensions, in
  # the order of their names. The first pass takes the leaders, each on its
  # own dimension, which the triangle leaves free.
  taken <- function(b, pass) {
    at <- (pass - 1L) * ncol(b$index) + seq_len(ncol(b$index))
    b$byname[at[at <= nrow(b$index)]]
  }
  at_step <- function(step) {
    G <- lapply(blocks, function(b) matrix(NA_real_, nrow(b$index), nrow(b$index)))
    for (pass in seq_len(passes)) {
      x <- values
      for (b in blocks) {
        at <- taken(b, pass)
        x[b$index[cbind(at, seq_along(at))]] <- step
      }
      g <- try(.ctJuliaEvaluate(handle, x, gradient_method = gradient,
        cores = cores)$gradient, silent = TRUE)
      if (inherits(g, "try-error") || !all(is.finite(g))) return(NULL)
      for (i in seq_along(blocks)) {
        M <- blocks[[i]]$index
        at <- taken(blocks[[i]], pass)
        for (q in seq_along(at)) G[[i]][M[, q] > 0L, at[q]] <- g[M[M[, q] > 0L, q]] / (2 * step)
      }
    }
    G
  }
  near <- at_step(eps)
  far <- if (!is.null(near)) at_step(2 * eps)
  if (is.null(far)) return(NULL)
  for (i in seq_along(blocks)) {
    S <- (4 * near[[i]] - far[[i]]) / 3
    S[is.na(S)] <- t(S)[is.na(S)]
    V <- eigen((S + t(S)) / 2, symmetric = TRUE)$vectors
    r <- ncol(blocks[[i]]$index)
    values <- put(values, blocks[[i]],
      .ctLoadingRotate(V[, seq_len(r), drop = FALSE], seq_len(r)))
  }
  led <- .ctLoadingAnchorsChoose(spec, values, bar = Inf)
  if (is.null(led)) list(spec = spec, values = values) else led
}
