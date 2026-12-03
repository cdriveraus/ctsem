# The effects that lead a reduced-rank level's loading triangle, chosen from a
# fit's estimate.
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
# (review/SAMPLING-map-horizon-form-2026-12-02.md). Under `priors = TRUE` the
# loading prior is the same whichever effects lead (`.ctLoadingLeaders()`), and
# without priors the likelihood is, so the choice changes how the parameters
# are written and nothing they describe.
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

# The pivot below which a block's leader counts as weak: a quarter of the best
# pivot at its place, half its loading. Changing the anchors costs a further
# stage of the fit, so a block is re-anchored only where its leaders are weak,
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
# from the LQ decomposition of those rows, so `L[lead, ] Q` is lower
# triangular. The same `L L'`.
.ctLoadingRotate <- function(L, lead) {
  Q <- qr.Q(qr(t(L[lead, , drop = FALSE])))
  L %*% Q
}

# The loading prior's triangle Jacobian and blocks (`.ctLoadingLeaders()`,
# `.ctLoadingBlocks()`) for a specification's levels, written into its prior
# where that prior holds the loadings.
.ctLoadingPriorRefresh <- function(spec) {
  if (is.null(spec$priors) || is.null(spec$priors$logabs_index)) return(spec)
  index <- integer(); power <- numeric(); blocks <- list()
  for (level in spec$laplace$levels) {
    if (!length(level$load_index) ||
        !all(as.integer(level$load_index) %in% spec$priors$index)) next
    leaders <- .ctLoadingLeaders(level)
    index <- c(index, leaders$index)
    power <- c(power, leaders$power)
    blocks <- c(blocks, lapply(.ctLoadingBlocks(level), `[[`, "index"))
  }
  spec$priors$logabs_index <- as.integer(index)
  spec$priors$logabs_power <- as.numeric(power)
  spec$priors$loadblocks <- blocks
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
  level$load_prior <- pattern$prior
  level
}

# A level's blocks as the pattern reads them: its own, or for a level without
# any, one block naming every effect, the triangle it has.
.ctLoadingBlockList <- function(level) {
  if (length(level$blocks)) return(level$blocks)
  list(list(name = "all", rank = as.integer(level$rank),
    param = as.character(level$param), anchors = character(), implicit = TRUE))
}

# The specification with its weakly led blocks anchored on their pivots, and
# `values` written on its triangles; NULL where no block's leaders are weak.
# A level without blocks becomes one block naming every effect, the triangle it
# was, with anchors. A block already anchored, by this choice earlier in the
# fit, keeps its anchors. `values` holds at least the free parameters.
.ctLoadingAnchorsChoose <- function(spec, values) {
  levels <- spec$laplace$levels
  if (!length(levels)) return(NULL)
  values <- as.numeric(values)
  out <- values
  changed <- FALSE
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
      if (r < 2L || length(blocks[[b]]$anchors)) next
      L <- .ctLoadingMatrix(lb[[b]], values)
      if (!all(is.finite(L))) next
      best <- .ctLoadingPivots(L)
      current <- diag(L[seq_len(r), , drop = FALSE])^2
      if (!any(current < .ctLoadingAnchorBar * best$pivots)) next
      lead <- best$rows
      blocks[[b]]$anchors <- names[lb[[b]]$rows[lead]]
      rotated[[b]] <- list(L = .ctLoadingRotate(L, lead), rows = lb[[b]]$rows)
      moved[b] <- TRUE
    }
    if (!any(moved)) next
    level <- .ctLoadingRelead(level, blocks)
    if (is.null(level)) next
    lb2 <- .ctLoadingBlocks(level)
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
  list(spec = .ctLoadingPriorRefresh(spec), values = out)
}

# The effects leading each reduced-rank level's dimensions, as said in the
# summary, or NULL where no level has two or more.
.ctLoadingAnchorsNote <- function(spec) {
  out <- character()
  for (lv in spec$laplace$levels) {
    if (!length(lv$load_index)) next
    lead <- unlist(lapply(.ctLoadingBlocks(lv), function(b) if (ncol(b$index) < 2L)
      character() else as.character(lv$param)[b$rows[seq_len(ncol(b$index))]]))
    if (!length(lead)) next
    out <- c(out, paste0("Loadings at level '", lv$name, "' are written with ",
      paste(lead, collapse = ", "), " leading the shared dimensions in turn."))
  }
  if (length(out)) paste(out, collapse = " ") else NULL
}
