# Shared dimensions in blocks, on a reduced-rank level: `ctFit(..., popblocks =)`.
#
# Under `poprank = r` every effect at a level loads on all r shared dimensions,
# so any effect may covary with any other. `popblocks` says which effects
# share which dimensions. Each block is a number of dimensions and the effects
# that load on them; an effect loads on the blocks that name it and on no
# others. Two effects covary only through the blocks they share, so effects
# with no block in common are uncorrelated. An effect named in no block has no
# shared dimension at all and needs an own variance (`popunique`).
#
# Why it exists: in the affect pilot each item's person-level intercept
# residual sees the latent level only through the item's loading. If the
# residuals could load on the level's dimensions, they could copy any change
# in the level's loadings, and the level's variance would not be identified.
# Blocks keep the residuals off the level's dimensions while letting them
# covary with each other, and with the dynamics, on dimensions of their own.
# Zero covariance with the level does not by itself identify the level: the
# residuals' own dimensions must not be able to reproduce a pattern in
# proportion to the item loadings, which a low rank for their block keeps
# them from doing generically.
#
# In the engine a patterned level's loadings carry the effect and dimension of
# each entry (`load_row`, `load_col`, `_laplace_loading_entries`). Each block
# is triangular in its own first effects, which removes the rotation within
# it; the zeros between blocks remove the rest. A model without blocks keeps
# the triangle and sends no pattern, so it crosses to the engine exactly as
# before. Like `popunique`, this is built where the engine builds loadings, so
# it reaches `'laplace'` and `'none'` and nothing else.

# TRUE when `popblocks` asks for anything.
.ctPopblocksRequested <- function(popblocks) {
  !is.null(popblocks) && length(popblocks) > 0L
}

# One block as given: a list with `rank` and `effects`.
.ctPopblocksIsBlock <- function(x) is.list(x) && !is.null(x[["rank"]])

# `popblocks` per grouping level. A list of blocks applies to every level, as
# an unnamed `poprank` or `popunique` does; a list named by level gives each
# level its own.
.ctPopblocksByLevel <- function(popblocks, levelnames) {
  if (!is.list(popblocks)) stop("popblocks must be a list of blocks, each a ",
    "list with rank and effects, or such lists named by level.", call. = FALSE)
  if (all(vapply(popblocks, .ctPopblocksIsBlock, logical(1)))) {
    return(stats::setNames(rep(list(popblocks), length(levelnames)), levelnames))
  }
  named <- names(popblocks)
  if (is.null(named) || any(is.na(named) | !nzchar(named))) stop(
    "popblocks must be a list of blocks, each a list with rank and effects, ",
    "or such lists named by level: ", paste(levelnames, collapse = ', '), ".",
    call. = FALSE)
  unknown <- setdiff(named, levelnames)
  if (length(unknown)) stop("popblocks names no level called ",
    paste(unknown, collapse = ', '), ". The levels are ",
    paste(levelnames, collapse = ', '), ".", call. = FALSE)
  for (level in named) {
    if (!all(vapply(popblocks[[level]], .ctPopblocksIsBlock, logical(1)))) stop(
      "popblocks for level '", level, "' must be a list of blocks, each a list ",
      "with rank and effects.", call. = FALSE)
  }
  popblocks
}

# Resolve and check `popblocks`: a named list, level -> its blocks, each with
# `name`, `rank` and `param`, the parameters that load on it. `effects` selects
# as `popunique` does: TRUE for every effect varying at the level, or names of
# matrices or parameters.
.ctPopblocksResolve <- function(ctm, popblocks, levelnames, levelcolumns) {
  asked <- .ctPopblocksByLevel(popblocks, levelnames)
  out <- list()
  for (level in names(asked)) {
    blocks <- asked[[level]]
    labels <- names(blocks)
    resolved <- list()
    for (b in seq_along(blocks)) {
      label <- if (!is.null(labels) && nzchar(labels[b])) labels[b] else
        paste0("block", b)
      rank <- suppressWarnings(as.numeric(blocks[[b]][["rank"]]))
      if (length(rank) != 1L || !is.finite(rank) || rank < 1 || rank != round(rank)) {
        stop("popblocks: block '", label, "' at level '", level, "' needs a ",
          "whole rank of 1 or more.", call. = FALSE)
      }
      effects <- blocks[[b]][["effects"]]
      if (is.null(effects)) stop("popblocks: block '", label, "' at level '",
        level, "' names no effects.", call. = FALSE)
      param <- .ctPopuniqueSelect(ctm$pars, levelcolumns[[level]], effects,
        level, what = paste0("popblocks block '", label, "'"))
      if (length(param) < rank) stop("popblocks: block '", label, "' at level '",
        level, "' has rank ", rank, " over ", length(param), " effect",
        if (length(param) != 1L) "s", ": its first effects form its basis, so ",
        "the rank can be at most their number.", call. = FALSE)
      # The effects that lead its dimensions: the model's order until the fit
      # chooses others at its estimate (`.ctLoadingAnchorsChoose()`).
      resolved[[b]] <- list(name = label, rank = as.integer(rank), param = param,
        anchors = character())
    }
    sets <- vapply(resolved, function(x) paste(sort(x$param), collapse = "\r"),
      character(1))
    if (anyDuplicated(sets)) stop("popblocks: two blocks at level '", level,
      "' name the same effects, so rotations between them are not ",
      "identified. Give them as one block with the summed rank.", call. = FALSE)
    out[[level]] <- resolved
  }
  out
}

# A level's loading pattern from its blocks: the effect (`row`, an index into
# `names`, the level's varying parameters in order) and dimension (`col`) of
# each loading, dimension by dimension. Block `b` takes the next `rank`
# dimensions; its effects with its anchors first and the rest in level order,
# the first `rank` of them its basis: dimension `j` of the block is loaded by
# its effects from the `j`-th on. With one block naming every effect and no
# anchors that is the triangle a level without blocks has, in the same order.
.ctJuliaBlockPattern <- function(blocks, names) {
  rows <- integer(); cols <- integer()
  start <- 0L
  for (b in blocks) {
    members <- which(names %in% b$param)
    lead <- match(as.character(b$anchors), names)
    members <- c(lead[!is.na(lead)], setdiff(members, lead))
    if (length(members) < b$rank) stop("Internal error: block '", b$name,
      "' has fewer varying effects at this level than its rank.", call. = FALSE)
    for (j in seq_len(b$rank)) {
      take <- members[seq_along(members) >= j]
      rows <- c(rows, take)
      cols <- c(cols, rep(start + j, length(take)))
    }
    start <- start + b$rank
  }
  list(row = as.integer(rows), col = as.integer(cols))
}

# The effect and dimension of each loading of a reduced-rank level of a
# specification, in `load_index` order: its pattern, or the triangle a level
# without one has. The R side's one reader of the layout, as
# `_laplace_loading_entries` is the engine's.
.ctJuliaLoadingEntries <- function(level) {
  if (length(level$load_row)) {
    return(list(row = as.integer(level$load_row), col = as.integer(level$load_col)))
  }
  k <- as.integer(level$nrandom)
  rank <- as.integer(if (is.null(level$rank)) k else level$rank)
  rows <- integer(); cols <- integer()
  for (q in seq_len(rank)) {
    rows <- c(rows, seq(q, k))
    cols <- c(cols, rep(q, k - q + 1L))
  }
  n <- length(level$load_index)
  list(row = rows[seq_len(n)], col = cols[seq_len(n)])
}

# Whether a level's loadings set its effects' correlations alone, each effect's
# sd being a parameter beside them as on a full-rank level (`sd_index`): a
# reduced-rank level with an own variance (`popunique`) on every effect. The
# engine's `_laplace_loading_correlations`. On another reduced-rank level the
# loadings carry the effects' sds too, and an own variance is a parameter of
# its own (`unique_index`).
#
# As parameters beside the loadings, an effect's own sd and its loadings trade
# off along the curve that leaves its total sd as it is, which is what most data
# inform best: on a model of couples with ordinal items (150 occasions, 60
# couples) the 95% interval of an initial level's sd came out at 24 to 76 where
# the full covariance's, and this form's, was 21 to 30 (2026-12-17).
.ctLoadingCorrelations <- function(level) {
  length(level$load_index) > 0L && length(level$sd_index) > 0L
}

# Whether the engine factors a level's covariance as one matrix, its root as
# wide as the level has effects (`_laplace_full_root`): a full-rank level, or
# one whose loadings set its correlations. Another reduced-rank level's root is
# its loadings, and a column for each own variance.
.ctJuliaFullRoot <- function(level) {
  if (length(level$load_index)) return(.ctLoadingCorrelations(level))
  is.null(level$rank) || as.integer(level$rank) == as.integer(level$nrandom)
}

# Which of a level's effects have a variance of their own beside its shared
# dimensions.
.ctLevelOwnVariances <- function(level) {
  k <- as.integer(level$nrandom)
  if (.ctLoadingCorrelations(level)) return(rep(TRUE, k))
  own <- as.integer(level$unique_index) > 0L
  if (length(own) == k) own else logical(k)
}

# An effect's loadings, where they set correlations (`.ctLoadingCorrelations()`),
# are on the scale of Fisher's z: for a row `l` of norm `|l|`, the dimensions
# give the effect the share `tanh(|l|) l / |l|` of its sd, and its own part is
# `1 / cosh(|l|)` of it (the engine's `_loading_shares`). `.ctLoadingShares()`
# takes the rows of `L` to shares, and `.ctLoadingFromShares()` back, a row with
# no own part left held at a multiple correlation of 0.99.
.ctLoadingShares <- function(L) {
  n <- sqrt(rowSums(L^2))
  L * ifelse(n > 0, tanh(n) / n, 1)
}

.ctLoadingFromShares <- function(W) {
  n <- sqrt(rowSums(W^2))
  W * ifelse(n > 0, atanh(pmin(n, 0.99)) / n, 1)
}

# A reduced-rank level's loadings at raw values, on the scale of its raw
# deviations: `shared`, effects by dimensions, and `own`, each effect's own sd.
.ctLevelFactor <- function(level, values) {
  sdof <- function(index) {
    out <- numeric(as.integer(level$nrandom))
    use <- as.integer(index) > 0L
    out[use] <- log1p(exp(2 * values[index[use]] - 1)) * as.numeric(level$sd_scale)[use]
    out
  }
  e <- .ctJuliaLoadingEntries(level)
  L <- matrix(0, as.integer(level$nrandom), as.integer(level$rank),
    dimnames = list(as.character(level$param), NULL))
  L[cbind(e$row, e$col)] <- values[as.integer(level$load_index)]
  if (.ctLoadingCorrelations(level)) {
    sd <- sdof(level$sd_index)
    return(list(shared = .ctLoadingShares(L) * sd, own = sd / cosh(sqrt(rowSums(L^2)))))
  }
  list(shared = L * as.numeric(level$sd_scale),
    own = if (length(level$unique_index)) sdof(level$unique_index) else numeric(nrow(L)))
}

# A reduced-rank level's loadings as blocks of shared dimensions: for each, its
# effects (`rows`, positions in the level's order, its anchors first, so row
# `j` leads dimension `j`) by its dimensions, each entry the loading's raw
# position (`load_index`) and 0 where the triangle has a zero. A level without
# blocks is one block of its rank. An empty list for a level with no loadings.
.ctLoadingBlocks <- function(level) {
  idx <- as.integer(level$load_index)
  if (!length(idx)) return(list())
  e <- .ctJuliaLoadingEntries(level)
  ranks <- if (length(level$blocks)) vapply(level$blocks,
    function(b) as.integer(b$rank), integer(1)) else as.integer(level$rank)
  out <- list()
  start <- 0L
  for (r in ranks) {
    cols <- start + seq_len(r)
    lead <- vapply(cols, function(cl) e$row[which(e$col == cl)[1L]], integer(1))
    rows <- c(lead, setdiff(e$row[e$col == cols[1L]], lead))
    M <- matrix(0L, length(rows), r)
    for (t in which(e$col %in% cols)) M[match(e$row[t], rows), e$col[t] - start] <- idx[t]
    out[[length(out) + 1L]] <- list(rows = rows, index = M)
    start <- start + r
  }
  out
}

# The prior on a reduced-rank level's loadings under `priors = TRUE`: normal
# about zero, at one scale for every loading whatever the rank, so that an
# effect's loadings cost what their norm does, which no rotation of the
# dimensions or order of the effects changes, and a dimension added at zero
# costs nothing. The scales are those at which a covariance costs about what
# it costs a full-rank level.
#
# `sd`, for loadings that carry their effects' sds, in units of each effect's
# sdscale. An effect's loadings cost `s^2 / (2 * 1.5^2)`, `s` the sd they give
# it. A full-rank level's sd costs `x^2 / 2` with `s = log1p(exp(2 x - 1))`, and
# at 1.5 the two agree within 0.15 up to an sd of 3, where either is 2, and at
# an sd of 4 are 3.6 against 3.1. The full-rank cost also rises as an sd goes to
# zero, which keeps its raw value finite; a loading passes through zero, and
# needs none. The scale was `1 / sqrt(rank)` from the start of reduced ranks
# until 2026-12-17, which gives an effect a prior mean variance of 1 but costs
# `rank * s^2 / 2`: at rank 4 an sd of 2 cost 8, where full rank's costs 1.
#
# `correlation`, for loadings that set correlations
# (`.ctLoadingCorrelations()`), whose effects' sds have a full-rank level's own
# prior. Over correlation matrices of 4 to 20 effects with 1, 2 or 4 shared
# dimensions, the scale at which the loadings cost what the matrix costs a
# full-rank level (normal about zero at scale 1 on each cell of its 'z'
# coordinates) was 1.9 to 2.1 for most and 1.7 to 2.5 for all.
.ctLoadingPriorSd <- c(sd = 1.5, correlation = 2)

.ctLoadingPriorScale <- function(level) {
  unname(.ctLoadingPriorSd[if (.ctLoadingCorrelations(level)) "correlation" else "sd"])
}

# Where the row term of `.ctLoadingJacobian()` levels off, in the same units.
.ctLoadingRowFloor <- 0.1

# How many dimensions each effect of a level shares, its blocks' ranks summed:
# the loadings it would have were no rotation removed.
.ctLoadingSpan <- function(level) {
  span <- integer(as.integer(level$nrandom))
  for (b in .ctLoadingBlocks(level)) span[b$rows] <- span[b$rows] + ncol(b$index)
  span
}

# What the density over a reduced-rank level's loadings has beside the normal
# prior a fit's objective holds (`.ctJuliaDensityPrior()`), so that each
# effect's sd -- or its multiple correlation with the dimensions, where the
# loadings set correlations (`.ctLoadingCorrelations()`) -- has the same prior
# whatever the rank, and whichever effects lead. The likelihood reads either
# kind of loadings through `L L'`, which is all the reasons below use.
#
# * The rows: `-(d - 1) / 2 * log(s^2 + f^2)` for an effect that shares `d`
#   dimensions, `s` its loadings' norm and `f` `.ctLoadingRowFloor`. Normal
#   loadings on `d` dimensions put `s` at `s^(d - 1)` times the normal's
#   density, the volume of a sphere's surface, which keeps it off zero and
#   moves it up with `d`. Without that volume `s` is half normal at any rank.
#   `f` bounds the term at zero, where the density would otherwise be a spike.
# * The triangle: `power * log|loading|` for each dimension's leading loading,
#   `power` the block's rank less the dimension's place in it. The zeros of the
#   triangle remove the rotation `L Q` that leaves `L L'` unchanged, and a
#   loading matrix with no zeros, mapped to the triangle and a rotation, picks
#   up the Jacobian of that change of variables, `prod |L_jj|^(rank - j)` (the
#   LQ decomposition's, Bartlett's in the square case). Without it the j-th
#   leading effect has `j` loadings where the rest have `rank`.
#
# A sampler and the methods that integrate over a density need these; a fit's
# objective leaves them out. The normal prior on the loadings is a function of
# `L L'` alone, as the likelihood is, so the maximum without them is the
# same covariance whichever effects lead, and writing it with others leading
# (R/ctLoadingAnchors.R) leaves it a maximum. With the triangle's term in it, as
# from 2026-12-03 to 12-16, the maximum moved with the order of the effects, and
# a fit that changed the leaders had to optimise again.
#
# `curvature`, which an uncertainty method adds to the objective's for its
# normal, is none. The terms' own is slight beside the prior's where a loading
# stands clear of zero, and at a dimension the data give no support, whose
# loading is estimated near zero, it is the curvature of the density's notch
# or bump there, where its width is the prior's.
.ctLoadingJacobian <- function(spec) {
  out <- list()
  for (level in spec$laplace$levels) {
    if (!all(as.integer(level$load_index) %in% spec$priors$index)) next
    span <- .ctLoadingSpan(level)
    entries <- .ctJuliaLoadingEntries(level)
    for (p in which(span > 1L)) {
      at <- as.integer(level$load_index)[entries$row == p]
      norm2 <- paste0("(", .ctLoadingRowFloor^2, " + ",
        paste0("param[", at, "]^2", collapse = " + "), ")")
      out[[length(out) + 1L]] <- data.frame(index = at,
        value = c(sprintf("-%g * log%s", (span[p] - 1) / 2, norm2),
          rep("", length(at) - 1L)),
        slope = sprintf("-%g * param[%d] / %s", span[p] - 1, at, norm2))
    }
    for (b in .ctLoadingBlocks(level)) {
      r <- ncol(b$index)
      j <- seq_len(r - 1L)
      at <- b$index[cbind(j, j)]
      out[[length(out) + 1L]] <- data.frame(index = at,
        value = sprintf("%d * log(abs(param[%d]))", r - j, at),
        slope = sprintf("%d / param[%d]", r - j, at))
    }
  }
  out <- do.call(rbind, out)
  if (!NROW(out)) return(data.frame(index = integer(), value = character(),
    slope = character(), curvature = character(), stringsAsFactors = FALSE))
  out$curvature <- "0"
  out
}

# Loadings of one level drawn with no effect or dimension favoured: `blocks` its
# blocks (`.ctLoadingBlocks()`), `radius` the norm of each effect's loadings. A
# loading matrix with no zeros, each effect's loadings in a direction of their
# own, uniform over the dimensions it shares, and each block rotated onto its
# triangle. The raw positions (`index`) and their values.
.ctLoadingDraw <- function(blocks, radius) {
  ranks <- vapply(blocks, function(b) ncol(b$index), integer(1))
  mask <- do.call(cbind, lapply(blocks, function(b)
    matrix(seq_along(radius) %in% b$rows, length(radius), ncol(b$index))))
  X <- matrix(stats::rnorm(length(mask)), nrow(mask)) * mask
  X <- X * radius / pmax(sqrt(rowSums(X^2)), .Machine$double.xmin)
  out <- lapply(seq_along(blocks), function(b) {
    M <- blocks[[b]]$index
    cols <- sum(ranks[seq_len(b - 1L)]) + seq_len(ranks[b])
    L <- .ctLoadingRotate(X[blocks[[b]]$rows, cols, drop = FALSE], seq_len(ranks[b]))
    list(index = M[M > 0L], value = L[M > 0L])
  })
  list(index = unlist(lapply(out, `[[`, "index")),
    value = unlist(lapply(out, `[[`, "value")))
}

# `n` draws of a loading row's norm under that density, `d` the dimensions its
# effect shares and `sd` its normal's scale: half normal draws, kept with the
# probability the floor leaves them.
.ctLoadingRadius <- function(n, d, sd) {
  out <- numeric()
  while (length(out) < n) {
    s <- abs(stats::rnorm(2L * (n - length(out)) + 10L, 0, sd))
    keep <- stats::runif(length(s)) < (s^2 / (s^2 + .ctLoadingRowFloor^2))^((d - 1) / 2)
    out <- c(out, s[keep])
  }
  out[seq_len(n)]
}

# What the summary says about the structure a reduced-rank level assumes for
# its random effects, or NULL where every level is full rank: its blocks or its
# rank, and the effects with a variance of their own. The summary reports the
# standard deviations and correlations that structure implies, never the
# loadings, whose dimensions are defined only up to a rotation and are written
# with whichever effects the fit chose to lead them (R/ctLoadingAnchors.R).
.ctBackendPopBlocksNote <- function(spec) {
  out <- character()
  for (lv in spec$laplace$levels) {
    params <- as.character(lv$param)
    rank <- as.integer(.ctJuliaOr(lv$rank, length(params)))
    own <- params[.ctLevelOwnVariances(lv)]
    if (!length(lv$load_index) && !length(own)) next
    # A level whose one block is the triangle the fit chose effects to lead
    # (`.ctLoadingAnchorsChoose()`) is a plain reduced rank.
    blocks <- Filter(function(b) !isTRUE(b$implicit), lv$blocks)
    list_ <- function(x) paste(x, collapse = ", ")
    if (length(blocks)) {
      described <- vapply(blocks, function(b) paste0(b$name, " (",
        b$rank, " dimension", if (b$rank > 1L) "s", ": ",
        list_(b$param), ")"), character(1))
      alone <- setdiff(params, unlist(lapply(blocks, function(b) b$param)))
      also <- setdiff(own, alone)
      out <- c(out, paste0("Shared dimensions at level '", lv$name, "' come in ",
        "blocks: ", paste(described, collapse = "; "), ". Effects with no block ",
        "in common are uncorrelated",
        if (length(alone)) paste0(", and ", list_(alone),
          if (length(alone) > 1L) " have" else " has", " an own variance alone"),
        if (length(also)) paste0(". ", list_(also), " also ",
          if (length(also) > 1L) "have own variances" else "has an own variance"),
        "."))
    } else if (rank == 0L) {
      out <- c(out, paste0("Random effects at level '", lv$name, "' are ",
        "uncorrelated, each with a variance of its own."))
    } else {
      out <- c(out, paste0("Random effects at level '", lv$name, "' vary along ",
        rank, " shared dimension", if (rank > 1L) "s",
        if (length(own)) paste0(", and ", list_(own), " also ",
          if (length(own) > 1L) "have variances of their own" else
            "has a variance of its own") else
          paste0(", so their correlation matrix has rank ", rank), "."))
    }
  }
  if (length(out)) paste(out, collapse = " ") else NULL
}
