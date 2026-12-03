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
# each loading, dimension by dimension, and each loading's prior scale. Block
# `b` takes the next `rank` dimensions; its effects with its anchors first and
# the rest in level order, the first `rank` of them its basis: dimension `j` of
# the block is loaded by its effects from the `j`-th on. With one block naming
# every effect and no anchors that is the triangle a level without blocks has,
# in the same order. The prior scale is `1/sqrt(n)`, `n` the dimensions the
# loading's effect shares, as `1/sqrt(rank)` is for the triangle: with the
# triangle's Jacobian (`.ctLoadingLeaders()`) each effect's implied prior
# variance is then 1 whichever effects lead.
.ctJuliaBlockPattern <- function(blocks, names) {
  rows <- integer(); cols <- integer()
  span <- numeric(length(names))
  for (b in blocks) span[names %in% b$param] <- span[names %in% b$param] + b$rank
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
  list(row = as.integer(rows), col = as.integer(cols),
    prior = 1 / sqrt(span[rows]))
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

# The loading triangle's Jacobian, part of a reduced-rank level's loading prior
# under `priors = TRUE`: each dimension's leading loading and its power, the
# block's rank less the dimension's place in it, so that the prior adds
# `sum power * log|loading|` (`prior_logabs_index` in the engine).
#
# The zeros of the triangle remove the rotation `L Q` that leaves `L L'`
# unchanged. Independent normal loadings on the triangle alone gave the j-th
# leading effect `j` loadings where the rest have `rank`, so its implied prior
# variance was `j / rank` of theirs on average, and which effects that shrank
# was the model's order of parameters. A loading matrix with no zeros and
# rows `Normal(0, scale)` has an implied prior on `L L'` that depends on no
# order. Mapped to the triangle and a rotation, its density picks up the
# Jacobian of that change of variables, `prod |L_jj|^(rank - j)` (the LQ
# decomposition's, Bartlett's in the square case), and with it the prior on
# the covariance is that one, whichever effects lead.
.ctLoadingLeaders <- function(level) {
  index <- integer()
  power <- numeric()
  for (b in .ctLoadingBlocks(level)) {
    r <- ncol(b$index)
    for (j in seq_len(r - 1L)) {
      index <- c(index, b$index[j, j])
      power <- c(power, r - j)
    }
  }
  list(index = as.integer(index), power = as.numeric(power))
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
    own <- if (length(lv$unique_index)) params[as.integer(lv$unique_index) > 0L] else
      character()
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
