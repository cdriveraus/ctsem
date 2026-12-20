# The bound on correlations: random effects', and the model's own covariance
# matrices'.
#
# Unpenalised maximum likelihood often puts a random-effects covariance on the
# singular boundary: an effect with no variance of its own, which the others
# predict exactly. The sd-and-correlation constructions reach that boundary
# only as their coordinates go to infinity, so without a prior a fit walked
# along a ridge, stopped wherever its stopping rule said (the augmented route
# 0.56 nats short of the laplace one on the ?ctFit model), and reported the
# boundary as non-identification. A correlation matrix can go singular without
# any one correlation nearing one -- that model's maximum-likelihood covariance
# had rank 2 of 4 and no correlation above 0.96 -- so the bound is on each
# effect's multiple correlation with the others at its level: at most 0.999,
# which for two effects is the correlation itself. The engine holds it with a
# wall in the objective (`_ctsem_corbound`, ctsem_backend.jl), on every julia
# route; review/PRIORS-default-boundary-2026-10-19.md has the evidence.
#
# T0VAR, DIFFUSION and MANIFESTVAR are built from the same correlation
# constructions and reach the same boundary the same way. On the ctsem book's
# linear trend model with random intercepts, T0VAR's correlation walked to
# one (raw -8.7 to -10) once the prior warm-up placed the start, and all eight
# seeds ended unconverged within 0.013 nats of the maximum, where Laplace's
# term jumps; bounded, all eight converged at the bound, 0.0004 nats below
# the unbounded maximum (2026-11-08, review/bench/2026-11-08-warmup.md). So
# their correlations are bounded too, since 2026-11-08.
#
# This file says which blocks the wall applies to, and reports a fit that
# ended on it.

# The blocks the bound applies to, as the engine reads them: one per full-rank
# population covariance of two or more effects built from correlations (`'z'`
# or the correlation square root), with each cell below the diagonal, in
# column-major order, as the raw index it reads, or 0 and the value it is fixed
# at. NULL when there are none. `'cholesky'` has no correlation cells, so it is
# not bounded.
#
# A reduced-rank level is singular by design and not bounded either, unless
# every effect has an own variance (`popunique`): its covariance is then of
# full rank, is factored as a full-rank level's is (`.ctJuliaFullRoot()`), and
# reaches the singular boundary where the own variances of more effects than it
# has dimensions go to zero. Such a block has code 3, and its index holds the
# loadings' raw positions effect by effect, 0 where the effect does not load.
# The loadings set the correlations alone (`.ctLoadingShares()`).
#
# Both routes read the coordinates untransformed -- a Laplace level as its
# `cor_index`, the augmented route as `RAWPOPVAR`'s cells -- which is what lets
# one description serve both; an augmented cell with any other transform is not
# this construction's, and its block is left unbounded rather than guessed at.
#
# The population's blocks come first, then the model's own matrices' (each
# with `matrix` naming it), so a reader of the population's takes those whose
# `matrix` is NULL.
.ctCorBoundSpec <- function(spec,
    table = as.data.frame(spec$parameter_table, stringsAsFactors = FALSE)) {
  # A score test's extended model carries its fit's blocks (`.ctCorBoundCarry()`).
  carried <- spec[["corbound_blocks"]]
  if (!is.null(carried)) return(if (length(carried)) carried else NULL)
  code <- if (is.null(spec$covmatcode)) 0L else as.integer(spec$covmatcode)[1L]
  blocks <- .ctCorBoundPopulation(spec, table, code)
  if (code %in% c(0L, 2L)) blocks <- c(blocks, .ctCorBoundMatrices(table, code))
  if (length(blocks)) blocks else NULL
}

# A fit's blocks read on another specification's raw coordinates, by name
# (`from` the fit's raw parameter names, `to` the other's), for the model a
# score test extends the fit to (`.ctScoreExtendedSpec()`). The wall is the
# fit's prior on the fit's parameters, and the new terms are tested on the
# likelihood, so the extension keeps it as it was. Read off the extension's
# own table it can vanish: the level terms write every DIFFUSION and
# MANIFESTVAR parameter as an expression (`qc + t * level`), which is no free
# correlation, and on a fit whose shocks sat on the wall (the hc-wellbeing
# depressiveness model D, correlation -1.00) the extension read 0.31 nats
# above the fit at zero and the level family was refused. An empty list where
# the fit has no blocks.
.ctCorBoundCarry <- function(spec, from, to) {
  lapply(.ctCorBoundSpec(spec), function(b) {
    read <- b$index > 0L
    b$index[read] <- match(from[b$index[read]], to)
    if (anyNA(b$index)) stop("A bounded correlation's parameter is missing from ",
      "the extended model.", call. = FALSE)
    b
  })
}

# A k x k matrix's cells below the diagonal in column-major order, as the
# engine reads a block's coordinates.
.ctCorBoundLower <- function(k) {
  cells <- which(lower.tri(diag(k)), arr.ind = TRUE)
  cells[order(cells[, 2L], cells[, 1L]), , drop = FALSE]
}

# The population covariance's blocks: one per level whose covariance is of full
# rank, as above.
.ctCorBoundPopulation <- function(spec, table, code) {
  lower <- .ctCorBoundLower
  if (!is.null(spec$laplace)) {
    blocks <- list()
    for (lv in spec$laplace$levels) {
      k <- as.integer(lv$nrandom)
      if (length(k) != 1L || k < 2L || !.ctJuliaFullRoot(lv)) next
      if (length(lv$load_index)) {
        entries <- .ctJuliaLoadingEntries(lv)
        load <- matrix(0L, as.integer(lv$rank), k)
        load[cbind(entries$col, entries$row)] <- as.integer(lv$load_index)
        index <- as.integer(load)
        blocks[[length(blocks) + 1L]] <- list(k = k, code = 3L, index = index,
          fixed = rep(NA_real_, length(index)), names = as.character(lv$param),
          level = if (is.null(lv$name)) "" else as.character(lv$name))
        next
      }
      index <- as.integer(lv$cor_index)
      if (!code %in% c(0L, 2L) || length(index) != k * (k - 1L) / 2L) next
      fixed <- if (length(lv$cor_fixed) == length(index)) as.numeric(lv$cor_fixed) else
        rep(NA_real_, length(index))
      blocks[[length(blocks) + 1L]] <- list(k = k, code = code, index = index,
        fixed = fixed, names = as.character(lv$param),
        level = if (is.null(lv$name)) "" else as.character(lv$name))
    }
    return(blocks)
  }
  if (!code %in% c(0L, 2L) || !any(table$matrix %in% "RAWPOPVAR")) return(list())
  if (!is.null(spec$model) && .ctPopFactorConstruction(spec$model)) return(list())
  pop <- table[table$matrix %in% "RAWPOPVAR", , drop = FALSE]
  row <- as.integer(pop$row); col <- as.integer(pop$col)
  k <- max(row)
  if (k < 2L) return(list())
  cells <- lower(k)
  index <- integer(nrow(cells)); fixed <- rep(NA_real_, nrow(cells))
  for (r in seq_len(nrow(cells))) {
    hit <- which(row == cells[r, 1L] & col == cells[r, 2L])
    if (length(hit) != 1L) return(list())
    p <- suppressWarnings(as.integer(pop$parnumber[hit]))
    if (!is.na(p) && p > 0L) {
      if (!identical(gsub(" ", "", as.character(pop$transform[hit])),
        paste0("param[", p, "]"))) return(list())
      index[r] <- p
    } else {
      fixed[r] <- as.numeric(pop$value[hit])
    }
  }
  diagonal <- which(row == col)
  names <- sub("^popsd_", "", as.character(pop$param[diagonal][order(row[diagonal])]))
  list(list(k = k, code = code, index = index, fixed = fixed, names = names,
    level = if (is.null(spec$subjectIDname)) "" else as.character(spec$subjectIDname)[1L]))
}

# The model's own covariance matrices' blocks: for each of T0VAR, DIFFUSION
# and MANIFESTVAR with a free correlation, the states its free correlations
# join, and any a fixed nonzero correlation joins to those, since the
# construction couples them. Read from the parameter table, which lays the
# cells out alike on every route. A free correlation under any transform but
# the identity is not the construction's coordinate, and its matrix is left
# unbounded rather than guessed at, as the population's is.
.ctCorBoundMatrices <- function(table, code) {
  blocks <- list()
  for (m in c("T0VAR", "DIFFUSION", "MANIFESTVAR")) {
    rows <- table[table$matrix %in% m, , drop = FALSE]
    if (!nrow(rows)) next
    row <- as.integer(rows$row); col <- as.integer(rows$col)
    p <- suppressWarnings(as.integer(rows$parnumber))
    p[is.na(p)] <- 0L
    value <- suppressWarnings(as.numeric(rows$value))
    # Below the diagonal: ctsem reads a covariance matrix's lower triangle.
    off <- row > col
    free <- off & p > 0L
    if (!any(free)) next
    identity <- gsub(" ", "", as.character(rows$transform[free])) ==
      paste0("param[", p[free], "]")
    if (!all(identity %in% TRUE)) next
    linked <- off & (free | (!is.na(value) & value != 0))
    states <- sort(unique(c(row[free], col[free])))
    repeat {
      more <- sort(unique(c(states, row[linked & col %in% states],
        col[linked & row %in% states])))
      if (length(more) == length(states)) break
      states <- more
    }
    k <- length(states)
    if (k < 2L) next
    cells <- .ctCorBoundLower(k)
    index <- integer(nrow(cells)); fixed <- rep(0, nrow(cells))
    # Under 'z' a cell fixed at zero is a zero covariance, which the matrix's
    # construction solves between connected states (R/ctCov.R); the wall
    # reads the same matrix, so its block says which cells those are.
    zero <- matrix(FALSE, k, k)
    for (r in seq_len(nrow(cells))) {
      a <- states[cells[r, 1L]]; b <- states[cells[r, 2L]]
      hit <- which(off & row == a & col == b)
      if (!length(hit)) next
      hit <- hit[1L]
      if (p[hit] > 0L) index[r] <- p[hit] else
        if (!is.na(value[hit])) fixed[r] <- value[hit]
      zero[cells[r, 1L], cells[r, 2L]] <- p[hit] == 0L && value[hit] %in% 0 &&
        !any(nzchar(.ctCorBoundTransforms(rows, hit)))
    }
    zero <- if (code == 2L) .ctCovLinkedZeros(zero)[cells] else rep(FALSE, nrow(cells))
    names <- vapply(states, function(i) {
      d <- which(row == i & col == i)
      if (length(d) && !is.na(rows$param[d[1L]]) && nzchar(rows$param[d[1L]]))
        as.character(rows$param[d[1L]]) else paste0(m, "[", i, ",", i, "]")
    }, character(1))
    blocks[[length(blocks) + 1L]] <- list(k = k, code = code, index = index,
      fixed = fixed, names = names, level = "", matrix = m, zero = zero)
  }
  blocks
}

# A table row's transforms of every kind, "" where it has none: a fixed cell
# has none.
.ctCorBoundTransforms <- function(rows, hit) {
  fields <- intersect(c("transform", "predicttransform", "updatetransform",
    "tdtransform"), names(rows))
  out <- vapply(fields, function(f) as.character(rows[[f]][hit]), character(1))
  out[is.na(out)] <- ""
  out
}

# The bound, read from the engine rather than duplicated.
.ctCorBoundValue <- function() {
  value <- try(.ctJuliaEval("ContinuousTimeSEM._CTSEM_CORBOUND"), silent = TRUE)
  if (inherits(value, "try-error") || !length(value)) 0.999 else as.numeric(value)[1L]
}

# A bounded block's correlation matrix at raw parameters `raw`, as the engine
# builds it: its cells below the diagonal in column-major order, each the raw
# coordinate its index reads or the value it is fixed at, or from its loadings
# (code 3).
.ctCorBoundMatrix <- function(b, raw) {
  if (b$code == 3L) {
    L <- t(matrix(ifelse(b$index > 0L, raw[pmax(b$index, 1L)], 0), ncol = b$k))
    R <- tcrossprod(.ctLoadingShares(L))
    diag(R) <- 1
    return(R)
  }
  cells <- diag(b$k)
  low <- which(lower.tri(cells), arr.ind = TRUE)
  low <- low[order(low[, 2L], low[, 1L]), , drop = FALSE]
  cells[low] <- ifelse(b$index > 0L, raw[pmax(b$index, 1L)], b$fixed)
  zero <- NULL
  if (any(b$zero)) {
    zero <- matrix(FALSE, b$k, b$k)
    zero[low] <- b$zero
  }
  .ctCovForward(cells, if (b$code == 2L) "z" else "rawcorr", zero)
}

# Each bounded effect's multiple correlation with the others at the fit's
# estimate, whether it is on the bound, and the rank the block's correlation
# matrix points to (`.ctImproveRankFromCov`); NULL when nothing is bounded.
.ctCorBoundReport <- function(fit) {
  blocks <- try(.ctCorBoundSpec(fit$model_spec), silent = TRUE)
  raw <- as.numeric(fit$estimate$raw)
  if (inherits(blocks, "try-error") || !length(blocks) || !length(raw)) return(NULL)
  bound <- .ctCorBoundValue()
  rows <- lapply(blocks, function(b) {
    R <- .ctCorBoundMatrix(b, raw)
    inverse <- try(solve(R), silent = TRUE)
    mc <- if (inherits(inverse, "try-error")) rep(1, b$k) else
      sqrt(pmax(0, 1 - 1 / (diag(R) * diag(inverse))))
    # The wall lets an estimate sit a hair past the bound; within 5e-4 of it
    # is on it.
    data.frame(matrix = if (is.null(b$matrix)) "population" else b$matrix,
      level = b$level, effect = b$names, multiple_correlation = mc,
      at_bound = mc >= bound - 5e-4, rank = .ctImproveRankFromCov(R), k = b$k,
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  attr(out, "bound") <- bound
  out
}

# The rank each bounded block's correlation matrix points to across a
# sample's draws, as `.ctCorBoundReport()` reads it at an estimate: the median
# over up to `maxdraws` draws, evenly spaced, of `.ctImproveRankFromCov()`,
# rounded up so as not to suggest less than the draws show. Draw by draw
# rather than at the draws' mean, since near-singular draws turned different
# ways average to a matrix of higher rank. NULL when nothing is bounded or
# there are no draws.
.ctCorBoundDrawRank <- function(fit, maxdraws = 400L) {
  blocks <- try(.ctCorBoundSpec(fit$model_spec), silent = TRUE)
  if (!inherits(blocks, "try-error"))
    blocks <- Filter(function(b) is.null(b$matrix), blocks)
  draws <- fit$estimate$rawposterior
  if (inherits(blocks, "try-error") || !length(blocks) || is.null(draws) ||
      !NROW(draws)) return(NULL)
  draws <- as.matrix(draws)
  use <- unique(round(seq(1, nrow(draws), length.out = min(maxdraws, nrow(draws)))))
  rows <- lapply(blocks, function(b) {
    ranks <- vapply(use, function(i) {
      r <- .ctImproveRankFromCov(.ctCorBoundMatrix(b, draws[i, ]))
      if (length(r) && is.finite(r)) as.numeric(r) else NA_real_
    }, numeric(1))
    if (all(is.na(ranks))) return(NULL)
    data.frame(level = b$level, k = b$k,
      rank = as.integer(ceiling(stats::median(ranks, na.rm = TRUE))),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# What a sample whose transitions stopped at the bound says about its
# covariance's rank (`$corbound_rank`, `.ctCorBoundDrawRank()`): for each level
# whose median draw points below its number of effects, that rank and the
# `poprank` that would fit it, as the fit's warning suggests at an estimate.
# Empty where there is none.
.ctSampleBoundRankNote <- function(diagnostics) {
  r <- diagnostics$corbound_rank
  if (is.null(r) || !NROW(r)) return("")
  r <- r[is.finite(r$rank) & r$rank < r$k, , drop = FALSE]
  if (!NROW(r)) return("")
  levels <- length(unique(diagnostics$corbound_rank$level)) > 1L
  paste0(" The population covariance is about rank ", r$rank, " of ", r$k,
    if (levels) paste0(" at level ", r$level) else "",
    " in the median draw. ", vapply(r$rank, .ctCorBoundAdvice, "", levels),
    collapse = "")
}

# What to do about a population covariance on the bound. On one level,
# `ctModelImprove(reduceOnly = TRUE)` refits it with fewer shared dimensions
# and own variances and keeps the fewest the data allow (`.ctImproveRankStep()`);
# its rank step is for single level models, so a model with levels is pointed
# at `poprank` itself.
.ctCorBoundAdvice <- function(rank, levels = FALSE) {
  if (isTRUE(levels)) return(paste0("Consider poprank = ", rank,
    " or fewer varying parameters."))
  paste0("ctModelImprove(fit, reduceOnly = TRUE) refits it with fewer shared ",
    "dimensions and own variances (poprank, popunique), and keeps the fewest the ",
    "data allow.")
}

# One warning per level with an effect on the bound.
.ctCorBoundWarn <- function(report) {
  if (is.null(report) || !any(report$at_bound)) return(invisible(NULL))
  if (!is.null(report$matrix)) {
    own <- report$matrix != "population"
    for (m in unique(report$matrix[own & report$at_bound])) {
      r <- report[report$matrix == m, , drop = FALSE]
      warning(m, " correlations at their bound (multiple correlation ",
        attr(report, "bound"), ") for ", paste(r$effect[r$at_bound], collapse = ", "),
        ": the matrix is near singular, about rank ", r$rank[1L], " of ", r$k[1L],
        ". See fit$corbound.", call. = FALSE)
    }
    report <- report[!own, , drop = FALSE]
    if (!any(report$at_bound)) return(invisible(NULL))
  }
  levels <- unique(report$level[report$at_bound])
  for (lv in levels) {
    r <- report[report$level == lv, , drop = FALSE]
    warning("Random-effect correlations at their bound (multiple correlation ",
      attr(report, "bound"), ") for ", paste(r$effect[r$at_bound], collapse = ", "),
      if (length(unique(report$level)) > 1L) paste0(" at level ", lv),
      ": the population covariance is near singular, about rank ", r$rank[1L],
      " of ", r$k[1L], ". ", .ctCorBoundAdvice(r$rank[1L],
        length(unique(report$level)) > 1L), " See fit$corbound.", call. = FALSE)
  }
  invisible(NULL)
}
