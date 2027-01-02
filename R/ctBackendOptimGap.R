# Certifying convergence, rather than asserting it from a gradient ------------
#
# A gradient is not a convergence criterion. `max|g|` has units of log
# likelihood per unit parameter, so what counts as small depends on how each
# parameter happens to be scaled, and the engine's own rule compared it against
# `1e-6 * max(1, |loglik|)` -- a threshold in log likelihood units, which is
# dimensionally a different thing, carries the likelihood's arbitrary additive
# constants, and therefore *loosens* when the manifest variables are rescaled.
#
# What can be certified, once the curvature is known, is the quantity the
# optimizer is actually trying to make zero:
#
#     gap = 1/2 g' H^-1 g
#
# with `H` the observed information. Under the local quadratic approximation
# that is the log likelihood still available -- the predicted improvement from
# taking the Newton step -- so it is in log likelihood units, it is invariant
# to any nonsingular linear reparameterisation, and a tolerance set on it means
# the same thing for every model. `lambda = sqrt(2 * gap)` is the Mahalanobis
# length of that Newton displacement in the information metric: in one
# dimension it is literally the displacement in standard errors, and in several
# it is the joint distance, which is not the same claim.
#
# ## Flat directions are checked, not discarded
#
# `H^-1` does not exist when a direction has no curvature, and the obvious
# repair -- compute the gap on the positive-curvature subspace and ignore the
# rest -- is unsafe. The gradient can have a large component in a near-null
# eigenvector, and dropping it would report a tiny gap at a point that is
# plainly not stationary: the flatter the direction, the more of the remaining
# likelihood it can hold, and the more certain the projected answer looks.
#
# So the excluded directions are *measured* instead. `gap` covers the subspace
# whose curvature the data supports; the component of the gradient outside it
# is stepped along and the actual change in log likelihood recorded. Measuring
# rather than thresholding matters because a norm in those directions has the
# same units problem this whole file exists to remove, and because in a flat
# direction the quadratic model is exactly what cannot be trusted -- the
# engine's own `_ctsem_overshot` answers its question the same way, by taking
# the step and looking.
#
# ## Six outcomes, not two
#
# In the order `.ctBackendCertify()` checks them, and the first that applies
# wins -- except that a gap which is not a number is also `unknown`, found
# after `saturated` because it is only read there.
#
#   unknown        the curvature could not be decomposed, or the gap is not a
#                  number, so nothing is claimed either way
#   notmaximum     the overshoot probe found better, or a direction has
#                  negative curvature the saddle ladder found a gain along or
#                  could not walk: the point is a saddle whatever the gap says
#   notstationary  a flat direction with a live gradient: stepping along it
#                  gains likelihood, so this is not a maximum, and the gap
#                  cannot see it because that direction was excluded
#   saturated      a transform has saturated, where the gradient underflows to
#                  zero and the curvature with it, so no tolerance means
#                  anything for that coordinate. The point is still a maximum
#   suboptimal     the gap says the optimum is measurably above this estimate
#   certified      the gap is below tolerance and the excluded directions hold
#                  no material likelihood
#
# `saturated` was called `unidentified` until 2026-09-25. It never meant more
# than a saturated transform -- a flat direction whose probe gains nothing is
# `certified`, and `fit$identifiability` is what names it -- so the old word
# claimed a verdict this status does not make. A stored fit may still carry it;
# `.ctBackendCertificationStatus()` reads it as the new one.
#
# Negative curvature is measured too. A direction whose curvature is zero by
# symmetry -- a population loading the data fix the length of and not the
# direction, among dimensions nothing else informs -- comes out of the Hessian
# at rounding of either sign, and the bar below calls any of them past -1e-8 of
# the largest a saddle. On the SNSF pilot that was -0.016 against 1.2e6, a
# third past the bar, with three twins of the same direction positive; on the
# same model's full data its twin came out a third inside and certified. So a
# negative direction the engine's saddle ladder walked on both sides and found
# no more than the tolerance along (`.ctBackendSaddleFlat()`) is read as the
# flat direction it was measured to be, and the probe and the identifiability
# report take it from there; one it could not walk is still a saddle.
#
# `notstationary` and `saturated` were one status, and they are not one
# finding: the first is a fit nobody should use and the second is a fit with a
# result in it -- a population scale with no individual differences behind it is
# the usual cause, and reporting that as a failure to converge is the mistake
# `test-julia-convergence.R` exists to prevent.
#
# The saturation verdict is consulted rather than recomputed. A saturated
# parameter has both a zero gradient and no curvature, so it lands in the
# excluded subspace with nothing to report, and a certification that did not
# ask would contradict the warning the fit already carries.
#
# ## Arithmetic in the engine, verdicts here
#
# The Hessian, the Newton steps, the escape from a saddle and the probe along
# the flat directions are the engine's: its finish (`_ctsem_newton_finish`)
# ends the optimiser's run on them and hands them back, so a fit is certified
# without another engine call in the common case. What stays here is what is
# cheap on a matrix and tested without an engine -- the gap, the split into
# trusted and flat directions, the verdict and its words -- and the one
# decision about what to do next (`.ctBackendCorrectResult()`).

# Eigen-decomposition of the observed information, with the trusted subspace
# marked.
#
# `rtol` is `.ctBackendNullMass()`'s, deliberately: two rules for "this
# direction has no curvature" that can disagree is how a fit comes to be
# described one way by its intervals and another by its convergence.
#
# `vectors = FALSE` is for a caller that reads the marks alone (how many
# directions are negative, or trusted): the eigenvalues without their vectors
# take a third of the time, and `vectors` comes back NULL.
#' @keywords internal
.ctBackendInformationSplit <- function(hessian, rtol = .ctFlatDirectionRtol(),
  negative = 1e-8, vectors = TRUE) {
  if (is.null(hessian)) return(NULL)
  hessian <- as.matrix(hessian)
  if (nrow(hessian) != ncol(hessian) || !nrow(hessian)) return(NULL)
  if (!all(is.finite(hessian))) return(NULL)
  information <- -(hessian + t(hessian)) / 2
  decomposition <- try(eigen(information, symmetric = TRUE,
    only.values = !vectors), silent = TRUE)
  if (inherits(decomposition, "try-error")) return(NULL)
  values <- decomposition$values
  scale <- max(values)
  if (!is.finite(scale) || scale <= 0) {
    # Not a maximum in any direction, so there is no trusted subspace at all
    # and the caller needs to hear that rather than an empty gap.
    scale <- max(abs(values))
    if (!is.finite(scale) || scale <= 0) return(NULL)
    return(list(values = values, vectors = decomposition$vectors,
      scale = scale, trusted = rep(FALSE, length(values)),
      negative = values < -negative * scale))
  }
  list(values = values, vectors = decomposition$vectors, scale = scale,
    trusted = values > rtol * scale,
    negative = values < -negative * scale)
}

# The predicted remaining log likelihood, and what is outside it.
#
# Returns the gap over the trusted subspace, the Newton displacement that would
# realise it, and the gradient component the projection left behind -- as a
# vector, because the caller measures it rather than comparing its norm to
# anything.
#' @keywords internal
.ctBackendOptimGap <- function(hessian, gradient, rtol = .ctFlatDirectionRtol(),
  negative = 1e-8) {
  gradient <- as.numeric(gradient)
  split <- .ctBackendInformationSplit(hessian, rtol = rtol,
    negative = negative)
  empty <- list(gap = NA_real_, lambda = NA_real_, step = NULL,
    residual = NULL, residual_norm = NA_real_, ntrusted = NA_integer_,
    nflat = NA_integer_, nnegative = NA_integer_, ok = FALSE)
  if (is.null(split) || length(gradient) != length(split$values)) return(empty)
  if (!all(is.finite(gradient))) return(empty)

  keep <- split$trusted
  vectors <- split$vectors[, keep, drop = FALSE]
  values <- split$values[keep]
  # Coefficients of the gradient in the trusted eigenbasis. The gap is a sum of
  # squares over curvature, which is where the invariance comes from: rescale a
  # parameter and both the coefficient and the eigenvalue move to compensate.
  coefficients <- as.numeric(crossprod(vectors, gradient))
  gap <- if (!length(values)) 0 else 0.5 * sum(coefficients^2 / values)
  step <- if (!length(values)) rep(0, length(gradient)) else
    as.numeric(vectors %*% (coefficients / values))
  residual <- gradient - as.numeric(vectors %*% coefficients)
  list(gap = gap, lambda = sqrt(2 * max(gap, 0)), step = step,
    residual = residual, residual_norm = sqrt(sum(residual^2)),
    ntrusted = sum(keep), nflat = sum(!keep & !split$negative),
    nnegative = sum(split$negative),
    # The direction the point is not a maximum along -- the most negative
    # curvature -- so a report can say which parameters it runs through.
    negative_vector = if (any(split$negative))
      split$vectors[, which.min(split$values)] else NULL,
    # The smallest curvature still trusted, which is what sets how tight a
    # gradient has to be before the gap can be under a given tolerance.
    lambda_min = if (length(values)) min(values) else NA_real_, ok = TRUE)
}

# What the excluded directions are actually worth, in log likelihood.
#
# A norm of the leftover gradient cannot answer this: it has the units the rest
# of this file exists to avoid, and in a direction with no curvature the
# quadratic model that would convert it into a likelihood is precisely the one
# that does not hold. So step along it and look. The stepping is the engine's
# (`_ctsem_flat_probe`, at 0.25, 1 and 4 raw units), through the route's own
# predicate, so a Laplace point whose inner solve did not converge is refused
# rather than compared -- which the R-side probe this replaced could not see.
#
# A fit's certification reads the probe the optimiser's finish already ran
# (`.ctBackendEndgameOf()`); this is for a certification assembled from a
# Hessian R holds (`.ctBackendCertification()`). NULL when there was nothing to
# probe or the engine could not, which `.ctBackendCertify()` reads as no gain
# measured.
#
# Besides the gain it returns what a reader needs to weigh it: the length that
# gave it, the longest length the objective could be evaluated at, and the unit
# direction, so a message can name the parameters it runs through. A gain of
# 5.5e-05 at a quarter of a unit, found by a probe that looked no further than
# four, says something different from a ridge, and the verdict alone could not
# tell them apart. `engine` gives the module and the objective probed, as a
# density's `'engine'` attribute does.
#' @keywords internal
.ctBackendFlatProbe <- function(engine, at, direction) {
  direction <- as.numeric(direction)
  size <- sqrt(sum(direction^2))
  if (!is.finite(size) || size <= 0) return(NULL)
  out <- try(.ctJuliaGet(engine()$module$ctsem_flat_probe(
    engine()$objective, .ctJuliaNumericVector(as.numeric(at)),
    .ctJuliaNumericVector(direction))), silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  .ctBackendProbeFields(out, length(direction))
}

# What the saddle ladder measured at the returned point, off an engine result
# (`newton_saddle_walked`, `newton_saddle_gain`): the negative directions it
# walked and the most it found along them. NULL when the result has no such
# record -- an engine from before it, a fake in a test -- which
# `.ctBackendCertify()` reads as not measured.
#' @keywords internal
.ctBackendSaddleFields <- function(r) {
  walked <- suppressWarnings(as.integer(r[["newton_saddle_walked"]])[1L])
  if (!length(walked) || is.na(walked)) return(NULL)
  list(walked = walked,
    gain = suppressWarnings(as.numeric(r[["newton_saddle_gain"]])[1L]))
}

# Whether the saddle ladder measured every direction of negative curvature --
# both sides of each, at its shortest rung at least -- and found no more than
# `tolerance` along any. `saddle` is `.ctBackendSaddleFields()`'s, or a
# certification record carrying `saddle_walked` and `saddle_gain`.
#' @keywords internal
.ctBackendSaddleFlat <- function(saddle, nnegative, tolerance) {
  if (!is.list(saddle)) return(FALSE)
  walked <- suppressWarnings(as.integer(.ctJuliaOr(saddle[["walked"]],
    saddle[["saddle_walked"]]))[1L])
  gain <- suppressWarnings(as.numeric(.ctJuliaOr(saddle[["gain"]],
    saddle[["saddle_gain"]]))[1L])
  isTRUE(nnegative > 0L) && isTRUE(walked >= nnegative) &&
    isTRUE(is.finite(gain) && gain <= tolerance)
}

# The saddle ladder at a point, for a certification R assembles from a Hessian
# it holds (`ctsem_saddle_probe`): no step, every negative direction walked.
# NULL when the engine could not, which `.ctBackendCertify()` reads as not
# measured.
#' @keywords internal
.ctBackendSaddleProbe <- function(module, objective, at, hessian, ascent = NULL) {
  hessian <- as.matrix(hessian)
  storage.mode(hessian) <- "double"
  out <- try(.ctJuliaGet(module$ctsem_saddle_probe(objective,
    .ctJuliaNumericVector(as.numeric(at)), .ctJuliaPut(hessian),
    ascent = if (is.null(ascent)) NULL else .ctJuliaNumericVector(ascent))),
    silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  .ctBackendSaddleFields(out)
}

# The probe's numbers off an engine result, in the shape `.ctBackendCertify()`
# reads, or NULL when it did not run. The engine never sends an empty vector --
# it would hang the bridge -- so `probe_ran` is what says there is a direction.
#' @keywords internal
.ctBackendProbeFields <- function(r, npar) {
  if (!isTRUE(r$probe_ran)) return(NULL)
  direction <- suppressWarnings(as.numeric(r$probe_direction))
  if (length(direction) != npar || !all(is.finite(direction))) return(NULL)
  list(gain = as.numeric(r$probe_gain)[1L],
    length = as.numeric(r$probe_length)[1L],
    longest = as.numeric(r$probe_longest)[1L], direction = direction,
    ok = TRUE)
}

# The flat walk's record off an engine result (`_ctsem_flatwalk_fields`), or
# NULL when none ran. The engine walks every direction its final Hessian does
# not trust once, for the finish's escape, the certification's probe and the
# verdicts R's flat-direction screen gives (`_ctsem_flat_walk`), so the
# uncertainty stage reads those verdicts here rather than walking the same
# directions again (`.ctBackendFlatScreen()`). The bridge hangs on an empty
# vector, so the engine pads what it has nothing to send with one entry;
# `newton_flat_ran` and the candidates say what is real.
#' @keywords internal
.ctBackendFlatWalkFields <- function(r, npar) {
  if (!isTRUE(as.logical(r$newton_flat_ran)[1L])) return(NULL)
  at <- suppressWarnings(as.numeric(r$newton_flat_at))
  values <- suppressWarnings(as.numeric(r$newton_flat_eigenvalues))
  if (length(at) != npar || length(values) != npar) return(NULL)
  candidates <- suppressWarnings(as.integer(r$newton_flat_candidates))
  candidates <- candidates[!is.na(candidates) & candidates >= 1L &
    candidates <= npar]
  vectors <- NULL
  if (length(candidates)) {
    vectors <- as.matrix(r$newton_flat_eigenvectors)
    if (!identical(dim(vectors), c(as.integer(npar), as.integer(npar))))
      return(NULL)
    storage.mode(vectors) <- "double"
  }
  gain <- suppressWarnings(as.numeric(r$newton_flat_gain)[1L])
  if (!length(gain) || !is.finite(gain)) gain <- 0
  point <- suppressWarnings(as.numeric(r$newton_flat_point))
  direction <- suppressWarnings(as.integer(r$newton_flat_direction)[1L])
  list(at = at, eigenvalues = values, eigenvectors = vectors,
    candidates = candidates, change = as.numeric(r$newton_flat_change),
    flat = as.logical(r$newton_flat_flat), gain = gain,
    point = if (gain > 0 && length(point) == npar) point else NULL,
    direction = if (is.na(direction) || direction < 1L) NA_integer_ else direction,
    evaluations = as.integer(r$newton_flat_evaluations)[1L],
    complete = isTRUE(as.logical(r$newton_flat_complete)[1L]))
}

# What `.ctOptimFlatDirectionScreen()` returns, from a flat walk's record
# (`.ctBackendFlatWalkFields()`): NULL where no direction was a candidate,
# as the screen returns before walking anything. The eigenvalues and vectors
# are the engine's decomposition of the same Hessian, which the verdicts
# index; `gain` counts only past `tolerance`, as the screen's does.
#' @keywords internal
.ctOptimScreenFromWalk <- function(walk, tolerance = 1e-6) {
  if (is.null(walk) || !length(walk$candidates)) return(NULL)
  change <- walk$change
  change[is.nan(change)] <- NA_real_
  found <- is.finite(walk$gain) && walk$gain > tolerance && !is.null(walk$point)
  list(eig = list(values = walk$eigenvalues, vectors = walk$eigenvectors),
    flat = walk$flat, change = change, bar = stats::qchisq(0.95, 1) / 2,
    rtol = 1e-7, candidates = walk$candidates, lengths = c(0.25, 1, 4),
    base = NA_real_, evaluations = walk$evaluations,
    gain = if (found) walk$gain else 0,
    point = if (found) walk$point else NULL,
    direction = if (found) walk$direction else NA_integer_, walked = TRUE)
}

# The flat-direction screen of a julia fit's uncertainty stage, as a function
# of the Hessian that stage settles on (`ctOptimComputeUncertainty()`'s
# `flatscreen`): the record of the walk the fit's finish made on that Hessian
# at `est` where it is the stored one (`stored$flatwalk`), else the engine's
# walk on it now (`ctsem_flat_walk`), on the density's own objective
# (`attr(lpgFunc, "engine")`). FALSE where neither can be had, and R walks
# (`.ctOptimFlatDirectionScreen()`); NULL from here where the stage's Hessian
# is not the objective's (a density's own terms added to it), whose
# directions R walks on the density it scores.
#' @keywords internal
.ctBackendFlatScreen <- function(stored, objectivehessian, hessian, est,
    lpgFunc, cores = NA_integer_) {
  if (is.null(hessian) || !identical(objectivehessian, hessian)) return(NULL)
  engine <- attr(lpgFunc, "engine")
  est <- as.numeric(est)
  function(hess) {
    walk <- stored$flatwalk
    reuse <- !is.null(walk) && isTRUE(walk$complete) &&
      identical(hessian, stored$hessian) &&
      length(walk$at) == length(est) &&
      isTRUE(all.equal(as.numeric(walk$at), est, tolerance = 0))
    if (!reuse) {
      if (!is.function(engine)) return(FALSE)
      e <- try(engine(), silent = TRUE)
      if (inherits(e, "try-error") || !isTRUE(tryCatch(
          is.function(e$module$ctsem_flat_walk), error = function(err) FALSE)))
        return(FALSE)
      m <- as.matrix(hess)
      storage.mode(m) <- "double"
      out <- try(.ctBackendWithMaxChunks(cores, .ctJuliaGet(
        e$module$ctsem_flat_walk(e$objective, .ctJuliaNumericVector(est),
          .ctJuliaPut(m)))), silent = TRUE)
      if (inherits(out, "try-error")) return(FALSE)
      walk <- .ctBackendFlatWalkFields(out, length(est))
      if (is.null(walk)) return(FALSE)
    }
    .ctOptimScreenFromWalk(walk)
  }
}

# The parameters a direction runs through: those carrying at least `share` of
# its largest component, largest first, at most `most` of them.
#
# One rule for the places that point a reader at the parameters of one
# direction -- the not-a-maximum and flat-gain messages below and the
# certification's `residual_parameters` -- so such a direction is described
# the same way wherever it is named. A share of the largest rather than an
# absolute loading: a unit vector spread over ten coordinates has loadings near
# 0.32 and one over twenty near 0.22, so an absolute bar of 0.25 names every
# coordinate of the first and none of the second.
#
# Not the identifiability report's rule, which answers a different question --
# which coordinates the data leave undetermined -- and so names every
# coordinate carrying `.ctNullMassBar()` of the flat subspace. It used this
# one, and a third of the largest cut through the loadings of a ridge that
# turns as the optimiser walks it: nine names at one stopping point, seven at
# another. See `.ctBackendIdentifiability()`.
#' @keywords internal
.ctBackendLoadedCoordinates <- function(vector, share = 1 / 3, most = Inf) {
  size <- abs(as.numeric(vector))
  if (!length(size) || !any(is.finite(size)) || max(size, na.rm = TRUE) <= 0) {
    return(integer())
  }
  keep <- which(is.finite(size) & size >= share * max(size, na.rm = TRUE))
  keep <- keep[order(size[keep], decreasing = TRUE)]
  keep[seq_len(min(length(keep), most))]
}

# What a flat direction that still gains is worth, in the words a reader needs:
# which parameters, how much, how far along, and how far the probe looked.
#
# The verdict itself stays `notstationary` -- a small gain that turns within the
# probe did not mean a maximum on AnomAuth S2, which had 1.6 exact nats further
# out -- so what changes is that the message says what was measured rather than
# asserting more than that. `parnames` is optional; without it the direction is
# described by its size alone.
#' @keywords internal
.ctBackendFlatGainReason <- function(probe, parnames = NULL) {
  gain <- suppressWarnings(as.numeric(probe$gain)[1L])
  at <- suppressWarnings(as.numeric(probe$length)[1L])
  longest <- suppressWarnings(as.numeric(probe$longest)[1L])
  involved <- character()
  if (!is.null(parnames) && length(probe$direction) == length(parnames)) {
    involved <- parnames[.ctBackendLoadedCoordinates(probe$direction, most = 4L)]
  }
  paste0("a flat direction",
    if (length(involved)) paste0(" (", paste(involved, collapse = ", "), ")"),
    " still gains ", signif(gain, 2),
    if (isTRUE(at > 0)) paste0(" within ", signif(at, 3),
      " raw units of the estimate"),
    if (isTRUE(longest > 0)) paste0("; the probe looked no further than ",
      signif(longest, 3)))
}

# The verdict, in the terms a reader needs.
#
# `saturated` is the fit's own, not recomputed here: a saturated transform
# reports a zero gradient and no curvature, so it passes every test in this
# file for the wrong reason, and the fit already says so.
#
# `parnames`, when given, lets a `notstationary` reason name the parameters the
# flat direction runs through. Everything else here is arithmetic on the gap
# and the probe, which is what keeps it testable without a fit.
#' @keywords internal
.ctBackendCertify <- function(gap, probe = NULL, tolerance = 0.01,
  saturated = FALSE, overshot = FALSE, parnames = NULL, saddle = NULL) {
  if (is.null(gap) || !isTRUE(gap$ok)) {
    return(list(status = "unknown", certified = FALSE,
      reason = "the curvature at the estimate could not be decomposed"))
  }
  residual_gain <- if (is.null(probe)) NA_real_ else as.numeric(probe$gain)[1L]
  if (isTRUE(overshot)) {
    return(list(status = "notmaximum", certified = FALSE,
      reason = "the optimizer overstepped into a flat region of a transform"))
  }
  # Negative curvature the saddle ladder walked and found nothing along is
  # rounding on a flat direction (see the head of this file); it falls through
  # to the probe, which covers it, as a flat direction does.
  if (isTRUE(gap$nnegative > 0L) &&
      !.ctBackendSaddleFlat(saddle, gap$nnegative, tolerance)) {
    gain <- if (is.list(saddle)) suppressWarnings(as.numeric(saddle$gain)[1L]) else NA
    return(list(status = "notmaximum", certified = FALSE,
      reason = if (isTRUE(gain > tolerance)) paste0("the likelihood rises by ",
        signif(gain, 2), " along a direction of negative curvature, so this ",
        "point is not a maximum") else paste0(gap$nnegative, " direction",
        if (gap$nnegative > 1L) "s have" else " has",
        " negative curvature, so this point is not a maximum")))
  }
  material <- is.finite(residual_gain) && residual_gain > tolerance
  if (material) {
    return(list(status = "notstationary", certified = FALSE,
      reason = .ctBackendFlatGainReason(probe, parnames)))
  }
  if (isTRUE(saturated) && isTRUE(gap$nflat > 0L)) {
    return(list(status = "saturated", certified = FALSE,
      reason = paste0("a parameter transform has saturated, so the data say ",
        "nothing about that parameter there. fit$identifiability names it")))
  }
  if (!is.finite(gap$gap)) {
    return(list(status = "unknown", certified = FALSE,
      reason = "the predicted gap is not a number"))
  }
  if (gap$gap > tolerance) {
    return(list(status = "suboptimal", certified = FALSE,
      reason = paste0("the optimum is about ", signif(gap$gap, 3),
        " log likelihood above this estimate")))
  }
  list(status = "certified", certified = TRUE,
    reason = paste0("the optimum is within ", signif(tolerance, 3),
      " log likelihood of this estimate"))
}

# The certification's number, in the shape `ctParticleLik()` also reports --
# see R/ctFitGap.R for why one shape.
#' @keywords internal
.ctBackendCertifyGap <- function(gap, tolerance = 0.01) {
  .ctFitGap("curvature", gap = if (is.null(gap)) NA_real_ else gap$gap,
    tolerance = tolerance,
    remedy = paste0("A gap above the bar means the optimiser stopped short; ",
      "ctFit() continues from the curvature automatically unless ",
      "optimcontrol$certify = FALSE."))
}

# The bar a fit has to clear, in objective units.
#
# `lambda = sqrt(2 * gap)` is the displacement from the maximum in the
# information metric -- standard errors -- whatever the amount of data, so the
# bar is stated there: 0.01 se (`.ctBackendGapSe`), a gap of 5e-5. What it is
# for is that the point certified has the Hessian of the maximum, for its
# standard errors and for the reports read off that curvature: a Hessian
# formed within `hessianreuse` (0.3 se) of the estimate is taken as the
# estimate's, so a point certified 0.01 se from the maximum is far inside
# that, and L-BFGS aims a tenth again closer before it hands over
# (`.ctBackendInnerGapTol()`).
#
# Until 2026-11-01 the bar was 1e-6 (0.0014 se), set by the curvature-based
# reports: on a degenerate fixture (six subjects, four waves, ten population
# correlations) identifiability missed the flat direction at a gap of 3e-4
# and found it at 4e-7, before it named coordinates by their share of a
# direction and the profile walk followed a curved ridge back. At 0.01 se, on
# the bench's 70 default cells and 48 refined fits, estimates moved 0.0001 se
# in the median fit and 0.006 at the 90th percentile and no end value fell by
# more than 0.006 nats (CT-SEM review/bench/2026-11-01-sebar.md). On that
# kind of fixture rebuilt (six subjects, four waves, five random effects;
# CT-SEM scripts/sebar-2026-11/degenerate_ridge.R, three data sets)
# identifiability named the same weak directions and parameters at 5e-5 as
# at 1e-6, and at 3e-4 one fewer direction on one of them: the reports' need
# lies between, and 0.01 se is on its safe side. A fit that wants more
# precision for them asks for `gaptol = 1e-6`.
#
# The controls are read from wherever the fit keeps them
# (`.ctBackendFitOptimcontrol()`).
#' @keywords internal
.ctBackendGapTolerance <- function(fit, default = .ctBackendDefaultGapTol()) {
  .ctBackendConvergeTol(.ctBackendFitOptimcontrol(fit), default = default)
}

# The bar's distance from the maximum, in standard errors, and the gap it is.
.ctBackendGapSe <- 0.01
#' @keywords internal
.ctBackendDefaultGapTol <- function() .ctBackendGapSe^2 / 2

# The bar itself, from the controls rather than from a fit.
#
# `.ctBackendGapTolerance()` needs a fit and the optimiser needs the same number
# before there is one, so the reading lives here and both ask it. One default in
# one place (`.ctBackendDefaultGapTol()`): a second copy of the number is how a
# tolerance gets changed in one reader and not the other.
#' @keywords internal
.ctBackendConvergeTol <- function(optimcontrol = list(),
    default = .ctBackendDefaultGapTol()) {
  value <- if (is.null(optimcontrol)) NULL else optimcontrol$gaptol
  if (is.null(value)) return(default)
  value <- suppressWarnings(as.numeric(value)[1L])
  if (!is.finite(value) || value <= 0) return(default)
  value
}

# The bar a certification holds one engine result to: `tolerance`, or where the
# run found its objective resolves nothing finer, what the run's own verdict
# held it to (`converge_floor`, the engine's `_ctsem_tolerance`), so that the
# engine and this read one number. A run on a fit whose objective is not
# smooth at its maximum -- a unit's term at a kink, a rule's nodes -- has a
# finish whose Newton step no trust radius finds any of, and held to the bar
# alone it was resumed for more of what it had just shown it could not find:
# the affect pilot (2026-11-01) for a second five-hour Hessian, on 6.1e-5 nats.
# A little room over the floor, because this gap is from R's decomposition of
# the Hessian the engine decomposed, which agrees with it to its last bits.
#' @keywords internal
.ctBackendResolvedTolerance <- function(result, tolerance) {
  floor <- suppressWarnings(as.numeric(result[["converge_floor"]])[1L])
  if (!length(floor) || !is.finite(floor) || floor <= tolerance) return(tolerance)
  floor * (1 + 1e-6)
}

# Which directions the post-fit overshoot probe pulls back, from the controls.
#
# `"magnitude"` (the default) pulls back prefixes of the coordinates ordered by
# |raw|, jointly; `"saturation"` pulls back each coordinate the saturation
# detector flagged, one at a time, which is what this did before; `"off"` skips
# it. See `_ctsem_overshot` in the engine for what each costs and catches.
#
# Off is a real option and not a footgun to be hidden: the probe costs up to
# `8 * npar` value-only evaluations per optimisation stage (one per pullback
# fraction per prefix), and on a large model that is a visible fraction of the
# fit -- 3% to 38% on the optimiser bench. What it buys is that a fit stopped in
# a degenerate corner says so instead of reporting convergence. The engine
# skips it where every coordinate is small and nothing is flagged
# (`_CTSEM_OVERSHOOT_MIN_RAW`), which is where it never found anything.
#' @keywords internal
.ctBackendOvershootProbe <- function(optimcontrol = list(),
    default = "magnitude") {
  value <- if (is.null(optimcontrol)) NULL else optimcontrol$overshoot
  if (is.null(value)) return(default)
  value <- as.character(value)[1L]
  allowed <- c("magnitude", "saturation", "off")
  if (!value %in% allowed) {
    stop("optimcontrol$overshoot must be one of ",
      paste(allowed, collapse = ", "), ", not ", sQuote(value), call. = FALSE)
  }
  value
}

# When the engine looks for a stalled fit: the window, a number of
# iterations, over which a stage's own gain is read against bars in nats
# (`_ctsem_stalled` in the engine), whatever the fit gained before it.
#
# This is only half of the test. Firing it costs a derivative pass over the
# transforms, and the fit is stopped only if that finds one flat -- so the
# bar is deliberately loose, and it is the conjunction rather than this bar
# that decides anything. See `_ctsem_stall_verdict!`.
#
# `stallwindow = 0` switches the whole check off.
#
# Provenance: the window of 80 iterations was set by hand on the
# flat-transform fixtures the watch was built for (fcae6459, 2026-09-14) -- a
# drift started inside `-log1p_exp`'s flat region, now the slow tier of
# `test-julia-convergence.R`, and `test_state_sampling.jl`'s count model for
# the case the conjunction must leave alone. No sweep over it is on record.
# The watch's other two constants -- cooldown 30, flat ratio 1e-3 -- have the
# same provenance and are read inline in `.ctJuliaOptimise()`.
#' @keywords internal
.ctBackendStallWindow <- function(optimcontrol = list(), default = 80L) {
  value <- if (is.null(optimcontrol)) NULL else optimcontrol$stallwindow
  if (is.null(value)) return(default)
  value <- suppressWarnings(as.integer(value)[1L])
  if (is.na(value) || value < 0L) default else value
}

# Where to restart a fit that stopped on a boundary, or NULL if there is
# nowhere better to go.
#
# The engine only stops a stage when its own probe has already found a better
# point -- stalled, flat, *and* somewhere to go, all three -- so that point
# comes back on the result and is used as it stands. Recomputing the ladder
# here would cost `8 * npar` objective evaluations for an answer already in
# hand, which on a laplace fit near a degenerate corner is a couple of minutes.
#
# Both of those judge a move with every other coordinate where it is. The
# run-off escape is for a stage that finished normally and is nonetheless
# sitting where a coordinate has run off into flat space, in a basin whose
# alternative needs the rest of the model rearranged first
# (`.ctBackendRunOff()`): on the spot that point is worse (1257 nats on the
# dis model), so it is held while the rest re-optimise, then freed, and kept
# only if it wins. It replaced an opt-in escape (`escapesaturated`) that set
# saturated coordinates to raw zero and refitted unpinned: zero is no simpler
# value (a drift of -1.39, an sd of 0.69), a coordinate flat for a reason
# other than its transform was never tried, and unpinned the rest of the
# model slid it back.
#' @keywords internal
.ctBackendStallEscape <- function(result, optimcontrol, model_spec,
    verbose = 0, escapes = TRUE, tried = integer(), runoffonly = FALSE,
    gradient = "adjoint", cores = NA_integer_, restart = NULL) {
  # `escapes = FALSE` on the state-explicit route, where the joint mode is
  # degenerate: the innovations re-optimise to absorb almost any parameter
  # change, so a pullback can nearly always find something and "not a maximum"
  # stops being informative. The same reason the two stopping rules are off
  # there -- see `.ctJuliaOptimise()`.
  if (!isTRUE(escapes)) return(NULL)
  npar <- length(as.numeric(result$minimizer))
  point <- suppressWarnings(as.numeric(result$stall_point))
  # With the stall escapes' budget spent, only a run-off escape, which has its
  # own bound (`runoffonly`, `.ctBackendCorrectResult()`).
  if (!runoffonly && isTRUE(result$stopped_by_stall) && length(point) == npar &&
      all(is.finite(point))) {
    if (verbose > 0) {
      message("Stopped on a boundary; pulling raw parameter(s) ",
        paste(.ctJuliaSaturatedNames(list(p = result$stall_parameters),
          model_spec, npar, "p"), collapse = ", "), " back gains ",
        signif(as.numeric(result$stall_gain)[1L], 3), ", refitting from there")
    }
    return(.ctBackendEscapeCoordinates(point, result$stall_parameters, npar))
  }
  # A stage that ended *without* stalling and without converging, whose own
  # post-fit probe found a better point. That probe runs at the end of every
  # fit and has already paid for the point, so resuming from it costs nothing
  # extra -- and `overshot` is one of the three things that make `converged`
  # false, so this only ever fires on a fit that has already failed.
  #
  # The in-flight check cannot cover this case and is not meant to. It asks
  # whether the last `stallwindow` iterations got anywhere, so a fit that
  # climbs steadily and then stops dead -- a line search that finds nothing,
  # which is how most of these end -- never presents a stalled window at all.
  # Measured on a laplace fit started at drift raw 12, inside its own flat
  # transform: 188 iterations, not converged, 169 nats short, and the progress
  # test never fired once.
  point <- suppressWarnings(as.numeric(result$overshoot_point))
  if (!runoffonly && isTRUE(result$overshot) && length(point) == npar &&
      all(is.finite(point))) {
    if (verbose > 0) {
      message("Stopped somewhere that is not a maximum; pulling raw ",
        "parameter(s) ", paste(.ctJuliaSaturatedNames(
          list(p = result$overshoot_parameters), model_spec, npar, "p"),
          collapse = ", "), " back gains ",
        signif(as.numeric(result$overshoot_gain)[1L], 3),
        ", refitting from there")
    }
    return(.ctBackendEscapeCoordinates(point,
      result$overshoot_parameters, npar))
  }
  # A model parameter run off where the likelihood is flat in it
  # (`.ctBackendRunOff()`): held at the other side of its range, as far out as
  # the data start goes, with every other coordinate started again from
  # `restart`, the fit's start before its warm-up, by the stage that resumes
  # (`.ctOptimResume()`), which then frees it. Moved and let go
  # at once, it slides back to the basin it came from; held with the rest left
  # where that basin put them, the rest may make no sense beside it (held slow
  # beside the intercept that went with a fast drift, the dis model's trend rose
  # without bound and no person's inner mode converged). Only a point the
  # optimiser can start from (`.ctStartUsable()`). One at a time, each once
  # a fit (`tried`); a point that cannot be used comes back marked so, for the
  # caller to count as tried.
  #
  # Asked for (`optimcontrol$flatretry = TRUE`, or `ctFitFlatRetry(fit)` after
  # a fit), not run by default (Charles, 2026-11-27): from 2026-11-21 it fired
  # 77 times in 975 bench fits and was never kept, every time a variance or a
  # random effect's sd at zero whose refit ended hundreds of nats down. Its one
  # gain was the dis model above. A fit it would apply to says so instead
  # (`.ctBackendFlatRetryNote()`). On a variational fit it was half the fit's
  # time: its refit runs far from the estimate, where each unit's
  # approximation has far to go (review/VARIATIONAL-anomauth-cost-2026-11-27.md).
  if (isTRUE(optimcontrol$flatretry)) {
    lead <- .ctBackendRunOff(result, model_spec, npar, tried)
    if (length(lead)) {
      was <- as.numeric(result$minimizer)[lead]
      from <- if (length(restart) == npar) as.numeric(restart) else
        as.numeric(result$minimizer)
      from[lead] <- -sign(was) * .ctDataStartRawBound
      point <- .ctBackendEscapeCoordinates(from, lead, npar)
      attr(point, "kind") <- "runoff"
      if (!isTRUE(.ctStartUsable(model_spec, from, gradient, cores))) {
        attr(point, "unusable") <- TRUE
        return(point)
      }
      if (verbose > 0) {
        message("Raw parameter ", .ctJuliaSaturatedNames(list(p = lead),
          model_spec, npar, "p"), " ran off to ", signif(was, 3), ", where the ",
          "likelihood is flat in it; refitting from the start with it held at ",
          from[lead], ", then freed")
      }
      return(point)
    }
  }
  NULL
}

# The model parameter a stage left run off where the likelihood is flat in it,
# by raw index, or nothing.
#
# A local optimiser settles in the basin its start leads to. Where that basin
# takes a parameter out to a flat end of its range -- an auto-effect so fast
# that its process is white noise at the observation interval, or so slow that
# it is a random walk -- the gradient no longer brings it back, its value says
# nothing, and the basin on the other side is never compared. On
# follhim/dis_ctsem (2026-11-21) a trend's auto-effect ran off to -64 per hour,
# the trend collapsing into each person's level, 24 log likelihood units below
# the linear trend the model reaches with that auto-effect slow; the profile
# between the two dips by 1.6, which no local step crosses.
#
# Run off: past the data start's raw bound (`.ctDataStartRawBound`), with at
# least half its variation in the directions the stage's finish walked and
# found flat -- the share the reduction reads (`.ctReduceFlat()`), here on the
# finish's own Hessian -- or with its transform saturated. And with another
# side to be held at: a transform with a finite end somewhere
# (`.ctBackendRawEnds()`), an auto-effect, a variance, a random effect's sd or
# own variance; an intercept or a loading that ran off has none. A variance at
# zero is a simpler model the reduction offers, and can also be where a fit
# stopped short of a basin in which the variance is positive and the rest of
# the model arranged around it, which only this finds. Of several, the
# largest share; none in `tried`.
#' @keywords internal
.ctBackendRunOff <- function(result, model_spec, npar, tried = integer()) {
  x <- suppressWarnings(as.numeric(result$minimizer))
  if (length(x) < npar) return(integer())
  x <- x[seq_len(npar)]
  far <- which(is.finite(x) & abs(x) > .ctDataStartRawBound)
  far <- setdiff(far, tried)
  if (!length(far)) return(integer())
  names <- tryCatch(as.character(.ctBackendRawParameterNames(
    list(model_spec = model_spec), npar)), error = function(e) NULL)
  if (length(names) != npar) return(integer())
  share <- numeric(npar)
  walk <- .ctBackendFlatWalkFields(result, npar)
  if (!is.null(walk) && !is.null(walk$eigenvectors)) {
    flat <- as.logical(walk$flat)
    if (length(flat) == ncol(walk$eigenvectors) && any(flat %in% TRUE))
      share <- rowSums(walk$eigenvectors[, flat %in% TRUE, drop = FALSE]^2)
  }
  saturated <- suppressWarnings(as.integer(result$saturated_parameters))
  far <- far[share[far] >= 0.5 | far %in% saturated]
  far <- far[vapply(far, function(k) any(.ctBackendRawEnds(model_spec, k,
    names[k])), logical(1))]
  if (!length(far)) return(integer())
  far[which.max(share[far])]
}

# Every coordinate a fit's last stage left run off where the likelihood is flat
# in it, by raw index, in the order the run-off escape would take them
# (`.ctBackendRunOff()` with each found one as tried). A fit that did not run
# the escape keeps them (`fit$optim$flatretry_parameters`) and names them in a
# message pointing to `ctFitFlatRetry()`, which runs it.
#' @keywords internal
.ctBackendFlatRetryCandidates <- function(result, model_spec, npar) {
  found <- integer()
  repeat {
    k <- .ctBackendRunOff(result, model_spec, npar, tried = found)
    if (!length(k)) break
    found <- c(found, k)
  }
  found
}

# What a fit says where the run-off escape could apply and did not run.
#' @keywords internal
.ctBackendFlatRetryMessage <- function(names) {
  one <- length(names) == 1L
  paste0(if (one) names else paste(paste(names[-length(names)], collapse = ", "),
    "and", names[length(names)]), " ran off to where the data say little about ",
    if (one) "it" else "them", ". ctFitFlatRetry(fit) fits the model again from ",
    "the other end of ", if (one) "its range" else "each one's range",
    " and keeps the better fit.")
}

# Whether raw coordinate `k`'s transform has a finite end below and above:
# its value at raw -40 and -30 (+30 and +40) the same to 1e-6, as
# `.ctReduceValues()` reads a fitted parameter's range. From the
# specification's parameter table, through the transform text the data start
# inverts (`.ctDataStartInvert()`); FALSE, FALSE where there is none to read.
# A random effect's sd or own variance (`name`) is no cell of the table: the
# engine takes it as `log1p_exp(2 * raw - 1) * sdscale` (laplace.jl), zero
# below.
#' @keywords internal
.ctBackendRawEnds <- function(model_spec, k, name = NA_character_) {
  if (isTRUE(grepl("^(popsd|popunique)_", name))) return(c(TRUE, FALSE))
  pt <- model_spec$parameter_table
  none <- c(FALSE, FALSE)
  if (is.null(pt) || is.null(pt$parnumber) || is.null(pt$transform)) return(none)
  text <- pt$transform[!is.na(pt$parnumber) & pt$parnumber == k]
  text <- text[!is.na(text) & nzchar(text)]
  if (!length(text)) return(none)
  expr <- try(parse(text = gsub("param\\s*\\[\\s*\\d+\\s*\\]", "param",
    as.character(text[1L]))), silent = TRUE)
  if (inherits(expr, "try-error")) return(none)
  env <- new.env(parent = asNamespace("ctsem"))
  at <- function(p) {
    env$param <- p
    v <- try(eval(expr[[1L]], envir = env), silent = TRUE)
    if (inherits(v, "try-error") || length(v) != 1L) NA_real_ else as.numeric(v)
  }
  v <- vapply(c(-40, -30, 30, 40), at, numeric(1))
  still <- function(a, b) is.finite(a) && is.finite(b) &&
    abs(a - b) <= 1e-6 * max(1, abs(a))
  c(still(v[1], v[2]), still(v[3], v[4]))
}

# Which coordinates the escape moved, carried on the point it returns.
#
# An attribute rather than a second return value because every caller of
# `.ctBackendStallEscape()` wants the point and only one wants this, and
# because `NULL` for "no point" is the contract that decides whether to escape
# at all. `0` is the engine's "none" sentinel -- a zero-length vector deadlocks
# the R bridge -- so it is dropped here rather than reaching the pin as a
# coordinate index.
#' @keywords internal
.ctBackendEscapeCoordinates <- function(point, coordinates, npar) {
  index <- suppressWarnings(as.integer(coordinates))
  index <- index[!is.na(index) & index >= 1L & index <= npar]
  attr(point, "coordinates") <- unique(index)
  point
}

# The certification for one fit, at its own estimate, against a Hessian R holds.
#
# Used by the uncertainty stage when it could not reuse the certification the
# fit was made with -- a Hessian from somewhere else, or a fit certified with
# none (`estonly`). The probe is what makes the flat directions safe to exclude
# from the gap: their gradient is stepped along and the objective measured,
# rather than a norm being compared to a threshold that would carry the units
# this whole approach exists to remove.
#
# `engine` is the objective the Hessian is of, as a density's `'engine'`
# attribute gives it, where that is not the fit's own: the refined fit's
# placed objective (`.ctLaplacePlacedRefine()`, `.ctBackendUncertainty()`).
# Its gradient at the estimate is `gradient` where the caller holds it, else
# evaluated there, and the probes walk that objective. The fit's optimiser
# record is the other objective's, so it says nothing of an overshoot.
#' @keywords internal
.ctBackendCertification <- function(fit, hessian, tolerance = 0.01,
  engine = NULL, gradient = NULL) {
  est <- as.numeric(fit$estimate$raw)
  own <- is.null(engine)
  if (own) engine <- function() list(module = .ctJuliaModule(.ctBackendSpec(fit)$project),
    objective = .ctJuliaObjective(fit))
  if (is.null(gradient)) gradient <- if (own) fit$optim$gradient else
    .ctBackendEngineBatches(engine)$gradbatch(matrix(est, nrow = 1L))$gradient
  gradient <- as.numeric(gradient)
  gap <- .ctBackendOptimGap(hessian, gradient)
  # Probed only where a direction is left out: with none the residual is the
  # projection's roundoff, as the engine's finish reads it
  # (`_ctsem_flat_residual`'s caller).
  probe <- NULL
  if (isTRUE(gap$ok) && isTRUE(gap$nflat > 0L || gap$nnegative > 0L) &&
      isTRUE(gap$residual_norm > 0)) {
    probe <- .ctBackendFlatProbe(engine, est, gap$residual)
  }
  parnames <- try(.ctBackendRawParameterNames(fit, length(gradient)),
    silent = TRUE)
  if (inherits(parnames, "try-error")) parnames <- NULL
  saddle <- NULL
  if (isTRUE(gap$nnegative > 0L)) {
    saddle <- .ctBackendSaddleProbe(engine()$module, engine()$objective, est,
      hessian, ascent = gradient)
  }
  .ctBackendCertificationRecord(gap, probe, tolerance = tolerance,
    saturated = isTRUE(fit$optim$saturated),
    overshot = own && isTRUE(fit$optim$overshot), parnames = parnames,
    saddle = saddle)
}

# The certification list a fit carries, from the gap and the probe.
#
# One assembly for both places a certification is made -- the correction loop,
# and the uncertainty stage when it cannot reuse that one -- so a field added
# here reaches whichever made the certification a reader ends up with. There
# were two assemblies until 2026-09-25, and a field added to one never reached
# a reader of the other: the first attempt at `$verdict` got a NULL that way.
#' @keywords internal
.ctBackendCertificationRecord <- function(gap, probe, tolerance = 0.01,
  saturated = FALSE, overshot = FALSE, parnames = NULL, saddle = NULL) {
  verdict <- .ctBackendCertify(gap, probe, tolerance = tolerance,
    saturated = saturated, overshot = overshot, parnames = parnames,
    saddle = saddle)
  out <- list(status = verdict$status, certified = verdict$certified,
    reason = verdict$reason, tolerance = tolerance,
    # The same `$verdict` shape `ctParticleLik()` reports; see R/ctFitGap.R.
    verdict = .ctBackendCertifyGap(gap, tolerance),
    gap = gap$gap, lambda = gap$lambda)
  c(out, .ctBackendProbeRecord(probe, parnames),
    list(ntrusted = gap$ntrusted, nflat = gap$nflat, nnegative = gap$nnegative,
      lambda_min = gap$lambda_min, negative_vector = gap$negative_vector,
      # What the saddle ladder measured along the negative directions: how many
      # it walked and the most it found. 0 and NA when it did not run.
      saddle_walked = if (is.list(saddle)) saddle$walked else 0L,
      saddle_gain = if (is.list(saddle)) saddle$gain else NA_real_,
      # The displacement the gap predicts, kept so a caller can try it without
      # decomposing the Hessian again.
      step = gap$step))
}

# What the flat-direction probe measured, as certification fields.
#
# One assembly for both places a certification is built, so a field added here
# reaches whichever of them wrote the certification a reader ends up with --
# the note on `.ctBackendCertification()` above is about exactly that failure.
# `residual_parameters` are the coordinates the probed direction runs through,
# by `.ctBackendLoadedCoordinates()`'s rule, and `residual_direction` is the
# unit vector itself, so a caller can profile along it.
#' @keywords internal
.ctBackendProbeRecord <- function(probe, parnames = NULL) {
  if (is.null(probe)) {
    return(list(residual_gain = 0, residual_length = 0, residual_longest = 0,
      residual_direction = NULL, residual_parameters = character()))
  }
  direction <- probe$direction
  involved <- if (!is.null(parnames) && length(direction) == length(parnames))
    parnames[.ctBackendLoadedCoordinates(direction, most = 4L)] else character()
  list(residual_gain = probe$gain, residual_length = probe$length,
    residual_longest = .ctJuliaOr(probe$longest, 0),
    residual_direction = direction, residual_parameters = involved)
}

# The verdict on the fit, once the curvature has been measured.
#
# `converged` used to be the engine's own: a gradient against a bar, computed
# before anything knew the curvature. The certification is the same question
# answered properly -- how much objective is still available, in objective
# units, invariantly to reparameterisation -- and it was being computed, stored
# and reported while `converged` went on saying what the gradient bar thought.
# A fit could be certified and report `converged = FALSE`, which is the one
# reading a user takes at face value.
#
# So the better measurement wins, in both directions. A certified fit is
# converged. A fit whose curvature says the optimum is above it is not, however
# small its gradient -- which is the case a gradient bar cannot see at all,
# since a flat direction reports no gradient and no curvature.
#
# Applied wherever a certification is attached: after the correction loop in
# `.ctJuliaOptimise()`, and after `ctOptimUncertainty()` computes one for a fit
# that had none. Where nothing certified -- `estonly`, `certify = FALSE` -- the
# engine's verdict is all there is, and `convergence_pending` says so.
#' @keywords internal
.ctBackendCertifiedVerdict <- function(fit) {
  certification <- fit$uncertainty$certification
  if (is.null(certification) || !length(certification$status)) return(fit)
  # `converged` answers "is this a maximum", which is what a reader takes it
  # for. `certified` is the stronger claim that also bounds how far the optimum
  # can be, and a saturated coordinate defeats that bound without saying
  # anything against the maximum -- so the two statuses that are findings
  # rather than failures map to TRUE.
  fit$optim$converged <- .ctBackendCertificationStatus(certification) %in%
    c("certified", "saturated")
  # Superseded rather than answered: the optimizer's complaint was held for
  # this measurement, and the measurement has now been made. Leaving it would
  # make `.ctBackendCertifyWarn()` warn about a gradient on a fit whose
  # curvature already said better.
  fit$optim$convergence_pending <- NULL
  fit
}

# The certification status, with the spelling a stored fit may carry read as
# the current one.
#
# `unidentified` became `saturated` on 2026-09-25, because a saturated
# transform is all it ever meant (see the header of this file). A fit stored
# before then still says `unidentified`, so every reader of the status goes
# through here rather than comparing against a literal, and the two spellings
# cannot be read two ways.
#' @keywords internal
.ctBackendCertificationStatus <- function(certification) {
  status <- if (is.list(certification)) certification$status else NULL
  if (!length(status)) return(character())
  status <- as.character(status)[1L]
  if (identical(status, "unidentified")) "saturated" else status
}

# summary()'s line on convergence: yes, or why not. `NULL` for a fit that was
# not certified. The numbers stay in `fit$uncertainty$certification`.
.ctBackendConvergedText <- function(certification) {
  status <- .ctBackendCertificationStatus(certification)
  if (!length(status)) return(NULL)
  if (identical(status, "certified")) return("yes")
  if (identical(status, "saturated")) return(paste("yes, but the data do not",
    "determine every parameter. See fit$identifiability."))
  paste0(if (identical(status, "unknown")) "not known" else "no", ", ",
    certification$reason, ". See fit$uncertainty$certification.")
}

# The one convergence statement a fit makes.
#
# Five cases, and they are genuinely different things to tell a user:
#
#   saturated        the coordinate the data does not determine, once,
#                    pointing at the identifiability report rather than
#                    repeating it here.
#   certified        nothing. The optimizer's own stopping rule was superseded
#                    by a criterion it does not know about, and repeating its
#                    complaint would send someone chasing a fit that is right.
#   notstationary    what the flat-direction probe measured -- the parameters,
#                    the gain, how far along it and how far the probe looked --
#                    and what would settle it. The verdict is right and stays:
#                    a small gain that turns within the probe did not mean a
#                    maximum on AnomAuth S2. What it cannot do is tell a
#                    5.5e-05 bump from a ridge, so it says what it saw.
#   not certified    what the curvature says, in objective units, because that
#                    is actionable where a gradient is not.
#   no certification the gradient, and the fact that nothing checked further.
#' @keywords internal
.ctBackendCertifyWarn <- function(fit) {
  verdict <- .ctBackendCertifyVerdict(fit)
  if (!is.null(verdict)) warning(verdict$text, call. = FALSE)
  invisible(NULL)
}

# The verdict `.ctBackendCertifyWarn()` gives, as text: NULL when there is
# nothing to say, else `text` and whether it says the fit failed to reach a
# maximum (`failed`) -- every case but a saturated maximum, which is a
# finding about the model rather than the optimiser.
#' @keywords internal
.ctBackendCertifyVerdict <- function(fit) {
  verdict <- function(text, failed = TRUE) list(text = text, failed = failed)
  certification <- fit$uncertainty$certification
  pending <- isTRUE(fit$optim$convergence_pending)
  if (is.null(certification) || !length(certification$status)) {
    if (!pending) return(NULL)
    return(verdict(paste0("The optimizer stopped without meeting its ",
      "convergence criterion: ",
      "largest gradient ", signif(as.numeric(fit$optim$gradient_norm), 3),
      ". No curvature was computed, so how far this is from the optimum is ",
      "unknown -- fit without optimcontrol$estonly, or call ",
      "ctFitUncertainty(), to have it certified.")))
  }
  if (isTRUE(certification$certified)) return(NULL)
  status <- .ctBackendCertificationStatus(certification)
  # A maximum with a coordinate the data does not determine is a finding, and
  # the finding is `fit$identifiability`'s to report. Warning "not converged"
  # here is what sent 45 of 64 good fits back to be re-run.
  if (identical(status, "saturated")) return(verdict(paste0(
    "This fit is a maximum, but ", certification$reason, "."), failed = FALSE))
  if (identical(status, "notstationary")) {
    involved <- as.character(certification$residual_parameters)
    return(verdict(paste0("Not converged: ", certification$reason,
      ". More iterations, other starts, or ctFitProfile() ",
      if (length(involved)) paste0("on ", involved[1L]) else "along it",
      " would say whether it keeps rising.")))
  }
  if (identical(status, "notmaximum") &&
      length(certification$negative_vector)) {
    return(verdict(.ctBackendNotMaximumMessage(fit, certification)))
  }
  verdict(paste0("This fit is not certified as converged: ",
    certification$reason, ". See fit$uncertainty$certification."))
}

# What a not-a-maximum verdict tells a user: which parameters the likelihood
# still rises along, and what they are doing there -- read off the ascent
# direction (the most negative curvature, signed by the gradient) and the
# current raw values, rather than a stock remedy. The parameters are those
# carrying at least a third of the direction's largest component, at most four.
# Two readings are specific enough to say out loud, because each points at the
# model rather than the optimiser: a random-effect sd whose raw value is
# falling (the data may not support that random effect), and a random-effect
# correlation moving away from zero (heading for +-1, where two effects act as
# one -- the one case a lower poprank describes).
#' @keywords internal
.ctBackendNotMaximumMessage <- function(fit, certification) {
  v <- as.numeric(certification$negative_vector)
  npar <- length(v)
  names <- .ctBackendRawParameterNames(fit, npar)
  gradient <- as.numeric(fit$optim$gradient)
  raw <- as.numeric(fit$estimate$raw)
  if (length(gradient) >= npar && sum(gradient[seq_len(npar)] * v) < 0) v <- -v
  keep <- .ctBackendLoadedCoordinates(v, most = 4L)
  involved <- names[keep]
  readings <- character()
  for (k in seq_along(keep)) {
    i <- keep[k]; name <- involved[k]
    if (startsWith(name, "popsd_") && v[i] < 0) {
      readings <- c(readings, paste0("the sd of ", sub("^popsd_", "", name),
        " is shrinking towards zero, so the data may not support that random ",
        "effect"))
    } else if (startsWith(name, "rawcor_") && length(raw) >= i &&
        is.finite(raw[i]) && sign(v[i]) == sign(raw[i]) && raw[i] != 0) {
      pair <- strsplit(sub("^rawcor_", "", name), "__", fixed = TRUE)[[1L]]
      readings <- c(readings, paste0("the correlation between ",
        paste(pair, collapse = " and "), " is heading towards ",
        if (raw[i] > 0) "+1" else "-1", ", where the two random effects act as ",
        "one (a lower poprank)"))
    }
  }
  restarts <- fit$optim$restarts
  tried <- if (is.data.frame(restarts) && nrow(restarts))
    paste0(" ", nrow(restarts), " random restart",
      if (nrow(restarts) > 1L) "s" else "", " found nothing better.") else ""
  paste0("This fit is not a maximum: the likelihood still rises along ",
    paste(involved, collapse = ", "), ".",
    if (length(readings)) paste0(" ", toupper(substr(readings[1L], 1L, 1L)),
      substring(paste(readings, collapse = "; "), 2L), ".") else
      " Those parameters may not be separately determined by the data.",
    tried, " See fit$uncertainty$certification.")
}

# Which engine function gives the curvature of this spec's objective.
#
# `ctsem_hessian_forward` exists for one case, a sampled TI predictor value on
# the augmented route, and has a method for the plain objective only. A Laplace
# spec builds a `CTSEMLaplaceObjective`, whose only Hessian is `ctsem_hessian`
# -- and on that route `gradient` does not choose how anything is
# differentiated, since the Laplace gradient is a forward sweep over the
# reverse pass either way (see `.ctJuliaOptimise()`). So `gradient = 'forward'`
# on a Laplace fit sent the certification to a method that does not exist:
# the call raised a MethodError inside a `try`, the Hessian came back NULL,
# and the correction loop stopped without a word -- on its first round
# whenever the optimiser's finish had handed back no Hessian, so with no
# verdict to continue on. Measured on `test-julia-laplace.R`'s 30-subject
# fixture with `maxiter = 3`: no Hessian at all, where `'adjoint'` computed
# one. (What the loop then does is the verdict's: in one session `'adjoint'`
# continued to the optimum 60 nats higher, in a fresh one it stopped on
# `notstationary` -- inferred, not verified, to be the inner modes the
# Laplace Hessian warm-starts from.) The Laplace route
# therefore takes `ctsem_hessian` whatever `gradient` says, and so does the
# sampler's metric on the same spec (`.ctBackendHessian()`).
#' @keywords internal
.ctBackendHessianFunction <- function(spec, gradient = "adjoint") {
  if (!is.null(spec$laplace)) return("ctsem_hessian")
  if (identical(gradient, "forward")) "ctsem_hessian_forward" else "ctsem_hessian"
}

# How the engine forms a fit's Hessian, in the engine's words
# (`ctsem_hessian_source`), where it is not the marginal objective's forward
# mode over the reverse-mode gradient: a Laplace objective's is central
# differences of its exact gradient. NULL for the marginal objective, which
# is not asked, and where the engine's environment predates the function.
.ctBackendHessianSource <- function(fit) {
  spec <- .ctBackendSpec(fit)
  if (is.null(spec$laplace)) return(NULL)
  module <- .ctJuliaModule(spec$project)
  if (!isTRUE(tryCatch(is.function(module$ctsem_hessian_source),
      error = function(e) FALSE))) return(NULL)
  out <- tryCatch(.ctBackendJuliaValue(module$ctsem_hessian_source(.ctJuliaObjective(fit))),
    error = function(e) NULL)
  if (is.character(out) && length(out) == 1L && nzchar(out)) out else NULL
}

# The curvature's `columns` at one point (`ctsem_hessian_columns`), for
# coordinates added to a Hessian already in hand: `length(est)` rows. An error
# is the engine's and propagates; columns whose inner solves failed come back
# non-finite, for the caller to judge.
.ctBackendHessianColumns <- function(spec, est, columns) {
  spec <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- .ctJuliaModule(spec$project)
  out <- .ctBackendJuliaValue(module$ctsem_hessian_columns(
    .ctJuliaObjective(spec), .ctJuliaVector(as.numeric(est)),
    .ctJuliaVector(as.integer(columns))))
  matrix(as.numeric(out), nrow = length(est), ncol = length(columns))
}

# The curvature at one point, from the spec rather than from a fit.
#
# `.ctBackendHessian()` is the same call with a fit around it; this is for a
# caller holding a spec and no fit. The certification no longer is one: its
# Hessian comes from the engine's finish, or from `ctsem_endgame` where no
# finish ran (`.ctBackendEndgameAt()`).
#' @keywords internal
.ctBackendHessianAt <- function(spec, est, gradient = "adjoint") {
  # Classed here because the spec reaches this point unclassed: `ctFit()`
  # carries `model_spec` as a plain list and `.ctJuliaOptimise()` does the same
  # thing for the same reason.
  spec <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- .ctJuliaModule(spec$project)
  name <- .ctBackendHessianFunction(spec, gradient)
  available <- isTRUE(tryCatch(is.function(module[[name]]),
    error = function(e) FALSE))
  if (!available) return(NULL)
  est <- as.numeric(est)
  out <- try(.ctBackendJuliaValue(module[[name]](.ctJuliaObjective(spec),
    .ctJuliaVector(est))), silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  matrix(as.numeric(out), nrow = length(est), ncol = length(est))
}

# How far one point is from another, in the standard errors a Hessian implies.
#
# The largest `|to[i] - from[i]| / se[i]`, with `se` the square root of the
# diagonal of the inverse information over its trusted directions -- the
# covariance a fit reports. A coordinate the trusted curvature says nothing
# about has a standard error of zero there, so moving it at all is infinitely
# far, which is the safe side for the one question this answers: whether a
# Hessian evaluated at `from` still counts as the curvature at `to`. The engine
# asks the same question with the same arithmetic (`_ctsem_hessian_distance`)
# when its finish decides whether to keep the Hessian it took at the hand-over.
#' @keywords internal
.ctBackendHessianDistance <- function(hessian, from, to,
  rtol = .ctFlatDirectionRtol()) {
  d <- as.numeric(to) - as.numeric(from)
  if (!length(d) || all(d == 0)) return(0)
  split <- .ctBackendInformationSplit(hessian, rtol = rtol)
  if (is.null(split) || length(split$values) != length(d)) return(Inf)
  if (!any(split$trusted)) return(Inf)
  # The move's part in the trusted directions against the standard errors a
  # fit reports; its part in the others, which have none, in raw units, more
  # where the curvature there is steeper (the engine's
  # `_ctsem_hessian_distance`, which says why).
  along <- as.numeric(crossprod(split$vectors, d))
  vectors <- split$vectors[, split$trusted, drop = FALSE]
  values <- split$values[split$trusted]
  moved <- as.numeric(vectors %*% along[split$trusted])
  variance <- rowSums(sweep(vectors^2, 2L, values, "/"))
  ratio <- ifelse(moved == 0, 0, ifelse(variance > 0, abs(moved) / sqrt(variance), Inf))
  other <- along[!split$trusted]
  max(max(ratio), sqrt(sum(other^2 * pmax(abs(split$values[!split$trusted]), 1))))
}

# How far, in standard errors, the estimate may be from where a Hessian was
# formed for that Hessian still to give the standard errors
# (`optimcontrol$hessianreuse`, default 0.3). A Wald standard error treats
# the curvature as constant over about a standard error either side of the
# estimate, and carries an error of however much it is not: over one standard
# error the curvature changed by 20 to 50 per cent on the bench's well
# identified models and by 150 to 300 per cent on weakly identified Laplace ones
# (review/bench/2026-10-17-reuse-probe.csv). A Hessian formed `d` standard
# errors away differs from the one at the estimate by about `d` of that change,
# so this adds that share to the error the standard error already carries,
# whatever the model, where forming a fresh one costs a gradient a parameter
# (two on the Laplace route). Measured on fifteen bench models in
# review/bench/2026-11-17-se-vs-distance.md. The optimiser aims to be within
# a tenth of it before a Hessian is formed (`_CTSEM_REACH_MARGIN`).
# The engine's finish keeps the Hessian it took at the hand-over when its steps
# moved the estimate less than this and the curvature at the estimate along
# that Hessian's softest direction is within a factor 1 + this of its own
# (`_ctsem_kept_curvature`). Everything in R that reuses a stored Hessian asks
# the distance (`.ctBackendStoredHessian()`), so one number serves both sides
# and the engine is passed this one.
#' @keywords internal
.ctBackendHessianReuse <- function(optimcontrol = list(), default = 0.3) {
  value <- if (is.null(optimcontrol)) NULL else optimcontrol$hessianreuse
  if (is.null(value)) return(default)
  value <- suppressWarnings(as.numeric(value)[1L])
  if (!is.finite(value) || value < 0) {
    stop("optimcontrol$hessianreuse must be a non-negative number of standard ",
      "errors.", call. = FALSE)
  }
  value
}

# The controls a fit was made with, from wherever it keeps them. `ctFit()`
# stores them under `$args$resolved` and `$args$input`; the backend's own
# `$args` -- what a fit carries while it is being built, and what a stored fit
# from before that split has -- keeps them at the top. Reading only the top
# found nothing once `ctFit()` had returned, so `ctOptimUncertainty(fit)`
# re-certified every fit at the default, whatever `gaptol` it was fitted with.
#' @keywords internal
.ctBackendFitOptimcontrol <- function(fit) {
  args <- fit$args
  optimcontrol <- args$resolved$optimcontrol
  if (is.null(optimcontrol)) optimcontrol <- args$input$optimcontrol
  if (is.null(optimcontrol)) optimcontrol <- args$optimcontrol
  optimcontrol
}

# The fit's stored Hessian when it describes the curvature at `est`, else NULL.
#
# It does when it was evaluated at `est` exactly, or within the fit's
# `.ctBackendHessianReuse()` standard errors of it by its own inverse: the
# engine's finish keeps a Hessian taken at the hand-over as the final one when
# its steps moved the estimate less than that, and says where it was taken in
# `$uncertainty$evaluated_at`. Reading `evaluated_at` rather than assuming
# `$estimate$raw` is what stops a sampled fit's Hessian, taken at the Laplace
# estimate, being reused at its posterior mean -- a different point, and
# usually farther away than that.
#
# Not a Hessian curved downward by more than a flat direction is, at another
# point (`.ctBackendSaddleCurvature()`): the engine's finish does not keep one
# (`_ctsem_hessian_kept`), since its standard errors leave out a direction the
# other point can have curvature along.
#
# The engine's finish also checks, before keeping a Hessian taken elsewhere,
# that the curvature at its final point along the Hessian's softest direction
# is the Hessian's own (`_ctsem_kept_curvature`), which needs the objective.
# At a fit's own estimate that check has been made; at another point, such as
# a sampled fit's posterior median, this asks the distance and the saddle only.
#' @keywords internal
.ctBackendStoredHessian <- function(fit, est) {
  stored <- fit$uncertainty$hessian
  at <- fit$uncertainty$evaluated_at
  est <- as.numeric(est)
  if (is.null(stored) || !is.matrix(stored) || is.null(at) ||
      nrow(stored) != length(est) || ncol(stored) != length(est) ||
      length(at) != length(est)) {
    return(NULL)
  }
  if (isTRUE(all.equal(as.numeric(at), est, tolerance = 0))) return(stored)
  moved <- .ctBackendHessianDistance(stored, at, est)
  reuse <- .ctBackendHessianReuse(.ctBackendFitOptimcontrol(fit))
  if (isTRUE(moved <= reuse * (1 + 1e-8)) && !.ctBackendSaddleCurvature(stored))
    stored else NULL
}

# Whether a Hessian curves downward along some direction by more than
# `rtol` of its largest curvature: past the curvature a flat direction has
# (the flat screen's candidates, `.ctOptimFlatDirectionScreen()`, and the
# engine's `_CTSEM_FLAT_CANDIDATE_RTOL`; change them together), so the matrix
# is a saddle's. Such a matrix describes its own point only.
#' @keywords internal
.ctBackendSaddleCurvature <- function(hessian, rtol = 1e-7) {
  split <- .ctBackendInformationSplit(hessian, negative = rtol)
  !is.null(split) && any(split$negative)
}

# The curvature's numbers from an optimiser result: the Hessian the engine's
# finish ended on (`_ctsem_newton_finish`), where it was evaluated, how far the
# estimate is from there in the standard errors it implies, and what the probe
# along the untrusted directions found. NULL when the result carries no usable
# Hessian -- a stage that ended on its iteration cap or a stall, where no finish
# ran, or a finish that could not form one.
#' @keywords internal
.ctBackendEndgameOf <- function(result, npar) {
  hessian <- result$hessian
  if (!is.matrix(hessian) || nrow(hessian) != npar || ncol(hessian) != npar ||
      !all(is.finite(hessian))) {
    return(NULL)
  }
  at <- suppressWarnings(as.numeric(result$hessian_evaluated_at))
  if (length(at) != npar || !all(is.finite(at))) {
    at <- as.numeric(result$minimizer)[seq_len(npar)]
  }
  distance <- suppressWarnings(as.numeric(result$hessian_distance)[1L])
  list(hessian = hessian, evaluated_at = at,
    distance = if (length(distance) && is.finite(distance)) distance else 0,
    probe = .ctBackendProbeFields(result, npar),
    saddle = .ctBackendSaddleFields(result), hessians = 0L,
    flatwalk = .ctBackendFlatWalkFields(result, npar))
}

# The same numbers at a point the optimiser left without a finish: the engine's
# `ctsem_endgame`, which forms the exact Hessian there and runs the probe, and
# takes no step. Through the chunk wrapper like every engine run, so an
# instrument that counts engine runs counts this, and at the fit's `cores`:
# the certification runs after the stage's own region has put the ceiling
# back, and under the session's default (`mc.cores`, 2) this Hessian took the
# affect pilot's tied fit 47 hours on a box where the same one inside the run
# took 8 at its 14 threads. `NA` leaves the ceiling as it is, for a caller
# that has set its own.
#' @keywords internal
.ctBackendEndgameAt <- function(spec, est, gradient = "adjoint", verbose = 0,
    cores = NA_integer_) {
  spec <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- .ctJuliaModule(spec$project)
  available <- isTRUE(tryCatch(is.function(module$ctsem_endgame),
    error = function(e) FALSE))
  if (!available) return(NULL)
  est <- as.numeric(est)
  npar <- length(est)
  # A certification that forms its own Hessian is exactly the case a finish
  # never ran for -- the optimiser stopped on its iteration cap or a stall --
  # and on the Laplace route that Hessian is up to `2 * npar` gradients, the same
  # slow loop as the finish's own (see `ctsem_laplace_hessian`). Reported
  # through the same line and sink as everything else, at the same default
  # verbosity, so it does not go quiet exactly where the finish's fix does not
  # reach: this path bypasses the finish entirely.
  reporting <- .ctBackendReporting(verbose)
  out <- try(.ctBackendWithMaxChunks(cores, .ctJuliaGet(
    module$ctsem_endgame(.ctJuliaObjective(spec), .ctJuliaNumericVector(est),
      gradient_method = gradient, flat_rtol = .ctFlatDirectionRtol(),
      progress = reporting, progress_overwrite = .ctProgressOverwrite(verbose),
      progress_sink = .ctBackendProgressSink(verbose), progress_label = "certify"))),
    silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  hessian <- out$hessian
  if (!is.matrix(hessian) || nrow(hessian) != npar || ncol(hessian) != npar) {
    return(NULL)
  }
  # Columns the engine could not difference (its warning says which units
  # and why) are differenced here, the exact entries kept
  # (`.ctBackendHessianComplete()`). Discarded, the same matrix was formed
  # again at the same point by the uncertainty stage, to the same end: an hour
  # each on the GESIS random-diffusion fit, before R differenced every
  # parameter. Where it cannot be completed the point is said to have no
  # exact Hessian (`incomplete`), and the uncertainty stage does not ask again.
  if (!all(is.finite(hessian))) {
    labels <- tryCatch(.ctBackendRawParameterNames(list(model_spec = spec), npar),
      error = function(e) NULL)
    hessian <- .ctBackendHessianComplete(spec, est, hessian, labels = labels)
    if (is.null(hessian)) return(list(incomplete = est))
  }
  list(hessian = hessian, evaluated_at = est, distance = 0,
    probe = .ctBackendProbeFields(out, npar),
    saddle = .ctBackendSaddleFields(out),
    hessians = as.integer(.ctJuliaOr(out$newton_hessians, 1L)),
    flatwalk = .ctBackendFlatWalkFields(out, npar))
}

# Certify the optimiser's result, and try again when it stopped short, under
# one budget.
#
# The numbers come from the engine. The finish that ended the optimiser's run
# (`_ctsem_newton_finish`) hands back the Hessian it ended on, where that was
# evaluated, and what the probe along the untrusted directions found, so this
# certifies without another engine call in the common case; a run that ended
# without a finish -- its iteration cap, a stall -- gets the same numbers from
# `ctsem_endgame`, with no step taken. The arithmetic on them, the gap and the
# verdict, stays here, where it is tested on plain matrices.
#
# What happens next is one rule with one budget, `maxtries`
# (`optimcontrol$stallretries`), and the next stage is chosen by what the
# result says. Each is kept only if it came out ahead: the fit can only move
# forward here.
#
# - A measured better point on the result -- the pullback the engine's stall
#   watch or its end-of-run probe found, `escape` (`.ctBackendStallEscape()`)
#   -- is resumed from. Before the certification, which could only repeat
#   what the probe measured, and without its Hessian: a stage the watch
#   stopped has no finish and so none to read, and forming one there is
#   `2 npar` gradients on the Laplace route for nothing a resume from the
#   point does not give. Resuming rather than continuing, because L-BFGS's
#   curvature history describes the region the fit just left.
# - A coordinate run off where the likelihood is flat in it, the same
#   function's run-off escape (`.ctBackendRunOff()`), is held at the other
#   side of its range and then freed. It takes nothing from the budget and is
#   asked for when the budget is spent (`escape(result, runoffonly = TRUE)`);
#   one that does not win leaves the stage to the rules below.
# - Otherwise, where the fit certifies, `suboptimal` or `notmaximum` with
#   budget left resumes from the point it reached, under the same rules as the
#   first stage, except that its stall watch stops it once it stops gaining
#   (`CTSEMStallWatch` in the engine),
#   and with the curvature the verdict was reached on: the Hessian for the
#   resumed stage's finish to walk on where Hessians are dear, and its
#   covariance as L-BFGS's first metric (`.ctBackendResumeInverse()`). Nothing
#   is switched off and no budget enlarged: the resumed stage's own finish is
#   what closes a gap. The rule this replaced resumed after its own damped
#   Newton step and negative-curvature step, on a Hessian formed again each
#   round, with the predicted-gain stop switched off, the gradient tolerance
#   tightened and the iteration cap quadrupled -- which on AnomAuth turned a
#   corner of the objective into hours, and from its stored spurious start did
#   not return in 1 h 47 min.
#
# Two cases stop instead of resuming. `notstationary`, a flat direction that
# still gains: the finish has already followed any such direction its route
# allows (`_ctsem_flat_escape`; on the Laplace route, to a point where the
# quadrature-corrected objective gains too), so what is left is one it refused
# or could not follow, and continuing along such a direction walked AnomAuth S1
# from its good optimum into the spurious basin, 25 Laplace nats up and 0.3
# corrected nats down (decision 1 of review/OPTIM-consolidation-plan-2026-09-25).
# And a saddle the finish already tried to leave along its negative curvature
# and could not, with nothing else left -- the gap over the trusted directions
# within tolerance: the resumed optimiser would start where the finish
# converged and hand the same point back, and on a Laplace fit each such round
# is a Hessian. A saddle with the gap still open is resumed like any point short
# of its optimum; gated-gaps config B8 (bench, seed 1) was stopped 10.8 nats
# short when this rule did not ask.
#
# One budget, rather than one for escapes and one for corrections with each
# wrapping the other: the escape loop ran inside every stage the certification
# resumed, so a fit could take six escapes and two corrections, and a fit that
# never certifies (`estonly`) took its escapes in a loop of its own. `maxtries`
# is small on purpose: a point still short after two resumes needs a different
# start, which is a decision for whoever runs the fit.
#
# Returns the result to carry on with, the certification that decided (of the
# final point, whichever stage reached it), the Hessian it decided on with
# where it was evaluated and how far that is from the estimate (so the
# uncertainty stage need not form the same matrix again), a record of each
# attempt, the counts over every stage run -- kept or not, since each did its
# work -- how many Hessians were formed, and how many escapes were kept.
#' @keywords internal
.ctBackendCorrectResult <- function(result, spec, npar, tolerance = 0.01,
  maxtries = 2L, gradient = "adjoint", optimise = NULL, escape = NULL,
  certify = TRUE, verbose = 0, cores = NA_integer_) {
  spec <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  history <- list()
  endgame <- NULL
  certification <- NULL
  # The raw coordinates by name, for a verdict that has to say which parameters
  # a flat direction runs through. Positional names if that fails: a message
  # naming `raw[7]` is worse than one naming the parameter and better than none.
  parnames <- tryCatch(.ctBackendRawParameterNames(list(model_spec = spec), npar),
    error = function(e) paste0("raw[", seq_len(npar), "]"))
  totals <- .ctJuliaRunCounts(result)
  # Hessians the certification formed itself (`.ctBackendEndgameAt()`), beside
  # the stages' own in `totals`.
  formed <- 0L
  # The certification of one result: the engine's numbers, and the verdict.
  # NULL where the result carries no usable Hessian and none can be formed.
  # Where the certification's exact Hessian could not be completed
  # (`.ctBackendEndgameAt()`), for the uncertainty stage not to form it again.
  incomplete <- NULL
  # The result certification was last asked of: one that gave nothing is not
  # asked again after the loop, which formed the same Hessian a second time.
  asked <- NULL
  certify_at <- function(r) {
    asked <<- r
    est <- as.numeric(r$minimizer)[seq_len(npar)]
    endgame <- .ctBackendEndgameOf(r, npar)
    if (is.null(endgame)) {
      # On the objective the stage ended on: its modes held, as its run had
      # them (R/ctJuliaFitModes.R).
      .ctJuliaHoldModes(spec, .ctJuliaResultModes(r))
      endgame <- .ctBackendEndgameAt(spec, est, gradient = gradient,
        verbose = verbose, cores = cores)
      if (!is.null(endgame)) formed <<- formed +
        as.integer(.ctJuliaOr(endgame$hessians, 1L))
      if (!is.null(endgame$incomplete)) {
        incomplete <<- endgame$incomplete
        endgame <- NULL
      }
    }
    if (is.null(endgame)) return(NULL)
    gap <- .ctBackendOptimGap(endgame$hessian, as.numeric(r$gradient)[seq_len(npar)])
    bar <- .ctBackendResolvedTolerance(r, tolerance)
    certification <- .ctBackendCertificationRecord(gap, endgame$probe,
      tolerance = bar, saturated = isTRUE(r$saturated),
      overshot = isTRUE(r$overshot), parnames = parnames,
      saddle = endgame$saddle)
    certification$resolution <- .ctJuliaOr(r[["resolution"]], NA_real_)
    list(endgame = endgame, gap = gap, bar = bar, certification = certification)
  }
  # A run that walked off to a limit (the stall watch's "diverged") has no
  # maximum at finite values to certify or to resume towards: a Hessian there
  # is taken at raw values in the hundreds or thousands, where an iteration
  # costs minutes, and a resume walks on. On the adequacy tutorial's
  # second-order refits that was hours a refit.
  if (identical(as.character(.ctJuliaOr(result$stop_reason, ""))[1L], "diverged")) {
    which <- as.integer(result$diverging_parameters)
    which <- which[!is.na(which) & which >= 1L & which <= npar]
    names <- parnames[which]
    certification <- list(status = "notmaximum", certified = FALSE,
      reason = paste0("the likelihood rises towards a limit as ",
        if (length(names)) paste(names, collapse = ", ") else "some parameters",
        " grow without bound, so it has no maximum at finite values; ",
        "often the model reducing to a simpler one there"),
      tolerance = tolerance, diverging = names)
    return(list(result = result, certification = certification, hessian = NULL,
      evaluated_at = NULL, distance = NA_real_, corrections = history,
      totals = totals, hessians = as.integer(totals[["newton_hessians"]]),
      escapes = 0L))
  }
  budget <- max(0L, as.integer(maxtries))
  attempt <- 0L
  escapes <- 0L
  repeat {
    # With the budget spent only a run-off escape is asked for, which bounds
    # itself (each coordinate once a fit); without one the result is
    # certified where it stands and the loop ends.
    spent <- attempt >= budget || !is.function(optimise)
    from <- if (is.function(optimise) && is.function(escape)) escape(result,
      runoffonly = spent) else NULL
    kind <- if (identical(attr(from, "kind"), "runoff")) "runoff" else "escape"
    # The budget is this loop's to keep, whatever the escape function hands
    # back: a stand-in that ignored `runoffonly` kept it running for good.
    if (spent && !identical(kind, "runoff")) from <- NULL
    gap <- NULL
    stage_endgame <- NULL
    endgame <- NULL
    certification <- NULL
    if (is.null(from)) {
      if (!isTRUE(certify)) break
      checked <- certify_at(result)
      if (is.null(checked)) break
      endgame <- checked$endgame
      gap <- checked$gap
      certification <- checked$certification
      status <- certification$status
      if (!status %in% c("suboptimal", "notmaximum")) break
      if (identical(status, "notmaximum") && !isTRUE(result$overshot) &&
          isTRUE(result$newton_ladder_tried) &&
          isTRUE(is.finite(gap$gap) && gap$gap <= checked$bar)) {
        break
      }
      # A gap the run's finish found the objective does not resolve: its exact
      # Hessian's step, promising this gain, was refused at every radius
      # (`resolution`, the engine's `_ctsem_refused!`), and past the most a bar
      # rises to the point stays uncertified. A resume cannot find what an
      # exact Newton step could not -- where the gradient is not the value's
      # slope L-BFGS does no better -- and each one is a stage, with a Hessian
      # where they are dear: on the affect pilot's slim model two resumes on
      # gaps of 0.48 and 0.22 nats took eight hours and ended on a third.
      if (identical(status, "suboptimal") &&
          .ctBackendGapRefused(result[["resolution"]], gap$gap)) {
        certification$unresolved <- TRUE
        certification$reason <- paste0(certification$reason,
          ", which no step finds: the objective's value is not smooth here to ",
          "that much (a unit's term moving with its inner solve, or a rule's ",
          "nodes), so the estimate is known no more closely")
        break
      }
      if (spent) break
      from <- as.numeric(result$minimizer)[seq_len(npar)]
      kind <- status
      stage_endgame <- endgame
      # The stage that ended here probed for an overshoot and found none, or
      # the verdict would say so: the resumed stage need not probe again where
      # it ends beside this point (the engine's `:cleared`). Not after the
      # iteration cap, where the probe pulls back flat transforms only.
      stage_endgame$cleared <- identical(status, "suboptimal") &&
        !identical(as.character(.ctJuliaOr(result$stop_reason, ""))[1L], "cap")
    }
    attempt <- attempt + 1L
    value <- as.numeric(result$maximum_loglik)[1L]
    if (verbose > 0 && !kind %in% c("escape", "runoff")) {
      message("Not yet a certified maximum (", kind, ", predicted ",
        signif(gap$gap, 3), "); resuming the optimiser")
    }
    # The modes the run ended with, as further starts for the resumed stage's
    # opening search, as a checkpoint's are (`.ctOptimResume()`).
    # The probe that measured an escape's gain evaluated its point from them;
    # searched afresh, the GESIS random-diffusion fit's resume from a pullback
    # worth 111 found a unit it could not solve at its first point, and the fit
    # went on to certify the point it had just found was no maximum.
    attr(from, "modes") <- .ctJuliaResultModes(result)
    # And which run that was, for the record of the call's runs.
    attr(from, "runrow") <- result[["runrow"]]
    kept <- .ctJuliaVariationalSnapshot(spec)
    resumed <- try(optimise(from, stage_endgame), silent = TRUE)
    ok <- !inherits(resumed, "try-error") &&
      is.finite(as.numeric(resumed$maximum_loglik)[1L]) &&
      as.numeric(resumed$maximum_loglik)[1L] >= value
    # A stage not kept leaves a variational objective's approximations where
    # it ended; the kept stage's go back.
    if (!ok) .ctJuliaVariationalRestore(spec, kept)
    # A run-off escape tries each coordinate once a fit
    # (`.ctBackendRunOff()`), which bounds it: it takes nothing from the
    # budget the stall escapes and certification resumes share.
    if (identical(kind, "runoff")) {
      attempt <- attempt - 1L
      coords <- as.integer(attr(from, "coordinates"))
      name <- paste(.ctJuliaSaturatedNames(list(p = coords), spec, npar, "p"),
        collapse = ", ")
      # Said without values: a stage's objective need not be the fit's (a
      # rough level's nodes or mesh), and its values matched no value the fit
      # reports. Not said where the escape came back to the same maximum. Of
      # a class `ctFitFlatRetry()` leaves out, since it reports the whole
      # refit's gain.
      if (ok && as.numeric(resumed$maximum_loglik)[1L] - value >= .ctFlatRetryGain)
        message(structure(class = c("ctsemRunoffMessage", "message", "condition"),
          list(message = paste0(name, " ran off to where the data say little ",
            "about it. Fitting again from the other end of its range found a ",
            "higher maximum.\n"), call = NULL)))
    }
    if (!inherits(resumed, "try-error")) totals <- totals + .ctJuliaRunCounts(resumed)
    history[[length(history) + 1L]] <- list(attempt = attempt,
      status = kind,
      # Which coordinates an escape moved (`.ctBackendEscapeCoordinates()`).
      coordinates = if (kind %in% c("escape", "runoff")) {
        as.integer(attr(from, "coordinates")) } else integer(0),
      predicted = if (is.null(gap)) NA_real_ else gap$gap,
      total_gain = if (ok) as.numeric(resumed$maximum_loglik)[1L] - value else
        NA_real_,
      resumed = ok,
      iterations = if (ok) as.integer(resumed$iterations) else NA_integer_,
      # Why the resumed stage stopped, and whether it was the stall watch's
      # stop on progress -- a resume that stopped gaining -- that stopped it.
      stop_reason = if (ok) as.character(.ctJuliaOr(resumed$stop_reason,
        NA_character_))[1L] else NA_character_,
      stopped_progress = if (ok) isTRUE(resumed$stopped_by_progress) else NA,
      # Where a stage that was not kept ended, or why it failed.
      loglik = if (inherits(resumed, "try-error")) NA_real_ else
        as.numeric(resumed$maximum_loglik)[1L],
      error = if (inherits(resumed, "try-error"))
        conditionMessage(attr(resumed, "condition")) else NA_character_)
    # The certification above, if any, describes the result this keeps. A
    # run-off escape that did not win leaves the stage as it was, to be
    # certified or resumed as any other.
    if (!ok && identical(kind, "runoff")) next
    if (!ok) break
    if (kind %in% c("escape", "runoff")) escapes <- escapes + 1L
    result <- resumed
  }
  # The final point's certification, where the loop ended on a stage it had
  # not certified: a kept escape with no budget left, or one whose resume
  # did not come out ahead.
  if (isTRUE(certify) && is.null(certification) && !identical(asked, result)) {
    checked <- certify_at(result)
    if (!is.null(checked)) {
      endgame <- checked$endgame
      certification <- checked$certification
    }
  }
  if (verbose > 0 && isTRUE(certification$certified) &&
      isTRUE(certification$tolerance > tolerance)) {
    message("Certified to what the objective resolves, ",
      signif(certification$tolerance, 2), " (bar ", signif(tolerance, 2), ")")
  }
  # Where the final point's own exact Hessian could not be completed: no
  # matrix, and the point, so the uncertainty stage does not form it again.
  final <- as.numeric(result$minimizer)[seq_len(npar)]
  if (!is.null(endgame) || !isTRUE(all.equal(incomplete, final, tolerance = 0)))
    incomplete <- NULL
  list(result = result, certification = certification,
    hessian = if (is.null(endgame)) NULL else endgame$hessian,
    evaluated_at = if (is.null(endgame)) NULL else endgame$evaluated_at,
    distance = if (is.null(endgame)) NA_real_ else endgame$distance,
    flatwalk = if (is.null(endgame)) NULL else endgame$flatwalk,
    incomplete = incomplete,
    corrections = history, totals = totals,
    hessians = as.integer(totals[["newton_hessians"]]) + formed,
    escapes = escapes)
}

# Whether the gap a certification measured is the one the run's finish found
# the objective refuses: `resolution`, the largest gain an exact Hessian at
# its own point promised and no step found at any radius, is that gap. The two
# are read off the same Hessian and gradient, by the engine and by R, so they
# agree to rounding; a larger refusal earlier in the run is not this gap's.
#' @keywords internal
.ctBackendGapRefused <- function(resolution, gap) {
  resolution <- suppressWarnings(as.numeric(resolution)[1L])
  gap <- suppressWarnings(as.numeric(gap)[1L])
  isTRUE(is.finite(resolution) && is.finite(gap) && gap > 0 &&
    abs(resolution - gap) <= 1e-4 * gap)
}

# The covariance a certification's Hessian implies, as the initial inverse
# Hessian of the L-BFGS stage it resumes (`.ctJuliaOptimise()`'s `inverse`), or
# NULL when it has none: no Hessian, or one that is not negative definite --
# a saddle, a flat direction -- which the engine would refuse anyway
# (`_ctsem_lbfgs_inverse`). The stage starts at the point the Hessian
# describes, so its first steps are Newton's rather than a scalar metric's.
#' @keywords internal
.ctBackendResumeInverse <- function(endgame) {
  hessian <- endgame$hessian
  if (!is.matrix(hessian) || !all(is.finite(hessian))) return(NULL)
  information <- -(hessian + t(hessian)) / 2
  factor <- tryCatch(chol(information), error = function(e) NULL)
  if (is.null(factor)) return(NULL)
  chol2inv(factor)
}

# What the optimiser's own stopping rule is set to, and when it is on at all.
#
# Inside the bar, not equal to it. The two do estimate the same quantity -- the
# line search's `g'Bg` is L-BFGS's estimate of the objective still available and
# `g'H^-1 g` is the exact one -- but `B` is a limited-memory approximation, so
# setting the optimiser's target *at* the bar means every fit whose proxy is
# even slightly optimistic fails the check and takes a correction. A correction
# is a Hessian and a resumed optimisation, and measured against simply
# optimising further it is the expensive way to gain the last of the objective:
# on that same fixture, reaching the point where the diagnostics work cost 2729
# objective calls through the optimiser and 5197 through corrections.
#
# So the optimiser aims two orders inside the bar and the correction is what it
# was meant to be -- the rare case where a fit genuinely stopped short, not the
# normal route to precision.
#
# Rechecked on 480 fits under the preconditioner and the short first step --
# `dev/simstudies/simstudy-gaptol.R`, four measurement types and both
# intoverpop routes, paired on the same data and the same starting values, with
# the constant swept over `bar/100`, `bar/10`, the bar itself and off. Scored on
# objective calls, which is the deterministic half of the trade; the wall clock
# there is not readable, because the four settings run back to back in one
# worker with the default first, so it absorbs Julia's per-shape specialisation.
#
#   setting     median f_calls   cells landing >0.01 below the reference
#   bar/100 (default)   32.0     0   (largest shortfall 1.3e-08)
#   bar/10              31.5     0   (largest shortfall 1.4e-07)
#   at the bar          30.5     1   (2.90 log units, 2 corrections, and it
#                                     still reported not converged)
#   off                 44.5     0
#
# Which is the same answer as the fixture, from the other side: moving the rule
# out to the bar buys about 5% of the calls and puts a fit in sixty into exactly
# the loop this constant exists to avoid -- proxy fails the exact check, two
# Hessians and two resumed optimisations, and it lands 2.9 log units low
# anyway. `bar/10` is safe and saves 1.5%, which is not a reason to move.
#
# The rule as a whole is worth having, incidentally: 32 calls against 44.5 with
# it off, so it removes about 28% of the optimiser's work for a shortfall five
# orders of magnitude inside the bar.
#
# The licence applies to the *default*, not to a request. Nothing will check a
# stop when certification is off -- `certify = FALSE`, or the state-explicit
# route, whose only curvature is the profile's -- and the proxy can stop but
# never certify, so defaulting it on there would be a fit that quit early with
# nothing to say so. A caller who names `innergaptol` has asked for exactly
# that and is given it: accepting the argument and ignoring it would be worse
# than either answer.
#
# `estonly` used to be in that list and is not. It asks for the estimate
# without the uncertainty and correction phases, which is a statement about
# what happens *after* the optimisation -- and it was silently changing the
# optimisation too, so the same model fitted with and without it ran different
# stopping rules and could stop in different places. Every other reading of
# `estonly` in the package skips a post-fit step; this one did not, which is
# the shape of the trap CLAUDE.md names. `certify = FALSE` stays, because that
# one does say the curvature will not be computed.
#' @keywords internal
.ctBackendInnerGapTol <- function(optimcontrol = list(), intoverstates = TRUE) {
  explicit <- optimcontrol$innergaptol
  if (!is.null(explicit)) {
    value <- suppressWarnings(as.numeric(explicit)[1L])
    return(if (is.finite(value) && value >= 0) value else 0)
  }
  if (!isTRUE(intoverstates)) return(0)
  if (identical(optimcontrol$certify, FALSE)) return(0)
  bar <- .ctBackendConvergeTol(optimcontrol)
  if (!is.finite(bar) || bar <= 0) 0 else bar / 100
}
