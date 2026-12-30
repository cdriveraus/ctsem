# Function to compute the Hessian using bootstrap resampling
bootstrapHessian <- function(standata, sm, est, finishsamples, cores, scores=NULL) {
  # `scores` may be supplied by a backend that computes per-subject gradients
  # itself (see .ctBackendScoreMatrix); only the Stan path has to reconstruct
  # them a subject at a time.
  if(is.null(scores)) scores <- scorecalc(standata = standata,est = est,stanmodel = sm,
    subjectsonly = ctOptimNSubjects(standata) >= 2,
    returnsubjectlist = F,cores=cores)
  num_bootstrap_samples <- max(c(finishsamples,1000))
  alpha_max = 100 # Maximum bootstrap sample size factor
  alpha_min = 1 # Minimum bootstrap sample size factor
  n_threshold=1000 # Threshold n for alpha correction
  alpha <- alpha_max - (alpha_max - alpha_min) * (min(1000,nrow(scores))  / n_threshold)  # Bootstrap sample size factor
  num_bootstrap_samples  # Total number of bootstrap samples
  n <- nrow(scores)  # Number of observations
  p <- ncol(scores)  # Number of parameters
  
  # Create a bootstrap resampling matrix
  resample_matrix <- matrix(sample(1:n, size = round(alpha * n) * num_bootstrap_samples, replace = TRUE),
    nrow = num_bootstrap_samples, ncol = round(alpha * n))
  
  # Generate random weights for smoothing
  weights <- matrix(runif(length(resample_matrix), min = 0.1, max = 2),
    nrow = num_bootstrap_samples)
  
  # Aggregate gradients using matrix multiplication
  gradsamples <- matrix(0, nrow = num_bootstrap_samples, ncol = p)  # Initialize gradsamples
  
  # Compute the weighted sum of gradients for each bootstrap sample
  for (i in 1:num_bootstrap_samples) {
    gradsamples[i, ] <- colSums(scores[resample_matrix[i, ], , drop = FALSE] * weights[i, ])
  }
  
  # Trim outliers
  trim_percent <- 0#.05  # Proportion of outliers to trim
  if (trim_percent > 0) {
    lower <- apply(gradsamples, 2, quantile, probs = trim_percent, na.rm = TRUE)
    upper <- apply(gradsamples, 2, quantile, probs = 1 - trim_percent, na.rm = TRUE)
    gradsamples <- pmax(pmin(gradsamples, upper), lower)        }
  
  #  Compute the Hessian with alpha correction
  hess <- -corpcor::cov.shrink(gradsamples,verbose=FALSE) / alpha
  return(list(hess=hess,scores=scores))
}

# What the importance sampler actually delivered, said out loud.
#
# `.ctParticleCorrect()` already warns when its importance sampling ends
# short of its effective-sample-size target.
# `uncertainty='is'` did not, and it is the call that most needs it, because
# the condition that defeats it is ordinary rather than exotic: a likelihood
# that is flat in some raw direction -- an individually varying parameter with
# no individual differences behind it, and the raw correlation that goes with
# it -- makes the target improper in that direction. The weights then have
# infinite variance, so the effective sample size does not converge to
# anything, and the run burns every one of `imisMaxIter` iterations to arrive
# at an effective sample of a few dozen. Measured on a 400-subject, 8-wave
# linear fit whose `rawcor` coordinate carries no curvature: 51,000
# log-probability evaluations, an ESS oscillating between 1.1 and 64.8 against
# a target of 100, and standard errors of 873 and 1214 on the two population
# standard deviations the Hessian puts at 1.5 and 0.8.
#
# The second half matters as much. When the weighted covariance comes back
# non-finite -- which it does when proposal draws land where the model cannot
# be evaluated -- both backends fall back to the unweighted covariance of the
# resampled draws. That is a different estimator, and until now nothing on the
# fit or in the session said which of the two had produced the intervals.
# "These intervals rest on too few effective points to mean what they look like
# they mean."
#
# Four places asked that and each wrote its own answer: here, in the
# quadrature corrector of the time, and twice in `.ctParticleCorrect()`. Three of the four
# did not call this one, and the thresholds had already drifted -- so a change
# to the rule, or to the wording, had to be made in up to four places to stay
# consistent, and nothing made it.
#
# `floor` is an argument because the rule differs by caller: a run that had a
# target warns when it ends short of it (`.ctOptimImisReport()`, which passes
# the target and names it), while reweighting one fixed batch of draws has no
# target and `max(50, 0.1 * n)` is a rule about that batch. `remedy` is the
# other real per-caller part -- what to do instead differs by where you are,
# and naming the wrong alternative is worse than naming none.
#' @keywords internal
.ctOptimEffectiveSampleWarn <- function(ess, floor, remedy, ndraws = NULL,
  target = NULL){
  ess <- if(is.null(ess)) NA_real_ else as.numeric(ess)[1L]
  if(!is.finite(ess) || !is.finite(floor) || ess >= floor) return(invisible(ess))
  warning('Importance sampling reached an effective sample size of ',
    round(ess, 1),
    if(is.null(ndraws)) '' else paste0(' from ', ndraws, ' draws'),
    if(is.null(target)) '' else paste0(', short of its target of ', target),
    '. The intervals rest on that many points, not on the number of draws. ',
    remedy, call.=FALSE)
  invisible(ess)
}

# `tailremedy` is what to do when the Pareto k below says the weights cannot
# be trusted, which is a different failure from a short effective sample and
# can have a different answer: reweighting cannot recover what the proposal
# never visits, so the remedy is to sample the target itself where that exists.
#
# Returns the effective sample size and Pareto k, for the caller to record.
.ctOptimImisReport <- function(is_res, target, weighted,
  remedy = paste0('A direction the data does not identify cannot be importance ',
    'sampled at all -- check the identifiability report, and consider ',
    'uncertainty = "hessian".'), tailremedy = remedy){
  ess <- if(is.null(is_res$ess)) NA_real_ else as.numeric(is_res$ess)[1L]
  k <- .ctImisParetoK(is_res)
  if(!isTRUE(weighted)) warning(
    'The weighted importance-sampling covariance was not finite, so the ',
    'unweighted covariance of the resampled draws was used instead.',
    call.=FALSE)
  if(is.finite(k) && k > .ctImisParetoKBar()) {
    warning('Importance sampling weights have Pareto k ', round(k, 2),
      ', above ', .ctImisParetoKBar(), ': the proposal misses part of the ',
      'posterior, so these intervals are unreliable whatever the effective ',
      'sample size. ', tailremedy, call.=FALSE)
  } else if(is.na(k) && length(is_res$log_weights) &&
      !requireNamespace('loo', quietly = TRUE)) {
    message('Pareto k of the importance weights not checked: install the loo ',
      'package.')
  }
  # A profile path that had not fallen off at the last rung: see
  # `.ctImisPaths()`. Positional, since names are attached later; in the
  # identified subspace the paths run along its directions, not parameters.
  unbounded <- is_res$paths$reachesLimit
  if(length(unbounded)) {
    what <- if(is.null(attr(is_res, 'subspace'))) 'raw parameter' else
      'direction of the identified subspace'
    warning('The posterior had not fallen off ', is_res$paths$limit,
      ' standard errors of the ',
      'curvature out along ', what, if(length(unbounded) > 1) 's ' else ' ',
      paste0(abs(unbounded), ifelse(unbounded < 0, ' (below)', ' (above)'),
        collapse = ', '),
      ', so it may be improper there, which no reweighting can represent. ',
      tailremedy, call.=FALSE)
  }
  # Short of the target at all, not of half of it: the rounds stop on reaching
  # it, so ending below it means they ran out, and a run that aimed for 200
  # and stopped at 150 should say so rather than pass silently.
  .ctOptimEffectiveSampleWarn(ess,
    floor = if(is.finite(target)) target else NA_real_, remedy = remedy,
    target = if(is.finite(target)) target else NULL)
  invisible(list(ess = ess, k = k))
}

# Whether importance weights can be trusted at all, as the shape k of a
# generalized Pareto fitted to their upper tail (Vehtari, Simpson, Gelman, Yao
# and Gabry, "Pareto smoothed importance sampling"), through `.ctPsisWeights()`,
# the fit `ctLOO(method = 'psis')` already makes, rather than a second one.
#
# The effective sample size cannot answer this. It is computed from the same
# weights, so when their variance does not exist -- a proposal with lighter
# tails than its target, which a normal proposal built on the curvature at the
# mode is whenever the posterior is skewed or heavy-tailed -- it still returns
# a healthy-looking number while the draws that were never made carry the
# missing mass. k estimates the tail directly: below 0.5 the variance exists,
# above 0.7 the estimates are not usable at any practical draw count, which is
# loo's rule and the one `ctLOO()` already reports against.
#
# NA when loo is not installed (it is suggested, not imported), or when there
# are too few weights to fit a tail to.
.ctImisParetoKBar <- function() 0.7

.ctImisParetoK <- function(is_res) {
  lw <- as.numeric(is_res$log_weights)
  lw <- lw[is.finite(lw)]
  if(length(lw) < 20L || !requireNamespace('loo', quietly = TRUE)) return(NA_real_)
  k <- tryCatch(.ctPsisWeights(matrix(lw, ncol = 1L))$k,
    error = function(e) NA_real_)
  as.numeric(k)[1L]
}

# Importance sampling against a reference density, and the covariance and draws
# that come out of it.
#
# Three places do this, and they are the same six lines each time -- `imis_is`,
# then the weighted covariance with an unweighted fallback, then the
# effective-size check. What differs is only which density is handed in and what
# to suggest when the effective size is short:
#
#   the uncertainty stage's `uncertainty='is'`, against the model's own density;
#   `.ctLaplaceContinue()`, against the quadrature hybrid;
#   `.ctParticleCorrect()`, against the particle-filter likelihood.
#
# The last two are corrections *to a different objective* -- the reference is
# more accurate than what was optimised -- where the first reweights the same
# one. That is a real difference in what the answer means, and none in how it is
# computed, which is why only this part is shared.
#
# The IMIS proposal-inflation scale, named once. Before this it was written
# four times: `.ctOptimDrawSamples()`'s own formal defaults (the stan path
# reaches them by not overriding), `.ctOptimImisDraws()`'s own formal defaults
# (also stan-shaped, and also unused -- both its callers pre-scale their own
# proposal and pass `scaleInit = 1`), `.ctBackendUncertainty()`'s julia call
# site, and `imis_is()`'s own formal defaults -- the last two matching each
# other by coincidence rather than by reading from one place, which is exactly
# the shape a later edit to one number and not the other drifts through
# unnoticed.
#
# How much wider than its start the proposal is drawn depends on whether that
# start's widths were measured. 1.5/1.2 was raised for a 40-subject model with
# a variance parameter, whose posterior is wider than the Hessian curvature
# says, so that a proposal built on the curvature alone could reach the extra
# width; 1.1 was measured best on a 400-subject fit
# (`IS-importance-sampling-2026-09-06.md` s5), and stan keeps it. `'checked'`
# starts its proposal at the widths its normal check measured along each
# direction it samples (`$details$normalcheck$widths`, `.ctImisRun()`), which
# is what the wider scale stood in for; `'is'` starts at the curvature's
# normal. Measured on julia on both cases (pass 3's 400 x 8 linear panel and
# 40 subjects with random drift, diffusion and manifest mean, three seeds
# each, against a sampled reference; scripts/uncert-items-2026-10/is_scale.R,
# dev4): `'checked'` at 1.1/1.1 cost 0.91 of the evaluations at 1.5/1.2 on
# both, every sd and mean as close to the reference; `'is'` at 1.1 cost 1.37
# times as many on the 40 subjects, and one seed's sd came out 1.38 times the
# reference's, while on the 400 the two were level. So the scale follows the
# start, `measured`, and on julia the backend no longer stands in for the
# regime.
#
# A bare call to `imis_is()` (a dev script, or the reproduction in the IS note
# itself) has no widths and no backend to ask, so its own formal defaults use
# the unmeasured julia value: the wider, more conservative proposal, on the
# reasoning that costs more evaluations rather than the one that can quietly
# under-cover.
#
# `df`, the components' t degrees of freedom, is one value for both: the
# heavier tail is what lets a proposal built on the curvature reach draws its
# normal would not, and it does not depend on which engine evaluates them.
.ctImisProposalDefaults <- function(backend = c('julia', 'stan'), measured = FALSE) {
  backend <- match.arg(backend)
  if (backend == 'stan' || isTRUE(measured)) list(scaleInit = 1.1, tailScale = 1.1, df = 5) else
    list(scaleInit = 1.5, tailScale = 1.2, df = 5)
}

# The effective sample size every route that produces draws aims for unless
# told otherwise, named once: `uncertainty = 'sample'` (`minESS`, of the worst
# parameter), `uncertainty = 'is'` (`isESS`), and the importance-sampling
# correction `.ctParticleCorrect()` (`target_ess`, whose signature writes the
# number out; test-ess-target.R holds it to this). They differed -- 100 on
# the corrections, 200 elsewhere, and
# 'sample' stopping at its draw budget below its own 200 -- and one default
# across them was Charles's decision (2026-09-30).
#
# 200 because the 2.5% and 97.5% quantiles `summary()` reports are what needs
# the draws, for every parameter; and at 100 importance sampling stopped with a
# variance's tail still resting on a handful of heavy draws, its posterior sd
# moving by a third between seeds (job M2, `imis_is()`). A route that ends
# short of it says so (`.ctOptimImisReport()`, `.ctSampleWarn()`).
.ctEssTarget <- 200

# Which directions of a proposal covariance carry no information at all, by
# the same test `.ctOptimIdentifiedInverse()` applies to an information matrix
# and the same default tolerance, `.ctFlatDirectionRtol()` -- so the two agree
# on what "rank deficient" means, even though one looks at a covariance's small
# eigenvalues and the other at an information matrix's. That is the right
# correspondence rather than a coincidence: a direction `.ctOptimIdentifiedInverse()`
# projects out of the information contributes exactly zero variance to the
# covariance it builds (`vectors %*% (t(vectors) / values[keep])`, summed over
# kept directions only), so the same direction shows up here as a covariance
# eigenvalue at or near zero, not as a large one -- there is no ridge-floored
# covariance reaching this code any more (see `IS-importance-sampling-2026-09-06.md`
# s2 for what one looked like before that was fixed).
#
# Returns NULL when nothing is dropped -- the ordinary fit, and the common
# case -- so a caller pays for one extra `eigen()` and nothing else. That is
# negligible next to what it is about to spend on `imis_is`.
.ctImisSubspace <- function(cov, rtol = .ctFlatDirectionRtol()) {
  cov <- as.matrix(cov)
  cov <- (cov + t(cov)) / 2
  eig <- try(.ctEigenSym(cov), silent = TRUE)
  if (inherits(eig, 'try-error')) return(NULL)
  values <- eig$values
  scale <- max(values)
  if (!is.finite(scale) || scale <= 0) return(NULL)
  keep <- values > rtol * scale
  if (!any(keep) || all(keep)) return(NULL)
  V <- eig$vectors[, keep, drop = FALSE]
  d <- values[keep]
  nullvectors <- eig$vectors[, !keep, drop = FALSE]
  # Same convention as `.ctOptimIdentifiedInverse()`'s `nullParameters`: the
  # coordinates with a share of the dropped directions at `.ctNullMassBar()`.
  loaded <- if (ncol(nullvectors))
    which(rowSums(nullvectors^2) >= .ctNullMassBar()) else integer()
  # The whitening root, `A A'` the covariance on the kept span
  # (`.ctCovRoot()`), through which the sampler's draws reach the parameters.
  list(V = V, d = d, A = V %*% (sqrt(d) * crossprod(V, .ctSpanBasis(V))),
    k = sum(keep), n = nrow(cov), nnull = sum(!keep),
    nullEigenvalues = values[!keep], nullParameters = loaded)
}

# The affine map from a `subspace$k`-dimensional whitened coordinate `z` back
# onto the raw parameters `subspace` was built from: `theta = centre + A %*% z`
# with `A = V %*% diag(sqrt(d))`, so `z` has covariance `I` exactly when `theta`
# has the covariance `.ctImisSubspace()` was handed (restricted to the kept
# directions; a null direction gets no column in `A` at all, so it can never
# move away from `centre`). Takes and returns a matrix with draws as ROWS,
# `imis_is`'s own convention for `x_new`.
.ctImisUnwhitenMatrix <- function(Z, centre, subspace) {
  A <- subspace$A
  sweep(as.matrix(Z) %*% t(A), 2, as.numeric(centre), '+')
}

# `lpg`, wrapped to take a whitened `z` and evaluate the original density at
# the raw point it maps to. Carries `lpg`'s own `'batch'` attribute through the
# same map -- see `.ctBackendLpgFunc()` -- so whitening does not silently
# defeat the one-bridge-call route: without this, `imis_is` would find no
# `'batch'` attribute on the wrapped closure and fall back to its per-draw
# loop, which is the cost this whole repair exists to remove.
#
# The `'gradbatch'` attribute goes through the map too, as `A' g`, for the
# profile-path search in `imis_is()`; without it the search would silently
# not run in the identified subspace.
.ctImisWhitenDensity <- function(lpg, centre, subspace) {
  A <- subspace$A
  wrapped <- function(z) lpg(as.numeric(
    .ctImisUnwhitenMatrix(matrix(z, nrow = 1L), centre, subspace)))
  batchbase <- attr(lpg, 'batch')
  if (!is.null(batchbase)) {
    attr(wrapped, 'batch') <- function(Z) batchbase(.ctImisUnwhitenMatrix(Z, centre, subspace))
  }
  gradbase <- attr(lpg, 'gradbatch')
  if (!is.null(gradbase)) {
    attr(wrapped, 'gradbatch') <- function(Z) {
      r <- gradbase(.ctImisUnwhitenMatrix(Z, centre, subspace))
      r$gradient <- as.matrix(r$gradient) %*% A
      r
    }
  }
  # A coreset's (`.ctCoresetLpg()`) cost carries through as it is, as does a
  # gradient's price, and its end check sees the draws on the raw parameters.
  if (!is.null(attr(lpg, 'cost'))) attr(wrapped, 'cost') <- attr(lpg, 'cost')
  attr(wrapped, 'gradvalues') <- attr(lpg, 'gradvalues')
  finalbase <- attr(lpg, 'finalize')
  if (!is.null(finalbase)) {
    attr(wrapped, 'finalize') <- function(Z, logp, logw)
      finalbase(.ctImisUnwhitenMatrix(Z, centre, subspace), logp, logw)
  }
  wrapped
}

# `lpg` for `.ctImisRun(complement = TRUE)`: a density of the sampled
# directions' whitened `z` that draws the rest of the coordinates from the
# normal, `zeta ~ N(0, I)` through `C` with `C C'` the normal's covariance
# outside `subspace$V`, and returns the full log density there plus
# `|zeta|^2 / 2`, the rest's proposal density up to a constant. Its
# exponential is an unbiased one-draw estimate of the density of `z` with the
# rest integrated out, so `imis_is()`'s weights target the sampled
# directions' marginal (pseudo-marginal importance sampling). The rest stays
# the normal's draws, unweighted, as without: where the normal is right there
# it is exact, and resampling it by weights would make it Monte Carlo (a 5-D
# shell beside 25 exactly normal coordinates: their sds 0.86-0.93 at ESS
# 200, against 1.00).
#
# Why. Weighed with the rest held at the centre, the sampled directions'
# density is the conditional there, not the marginal: where the rest's widths
# move with the sampled coordinates, the volume that movement adds is in
# neither. On a 266-parameter Laplace fit with a 12-item population
# covariance fitted at rank 4, the covariance's scale pulls the posterior mean
# out 2 normal sds along the loadings' length (a covariance from n people in
# p items has its mean about 2(p + 1)/n past its mode), and 'checked' left the
# lengths at the mode's: the dimension 1-2 loadings' means a median 0.58 sds
# from a SAEM reference whose draws pass the density's Stein identity, the
# importance sampler's draws 29 standard errors from it
# (scripts/gsm-uncertainty-2026-10/diag_stein_draws.R).
#
# The gradient (for the Newton components) is the conditional's, at the
# rest's centre: it shapes the proposal, and the weights correct it. A
# coreset's end check is handed its own values without the rest's share, so
# its corrections are differences of the same density.
.ctImisJointDensity <- function(lpg, centre, cov, subspace, rtol) {
  A <- subspace$A
  C <- .ctImisRestFactor(cov, subspace, rtol)
  m <- ncol(C)
  drawn <- new.env()
  drawn$zeta <- matrix(0, 0L, m)
  raw <- function(Z, zeta) sweep(as.matrix(Z) %*% t(A) + zeta %*% t(C), 2,
    as.numeric(centre), '+')
  batchbase <- attr(lpg, 'batch')
  if (is.null(batchbase)) batchbase <- function(X)
    vapply(seq_len(nrow(X)), function(i) as.numeric(lpg(X[i, ]))[1L], numeric(1))
  batch <- function(Z) {
    Z <- as.matrix(Z)
    zeta <- matrix(stats::rnorm(nrow(Z) * m), nrow(Z))
    drawn$zeta <- rbind(drawn$zeta, zeta)
    as.numeric(batchbase(raw(Z, zeta))) + rowSums(zeta^2) / 2
  }
  density <- function(z) batch(matrix(z, 1L))
  attr(density, 'batch') <- batch
  gradbase <- attr(lpg, 'gradbatch')
  if (!is.null(gradbase)) {
    attr(density, 'gradbatch') <- function(Z) {
      r <- gradbase(.ctImisUnwhitenMatrix(Z, centre, subspace))
      r$gradient <- as.matrix(r$gradient) %*% A
      r
    }
  }
  if (!is.null(attr(lpg, 'cost'))) attr(density, 'cost') <- attr(lpg, 'cost')
  attr(density, 'gradvalues') <- attr(lpg, 'gradvalues')
  finalbase <- attr(lpg, 'finalize')
  if (!is.null(finalbase)) {
    attr(density, 'finalize') <- function(Z, logp, logw) {
      zeta <- drawn$zeta[seq_len(nrow(Z)), , drop = FALSE]
      finalbase(raw(Z, zeta), logp - rowSums(zeta^2) / 2, logw)
    }
  }
  density
}

# A factor `C` of the normal `cov` outside the sampled directions
# `subspace$V` (`C C'` that covariance), cut at `rtol` of the full normal's
# largest variance, not the rest's own: a direction the sampled ones already
# span leaves rounding in the rest, and a coordinate that moves nothing made
# the joint density's share of the weight, |zeta|^2 / 2, unbounded (a ring
# whose two directions were both named ran to 300 rounds at Pareto k 1.2).
.ctImisRestFactor <- function(cov, subspace, rtol) {
  rest <- cov - tcrossprod(subspace$V)
  top <- max(eigen((cov + t(cov)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  .ctCovRoot(rest, rtol, top)
}

# What the rest's spread adds to the log density of the sampled directions,
# to first order: `b'z` in their whitened `z`, with `b` the gradient of the
# marginal less the conditional's at the centre. The marginal's gradient is
# the conditional's averaged over the rest, `E[grad_z lp(z, zeta)]`, so `b`
# is the mean over pairs `zeta`, `-zeta` drawn from the normal in the rest
# alone (`.ctImisRestFactor()`) of the sampled directions' gradient, less its
# value at the centre; a pair's odd terms cancel, and what is left is the
# volume term. Shrunk as one vector by its error (`.ctShrunkMean()`).
# `2 n + 1` gradients; NULL without a gradient or a rest.
#
# Why. The sampled directions are weighed with the rest at the centre: the
# conditional there, not the marginal. Where the rest's widths move with the
# sampled coordinates -- a population covariance's scale moves every
# direction it multiplies -- the marginal's mean is past the conditional's.
# On a 266-parameter Laplace fit with a 12-item population covariance at
# rank 4, the dimension 1-2 loadings' means came within a median 0.22 sds of
# a SAEM reference (max 0.59) tilted from the corrected centre, against 0.61
# (1.04) untilted from the old one, at 1.03 times the evaluations;
# integrating over the rest
# exactly (`imisComplement`), 0.16 (0.48) at 1.4 times
# (scripts/gsm-uncertainty-2026-10/proto_centre.R). A linear term is the
# first order only: it moves the mean, not the widths.
.ctImisVolumeTilt <- function(gradbatch, centre, cov, subspace, rtol, n = 32L) {
  if (!is.function(gradbatch)) return(NULL)
  C <- .ctImisRestFactor(cov, subspace, rtol)
  if (!ncol(C)) return(NULL)
  A <- subspace$A
  E <- matrix(stats::rnorm(n * ncol(C)), n, ncol(C))
  out <- gradbatch(sweep(rbind(0, E, -E) %*% t(C), 2, as.numeric(centre), '+'))
  G <- as.matrix(out$gradient) %*% A
  ok <- is.finite(out$value) & out$value > -1e99 & rowSums(!is.finite(G)) == 0
  both <- which(ok[1L + seq_len(n)] & ok[1L + n + seq_len(n)])
  if (!ok[1L] || length(both) < 2L) return(NULL)
  pairs <- sweep((G[1L + both, , drop = FALSE] + G[1L + n + both, , drop = FALSE]) / 2,
    2, G[1L, ])
  b <- .ctShrunkMean(pairs)
  list(b = b, size = sqrt(sum(b^2)),
    noise = sqrt(sum(apply(pairs, 2, stats::var)) / nrow(pairs)),
    gradients = 2L * n + 1L)
}

# `wrapped`, a density of the whitened `z` (`.ctImisWhitenDensity()`), with
# `b'z` added (`.ctImisVolumeTilt()`): its value, its batch, and its
# gradient. A coreset's end check is handed the values without it, so its
# corrections are differences of the same density.
.ctImisTiltDensity <- function(wrapped, b) {
  tilt <- function(Z) as.numeric(as.matrix(Z) %*% b)
  density <- function(z) as.numeric(wrapped(z))[1L] + sum(z * b)
  batchbase <- attr(wrapped, 'batch')
  if (!is.null(batchbase)) attr(density, 'batch') <- function(Z)
    as.numeric(batchbase(Z)) + tilt(Z)
  gradbase <- attr(wrapped, 'gradbatch')
  if (!is.null(gradbase)) {
    attr(density, 'gradbatch') <- function(Z) {
      r <- gradbase(Z)
      r$value <- as.numeric(r$value) + tilt(Z)
      r$gradient <- sweep(as.matrix(r$gradient), 2, b, '+')
      r
    }
  }
  if (!is.null(attr(wrapped, 'cost'))) attr(density, 'cost') <- attr(wrapped, 'cost')
  attr(density, 'gradvalues') <- attr(wrapped, 'gradvalues')
  finalbase <- attr(wrapped, 'finalize')
  if (!is.null(finalbase)) {
    attr(density, 'finalize') <- function(Z, logp, logw)
      finalbase(Z, logp - tilt(Z), logw)
  }
  density
}

# `imis_is()`'s own result, computed in whitened coordinates, mapped back onto
# the raw parameters. `mean` and `covariance` are recomputed from the mapped
# draws and the run's own final weights with the same `diagis` functions
# `imis_is` used internally -- not transformed analytically -- so this does not
# depend on separately re-deriving how a covariance moves under an affine map;
# it just asks the same weighted moment for the same weights at the mapped
# points. A weighted mean and variance are both affine-equivariant, so the two
# routes agree exactly; recomputing is the one that cannot get the direction of
# a transpose wrong.
.ctImisUnwhitenResult <- function(result, centre, subspace) {
  n <- length(centre)
  raw <- function(Z) if (length(Z)) .ctImisUnwhitenMatrix(Z, centre, subspace) else
    matrix(numeric(0), 0, n)
  result$theta <- raw(result$theta)
  result$full_theta <- raw(result$full_theta)
  haveweights <- length(result$full_weights) > 0
  result$mean <- if (haveweights)
    as.numeric(diagis::weighted_mean(result$full_theta, result$full_weights)) else
    rep(NA_real_, n)
  result$covariance <- if (haveweights)
    diagis::weighted_var(result$full_theta, result$full_weights) else
    matrix(NA_real_, n, n)
  result
}

# `imis_is()`, run in the identified subspace of `cov` when it is rank
# deficient (see `.ctImisSubspace()`) and passed straight through otherwise.
# Returns exactly what `imis_is()` returns -- a drop-in replacement at both of
# its call sites -- with the subspace, if any was used, carried as the
# `'subspace'` attribute rather than a new list field: nothing reads
# `attr(is_res, ...)` today, so this cannot collide with an existing `$name`
# read the way a new list field risks doing under R's partial matching (the
# `$ctstanmodel`/`$ctstanmodelbase` incident is the reason to say this
# explicitly rather than assume it).
#
# Sampling only the identified subspace is what removes the infinite-variance
# weights a flat raw direction produces: measured on the 400-subject fit
# `IS-importance-sampling-2026-09-06.md` is written against, 51,000 evaluations
# that never reached an effective sample of 100 became 2,000 to 4,000 that did,
# and the flat coordinate's reported spread went from 397 to exactly 0 rather
# than from 0 to 397 by accident -- see `.ctImisUnwhitenMatrix()`: a null
# direction has no column in the map at all.
.ctImisRun <- function(lpg, centre, cov, rtol = .ctFlatDirectionRtol(),
  directions = NULL, widths = NULL, complement = FALSE, tilt = TRUE,
  recheck = TRUE, ...) {
  centre <- as.numeric(centre)
  cov <- as.matrix(cov)
  # `directions` confines the sampling to those columns, each one unit of the
  # normal `cov` describes (`.ctOptimNormalCheck()`); the normal stays the
  # answer in the rest, added to every draw and to the covariance. They are
  # weighed with the rest at `centre` and, with `tilt`, the volume its spread
  # adds to first order (`.ctImisVolumeTilt()`), or with `complement` the
  # rest integrated over (`.ctImisJointDensity()`). `widths`,
  # the variances the check measured along them, is where the proposal
  # starts: on a four-dimensional shell it reached an effective sample of 200
  # in 1174 evaluations against the normal's 5789, and as fast elsewhere
  # (scripts/gsm-uncertainty-2026-10/trial_isstart.R).
  subspace <- if (!is.null(directions)) {
    d <- if (length(widths) == ncol(directions)) widths else rep(1, ncol(directions))
    list(V = directions, d = d, A = sweep(directions, 2, sqrt(d), '*'),
      k = ncol(directions))
  } else
    .ctImisSubspace(cov, rtol = rtol)
  if (is.null(subspace)) return(imis_is(lpg, mu_hat = centre, Sigma_hat = cov, ...))
  wrapped <- if (!is.null(directions) && complement)
    .ctImisJointDensity(lpg, centre, cov, subspace, rtol) else
    .ctImisWhitenDensity(lpg, centre, subspace)
  volume <- if (!is.null(directions) && !complement && tilt)
    .ctImisVolumeTilt(attr(lpg, 'gradbatch'), centre, cov, subspace, rtol)
  if (!is.null(volume)) wrapped <- .ctImisTiltDensity(wrapped, volume$b)
  rest <- if (!is.null(directions)) cov - tcrossprod(directions)
  checks <- new.env(parent = emptyenv())
  checks$runs <- 0L
  checks$gradients <- 0L
  checks$accepted <- NULL
  steingrad <- .ctJuliaOr(attr(lpg, 'fullgradbatch'), attr(lpg, 'gradbatch'))
  whitened <- imis_is(wrapped, mu_hat = rep(0, subspace$k),
    Sigma_hat = diag(subspace$k), recheck = if (!is.null(directions) && recheck &&
      is.function(steingrad)) function(Z, w)
        .ctImisSteinRecheck(Z, w, steingrad, centre, cov, rest, subspace, checks), ...)
  result <- .ctImisUnwhitenResult(whitened, centre, subspace)
  # The last check, where it passed the draws the sampler stopped with: the
  # answer's own (`.ctOptimDrawSamples()` checks again otherwise).
  result$stein <- checks$accepted
  result$steinruns <- checks$runs
  result$steingradients <- checks$gradients
  if (!is.null(volume)) {
    result$tilt <- volume[c('size', 'noise', 'gradients')]
    # A density that counts its own cost (a coreset) counted these already.
    if (!is.function(attr(lpg, 'cost'))) result$cost <- result$cost +
      .ctDensityGradientValues(lpg) * volume$gradients
  }
  if (!is.null(directions)) {
    result$theta <- result$theta + ctOptimNormalDraws(rep(0, length(centre)), rest,
      nrow(result$theta))
    result$covariance <- result$covariance + rest
  }
  attr(result, 'subspace') <- subspace
  result
}

# `imis_is()`'s `recheck` for `'checked'`: the Stein check (`.ctSteinCheck()`)
# of the answer the sampler would stop with -- `n` of the sampled directions'
# draws `Z` by their weights `w`, with the normal's draws in the rest (`rest`,
# its covariance) -- and, where it finds a mean off (`.ctSteinOff()`) along
# the sampled directions, a component to go on with: the draws' mean there
# moved by their covariance times the mean gradient, a Newton step for a
# near-normal posterior, and their covariance. NULL to stop. `checks` keeps
# the count, the gradients, and the check that passed.
#
# ESS and Pareto k describe the weights against the proposal; neither sees a
# proposal that misses part of the posterior's bulk, which the gradient at
# the draws does. A mean off only outside the sampled directions -- the rest
# is held at the normal -- is not the sampler's to fix; the check that finds
# it is the answer's, and `.ctOptimDrawSamples()` warns of it.
.ctImisSteinRecheck <- function(Z, w, gradbatch, centre, cov, rest, subspace, checks,
  n = 100L) {
  checks$runs <- checks$runs + 1L
  checks$accepted <- NULL
  w <- w / sum(w)
  idx <- sample.int(nrow(Z), n, replace = TRUE, prob = w)
  X <- .ctImisUnwhitenMatrix(Z[idx, , drop = FALSE], centre, subspace) +
    ctOptimNormalDraws(rep(0, length(centre)), rest, n)
  ess <- 1 / sum(w^2)
  s <- .ctSteinCheck(gradbatch, X, cov, ess = ess, n = n, retain = TRUE)
  if (is.null(s)) return(NULL)
  checks$gradients <- checks$gradients + s$gradients
  kept <- s[setdiff(names(s), c('G', 'X'))]
  if (!length(.ctSteinOff(s)$mean)) {
    checks$accepted <- kept
    return(NULL)
  }
  # The sampled directions' gradient, as the sampler's `z` sees it.
  As <- subspace$A
  Gz <- s$G %*% As
  gbar <- colMeans(Gz)
  se2 <- apply(Gz, 2, stats::var) * (1 / nrow(Gz) + 1 / ess)
  if (stats::pchisq(sum(gbar^2 / pmax(se2, .Machine$double.xmin)), length(gbar),
    lower.tail = FALSE) >= .ctSteinBar$p) {
    checks$accepted <- kept
    return(NULL)
  }
  mz <- colSums(Z * w)
  Sz <- stats::cov.wt(Z, wt = w)$cov
  list(mu = mz + as.numeric(Sz %*% gbar), cov = Sz)
}

# The gradient a density can give `imis_is()`'s profile-path search: its
# `'gradbatch'` attribute, a function of a draws matrix (rows as draws)
# returning list(value, gradient) with one gradient row per draw, or NULL.
# Read from the attribute and never probed for: a density says what it can do
# by its attributes, as `'batch'` does, so the julia route's lpg carries one
# (one bridge call per batch), stan's gets one from `.ctImisPointGradbatch()`,
# and the particle-filter density of `.ctParticleCorrect()` carries none and
# skips the search. Probing would cost a particle filter per call there, and
# put a row in its evaluation record.
.ctImisGradient <- function(parlp) {
  gb <- attr(parlp, 'gradbatch')
  if (is.function(gb)) gb else NULL
}

# A density's values at the rows of a draws matrix, through its `'batch'`
# attribute where it has one (`.ctBackendLpgFunc()`), and otherwise a draw at a
# time, over `cl` when given. A value the model cannot use comes back as a
# finite, negligible -1e100 rather than a NaN in the arithmetic of weights.
.ctImisEvaluator <- function(parlp, cl = NULL) {
  batchlp <- attr(parlp, 'batch')
  function(x) {
    x <- as.matrix(x)
    out <- if (!is.null(batchlp)) as.numeric(batchlp(x)) else
      if (!is.null(cl) && length(cl) > 1) {
        parallel::clusterExport(cl, "x", envir = environment())
        unlist(parallel::parLapply(cl, seq_len(nrow(x)), \(i) parlp(x[i, ])), FALSE)
      } else vapply(seq_len(nrow(x)), \(i) as.numeric(parlp(x[i, ]))[1L], numeric(1))
    out[!is.finite(out)] <- -1e100
    out
  }
}

# A per-point density whose value carries a `'gradient'` attribute -- stan's
# `ctOptimFitLpgFunc()` -- given the `'gradbatch'` attribute `.ctImisGradient()`
# reads, asking one point at a time. So both backends run the same search.
.ctImisPointGradbatch <- function(lpg) {
  attr(lpg, 'gradbatch') <- function(X) {
    X <- as.matrix(X)
    out <- lapply(seq_len(nrow(X)), function(i)
      tryCatch(lpg(X[i, ]), error = function(e) NA_real_))
    grads <- lapply(out, function(o) {
      g <- attr(o, 'gradient')
      if (is.null(g) || length(g) != ncol(X)) rep(NA_real_, ncol(X)) else as.numeric(g)
    })
    list(value = vapply(out, function(o) as.numeric(o)[1L], numeric(1)),
      gradient = matrix(unlist(grads), nrow = nrow(X), byrow = TRUE))
  }
  lpg
}

# A proposal component where `imis_is()`'s draws say the proposal falls short:
# the draw `x` moved by a damped Newton step on the log density, and shaped by
# the curvature there, as optimized population Monte Carlo adapts its
# proposals (Elvira and Chouzenoux 2022, arXiv:2204.06891; Elvira,
# Chouzenoux, Akyildiz and Martino 2023, arXiv:2210.10785).
#
# Why gradients. A round's weights say where the proposal falls short only at
# the few draws that carry weight -- after the first round on a shell, one
# draw in a few hundred -- so a component built from weights alone (IMIS's,
# at the top-weighted draws) copies the spread of the proposal's own draws. A
# gradient says how the density bends at a draw whatever that draw's weight,
# so a component built on it points along a curved ridge from the start.
#
# The curvature is forward differences of the gradient along the axes of the
# starting proposal's whitened coordinates (`L` with `L L'` its covariance):
# `d + 1` gradients, the reason `imis_is()` caps the components a round so
# their gradients cost at most one round's draws. In those coordinates the
# precision is floored at the starting proposal's, `1 / scale^2`, so a flat or
# convex direction gets the starting width rather than an infinite one, and
# the step is at most `maxstep` of the component's own sds. NULL where the
# gradient or curvature is not finite.
.ctImisNewtonComponent <- function(gradfun, x, L, scale, h = 1e-5, maxstep = 3) {
  d <- length(x)
  out <- gradfun(rbind(x, sweep(t(L) * h, 2, x, '+')))
  G <- as.matrix(out$gradient) %*% L
  if (!all(is.finite(G))) return(NULL)
  g0 <- G[1L, ]
  H <- t(sweep(G[-1L, , drop = FALSE], 2, g0)) / h
  e <- eigen(-(H + t(H)) / 2, symmetric = TRUE)
  if (!all(is.finite(e$values))) return(NULL)
  v <- pmax(e$values, 1 / scale^2)
  covariance <- e$vectors %*% (t(e$vectors) / v)
  step <- as.numeric(covariance %*% g0)
  size <- sqrt(sum(step * (e$vectors %*% (v * crossprod(e$vectors, step)))))
  if (size > maxstep) step <- step * maxstep / size
  list(mu = x + as.numeric(L %*% step), cov = L %*% covariance %*% t(L))
}

# The share of the next round's draws each of `imis_is()`'s components gets:
# `birth` of them split among the `length(comp_mu) - K` added this round, and
# the rest among the K before by each one's responsibility for the posterior
# -- the weighted share of the draws carrying `mass` of the weight that it
# accounts for under the deterministic mixture, population Monte Carlo's
# update (Douc, Guillin, Marin and Robert 2007; Cappe, Douc, Guillin, Marin
# and Robert 2008). `counts` are the draws each earlier component has been
# asked for, `dprop` the components' log density.
#
# IMIS (Raftery and Bao) draws each round from that round's new components
# alone, so the starting proposal gets the first round's draws and none
# after. In a few dimensions that tiles a curved shell quickly; in 36, the
# directions 'checked' names on a 266-parameter Laplace fit whose
# population covariance is fitted at twice its rank
# (scripts/gsm-uncertainty-2026-10/scale_model.R), the starting proposal
# alone reached an effective sample of 57 in 1,000 draws where the mixture
# had 4.7, and the rounds ran to 64: every component built from a round's
# top-weighted draws rests on a few of them in 36 dimensions, and draws
# nowhere the posterior is. Kept drawing by its responsibility, a start that
# fits keeps its share and one that does not, as on a shell, loses it. On
# that fit 37 rounds and 6,364 evaluations against 64 and 11,062; on the
# synthetic targets and an 11-direction shell, the same within the spread
# over seeds (scripts/gsm-uncertainty-2026-10/proto_alloc.R).
.ctImisAllocate <- function(samples, w, counts, comp_mu, comp_cov, K, dprop,
  birth = 0.5, mass = 0.999, maxdraws = 2000L) {
  born <- length(comp_mu) - K
  wn <- w / sum(w)
  o <- order(-wn)
  m <- min(length(o), maxdraws, findInterval(mass, cumsum(wn[o])) + 1L)
  sel <- o[seq_len(m)]
  X <- samples[sel, , drop = FALSE]
  lq <- matrix(vapply(seq_len(K), function(k) if (counts[k] > 0)
    log(counts[k]) + dprop(X, comp_mu[[k]], comp_cov[[k]]) else rep(-Inf, m),
    numeric(m)), m)
  rho <- exp(lq - apply(lq, 1, max))
  r <- colSums(rho / rowSums(rho) * wn[sel])
  r <- r / sum(r)
  if (!born) return(r)
  c((1 - birth) * r, rep(birth / born, born))
}

# Each parameter's profile path, walked out on both sides of the mode: at
# `first` and then `rungs` standard errors of the curvature, parameter j is
# held and the others moved to their conditional mode, by Newton steps in the
# complement with the mode's precision block as the metric, from the previous
# rung's point carried on linearly (the regression direction at the first).
# See `imis_is()` for why, and for what is built from the points.
#
# A path stops when its log density has fallen `maxdrop` below the mode's,
# when it cannot be evaluated, or after the first rung if it fell there by
# more than `heavy` of what the curvature predicts (`first^2 / 2`): such a
# path has no tail to follow, and on the models measured that is most of
# them, which is what keeps the search cheap. A path still above `maxdrop` at
# the last rung is reported in `reachesLimit`, as parameter index times side
# (negative for the lower), with the last rung as `limit`: the density there
# has not fallen off that many standard errors out, which is what an
# improper direction looks like. The ladder runs to 96 because a variance
# held up by nothing but its N(0, 1) raw prior was measured 24 standard
# errors out still under the drop limit, proper but long.
#
# Every active path moves one Newton step per iteration, so an iteration is
# one call of `gradfun` for all of them and one or more of `evaluate` for the
# step halving. `which` walks those parameters only (`.ctImproperParameters()`).
.ctImisPaths <- function(gradfun, evaluate, mu, S, first = 3,
  rungs = c(6, 12, 24, 48, 96), maxdrop = 8, steps = 12, tol = 1e-3, heavy = 0.6,
  which = seq_along(mu)) {
  d <- length(mu)
  ladder <- c(first, rungs)
  P <- solve(S)
  se <- sqrt(diag(S))
  # The paths start from the density's own mode, which the point handed in
  # need not be: a Laplace fit whose estimate the quadrature correction moved
  # reports that corrected point, up to a standard error from the mode of the
  # Laplace objective this samples (measured: 0.98 on one parameter of a
  # 40-subject model). Newton steps with the curvature handed in, kept only
  # while they gain.
  lp0 <- evaluate(matrix(mu, 1L))
  ngrad <- 0L
  for (st in 1:8) {
    g <- gradfun(matrix(mu, 1L))
    ngrad <- ngrad + 1L
    gr <- as.numeric(g$gradient)
    if (!is.finite(g$value[1L]) || any(!is.finite(gr))) break
    step <- as.numeric(S %*% gr)
    # the step and three halvings of it, in one batch
    cand <- t(vapply(2^-(0:3), function(a) mu + a * step, numeric(d)))
    if (d == 1L) cand <- matrix(cand, ncol = 1L)
    v <- evaluate(cand)
    best <- which.max(v)
    if (!is.finite(v[best]) || v[best] <= lp0 + tol) break
    mu <- cand[best, ]
    lp0 <- v[best]
  }
  J <- rep(which, each = 2L)
  side <- rep(c(1, -1), length(which))
  np <- length(J)
  chols <- if (d > 1) lapply(seq_len(d), function(j)
    if (j %in% which) chol(P[-j, -j, drop = FALSE])) else NULL
  rung <- rep(1L, np)
  iter <- rep(0L, np)
  active <- rep(TRUE, np)
  history <- replicate(np, list(mu), simplify = FALSE)
  # Where a path's next rung starts: parameter j moved to the rung, and the
  # others carried along the regression direction (the curvature's own
  # guess), extrapolated through the last two points of the path, or left
  # where the last point had them. All are evaluated and the best kept. The
  # curvature's guess alone is not enough: on a 40-subject Laplace model the
  # Hessian at the reported estimate put the start of a variance's first rung
  # 101 log units down, from which no Newton step recovered, where holding
  # the others still was 20 down and the path then found its ridge.
  starts <- function(i) {
    j <- J[i]
    v <- mu[j] + side[i] * ladder[rung[i]] * se[j]
    h <- history[[i]]
    n <- length(h)
    last <- h[[n]]
    cand <- list(last + (v - last[j]) * S[, j] / S[j, j], last)
    if (n >= 2L) {
      b <- h[[n - 1L]]
      cand[[3L]] <- last + (last - b) * (v - last[j]) / (last[j] - b[j])
    }
    out <- do.call(rbind, cand)
    out[, j] <- v
    out
  }
  place <- function(ids) {
    cl <- lapply(ids, starts)
    allc <- do.call(rbind, cl)
    v <- evaluate(allc)
    ncalls <<- ncalls + 1L
    at <- 0L
    for (m in seq_along(ids)) {
      nc <- nrow(cl[[m]])
      X[ids[m], ] <<- cl[[m]][which.max(v[at + seq_len(nc)]), ]
      at <- at + nc
    }
  }
  X <- matrix(rep(mu, each = np), np, d)
  points <- list()
  reaches <- integer(0)
  followed <- integer(0)
  ncalls <- 2L * ngrad
  place(seq_len(np))
  while (any(active)) {
    ids <- which(active)
    g <- gradfun(X[ids, , drop = FALSE])
    ngrad <- ngrad + length(ids)
    ncalls <- ncalls + 1L
    gv <- as.numeric(g$value)
    G <- as.matrix(g$gradient)
    ok <- is.finite(gv) & gv > -1e99 & apply(is.finite(G), 1L, all)
    dy <- matrix(0, length(ids), d)
    if (d > 1L) for (m in which(ok)) {
      j <- J[ids[m]]
      R <- chols[[j]]
      dy[m, -j] <- backsolve(R, forwardsolve(t(R), G[m, -j]))
    }
    newv <- gv
    accepted <- rep(FALSE, length(ids))
    pending <- ok & d > 1L
    a <- rep(1, length(ids))
    for (h in 0:6) {
      if (!any(pending)) break
      pm <- which(pending)
      cand <- X[ids[pm], , drop = FALSE] + a[pm] * dy[pm, , drop = FALSE]
      v <- evaluate(cand)
      ncalls <- ncalls + 1L
      better <- is.finite(v) & v > -1e99 & v >= gv[pm]
      acc <- pm[better]
      if (length(acc)) {
        X[ids[acc], ] <- cand[better, , drop = FALSE]
        newv[acc] <- v[better]
        accepted[acc] <- TRUE
        pending[acc] <- FALSE
      }
      a[pending] <- a[pending] / 2
    }
    advance <- integer(0)
    for (m in seq_along(ids)) {
      i <- ids[m]
      iter[i] <- iter[i] + 1L
      gain <- if (accepted[m]) newv[m] - gv[m] else 0
      if (ok[m] && accepted[m] && gain >= tol && iter[i] < steps) next
      value <- if (accepted[m]) newv[m] else gv[m]
      drop <- lp0 - value
      usable <- is.finite(value) && value > -1e99
      j <- J[i]
      if (usable && drop <= maxdrop) points[[length(points) + 1L]] <- list(j = j,
        side = side[i], rung = ladder[rung[i]], x = X[i, ],
        from = history[[i]][[length(history[[i]])]], drop = drop)
      last <- rung[i] == length(ladder)
      if (usable && drop <= maxdrop && last) reaches <- c(reaches, as.integer(j * side[i]))
      if (!usable || drop > maxdrop || last ||
          (rung[i] == 1L && drop > heavy * first^2 / 2)) {
        active[i] <- FALSE
        next
      }
      followed <- c(followed, j)
      history[[i]][[length(history[[i]]) + 1L]] <- X[i, ]
      rung[i] <- rung[i] + 1L
      iter[i] <- 0L
      advance <- c(advance, i)
    }
    if (length(advance)) place(advance)
  }
  list(points = points, followed = sort(unique(followed)), gradients = ngrad,
    calls = ncalls, reachesLimit = reaches, limit = max(ladder), centre = mu)
}

# `cov` is the proposal covariance as the caller wants it used. A caller that
# has already widened it passes `scaleInit = 1` rather than compounding two
# scalings, as `.ctParticleCorrect()` does.
#' @keywords internal
.ctOptimImisDraws <- function(lpg, centre, cov, finishsamples, remedy,
  nbatch = 1000, target_ess = .ctEssTarget, maxiter = 50,
  scaleInit = .ctImisProposalDefaults('stan')$scaleInit,
  tailScale = .ctImisProposalDefaults('stan')$tailScale,
  df = Inf, verbose = 0, diagPlots = TRUE){

  is_res <- .ctImisRun(lpg, centre = centre, cov = cov,
    cl = NA, n_batch = as.integer(nbatch), target_ess = target_ess,
    max_iter = as.integer(maxiter), scale_init = scaleInit,
    tail_scale = tailScale, df = df,
    finishsamples = as.integer(finishsamples), diag_plots = diagPlots,
    # `verbose > 0`, not TRUE: this printed IMIS iteration progress at
    # `verbose = 0`, so the one argument meant two things across the backends --
    # silence on julia, a page of output on stan.
    verbose = verbose > 0)

  samples <- is_res$theta
  weighted <- !is.null(is_res$covariance) && all(is.finite(is_res$covariance))
  cov_out <- if(weighted) ctOptimSafeCov(is_res$covariance) else
    if(!is.null(samples) && nrow(samples) > 1) ctOptimSafeCov(stats::cov(samples)) else cov
  report <- .ctOptimImisReport(is_res, target_ess, weighted, remedy = remedy)

  list(samples = samples, cov = cov_out, ess = report$ess, k = report$k,
    weighted = weighted, is_res = is_res, subspace = attr(is_res, 'subspace'))
}

ctOptimSafeCov <- function(cov, ridge=1e-8){
  cov <- as.matrix(cov)
  cov <- (cov + t(cov)) / 2
  if(any(!is.finite(cov))) stop('Non-finite covariance values')
  diagnostics <- list(nearPD=FALSE, ridgeApplied=FALSE,
    minEigenOriginal=NA_real_, minEigenFinal=NA_real_, ridge=ridge)
  eig <- try(eigen(cov, symmetric=TRUE), silent=TRUE)
  if('try-error' %in% class(eig)) {
    cov <- as.matrix(Matrix::nearPD(cov, conv.norm.type='F')$mat)
    eig <- eigen(cov, symmetric=TRUE)
    diagnostics$nearPD <- TRUE
  }
  mineig <- min(eig$values)
  diagnostics$minEigenOriginal <- mineig
  if(mineig <= ridge){
    eig$values <- pmax(eig$values, ridge)
    cov <- eig$vectors %*% diag(eig$values, length(eig$values)) %*%
      t(eig$vectors)
    cov <- (cov + t(cov)) / 2
    diagnostics$ridgeApplied <- TRUE
  }
  diagnostics$minEigenFinal <- min(eigen(cov, symmetric=TRUE,
    only.values=TRUE)$values)
  attr(cov, 'ctOptimSafeCov') <- diagnostics
  cov
}

# Invert an information matrix over the subspace the data actually determines,
# leaving the rest alone.
#
# The alternative -- flooring every eigenvalue at a small `ridge` and inverting
# the result -- manufactures a variance of `1/ridge` along each direction that
# carries no information, and that number is a property of the ridge rather
# than of the data. With the default ridge of 1e-8 it is 1e8, a standard error
# of 1e4. Two things then go wrong, and both were measured on a benchmark fit
# (60 subjects x 150 occasions, a population SD with no individual differences
# behind it):
#
#   * The orientation of a null eigenvector is set by rounding error, because
#     the block it spans is numerically zero. It therefore has an arbitrary
#     small component on the *identified* parameters, and 1e8 multiplies that
#     component. Perturbing the information matrix by 1e-12 of its own scale --
#     less than the difference between two runs that reached the same optimum
#     to eight decimal places -- moved the reported standard error of a
#     well-determined drift parameter from 0.019 to 0.24, and a second such
#     perturbation to 0.087. A quantity that moves by an order of magnitude
#     under rounding is not a statement about the data.
#   * Nothing downstream can tell 1e4 from a real standard error, so it flows
#     into the draws, the quantiles and the mean over draws that `popmeans`
#     reports, which is how a fit at the right optimum came to report
#     intervals a hundred times too wide and point estimates that had wandered.
#
# So a direction whose curvature is negligible against the sharpest one is
# projected out instead of floored: the identified subspace is inverted
# exactly, and the null subspace contributes zero rather than 1/ridge. That
# leaves the identified parameters stable under rounding, which is the whole
# point, and it leaves the flat coordinates reported with no spread at all --
# which is why the null directions are recorded and named here, and warned
# about by the caller.
#
# `rtol` is deliberately *not* `.ctBackendIdentifiability()`'s 1e-8, and the
# difference is the point. That one is a judgement about identification and it
# only warns, so a false positive costs a warning. This one acts: a direction
# it drops comes back with no spread at all, which would be a new wrong answer
# for a direction that is weak but real. So it is set by numerical resolution
# instead. A symmetric eigendecomposition resolves eigenvalues to about
# `eps * largest`, so below ~1e-14 of the largest an eigenvalue is inside the
# error bar of zero; 1e-12 leaves two orders of margin above that and ten below
# the identification judgement. Every flat direction measured here sat between
# 1e-18 and 1e-25 of its matrix's largest eigenvalue, so nothing real is near
# this line. A direction between the two tolerances is inverted as usual --
# its variance is genuinely enormous, which is the truth about it -- and
# `.ctBackendIntervalCheck()` is what says so.
# Which flagged directions the likelihood is actually flat along.
#
# The curvature at the estimate is a local quadratic approximation, and on a
# direction the data does not determine it is measuring the wrong thing: the
# eigenvalue there is not a property of the model and the data, it is a
# residue of the transform's own derivative at whatever raw value the
# optimiser happened to stop at. Measured on a two-latent model fitted to
# noise, walking one diffusion correlation out along its flat ray: the log
# likelihood is -207.01897 at every raw value from -6 to -20, while the
# smallest relative eigenvalue falls from 1.6e-08 to 7.1e-16 and then turns
# negative from rounding. Whether that direction was reported as determined
# was therefore decided by where the optimiser stopped on a ray along which
# the likelihood is constant -- two runs of the same fit, one with the
# predicted-gain stopping rule on and one off, gave opposite diagnoses.
#
# So the eigenvalue selects candidates and the likelihood decides. This is the
# profile-likelihood criterion (Raue et al. 2009): a direction is not
# identified when the likelihood does not change along it, and the scale for
# "does not change" is the likelihood-ratio bound, `qchisq(1-alpha, 1) / 2` --
# 1.92 at 95% -- rather than a tolerance on a differentiated approximation.
# That bar is a statistical quantity, invariant to reparameterisation, and
# comparable across models, which no `rtol` on an eigenvalue is. The
# sloppy-model literature (Gutenkunst et al. 2007) is the general reason to
# expect no threshold to work: eigenvalue spectra are typically spread over
# many orders with no gap to cut at.
#
# Deliberately one-sided, and that is the whole of what makes it safe to act
# on. Walking a direction without re-optimising the other parameters is a
# slice, not a profile: if the likelihood stays flat we have *exhibited* a
# curve along which it is constant, which is non-identification and needs no
# further argument; if it rises we have learned nothing, because the flat
# manifold may be curved and a profile would have followed it. So a candidate
# that fails this test is left exactly as it was.
#
# ## Following a curved ridge, and why one side settles it
#
# The straight slice is where the answer used to depend on where the optimiser
# stopped. Measured on `test-stan-julia-parity.R`'s fixture -- six subjects, ten
# population correlations along one ridge -- at five stopping points on the
# same ridge, 4.4e-04 nats apart from first to last: the straight walk's worst
# drop at four raw units was 17.8, 19.9, 5.6, 2.1 and 0.68 nats. The ridge is
# flat throughout -- the optimiser walked six raw units along it for those
# 4.4e-04 -- but it is curved in raw coordinates, so a straight line leaves it,
# and how fast depends on where on it you start.
#
# So a rung that has dropped past the bar is followed back to the ridge before
# it is judged: up to `corrections` Newton steps in the directions the
# curvature does trust, with the Hessian already decomposed and the gradient at
# the rung, each kept only if it improves. The corrected point is still at the
# same displacement along the candidate direction -- the step is orthogonal to
# it -- and it is a point the model evaluated, so the profile at that
# displacement is at least as high. A corrected rung within the bar is
# therefore evidence of the same one-sided kind, and a rung the correction does
# not bring back is refused as before. On the fixture's earliest stopping
# point the four-unit rung's 2.51-nat drop came back to 1.39 in one step.
#
# And a side at a time: one side flat through the whole ladder exhibits a
# curve of constant likelihood running four raw units from the estimate, which
# is conclusive whatever the other side does -- the same reading
# `ctFitProfile()` gives a profile, one flat side being structural
# non-identification. Requiring both sides refused the fixture's earliest
# stopping point, whose ridge runs one way from where it stopped.
#
# ## Candidates
#
#   * curvature below `rtol = 1e-7` of the sharpest direction, ten times the
#     identifiability report's own eigenvalue rule. Because curvature along a
#     flat ray decays with where the optimiser stopped, that rule saw the
#     fixture's ridge at 1.7e-08, 4.1e-09, 1.2e-09, 6.8e-11 and 4.5e-12 over the
#     five stopping points -- above its 1e-8 at the first, so nothing was named
#     there -- while the fixture's first identified direction held at 1.2e-06
#     at every one. 1e-7 sits in that gap. Healthy fits cost nothing: on four
#     fits built as the test fixtures are (test-julia-convergence.R's,
#     test-julia-laplace.R's exact one, a 40-subject nonlinear Laplace fit,
#     and test-backend-summary.R's default one) the smallest relative
#     curvature was 9.6e-05 or more, apart from the last one's own flat
#     direction.
#     What this changes is that the report can now name a direction the
#     eigenvalue rule missed -- it names what the likelihood confirms, see
#     `.ctBackendIdentifiability()` -- and that such a direction leaves the
#     covariance as the rest do.
#     The engine's Newton finish walks the same candidates for a way off them
#     (`_CTSEM_FLAT_CANDIDATE_RTOL`), so change the two together.
#   * with no candidate it returns `NULL` before evaluating anything, so a fit
#     with no flat direction -- the usual fit -- pays nothing and is unchanged.
#
# `lengths` are in raw parameter units, where ctsem's coordinates are
# standardised by construction, and are the same ladder
# engine's flat probe (`_ctsem_flat_probe`) walks for the sibling question ("does anything
# *improve* along here"). `maxdirections` caps the cost on a model with many
# flat directions, where the ones with the least curvature are the ones worth
# asking about.
#
# The change is measured as `abs`, not as a drop. A direction along which the
# likelihood *rises* is not flat -- it is a direction the optimiser has not
# finished with -- and on a far-out flat ray the smallest eigenvalue goes
# negative from rounding, so those arrive here as candidates and must not be
# confirmed.
#
# `progress` is a sink (`.ctBackendProgressSink()`), told each direction as it
# is walked: on the affect pilot 214 evaluations, each a Laplace value with a
# mode search per unit, ran with nothing on the line.
.ctOptimFlatDirectionScreen <- function(info, lpgFunc, est,
  rtol=1e-7, bar=stats::qchisq(0.95, 1) / 2, lengths=c(0.25, 1, 4),
  maxdirections=20L, tolerance=1e-6, corrections=2L, progress=NULL){
  if(is.null(info) || is.null(lpgFunc) || is.null(est)) return(NULL)
  if(!is.function(lpgFunc)) return(NULL)
  info <- as.matrix(info)
  n <- nrow(info)
  if(!n || n != ncol(info) || length(est) != n) return(NULL)
  if(!all(is.finite(info))) return(NULL)
  info <- (info + t(info)) / 2
  eig <- try(eigen(info, symmetric=TRUE), silent=TRUE)
  if('try-error' %in% class(eig)) return(NULL)
  values <- eig$values
  scale <- max(values)
  if(!is.finite(scale) || scale <= 0) return(NULL)
  candidates <- which(values <= rtol * scale)
  if(!length(candidates)) return(NULL)
  # Smallest curvature first, so the cap keeps the directions the question is
  # really about.
  candidates <- candidates[order(values[candidates])]
  if(length(candidates) > maxdirections) candidates <- candidates[seq_len(maxdirections)]
  # The value and, where the caller's function carries one, the gradient: the
  # correction below needs it and the evaluation has already paid for it.
  evaluate <- function(x){
    out <- try(lpgFunc(x), silent=TRUE)
    if('try-error' %in% class(out)) return(list(value=NA_real_, gradient=NULL))
    list(value=suppressWarnings(as.numeric(out)[1L]),
      gradient=attr(out, 'gradient'))
  }
  base <- evaluate(est)$value
  if(!isTRUE(is.finite(base))) return(NULL)
  flat <- rep(FALSE, n)
  change <- rep(NA_real_, n)
  # Counted rather than timed. What this costs is a number of likelihood
  # evaluations, which is the same on any machine and under any load; a wall
  # clock here would measure the box. One for the base point, then up to
  # `length(lengths)` per side per candidate plus the corrections, fewer for
  # every side that leaves the ladder early or settles the question.
  evaluations <- 1L
  # The directions a correction may move in: every one the curvature trusts,
  # which excludes the candidate being walked and every other candidate, whose
  # near-zero curvature would turn a gradient into an enormous step.
  trusted <- values > rtol * scale
  basis <- eig$vectors[, trusted, drop=FALSE]
  curvature <- values[trusted]
  # Newton steps from a rung back towards the ridge, each accepted only if it
  # improves, and no further once the drop is inside the bar.
  correct <- function(point, value, gradient){
    used <- 0L
    for(i in seq_len(corrections)){
      if(!ncol(basis) || base - value < bar) break
      g <- suppressWarnings(as.numeric(gradient))
      if(length(g) != n || !all(is.finite(g))) break
      step <- as.numeric(basis %*% (crossprod(basis, g) / curvature))
      if(!all(is.finite(step)) || !any(step != 0)) break
      moved <- FALSE
      for(alpha in c(1, 0.5, 0.25, 0.125)){
        trial <- evaluate(point + alpha * step)
        used <- used + 1L
        if(isTRUE(is.finite(trial$value)) && trial$value > value){
          point <- point + alpha * step
          value <- trial$value
          gradient <- trial$gradient
          moved <- TRUE
          break
        }
      }
      if(!moved) break
    }
    list(point=point, value=value, evaluations=used)
  }
  # The other half of what these evaluations are worth, and it used to be
  # thrown away. A candidate direction along which the likelihood *rises* says
  # the estimate is not a maximum, and the point that proved it is already paid
  # for -- so it is kept, with its sign, rather than collapsed into the
  # magnitude that decides flatness. `_ctsem_overshot` in the engine asks the
  # same question of a different set of directions (magnitude-ordered
  # coordinate prefixes), so this one can find what that one does not look at.
  gain <- 0
  gainpoint <- NULL
  gaindirection <- NA_integer_
  better <- function(value, point, k){
    if(value - base > gain){
      gain <<- value - base
      gainpoint <<- point
      gaindirection <<- k
    }
  }
  started <- proc.time()[["elapsed"]]
  if(!is.null(progress)) on.exit(progress("", "break"), add=TRUE)
  for(k in candidates){
    if(!is.null(progress)) progress(sprintf(
      "Flat-direction screen, direction %d of %d, %d evaluations | %8s",
      match(k, candidates), length(candidates), evaluations,
      .ctDuration(proc.time()[["elapsed"]] - started)), "update")
    v <- eig$vectors[, k]
    sides <- c(NA_real_, NA_real_)
    for(side in 1:2){
      direction <- c(1, -1)[side]
      worst <- 0
      usable <- TRUE
      # The longest rung first. A side is flat only if every rung is inside
      # the bar, each judged on its own, so the order changes no verdict; and
      # a side that is not flat is refused by its longest rung if by any, so
      # it now costs that rung and its corrections where it cost the shorter
      # rungs first. On the affect pilot's slim model no direction of twenty
      # was settled by its first side, 13.6 evaluations a direction at 39 s
      # each (2 h 49 min).
      for(len in sort(lengths, decreasing=TRUE)){
        trialpoint <- est + direction * len * v
        trial <- evaluate(trialpoint)
        evaluations <- evaluations + 1L
        # A point the model cannot evaluate is not evidence of flatness, so
        # this side says nothing.
        if(!isTRUE(is.finite(trial$value))){
          usable <- FALSE
          break
        }
        value <- trial$value
        better(value, trialpoint, k)
        if(base - value >= bar){
          followed <- correct(trialpoint, value, trial$gradient)
          evaluations <- evaluations + followed$evaluations
          value <- followed$value
          better(value, followed$point, k)
        }
        worst <- max(worst, abs(value - base))
        # Past the bar this side is refused, and no other rung can un-refuse
        # it. Worth the early exit rather than completing the ladder: on the
        # laplace route every one of these is an inner mode solve per subject,
        # and the candidates that are *not* flat are exactly the ones a whole
        # ladder would spend the most on.
        if(worst >= bar) break
      }
      if(!usable) next
      sides[side] <- worst
      # One flat side settles it; see above.
      if(worst < bar) break
    }
    if(all(is.na(sides))) next
    change[k] <- min(sides, na.rm=TRUE)
    flat[k] <- change[k] < bar
  }
  # `gain` is only reported when it is larger than the optimiser's own
  # convergence tolerance: a rise of 1e-12 along a flat direction is the
  # arithmetic, not a better point.
  found <- is.finite(gain) && gain > tolerance && !is.null(gainpoint)
  list(eig=eig, flat=flat, change=change, bar=bar, rtol=rtol,
    candidates=candidates, lengths=lengths, base=base,
    evaluations=evaluations,
    gain=if(found) gain else 0, point=if(found) gainpoint else NULL,
    direction=if(found) gaindirection else NA_integer_)
}

# The relative curvature at or below which a julia fit's covariance leaves a
# direction out: `.ctFlatDirectionRtol()`, or more where a direction the walk
# was asked about (`screen`) has a curvature that says no more than the walk's
# own bar, the log likelihood changing by less than `bar` over the longest of
# `lengths`.
#
# A walk that does not confirm a direction says nothing about it, and the
# curvature then decided alone. Along a direction the data do not determine
# that curvature is noise of either sign. At a point a little off the maximum
# it is the gradient left there times the ridge's bend, and on the Laplace
# route the Hessian's own error. A negative one was left out and a positive one
# inverted, to an sd of a hundred raw units. Measured on two processes with the
# first one's loading free, whose scale trades with its loading, cross effects
# and diffusion along a ridge too bent to walk: over 34 starts, all within
# 4e-6 of one log likelihood, the curvature ran from -2.5e-08 to 1.1e-07 of the
# largest and half the fits inverted it. Two Newton steps further on it was
# 1e-15 of the largest. The draws of those fits ran straight off the ridge, so
# quantities the data do determine lost their intervals too: the second
# process's asymptotic variance had an upper limit of 27,000 where the other
# fits gave 0.81.
#
# Such a direction would have an sd above two raw units, four of which the
# walk found the likelihood does not allow on either side. The curvature's
# normal is wrong along it whatever its sign, and it gets no interval.
#' @keywords internal
.ctOptimNoCurvatureRtol <- function(screen) {
  rtol <- .ctFlatDirectionRtol()
  if (is.null(screen) || is.null(screen[["eig"]])) return(rtol)
  scale <- max(screen[["eig"]]$values)
  if (!is.finite(scale) || scale <= 0) return(rtol)
  said <- 2 * screen[["bar"]] / max(screen[["lengths"]])^2
  max(rtol, min(screen[["rtol"]], said / scale))
}

# The Hessian with its flattest directions' curvature measured at the maximum,
# where at the point it was formed that curvature could be the gradient left
# there.
#
# A direction the data do not determine is a curve in raw coordinates wherever
# parameters trade off: a loading times a scale is a ridge the log likelihood
# is constant along. Along such a curve x(t) the likelihood's second
# derivative is zero, x' H x' + g x'' = 0, so the curvature the Hessian has
# along it is the gradient times the curve's bend, x'' / |x'|^2. It vanishes at
# the maximum and nowhere else. A fit stops with a gradient small enough for
# its objective and no smaller, and a Hessian it kept from an earlier point has
# that point's. On two processes with the first one's loading free (18
# parameters), 8 of 32 fits had it between 1e-7 and 2e-5 of the largest: above
# the 1e-7 at which a direction is walked or left out, so it was inverted, and
# the loading and cross effects came with ordinary intervals. Two Newton steps
# on it was below 1e-8 of the largest.
#
# So the directions asked about are those whose curvature is no larger than
# the gradient where the Hessian was formed (`at`), which is what a bend of one
# per raw unit could make of it. That bounds a scale's trade-off with loadings
# and effects: those have a linear raw scale and the sds about half a raw unit
# to the log, and in those fits the bend was 0.6. None of 26 other models had
# one (scripts/unidentified-direction-missed-2026-12/). Nothing more is done
# where every such curvature is already below the bar the covariance leaves a
# direction out at.
#
# The maximum is approached from `est` by Newton steps in the other directions,
# with the Hessian as it is, and the Hessian times each direction asked about
# measured there by central differences of the gradient. Its products with the
# others are kept with it, because the direction turns between the two points
# and its curvature is what is left after them. That part is taken with the
# others' curvature where the Hessian was formed, so where it is not small the
# turned directions are measured once more. The estimate does not move.
#
# `gradbatch` gives the gradients at the rows of a matrix
# (`.ctBackendLpgFunc()`). Returns NULL where there is nothing to ask or an
# evaluation failed, and otherwise the Hessian, how many directions were
# measured and the gradients it took.
.ctOptimHessianAtMaximum <- function(hessian, at, est, gradbatch,
  newton = 3L, passes = 3L, step = 1e-4, maxdirections = 20L) {
  if (is.null(hessian) || !is.function(gradbatch) || !all(is.finite(hessian)))
    return(NULL)
  gradients <- 0L
  gradient <- function(X) {
    gradients <<- gradients + nrow(X)
    t(as.matrix(gradbatch(X)$gradient))
  }
  size <- function(v) sqrt(sum(v^2))
  flattest <- function(info) {
    e <- eigen(info, symmetric = TRUE)
    asked <- which(e$values <= left)
    list(values = e$values, vectors = e$vectors,
      asked = asked[order(e$values[asked])][seq_len(min(length(asked), maxdirections))],
      rest = which(e$values > left))
  }
  info <- -(hessian + t(hessian)) / 2
  left <- size(gradient(rbind(as.numeric(at))))
  if (!is.finite(left)) return(NULL)
  e <- flattest(info)
  screen <- lapply(formals(.ctOptimFlatDirectionScreen)[c('rtol', 'bar', 'lengths')], eval)
  bar <- .ctOptimNoCurvatureRtol(c(list(eig = e), screen)) * max(e$values)
  if (!any(e$values[e$asked] > bar) || !length(e$rest)) return(NULL)
  x <- as.numeric(est)
  g <- gradient(rbind(x))
  for (i in seq_len(newton)) {
    V <- e$vectors[, e$rest, drop = FALSE]
    trial <- x + as.numeric(V %*% (crossprod(V, g) / e$values[e$rest]))
    moved <- gradient(rbind(trial))
    if (!isTRUE(size(moved) < size(g) / 2)) break
    x <- trial
    g <- moved
  }
  for (pass in seq_len(passes)) {
    C <- e$vectors[, e$asked, drop = FALSE]
    h <- step / apply(abs(C) / pmax(1, abs(x)), 2, max)
    k <- ncol(C)
    G <- gradient(t(cbind(x + t(t(C) * h), x - t(t(C) * h))))
    W <- t(t(G[, k + seq_len(k), drop = FALSE] - G[, seq_len(k), drop = FALSE]) / (2 * h))
    if (!all(is.finite(W))) return(NULL)
    # The curvature the directions share with the others, that is what they
    # lose by turning.
    V <- e$vectors[, e$rest, drop = FALSE]
    across <- crossprod(V, W)
    turned <- colSums(across^2 / e$values[e$rest])
    own <- crossprod(C, W)
    info <- info - C %*% (t(C) * e$values[e$asked]) + W %*% t(C) + C %*% t(W) -
      C %*% ((own + t(own)) / 2) %*% t(C)
    info <- (info + t(info)) / 2
    if (max(turned) <= bar) break
    e <- flattest(info)
    if (!length(e$asked) || !length(e$rest)) break
  }
  out <- -info
  dimnames(out) <- dimnames(hessian)
  list(hessian = out, directions = k, gradients = gradients)
}

# The Hessian a fit keeps and the measurement of its flattest directions at
# the maximum (`.ctOptimHessianAtMaximum()`), where the Hessian may have been
# formed at another point, `at`.
#
# The measurement is the Hessian's products along the directions asked about,
# taken at the estimate and written into the matrix. Everything else in the
# matrix stays as it was formed, and is taken to hold at the estimate too,
# which is what keeping a Hessian over `hessianreuse` assumes. Where it does
# not, the matrix is of two points and can curve upward where neither point's
# Hessian does: a direction's product at the estimate reaches into the other
# directions by more than their curvature at the other point allows a maximum.
# On the affect pilot one person's term had a rise 0.002 wide at the estimate,
# with four times its curvature 0.08 away where the Hessian was formed. Three
# passes took a Hessian with no upward direction to one curving upward by
# 61,289, where gradients along that direction gave -154,600, and the fit said
# its estimate was no maximum
# (review/LAPLACE-two-pilot-fits-apart-in-flat-valley-units-maxima-not-found-2026-12-29.md).
#
# A matrix curved upward past a flat direction describes its own point only
# (`.ctBackendSaddleCurvature()`, the engine's `_ctsem_hessian_kept`), and one
# measured at two has none. So where the measurement leaves a Hessian of
# another point a saddle's, the Hessian is formed at the estimate (`form`, a
# function returning it or NULL) and measured there, where its upward
# directions are the objective's.
#
# Returns the Hessian as formed (`formed`) and where (`at`), the measurement
# (`atmaximum`, NULL where there was nothing to ask, with the gradients of a
# measurement set aside counted in), and whether the Hessian was formed again
# (`formedagain`). Where it could not be, the kept one stands unmeasured.
.ctOptimHessianMeasured <- function(formed, at, est, gradbatch, form) {
  measured <- .ctOptimHessianAtMaximum(formed, at = at, est = est,
    gradbatch = gradbatch)
  out <- list(formed = formed, at = at, atmaximum = measured, formedagain = FALSE)
  elsewhere <- !isTRUE(all.equal(as.numeric(at), as.numeric(est), tolerance = 0))
  if (is.null(measured) || !elsewhere ||
      !.ctBackendSaddleCurvature(measured$hessian)) return(out)
  out$atmaximum <- NULL
  again <- form()
  if (!is.matrix(again) || !identical(dim(again), dim(formed)) ||
      !all(is.finite(again))) return(out)
  remeasured <- .ctOptimHessianAtMaximum(again, at = est, est = est,
    gradbatch = gradbatch)
  if (!is.null(remeasured))
    remeasured$gradients <- remeasured$gradients + measured$gradients
  list(formed = again, at = as.numeric(est), atmaximum = remeasured,
    formedagain = TRUE)
}

# A width, for sampling, along each direction a covariance gives none: the
# routes that draw (`'checked'`, `'is'`) pass this to `ctOptimCovFromHessian()`
# as `widen`, and the covariance they draw from is the projected one with these
# widths added along the dropped directions.
#
# The projection is right for standard errors and wrong for draws. A direction
# without curvature has none at the estimate, which is not the same as having
# no posterior spread: at a shell's radial mode every free tangent has exactly
# zero curvature (f'(r*) / r*), rounding decides which come out negative and are
# projected out, and the normal then has zero variance along them. Nothing
# explores such a direction -- the check's draws, the sampler's proposal, the
# weights, which cannot correct what the proposal never covers. On a rotated
# cylinder (a shell the data partly orient), 'checked' reported sds 0.79 of the
# truth along it; given the width measured here, 0.98
# (scripts/gsm-uncertainty-2026-10/, review/UNCERTAINTY-charts-beyond-shells-
# 2026-10-21.md).
#
# The width is how far the log density goes before falling by half a unit,
# each side, along the direction: a sd for a normal, and for a curved ridge the
# scale on which it leaves the straight line, which the check then tests and
# the sampler corrects. A direction is left without width where it says
# nothing: one the screen measured flat (`flat`, its vectors), or one along
# which the density has not fallen half a unit within `longest` raw units on
# either side -- the screen's own reading, one flat side settling it. So an
# individually varying parameter with no individual differences behind it
# stays held, as `.ctImisRun()` holds it.
#
# Halving or doubling from one raw unit to bracket the half-unit fall, then
# `bisections` geometric bisections: about 15 evaluations a side. At most
# `maxdirections` directions, the flattest first.
.ctOptimZeroWidth <- function(cov, lpgFunc, est, flat = NULL, rtol = 1e-10,
  target = 0.5, longest = 4, bisections = 5L, maxdirections = 20L) {
  if (is.null(lpgFunc) || !is.function(lpgFunc) || is.null(est)) return(NULL)
  cov <- (cov + t(cov)) / 2
  e <- try(.ctEigenSym(cov), silent = TRUE)
  if ('try-error' %in% class(e) || !length(e$values)) return(NULL)
  top <- max(e$values)
  if (!is.finite(top) || top <= 0) return(NULL)
  null <- e$values <= rtol * top
  if (!any(null)) return(NULL)
  N <- e$vectors[, null, drop = FALSE]
  if (!is.null(flat) && NCOL(flat)) {
    flat <- as.matrix(flat)
    N <- N - flat %*% crossprod(flat, N)
    sv <- svd(N)
    N <- sv$u[, sv$d > 0.5, drop = FALSE]
  }
  if (!ncol(N)) return(NULL)
  if (ncol(N) > maxdirections) N <- N[, seq_len(maxdirections), drop = FALSE]
  value <- function(x) {
    out <- try(lpgFunc(x), silent = TRUE)
    if ('try-error' %in% class(out)) return(NA_real_)
    suppressWarnings(as.numeric(out)[1L])
  }
  base <- value(est)
  evaluations <- 1L
  if (!isTRUE(is.finite(base))) return(NULL)
  fall <- function(v, d) {
    evaluations <<- evaluations + 1L
    x <- value(est + d * v)
    if (!isTRUE(is.finite(x)) || x < -1e99) Inf else base - x
  }
  side <- function(v) {
    d <- 1
    f <- fall(v, d)
    if (f > target) {
      hi <- d
      repeat {
        d <- d / 2
        if (d < 1e-8) return(hi)
        if (fall(v, d) <= target) break
        hi <- d
      }
      lo <- d
    } else {
      lo <- d
      repeat {
        d <- 2 * d
        if (d > longest) return(NA_real_)
        if (fall(v, d) > target) break
        lo <- d
      }
      hi <- d
    }
    for (i in seq_len(bisections)) {
      mid <- sqrt(lo * hi)
      if (fall(v, mid) > target) hi <- mid else lo <- mid
    }
    sqrt(lo * hi)
  }
  widths <- vapply(seq_len(ncol(N)), function(j) {
    up <- side(N[, j])
    down <- if (is.finite(up)) side(-N[, j]) else NA_real_
    (up + down) / 2
  }, numeric(1))
  keep <- is.finite(widths) & widths > 0
  if (!any(keep)) return(list(cov = cov, directions = N[, 0L, drop = FALSE],
    widths = numeric(), evaluations = evaluations))
  D <- N[, keep, drop = FALSE]
  widened <- cov + D %*% (t(D) * widths[keep]^2)
  list(cov = (widened + t(widened)) / 2, directions = D, widths = widths[keep],
    evaluations = evaluations)
}

#
# `eig` and `flat` come from `.ctOptimFlatDirectionScreen()` when the caller
# ran it: the decomposition so it is not taken twice, and a mask of directions
# the likelihood was measured to be flat along. `flat` can only *remove*
# directions from the kept subspace, never add one, so with it absent or all
# FALSE this is exactly the eigenvalue rule it has always been.
.ctOptimIdentifiedInverse <- function(info, rtol=.ctFlatDirectionRtol(),
  eig=NULL, flat=NULL){
  info <- (info + t(info)) / 2
  if(is.null(eig)) eig <- try(eigen(info, symmetric=TRUE), silent=TRUE)
  if('try-error' %in% class(eig)) return(NULL)
  values <- eig$values
  scale <- max(values)
  if(!is.finite(scale) || scale <= 0) return(NULL)
  threshold <- rtol * scale
  keep <- values > threshold
  if(!is.null(flat) && length(flat) == length(keep)) keep <- keep & !flat
  if(!any(keep)) return(NULL)
  vectors <- eig$vectors[, keep, drop=FALSE]
  cov <- vectors %*% (t(vectors) / values[keep])
  cov <- (cov + t(cov)) / 2
  if(any(!is.finite(cov))) return(NULL)
  # How much of each coordinate the projection took away, which is the number
  # that says whether its reported spread means anything: a coordinate with a
  # large share of the dropped subspace has an infinite asymptotic variance,
  # and the covariance built here reports it as almost none. Free from the
  # decomposition already taken, basis-invariant where any single
  # eigenvector's loading is not, and the same quantity
  # `.ctBackendIntervalCheck()` reads -- see the comment there for the fit this
  # was measured on.
  nullvectors <- eig$vectors[, !keep, drop=FALSE]
  mass <- if(ncol(nullvectors)) rowSums(nullvectors^2) else rep(0, nrow(info))
  # Which parameters the dropped directions involve: those with a share of
  # them at `.ctNullMassBar()`, the rule `.ctBackendIdentifiability()` and the
  # interval check name parameters by. It was a loading of 0.25 on any one
  # dropped direction, which named fewer and depended on the basis.
  loaded <- which(mass >= .ctNullMassBar())
  list(cov=cov, nnull=sum(!keep), nullEigenvalues=values[!keep],
    nullParameters=loaded, nullMass=mass, nullVectors=nullvectors,
    threshold=threshold)
}

ctOptimCovFromHessian <- function(hess, ridge=1e-8, rtol=.ctFlatDirectionRtol(), warn=TRUE,
  context='Hessian', screen=NULL, widen=NULL){
  # No repair below can use a missing entry: each ended in the generic
  # failure at the bottom, which named nothing.
  bad <- which(colSums(!is.finite(hess)) > 0)
  if (length(bad)) {
    labels <- if (!is.null(colnames(hess))) colnames(hess)[bad] else bad
    stop('The ', context, ' has missing or infinite entries for ', length(bad),
      ' parameter', if (length(bad) > 1L) 's', ' (',
      paste(utils::head(labels, 10L), collapse=', '),
      if (length(bad) > 10L) paste0(' and ', length(bad) - 10L, ' more'),
      '), so no covariance can be formed from it.', call.=FALSE)
  }
  hess <- (hess + t(hess)) / 2
  info <- -hess
  infoEig <- try(eigen(info, symmetric=TRUE, only.values=TRUE), silent=TRUE)
  minInfoEig <- if('try-error' %in% class(infoEig)) NA_real_ else
    min(infoEig$values)
  # The largest as well, because the smallest on its own says nothing. A
  # minimum of -7e-11 is rounding when the largest is 2.6e4 and a real rank
  # deficiency when the largest is 1e-9, and the repair warning below could not
  # tell those apart: it reported a magnitude with no scale to read it against.
  # A warning that fires identically on both is one people learn to ignore,
  # which is the worst outcome, because the text is the same when it mattered.
  maxInfoEig <- if('try-error' %in% class(infoEig)) NA_real_ else
    max(infoEig$values)
  infoEigenRatio <- if(is.finite(maxInfoEig) && maxInfoEig > 0 &&
      is.finite(minInfoEig)) abs(minInfoEig) / maxInfoEig else NA_real_
  covOk <- function(x){
    if('try-error' %in% class(x) || any(!is.finite(x))) return(FALSE)
    cholcheck <- try(suppressWarnings(chol((x + t(x)) / 2)), silent=TRUE)
    !'try-error' %in% class(cholcheck)
  }
  nearPDCov <- function(x){
    out <- try(Matrix::nearPD((x + t(x)) / 2, conv.norm.type='F',
        base.matrix=TRUE)$mat, silent=TRUE)
    if('try-error' %in% class(out)) return(out)
    (out + t(out)) / 2
  }
  repairSteps <- character()
  rawSolveSucceeded <- FALSE
  rawCholSucceeded <- FALSE
  usedNearPD <- FALSE
  usedNullProjection <- FALSE
  nullDirections <- 0L
  nullEigenvalues <- numeric()
  nullParameters <- integer()
  nullMass <- numeric()
  nullVectors <- NULL
  usedGinv <- FALSE
  infoNearPD <- FALSE
  covNearPD <- FALSE
  covRidgeApplied <- FALSE
  covReady <- FALSE
  minInfoEigenFinal <- minInfoEig
  minCovEigenOriginal <- NA_real_
  minCovEigenFinal <- NA_real_

  # Decided before `solve()` is tried, not after it fails.
  #
  # Whether a matrix with a numerically zero eigenvalue makes LAPACK's `solve`
  # give up or merely return an enormous inverse is settled by rounding -- the
  # same rounding that orients the null eigenvector -- so a repair reached only
  # on failure is reached only some of the time. That is the coin flip behind
  # the two runs this was found from: same data, same starting values, the same
  # optimum to eight decimal places, and intervals differing by a factor of a
  # hundred, because one of them fell into this branch and the other did not.
  nullPresent <- is.finite(minInfoEig) && is.finite(maxInfoEig) &&
    maxInfoEig > 0 && minInfoEig <= rtol * maxInfoEig
  # And the same decision on measured rather than approximated evidence. A
  # direction the likelihood is flat along has to be projected out whether or
  # not its eigenvalue has underflowed yet, for the reason the paragraph above
  # gives about `solve()`: otherwise which answer a reader gets is settled by
  # where the optimiser stopped along that direction rather than by the data.
  # See `.ctOptimFlatDirectionScreen()`.
  profileFlat <- if(is.null(screen$flat)) 0L else sum(screen$flat)
  if(profileFlat > 0L) {
    nullPresent <- TRUE
    repairSteps <- c(repairSteps, paste0(profileFlat,
      ' direction(s) measured flat in the likelihood, within ',
      signif(screen$bar, 3), ' log units over displacements of ',
      paste(signif(screen$lengths, 3), collapse='/')))
  }

  rawcov <- if(nullPresent) {
    repairSteps <- c(repairSteps, paste0(
      'solve(-hessian) not attempted: smallest eigenvalue is ',
      signif(infoEigenRatio, 3), ' of the largest'))
    structure('skipped', class='try-error')
  } else try(suppressWarnings(solve(info)), silent=TRUE)
  rawSolveSucceeded <- !'try-error' %in% class(rawcov) &&
    all(is.finite(rawcov))
  if(rawSolveSucceeded) {
    rawcov <- (rawcov + t(rawcov)) / 2
    minCovEigenOriginal <- min(eigen(rawcov, symmetric=TRUE,
      only.values=TRUE)$values)
    rawCholSucceeded <- covOk(rawcov)
    if(rawCholSucceeded) {
      cov <- rawcov
      minCovEigenFinal <- minCovEigenOriginal
      diagnostics <- list(context=context, ridge=ridge,
        method='solve', minInfoEigenOriginal=minInfoEig,
        rawSolveSucceeded=rawSolveSucceeded,
        rawCholSucceeded=rawCholSucceeded,
        infoNearPD=FALSE, usedNullProjection=FALSE,
        nullDirections=0L, nullEigenvalues=numeric(),
        nullParameters=integer(), nullMass=numeric(),
        minInfoEigenFinal=minInfoEigenFinal,
        usedNearPD=FALSE, usedGinv=FALSE,
        covNearPD=FALSE, covRidgeApplied=FALSE,
        minCovEigenOriginal=minCovEigenOriginal,
        minCovEigenFinal=minCovEigenFinal, repairSteps=repairSteps)
      attr(cov, 'ctOptimCovFromHessian') <- diagnostics
      return(cov)
    }
    repairSteps <- c(repairSteps,
      'solve(-hessian) succeeded but covariance was not positive definite')
    npdcov <- nearPDCov(rawcov)
    if(covOk(npdcov)) {
      cov <- npdcov
      covReady <- TRUE
      usedNearPD <- TRUE
      covNearPD <- TRUE
      minCovEigenFinal <- min(eigen(cov, symmetric=TRUE,
        only.values=TRUE)$values)
      repairSteps <- c(repairSteps, 'nearPD applied to solved covariance')
    }
  } else if(!nullPresent) {
    repairSteps <- c(repairSteps, 'solve(-hessian) failed')
  }

  if(!covReady) {
    # See `.ctOptimIdentifiedInverse()`. This used to floor the information
    # eigenvalues at `ridge` and invert, which put 1/ridge along every
    # direction the data does not determine and leaked it into the ones it
    # does. `covOk()` is deliberately not the test here: the projected
    # covariance is singular by construction -- that is what it is for -- so
    # `chol()` cannot succeed on it and asking would send every such matrix to
    # the generalized inverse below.
    projected <- .ctOptimIdentifiedInverse(info, rtol=rtol,
      eig=screen$eig, flat=screen$flat)
    if(!is.null(projected)) {
      cov <- projected$cov
      covReady <- TRUE
      usedNullProjection <- TRUE
      nullDirections <- projected$nnull
      nullEigenvalues <- projected$nullEigenvalues
      nullParameters <- projected$nullParameters
      nullMass <- projected$nullMass
      nullVectors <- projected$nullVectors
      minInfoEigenFinal <- projected$threshold
      minCovEigenFinal <- min(eigen(cov, symmetric=TRUE,
        only.values=TRUE)$values)
      repairSteps <- c(repairSteps, paste0(nullDirections,
        ' direction(s) with no curvature were projected out before inversion'))
    } else {
      repairSteps <- c(repairSteps,
        'the information matrix has no direction with positive curvature')
    }
  }
  
  if(!covReady) {
    usedGinv <- TRUE
    ginvcov <- try(MASS::ginv(info), silent=TRUE)
    if(!'try-error' %in% class(ginvcov)) ginvcov <- (ginvcov + t(ginvcov)) / 2
    if(covOk(ginvcov)) {
      cov <- ginvcov
      covReady <- TRUE
      minCovEigenFinal <- min(eigen(cov, symmetric=TRUE,
        only.values=TRUE)$values)
      repairSteps <- c(repairSteps, 'MASS::ginv(-hessian) used')
    } else {
      npdcov <- if('try-error' %in% class(ginvcov)) ginvcov else
        nearPDCov(ginvcov)
      if(!covOk(npdcov)) {
        if('try-error' %in% class(ginvcov)) {
          stop('Could not construct covariance from Hessian using solve, ridge repair, or generalized inverse.',
            call.=FALSE)
        }
        npdcov <- ctOptimSafeCov(ginvcov, ridge=ridge)
        covRidgeApplied <- isTRUE(attr(npdcov, 'ctOptimSafeCov')$ridgeApplied)
      }
      cov <- npdcov
      covReady <- TRUE
      covNearPD <- TRUE
      minCovEigenFinal <- min(eigen(cov, symmetric=TRUE,
        only.values=TRUE)$values)
      repairSteps <- c(repairSteps,
        'MASS::ginv(-hessian) used with covariance positive-definite cleanup')
    }
  }
  
  if(is.na(minCovEigenOriginal) && covReady) {
    minCovEigenOriginal <- min(eigen((cov + t(cov)) / 2, symmetric=TRUE,
      only.values=TRUE)$values)
  }
  diagnostics <- list(context=context, ridge=ridge,
    minInfoEigenOriginal=minInfoEig,
    maxInfoEigenOriginal=maxInfoEig,
    infoEigenRatio=infoEigenRatio,
    # `sqrt(eps)` is where a symmetric eigendecomposition stops being able to
    # tell a small eigenvalue from zero, so below it the repair is arithmetic
    # rather than a statement about the model.
    #
    # The sign is half the test, and leaving it out was wrong. Rounding error
    # takes an eigenvalue that should be positive and makes it slightly
    # *negative*; it does not make it exactly zero. So a zero -- or a positive
    # value small enough to have needed the ridge -- is a genuinely singular
    # direction, which is the most serious case rather than the least, and the
    # ratio test alone classified it as negligible. `-diag(c(1, 0))` is the
    # minimal example, and it stopped warning.
    infoRepairNegligible=is.finite(infoEigenRatio) && minInfoEig < 0 &&
      infoEigenRatio < sqrt(.Machine$double.eps),
    rawSolveSucceeded=rawSolveSucceeded,
    rawCholSucceeded=rawCholSucceeded,
    infoNearPD=infoNearPD,
    usedNullProjection=usedNullProjection,
    # The directions the data does not determine: how many, how flat, and which
    # parameters carry them. Reported rather than repaired away, because a
    # covariance that is silently missing a dimension is the thing this used to
    # hide behind a fabricated 1e4 standard error.
    nullDirections=nullDirections,
    nullEigenvalues=nullEigenvalues,
    nullParameters=nullParameters,
    # Per coordinate, so a caller can ask which reported spreads the
    # projection removed rather than only how many directions it dropped, and
    # the directions, which say it of a quantity computed from several
    # coordinates (`.ctBackendNoWidthValues()`).
    nullMass=nullMass,
    nullVectors=nullVectors,
    # How many of those directions were dropped because the likelihood was
    # measured flat along them rather than because their eigenvalue had
    # underflowed, and by how much the likelihood moved when they were walked.
    # Separated because they are different evidence: the first is a statement
    # about the data, the second about arithmetic.
    profileFlatDirections=profileFlat,
    profileChange=if(is.null(screen$flat)) numeric() else
      screen$change[screen$flat],
    profileBar=if(is.null(screen)) NA_real_ else screen$bar,
    minInfoEigenFinal=minInfoEigenFinal,
    usedNearPD=usedNearPD,
    usedGinv=usedGinv,
    covNearPD=covNearPD,
    covRidgeApplied=covRidgeApplied,
    minCovEigenOriginal=minCovEigenOriginal,
    minCovEigenFinal=minCovEigenFinal,
    method=if(usedGinv) 'ginv' else if(usedNullProjection) 'nullprojection'
      else if(usedNearPD) 'nearPD_cov' else 'solve',
    repairSteps=repairSteps)
  # For a route that draws, the directions the projection left without width
  # get one (`.ctOptimZeroWidth()`); the diagnostics keep describing the
  # projection, which is what the identifiability report and the interval check
  # read, and say which directions were widened and by how much.
  widened <- if(is.function(widen) && isTRUE(usedNullProjection)) widen(cov) else NULL
  heldMass <- nullMass
  if(!is.null(widened) && length(widened$widths)) {
    cov <- widened$cov
    eW <- eigen(cov, symmetric=TRUE)
    held <- eW$values <= 1e-10 * max(eW$values)
    heldVectors <- eW$vectors[, held, drop=FALSE]
    heldMass <- rowSums(heldVectors^2)
    diagnostics$widened <- list(n=length(widened$widths), widths=widened$widths,
      directions=widened$directions, evaluations=widened$evaluations)
    # Per coordinate, as `nullMass`, but of the directions still held at no
    # width: what the intervals of the routes that drew from this have no
    # spread along (`.ctBackendHeldMass()`).
    diagnostics$heldMass <- heldMass
    diagnostics$heldVectors <- heldVectors
    repairSteps <- c(repairSteps, paste0(length(widened$widths),
      ' of them given, for sampling, the width the log density falls half a ',
      'unit over along them'))
    diagnostics$repairSteps <- repairSteps
  }
  attr(cov, 'ctOptimCovFromHessian') <- diagnostics
  # `repairSteps` is the audit trail and goes out whole on the diagnostics; the
  # warning gets one sentence per fact. Three of those steps describe the null
  # projection from three angles -- solve was skipped, directions were dropped,
  # they have no spread -- and printing all three spent most of a warning
  # saying one thing. R truncates a warning at `getOption('warning.length')`,
  # 1000 bytes by default, so the length was not merely untidy: the tail of
  # this warning and of the identifiability one was being cut off mid-word.
  issues <- if(isTRUE(diagnostics$usedNullProjection)) {
    repairSteps[!grepl('^solve\\(-hessian\\) not attempted', repairSteps) &
      !grepl('projected out before inversion$', repairSteps)]
  } else repairSteps
  if(isTRUE(diagnostics$infoNearPD)) issues <- c(issues,
    'nearPD was needed for the information matrix')
  if(isTRUE(diagnostics$usedNullProjection)) issues <- c(issues,
    paste0(nullDirections, ' direction(s) with no curvature left out of the',
      ' inversion',
      if(is.finite(infoEigenRatio))
        paste0(' (smallest eigenvalue ', signif(infoEigenRatio, 3),
          ' of the largest)') else '',
      # Widened directions have a width to draw from, measured along the
      # likelihood rather than read off the curvature, and are not the ones
      # whose reported sd is the projection.
      if(!is.null(diagnostics$widened)) paste0(', ', diagnostics$widened$n,
        ' of them given a width for sampling from how far the log density ',
        'extends along them') else '',
      # The count of *parameters* as well as of directions, because that is the
      # number a reader is about to be misled by. A parameter lying along a
      # dropped direction has an infinite variance and is given a small
      # reported one, which reads as precision rather than as a gap. See
      # `.ctBackendIntervalCheck()`, which names them on a julia fit.
      if(sum(heldMass >= .ctNullMassBar()) > 0) paste0(', and ',
        sum(heldMass >= .ctNullMassBar()),
        ' parameter(s) along them whose reported sd is that projection rather',
        ' than a small width') else ''))
  if(isTRUE(diagnostics$usedGinv)) issues <- c(issues,
    'MASS::ginv() was used')
  if(isTRUE(diagnostics$covNearPD) || isTRUE(diagnostics$covRidgeApplied)) {
    issues <- c(issues,
      'the resulting covariance required positive-definite cleanup')
  }
  if(warn && length(issues) > 0) {
    # Graded. A repair that floored an eigenvalue indistinguishable from zero is
    # arithmetic, and is reported as such; one that floored a substantively
    # negative or tiny eigenvalue is a statement about what the data can
    # determine, and keeps the warning. Making that distinction is the point --
    # the same text for both is what taught people to ignore it, and the cases
    # it currently conflates are genuinely different. A near-integrated trend
    # process *should* warn here.
    #
    # `usedNullProjection` is excluded from the quiet branch on purpose. A
    # direction that had to be left out of the inversion is a statement about
    # what the data determines whatever the sign of the smallest eigenvalue
    # was, and the parameters carrying it have no reported spread at all.
    if(isTRUE(diagnostics$infoRepairNegligible) &&
        !isTRUE(diagnostics$usedNullProjection) &&
        !isTRUE(diagnostics$usedGinv) && !isTRUE(diagnostics$infoNearPD)) {
      # Deliberately not "arithmetic, not a statement about the model", which
      # is what this said and could not support. A smallest eigenvalue of
      # -1e-12 relative to the largest is what rounding does to a
      # positive-definite matrix, and it is *also* what rounding does to a
      # genuinely singular one -- the two are indistinguishable from this
      # number alone. Usually the first, so a message rather than a warning;
      # never certainly the first, so it says which is which is checkable
      # elsewhere rather than pronouncing.
      message(context, ' covariance: the information matrix needed a numerical ',
        'nudge before inversion (smallest eigenvalue ',
        signif(minInfoEig, 3), ', ', signif(infoEigenRatio, 3),
        ' of the largest, which is indistinguishable from zero at machine ',
        'precision). Usually rounding rather than a flat direction, but the ',
        'two look the same at this magnitude; fit$identifiability names the ',
        'parameters if it is the latter.')
    } else {
      # Classed, so that a julia fit can hold it to its closing summary
      # (`.ctBackendFitWarnings()`), where the identifiability warning usually
      # says the same thing in terms a reader can act on.
      warning(warningCondition(paste0(context,
        ' covariance from Hessian required numerical repair: ',
        paste(issues, collapse='; '),
        if(is.finite(infoEigenRatio) &&
            infoEigenRatio >= sqrt(.Machine$double.eps))
          paste0('. The smallest eigenvalue is ', signif(infoEigenRatio, 3),
            ' of the largest, too large to be rounding: some direction of this ',
            'model is close to unidentified and the standard errors along it ',
            'are not trustworthy') else ''),
        class = 'ctsemCovarianceRepair'))
    }
  }
  cov
}

ctOptimNormalDraws <- function(mean, cov, n, df=Inf){
  cov <- ctOptimSafeCov(cov)
  z <- matrix(stats::rnorm(n * length(mean)), nrow=n)
  draws <- z %*% chol(cov)
  if(is.finite(df)){
    draws <- draws / sqrt(stats::rchisq(n, df=df) / df)
  }
  sweep(draws, 2, mean, '+')
}

ctOptimScoreMatrix <- function(standata, sm, est, cores=1, scores=NULL){
  if(!is.null(scores)) return(scores)
  scorecalc(standata=standata, est=est, stanmodel=sm,
    subjectsonly=ctOptimNSubjects(standata) >= 2,
    returnsubjectlist=FALSE,
    cores=cores)
}

ctOptimNSubjects <- function(standata){
  nsubjects <- suppressWarnings(as.integer(standata$nsubjects[1]))
  if(length(nsubjects) < 1 || is.na(nsubjects) || !is.finite(nsubjects)) {
    if(!is.null(standata$subject)) nsubjects <- length(unique(standata$subject))
  }
  if(length(nsubjects) < 1 || is.na(nsubjects) || !is.finite(nsubjects)) {
    nsubjects <- NA_integer_
  }
  nsubjects
}

ctOptimNDataPoints <- function(standata){
  ndatapoints <- suppressWarnings(as.integer(standata$ndatapoints[1]))
  if(length(ndatapoints) < 1 || is.na(ndatapoints) || !is.finite(ndatapoints)) {
    if(!is.null(standata$subject)) ndatapoints <- length(standata$subject)
  }
  if(length(ndatapoints) < 1 || is.na(ndatapoints) || !is.finite(ndatapoints)) {
    ndatapoints <- NA_integer_
  }
  ndatapoints
}

ctOptimCheckUncertaintyData <- function(standata, uncertainty, finishsamples,
  npars=NULL){
  nsubjects <- ctOptimNSubjects(standata)
  ndatapoints <- ctOptimNDataPoints(standata)
  if(is.null(npars)) npars <- NA_integer_
  npars <- suppressWarnings(as.integer(npars[1]))
  if(length(npars) < 1 || is.na(npars) || !is.finite(npars)) npars <- NA_integer_
  if(uncertainty %in% c('bootstrap','fullbootstrap') &&
      finishsamples < 2) {
    stop(uncertainty, ' uncertainty requires at least two samples / refits ',
      'to estimate a covariance; increase finishsamples.', call.=FALSE)
  }
  if(uncertainty == 'fullbootstrap'){
    if(is.na(nsubjects) || nsubjects < 2) {
      stop('fullbootstrap uncertainty requires at least two subjects.',
        call.=FALSE)
    }
    if(nsubjects < 10) {
      warning('fullbootstrap uncertainty requested with fewer than ten ',
        'independent subjects; the bootstrap distribution may be unstable.',
        call.=FALSE)
    }
    if(!is.na(npars) && finishsamples <= npars) {
      warning('fullbootstrap requested with finishsamples <= number of raw ',
        'parameters; the empirical covariance is rank limited and will be ',
        'regularised.', call.=FALSE)
    }
  }
  if(uncertainty %in% c('bootstrap','sandwich','opg')){
    subjectScores <- !is.na(nsubjects) && nsubjects >= 2
    nscore <- if(subjectScores) nsubjects else ndatapoints
    if(is.na(nscore) || nscore < 2) {
      stop(uncertainty, ' uncertainty requires at least two ',
        if(subjectScores) 'subject-level' else 'case-level',
        ' score contribution rows.', call.=FALSE)
    }
    if(subjectScores && nscore < 10) {
      warning(uncertainty, ' uncertainty is based on fewer than ten ',
        'independent subject-level score contributions; the covariance ',
        'estimate may be unstable.', call.=FALSE)
    }
    if(!is.na(npars) && nscore <= npars) {
      warning(uncertainty, ' uncertainty has no more score contribution rows ',
        'than raw parameters; the covariance estimate is rank limited and ',
        'will be regularised.', call.=FALSE)
    }
    if(!subjectScores) {
      warning(uncertainty, ' uncertainty for a single-subject model uses ',
        'case-level score contributions. This can be unreliable when ',
        'observations are serially dependent.',
        call.=FALSE)
    }
  }
  invisible(list(nsubjects=nsubjects, ndatapoints=ndatapoints))
}

ctOptimBootstrapDraws <- function(est, cov, scores, n=1000){
  scores <- as.matrix(scores)
  scores <- scale(scores, center=TRUE, scale=FALSE)
  nscore <- nrow(scores)
  if(nscore < 2) stop('At least two score rows are required for bootstrap uncertainty')
  draws <- matrix(NA_real_, nrow=n, ncol=length(est))
  for(i in seq_len(n)){
    idx <- sample.int(nscore, nscore, replace=TRUE)
    score_sum <- colSums(scores[idx,,drop=FALSE])
    draws[i,] <- est + as.numeric(cov %*% score_sum)
  }
  draws
}

ctOptimBootstrapStandata <- function(standata, subjects){
  subjects <- as.integer(subjects)
  if(length(subjects) < 2) stop('At least two subjects are required for full bootstrap uncertainty')
  long <- standatatolong(standata)
  longlist <- vector('list', length(subjects))
  for(i in seq_along(subjects)){
    longi <- long[long$subject %in% subjects[i], , drop=FALSE]
    if(nrow(longi) < 1) stop('Subject ', subjects[i], ' not found in standata')
    longi$subject <- i
    longlist[[i]] <- longi
  }
  longboot <- do.call(rbind, longlist)
  row.names(longboot) <- NULL
  standataboot <- standatalongremerge(long=longboot, standata=standata)
  standataboot$ndatapoints <- as.integer(nrow(longboot))
  standataboot$nsubjects <- as.integer(length(subjects))
  standataboot$subject <- array(as.integer(longboot$subject))
  if(standata$ntipred > 0) {
    standataboot$tipredsdata <- standata$tipredsdata[subjects, , drop=FALSE]
  }
  standataboot$idmap <- data.frame(
    original=paste0('boot', seq_along(subjects), '_subject', subjects),
    new=seq_along(subjects))
  standataboot
}

ctOptimFullBootstrapOne <- function(i, est, standata, sm, fitCores, tol,
  verbose=0){
  subjects <- unique(standata$subject)
  sampledSubjects <- sample(subjects, length(subjects), replace=TRUE)
  standataboot <- ctOptimBootstrapStandata(standata=standata,
    subjects=sampledSubjects)
  standataboot$savesubjectmatrices <- 0L
  standataboot$nsubsets <- 1L
  lpgsetup <- ctOptimDataLpgFunc(sm=sm, standata=standataboot,
    cores=fitCores)
  on.exit({
    if(!is.null(lpgsetup$cl)) try(parallel::stopCluster(lpgsetup$cl),
      silent=TRUE)
    if(!is.null(lpgsetup$smfile) && nzchar(lpgsetup$smfile)) {
      try(file.remove(lpgsetup$smfile), silent=TRUE)
    }
  }, add=TRUE)
  if(verbose > 0) message('Full bootstrap sample ', i)
  opt <- try(ctOptim(init=est, lpgFunc=lpgsetup$lpg, tol=tol,
    nsubsets=1L, stochastic=FALSE, stochasticTolAdjust=1,
    bfgsType='mize'), silent=TRUE)
  if('try-error' %in% class(opt) || is.null(opt$par) ||
      length(opt$par) != length(est) || any(!is.finite(opt$par))) {
    msg <- if('try-error' %in% class(opt) && !is.null(attr(opt,
          'condition'))) {
      conditionMessage(attr(opt, 'condition'))
    } else 'non-finite optimized parameters'
    return(list(ok=FALSE, par=rep(NA_real_, length(est)),
      sampledSubjects=sampledSubjects, message=msg))
  }
  list(ok=TRUE, par=opt$par, sampledSubjects=sampledSubjects,
    value=opt$value, message=opt$message)
}

ctOptimFullBootstrapDraws <- function(est, standata, sm, n=1000, cores=1,
  control=list(), verbose=0){
  if(standata$nsubjects < 2) {
    stop('Full bootstrap uncertainty requires at least two subjects')
  }
  if(is.null(control$bootstrapFitCores)) control$bootstrapFitCores <- 1L
  if(is.null(control$bootstrapTol)) control$bootstrapTol <- 1e-5
  fitCores <- suppressWarnings(as.integer(control$bootstrapFitCores[1]))
  if(!is.finite(fitCores) || is.na(fitCores) || fitCores < 1) fitCores <- 1L
  cores <- suppressWarnings(as.integer(cores[1]))
  if(!is.finite(cores) || is.na(cores) || cores < 1) cores <- 1L
  outerCores <- min(n, max(1L, floor(cores / fitCores)))
  fitCores <- min(fitCores, standata$nsubjects)
  if(verbose > 0 || outerCores > 1) {
    message('Fitting ', n, ' full bootstrap samples using ', outerCores,
      ' bootstrap worker(s) and ', fitCores, ' core(s) per refit')
  }
  
  if(outerCores > 1){
    cl <- makeClusterID(outerCores)
    on.exit(try(parallel::stopCluster(cl), silent=TRUE), add=TRUE)
    bootHelpers <- c('ctOptimFullBootstrapOne',
      'ctOptimBootstrapStandata', 'ctOptimDataLpgFunc', 'ctOptim',
      'standatatolong', 'standatalongremerge', 'standatalongobjects',
      'stan_reinitsf', 'getcxxfun', 'suppressOutput', 'makeClusterID',
      'parallelStanSetup', 'clusterIDexport', 'clusterIDeval',
      'singlecoreStanSetup', 'parlptext')
    parallel::clusterExport(cl, c('bootHelpers', bootHelpers),
      envir=environment(ctOptimFullBootstrapDraws))
    parallel::clusterEvalQ(cl, {
      bootEnv <- new.env(parent=.GlobalEnv)
      for(fn in bootHelpers){
        obj <- get(fn, envir=.GlobalEnv)
        if(is.function(obj)){
          environment(obj) <- bootEnv
        }
        assign(fn, obj, envir=bootEnv)
      }
      options(ctsem.bootstrap.env=bootEnv)
      rm(list=c(bootHelpers, 'bootHelpers'), envir=.GlobalEnv)
      rm(bootHelpers, bootEnv)
      NULL
    })
    out <- parallel::parLapplyLB(cl, seq_len(n), function(i){
      bootEnv <- getOption('ctsem.bootstrap.env')
      if(is.null(bootEnv)) stop('Missing ctsem bootstrap worker environment')
      get('ctOptimFullBootstrapOne', envir=bootEnv)(i=i, est=est, standata=standata,
        sm=sm, fitCores=fitCores, tol=control$bootstrapTol,
        verbose=verbose)
    })
  } else {
    out <- lapply(seq_len(n), function(i){
      if(verbose == 0) message('\rFull bootstrap sample ', i, '/', n,
        appendLF=FALSE)
      ctOptimFullBootstrapOne(i=i, est=est, standata=standata, sm=sm,
        fitCores=fitCores, tol=control$bootstrapTol, verbose=verbose)
    })
    if(verbose == 0) message('')
  }
  ok <- vapply(out, `[[`, logical(1), 'ok')
  if(!any(ok)) {
    msgs <- unique(vapply(out, function(x) x$message, character(1)))
    stop('All full bootstrap refits failed. First errors: ',
      paste(utils::head(msgs, 3), collapse='; '))
  }
  if(any(!ok)) {
    warning(sum(!ok), ' full bootstrap refits failed and were omitted.',
      call.=FALSE)
  }
  draws <- do.call(rbind, lapply(out[ok], `[[`, 'par'))
  list(draws=draws,
    sampledSubjects=lapply(out[ok], `[[`, 'sampledSubjects'),
    failures=out[!ok], outerCores=outerCores, fitCores=fitCores,
    tol=control$bootstrapTol)
}

# Where the Hessian's normal misstates the posterior, and in which directions.
#
# The normal at the estimate is the curvature there, extrapolated, and it can
# be wrong in a few directions while right in all the rest. The cases that
# set this up: a person-level loading vector whose length the data determine
# and whose direction they barely do -- a shell in the posterior, which the
# Hessian's normal made 30 times too wide on the affect pilot's joint fit --
# and a variance from a handful of groups, whose posterior is skewed and
# scales the width of what it governs (a funnel). Neither is visible in the
# curvature at the estimate, and neither warned.
#
# The check reads gradients at draws from the normal. In coordinates `z`
# where the normal is N(0, I), its log density has gradient `-z`, so the
# residual `r = A'g + z` -- `g` the log posterior's gradient at `est + A z` --
# is zero wherever the normal is exact and lies in the directions where the
# posterior departs from it. Where the departure runs through `k` directions,
# every residual lies in their span, so more than `k` draws name them, however
# many parameters there are: this locates a span the residuals are confined
# to, rather than estimating a matrix the size of the model (the same idea as
# the gradient-based dimension reduction of Zahm, Cui, Law, Spantini and
# Marzouk, arXiv:1807.03712, taken here relative to the normal).
#
# So the draws come in batches of `batch`, and stop once the directions named
# would be the same with every slope and shape two standard errors further
# from the normal or two nearer, or at `maxdraws`. A healthy fit and a gross
# departure are decided at two batches; a direction near a bar buys draws.
# Stopping instead when a batch named as many directions as the batch before
# missed one of a funnel's two directions on 9 seeds of 20: its statistic is
# a product of two coordinates, noisy at 16 draws, and two batches agreed by
# chance. One still undecided at `maxdraws` is read at its estimate.
#
# Nor is it decided while it names more than half as many directions as it
# has draws: the draws resolve at most as many directions as there are of
# them, so a set that large is what they can see, not what there is. On a
# single 400-row time series of six processes (75 parameters) 16 draws named
# 16 directions and agreed with themselves; importance sampling weighed those
# well (ESS 260, k 0.35), and the answer's means were up to 9 sds off in the
# directions passed as normal (the Stein check, `.ctSteinCheck()`). 64 draws
# named 55. `maxdraws` is twice the parameters, between 64 and 256.
#
# The directions are the residuals' singular vectors,
# and each is measured by two numbers rather than by its singular value, which
# with fewer draws than parameters is inflated by the draws' own spread:
#
#   * `slope`, the residual's regression on `z` along it. Where the posterior
#     is normal with `sigma` times the normal's width, the residual is
#     `(1 - 1 / sigma^2) z`, so the slope is that, exactly.
#   * `shape`, the root mean square of what the slope leaves: a skew `kappa`
#     leaves `kappa z^2 / 2`, a width that moves with another coordinate a
#     product of the two. Read as a skew, `kappa = shape * 2 / sqrt(3)`.
#
# Whether to sample is decided by what a direction does to an interval a fit
# reports: each parameter's, through its share `s` of the direction (the
# squared cosine between them in `z`). A width `sigma` along the direction
# makes the parameter's `sqrt(1 + s (sigma^2 - 1))` times the normal's, and a
# skew reaches it as `kappa s^(3/2)`; either outside the coverage band of
# `.ctNormalResidualBars()` means sampling. Judged by the direction alone, a
# departure spread thin over many parameters triggered sampling that moved
# no interval: on a 28-parameter Laplace fit one such direction (shape 0.72)
# cost 31 seconds against a 50-second fit, and every sd stayed where it was
# against NUTS. A loading vector's shell lies along its own loadings, so its
# share there is most of it.
#
# What is sampled, once something is, is every direction that departs from
# the normal by the same band read along the direction itself. A curved
# ridge needs the directions it bends through: a ring's radial direction
# moves no interval, its variance being a hundredth of the tangent's, but
# sampling the tangent without it left the ring's sds at half their size.
#
# On synthetic targets with exact references (scripts/gsm-uncertainty-2026-10/
# bench_*.R) the directions named nothing on a Gaussian, the two directions of
# a ring and of a crescent, the two of a skewed variance's funnel, and exactly
# the five of a five-dimensional shell mixed into thirty parameters.
#
# With `centre`, the same draws, each with its reflection through the
# estimate, say where the posterior's mean is (`centre`), which is not the
# mode wherever the posterior is skewed, however well the normal's widths
# fit; see `.ctNormalCentre()`. `'checked'` places its normal there. The
# reflections double the check's gradients and name no direction, so
# `'hessian'`, which reports the curvature's normal, goes without them: on a
# refined fit of the hc-wellbeing life satisfaction model they were 4.8 of
# its 15.8 hours. A marginal sample call that starts DAIS from the centre
# makes the check again where the fit's has none (`.ctBackendSampleCheck()`).
#
# `progress` is a sink (`.ctBackendProgressSink()`): each batch is a gradient a
# draw, and on a large Laplace fit, where no run anchors the units' modes, the
# check took hours with nothing on the line (the affect pilot, 2026-11-03).
.ctOptimNormalCheck <- function(gradients, est, cov, batch = 8L,
  maxdraws = NULL, coverage = c(0.90, 0.99), centrepairs = 32L,
  centre = TRUE, progress = NULL) {
  A <- .ctCovRoot(cov)
  if (is.null(maxdraws)) maxdraws <- as.integer(min(256, max(64, 2 * ncol(A))))
  started <- proc.time()[["elapsed"]]
  say <- function(what) if (!is.null(progress)) progress(sprintf(
    "Interval check, %s | %8s", what,
    .ctDuration(proc.time()[["elapsed"]] - started)), "update")
  if (!is.null(progress)) on.exit(progress("", "break"), add = TRUE)
  bars <- .ctNormalResidualBars(coverage)
  # Whole batches are drawn until `maxdraws` is reached, so this many at most.
  most <- batch * max(1L, ceiling(maxdraws / batch))
  Z <- R <- matrix(0, 0L, ncol(A))
  drawn <- unusable <- 0L
  repeat {
    Zb <- matrix(stats::rnorm(batch * ncol(A)), batch)
    out <- gradients(sweep(Zb %*% t(A), 2, est, "+"))
    Rb <- as.matrix(out$gradient) %*% A + Zb
    usable <- is.finite(out$value) & out$value > -1e99 & rowSums(!is.finite(Rb)) == 0
    drawn <- drawn + batch
    say(sprintf("%d of up to %d draws", drawn, as.integer(most)))
    unusable <- unusable + sum(!usable)
    Z <- rbind(Z, Zb[usable, , drop = FALSE])
    R <- rbind(R, Rb[usable, , drop = FALSE])
    found <- if (nrow(R) >= 2L) .ctNormalDepartures(Z, R, A, bars) else NULL
    if (drawn >= maxdraws || (drawn >= 2L * batch && isTRUE(found$decided) &&
      length(found$flagged) <= nrow(R) / 2)) break
  }
  record <- list(draws = drawn, unusable = unusable, bars = bars,
    directions = matrix(0, length(est), 0L), slope = numeric(), shape = numeric(),
    widths = numeric(), parameters = integer())
  if (centre) record$centre <- as.numeric(est)
  if (is.null(found)) return(record)
  flagged <- found$flagged
  Vs <- found$v[, flagged, drop = FALSE]
  # The variance each named direction's slope measured, in units of the
  # normal's: where importance sampling starts, the sampler's metric, and the
  # precision the centre's step divides by there. A slope of one or more
  # measured no width, and keeps the normal's.
  widths <- ifelse(found$slope[flagged] < 1, 1 / (1 - found$slope[flagged]), 1)
  record$directions <- A %*% found$v[, flagged, drop = FALSE]
  # Whose intervals the normal misstates, positionally.
  record$parameters <- found$parameters
  record$slope <- found$slope[flagged]
  record$shape <- found$shape[flagged]
  record$widths <- widths
  if (!centre) return(record)
  # The centre's pairs: every draw reflected, and fresh pairs beside them up
  # to `centrepairs`. The step they give is a shift spread thin over many
  # coordinates wherever a covariance is estimated: a population covariance
  # over p items from n people has its mean about d / sqrt(n) posterior sds
  # past its mode, d the loadings it couples (Katsevich 2023,
  # arXiv:2305.17604). Eight pairs, each coordinate shrunk alone, left a
  # 12-item covariance from 200 people a median 0.16 sds from a SAEM
  # reference (max 0.31); 64, shrunk as one vector, 0.07 (0.13), and the
  # other 44 parameters 0.02 (scripts/gsm-uncertainty-2026-10/
  # diag_corrected_normal.R, review/UNCERTAINTY-mean-shift-2026-10-22.md).
  fresh <- max(0L, centrepairs - nrow(Z))
  Zf <- matrix(stats::rnorm(fresh * ncol(A)), fresh, ncol(A))
  Zp <- rbind(Z, Zf)
  side <- rbind(Zf, -Zp)
  # One call, which a coreset density judges by its size, so the line says
  # what it waits for: read as "256 draws", it stood 4.8 hours on a refined
  # fit of 8,425 units after the draws had taken as long.
  say(sprintf("%d draws, %d more for the centre", drawn, nrow(side)))
  out <- gradients(sweep(side %*% t(A), 2, est, "+"))
  Rs <- as.matrix(out$gradient) %*% A + side
  ok <- is.finite(out$value) & out$value > -1e99 & rowSums(!is.finite(Rs)) == 0
  Rp <- rbind(R, Rs[seq_len(fresh), , drop = FALSE])
  okp <- c(rep(TRUE, nrow(Z)), ok[seq_len(fresh)])
  Rm <- Rs[fresh + seq_len(nrow(Zp)), , drop = FALSE]
  okm <- ok[fresh + seq_len(nrow(Zp))]
  usable <- okp & okm
  record$centredraws <- nrow(side)
  step <- .ctNormalCentre(
    rbind(Zp[okp, , drop = FALSE], -Zp[okm, , drop = FALSE]),
    rbind(Rp[okp, , drop = FALSE], Rm[okm, , drop = FALSE]),
    Rp[usable, , drop = FALSE], Rm[usable, , drop = FALSE], Vs)
  # The step measured rather than assumed. It reads the pairs' intercept as a
  # shift of the mean, which a near-normal posterior's is and a curved one's
  # is not: a shell mixed into thirty parameters, too slight in any one
  # parameter's variance to be named, has intercepts that are its curvature,
  # and read as a shift they moved the centre the full three sds, the mean up
  # to 0.83 posterior sds from the truth where the mode was 0.02 from it
  # (scripts/gsm-uncertainty-2026-10/diag_shell30.R). So the same pairs are
  # taken again about the moved centre, and the step kept by the fraction
  # that, with the intercept linear between the two points, leaves the least
  # of it: a shift leaves none at the moved centre and the step stands,
  # curvature leaves about as much and the step goes. The whole intercept,
  # outside the sampled directions: read along the step alone it fell where
  # the shell's even part merely changed. Excluding directions whose residuals
  # are nonlinear instead, or capping the step at the widths the check
  # measured, failed: the first stopped the centre on the 250-subject Laplace
  # fit, whose skewed directions are the ones the mean moves along; the second
  # missed a step that went mostly where the residuals had measured nothing.
  # Sixteen gradients, at the first eight usable pairs, only for a step of a
  # tenth of an sd or more: below that, a curvature misread moves the mean by
  # too little to matter.
  record$centrescale <- 1
  if (sqrt(sum(step^2)) >= 0.1 && any(usable)) {
    sel <- utils::head(which(usable), 8L)
    Zs <- Zp[sel, , drop = FALSE]
    at <- function(Zs) sweep(sweep(Zs, 2, step, "+") %*% t(A), 2, est, "+")
    say(sprintf("%d draws, %d more at the moved centre", drawn + nrow(side),
      2L * nrow(Zs)))
    op <- gradients(at(Zs))
    om <- gradients(at(-Zs))
    Rpa <- as.matrix(op$gradient) %*% A + Zs
    Rma <- as.matrix(om$gradient) %*% A - Zs
    oka <- is.finite(op$value) & op$value > -1e99 & rowSums(!is.finite(Rpa)) == 0 &
      is.finite(om$value) & om$value > -1e99 & rowSums(!is.finite(Rma)) == 0
    record$centredraws <- record$centredraws + 2L * length(sel)
    rest <- function(x) x - as.numeric(Vs %*% crossprod(Vs, x))
    before <- rest(colMeans((Rp[sel, , drop = FALSE] + Rm[sel, , drop = FALSE]) / 2))
    after <- if (any(oka)) rest(colMeans((Rpa[oka, , drop = FALSE] +
      Rma[oka, , drop = FALSE]) / 2)) else NA
    change <- after - before
    record$centrescale <- if (all(is.finite(change)) && sum(change^2) > 0)
      min(1, max(0, -sum(before * change) / sum(change^2))) else 0
  }
  # In the directions the sampler takes over, the same pairs' intercept
  # divided by the precision the check measured, unmeasured: the sampler
  # weighs those directions itself, so a curvature read there as a shift
  # moves only where its proposal starts. Left to the sampler, the shift was
  # in neither: weighed with the rest held at the centre, the sampled
  # directions' density is a conditional that a covariance's volume does not
  # move (`.ctImisVolumeTilt()` adds it), and a 266-parameter fit's
  # population loadings stayed at the mode's lengths, a median 0.6 sds from
  # a SAEM reference, max 1.0 (scripts/gsm-uncertainty-2026-10/proto_centre.R).
  record$centre <- as.numeric(est + A %*% (record$centrescale * step +
    .ctNormalCentreSampled(Rp[usable, , drop = FALSE], Rm[usable, , drop = FALSE],
      Vs, widths)))
  # And the widths the same pairs measure where nothing is sampled
  # (`.ctNormalSpread()`): the normal's covariance there, `record$spread$cov`,
  # is what the fit then reports and the sampler holds in the rest.
  spread <- .ctNormalSpread(Zp[usable, , drop = FALSE], Rp[usable, , drop = FALSE],
    Rm[usable, , drop = FALSE], Vs)
  if (!is.null(spread)) {
    D <- A %*% spread$directions
    record$spread <- list(directions = D, widths = spread$widths,
      cov = cov + D %*% (t(D) * (spread$widths - 1)))
  }
  record
}

# Draws taken through a basis must not move with how LAPACK happens to return
# it. Either sign of an eigenvector or singular vector is a correct answer, and
# which one comes back can change with a matrix's last bits; within equal
# eigenvalues the vectors can turn by O(1) under 1e-13. A root built from them
# then reflects or rotates every draw taken through it: on a 9-parameter
# Laplace fit 'checked''s normal check named three directions or none under
# one seed as its covariance moved by a relative 1e-13, which the engine's
# arithmetic supplies at more than one core, so `set.seed()` did not
# reproduce 'checked' (review/UNCERTAINTY-checked-reproducible-2026-10-25.md).
#
# `.ctCovRoot()` is the root to draw through: `A = V D^1/2 V'Q` on the kept
# eigenvectors `V`, with `Q` a basis of their span that depends on the span
# alone (`.ctSpanBasis()`), so `A A'` is the covariance there and `A` is a
# continuous function of it, through equal eigenvalues too; where nothing is
# dropped it is the symmetric root. The engine's DAIS whitens the same way
# (`_dais_span_basis`). A basis that is itself the answer -- the directions a
# check names, singular vectors -- carries one sign instead
# (`.ctSignedVectors()`): its largest entry positive, the first of any that
# tie within a relative 1e-8, as a pair of exchangeable parameters' do.
# `svd()` for the checks' decompositions of gradients at draws, which do not
# stop where LAPACK's divide and conquer (`dgesdd`) fails to converge: "error
# code 1 from Lapack routine 'dgesdd'" stopped a fit after its optimisation,
# its rows gradients at draws far along a weakly identified direction (an
# ordinal model with a random DIFFUSION diagonal and fast latents, OpenBLAS
# on Linux). The transpose is a different bidiagonalisation and is tried
# next; then the eigendecomposition of the cross product, which loses the
# singular values below about `sqrt(eps)` of the largest, the directions the
# callers drop as rounding anyway.
.ctSvd <- function(x, nu = min(dim(x)), nv = min(dim(x))) {
  x <- as.matrix(x)
  out <- tryCatch(svd(x, nu = nu, nv = nv), error = function(e) NULL)
  if (!is.null(out)) return(out)
  out <- tryCatch(svd(t(x), nu = nv, nv = nu), error = function(e) NULL)
  if (!is.null(out)) return(list(d = out$d, u = out$v, v = out$u))
  .ctSvdByEigen(x, nu, nv)
}
.ctSvdByEigen <- function(x, nu = min(dim(x)), nv = min(dim(x))) {
  k <- min(dim(x))
  s <- max(abs(x))
  if (!is.finite(s) || s <= 0) s <- 1
  e <- eigen(crossprod(x / s), symmetric = TRUE)
  d <- s * sqrt(pmax(e$values[seq_len(k)], 0))
  v <- e$vectors[, seq_len(k), drop = FALSE]
  out <- list(d = d)
  if (nu > 0L) {
    u <- x %*% v
    pos <- d > 0
    u[, pos] <- sweep(u[, pos, drop = FALSE], 2, d[pos], '/')
    out$u <- u[, seq_len(min(nu, k)), drop = FALSE]
  }
  if (nv > 0L) out$v <- v[, seq_len(min(nv, k)), drop = FALSE]
  out
}

.ctSignedVectors <- function(V) {
  V <- as.matrix(V)
  if (!length(V)) return(V)
  big <- apply(abs(V), 2, function(a) which(a >= max(a) * (1 - 1e-8))[1L])
  s <- sign(V[cbind(big, seq_len(ncol(V)))])
  s[s == 0] <- 1
  sweep(V, 2, s, '*')
}
.ctEigenSym <- function(M) {
  e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  e$vectors <- .ctSignedVectors(e$vectors)
  e
}
# Gram-Schmidt over the columns of the projector onto `V`'s span, in index
# order, twice over each for orthogonality at roundoff.
.ctSpanBasis <- function(V) {
  p <- nrow(V)
  k <- ncol(V)
  if (k == p) return(diag(p))
  P <- tcrossprod(V)
  Q <- matrix(0, p, k)
  r <- 0L
  tol <- 0.5 / sqrt(p)
  for (j in seq_len(p)) {
    if (r == k) break
    q <- P[, j]
    if (r) for (pass in 1:2) {
      Qr <- Q[, seq_len(r), drop = FALSE]
      q <- q - Qr %*% crossprod(Qr, q)
    }
    nq <- sqrt(sum(q^2))
    if (nq <= tol) next
    r <- r + 1L
    Q[, r] <- q / nq
  }
  if (r < k) stop("A basis of the kept span found ", r, " of ", k, " directions.",
    call. = FALSE)
  Q
}
# `top` is the largest variance the kept directions are measured against: the
# covariance's own unless a caller roots part of a larger one.
.ctCovRoot <- function(cov, rtol = .ctFlatDirectionRtol(), top = NULL) {
  e <- eigen((cov + t(cov)) / 2, symmetric = TRUE)
  if (is.null(top)) top <- max(e$values)
  keep <- e$values > rtol * top
  V <- e$vectors[, keep, drop = FALSE]
  if (!ncol(V)) return(V)
  V %*% (sqrt(e$values[keep]) * crossprod(V, .ctSpanBasis(V)))
}
# The symmetric root of a positive semidefinite matrix, square and continuous
# in it, for a caller that draws one normal per coordinate.
.ctSymRoot <- function(cov) {
  e <- eigen((cov + t(cov)) / 2, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
}

# The directions the residuals `R` at draws `Z` name, which of them
# `.ctOptimNormalCheck()` samples, and whether that choice survives two
# standard errors on each direction's slope and shape; see there.
.ctNormalDepartures <- function(Z, R, A, bars) {
  n <- nrow(R)
  v <- .ctSignedVectors(.ctSvd(R, nu = 0L)$v)
  along <- R %*% v
  zalong <- Z %*% v
  slope <- colSums(along * zalong) / colSums(zalong^2)
  left <- along - sweep(zalong, 2, slope, "*")
  shape <- sqrt(colMeans(left^2))
  # Standard errors: the slope's from its residuals, the shape's by the delta
  # method from the spread of the squared residuals.
  slopese <- sqrt(colSums(left^2 * zalong^2)) / colSums(zalong^2)
  shapese <- apply(left^2, 2, stats::sd) / sqrt(n) / (2 * pmax(shape, 1e-12))
  # A direction no draw moved along says nothing either way.
  slope[!is.finite(slope)] <- 0
  slopese[!is.finite(slopese)] <- 0
  # Each parameter's share of each direction, and what that does to its
  # interval. A slope of one or more is a direction the posterior does not
  # fall off along at all.
  share <- (A %*% v)^2 / rowSums(A^2)
  share[!is.finite(share)] <- 0
  classify <- function(slope, shape) {
    width <- ifelse(slope < 1, 1 / (1 - slope), Inf)
    ratio <- sqrt(1 + share * rep(width - 1, each = nrow(share)))
    ratio[is.nan(ratio)] <- 1
    skew <- share^1.5 * rep(shape * 2 / sqrt(3), each = nrow(share))
    outside <- ratio > bars$narrow | ratio < bars$wide | skew > bars$skew
    matters <- colSums(outside) > 0
    departs <- width > bars$narrow^2 | width < bars$wide^2 |
      shape * 2 / sqrt(3) > bars$skew
    list(flagged = if (any(matters)) which(matters | departs) else integer(),
      parameters = which(rowSums(outside) > 0))
  }
  found <- classify(slope, shape)
  nearer <- classify(sign(slope) * pmax(abs(slope) - 2 * slopese, 0),
    pmax(shape - 2 * shapese, 0))
  further <- classify(slope + sign(slope) * 2 * slopese, shape + 2 * shapese)
  c(list(v = v, slope = slope, shape = shape,
    decided = identical(nearer$flagged, further$flagged)), found)
}

# Where the posterior's mean sits, in the check's coordinates `z`. A normal
# posterior with precision `P` and mean `m` there has gradient
# `A'g = -P (z - m)`, so the residuals are `R = (I - P) z + P m`: an intercept
# `P m`, from which `m` follows -- a Newton step averaged over the normal's
# width rather than taken at one point. That is the posterior's mean wherever
# it is near normal, where the mode is not, however well the curvature at the
# mode fits.
#
# The intercept comes from pairs, a draw `z` (`Rplus`) and its reflection `-z`
# (`Rminus`): `(R(z) + R(-z)) / 2` is the intercept and the residuals' even
# terms (skew), with none of the slope `I - P`, so its error is the pairs'
# spread whatever the number of parameters. Taken from a regression on plain
# draws instead, the intercept carries every slope the draws cannot resolve
# times the draws' mean: with more parameters than draws that error cannot be
# estimated from them, and a 150-parameter Gaussian whose normal had the widths
# wrong by 0.6-1.6 moved its centre up to 0.32 sds from 16 draws. The
# intercept is shrunk as one vector by its Monte Carlo error
# (`.ctShrunkMean()`), so noise moves it little and a shift spread over many
# coordinates, each under its own error, is kept; shrunk a coordinate at a
# time (`c max(0, 1 - 4 se^2 / c^2)`), such a shift was mostly lost (see
# `.ctOptimNormalCheck()`). `P` is the residuals' regression on every draw (`Z`, `R`,
# the reflections included), held towards the normal's (a ridge of one draw)
# where they do not resolve it and floored at 1/25.
#
# Directions the sampler takes over (`sampled`, columns of `z`) are left to
# it, and the step is solved in their complement alone, at the mode's value of
# them: `P`'s complement block against the complement's intercept. Solved in
# every direction and projected afterwards, a shell's large intercept along
# its sampled directions reached the complement through the noise in `P`'s
# off-diagonal terms: on a four-dimensional shell with six exactly normal
# coordinates beside it the centre moved those by up to 10 sds, mean 0
# (scripts/gsm-uncertainty-2026-10/diag_centre_shell.R). The step is held to
# `maxstep` sds of the normal: in the complement the check found the normal's
# widths right, so the floor's widening is not the posterior's there, and
# measured in the floored metric that 11.7-sd step passed as 2.3.
#
# On the 28-parameter, 250-subject Laplace fit of scripts/gsm-uncertainty-2026-10/
# (regress_vs_means.R, against 6,000 importance-sampled draws, Pareto k 0.13)
# the mode was up to 0.36 posterior sds from the mean in a loading (median
# 0.04); over ten seeds of the check, 8 pairs put the centre within 0.13-0.24
# (median 0.02-0.04; centre_real.R). Unshrunk it came within 0.12, and a
# Gaussian's centre moved on noise.
.ctNormalCentre <- function(Z, R, Rplus, Rminus, sampled = NULL, ridge = 1,
  floor = 1 / 25, maxstep = 3) {
  k <- ncol(Z)
  if (!k || NROW(Rplus) < 2L) return(numeric(k))
  # The complement of the sampled directions, orthonormal: every direction
  # where nothing is sampled.
  W <- if (length(sampled) && ncol(sampled)) {
    qs <- qr(sampled)
    if (qs$rank >= k) return(numeric(k))
    qr.Q(qs, complete = TRUE)[, seq.int(qs$rank + 1L, k), drop = FALSE]
  } else diag(k)
  intercept <- .ctShrunkMean(((Rplus + Rminus) / 2) %*% W)
  n <- nrow(Z)
  Zc <- sweep(Z, 2, colMeans(Z))
  Rc <- sweep(R, 2, colMeans(R)) %*% W
  # In the draws' own n x n form, cheaper than k x k wherever this matters:
  # `(Z'Z + ridge I)^-1 Z' = Z' (Z Z' + ridge I)^-1`. The regressors are every
  # direction, so the complement's slopes are partial ones; only the
  # complement's block is read.
  S <- crossprod(Zc %*% W, solve(tcrossprod(Zc) + diag(ridge, n), Rc))
  S <- (S + t(S)) / 2
  e <- eigen(diag(ncol(W)) - S, symmetric = TRUE)
  precision <- pmax(e$values, floor)
  m <- as.numeric(e$vectors %*% (crossprod(e$vectors, intercept) / precision))
  size <- sqrt(sum(m^2))
  if (size > maxstep) m <- m * maxstep / size
  as.numeric(W %*% m)
}

# The widths the pairs measure in the directions the sampler does not take
# over: the second-order partner of `.ctNormalCentre()`'s step. In the check's
# `z`, where the normal is N(0, I), a posterior `-|z|^2 / 2 + T[z, z, z] / 6 +
# Q[z, z, z, z] / 24` has covariance `I + B + 2 C` to second order, and the
# pairs give both terms (scripts/gsm-uncertainty-2026-10/cov2nd.R checks it
# against the exact covariance in two dimensions):
#   * `B`, the averaged curvature's deficit, `I - E[-grad^2 lp]` over the
#     normal: the fourth derivatives' share, which Gaussian variational
#     inference's fixed point takes (Price's theorem). A pair's odd part,
#     `(R(z) - R(-z)) / 2`, is `B z` plus higher odd terms; along each of its
#     right singular vectors its slope on `z` and that slope's standard error
#     as `.ctNormalDepartures()` takes them, kept where `bar` standard errors
#     resolve it.
#   * `C`, the covariance over the pairs of their even parts,
#     `(R(z) + R(-z)) / 2 = T[z, z] / 2` and the intercept: the third
#     derivatives' share, `T T' / 2`, which a skewed posterior widens by and
#     the averaged curvature does not see.
# Both outside `sampled` (orthonormal columns of `z`). The directions are the
# eigenvectors of `(I - B)^-1 - I + 2 C`; a direction's width, one plus its
# eigenvalue, is kept where it moves the sd by `least` or more (5%, a 95%
# interval's coverage by under a point) and stays within `near` of the
# normal's, where the expansion holds; past that the check, not this, is what
# the posterior's departure answers to. NULL where nothing is kept: a
# posterior the Hessian describes has odd and even parts of zero, and a
# Hessian differenced to a few digits has widths of 1.0001.
#
# Why. The check samples a direction only when it moves an interval out of
# the coverage band; a width wrong by less, in many directions, it passes.
# A population covariance's sds are so: on the 247-parameter rank-2 fit of
# scripts/gsm-uncertainty-2026-10/scale_model.R the normal's L L' sds were
# 8-24% narrow against SAEM and nothing was named. The averaged curvature
# alone narrowed them further, to 0.86 at the median.
.ctNormalSpread <- function(Z, Rplus, Rminus, sampled = NULL, bar = 3, least = 0.05,
  near = c(0.5, 2)) {
  n <- NROW(Z)
  if (n < 8L || NCOL(sampled) >= NCOL(Z)) return(NULL)
  out <- if (NCOL(sampled)) function(M) M - (M %*% sampled) %*% t(sampled) else identity
  odd <- (Rplus - Rminus) / 2
  D <- out(odd)
  Zo <- out(Z)
  E <- out((Rplus + Rminus) / 2)
  E <- sweep(E, 2, colMeans(E))
  # What the projection leaves of the sampled directions is rounding.
  scale <- sqrt(sum(odd^2) + sum(((Rplus + Rminus) / 2)^2))
  sv <- .ctSvd(D, nu = 0L, nv = min(dim(D)))
  live <- sv$d > 1e-8 * scale
  V <- sv$v[, live, drop = FALSE]
  along <- D %*% V
  zalong <- Zo %*% V
  zz <- colSums(zalong^2)
  slope <- colSums(along * zalong) / zz
  left <- along - sweep(zalong, 2, slope, '*')
  slopese <- sqrt(colSums(left^2 * zalong^2)) / zz
  ok <- is.finite(slope) & is.finite(slopese) & abs(slope) > bar * slopese & slope < 1
  V <- V[, ok, drop = FALSE]
  slope <- slope[ok]
  # The even parts' rows, kept where they are more than rounding.
  Er <- E[sqrt(rowSums(E^2)) > 1e-8 * scale, , drop = FALSE]
  basis <- cbind(V, t(Er))
  if (!ncol(basis)) return(NULL)
  # An orthonormal basis of their span, by SVD with each column at a largest
  # entry of one, so no column's scale decides the rank. Not by qr(): a
  # column in the span of those before it but for a subnormal entry -- a
  # gradient underflowing at a draw far out along a flat direction -- leaves
  # LINPACK's QR an infinite column past its rank, which qr.Q() refuses, and
  # that stopped a fit after its optimisation.
  sb <- .ctSvd(sweep(basis, 2, apply(abs(basis), 2, max), "/"), nv = 0L)
  U <- sb$u[, sb$d > 1e-7 * sb$d[1L], drop = FALSE]
  # (I - B)^-1 - I along V, and 2 C, in the basis U.
  VU <- crossprod(U, V)
  M <- VU %*% (t(VU) * (1 / (1 - slope) - 1)) +
    2 * crossprod(Er %*% U) / max(n - 1, 1)
  e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  widths <- 1 + e$values
  keep <- widths >= near[1] & widths <= near[2] & abs(sqrt(pmax(widths, 0)) - 1) >= least
  if (!any(keep)) return(NULL)
  list(directions = U %*% e$vectors[, keep, drop = FALSE], widths = widths[keep],
    curvature = length(slope), skew = nrow(Er))
}

# `.ctNormalCentre()`'s step in the directions `sampled` (orthonormal columns
# of the check's `z`) the sampler takes over, where the check measured
# precision `1 / widths`: the pairs' intercept `P m` there, shrunk as one
# vector, times the widths, and held to `maxstep` in the widths' metric.
.ctNormalCentreSampled <- function(Rplus, Rminus, sampled, widths, maxstep = 3) {
  k <- NCOL(sampled)
  if (!k || NROW(Rplus) < 2L) return(numeric(NROW(sampled)))
  m <- widths * .ctShrunkMean(((Rplus + Rminus) / 2) %*% sampled)
  size <- sqrt(sum(m^2 / widths))
  if (size > maxstep) m <- m * maxstep / size
  as.numeric(sampled %*% m)
}

# The mean of the rows of `pairs`, shrunk as one vector by its Monte Carlo
# error (positive-part James-Stein): pure noise moves it little, and a shift
# spread over many coordinates, each under its own error, is kept.
.ctShrunkMean <- function(pairs) {
  m <- colMeans(pairs)
  noise <- sum(apply(pairs, 2, stats::var)) / nrow(pairs)
  m * max(0, 1 - noise / max(sum(m^2), .Machine$double.xmin))
}

# How far a parameter's interval may be from the normal's before it covers
# less than `coverage[1]` or more than `coverage[2]`: 90% and 99%.
#
#   * `narrow`, `qnorm(0.975) / qnorm(0.95)` = 1.19: a true sd that much wider
#     than the normal's leaves its 95% interval covering 90%.
#   * `wide`, `qnorm(0.975) / qnorm(0.995)` = 0.76: that much narrower, 99%.
#   * `skew`, 0.45: the skewness that moves one tail of the interval out of
#     0.5-5%, the per-side form of the same band.
#
# Why that band. Bradley's (1978) liberal criterion -- an error rate within
# half and one and a half times nominal, 92.5-97.5% coverage -- is the usual
# bar for calling an interval procedure robust, but standard deviations from
# the correction this triggers, importance sampling to an effective sample of
# 200, carry about five per cent of Monte Carlo error, and the reference
# posteriors they were checked against about as much; inside Bradley's band
# the check would trigger on differences neither can resolve. Doubling the
# nominal error rate, or cutting it to a fifth, is outside it on both sides.
.ctNormalResidualBars <- function(coverage = c(0.90, 0.99)) {
  a <- stats::qnorm(0.975)
  ends <- stats::qnorm((1 + coverage) / 2)
  # A skew `kappa` adds `kappa z^3 / 6` to the log density, so the fall to the
  # interval's end on one side is `a^2 / 2 - kappa a^3 / 6`; the per-side
  # tails of (1 - coverage) / 2 are falls of `ends^2 / 2`.
  falls <- rev(ends)^2 / 2
  list(narrow = a / ends[1L], wide = a / ends[2L],
    skew = min(falls[1L] - a^2 / 2, a^2 / 2 - falls[2L]) * 6 / a^3,
    coverage = coverage)
}

ctOptimComputeUncertainty <- function(est, standata, sm, lpgFunc,
  uncertainty=c('hessian','checked','is','bootstrap','fullbootstrap',
    'sandwich','opg'),
  finishsamples=1000, cores=1, matsetup=NA, control=list(), verbose=0,
  scores=NULL, hessian=NULL, flatscreen=NULL){
  
  uncertainty <- match.arg(uncertainty)
  ctOptimCheckUncertaintyData(standata=standata, uncertainty=uncertainty,
    finishsamples=finishsamples, npars=length(est))
  if(is.null(control$ridge)) control$ridge <- 1e-8
  if(is.null(control$hessianStep)) control$hessianStep <- 1e-3
  
  base <- suppressMessages(suppressWarnings(lpgFunc(est)))
  base_gradient <- attributes(base)$gradient
  if(is.null(base_gradient) || any(!is.finite(base_gradient))) {
    base_gradient <- rep(0, length(est))
  }
  
  hessian_result <- NULL
  scoremat <- NULL
  draws <- NULL
  method_details <- list()

  if(uncertainty %in% c('hessian','checked','sandwich','bootstrap','is')){
    if(!is.null(hessian)){
      # An exact Hessian supplied by the caller -- see .ctBackendHessian(),
      # which gets one from the julia engine by differentiating its own
      # reverse-mode gradient. There is nothing to difference, so there is no
      # step to choose and no pair of one-sided estimates to reconcile.
      hess <- hessian
    } else {
      message('Estimating Hessian')
      # Both directions on one progress line (see numericHessianFunc()).
      progress <- .ctBackendProgressSink(0)
      hess1 <- numericHessianFunc(pars=est, step=control$hessianStep,
        verbose=verbose, directions=1, lpgFunc=lpgFunc,
        base_value=base[1], base_gradient=base_gradient, progress=progress)
      hess2 <- numericHessianFunc(pars=est, step=control$hessianStep,
        verbose=verbose, directions=-1, lpgFunc=lpgFunc,
        base_value=base[1], base_gradient=base_gradient, progress=progress)
      if (!is.null(progress)) progress('', 'break')
      hessian_result <- processHessianMatrices(hess1, hess2, matsetup)
      hess <- hessian_result$hess
    }
    # Which of the flat directions in this curvature the likelihood is really
    # flat along, measured rather than inferred from the eigenvalue. Costs
    # nothing on a fit with no flat direction -- the screen returns before
    # evaluating anything -- and is what keeps the answer from depending on
    # where along such a direction the optimiser stopped. See
    # `.ctOptimFlatDirectionScreen()`.
    #
    # Only on the curvature routes. `opg`, `sandwich` and `bootstrap` build
    # their matrix from score contributions rather than from the likelihood's
    # own second derivatives, so walking the likelihood along an eigenvector of
    # *that* is not the question this answers.
    #
    # `control$flatScreen = FALSE` turns it off, the same shape as
    # `analyticHessian`: a caller who wants the eigenvalue rule on its own --
    # to reproduce an older result, or to measure what this is worth -- has
    # asked for it, and accepting the argument and ignoring it would be worse
    # than either answer.
    #
    # On julia the engine has walked these directions already, in the fit's
    # finish or on this Hessian now (`flatscreen`, `.ctBackendFlatScreen()`),
    # once for the escape, the certification's probe and this screen's
    # verdicts (`_ctsem_flat_walk`); R walks them only where it could not.
    walked <- if(identical(control$flatScreen, FALSE) || !is.function(flatscreen))
      FALSE else flatscreen(hess)
    screen <- if(identical(control$flatScreen, FALSE)) NULL else
      if(!isFALSE(walked)) walked else
      .ctOptimFlatDirectionScreen(-(hess + t(hess)) / 2, lpgFunc, est,
        progress = .ctBackendProgressSink(verbose))
    # The routes that draw from this covariance give the directions it holds at
    # no width one measured along the likelihood, leaving those the screen
    # found flat held; the others report the projection. See
    # `.ctOptimZeroWidth()`.
    widen <- if(uncertainty %in% c('checked', 'is')) function(cov)
      .ctOptimZeroWidth(cov, lpgFunc, est, flat = if(!is.null(screen) &&
          any(screen$flat)) screen$eig$vectors[, screen$flat, drop = FALSE])
    # A stan fit's reports have no rule for a direction left out, and print a
    # narrow interval along it, so there only the eigenvalue rule leaves one out.
    nocurvature <- if(is.function(flatscreen)) .ctOptimNoCurvatureRtol(screen) else
      .ctFlatDirectionRtol()
    cov <- ctOptimCovFromHessian(hess, ridge=control$ridge, rtol=nocurvature,
      screen=screen, widen=widen)
    # A point better than the estimate, found while asking a different
    # question. Reported whether or not anything was confirmed flat: it says
    # the fit is not at a maximum, which is a more serious finding than
    # anything else this stage produces.
    if(!is.null(screen) && screen$gain > 0) {
      method_details$notmaximum <- list(gain = screen$gain,
        point = screen$point, direction = screen$direction)
    }
    # Kept whenever the screen asked anything, flat or not, so a reader can
    # tell "asked, and nothing was flat" from "never asked". The vectors are
    # the confirmed directions themselves -- at most `maxdirections` columns --
    # because the identifiability report names what this confirmed, and a
    # direction is only nameable by its loadings.
    if(!is.null(screen)) {
      method_details$flatdirections <- list(
        n = sum(screen$flat), bar = screen$bar, lengths = screen$lengths,
        rtol = screen$rtol, candidates = length(screen$candidates),
        # The relative curvature at or below which the covariance left a
        # direction out, walked flat or not.
        nocurvature = nocurvature,
        evaluations = screen$evaluations, walked = isTRUE(screen$walked),
        change = screen$change[screen$flat],
        eigenvalue = screen$eig$values[screen$flat] /
          max(screen$eig$values),
        vectors = screen$eig$vectors[, screen$flat, drop = FALSE])
    }
    # Where this normal misstates the posterior, from gradients at draws from
    # it; `.ctOptimDrawSamples()` importance samples those directions. See
    # `.ctOptimNormalCheck()`.
    # `'hessian'` with `control$check` makes the same check without the
    # centre's pairs, which it would not read, and only records it: the curvature's normal is reported as it is, and the check says
    # whether the posterior departs from it (a fit's development default,
    # `ctFit()`).
    # It runs after the optimisation, so whatever stops it must not stop the
    # fit: a LAPACK failure in it once lost a fit whose optimisation had
    # finished. A check that fails is recorded as such (`failed`), and the
    # intervals are the curvature's normal, as without the check.
    if(uncertainty == 'checked' ||
        (uncertainty == 'hessian' && isTRUE(control$check))) {
      # On a variational fit the check's draws are solved roughly, and the
      # fit's own tolerance is back before anything else evaluates.
      rough <- .ctVariationalRoughCheck(lpgFunc)
      on.exit(rough(), add = TRUE)
      method_details$normalcheck <- tryCatch(.ctOptimNormalCheck(.ctJuliaOr(
        .ctImisGradient(lpgFunc), attr(.ctImisPointGradbatch(lpgFunc), 'gradbatch')),
        est, cov, centre = uncertainty == 'checked',
        progress = .ctBackendProgressSink(verbose)),
        error = function(e) {
          warning("The interval check could not be made (", conditionMessage(e),
            "); intervals are from the curvature at the estimate.", call. = FALSE)
          list(failed = conditionMessage(e))
        })
      rough()
      # The widths its pairs measured where it samples nothing
      # (`.ctNormalSpread()`).
      if(uncertainty == 'checked' && !is.null(method_details$normalcheck$spread))
        cov <- ctOptimSafeCov(method_details$normalcheck$spread$cov)
    }
  }
  
  if(uncertainty == 'opg'){
    message('Estimating score / OPG covariance')
    score_hessian <- bootstrapHessian(standata=standata, sm=sm, est=est,
      finishsamples=finishsamples, cores=cores, scores=scores)
    hess <- score_hessian$hess
    scoremat <- score_hessian$scores
    cov <- ctOptimCovFromHessian(hess, ridge=control$ridge)
    method_details$opg <- list(
      note='OPG-style information estimate; local prior curvature is not represented unless it appears in score variability.'
    )
  }
  
  if(uncertainty == 'fullbootstrap'){
    message('Fitting full bootstrap refits')
    fullbootstrap <- ctOptimFullBootstrapDraws(est=est, standata=standata,
      sm=sm, n=finishsamples, cores=cores, control=control,
      verbose=verbose)
    draws <- fullbootstrap$draws
    cov <- ctOptimSafeCov(stats::cov(draws), ridge=control$ridge)
    method_details$fullbootstrap <- fullbootstrap
    method_details$fullbootstrap$draws <- NULL
  }
  
  if(uncertainty %in% c('sandwich','bootstrap')){
    message('Computing score contributions')
    scoremat <- ctOptimScoreMatrix(standata=standata, sm=sm, est=est,
      cores=cores, scores=scores)
    centered <- scale(scoremat, center=TRUE, scale=FALSE)
    meat <- crossprod(centered)
    if(uncertainty == 'sandwich'){
      cov <- cov %*% meat %*% cov
      cov <- ctOptimSafeCov(cov, ridge=control$ridge)
    } else {
      draws <- ctOptimBootstrapDraws(est=est, cov=cov, scores=scoremat,
        n=finishsamples)
      cov <- ctOptimSafeCov(stats::cov(draws), ridge=control$ridge)
    }
  }
  
  covDiagnostics <- attr(cov, 'ctOptimCovFromHessian')
  if(!is.null(covDiagnostics)) method_details$covariance <- covDiagnostics
  
  if(!is.null(hessian)) method_details$hessian <- list(
    source='exact, by forward-mode differentiation of the reverse-mode gradient')
  list(method=uncertainty, cov=cov,
    hessian=if(exists('hess')) hess else NULL,
    scores=scoremat, draws=draws, base_value=base[1],
    base_gradient=base_gradient, details=method_details)
}

ctOptimUpdateTransformed <- function(fit, samples, cores=1){
  savesubjectmatrices <- fit$standata$savesubjectmatrices
  sdat <- fit$standata
  if(!as.logical(savesubjectmatrices)) sdat <- standatact_specificsubjects(sdat, 1)
  fit$stanfit$transformedpars <- stan_constrainsamples(sm=fit$stanmodel,
    standata=sdat, savesubjectmatrices=savesubjectmatrices,
    savescores=fit$standata$savescores,
    dokalman=as.logical(savesubjectmatrices), samples=samples,
    cores=cores, quiet=TRUE)
  sds <- try(suppressWarnings(sqrt(diag(fit$stanfit$cov))), silent=TRUE)
  if('try-error' %in% class(sds)) sds <- rep(NA_real_, length(fit$stanfit$rawest))
  smf <- stan_reinitsf(fit$stanmodel, fit$standata)
  fit$stanfit$transformedpars_old <- NA
  try(fit$stanfit$transformedpars_old <- cbind(
    unlist(rstan::constrain_pars(smf, upars=fit$stanfit$rawest - 1.96 * sds)),
    unlist(rstan::constrain_pars(smf, upars=fit$stanfit$rawest)),
    unlist(rstan::constrain_pars(smf, upars=fit$stanfit$rawest + 1.96 * sds))),
    silent=TRUE)
  try(colnames(fit$stanfit$transformedpars_old) <- c('2.5%','mean','97.5%'),
    silent=TRUE)
  fit
}

ctOptimDataLpgFunc <- function(sm, standata, cores=1){
  cores <- suppressWarnings(as.integer(cores[1]))
  if(!is.finite(cores) || is.na(cores) || cores < 1) cores <- 1L
  cores <- min(cores, length(unique(standata$subject)))
  
  if(cores <= 1){
    smuse <- sm
    if(!is.null(standata$recompile) && standata$recompile == 0) {
      smuse <- utils::getFromNamespace("stanmodels", "ctsem")$ctsm
    }
    smf <- stan_reinitsf(smuse, standata)
    lpg <- function(parm){
      out <- try(rstan::log_prob(smf, upars=parm, adjust_transform=TRUE,
        gradient=TRUE), silent=FALSE)
      if('try-error' %in% class(out) || is.nan(out)) {
        out <- -1e100
        attributes(out) <- list(gradient=rep(0, length(parm)))
      }
      out
    }
    return(list(lpg=lpg, cl=NULL, standata=standata, cores=1L))
  }
  
  smfile <- ''
  if(standata$recompile > 0){
    smfile <- file.path(tempdir(), paste0('ctsem_sm_',
      ceiling(stats::runif(1, 0, 100000)), '.rda'))
    save(sm, file=smfile, eval.promises=FALSE, precheck=FALSE)
  }
  cl <- makeClusterID(cores)
  parallelStanSetup(cl=cl, standata=standata, split=TRUE,
    smfile=if(standata$recompile > 0) smfile else '')
  lpg <- function(parm){
    clusterIDexport(cl, 'parm')
    out2 <- parallel::clusterEvalQ(cl=cl, parlp(parm))
    out <- try(sum(unlist(out2)), silent=TRUE)
    for(i in seq_along(out2)){
      if(i == 1) attributes(out)$gradient <- attributes(out2[[1]])$gradient
      if(i > 1) attributes(out)$gradient <-
          attributes(out)$gradient + attributes(out2[[i]])$gradient
    }
    if('try-error' %in% class(out) || is.nan(out)) {
      out <- -1e100
      attributes(out) <- list(gradient=rep(0, length(parm)))
    }
    out
  }
  list(lpg=lpg, cl=cl, standata=standata, cores=cores, smfile=smfile)
}

ctOptimFitLpgFunc <- function(fit, cores=1){
  standata <- fit$standata
  standata$savesubjectmatrices <- 0L
  ctOptimDataLpgFunc(sm=fit$stanmodel, standata=standata, cores=cores)
}

# Defined above that block, not between it and the function it documents.
# Roxygen attaches a block to whatever definition follows it, so sitting
# below it cost `ctOptimUncertainty` its export: a regenerated NAMESPACE
# carried `export(.ctResolveDraws)` in its place, un-exporting a documented
# user-facing function that three error messages tell people to call.
# How samples are produced, given how the covariance was estimated.
#
# `uncertainty` and `draws` are not independent, and pretending otherwise is
# what made this confusing: `uncertainty='is'` *is* importance sampling, so
# `draws='normal'` alongside it was accepted, warned about, and then overridden
# -- the argument appeared to be a choice and was not. It is now derived, and an
# incompatible request is an error rather than a warning about something the
# code went on to ignore.
# `'surrogate'` shipped in 3.11.1 and is gone: refused by name, so a script
# written for it is told what replaced it rather than handed match.arg's list.
.ctUncertaintyRemoved <- function(uncertainty) {
  if(identical(uncertainty, 'surrogate')) stop("uncertainty = 'surrogate' ",
    "was removed in ctsem 4.0.0. uncertainty = 'checked' does what it ",
    "approximated: it checks the Hessian's normal over the posterior's own ",
    "width and corrects it where it is wrong.", call.=FALSE)
}

.ctResolveDraws <- function(uncertainty, draws) {
  implied <- switch(uncertainty,
    is = 'imis',
    checked = 'imis',
    bootstrap = 'empirical',
    fullbootstrap = 'empirical',
    'normal')
  if(identical(draws, 'auto')) return(implied)
  if(!identical(draws, implied)) {
    stop("uncertainty='", uncertainty, "' produces draws by '", implied,
      "', so draws='", draws, "' cannot be honoured. Pass draws='auto' (the ",
      "default) or draws='", implied, "'.", call.=FALSE)
  }
  draws
}

# Which of `parameters` a posterior is improper along: each walked out on
# both sides along its profile (`.ctImisPaths()`: the others at their
# conditional mode, to 96 standard errors of the curvature `cov`, stopping
# once the density has fallen 8 below the mode's), and one not fallen off at
# the last rung reported, as parameter times side (negative below). Run only
# where a parameter has no prior: with one the walk would stop on its tail,
# and a long plateau the prior bounds is mass a sampler should find.
# The 12-subject image model under `priors = FALSE` is the case: its
# diffusion and population sd each lose 3 nats on a plateau running to raw
# minus infinity, and 'checked' weighed whichever reach of it its draws
# covered, so its intervals there followed the seed.
# (review/UNCERTAINTY-checked-improper-2026-10-24.md)
#
# The normal's covariance can be singular -- directions the flat screen held
# at no width -- and the paths take its inverse as the metric of the others'
# Newton steps (`imis_is()` hands them the identified subspace's instead). Its
# eigenvalues are floored at the flat-direction tolerance, a precision that
# holds those directions where they are. A walk that fails says nothing about
# the posterior, and 'checked' goes on as without it, saying so (`failed`).
#
# Without `.ctImisPaths()`'s early stop (`heavy`), which ends a path that has
# fallen more than 2.7 at its first rung: that keeps 'is''s search cheap, and
# here it hid every plateau deeper than 2.7 below the mode, which is still a
# plateau a flat prior gives infinite mass (a bump on a floor 3.0 and 4.6
# down went unflagged).
#
# Each rung's conditional mode is found to a tenth of a nat (`tol`), not the
# thousandth 'is''s search holds its proposal's points to: what the walk
# decides on is the density's fall against `maxdrop` (8), and a rung's point
# is only where the next starts. Most of the walk's time was those Newton
# steps' evaluations; at 0.1 jflat's took 5.1 s against 11.8, gB8's 6.2
# against 20.1, each finding the same (scripts/fit-review-2026-10/walk_probe.R,
# local).
.ctImproperParameters <- function(lpg, est, cov, parameters) {
  if (!length(parameters)) return(NULL)
  gradfun <- .ctJuliaOr(attr(lpg, 'fullgradbatch'), .ctImisGradient(lpg))
  if (!is.function(gradfun)) return(list(failed = "the density has no gradient"))
  tryCatch({
    eig <- eigen((cov + t(cov)) / 2, symmetric = TRUE)
    S <- eig$vectors %*% (t(eig$vectors) *
      pmax(eig$values, .ctFlatDirectionRtol() * max(eig$values)))
    paths <- .ctImisPaths(gradfun, .ctImisEvaluator(lpg), as.numeric(est), S,
      which = parameters, heavy = Inf, tol = 0.1)
    list(reaches = paths$reachesLimit, limit = paths$limit,
      gradients = paths$gradients, calls = paths$calls)
  }, error = function(e) list(failed = conditionMessage(e)))
}

# 'checked''s guard against an improper posterior, given the directions it is
# about to sample (columns of `directions`, in the parameters, at the scale of
# the normal `cov`, with their `widths`) and the centre it placed the normal
# at: the parameters in `flagged` and those the directions hold most of the
# normal's variance of are walked (`.ctImproperParameters()`), less those
# `state` says were walked already, and every parameter found improper so far
# is held, its conditional direction under `cov` taken out of the sampled
# ones (`.ctHoldOff()`). Called before DAIS and again on its recheck, which
# can name a parameter the first check did not: on the image model DAIS
# widened the initial variance, the recheck named it, and its plateau at zero
# made that sd 0.35-0.80 by seed where the curvature's is 0.16. A message,
# not a warning, names what each call newly found: these parameters have no
# prior, so the posterior an ML fit's intervals could have reported does not
# exist there, and the curvature's -- the Wald interval -- is what such a fit
# reports anyway; a small fit without priors held all seven of its parameters
# and warned on every call (Charles, 2026-10-25).
.ctImproperGuard <- function(lpg, est, cov, directions, widths, centre, flagged,
  parnames = NULL, state = list(walked = integer(), parameters = integer(),
    reaches = integer(), gradients = 0L, calls = 0L, limit = NA_real_)) {
  share <- rowSums(directions^2) / pmax(diag(cov), .Machine$double.xmin)
  walk <- setdiff(sort(unique(c(flagged, which(share > 0.5)))), state$walked)
  found <- .ctImproperParameters(lpg, est, cov, walk)
  # A walk that could not run walked nothing: said once, and recorded, so a
  # disabled guard does not read as one that found the posterior proper.
  if (!is.null(found$failed)) {
    message("'checked' could not check its directions for an improper posterior (",
      found$failed, "); it goes on without that check.")
    state$failed <- c(state$failed, found$failed)
    found <- NULL
    walk <- integer()
  }
  state$walked <- sort(c(state$walked, walk))
  state$gradients <- state$gradients + .ctJuliaOr(found$gradients, 0L)
  state$calls <- state$calls + .ctJuliaOr(found$calls, 0L)
  if (!is.null(found$limit)) state$limit <- found$limit
  new <- found$reaches
  if (length(new)) {
    named <- if (length(parnames) == length(est)) parnames else paste0('par', seq_along(est))
    j <- unique(abs(new))
    message('The posterior had not fallen off ', state$limit, ' standard errors out ',
      'along ', paste0(named[abs(new)], ifelse(new < 0, ' (below)', ' (above)'),
        collapse = ', '), ': with no prior there it is improper, so the intervals ',
      'along ', if (length(j) > 1) 'them' else 'it', " are the curvature's at the ",
      'estimate. priors = TRUE gives a proper posterior.')
    state$reaches <- c(state$reaches, new)
    state$parameters <- sort(unique(c(state$parameters, j)))
  }
  if (length(state$parameters) && NCOL(directions)) {
    held <- .ctHoldOff(directions, widths, cov, cov[, state$parameters, drop = FALSE],
      centre, est)
    directions <- held$directions
    widths <- held$widths
    centre <- held$centre
  }
  list(directions = directions, widths = widths, centre = centre, state = state)
}

# The directions 'checked' samples (columns of `directions`, in the
# parameters, at the scale of the normal `cov`, with their `widths`) and the
# centre it placed the normal at, with the directions in `hold` (columns, in
# the parameters) taken out, as the engine's DAIS holds them
# (`_dais_held_basis`): the sampled span's part outside them, each direction
# at the width the check's covariance gives it there, and the centre's move
# from `est` along them undone. A direction mostly inside `hold` -- under a
# tenth of it outside -- is dropped.
.ctHoldOff <- function(directions, widths, cov, hold, centre, est) {
  eig <- .ctEigenSym(cov)
  keep <- eig$values > .ctFlatDirectionRtol() * max(eig$values)
  V <- eig$vectors[, keep, drop = FALSE]
  sq <- sqrt(eig$values[keep])
  whiten <- function(M) crossprod(V, as.matrix(M)) / sq
  hs <- svd(whiten(hold))
  U <- hs$u[, hs$d > 1e-7 * max(hs$d, 0), drop = FALSE]
  off <- function(M) M - U %*% crossprod(U, M)
  Vz <- whiten(directions)
  Cz <- diag(nrow(Vz)) + Vz %*% (t(Vz) * (widths - 1))
  left <- if (ncol(Vz)) svd(off(Vz)) else list(d = numeric(), u = Vz)
  Un <- left$u[, left$d > 0.1, drop = FALSE]
  shift <- whiten(centre - est)
  list(directions = .ctSignedVectors(sweep(V, 2, sq, "*") %*% Un),
    widths = if (ncol(Un)) colSums(Un * (Cz %*% Un)) else numeric(),
    centre = as.numeric(centre - sweep(V, 2, sq, "*") %*% (U %*% crossprod(U, shift))))
}

# uncertainty='redraw': redraw from the covariance the fit already carries.
#
# Every other method here builds a covariance out of model evaluations -- 2*npar
# log-probability/gradient calls for the finite-difference Hessian, more for the
# score and bootstrap methods -- and then draws from it. Asking for a different
# number of draws is not asking for that work again: the draws are iid from a
# covariance that has not changed, so this path costs no model evaluations at
# all on either backend.
#
# It replaces `ctFitAddSamples()`, which did the same thing on stan alone and
# appended rather than replaced. Appending is what makes it stan-only in spirit
# as well as in code: the rows already on the fit may have come from `is` or
# `bootstrap`, and adding normal draws to those leaves a posterior that is part
# one distribution and part another, with nothing recording the mixture.
# Replacing them cannot do that, and the warning below says when the previous
# draws were of a kind this cannot reproduce.
# Turn a computed covariance into the draws a fit reports, given which kind of
# draws were asked for.
#
# This was written twice -- once in `ctOptimUncertainty()`'s stan branch and
# once in `.ctBackendUncertainty()` -- around the same shared core
# (`ctOptimComputeUncertainty()`), in the same order, with the same five
# `imis*` constants filled in by hand on each side. The julia copy's comment
# records what that cost: `empirical` was missing there, so
# `uncertainty='bootstrap'` fell through to normal draws while recording
# `draws='empirical'`, and nothing looked wrong because the *covariance* was
# still the bootstrap's.
#
# The two genuine differences are arguments here rather than hardcoded
# constants, so that the divergence is visible in one place instead of being
# two similar-looking blocks:
#
#   `backend` -- the proposal's scale (`.ctImisProposalDefaults()`): stan's
#   1.1/1.1, julia's 1.5/1.2 where the proposal starts at the curvature's
#   normal ('is') and 1.1/1.1 where it starts at the widths the check measured
#   ('checked').
#
#   `lpg` -- where the log density comes from. Value-only on julia, because
#   `imis_is` reads the log probability and nothing else, so a `lpgFunc` that
#   also computes a reverse pass per draw has that work thrown away.
#
#   `tailremedy` -- how to sample the posterior itself when the weights' Pareto
#   k says reweighting cannot (see `.ctOptimImisReport()`), which is spelled
#   differently on each backend.
#
# @return list(samples, uncertaintyfit, control) -- `control` comes back
#   because the defaults filled in here are what gets recorded in `$settings`.
# `proper = FALSE` says the fit's prior does not cover every parameter, so the
# posterior may be improper where the data leave one flat: 'checked' then
# walks the parameters its check flags (`.ctImproperParameters()`) and holds
# the directions it finds improper at the curvature's width.
.ctOptimDrawSamples <- function(uncertaintyfit, draws, control, est,
  finishsamples, lpg, verbose = 0, parnames = NULL, proper = TRUE,
  backend = c('julia', 'stan'),
  tailremedy = 'Sample the posterior rather than reweighting an approximation to it.') {
  backend <- match.arg(backend)

  if (draws == 'empirical' && !is.null(uncertaintyfit$draws)) {
    return(list(samples = uncertaintyfit$draws, uncertaintyfit = uncertaintyfit,
      control = control, draws = draws))
  }
  checkedfit <- identical(uncertaintyfit$method, 'checked')
  place <- list(uncertaintyfit = uncertaintyfit,
    # `'checked'` samples only the directions its check named, and none when it
    # named none: the normal is then the answer.
    directions = if (checkedfit) uncertaintyfit$details$normalcheck$directions,
    widths = uncertaintyfit$details$normalcheck$widths,
    # And places its normal where the check put the posterior mean
    # (`.ctNormalCentre()`): the draws, the sampler's centre, and its fallback.
    # `est` stays the estimate the fit reports.
    centre = if (checkedfit) .ctJuliaOr(uncertaintyfit$details$normalcheck$centre, est) else est,
    guard = NULL, dais = NULL)
  # The placement's normal as the answer, with `control` as filled in so far.
  normal <- function(place) list(samples = ctOptimNormalDraws(place$centre,
    place$uncertaintyfit$cov, finishsamples), uncertaintyfit = place$uncertaintyfit,
    control = control, draws = 'normal')
  checked <- !is.null(place$directions)
  # A check that could not be made named nothing to sample (it warned).
  if (checkedfit && !is.null(uncertaintyfit$details$normalcheck$failed))
    return(normal(place))
  if (draws != 'imis' || (checked && !ncol(place$directions))) return(normal(place))

  # 'checked' starts at the widths its check measured, 'is' at the curvature.
  proposal <- .ctImisProposalDefaults(backend, measured = checked)
  if (is.null(control$imisScaleInit)) control$imisScaleInit <- proposal$scaleInit
  if (is.null(control$imisTailScale)) control$imisTailScale <- proposal$tailScale
  # t with 5 degrees of freedom, not normal: see `.ctImisProposalDefaults()`.
  if (is.null(control$imisDf)) control$imisDf <- proposal$df
  # `.ctEssTarget`, the one default every draw-producing route shares.
  if (is.null(control$isESS)) control$isESS <- .ctEssTarget
  named <- if (length(parnames) == length(est)) parnames else paste0('par', seq_along(est))

  if (checked) {
    # Where the prior leaves a parameter flat: the parameters whose intervals
    # the check says the normal misstates, and those the named directions hold
    # most of the normal's variance of, walked out. A direction found improper
    # is held at the normal's width and centred at the estimate, by the sampler
    # and by DAIS alike: no reweighting can represent mass that does not end.
    hold <- uncertaintyfit$details$flatdirections$vectors
    if (!proper) {
      place <- .ctPlaceGuard(place, lpg, est, uncertaintyfit$cov,
        uncertaintyfit$details$normalcheck$parameters, named)
      held <- place$guard$state$parameters
      if (length(held)) hold <- cbind(hold, uncertaintyfit$cov[, held, drop = FALSE])
      if (!ncol(place$directions)) return(normal(place))
    }
    # A density without a gradient, or without an engine (`.ctDaisEngine()`
    # then returns nothing), has no DAIS stage; `control$dais = FALSE` leaves
    # the Hessian's normal.
    if (!isFALSE(control$dais) && is.function(.ctImisGradient(lpg))) {
      place <- .ctPlaceDais(place, lpg, est, control, hold, named, verbose)
      if (!ncol(place$directions)) return(normal(place))
    }
  }
  .ctOptimImisSample(place, lpg, control, finishsamples, named, verbose,
    tailremedy, normal)
}

# The improper guard (`.ctImproperGuard()`) applied to a placement of
# 'checked''s normal: the directions, widths and centre it leaves, its state
# carried from the placement's earlier walk, and its record in the fit's
# details. `cov` is the normal the directions are scaled to, `flagged` the
# parameters the check said it misstates.
.ctPlaceGuard <- function(place, lpg, est, cov, flagged, named) {
  args <- list(lpg, est, cov, place$directions, place$widths, place$centre,
    flagged, named)
  if (!is.null(place$guard)) args$state <- place$guard$state
  guard <- do.call(.ctImproperGuard, args)
  place$directions <- guard$directions
  place$widths <- guard$widths
  place$centre <- guard$centre
  place$guard <- guard
  place$uncertaintyfit$details$improper <- guard$state
  place
}

# 'checked''s second stage, where its check named a direction: the normal moved
# to the posterior's moments (`ctsem_dais` in the engine, through
# `.ctDaisEngine()`) and checked again there. The recheck's directions are what
# is sampled, its centre and widths the normal held in the rest, and that
# normal is the answer where nothing is named or sampling fails; the improper
# guard, where it ran, walks again what the recheck names anew. The directions
# in `hold` -- those the flat screen confirmed, and any found improper -- are
# held at the normal's width: the data say nothing along them, and a
# moment-matching step has no fixed point there (see R/ctDais.R). The
# placement comes back unchanged, with DAIS's record, where DAIS was not used.
.ctPlaceDais <- function(place, lpg, est, control, hold, named, verbose) {
  dais <- .ctDaisEngine(lpg, place$centre, place$uncertaintyfit$cov, control,
    verbose = verbose, hold = hold)
  if (is.null(dais)) return(place)
  if (!isTRUE(dais$used)) {
    place$uncertaintyfit$details$dais <- dais
    return(place)
  }
  recheck <- .ctOptimNormalCheck(.ctImisGradient(lpg), dais$mean, dais$cov,
    progress = .ctBackendProgressSink(verbose))
  cov2 <- ctOptimSafeCov(if (!is.null(recheck$spread)) recheck$spread$cov else dais$cov)
  dais$check <- c(recheck[c('draws', 'unusable', 'slope', 'shape', 'widths',
    'parameters', 'centrescale', 'centredraws')],
    list(directions = ncol(recheck$directions)))
  # `mean` is the iteration's own; `centre` is where the recheck's step put
  # it, and `cov` the normal then held and reported.
  dais$cov <- cov2
  place$centre <- recheck$centre
  place$directions <- recheck$directions
  place$widths <- recheck$widths
  if (!is.null(place$guard) && ncol(place$directions))
    place <- .ctPlaceGuard(place, lpg, est, cov2, recheck$parameters, named)
  dais$centre <- place$centre
  place$uncertaintyfit$cov <- cov2
  place$uncertaintyfit$details$dais <- dais
  place$dais <- dais
  place
}

# Importance sampling from a placement (`.ctImisRun()`): of the directions
# 'checked' named about its normal, or of every parameter for 'is'. Its
# answer where the weights hold, checked against the density's gradient
# (`.ctSteinCheck()`); `normal(place)` where they do not, or where the sampler
# cannot run.
.ctOptimImisSample <- function(place, lpg, control, finishsamples, named,
  verbose, tailremedy, normal) {
  uncertaintyfit <- place$uncertaintyfit
  directions <- place$directions
  checked <- !is.null(directions)
  # `'checked'` samples a few directions, adapting by Newton components
  # (`.ctImisNewtonComponent()`) in small rounds and without the profile
  # paths, which walk every direction before the first round where the Newton
  # components go only where the draws show a shortfall. Evaluations to an
  # effective sample of 200 (a gradient as two; scripts/gsm-uncertainty-2026-10/
  # proto_gais*.R, dev1), paths and rounds of 300 without Newton components
  # against this: a ring 759 and 454, a five-dimensional shell 1770 and 916,
  # the 100-subject strong-shell Laplace fit 6632 and 1926, at like accuracy.
  if (is.null(control$isitersize)) control$isitersize <- if (checked) 100 else 1000
  # Rounds: 100 of 100 draws for `'checked'`. At 50, on a 266-parameter fit
  # whose check named 39 directions, sampling stopped at ESS 181 and Pareto k
  # 0.75, past the bar, and fell back to the normal; allowed more it reached
  # ESS 209 at k 0.59 a round or two later (scripts/gsm-uncertainty-2026-10/
  # e2e_scale_checked.R, seed 2).
  if (is.null(control$imisMaxIter)) control$imisMaxIter <- if (checked) 100 else 50
  # A budget in log density evaluations, a gradient at its price
  # (`.ctDensityGradientValues()`), when the
  # caller sets one (`control$imisBudget`): rounds stop there, and the report
  # says the target was not reached.
  budget <- .ctJuliaOr(control$imisBudget, Inf)
  fallback <- function(place) {
    out <- normal(place)
    out$control <- control
    out
  }

  # `.ctImisRun()` runs in the identified subspace of `uncertaintyfit$cov` when
  # it is rank deficient -- an individually varying parameter with no
  # individual differences behind it, and its raw correlations, are the usual
  # cause -- and passes straight through to `imis_is()` otherwise; see
  # `IS-importance-sampling-2026-09-06.md`. `lpg` value-only carries the batch
  # attribute `.ctBackendLpgFunc(fit, gradient=FALSE)` sets, whitened or not.
  is_res <- tryCatch(.ctImisRun(lpg, centre = place$centre, cov = uncertaintyfit$cov,
    directions = directions, widths = place$widths,
    complement = isTRUE(control[["imisComplement"]]),
    max_iter = control$imisMaxIter, scale_init = control$imisScaleInit,
    tail_scale = control$imisTailScale, df = control$imisDf,
    target_ess = control$isESS, n_batch = control$isitersize, cl = NA,
    finishsamples = finishsamples, paths = !checked, budget = budget,
    # `verbose > 0`, not TRUE: this printed IMIS iteration progress at
    # `verbose = 0`, so the one argument meant two things across the backends --
    # silence on julia, a page of output on stan.
    verbose = verbose > 0),
    # A sampler that cannot run -- a proposal covariance that is not finite,
    # where a population sd collapsed on a flat raw scale -- leaves the
    # Hessian's normal, said in a warning, rather than stopping the fit.
    ctImisNonFinite = function(e) e)
  if (inherits(is_res, "ctImisNonFinite")) {
    warning("Importance sampling could not run (", conditionMessage(is_res),
      "); the intervals are the Hessian's.", call. = FALSE)
    place$uncertaintyfit$details$importance_sampling <- list(used = FALSE,
      error = conditionMessage(is_res))
    return(fallback(place))
  }
  subspace <- attr(is_res, 'subspace')

  # `'checked'` keeps the Hessian's normal where its correction failed. Weights
  # past the Pareto k bar describe the proposal, not the posterior: on a shell
  # sampled within what the fit cost (a budget 'checked' once set) they rested
  # on one draw (ESS 1, k 40), and their covariance was a point, intervals far
  # narrower than the truth where the normal's are far wider and the check has
  # said so.
  if (checked) {
    k <- .ctImisParetoK(is_res)
    reliable <- if (is.finite(k)) k <= .ctImisParetoKBar() else
      isTRUE(is_res$ess >= control$isESS)
    if (!reliable) {
      involved <- uncertaintyfit$details$normalcheck$parameters
      warning('The normal approximation is unreliable for ',
        paste(named[involved], collapse = ', '), ': the posterior departs from it ',
        'there, and importance sampling could not correct it (Pareto k ',
        signif(k, 2), '). Their intervals are ', if (is.null(place$dais)) 'the Hessian\'s. ' else
          'the moment-matched normal\'s, from the check\'s iteration (DAIS). ', tailremedy,
        call. = FALSE)
      place$uncertaintyfit$details$importance_sampling <- list(ess = is_res$ess,
        pareto_k = k, used = FALSE, directions = ncol(directions),
        evaluations = is_res$evaluations, cost = is_res$cost,
        coreset = if (is.function(attr(lpg, 'coreset'))) attr(lpg, 'coreset')())
      return(fallback(place))
    }
  }

  stein <- .ctImisStein(is_res, lpg, uncertaintyfit$cov, named,
    held = place$guard$state$parameters, tailremedy = tailremedy)

  # Many directions sampled: which parameters they hold most of the normal's
  # variance of, since that is where the time went.
  if (checked && ncol(directions) >= .ctManyDirections) {
    share <- rowSums(directions^2) / pmax(diag(uncertaintyfit$cov), .Machine$double.xmin)
    held <- order(-share)[seq_len(sum(share > 0.5))]
    message("'checked' sampled ", ncol(directions), ' directions, holding most of the ',
      "normal's variance of ", length(held), ' parameters',
      if (length(held)) paste0(', chiefly ', paste(utils::head(named[held], 3), collapse = ', ')),
      '. A posterior this far from normal in so many directions can mean parameters ',
      'the data barely determine.')
  }

  samples <- is_res$theta
  uncertaintyfit$proposal_cov <- uncertaintyfit$cov
  # `$details$covariance` diagnoses the covariance `ctOptimComputeUncertainty()`
  # produced, which after this point is the *proposal* rather than the reported
  # one. Renaming it was done on stan and not on julia -- so a julia fit
  # corrected by importance sampling carried diagnostics describing a matrix it
  # was no longer reporting. Unconditional here, which changes that julia field
  # and nothing else.
  if (!is.null(uncertaintyfit$details$covariance)) {
    uncertaintyfit$details$proposal_covariance <- uncertaintyfit$details$covariance
    uncertaintyfit$details$covariance <- NULL
  }
  weighted <- !is.null(is_res$covariance) && all(is.finite(is_res$covariance))
  if (weighted) {
    uncertaintyfit$cov <- ctOptimSafeCov(is_res$covariance)
  } else if (nrow(samples) > 1) {
    uncertaintyfit$cov <- ctOptimSafeCov(stats::cov(samples))
  }
  uncertaintyfit$imis <- is_res
  report <- .ctOptimImisReport(is_res, control$isESS, weighted,
    tailremedy = tailremedy)
  uncertaintyfit$details$importance_sampling <- list(ess = is_res$ess,
    # NA when loo is not installed; see `.ctImisParetoK()`.
    pareto_k = report$k,
    df_used = is_res$df_used, weighted = weighted,
    covariance = if (weighted) 'weighted importance-sampling covariance' else
      'unweighted covariance of the resampled draws',
    # NULL on the ordinary fit, where nothing was held. Positional in the raw
    # parameter vector, as `ctOptimCovFromHessian()`'s `nullParameters` is,
    # because names are not attached to this vector until
    # `.ctFitNameRawUncertainty()` runs, further down the caller.
    subspace = if (is.null(subspace) || checked) NULL else list(
      nullDirections = subspace$nnull, heldParameters = subspace$nullParameters),
    # How many directions `'checked'` sampled; the normal held the rest.
    directions = if (checked) ncol(directions),
    used = TRUE,
    # How much it cost and what the profile-path search found: the log
    # density's evaluations, the rounds of draws, and the parameters (or
    # subspace directions) whose paths had a tail to follow; see `imis_is()`.
    evaluations = is_res$evaluations, rounds = nrow(is_res$rounds),
    paths = is_res$paths,
    # In full evaluations, a gradient at its price: below `evaluations` where a
    # coreset (`.ctCoresetLpg()`) stood in for the full sum, whose record
    # follows.
    cost = is_res$cost,
    # The volume tilt `'checked'` weighed the sampled directions with
    # (`.ctImisVolumeTilt()`): its length in the sampled directions' units,
    # its noise, and its gradients (in `cost`).
    tilt = is_res$tilt,
    # The draws against the density's gradient (`.ctSteinCheck()`), not in
    # `cost`.
    stein = stein,
    coreset = if (is.function(attr(lpg, 'coreset'))) attr(lpg, 'coreset')())

  list(samples = samples, uncertaintyfit = uncertaintyfit, control = control,
    draws = 'imis')
}

# The sampled answer checked against the density's own gradient, in the units
# of the normal `cov` it corrected (`.ctSteinCheck()`); the full density's
# where a coreset stands in for it. The sampler's own last check where it
# passed the draws it stopped with (`.ctImisSteinRecheck()`), so the gradients
# are not taken twice. Warns where the draws are off, except along the
# parameters in `held`: those the improper guard held at the curvature, whose
# draws are the normal's on purpose and whose warning has been given.
.ctImisStein <- function(is_res, lpg, cov, named, held = NULL, tailremedy) {
  fresh <- is.null(is_res$stein)
  stein <- if (fresh) .ctSteinCheck(.ctJuliaOr(attr(lpg, 'fullgradbatch'),
    attr(lpg, 'gradbatch')), is_res$theta, cov, ess = is_res$ess) else
    is_res$stein
  if (is.null(stein)) return(NULL)
  names(stein$meanerror) <- names(stein$z) <- names(stein$sdratio) <-
    names(stein$spreadz) <- named
  off <- .ctSteinOff(stein)
  for (f in c('mean', 'spread')) off[[f]] <- setdiff(off[[f]], held)
  if (length(off$mean) || length(off$spread)) {
    list3 <- function(i) paste0(paste(utils::head(named[i], 3), collapse = ', '),
      if (length(i) > 3) paste0(' and ', length(i) - 3, ' more'))
    warning('The sampled draws do not match the posterior\'s gradient ',
      '(Stein check): ', paste(c(
        if (length(off$mean)) paste0('the mean of ', list3(off$mean), ' is up to ',
          signif(stein$meanerror[off$mean[1L]], 2), ' sds off'),
        if (length(off$spread)) paste0('the spread of ', list3(off$spread), ' is ',
          signif(stein$sdratio[off$spread[1L]], 2), ' times what the gradient implies')),
        collapse = '; '), '. ', tailremedy, call. = FALSE)
  }
  # Every check's gradients, the sampler's included.
  stein$runs <- .ctJuliaOr(is_res$steinruns, 0L) + fresh
  stein$gradients <- (if (fresh) stein$gradients else 0L) +
    .ctJuliaOr(is_res$steingradients, 0L)
  stein
}

# Stein's identity as a check of a sampled answer: under the posterior,
# `E[grad lp] = 0` whatever its shape. At `n` of the answer's `draws`, the mean
# gradient whitened by `cov`'s factor `A` (the normal the sampler corrected,
# so in its sds) should be zero to within its error, each coordinate's sd over
# the draws times `sqrt(1 / n + 1 / ess)`: an importance sampler's resampled
# draws carry its effective sample, not their number. Where the posterior is
# near normal, `A A'` times the mean gradient is how far the answer's mean is
# from the posterior's, so each parameter's share of it, in that parameter's
# normal sd and with its noise taken out, is its mean's error.
#
# Returns the chi-square of the whitened mean gradient, its degrees of
# freedom and upper tail (`p`); per parameter, positionally, `z` and
# `meanerror`, the error in sds with its noise taken out where `z` reaches
# `.ctSteinBar$z` and 0 where it does not (where the normal is far off, as on
# a ring, `A A'` maps the gradient's spread to errors of several sds that
# the noise alone explains); `worst`, the parameter with the largest `z`, and
# its Bonferroni tail over the parameters (`worstp`); and the gradients
# spent. NULL without a gradient.
#
# Per parameter, not as one length: a parameter's error in its own sds is
# what its interval sees, and a length grows with the square root of the
# coordinates from shifts too small to matter in any one (a tenth of an sd
# in each of 266 is 1.6).
#
# The second identity, per parameter: `E[(x_i - m_i) d lp / d x_i] = -1`
# under the density, whatever `m` (integration by parts). Under an answer of
# covariance `S`, where the posterior is near normal with precision `P`, the
# draws' mean of `-(x_i - m_i) g_i` is `(S P)_ii`: parameter i's share of how
# much wider (above 1) or narrower the answer is than the posterior, squared.
# `sdratio` is its square root where its `spreadz` reaches `.ctSteinBar$z`, 1
# where it does not, with `spreadworst` and `spreadp` as for the mean. It is
# noisier than the mean's: at 100 draws and an ESS of 200 its standard error
# is about 0.17, so it resolves an answer about 30% too narrow or wide, not
# 10%.
#
# A one-sided check. A mean off by `delta` sds shows as a mean gradient of
# about `delta`, at z near `delta sqrt(ess)`; mass no draw reaches shows only
# through the density at its edge, so a pass certifies nothing about the
# tails (a re-check by gradients passed a funnel, a product and a crescent
# that importance sampling had missed parts of). On a 266-parameter Laplace
# fit it failed 'checked''s draws whose population loadings sat 0.6 sds from
# a SAEM reference and passed the reference, NUTS's draws and the corrected
# answers; on 90 answers for ten synthetic targets with exact references none
# fell below p = 0.001 (scripts/gsm-uncertainty-2026-10/calib_stein.R,
# proto_centre.R). Thinned SAEM draws fail it (ratio 3-4): their
# effective sample is below their count, which is what `ess` is for.
.ctSteinCheck <- function(gradbatch, draws, cov, ess = NULL, n = 100L,
  rtol = .ctFlatDirectionRtol(), retain = FALSE) {
  if (!is.function(gradbatch) || NROW(draws) < 2L) return(NULL)
  e <- eigen((cov + t(cov)) / 2, symmetric = TRUE)
  keep <- e$values > rtol * max(e$values)
  A <- sweep(e$vectors[, keep, drop = FALSE], 2, sqrt(e$values[keep]), '*')
  X <- as.matrix(draws)
  if (nrow(X) > n) X <- X[sort(sample.int(nrow(X), n)), , drop = FALSE]
  out <- gradbatch(X)
  G <- as.matrix(out$gradient)
  ok <- is.finite(out$value) & out$value > -1e99 & rowSums(!is.finite(G)) == 0
  if (sum(ok) < 2L) return(NULL)
  Gw <- G[ok, , drop = FALSE] %*% A
  m <- nrow(Gw)
  inflate <- 1 / m + if (length(ess) && is.finite(ess) && ess > 0) 1 / ess else 0
  chi2 <- sum(colMeans(Gw)^2 / pmax(apply(Gw, 2, stats::var) * inflate,
    .Machine$double.xmin))
  # Each draw's `A A' g`, per parameter in its normal sd.
  sds <- sqrt(rowSums(A^2))
  Y <- sweep(Gw %*% t(A), 2, pmax(sds, .Machine$double.xmin), '/')
  shift <- colMeans(Y)
  se <- sqrt(apply(Y, 2, stats::var) * inflate)
  z <- abs(shift) / pmax(se, .Machine$double.xmin)
  z[sds <= 0] <- 0
  meanerror <- ifelse(z >= .ctSteinBar$z, sqrt(pmax(0, shift^2 - se^2)), 0)
  worst <- which.max(z)
  Xo <- X[ok, , drop = FALSE]
  Ui <- -sweep(Xo, 2, colMeans(Xo)) * G[ok, , drop = FALSE]
  spread <- colMeans(Ui)
  spreadz <- abs(spread - 1) / pmax(sqrt(apply(Ui, 2, stats::var) * inflate),
    .Machine$double.xmin)
  spreadz[sds <= 0] <- 0
  sdratio <- ifelse(spreadz >= .ctSteinBar$z & spread > 0, sqrt(pmax(spread, 0)), 1)
  spreadworst <- which.max(spreadz)
  c(list(chi2 = chi2, df = ncol(A), p = stats::pchisq(chi2, ncol(A), lower.tail = FALSE),
    meanerror = meanerror, z = z, worst = worst,
    worstp = min(1, length(z) * 2 * stats::pnorm(-z[worst])),
    sdratio = sdratio, spreadz = spreadz, spreadworst = spreadworst,
    spreadp = min(1, length(spreadz) * 2 * stats::pnorm(-spreadz[spreadworst])),
    gradients = nrow(X)),
    if (retain) list(G = G[ok, , drop = FALSE], X = Xo))
}

# Which parameters `.ctSteinCheck()` finds off: `mean`, those whose mean is
# `.ctSteinBar$meanerror` or more of their normal sds off, and `spread`, those
# whose spread is under half or over twice the posterior's
# (`.ctSteinBar$spread`), each where the worst of its family is past
# `.ctSteinBar$p`; worst first.
#
# The spread's band is wide because its reading is a near-normal one, noisy
# and, on a skewed posterior, biased. On 100 log-gamma coordinates, at draws
# whose sds were within 12% of the truth, it read 0.74 of the spread at z
# 4.5, and 0.82 where the truth was 0.96; on a shell 0.59 where the truth was 0.82. On a
# product target it read 0.76 where the truth was 0.75. Read against the
# coverage band, it warned of an answer that was fine.
.ctSteinOff <- function(stein) {
  mean <- if (stein$worstp < .ctSteinBar$p)
    which(stein$meanerror >= .ctSteinBar$meanerror) else integer()
  spread <- if (stein$spreadp < .ctSteinBar$p)
    which(stein$sdratio != 1 & (stein$sdratio < .ctSteinBar$spread[1L] |
      stein$sdratio > .ctSteinBar$spread[2L])) else integer()
  list(mean = mean[order(-stein$meanerror[mean])],
    spread = spread[order(-abs(log(stein$sdratio[spread])))])
}

# When `.ctSteinCheck()` warns: the largest `z` past `p` (Bonferroni over the
# parameters), naming every parameter whose mean is `meanerror` or more of
# its normal sds off at `z` or more. On the 266-parameter fit this warned on
# the Hessian normal, merged 'checked' and a normal recentred by one step
# (their worst parameters 1.2-1.5 sds off, at z 4-17) and passed NUTS and
# the corrected sampler (0.14-0.32, Bonferroni tail 0.2-1).
.ctSteinBar <- list(p = 1e-3, meanerror = 0.5, z = 3, spread = c(0.5, 2))

# How many sampled directions `.ctOptimDrawSamples()` reports. On the
# 266-parameter fit of scripts/gsm-uncertainty-2026-10/scale_model.R, 16
# directions sampled in about 1,000 evaluations and 2 minutes, and 36-39 --
# two population dimensions the data do not support -- in 6,000-9,400 and
# 13-21 minutes.
.ctManyDirections <- 20L

.ctOptimStoredRedraw <- function(fit, finishsamples, cores, verbose=0){
  julia <- inherits(fit, 'ctJuliaFit')
  cov <- if(julia) fit$estimate$cov else fit$stanfit$cov
  est <- if(julia) as.numeric(fit$estimate$raw) else fit$stanfit$rawest
  if(is.null(cov) || !length(cov) || any(!is.finite(cov))) stop(
    "'redraw' draws again from the covariance already on the fit, and ",
    "this fit has no usable one. Run ctFitUncertainty() with a method that ",
    "computes one first -- 'hessian' is the default.", call.=FALSE)
  if(is.null(est) || length(est) != ncol(cov)) stop(
    "'redraw' needs the fit's raw estimate and stored covariance ",
    "to describe the same parameters; they do not.", call.=FALSE)

  uncertaintyfit <- if(julia) fit$uncertainty else fit$stanfit$uncertainty
  if(is.null(uncertaintyfit)) uncertaintyfit <- list(method='redraw', cov=cov)
  previousdraws <- uncertaintyfit$settings$draws
  if(!is.null(previousdraws) && !identical(previousdraws, 'normal')) {
    warning("This fit's draws came from '", previousdraws, "'; redrawing from ",
      "the stored covariance gives normal draws instead. Rerun with ",
      "uncertainty='", uncertaintyfit$settings$method, "' to keep them.",
      call.=FALSE)
  }

  # Where `'checked'` placed its normal (`.ctNormalCentre()`), so a redraw
  # describes the same distribution.
  centre <- uncertaintyfit$details$normalcheck$centre
  if (!identical(uncertaintyfit$settings$method, 'checked') ||
      length(centre) != length(est)) centre <- est
  samples <- ctOptimNormalDraws(centre, cov, finishsamples)

  # `method` keeps naming the method that produced the covariance, because that
  # is what every reader of it wants to know and it has not changed; `redrawn`
  # records that the draws were regenerated from it afterwards.
  uncertaintyfit$draws <- 'normal'
  uncertaintyfit$settings$method <- .ctJuliaOr(uncertaintyfit$settings$method,
    'redraw')
  uncertaintyfit$settings$draws <- 'normal'
  uncertaintyfit$settings$finishsamples <- finishsamples
  uncertaintyfit$settings$cores <- cores
  uncertaintyfit$settings$redrawn <- TRUE

  if(julia){
    fit$estimate$rawposterior <- samples
    fit <- .ctFitNameRawUncertainty(fit)
    fit$uncertainty <- uncertaintyfit
    fit$transformedpars <- .ctBackendConstrainCache(fit, fresh = TRUE)
    return(fit)
  }
  fit$stanfit$rawposterior <- samples
  fit <- .ctFitNameRawUncertainty(fit)
  fit$stanfit$uncertainty <- uncertaintyfit
  if(verbose > 0) message('Redrawing ', finishsamples,
    ' samples from the stored covariance')
  ctOptimUpdateTransformed(fit, samples=samples, cores=cores)
}

# `control$likelihood`: the density `uncertainty = 'is'` or `'checked'` draws
# against, or, for the quadrature hybrid, whose maximum the continuation
# certifies on its exact Hessian, whose curvature `'hessian'` reads. Nothing
# else reads one, so naming one for another method is refused rather than
# ignored.
.ctUncertaintyLikelihood <- function(uncertainty, likelihood) {
  if(is.null(likelihood)) return('fit')
  likelihood <- match.arg(likelihood, .ctBackendUncertaintyLikelihoods)
  methods <- if(identical(likelihood, 'quadrature')) c('hessian', 'is', 'checked') else
    c('is', 'checked')
  if(!identical(likelihood, 'fit') && !uncertainty %in% methods) stop(
    .ctLikelihoodWords(likelihood), " applies to method = ",
    paste0("'", methods[-length(methods)], "'", collapse = ", "), " or '",
    methods[length(methods)], "'.", call.=FALSE)
  likelihood
}

# How a user asks for the internal `likelihood`, for messages.
.ctLikelihoodWords <- function(likelihood) switch(as.character(likelihood),
  quadrature = "intoverpop = 'quadrature'", particle = "filter = 'particle'",
  "the fit's own likelihood")

#' Compute or sample a fit's uncertainty
#'
#' Recomputes the uncertainty of an optimised \code{\link{ctFit}} fit and
#' redraws its approximate parameter samples, or samples the posterior by
#' Markov chain Monte Carlo. \code{ctFit} calls this function at the end of an
#' optimised fit. \code{\link{ctOptimUncertainty}} is the previous name, kept
#' with the arguments it had in ctsem 3.11.1.
#'
#' Every method except \code{'sample'} writes approximate draws to
#' \code{$rawposterior}, drawn from a covariance fitted around the optimum,
#' and keeps the point estimate at the optimum. The exception is a method run
#' against a more exact likelihood (\code{intoverpop = 'quadrature'} or
#' \code{filter = 'particle'}), which moves the estimate to the corrected
#' point. \code{method = 'sample'} draws from the posterior itself by MCMC and
#' sets \code{$estimate$raw} to the median of each raw parameter's draws, as
#' \code{ctFit(sample = TRUE)} does. Both kinds of draws are stored in the
#' same place. A fit with an approximate uncertainty carries
#' \code{$uncertainty$settings}, and a sampled fit carries \code{$sample}.
#' Methods other than \code{'sample'} refuse a fit that has been sampled.
#' \code{'sample'} can be run again on a sampled fit to draw more.
#'
#' To change only the number of draws, use \code{method = 'redraw'}, which
#' redraws from the covariance the fit already carries.
#'
#' @section Methods:
#' \describe{
#' \item{\code{'checked'}}{Starts from the normal approximation given by the
#' Hessian, checks it against the gradient of the log posterior at draws from
#' that normal, and importance samples the directions in which the posterior
#' departs from it. A direction is sampled when it would make some
#' parameter's 95\% interval cover less than 90\% or more than 99\%, or put
#' either tail outside 0.5 to 5\%. The normal is centred at the posterior mean
#' the gradients point to, which differs from the estimate when the posterior
#' is skewed. The estimate itself stays as fitted, and \code{summary()}
#' reports it beside the draws. If nothing needs sampling, the checked
#' widths replace the Hessian's where they differ by 5\% or more. The sampled
#' draws are checked against the gradient (Stein's identity), and a warning
#' names any parameter whose mean still looks off by half a posterior sd or
#' more, or whose spread looks under half or over twice the posterior's.
#'
#' If the posterior follows a curved ridge that sampling cannot correct,
#' such as a loading vector whose length is well determined and whose
#' direction is not, the Hessian's normal is kept, with a warning naming the
#' parameters affected. In models with random effects, the intervals of a
#' population sd and of the effects it scales can stay too narrow without any
#' warning, so use \code{'sample'} for intervals to report. The check is
#' recorded in \code{$uncertainty$details$normalcheck}, and any sampling in
#' \code{$uncertainty$details$importance_sampling}.}
#' \item{\code{'hessian'}}{The default, as in \code{\link{ctFit}}: a normal
#' approximation from the Hessian at the estimate. The julia backend computes
#' the Hessian exactly, and stan by finite differences of the gradient. On
#' julia the interval check (\code{checks}) is made alongside and reported,
#' and the normal is left as it is.}
#' \item{\code{'bootstrap'}, \code{'sandwich'}, \code{'opg'}}{Built from each
#' subject's contribution to the score: \code{'bootstrap'} is a one-step score
#' bootstrap using the Hessian, \code{'sandwich'} the sandwich estimator
#' (Hessian bread, score covariance meat), and \code{'opg'} the outer product
#' of the scores. With a single subject the contributions of single
#' observations are used, with a warning. Fewer than ten subjects, or no more
#' score rows than parameters, also give a warning.}
#' \item{\code{'fullbootstrap'}}{Resamples subjects and re-optimises each
#' resample, starting from the estimate. Stan only.}
#' \item{\code{'is'}}{Adaptive importance sampling against the fit's own
#' objective. Each raw parameter is first profiled on both sides of the
#' estimate, from 3 to 96 standard errors, and a proposal component is added
#' wherever the profile shows a tail the curvature misses, such as the skewed
#' tail of a variance estimated from few subjects. Rounds of
#' \code{isitersize} draws from these multivariate t components then add
#' components where the weights are largest, until the effective sample size
#' reaches \code{isESS} and the Pareto k of the weights is below 0.7 (k needs
#' the loo package). The effective sample size, k, the number of evaluations
#' and the parameters with a tail are recorded in
#' \code{fit$uncertainty$details$importance_sampling}. A warning is given if k
#' is above 0.7, or if a parameter's profile has not dropped off by 96
#' standard errors, which suggests an improper posterior. If the Hessian
#' covariance is rank deficient, only the directions with curvature are
#' sampled, and the others are held at the estimate.
#'
#' On a fit whose random effects are integrated (\code{intoverpop =
#' 'laplace'} or \code{'augmented'}), \code{'is'} samples the approximate
#' marginal posterior the fit used. It corrects the shape of the normal
#' approximation, but not any error in the integration itself, such as the
#' Laplace approximation's for random effects on variances, in nonlinear
#' dynamics or with non-Gaussian indicators. It usually takes several times
#' as long as the fit.
#'
#' With \code{intoverpop = 'quadrature'} (julia, Laplace and variational
#' fits), \code{'is'}
#' and \code{'checked'} draw from a more exact density, in which the subjects
#' or groups flagged by the random-effects check are integrated by quadrature
#' (\code{control$nodes} per effect, 5 by default) and the rest by the
#' Laplace approximation. The quadrature is made fine enough that its error
#' moves no estimate by more than about \code{control$quadratureTolerance}
#' standard errors (0.5 by default), with each subject's or group's error
#' counted with its sign. A smaller value gives more accurate estimates and
#' takes longer: with thousands of subjects, 0.1 took several times as long.
#' The error of this density, and how far it can move the estimates, is
#' reported in \code{fit$laplace$correction$error} and in \code{summary()}. A fit that
#' was not refined when it was fitted is first re-optimised on this density,
#' unless \code{correctEstimate = FALSE}. With \code{'quadrature'},
#' \code{'hessian'} gives the Hessian of the refined fit at its optimum, as
#' \code{ctFit(intoverpop = 'quadrature')} does. If the refinement stops
#' short of its optimum, the Laplace fit's intervals are used, moved to the
#' new estimate.
#'
#' With \code{filter = 'particle'}, on fits whose random effects are not
#' integrated by Laplace, \code{'is'} replaces the Kalman filter's likelihood
#' by a particle filter's, as computed by \code{\link{ctParticleLik}}. Its
#' settings are entries of \code{control}: \code{particles} (1000),
#' \code{substeps} (10), \code{transition} (\code{'exponential'} or
#' \code{'euler'}) and \code{seed} (1, with draw \code{i} using
#' \code{seed + i - 1}). The proposal starts from the fit's covariance
#' widened by \code{imisScaleInit} (1.5) and runs at most \code{imisMaxIter}
#' (10) rounds of \code{isitersize} draws. The estimate moves to the weighted
#' posterior mean unless \code{correctEstimate = FALSE}. The result is
#' recorded in \code{fit$laplace$correction}, or for a particle filter in
#' \code{fit$particle_correction}. If few effective draws remain, the
#' approximation is too far from the target to correct by reweighting, and
#' \code{method = 'sample'} with \code{intoverpop = 'none'} should be used
#' instead.}
#' \item{\code{'redraw'}}{Computes nothing new. Redraws \code{finishsamples}
#' normal draws from the covariance already on the fit, leaves the
#' covariance, the Hessian and the recorded \code{method} unchanged, and sets
#' \code{$uncertainty$settings$redrawn = TRUE}. Gives a warning if the
#' existing draws came from \code{'is'} or a bootstrap, which normal draws
#' from the covariance do not reproduce.}
#' \item{\code{'sample'}}{Markov chain Monte Carlo, described in the next
#' section. Julia backend only.}
#' }
#' Methods that produce draws aim for an effective sample size of 200 unless
#' told otherwise: \code{minESS} for \code{'sample'}, which applies to every
#' parameter, and \code{isESS} for \code{'is'}. Each gives a warning if it
#' ends short of its target.
#'
#' @section Sampling (\code{method = 'sample'}):
#' Draws from the posterior by Markov chain Monte Carlo, as
#' \code{ctFit(backend = 'julia', sample = TRUE)} does and with the same
#' defaults. The settings are entries of \code{control}, and
#' \code{finishsamples} is not used. The main ones are \code{chains} (4),
#' \code{draws} (800, after warmup), \code{seed}, \code{saveEffects} (\code{FALSE}) and
#' \code{processes} (\code{FALSE}). \code{saveEffects = TRUE} keeps every draw
#' of every random effect in \code{fit$sample$effects}. Their means and sds
#' are always kept, in \code{fit$sample$effect_mean} and
#' \code{fit$sample$effect_sd}. Random effects are reported as each subject's
#' or group's deviation from the population value, on the raw scale.
#'
#' \emph{What is sampled} is the joint posterior of the population parameters
#' and the random effects, as for \code{ctFit(sample = TRUE)}, whichever
#' approximation the fit was optimised with. Random effects that the Kalman
#' filter integrates exactly (on intercepts, initial means, manifest means
#' and time dependent predictor effects, in a linear Gaussian model) are
#' integrated, and reported drawn from their exact conditional distribution.
#' The others are sampled. A fit made with \code{intoverpop = 'augmented'}
#' is sampled as the marginal posterior of the population parameters with the
#' random effects integrated by the Kalman filter, and can only be sampled
#' that way. The \code{intoverpop} argument takes \code{'none'} or
#' \code{'augmented'}. Missing values of time independent predictors are
#' sampled too, unless \code{tipredMissing} is \code{'impute'} in the fit's
#' \code{optimcontrol} or in \code{control}.
#'
#' \emph{The sampler.} \code{control$sampler} chooses it. The default,
#' \code{'nuts'}, is NUTS adapting through a transport map, which is learnt
#' in windows before any draws are kept and refined while it samples. It
#' takes its own warmup and does not use \code{warmup}. Without random
#' effects, and for an augmented fit, the map starts from the interval
#' check's estimate of the posterior, which is made first if the fit has
#' none. \code{map = FALSE} runs NUTS without learning a map. Its metric
#' then stays as it starts, \code{warmup} (200) iterations tune the step
#' size, and the maximum check is not made. Use it to compare the default
#' sampler's draws with a sampler that learns nothing.
#' \code{'smc'} is tempered
#' sequential Monte Carlo: it moves \code{particles} (200) draws from an
#' approximation to the posterior in stages, then starts \code{chains} chains
#' of NUTS through the learnt map from them, which stop by the same rules as
#' NUTS. A setting that the sampler does not use gives a warning.
#'
#' With no sampled random effects (no random effects, an augmented fit, or
#' random effects that the Kalman filter integrates) and at least two
#' subjects, \code{'nuts'} and \code{'smc'} evaluate a weighted subset of
#' the subjects for most steps and correct with the full density, so the
#' draws are exact. This is faster with many subjects. \code{coreset =
#' FALSE} evaluates every subject throughout.
#'
#' With \code{placeUnits = TRUE} the map finds each subject's most likely
#' random effects at every step. A step then costs about 10 to 20 times as
#' much, and this can help where the default samples slowly. It applies to
#' random effects at a single level.
#'
#' By default the map also learns a common scale for the random effects
#' (\code{unitScale}), learns how each subject's random effects depend on the
#' population parameters (\code{unitFunctions}), and keeps refining the map
#' while it samples (\code{keepLearning}). Each is \code{TRUE} by default and
#' usually makes sampling faster and more accurate. \code{unitFunctions}
#' learns from exact calculations made in batches, and makes no more once a
#' batch is not expected to save as much sampling time as it took. Setting
#' all three to \code{FALSE} gives the map without them. The map also follows
#' how the population parameters move each subject's random effects through
#' the model's equations (\code{cellCoupling}, \code{TRUE} by default). Set
#' it to \code{FALSE} to follow them by a linear approximation only.
#'
#' A fit made with \code{intoverstates = FALSE} is sampled over its latent
#' states as well, which needs many more draws for the same effective sample
#' size.
#'
#' \code{adapt_metric = TRUE} re-estimates NUTS's metric during a warmup of
#' 150 iterations or more. It applies with \code{map = FALSE}.
#' The chains start around the fit's estimate. If the random-effects check
#' finds that the Laplace
#' approximation moves an estimate by a standard error or more, the joint
#' posterior can lie far from that estimate, so the model is first fitted
#' again with \code{intoverpop = 'variational'}, from the Laplace estimate,
#' and the chains start at the variational estimate. A fit with no check on
#' record is checked first. Leaving
#' \code{'randomeffects'} out of \code{checks} starts the chains at the
#' Laplace estimate.
#'
#' \emph{When it stops.} A run stops once every parameter's effective sample
#' size reaches \code{minESS} (200) and R-hat is below \code{rhatTarget}
#' (1.01), or after \code{maxDraws} draws per chain. \code{maxDraws} is 10000
#' by default, or four times \code{draws} if \code{draws} is given.
#' \code{meanESS} adds a target for the average effective sample size, and
#' \code{minESS = 0} takes exactly \code{draws}.
#' A run that reaches \code{maxDraws} before the targets gives a warning.
#' Lower targets give a quicker, rougher posterior. As a guide, the
#' Monte Carlo error of a reported quantile is about
#' \code{1.96 * 2.1 / sqrt(ESS)} posterior sds at the 5\% and 95\% points and
#' \code{1.96 * 1.25 / sqrt(ESS)} at the median, and chains whose means differ
#' by \code{d} posterior sds give an R-hat of about \code{sqrt(1 + d^2)}.
#' With \code{minESS = 50} and \code{rhatTarget = 1.07} the error is about
#' half a posterior sd at the median and more in the tails, and with the
#' defaults about a fifth of a posterior sd at the median and two fifths in
#' the tails. In short runs, R-hat is usually the target that decides when
#' the run stops.
#'
#' \emph{Processes.} By default the chains run together in this session and
#' share its \code{cores}. With \code{processes = TRUE} they run in up to
#' \code{cores} worker processes, each starting its own Julia session. This is
#' typically slower than the default, because starting the sessions takes
#' longer than the run saves. Each worker runs its share of the
#' chains in turn, so four chains on two cores run two at a time. The worker
#' processes stay open for the next call, and
#' \code{\link{ctJuliaKill}('workers')} ends them.
#'
#' @section Backend differences:
#' The methods are the same on both backends, and the covariances they give
#' are comparable, but some details differ.
#'
#' \emph{Where the result is stored.} A \code{ctStanFit} gets
#' \code{fit$stanfit$cov}, \code{fit$stanfit$rawposterior} and
#' \code{fit$stanfit$uncertainty}, and a \code{ctJuliaFit} gets
#' \code{fit$estimate$cov}, \code{fit$estimate$se},
#' \code{fit$estimate$rawposterior} and \code{fit$uncertainty}. Both record
#' the settings used in \code{$uncertainty$settings}. The draws, covariance
#' and standard errors are labelled by raw parameter name, as is
#' \code{coef(fit)}, so \code{fit$estimate$se['drift']} or
#' \code{apply(fit$estimate$rawposterior, 2, quantile)} can be read by name.
#' The population sd and correlation parameters are named differently on the
#' two backends (\code{popsd_x} and \code{rawcor_x__y} on julia, \code{x_SD}
#' and \code{y_x_corr} on stan), and come in the same order.
#'
#' \emph{The Hessian.} Stan takes finite differences of its gradient with
#' one step size (\code{control$hessianStep}). Julia computes the Hessian
#' exactly, and \code{control$analyticHessian = FALSE} uses finite
#' differences instead, for comparison. The two agree to about 1e-4 on a well
#' conditioned model.
#'
#' \emph{Directions with no curvature.} A direction whose curvature is
#' negligible compared with the largest is left out when the Hessian is
#' inverted, and so is a direction along which the likelihood is flat
#' (changing by less than 1.92 over four raw units). On a julia fit a
#' curvature is also negligible when it is less than 1e-7 of the largest and
#' implies a change of less than 1.92 over four raw units, and a curvature small
#' enough to come from the gradient left at the estimate is first measured again
#' at the maximum. Parameters along such a direction get no standard error and
#' are named in \code{fit$identifiability}, and \code{$uncertainty$cov}
#' records which directions were left out.
#'
#' \emph{Whether the intervals are as wide as the curvature allows.} A julia
#' fit carries \code{fit$uncertainty$intervalcheck}, which compares each raw
#' parameter's standard error with \code{1/sqrt(information[i,i])}, the width
#' its own curvature gives. The ratio is 1 for a parameter separate from the
#' rest, and grows as the parameter becomes entangled with others. Above
#' about 100, the reported width reflects that entanglement more than the
#' data, and will differ between runs. \code{$nullmass} gives each
#' parameter's share of the directions left out of the inversion, and
#' \code{$unidentified} names the parameters with enough of it to have an
#' infinite variance. \code{summary()} reports their sd, interval and z as
#' \code{NA}, and those of every system matrix cell, threshold, population sd
#' and correlation that depends on them. \code{$directions} holds the
#' directions left out, one per column.
#'
#' \emph{Backend specific arguments.} \code{method = 'fullbootstrap'},
#' \code{control$bootstrapFitCores}, \code{control$bootstrapTol} and
#' \code{control$parsteps} are for stan only, and are refused on a
#' \code{ctJuliaFit}. \code{method = 'sample'} and
#' \code{control$analyticHessian} are for julia only. \code{cores} sets the
#' number of R worker processes on stan and of engine threads on julia. The
#' default importance sampling proposals also differ: \code{imisScaleInit} and
#' \code{imisTailScale} are 1.1 on stan and for \code{'checked'} on julia,
#' and 1.5 and 1.2 for \code{'is'} on julia. Set them explicitly to compare
#' the backends. Summaries of transformed parameters are updated on stan but
#' not on julia. The raw parameter covariance and draws are complete on both.
#'
#' @param fit An optimised \code{ctStanFit} or \code{ctJuliaFit}.
#' \code{method = 'sample'} also accepts a julia fit that has been sampled.
#' @param method How the posterior is described: \code{'hessian'} (the
#' default), \code{'checked'}, \code{'is'}, \code{'sample'},
#' \code{'sandwich'}, \code{'opg'}, \code{'bootstrap'},
#' \code{'fullbootstrap'} or \code{'redraw'}. See the Methods and Sampling
#' sections.
#' @param intoverpop How the random effects are integrated, with the values
#' of \code{\link{ctFit}}'s argument. \code{NULL} (the default) keeps the
#' fit's own. \code{'quadrature'} refines the fit by integrating numerically
#' the subjects or groups the random-effects check flags (Laplace and
#' variational fits), and by fitting again with the categorical indicators of
#' each row updated together (see \code{checks}). It describes the posterior
#' there, as \code{ctFit(intoverpop = 'quadrature')} does. It works with
#' \code{'hessian'}, \code{'checked'} and \code{'is'}. With
#' \code{method = 'sample'}, \code{'none'} samples the random effects
#' together with the parameters (see Sampling).
#' @param filter How the latent states are integrated: \code{'kalman'} (the
#' default), the fit's Kalman filter, or \code{'particle'}, a particle filter
#' (see \code{\link{ctParticleLik}}). \code{'particle'} works with
#' \code{method = 'is'}, on fits whose random effects are not integrated by
#' Laplace (see Methods).
#' @param checks Which checks to run, where the method does not replace them
#' itself: \code{TRUE} (the default) for all, \code{FALSE} for none, or any of
#' \code{'randomeffects'}, \code{'categorical'}, \code{'intervals'} and
#' \code{'maximum'}. The
#' random-effects check (julia, \code{intoverpop = 'laplace'}) scores the
#' Laplace approximation for each subject or group, and gives a message
#' suggesting a fit with \code{intoverpop = 'variational'} where integrating
#' the random effects more exactly would move an estimate, or a warning where
#' it would move one by a standard error or more. On a variational fit it
#' checks that approximation and suggests \code{intoverpop = 'quadrature'}.
#' A fit that has been checked already is not checked again. With
#' \code{method = 'sample'} on the joint posterior, a Laplace fit whose check
#' finds a move of a standard error or more is fitted again with
#' \code{intoverpop = 'variational'} first (see Sampling). The interval check (julia,
#' \code{method = 'hessian'}) compares the Hessian's normal approximation
#' with the posterior's gradients, records the result in
#' \code{$uncertainty$details$normalcheck}, and reports in a message and in
#' \code{summary()} when the posterior differs from the normal, suggesting
#' \code{method = 'sample'}. Both checks usually take seconds. With
#' \code{intoverpop = 'quadrature'} the interval check runs on the refined
#' fit, and on nested models can take longer than sampling.
#' \code{checks = 'randomeffects'} leaves it out. The categorical check
#' (julia) is for data with two or more categorical indicators observed in
#' the same row. The fit updates on these one at a time. The check updates on
#' them together at the estimate, and adds the difference to the log
#' likelihood, which is kept in \code{loglik_categorical}. It gives a message
#' if this would move an estimate by 0.1 standard errors or more, or a warning
#' from one standard error, and suggests \code{intoverpop = 'quadrature'}.
#' \code{fit$categorical} records the check. With many such rows it can take
#' a minute or more. The maximum check (julia,
#' \code{method = 'sample'} on the joint posterior) looks at where the
#' sampler's first draws are centred. If that is far from the estimate, it
#' optimises from there, and gives a warning if this reaches a higher log
#' posterior than the estimate's. The point is kept in
#' \code{$sample$maximumcheck$raw}. It costs nothing unless the draws are far
#' from the estimate. If the check was not made, printing \code{$sample} says
#' why, and \code{$sample$nomaximumcheck} holds the reason.
#' @param uncertainty,draws \code{ctOptimUncertainty()} only, with the
#' argument names of ctsem 3.11.1. \code{uncertainty} is \code{method}, and
#' \code{draws} (\code{'auto'}, \code{'normal'}, \code{'empirical'} or
#' \code{'imis'}) sets the kind of draws the method makes.
#' @param finishsamples Number of approximate raw parameter draws. If
#' \code{NULL}, the number already in the fit's raw posterior
#' (\code{fit$stanfit$rawposterior} for stan, \code{fit$estimate$rawposterior}
#' for julia) is used, or 1000 if there is none. Not used by
#' \code{'sample'}, which uses \code{control$draws}.
#' @param cores The most CPU cores the call uses at once, counting every
#' process it starts. On a \code{ctJuliaFit} this sets the number of engine
#' threads, up to the number the Julia session was started with, and with
#' \code{method = 'sample'} and \code{processes = TRUE} the cores are shared
#' between the worker processes. On a \code{ctStanFit}, more than one core
#' starts R worker processes, which are used only for \code{'fullbootstrap'}
#' and for \code{'is'} on data with a few thousand rows or more. Results are
#' reproducible at \code{cores = 1}, and agree to rounding error above it.
#' @param control List of method specific settings.
#'
#' \code{accuracy} (julia, every method except \code{'sample'}) is a target
#' accuracy in posterior sds. After the method runs, its own error estimate
#' is compared with it (for \code{'checked'} and \code{'is'}, the Stein
#' check's). If the method falls short, or has no error estimate
#' (\code{'hessian'} and the score methods), the fit is sampled to that
#' accuracy instead, with \code{minESS} and \code{rhatTarget} set from it:
#' 0.5 gives an effective sample size of about 125 and R-hat 1.07, and 0.3
#' about 350 and 1.025. The method finally used is the one reported, and
#' \code{$uncertainty$escalation} records what was done.
#'
#' For \code{method = 'sample'} the entries are the sampler settings in the
#' Sampling section: \code{chains}, \code{warmup}, \code{draws}, \code{seed},
#' \code{saveEffects}, \code{processes}, \code{tipredMissing},
#' \code{sampler}, \code{map}, \code{placeUnits}, \code{unitScale},
#' \code{unitFunctions}, \code{keepLearning}, \code{cellCoupling},
#' \code{particles},
#' \code{coreset},
#' \code{minESS}, \code{meanESS}, \code{rhatTarget}, \code{maxDraws},
#' \code{init_scale}, and for NUTS \code{maxdepth},
#' \code{target_accept} and \code{adapt_metric}. The entries below do not
#' apply to it.
#'
#' For the other methods, with their defaults: \code{ridge} (1e-8),
#' \code{hessianStep} (1e-3), \code{bootstrapFitCores} (1),
#' \code{bootstrapTol} (1e-5), \code{imisMaxIter} (50, or 100 for
#' \code{'checked'}), \code{imisScaleInit} (1.1, or 1.5 for \code{'is'} on
#' julia), \code{imisTailScale} (1.1, or 1.2 for \code{'is'} on julia),
#' \code{imisDf} (5, the degrees of freedom of the proposal's t components,
#' \code{Inf} for normal components), \code{isESS} (200) and
#' \code{isitersize} (1000, or 100 for \code{'checked'}). \code{imisBudget}
#' limits the number of log density evaluations importance sampling uses (no
#' limit by default). \code{imisComplement = TRUE} (\code{'checked'})
#' integrates over the other directions when weighting the sampled ones. This
#' is more accurate where the spread of the other parameters changes with the
#' sampled ones, as with the scale of a large covariance, and takes up to
#' seven times as many evaluations. On julia, importance sampling evaluates a
#' weighted subset of the subjects and corrects its weights where the subset
#' is inaccurate, and \code{coreset = FALSE} evaluates every subject instead.
#'
#' When the check of \code{'checked'} finds departures from the normal, the
#' normal is first moved to the posterior's mean and covariance by doubly
#' adaptive importance sampling (van den Boom, Cremaschi and Thiery 2026;
#' julia only) and checked again. \code{dais = FALSE} skips this step,
#' \code{daisDraws} sets its draws per iteration (by default the number of
#' parameters, between 64 and 256) and \code{daisMaxIter} its number of
#' iterations (150).
#'
#' \code{parsteps} keeps stepwise fixed raw parameters fixed (stan only).
#' \code{analyticHessian = FALSE} (julia only) uses a finite difference
#' Hessian. \code{flat = 'natural'} (\code{'checked'} and \code{'is'}, julia
#' only) gives parameters without a prior a flat prior on their natural
#' scale, for example on a standard deviation itself where the default is
#' flat on its log, so that a likelihood that levels off as an sd goes to
#' zero still gives a proper posterior. The estimate does not change.
#' \code{nodes}, \code{particles}, \code{substeps}, \code{transition},
#' \code{seed} and \code{correctEstimate}, for \code{intoverpop =
#' 'quadrature'} and \code{filter = 'particle'}, are described under Methods.
#' If the Hessian covariance needs numerical repair, a warning is given, with
#' details in \code{$uncertainty$details$covariance}.
#' @param verbose Integer from 0 to 2. 1 reports progress on a line that is
#'   overwritten. 2 keeps every progress line, and when sampling also prints what
#'   each stage of the sampler found.
#' @param ... Not used. Anything passed here is an error, since method
#' settings go in \code{control}.
#'
#' @return The fit, of the class it came in as. For every method except
#' \code{'sample'}, the method, kind of draws, number of draws, cores and
#' other settings used are recorded in
#' \code{fit$stanfit$uncertainty$settings} for a \code{ctStanFit} and in
#' \code{fit$uncertainty$settings} for a \code{ctJuliaFit}. See Backend
#' differences for the other parts each writes. For
#' \code{method = 'sample'}, a \code{ctJuliaFit} with the draws in
#' \code{estimate$rawposterior} and the chain diagnostics in \code{$sample}:
#' split R-hat and effective sample size per parameter, divergences, tree
#' depths, step sizes, E-BFMI (NUTS only), \code{sampler}, \code{converged},
#' \code{diagnosis}, and \code{target}, which names the posterior sampled.
#' A sample drawn by NUTS through the map also has \code{map}: the gradients
#' each effective draw cost, as a number and as a multiple of the cost on a
#' normal posterior of the same size, and how well the learnt map fits the
#' posterior.
#' This is what \code{ctFit(sample = TRUE)} returns too.
#' @seealso \code{\link{ctFitAddSamples}}, the deprecated stan only
#' predecessor of \code{method = 'redraw'}. \code{\link{ctFit}} with
#' \code{sample = TRUE} samples when fitting. \code{\link{ctParticleLik}}
#' measures the approximation a julia fit's filter makes, which
#' \code{filter = 'particle'} corrects.
#' @examples
#' # Redraw from the covariance already on the fit, evaluating no model:
#' fit <- ctFitUncertainty(ctstantestfit, method = 'redraw',
#'   finishsamples = 200)
#' fit$stanfit$uncertainty$settings$redrawn
#'
#' \donttest{
#' # The Hessian's normal, checked, and importance sampled where it is wrong
#' fit <- ctFitUncertainty(ctstantestfit, method = 'checked')
#' summary(fit)$popmeans
#'
#' # Needs a working julia backend, so the example is inert where Julia is
#' # absent -- including on CRAN, whose check machines have none.
#' if (isTRUE(ctJuliaStatus()$available)) {
#'   model <- ctModel(type = 'ct', manifestNames = 'Y1', latentNames = 'eta1',
#'     LAMBDA = matrix(1))
#'   model$pars$indvarying <- FALSE
#'   jfit <- ctFit(ctsemtestdat, model, backend = 'julia', cores = 1,
#'     priors = TRUE)
#'   # Posterior draws by MCMC, with lower targets for a quick look
#'   jfit <- ctFitUncertainty(jfit, method = 'sample', cores = 1,
#'     control = list(chains = 2, minESS = 50, rhatTarget = 1.05))
#'   print(jfit$sample)
#'   # Julia keeps running between calls, holding what it has compiled;
#'   # this ends it.
#'   ctJuliaKill("session")
#' }
#' }
#' @export
ctFitUncertainty <- function(fit,
  method=c('hessian','checked','is','sample','sandwich','opg','bootstrap',
    'fullbootstrap','redraw'),
  intoverpop=NULL, filter=c('kalman','particle'), checks=TRUE,
  finishsamples=NULL, cores=getOption("mc.cores", 2L), control=list(),
  verbose=0, ...){

  # `...` used to swallow whatever reached it: `chains = 4` here, meant for
  # `control`, ran the method with its own defaults and said nothing.
  if(...length()) {
    dotnames <- ...names()
    if(is.null(dotnames)) dotnames <- rep('', ...length())
    dotnames <- ifelse(nzchar(dotnames), dotnames, '(unnamed)')
    if('uncertainty' %in% dotnames) stop("ctFitUncertainty()'s uncertainty ",
      "is now method, as in ctFitUncertainty(fit, method = 'sample'). ",
      "ctOptimUncertainty() keeps the names ctsem 3.11.1 used.", call.=FALSE)
    if('draws' %in% dotnames) stop("ctFitUncertainty() takes the kind of ",
      "draws from its method: normal draws from a curvature, importance-",
      "weighted ones for 'checked' and 'is', the bootstrap's own, or MCMC ",
      "for 'sample'. ctOptimUncertainty() keeps draws = for code written ",
      "against ctsem 3.11.1.", call.=FALSE)
    stop("ctFitUncertainty() does not take ", paste(dotnames, collapse=', '),
      ". A method's settings are entries of control, as in ",
      "control = list(", dotnames[1L], " = ...).", call.=FALSE)
  }
  # What ctsem 4.0.0's development spelled inside control, and is an argument
  # now: one vocabulary, ctFit()'s, for what is done about the random effects.
  moved <- c(likelihood = "intoverpop = 'quadrature' or filter = 'particle'",
    intoverpop = "intoverpop", check = "checks")
  for(name in intersect(names(control), names(moved))) stop("control$", name,
    " is now the argument ", moved[[name]], " of ctFitUncertainty().",
    call.=FALSE)
  .ctUncertaintyRemoved(method)
  method <- match.arg(method)
  filter <- match.arg(filter)
  checks <- .ctUncertaintyChecks(checks)
  julia <- .ctFitIsJulia(fit)
  laplace <- julia && !is.null(fit$model_spec$laplace)
  if(!is.null(intoverpop)) {
    if(!(is.character(intoverpop) && length(intoverpop) == 1L &&
        intoverpop %in% c('laplace', 'augmented', 'none', 'quadrature'))) {
      stop("intoverpop must be 'laplace', 'augmented', 'none' or ",
        "'quadrature'.", call.=FALSE)
    }
    route <- if(julia) .ctBackendIntOverPop(.ctBackendSpec(fit)) else 'augmented'
    if(identical(method, 'sample')) {
      if(identical(intoverpop, 'quadrature')) stop("intoverpop = ",
        "'quadrature' refines a Laplace fit with its random effects integrated ",
        "by quadrature, for the methods that read a curvature or weigh draws. ",
        "For method = 'sample', intoverpop = 'none' samples the random ",
        "effects jointly, which takes no approximation of their integral.",
        call.=FALSE)
      if(identical(intoverpop, 'laplace')) stop(.ctSampleLaplaceRefusal(),
        call.=FALSE)
      control$intoverpop <- intoverpop
    } else if(identical(intoverpop, 'quadrature')) {
      control$likelihood <- 'quadrature'
    } else if(identical(intoverpop, 'none')) {
      stop("intoverpop = 'none' samples the random effects with the ",
        "parameters: method = 'sample'.", call.=FALSE)
    } else if(!identical(intoverpop, route)) {
      stop("This fit integrates its random effects by '", route, "'; ",
        "intoverpop = '", intoverpop, "' needs a fit made that way: ",
        "ctFit(..., intoverpop = '", intoverpop, "').", call.=FALSE)
    }
  }
  if(identical(filter, 'particle')) {
    if(identical(control$likelihood, 'quadrature')) stop("filter = ",
      "'particle' replaces the filter's likelihood for the latent states, and ",
      "intoverpop = 'quadrature' the Laplace integral over the random ",
      "effects; one fit takes one or the other.", call.=FALSE)
    control$likelihood <- 'particle'
  }
  # The interval check beside 'hessian' (`control$check` internally), made
  # where the intervals are drawn: on a refined fit, the quadrature hybrid at
  # its estimate (`.ctLaplaceContinue()`).
  if(julia && identical(method, 'hessian')) {
    control$check <- 'intervals' %in% checks
  }
  # The maximum check, made from the joint sampler's first draws
  # (R/ctBackendMaximumCheck.R), and the random-effects check, read before a
  # joint sample, whose chains start from a variational fit where it flags a
  # standard error or more (`.ctSampleStart()`).
  if(julia && identical(method, 'sample')) {
    control$maximumcheck <- 'maximum' %in% checks
    control$randomeffectscheck <- 'randomeffects' %in% checks
  }
  out <- .ctFitUncertaintyImpl(fit, uncertainty=method, draws='auto',
    finishsamples=finishsamples, cores=cores, control=control,
    verbose=verbose)
  # The random-effects check, on a Laplace fit that has none on record (made
  # with checks off, or estonly) and kept its estimate; `ctFit()` makes its
  # own, after this, and asks for none here.
  if('randomeffects' %in% checks && laplace && is.null(out$sample) &&
      identical(filter, 'kalman') && !identical(control$likelihood, 'quadrature') &&
      .ctLaplaceCheckMissing(out)) {
    out <- .ctLaplaceContinue(out, cores=cores, verbose=verbose, correct=FALSE)
  }
  # The categorical check, on a fit that has none on record and kept its
  # estimate, after the random-effects check, as ctFit() makes them.
  if('categorical' %in% checks && julia && is.null(out$sample) &&
      identical(filter, 'kalman') && !identical(control$likelihood, 'quadrature') &&
      !.ctBackendVariational(out$model_spec) && .ctCategoricalCheckMissing(out)) {
    out <- .ctCategoricalCheck(out, cores=cores, verbose=verbose)
  }
  out
}

# `checks` for ctFitUncertainty() and `optimcontrol$checks`: TRUE for all,
# FALSE for none, or the ones named. 'maximum' is the sampler's
# (R/ctBackendMaximumCheck.R).
.ctUncertaintyChecks <- function(checks) {
  all4 <- c('randomeffects', 'categorical', 'intervals', 'maximum')
  if(isTRUE(checks)) return(all4)
  if(isFALSE(checks)) return(character())
  if(is.character(checks) && length(checks) &&
      all(checks %in% all4)) return(unique(checks))
  stop("checks must be TRUE, FALSE, or any of 'randomeffects', 'categorical', ",
    "'intervals' and 'maximum'.", call.=FALSE)
}

# Whether a Laplace fit has no random-effects check on record: none made, or
# one that could not be (`fit$laplace$correction$status`).
.ctLaplaceCheckMissing <- function(fit) {
  status <- fit$laplace$correction$status
  is.null(status) || status %in% c('off', 'estonly', 'unchecked')
}

# The work behind ctFitUncertainty() and ctOptimUncertainty(), in the
# internal vocabulary: `uncertainty` the method, `draws` how draws are made
# (`.ctResolveDraws()`), `control$likelihood` 'quadrature' or 'particle' and
# `control$intoverpop` for 'sample'. ctFit() calls it directly with its own
# controls.
.ctFitUncertaintyImpl <- function(fit,
  uncertainty=c('hessian','checked','is','bootstrap','fullbootstrap',
    'sandwich','opg','redraw','sample'),
  draws=c('auto','normal','empirical','imis'), finishsamples=NULL,
  cores=getOption("mc.cores", 2L), control=list(), verbose=0){
  .ctUncertaintyRemoved(uncertainty)
  uncertainty <- match.arg(uncertainty)
  # An accuracy in posterior sds (julia only): the method's own account of
  # its error is read against it once the pass is made, and a brief sampling
  # run reaches it where the pass falls short (`.ctUncertaintyEscalate()`).
  accuracy <- control[["accuracy"]]
  control[["accuracy"]] <- NULL
  if(!is.null(accuracy)) {
    if(!.ctFitIsJulia(fit)) stop("control$accuracy escalates to the julia ",
      "sampler and is not available for a ctStanFit.", call.=FALSE)
    if(identical(uncertainty, 'sample')) stop("control$accuracy sets the ",
      "sampler's stop from an accuracy; with uncertainty = 'sample' give ",
      "minESS and rhatTarget directly, or ask for accuracy with the method ",
      "to try first.", call.=FALSE)
    .ctAccuracyTargets(accuracy)
    out <- .ctFitUncertaintyImpl(fit, uncertainty=uncertainty, draws=draws,
      finishsamples=finishsamples, cores=cores, control=control, verbose=verbose)
    return(.ctUncertaintyEscalate(out, accuracy, cores=cores, verbose=verbose))
  }
  if(identical(uncertainty, 'sample')) .ctWeightsRefuse(fit,
    "ctFitUncertainty(method = 'sample')")
  # Which density `'is'` samples against; validated before anything runs, and
  # taken out of `control` so the methods that do not read it never see it.
  likelihood <- .ctUncertaintyLikelihood(uncertainty, control$likelihood)
  control$likelihood <- NULL

  # `'sample'` is a different kind of thing from the other eight methods --
  # genuine posterior draws by Hamiltonian Monte Carlo, through the runner
  # `ctFit(backend = 'julia', sample = TRUE)` uses to fit and sample
  # together -- so it is dispatched here, before any of the curvature-based
  # machinery below, rather than threaded through it. Julia-only, refused by
  # name rather than left to fail inside `ctOptimComputeUncertainty()`, which
  # has no julia branch at all.
  if(identical(uncertainty, 'sample')) {
    if(!.ctFitIsJulia(fit)) {
      stop("uncertainty='sample' draws by Hamiltonian Monte Carlo through ",
        "the julia sampler; it is not available for a ctStanFit. Refit with ",
        "backend='julia', or sample a stan fit with ctFit(backend='stan', ",
        "sample=TRUE).", call.=FALSE)
    }
    # As ctFit(sample = TRUE): its chains run at most `cores` at a time.
    if(is.null(cores)) cores <- getOption("mc.cores", 2L)
    cores <- max(1L, suppressWarnings(as.integer(cores[1])))
    if(is.na(cores)) cores <- 1L
    # The fit's own prior is what is sampled under. An ML fit has none on its
    # population sds (or none at all), and where the data allow one near zero
    # the posterior is improper there -- said before the run, not after it.
    scope <- .ctFitPriorScope(fit)
    varying <- isTRUE(tryCatch(.ctAnyVarying(.ctFitBaseModel(fit)),
      error = function(e) FALSE))
    if(identical(scope, 'none') || (identical(scope, 'randomCorr') && varying))
      warning("This fit has no prior on ", if(identical(scope, 'none'))
        "its parameters" else "its population sds", ", so the sampled ",
        "posterior is improper wherever the data leave one flat. ",
        "Refit with priors = TRUE for a prior on every parameter.", call. = FALSE)
    return(.ctBackendUncertaintySample(fit, control=control, cores=cores,
      verbose=verbose))
  }

  draws <- match.arg(draws)
  # backend='julia' fits reach the same ctOptimComputeUncertainty() below,
  # through a log-probability/gradient function built from their own engine;
  # see R/ctBackendUncertainty.R.
  draws <- .ctResolveDraws(uncertainty, draws)
  if(inherits(fit, 'ctJuliaFit')) {
    # `fit$sample` (class "ctSampleDiagnostics") is set only by
    # `.ctBackendSampleAssemble()`, the routine shared by `ctFit(sample =
    # TRUE)` and `uncertainty = 'sample'` above -- so it marks a julia fit
    # built from real draws either way. Nothing below knows that:
    # `.ctBackendUncertainty()`
    # treats `fit$estimate$raw` as a point estimate, builds a Hessian or score
    # matrix around it, and overwrites `fit$estimate$rawposterior` with fresh
    # curvature-based draws. Run on a sampled fit that would silently discard
    # the actual posterior draws in favour of a Gaussian approximation around
    # their mean -- wrong in a way nothing downstream would notice, since the
    # replacement is the same shape and a plausible size. The stan branch
    # below already refuses the equivalent case (`fit$stanfit$stanfit@sim`
    # populated); this mirrors it for julia.
    if(!is.null(fit$sample)) {
      stop("ctFitUncertainty() applies to an optimized ctJuliaFit; this fit ",
        "was sampled (ctFit(sample = TRUE) or uncertainty = 'sample') and ",
        "already carries its posterior in fit$estimate$rawposterior. Read ",
        "that directly, resample it with uncertainty = 'sample', or refit ",
        "with optimize = TRUE if a curvature-based approximation is what you ",
        "want.", call.=FALSE)
    }
    # `control$parsteps` is a `stanoptimis()` concept and nothing else: the
    # stan optimiser can hold a block of raw parameters at zero for an early
    # step, and the branch below then estimates uncertainty for the remainder
    # and pads the fixed entries back in. The julia optimiser has no such
    # phase, so there is nothing for this to name -- and it reached
    # `ctOptimComputeUncertainty()`, which never reads it, as an inert list
    # element. Same standard errors as without it, and the request recorded in
    # `$uncertainty$settings$control` as though it had been honoured. Refused
    # rather than translated, because there is no julia-side meaning to
    # translate it to.
    if(!is.null(control$parsteps)) {
      stop("control$parsteps is only available for backend='stan' fits: it ",
        "holds parameters that stanoptimis() fixed during a stepwise ",
        "optimisation, and the julia optimiser has no such step. Drop it, or ",
        "refit with backend='stan'.", call.=FALSE)
    }
    # Same rule as the stan branch below, reading the julia fit's own slot.
    # Hardcoding 1000 here meant `ctOptimUncertainty(fit)` after
    # `ctOptimUncertainty(fit, finishsamples=200)` silently resampled to 1000
    # on julia and stayed at 200 on stan, against one documented default.
    if(is.null(finishsamples)) {
      finishsamples <- if(!is.null(fit$estimate$rawposterior))
        nrow(fit$estimate$rawposterior) else 1000
    }
    if(is.null(cores)) cores <- getOption("mc.cores", 2L)
    cores <- max(1L, suppressWarnings(as.integer(cores[1])))
    if(is.na(cores)) cores <- 1L
    if(uncertainty == 'redraw') return(.ctOptimStoredRedraw(fit,
      finishsamples=finishsamples, cores=cores, verbose=verbose))
    if(!identical(likelihood, 'fit')) return(.ctBackendUncertaintyLikelihood(fit,
      uncertainty, likelihood, finishsamples=finishsamples, cores=cores,
      control=control, verbose=verbose))
    return(.ctBackendUncertainty(fit=fit, uncertainty=uncertainty, draws=draws,
      finishsamples=finishsamples, cores=cores, control=control,
      verbose=verbose))
  }
  # Named rather than asserted. "fit must be a ctStanFit object" told a caller
  # holding some other object about a class; what it needs to say is which
  # objects this does work on, since it works on both backends' fits.
  if(!'ctStanFit' %in% class(fit)) stop(
    'ctFitUncertainty() takes an optimized ctsem fit: a ctStanFit from ',
    "ctFit(..., backend='stan') or a ctJuliaFit from ctFit(..., ",
    "backend='julia'). This object is neither.", call.=FALSE)
  if(length(fit$stanfit$stanfit@sim) > 0) {
    stop('ctFitUncertainty currently applies to optimized ctStanFit objects')
  }
  # The mirror of the julia branch's `parsteps` refusal above. `analyticHessian`
  # selects the julia engine's exact Hessian, differentiated out of its own
  # gradient; the stan path has no such thing. It was neither read nor stripped
  # here, so it reached `$uncertainty$settings$control` unchanged, and a caller
  # who passed `analyticHessian=FALSE` got a settings record indistinguishable
  # from one where the request had been honoured. Refused by name rather than
  # dropped quietly, because there is no stan-side meaning to translate it to.
  if(!is.null(control$analyticHessian)) {
    stop("control$analyticHessian is only available for backend='julia' fits: ",
      "it selects the engine's exact Hessian, which the stan path does not ",
      "have. Drop it, or refit with backend='julia'.", call.=FALSE)
  }
  if(!identical(likelihood, 'fit')) {
    stop(.ctLikelihoodWords(likelihood), " is only available for ",
      "backend='julia' fits: the quadrature and particle-filter likelihoods are ",
      "the julia engine's. Drop it, or refit with backend='julia'.", call.=FALSE)
  }
  if(!is.null(control$flat)) {
    stop("control$flat is only available for backend='julia' fits: the natural-",
      "scale prior is evaluated in the julia engine. Drop it, or refit with ",
      "backend='julia'.", call.=FALSE)
  }
  if(is.null(finishsamples)) {
    finishsamples <- if(!is.null(fit$stanfit$rawposterior))
      nrow(fit$stanfit$rawposterior) else 1000
  }
  if(is.null(cores)) cores <- getOption("mc.cores", 2L)
  cores <- suppressWarnings(as.integer(cores[1]))
  if(!is.finite(cores) || is.na(cores) || cores < 1) cores <- 1L
  # Before `ctOptimFitLpgFunc()`, which reinitialises the stan model object,
  # and before any of it is needed: a stored redraw evaluates no model.
  if(uncertainty == 'redraw') return(.ctOptimStoredRedraw(fit,
    finishsamples=finishsamples, cores=cores, verbose=verbose))
  # The density in worker processes only for importance sampling, which
  # evaluates it thousands of times, on data large enough for that to run for
  # minutes here (`.ctWorkerDataRows`). The other methods evaluate it a few
  # dozen times, sooner in this session than workers start.
  lpg_cores <- if((uncertainty == 'is' || draws == 'imis') &&
      isTRUE(fit$standata$ndatapoints >= .ctWorkerDataRows)) cores else 1L
  lpgsetup <- ctOptimFitLpgFunc(fit, cores=lpg_cores)
  on.exit({
    if(!is.null(lpgsetup$cl)) try(parallel::stopCluster(lpgsetup$cl), silent=TRUE)
    if(!is.null(lpgsetup$smfile) && nzchar(lpgsetup$smfile)) {
      try(file.remove(lpgsetup$smfile), silent=TRUE)
    }
  }, add=TRUE)
  if(is.null(control$parsteps) &&
      !is.null(fit$stanfit$uncertainty$fixedpars)) {
    control$parsteps <- fit$stanfit$uncertainty$fixedpars
  }
  parsteps <- integer()
  if(!is.null(control$parsteps)) {
    parsteps <- sort(unique(as.integer(unlist(control$parsteps))))
    parsteps <- parsteps[is.finite(parsteps) & parsteps >= 1 &
        parsteps <= length(fit$stanfit$rawest)]
    control$parsteps <- NULL
  }
  freepars <- setdiff(seq_along(fit$stanfit$rawest), parsteps)
  if(length(freepars) < 1) stop('No free parameters for uncertainty estimation')
  estuse <- fit$stanfit$rawest
  lpguse <- lpgsetup$lpg
  if(length(parsteps) > 0) {
    estuse <- fit$stanfit$rawest[freepars]
    lpguse <- function(parm){
      fullparm <- fit$stanfit$rawest
      fullparm[freepars] <- parm
      out <- lpgsetup$lpg(fullparm)
      grad <- attributes(out)$gradient
      if(!is.null(grad) && length(grad) == length(fullparm)) {
        attributes(out)$gradient <- grad[freepars]
      }
      out
    }
  }
  matsetup <- if(!is.null(fit$setup$matsetup)) fit$setup$matsetup else NA
  uncertaintyfit <- ctOptimComputeUncertainty(est=estuse,
    standata=lpgsetup$standata, sm=fit$stanmodel, lpgFunc=lpguse,
    uncertainty=uncertainty, finishsamples=finishsamples, cores=cores,
    matsetup=matsetup, control=control, verbose=verbose)
  if(length(parsteps) > 0) {
    freecov <- uncertaintyfit$cov
    fullcov <- diag(1e-10, length(fit$stanfit$rawest))
    fullcov[freepars, freepars] <- freecov
    uncertaintyfit$free_cov <- freecov
    uncertaintyfit$freepars <- freepars
    uncertaintyfit$fixedpars <- parsteps
    uncertaintyfit$cov <- fullcov
    if(!is.null(uncertaintyfit$hessian)) {
      fullhess <- matrix(0, length(fit$stanfit$rawest),
        length(fit$stanfit$rawest))
      fullhess[freepars, freepars] <- uncertaintyfit$hessian
      uncertaintyfit$free_hessian <- uncertaintyfit$hessian
      uncertaintyfit$hessian <- fullhess
    }
    if(!is.null(uncertaintyfit$draws)) {
      fulldraws <- matrix(rep(fit$stanfit$rawest,
          each=nrow(uncertaintyfit$draws)),
        nrow=nrow(uncertaintyfit$draws), byrow=FALSE)
      fulldraws[, freepars] <- uncertaintyfit$draws
      uncertaintyfit$free_draws <- uncertaintyfit$draws
      uncertaintyfit$draws <- fulldraws
    }
  }
  
  # The proposal at stan's own scale (`.ctImisProposalDefaults()`).
  drawn <- .ctOptimDrawSamples(uncertaintyfit, draws = draws, control = control,
    est = fit$stanfit$rawest, finishsamples = finishsamples,
    parnames = tryCatch(.ctFitRawParNames(fit), error = function(e) NULL),
    proper = identical(.ctFitPriorScope(fit), 'all'),
    lpg = .ctImisPointGradbatch(lpgsetup$lpg), verbose = verbose, backend = 'stan',
    tailremedy = paste0("ctFit(..., sample = TRUE) samples the posterior ",
      "itself, as does ctFitUncertainty(fit, 'sample') on a backend = 'julia' fit."))
  samples <- drawn$samples
  uncertaintyfit <- drawn$uncertaintyfit
  control <- drawn$control
  draws <- drawn$draws

  fit$stanfit$cov <- uncertaintyfit$cov
  fit$stanfit$rawposterior <- samples
  # As on julia. A no-op when this is called from inside `stanoptimis()`, where
  # the fit is still a stub with no model attached to read names from; `ctFit()`
  # calls it again on the assembled object.
  fit <- .ctFitNameRawUncertainty(fit)
  fit$stanfit$uncertainty <- uncertaintyfit
  fit$stanfit$uncertainty$draws <- draws
  storedControl <- control
  storedControl$parsteps <- NULL
  fit$stanfit$uncertainty$settings <- list(
    method=uncertainty,
    draws=draws,
    finishsamples=finishsamples,
    cores=cores,
    control=storedControl
  )
  if(!is.null(uncertaintyfit$scores)) fit$stanfit$subjectscores <- uncertaintyfit$scores
  message('Computing posterior approximation with ', nrow(samples), ' samples')
  fit <- ctOptimUpdateTransformed(fit, samples=samples, cores=cores)
  fit
}

#' @describeIn ctFitUncertainty The name of this function in ctsem 3.11.1,
#' kept so that older code runs as before. It takes the argument names
#' \code{uncertainty} and \code{draws}, and has no \code{intoverpop},
#' \code{filter}, \code{checks} or \code{'sample'}. New code should use
#' \code{ctFitUncertainty}.
#' @export
ctOptimUncertainty <- function(fit,
  uncertainty=c('hessian','checked','is','bootstrap','fullbootstrap',
    'sandwich','opg','redraw'),
  draws=c('auto','normal','empirical','imis'), finishsamples=NULL,
  cores=getOption("mc.cores", 2L), control=list(), verbose=0, ...){
  .ctUncertaintyRemoved(uncertainty)
  uncertainty <- match.arg(uncertainty)
  if(...length()) stop("ctOptimUncertainty() does not take ",
    paste(...names(), collapse=', '), "; a method's settings are entries of ",
    "control.", call.=FALSE)
  .ctFitUncertaintyImpl(fit, uncertainty=uncertainty, draws=draws,
    finishsamples=finishsamples, cores=cores, control=control,
    verbose=verbose)
}
