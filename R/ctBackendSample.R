# Sampling a julia backend fit: NUTS adapting through a learnt map by default,
# on every target the map covers; tempered SMC or SAEM's kernel by name; NUTS
# with a fixed metric on the state-explicit target, where the map cannot run.
#
# `intoverpop='laplace'` approximates each unit's integral by a Gaussian at its
# mode. That is exact when the integrand is Gaussian in the random effects and
# otherwise wrong by an amount that grows with the population scale, which tilts
# the profile and shrinks the scale estimate -- `ctLaplaceCheck()` measures that
# error and corrects it to first order. Sampling removes it: the joint
# posterior over population parameters *and* random effects makes no Gaussian
# assumption anywhere, and the fit is then used only to place the chains,
# from its estimate and Hessian.
#
# What is sampled is one rule (`.ctBackendSampleRoute()`, Charles,
# 2026-12-15): the joint posterior, with the random effects the filter
# integrates exactly (the hybrid) integrated and every other effect drawn. A
# Laplace marginal or a variational bound is never sampled, whatever the fit
# was optimised by. Where every effect is affine the joint has none left to
# draw and is the exact marginal, so no case of its own is needed there,
# except for tempered SMC, which takes it as the marginal it is
# (`.ctSampleDrawsEffects()`). A fit made with
# intoverpop = 'augmented' carries its effects as states and is sampled as
# the filter's marginal. `ctFit(optimize=FALSE)` reads its own
# `intoverpop`; `ctFitUncertainty(fit, 'sample')` reads the fit's, and its
# `intoverpop` overrides it there. A separate `control$target`
# ('joint'/'marginal') said the same thing a second way until 2026-10-07, and
# could contradict `intoverpop`; it is refused by name now.
#
# It takes a fitted object rather than a model and data, and that is not merely
# convenience. The fit supplies the starting point *and* the metric: the engine
# reads the sampler's initial mass matrix off the Laplace curvature, block by
# block, so the chain begins as well conditioned as the approximation can make
# it and warmup refines rather than discovers. Sampling from scratch would work
# and would be substantially slower.

# Which (subject, parameter) each entry of the flat effect vector belongs to.
#
# The engine lays the effects out unit by unit, and a unit's own layout is its
# block tree -- one block per (level, group) it contains. With a single level
# that degenerates to one unit per subject and `k` effects each, in subject
# order, which is determinable from the R side alone.
#
# With more than one level it is not: the blocks interleave a group's own
# effects with its members'. Reconstructing that here would mean reimplementing
# `_laplace_build_units` in R and keeping the two in step, so the engine is
# asked instead -- `ctsem_laplace_deviation_layout` reports, for each position,
# which unit and level it belongs to, which subject the block starts at, and
# which of the level's parameters it is. The positions are natural deviations,
# one per parameter a block moves, not the sampler's coordinates: a
# reduced-rank block's coordinates are fewer than its parameters and are no
# parameter's effect.
# That is the same information without the second implementation, and a
# plausible mislabelling would attach the wrong subject's name to a number and
# never announce itself.
#' @keywords internal
.ctBackendEffectIndex <- function(fit) {
  laplace <- fit$model_spec$laplace
  if (is.null(laplace) || is.null(laplace$levels)) return(NULL)
  if (length(laplace$levels) != 1L) return(.ctBackendEffectIndexNested(fit))
  parameters <- .ctSpecRandomEffectLevels(fit$model_spec)[[1L]]$params
  if (!length(parameters)) return(NULL)
  subjects <- fit$model_spec$subject_starts
  nsubjects <- if (is.null(subjects)) 0L else length(subjects)
  if (nsubjects < 1L) return(NULL)
  ids <- .ctBackendSubjectIds(fit, nsubjects)
  index <- expand.grid(parameter = parameters, subject = seq_len(nsubjects),
    stringsAsFactors = FALSE)
  if (is.null(ids)) {
    index$label <- paste0(index$parameter, "_subject", index$subject)
    return(index[, c("subject", "parameter", "label")])
  }
  index$id <- ids[index$subject]
  index$label <- paste0(index$parameter, "_", index$id)
  index[, c("subject", "id", "parameter", "label")]
}

# The nested case, from the engine's own account of the layout.
#
# A block covering one member is that subject's; a block covering several is the
# group's, and the group is named by the grouping id its members share. The
# level's parameter names come from the fit, and `within` says which of them a
# position is -- so a label is the parameter, the level, and whose it is.
#' @keywords internal
.ctBackendEffectIndexNested <- function(fit) {
  laplace <- fit$model_spec$laplace
  layout <- try(.ctJuliaGet(
    .ctJuliaModule(fit$model_spec$project)$ctsem_laplace_deviation_layout(
      .ctJuliaObjective(fit, layer = TRUE))), silent = TRUE)
  if (inherits(layout, "try-error") || is.null(layout$position)) return(NULL)
  level_index <- as.integer(layout$level)
  # A level the fit does not describe means the two have gone out of step, and
  # an unlabelled effect vector is better than a confidently wrong one.
  if (any(level_index < 1L) || any(level_index > length(laplace$levels))) return(NULL)
  within <- as.integer(layout$within)
  subject <- as.integer(layout$first_member)
  nmembers <- as.integer(layout$nmembers)

  structure <- .ctSpecRandomEffectLevels(fit$model_spec)
  parameter <- vapply(seq_along(within), function(i) {
    pars <- structure[[level_index[i]]]$params
    if (within[i] >= 1L && within[i] <= length(pars)) pars[within[i]] else
      paste0("effect", within[i])
  }, character(1))
  levelname <- vapply(level_index, function(l) {
    nm <- structure[[l]]$name
    if (is.null(nm) || !nzchar(nm)) paste0("level", l) else as.character(nm)
  }, character(1))

  nsubjects <- length(fit$model_spec$subject_starts)
  ids <- .ctBackendSubjectIds(fit, nsubjects)
  who <- ifelse(subject >= 1L & subject <= nsubjects,
    if (is.null(ids)) as.character(subject) else ids[pmax(subject, 1L)],
    NA_character_)
  # For a grouping block the label should name the group, not one of its
  # members, so the group's own identifier is looked up from the data where the
  # fit kept it.
  group <- .ctBackendGroupIds(fit, laplace, levelname, subject, nmembers)
  label <- ifelse(nmembers > 1L,
    paste0(parameter, "_", levelname, "_", group),
    paste0(parameter, "_", who))
  data.frame(position = as.integer(layout$position), level = level_index,
    levelname = levelname, subject = ifelse(nmembers > 1L, NA_integer_, subject),
    id = ifelse(nmembers > 1L, NA_character_, who), group = group,
    parameter = parameter, label = label, stringsAsFactors = FALSE)
}

# The grouping identifier a block's members share.
#
# Read off the level structure rather than looked up in the data. The
# specification already carries both halves -- `units`, which unit of a level
# each subject is in, and `labels`, the identifier the user wrote for each unit
# -- and reconstructing them here meant guessing which column of `spec$data`
# held the subject id, which is what once left every group labelled NA. One
# fewer place that has to know how a hierarchy is stored.
#' @keywords internal
.ctBackendGroupIds <- function(fit, laplace, levelname, subject, nmembers) {
  out <- rep(NA_character_, length(subject))
  structure <- .ctSpecRandomEffectLevels(fit$model_spec)
  if (!length(structure)) return(out)
  names(structure) <- vapply(structure, function(x) x$name, character(1))
  for (l in unique(levelname)) {
    level <- structure[[l]]
    if (is.null(level) || is.null(level$labels)) next
    # A block's members share a unit, so the first member's unit names it.
    take <- levelname == l & nmembers > 1L & subject >= 1L &
      subject <= length(level$units)
    if (!any(take)) next
    unit <- level$units[subject[take]]
    out[take] <- ifelse(unit >= 1L & unit <= length(level$labels),
      level$labels[unit], NA_character_)
  }
  out
}

# The user's own identifiers, when the fit kept them, and the internal index
# otherwise. A label of "mmean_7" is only useful if 7 is the id the user knows.
#' @keywords internal
.ctBackendSubjectIds <- function(fit, nsubjects) {
  # In first-appearance order, which is the order the engine numbers subjects.
  # `.ctBackendSpec(fit)$data`, not the top-level `fit$data` -- see the same
  # note in `.ctBackendGroupIds()` above.
  d <- .ctBackendSpec(fit)$data
  if (!is.null(d) && !is.null(d$id)) {
    original <- unique(d$id)
    if (length(original) == nsubjects) return(as.character(original))
  }
  ids <- fit$model_spec$subject_ids
  if (!is.null(ids) && length(ids) == nsubjects) return(as.character(ids))
  # No map found. The internal index is still a correct label, and calling it
  # `id` when it is not the user's id would be worse than not having one.
  NULL
}

# What a sampled run integrates, in `intoverpop`'s words: 'none', the joint
# posterior over parameters and the random effects, those the filter
# integrates exactly integrated; 'augmented', the filter's marginal of a fit
# that carries its effects as states. Both entry points resolve it here and
# nowhere else.
#
# `route` is what the fit's specification carries. A Laplace route, however it
# was chosen -- 'auto', TRUE, 'laplace', 'quadrature' or 'variational' -- is
# sampled as 'none': the Laplace marginal carries Laplace's error wherever a
# unit's integrand is not Gaussian in its effects (0.25-1.97 posterior sds on
# the race fixtures where the random-effects check would correct the fit,
# review/SAMPLING-marginal-default-2026-10-25.md), and where it is Gaussian the
# joint has no effect left to draw and is the same density. Until 2026-12-15 a
# Laplace route the caller named, or one whose term was exact, was sampled as
# the Laplace marginal.
#
# `override`, `ctFitUncertainty()`'s `intoverpop`, picks the other target
# where the fit's specification can carry it: 'none' on a Laplace route, which
# is the default there, and 'augmented' on an augmented one. 'laplace' is
# refused by name (`.ctSampleLaplaceRefusal()`).
#' @keywords internal
.ctBackendSampleRoute <- function(route, override = NULL) {
  route <- as.character(route)[1L]
  if (!is.null(override)) {
    override <- as.character(override)
    if (length(override) != 1L ||
        !override %in% c("auto", "none", "laplace", "augmented")) {
      stop("intoverpop must be 'auto', 'none' or 'augmented', not '",
        paste(override, collapse = " "), "'.", call. = FALSE)
    }
    if (identical(override, "laplace")) stop(.ctSampleLaplaceRefusal(), call. = FALSE)
    if (!identical(override, "auto")) {
      if (identical(route, "augmented") && !identical(override, "augmented")) {
        stop("This fit was made with intoverpop = 'augmented', which carries ",
          "the random effects in the state: there is no separate posterior ",
          "over them. Refit with intoverpop = '", override, "' to sample that.",
          call. = FALSE)
      }
      if (!identical(route, "augmented") && identical(override, "augmented")) {
        stop("Sampling the filter's marginal (intoverpop = 'augmented') needs ",
          "a fit made with intoverpop = 'augmented'; this one integrates by ",
          "'laplace'. Refit, or sample with intoverpop = 'none'.",
          call. = FALSE)
      }
      return(override)
    }
  }
  if (identical(route, "augmented")) "augmented" else "none"
}

# Whether the joint target of `fit` draws random effects: those the filter
# does not integrate (`spec$laplace$hybrid`), counted on the objective that is
# sampled, with missing TI values made parameters where they are sampled
# (`.ctJuliaTIMissingSampled()`). Where it draws none, the joint posterior is
# the filter's marginal over the parameters. Asked only for tempered SMC,
# which samples nothing else.
#' @keywords internal
#' @noRd
.ctSampleDrawsEffects <- function(fit, control = list()) {
  spec <- fit$model_spec
  if (is.null(spec$laplace)) return(FALSE)
  if (NROW(spec$ti_imputed) && .ctJuliaTIMissingSamples(spec, control[["tipredMissing"]]))
    spec <- .ctJuliaTIMissingSampled(spec)
  spec$laplace$variational <- NULL
  fit$model_spec <- spec
  module <- .ctJuliaModule(spec$project)
  as.integer(module$ctsem_laplace_coordinate_dimension(.ctJuliaObjective(fit))) > 0L
}

# Why `intoverpop = 'laplace'` is refused when sampling, for both entry points.
#' @keywords internal
.ctSampleLaplaceRefusal <- function() {
  paste0("Sampling does not use the Laplace approximation: intoverpop = ",
    "'laplace' is for optimising. intoverpop = 'none' samples the parameters ",
    "and the random effects, those the Kalman filter integrates exactly ",
    "integrated, and is the default.")
}

# A joint sample of a Laplace fit starts from a variational fit wherever the
# random-effects check finds that Laplace's error moves an estimate by a
# standard error or more (Charles, 2026-11-25, with the refined fit;
# variational from 2026-12-09): sampling starts at the fit's estimate, and the
# joint posterior's mass can be far from it. On the hc-wellbeing
# reanalysis's 1,000-subject analogue the Laplace estimate lay 20-65
# posterior sds from all of it, in a basin only the Laplace term has; four map
# chains started there took 57 to 212 minutes and ended in different basins
# (R-hat 1.65-2.40), and started at the refined fit 23-26 minutes, all in the
# one with the mass, after a refinement of 59 minutes on 8 cores
# (review/SAMPLING-map-regions-2026-11-25.md). The variational fit ended 0.2
# of the refined fit's se from it there, in 361 s against the refinement's
# 3,547, and every chain from it stayed in the region with the mass
# (review/DESIGN-unit-bound-2026-11-26.md); on four smaller models its joint
# samples agreed with the Laplace start's to 0.13 posterior sds and were up
# to 3.6 times shorter (review/VARIATIONAL-downstream-2026-11-27.md).
# Below a standard error the estimate is near the mass and a new fit would
# only add its cost. A variational or refined fit, or a sampled one, is
# sampled from where it is. A fit with no check on record (`ctFit(optimize =
# FALSE)`'s placement, a fit made with checks off) is checked here, quietly:
# what its advice would be is what happens next. A variational fit that
# cannot be made leaves the fit as it was. The caller says whether to look
# (`control$randomeffectscheck`, from `checks`), and may say how to make the
# variational fit (`refit`, a function of the fit): `ctFit(optimize =
# FALSE)`'s placement is no fit `ctFitUpdate()` can replay.
.ctSampleStart <- function(fit, cores, verbose, refit = NULL) {
  if (is.null(fit$model_spec$laplace) || .ctLaplaceIsCorrected(fit) ||
      .ctBackendVariational(fit$model_spec) || !is.null(fit$sample)) return(fit)
  if (.ctLaplaceCheckMissing(fit)) {
    fit <- .ctLaplaceContinue(fit, cores = cores, verbose = verbose,
      correct = FALSE, quiet = TRUE)
  }
  correction <- fit$laplace$correction
  if (!identical(correction$status, "flagged") ||
      !isTRUE(correction$check$max_shift >= 1)) return(fit)
  message("The Laplace approximation would move some estimates by a standard ",
    "error or more (most: ", correction$check$worst, "), so a variational fit ",
    "is made first and sampling starts from there. Leave 'randomeffects' ",
    "out of checks to sample from the Laplace estimate.")
  if (is.null(refit)) refit <- function(fit) .ctSampleVariationalFit(fit,
    cores = cores, verbose = verbose)
  vfit <- tryCatch(refit(fit), error = function(e) e)
  if (inherits(vfit, "error")) {
    message("The variational fit stopped (", conditionMessage(vfit), "), so ",
      "sampling starts from the Laplace estimate.")
    return(fit)
  }
  vfit
}

# The variational fit a joint sample starts from: the fit's own call
# replayed by the variational route from its estimate and curvature
# (`ctFitUpdate()`), as `ctFit(optimize = FALSE)`'s placement is made: an
# estimate and its Hessian, with no checks, since the sample replaces what
# they would say.
.ctSampleVariationalFit <- function(fit, cores, verbose) {
  oc <- .ctJuliaOr(.ctFitReplayArgs(fit)$optimcontrol, list())
  oc <- utils::modifyList(oc, list(checks = FALSE, uncertainty = "hessian",
    estonly = FALSE))
  ctFitUpdate(fit, refit = TRUE, intoverpop = "variational", optimize = TRUE,
    optimcontrol = oc, cores = cores, verbose = verbose)
}

# Sample a fit's posterior by MCMC: `uncertainty = 'sample'`
# on `ctFitUncertainty()`, and what `ctFit(backend = 'julia', optimize =
# FALSE)` calls once its placement optimisation
# (`.ctJuliaOptimiseFit()`/`.ctJuliaSampleFit()`) has produced a fit to
# sample. One runner (`.ctBackendSampleRun()`) for both entry points, so a
# field one of them adds and the other does not is the bug
# `test-julia-fit-shape.R` catches rather than something a caller discovers
# later.
#
# What is sampled is `.ctBackendSampleRoute()`'s, from the fit's route, the
# `intoverpop` its caller wrote, and `ctFitUncertainty()`'s `intoverpop`.
#
# `state_explicit` is not a `control` entry -- a caller of
# `ctFitUncertainty()` never sets it, because a fit whose states are not
# integrated out does not normally exist to be handed here
# (`optimize = TRUE` with `intoverstates = FALSE` is refused unless
# `optimcontrol$estonly` asked for it). `.ctJuliaSampleFit()` passes it
# explicitly for `ctFit(optimize = FALSE, intoverstates = FALSE)`, and
# `handles` when it has already warmed worker processes alongside the
# placement optimisation that produced `fit`, and `variationalfit`, how it
# makes the variational fit a flagged placement is sampled from
# (`.ctSampleStart()`).
#' @keywords internal
.ctBackendUncertaintySample <- function(fit, control = list(), cores = 1L,
  verbose = 0, state_explicit = FALSE, handles = NULL, checkcores = cores,
  given = NULL, variationalfit = NULL) {

  .ctBackendSampleCheckControl(control)
  # The settings the caller wrote (`.ctSampleSettingsGiven()`): read off
  # `control` here, and handed in by a caller that adds settings of its own to
  # it first (`ctFit(optimize = FALSE)`, whose control carries its resolved
  # chain count and warmup either way; `.ctUncertaintyEscalate()`, its R-hat
  # target).
  if (is.null(given)) given <- .ctSampleSettingsGiven(control)
  sampled <- .ctBackendSampleRoute(.ctBackendIntOverPop(fit$model_spec),
    override = control$intoverpop)
  # A marginal target remains where nothing is left to draw: a model without
  # random effects, or effects the filter carries as states ('augmented').
  marginal <- !identical(sampled, "none")
  # The sampler, written back into `control`, which is what the engine call and
  # every worker read it from, and refused where it has no version of the
  # target before anything runs.
  control$sampler <- .ctBackendSamplerName(control$sampler)
  .ctSampleMapSetting(control, control$sampler)
  if (identical(control$sampler, "saem") && (marginal || isTRUE(state_explicit))) {
    stop("control$sampler = 'saem' samples the joint posterior over population ",
      "parameters and random effects, and this run asks for ",
      if (isTRUE(state_explicit)) "the joint posterior over the latent states. "
      else "the marginal posterior. ",
      "Use the default sampler, or sample with intoverpop = 'none'.",
      call. = FALSE)
  }
  # Tempered SMC takes the joint target where the filter integrates every
  # effect as the filter's marginal, which it is, and samples it as one. Where
  # random effects are drawn it samples the joint (sample_smc_joint.jl). It is
  # refused where the latent states are drawn.
  if (identical(control$sampler, "smc") && !marginal && !isTRUE(state_explicit))
    marginal <- !.ctSampleDrawsEffects(fit, control)
  if (identical(control$sampler, "smc") && isTRUE(state_explicit)) {
    stop("control$sampler = 'smc' samples the parameters and random effects, ",
      "and this run also draws the latent states. Use the default sampler.",
      call. = FALSE)
  }
  placement <- .ctBackendPlacementFor(control, marginal || isTRUE(state_explicit))
  # The joint target from the fit's estimate, where the random-effects check
  # finds Laplace's error moving it a standard error or more, starts from a
  # variational fit instead (`.ctSampleStart()`). Before the TI values join the
  # parameters, as the variational fit optimises with them imputed. SAEM's
  # kernel places its chains by its own run.
  if (isTRUE(control$randomeffectscheck) && !isTRUE(state_explicit) &&
      !identical(control$sampler, "saem") && !marginal) {
    fit <- .ctSampleStart(fit, cores = checkcores, verbose = verbose,
      refit = variationalfit)
  }
  # Missing TI predictor values are sampled with the rest unless the fit or
  # `control$tipredMissing` says to impute them; a fit that imputed them, the
  # placement of `ctFit(optimize = FALSE)` among them, gains them here.
  tisampled <- .ctJuliaTIMissingSamples(fit$model_spec, control[["tipredMissing"]]) &&
    NROW(fit$model_spec$ti_imputed) > 0L
  if (tisampled) fit <- .ctJuliaTIMissingSampleFit(fit)
  # The check the marginal target's start is built from, where the fit lacks
  # one: DAIS's normal, which the map starts from and is whitened by
  # (`.ctBackendSmcStart()`, `.ctBackendSampleMetric()`), as SMC's particles
  # start from it. From the Hessian alone the map took 15 minutes for its
  # first window on the 75-parameter time series. Not with sampled TI values,
  # whose coordinates the fit's objective does not have, nor on the
  # state-explicit target, whose metric covers the states too. `checkcores`,
  # because workers may still be warming (`.ctJuliaSampleFit()`). From the
  # sampler's own seed, as its chains are, so that a sample call draws the
  # same whatever R's stream holds.
  if (marginal && !isTRUE(state_explicit) && !tisampled)
    fit <- .ctBackendSampleCheck(fit, cores = checkcores, verbose = verbose,
      seed = as.integer(.ctJuliaOr(control$seed, 20260828L)))
  learns <- .ctSampleLearns(control$sampler, state_explicit, control$map)
  .ctSampleSettingsUnused(control, .ctSampleKernel(control$sampler,
    state_explicit, marginal, control$map), given)
  # Where NUTS learns its map, its warm-up is the map's learning schedule
  # (`ctsem_sample_map`'s `nwarmup`, then its windows), and the engine call
  # never sets it (`.ctBackendSampleEngine()`). The windows carry each chain
  # from one to the next and restart a stopped one from the others' draws, so
  # a chain has run the whole schedule in the posterior before its first kept
  # draw. A longer first warm-up would only tune the starting map's step size
  # for longer, which settles no chain further, so a warmup the caller wrote
  # is unused and said to be (`.ctSampleSettingsUnused()`). With
  # `control$map = FALSE` nothing is learnt and `warmup` is the chains' whole
  # warm-up.
  if (learns) control$warmup <- NULL
  # The maximum check, on unless the caller left it out. Which runs can make it
  # is `.ctMaximumCheckUnmade()`'s.
  control$maximumcheck <- !isFALSE(control$maximumcheck)
  # Resolved once here for its refusals, before any worker is started or the
  # engine reached: a setting refused deep in a worker process would surface
  # as a failed chain and a fallback rather than as the error it is.
  invisible(.ctBackendSampleControl(control))

  npar <- length(fit$estimate$raw)
  chains <- max(1L, as.integer(.ctJuliaOr(control$chains, 4L))[1L])
  # The defaults ctFit(optimize = FALSE) resolves `iter = 1000` to, so the two
  # entry points to this sampler mean the same thing when nothing is said:
  # 200 is where step-size adaptation has converged and the chains agree.
  warmup <- max(0L, as.integer(.ctJuliaOr(control$warmup, 200L))[1L])
  draws <- max(1L, as.integer(.ctJuliaOr(control$draws, 800L))[1L])
  seed <- as.integer(.ctJuliaOr(control$seed, 20260828L))
  saveEffects <- isTRUE(.ctJuliaOr(control$saveEffects, FALSE))
  processes <- isTRUE(.ctJuliaOr(control$processes, FALSE))

  # Whether the chains get processes is decided in `.ctBackendSampleRun()`,
  # which every caller of this function shares. The one part that cannot move
  # is this message: it depends on whether `control` *named* `processes`.
  # Silent when `future` is simply absent and the default put us here -- that
  # is not the caller's doing and there is nothing to act on -- and said out
  # loud when they asked for processes and are not getting them.
  if (isTRUE(processes) && chains > 1L && !.ctBackendCanWarm() &&
      "processes" %in% names(control)) {
    message("processes = TRUE needs the future package, which is not ",
      "installed. Sampling in this session instead.")
  }

  # The state-explicit target, when asked for: the joint density of the
  # parameters and the innovations that build the latent states, over
  # `[theta; z]`. The innovations join the vector at zero -- their prior
  # mode, and the trajectory the parameters alone imply -- and the engine
  # meters them at identity, exactly their prior scale since they are
  # standardised. `nparameters` (set inside `.ctBackendSampleEngine()`) is
  # what tells it where the parameters stop.
  estimate <- as.numeric(fit$estimate$raw)
  jointobjective <- NULL
  nstate <- 0L
  if (isTRUE(state_explicit)) {
    jointobjective <- .ctJuliaJointObjective(fit$model_spec, npar)
    nstate <- .ctJuliaStateDimension(fit$model_spec)
    estimate <- c(estimate, numeric(nstate))
  }

  # What each sampler does with the Hessian passed (`hessian`, or `metric`
  # where the fit's check gave a better one, `.ctBackendSampleMetric()`):
  # NUTS's map whitens the parameters by it, with or without learning
  # (`ctsem_sample_map`); tempered SMC's start density is the normal it
  # gives; NUTS on the state-explicit target takes the parameters' block of
  # its metric from it (`ctsem_sample_marginal`). SAEM's kernel uses it only
  # where its own conditional curvature of the parameters, by central
  # differences of the joint gradient, is not finite
  # (`_conditional_population_covariance`, sample_nuts.jl).
  sampletarget <- .ctBackendSampleTarget(estimate = estimate, npar = npar,
    marginal = marginal, state_explicit = isTRUE(state_explicit),
    hessian = fit$uncertainty$hessian, metric = .ctBackendSampleMetric(fit),
    placement = placement, smcstart = .ctBackendSmcStart(fit, estimate),
    # A posterior covariance (the importance draws' or DAIS's) starts the
    # particles at its own width; the check's normal, which is a proposal, at
    # twice it.
    widen = if (.ctBackendMetricSource(fit) %in% c("is", "dais")) 1 else 2)

  out <- .ctBackendSampleRun(fit, sampletarget, chains = chains, warmup = warmup,
    draws = draws, cores = cores, saveEffects = saveEffects, seed = seed,
    control = control, verbose = verbose,
    progress = .ctBackendReporting(verbose),
    processes = processes, handles = handles)

  # Explosive dynamics in the posterior, looked for only when the run had an
  # explosive filter pass -- none means there is nothing to find. Not on the
  # state-explicit route, which has no filter.
  if (is.null(jointobjective) && isTRUE(out$sample$explosive_passes > 0L ||
      out$sample$forward_gradients > 0L)) {
    explosive <- .ctBackendExplosiveDraws(fit, out$estimate$rawposterior, cores)
    out$sample$explosive_draws <- explosive$draws
    out$sample$explosive_subjects <- explosive$subjects
  }

  # State-explicit only: the identifiability report is about the parameters,
  # so it needs the curvature that lets the states respond to them -- the
  # *profiled* joint Hessian, by the implicit-function theorem at this
  # (theta, z=0) point -- not the plain marginal `fit` carries (the filter's
  # own linearisation, which the state-explicit route exists to avoid
  # depending on for the answer) and not the corner of the naive joint matrix
  # either, which describes the parameters at a trajectory held fixed. Every
  # other route keeps the identifiability the placement already computed and
  # warned about, which `.ctBackendSampleAssemble()` carried through
  # unchanged above.
  if (!is.null(jointobjective)) {
    theta <- estimate[seq_len(npar)]
    module <- .ctJuliaModule(fit$model_spec$project)
    identhessian <- try(matrix(as.numeric(.ctBackendJuliaValue(
      module$ctsem_joint_hessian(jointobjective,
        .ctJuliaNumericVector(estimate), profile = TRUE))),
      nrow = npar, ncol = npar), silent = TRUE)
    if (inherits(identhessian, "try-error")) identhessian <- NULL
    out$estimate$innovations <- estimate[npar + seq_len(nstate)]
    out$estimate$states <- try(.ctJuliaJointStates(fit$model_spec,
      jointobjective, estimate), silent = TRUE)
    if (inherits(out$estimate$states, "try-error")) out$estimate$states <- NULL
    out$estimate$loglik_type <- "joint"
    out$identifiability <- .ctBackendIdentifiability(identhessian,
      .ctBackendRawParameterNames(out, npar), fit = out, at = theta)
    out$collapsedScales <- .ctBackendCollapsedScales(out)
    .ctBackendIdentifyWarn(out$identifiability, out$collapsedScales, NULL)
  }
  out
}

# The iterations a chain ran before its kept draws: the map's learning
# schedule and its final warm-up where the map sampled (`warmup` in its
# record), the warmup asked for otherwise. The map takes no `warmup`, so the
# count R resolved describes nothing it ran.
.ctBackendRanWarmup <- function(result, warmup) {
  ran <- result[["map"]][["warmup"]]
  if (is.null(ran)) as.integer(warmup) else as.integer(ran)[1L]
}

# The map's learning record (`ctsem_sample_map`): its cost in gradients and
# learning's share of it, and per window its draws a chain, the chains
# restarted, the summaries refitted, theta's shrinkage (NaN for the check
# window), the step its chains shared, the seconds its refit's rows and
# theta's map took, the smallest and largest step its chains settled and
# their deepest mean tree depth (a window lasts as long as its slowest chain),
# and how well the map it drew in fits (`.ctMapFitReading()`: `split`,
# `units_spread`, `units_link`). `kept` is that reading of the kept draws,
# `learnt` of the last full window where it says the map fits poorly, with
# the direction the map fits worst along, NULL otherwise.
.ctBackendMapRecord <- function(m, parnames, npar) {
  w <- m$windows
  windows <- if (length(w)) do.call(rbind, lapply(w, function(x)
    as.data.frame(lapply(x, function(v) as.numeric(v)[1L])))) else NULL
  list(gradients = as.numeric(m$gradients), learn_gradients = as.numeric(m$learn_gradients),
    learn_seconds = as.numeric(m$learn_secs), coordinates = as.integer(m$coordinates),
    integrated = isTRUE(m$integrated), coupled = as.integer(m$coupled), windows = windows,
    kept_gradients = as.numeric(m$kept_gradients),
    kept_seconds = as.numeric(.ctJuliaOr(m$kept_secs, NA_real_)),
    dimension = as.integer(npar) + as.integer(m$coordinates),
    kept = .ctMapFitReading(m$kept, parnames),
    learnt = .ctMapFitReading(m$learnt, parnames),
    # Whether the map was kept as built from the fit (`control$map = FALSE`).
    fixed = isTRUE(m$fixed),
    placed = isTRUE(m$placed),
    scale = if (!is.null(m$scale)) lapply(m$scale, as.numeric),
    functions = if (!is.null(m$functions)) lapply(m$functions, as.numeric),
    relearned = if (length(m$relearned)) do.call(rbind, lapply(m$relearned, function(x)
      as.data.frame(lapply(x, function(v) as.numeric(v)[1L])))),
    relearn_dropped = as.integer(.ctJuliaOr(m$relearn_dropped, 0L)))
}

# One of NUTS's readings of how well its learnt map fits
# (`_jmap_fit_reading`, sample_map.jl), named: the share of transitions that
# split a step and the parameters whose values where they started differ most
# from the others' (posterior sds, signed); the units' latent sum of squares'
# spread against a map that fits (1 there; NA without random effects) and the
# parameters it moves with (rank correlations); and, where read, the direction
# the map fits worst along (weights, the largest 1, signed relative to each
# other), its curvature times width and the gradients it took.
.ctMapFitReading <- function(r, parnames) {
  if (is.null(r)) return(NULL)
  named <- function(value, at) {
    at <- as.integer(at)
    stats::setNames(as.numeric(value)[seq_along(at)], parnames[at])
  }
  number <- function(x) {
    x <- as.numeric(x)[1L]
    if (is.nan(x)) NA_real_ else x
  }
  out <- list(draws = as.integer(r$draws), split = number(r$split),
    split_at = named(r$split_shift, r$split_at), spread = number(r$spread),
    link = named(r$link, r$link_at))
  if (!is.null(r$direction_at)) {
    out$direction <- named(r$direction, r$direction_at)
    out$direction_value <- number(r$direction_value)
    out$direction_gradients <- as.integer(r$direction_gradients)
  }
  out
}

# Gradients per effective draw on a standard normal of `dimension`
# coordinates under the map's own settle and draws: `2^depth - 1`, its
# mean tree depth interpolated on log10 of the dimension between those
# measured (`scripts/map-fit-2026-12/normalref.R`, three seeds a size), whose
# draws are as good as independent.
.ctMapNormalCost <- function(dimension) {
  at <- c(6, 10, 30, 100, 300, 1000, 3000, 10000)
  depth <- c(2.8, 2.9, 3.0, 3.6, 4.0, 4.0, 4.7, 5.0)
  2^stats::approx(log10(at), depth, log10(max(dimension, 1)), rule = 2)$y - 1
}

# The kept draws' gradients per effective draw of the worst parameter (bulk),
# and that as a multiple of a normal target of the sample's size.
.ctMapFitCost <- function(map, ess, npar) {
  fewest <- suppressWarnings(min(as.numeric(ess)[seq_len(npar)], na.rm = TRUE))
  map$cost <- if (is.finite(fewest) && fewest > 0 && length(map$kept_gradients))
    map$kept_gradients / fewest else NA_real_
  map$cost_normal <- map$cost / .ctMapNormalCost(map$dimension)
  map
}

# Up to three names joined in words.
.ctMapFitNames <- function(x) {
  x <- utils::head(x, 3L)
  if (length(x) < 2L) return(x)
  paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)])
}

# The parameters a reading names, by kind: those the random effects' spread
# moves with (where it is twice a map that fits or more), where the steps
# split, and the direction the map fits worst along. Entries under 0.3 name
# nothing a map that fits would not show.
.ctMapFitNamed <- function(r) {
  pick <- function(x) names(x)[abs(x) >= 0.3]
  split <- character()
  if (isTRUE(r$split >= 0.02)) {
    x <- r$split_at[abs(r$split_at) >= 0.3]
    if (length(x)) split <- paste(names(x), ifelse(x > 0, "is high", "is low"))
  }
  list(link = if (isTRUE(r$spread >= 2)) pick(r$link) else character(),
    split = split,
    direction = if (length(r$direction)) pick(r$direction) else character())
}

# The sampler's word once learning ends, where the last full learning window
# says the map fits poorly (sample_map.jl's `notice`): the remaining draws
# will be slow, and the parameters the random effects' spread moves with and
# the direction it fits worst along. Called from the engine, so it never
# throws.
.ctMapFitNotice <- function(parnames) {
  function(reading) {
    tryCatch(message(.ctMapFitLearntText(.ctMapFitReading(reading, parnames))),
      error = function(e) NULL)
    NULL
  }
}

.ctMapFitLearntText <- function(r) {
  named <- .ctMapFitNamed(r)
  paste0("The map the sampler learnt fits this posterior poorly, so the ",
    "remaining draws will be slow.",
    if (length(named$link)) paste0(" The spread of the random effects changes ",
      "with ", .ctMapFitNames(named$link), ". Writing the model so that the ",
      "spread does not change with them usually makes sampling faster."),
    if (length(named$direction)) paste0(" The map fits worst along a direction ",
      "that moves ", .ctMapFitNames(named$direction), "."))
}

# For a sample that ended short of its targets where an effective draw cost
# ten times a normal target's or more: what the map's kept draws say, in place
# of the advice to raise the draws. NULL otherwise. With `map = FALSE` no map
# was learnt, and the reason given is that.
.ctMapFitShortText <- function(diagnostics) {
  map <- diagnostics$map
  if (is.null(map) || !isTRUE(map$cost_normal >= 10)) return(NULL)
  named <- .ctMapFitNamed(map$kept)
  paste0("An effective draw cost ", signif(map$cost_normal, 2), " times what it ",
    "would on a normal posterior of this size, because ",
    if (isTRUE(map$fixed)) "with map = FALSE the sampler does not learn this posterior's shape." else
      "the map the sampler learnt fits this one poorly.",
    if (length(named$link)) paste0(" The spread of the random effects changes ",
      "with ", .ctMapFitNames(named$link), ". Writing the model so that the ",
      "spread does not change with them usually makes sampling faster."),
    if (length(named$split)) paste0(" Steps were shortened most where ",
      .ctMapFitNames(named$split), "."),
    " More draws help only slowly. ")
}

# Every name the sampler reads out of `control`, in one place.
#
# Kept beside `.ctBackendSampleControl()` because that is what reads most of
# them: a knob added there and not added here is refused as a typo, which is a
# loud failure and the right way round. The rest are read by
# `.ctBackendUncertaintySample()`/`.ctJuliaSampleFit()` (`chains`, `warmup`,
# `draws`, `seed`, `processes` and the others noted below) and
# `.ctBackendSampleEngine()` (`callback`).
.CT_SAMPLE_CONTROL_NAMES <- c(
  "maxdepth", "max_treedepth", "target_accept", "adapt_delta", "maxdelta",
  "init_scale", "adapt_metric",
  "minESS", "meanESS", "maxDraws", "rhatTarget", "settleTol",
  # How much to draw and how, which `ctFit()` used to take as arguments of its
  # own. `iter` is kept because it is what `chains` and `warmup` were always
  # expressed against, and because a script that passed it should keep working
  # through `sampleControl` as well as through the deprecated argument.
  # `intoverpop` overrides, for `ctFitUncertainty(fit, 'sample')`, the
  # route the fit's own `intoverpop` would sample (`.ctBackendSampleRoute()`);
  # `ctFit()` takes it as an argument of its own and refuses it here.
  "iter", "chains", "warmup", "draws", "seed", "saveEffects", "processes",
  "intoverpop", "stepsize",
  # Whether missing TI predictor values are sampled or held at their imputed
  # means, overriding the fit's `optimcontrol$tipredMissing`, as `intoverpop`
  # overrides its route; read by `.ctBackendUncertaintySample()`.
  "tipredMissing",
  # Which kernel draws the posterior: 'nuts' (NUTS adapting through a learnt
  # map, the default; with a fixed metric on the state-explicit target),
  # 'smc' (tempered SMC, wherever the latent states are not drawn) or 'saem'
  # (SAEM's sweeps for the effects, NUTS for the parameters given them, on
  # the joint target); resolved by `.ctBackendSamplerName()` and read by
  # `.ctBackendSampleControl()`.
  "sampler",
  # Whether NUTS learns its map, TRUE by default. FALSE keeps the map built
  # from the fit for the whole run, which is NUTS with a fixed metric: the
  # parameters whitened by the fit's Hessian (the check's normal on a
  # marginal target), each unit's effects centred and scaled by its summary
  # at the estimate, `warmup` iterations to tune the step size, and nothing
  # learnt (`fixed` in `ctsem_sample_map`). It is the reference the learnt
  # map is compared with. Read by `.ctSampleLearns()`.
  "map",
  # How many chains a stage of tempered SMC (`sampler = 'smc'`) runs, 200 by
  # default, its cloud every state they visit; read by
  # `.ctBackendSampleControl()`.
  "particles",
  # Whether tempered SMC's particles on a marginal target move on a coreset
  # of the units (sample_smc.jl), TRUE by default; FALSE is the oracle, as
  # for 'checked''s importance sampler. No other sampler R reaches has one
  # (`.CT_SAMPLE_SETTING_READERS`).
  "coreset",
  # Where the chains start on the joint target: 'fit' (the fit's estimate, the
  # default) or 'saem' (SAEM's own run and state, the default for SAEM's
  # kernel); read by `.ctBackendUncertaintySample()`.
  "placement",
  # The maximum check (R/ctBackendMaximumCheck.R): whether the map's first
  # learning window is read for it, which `checks` says (`ctFitUncertainty()`,
  # `optimcontrol$checks`), and whether a higher point is signalled to the
  # caller rather than warned about, which `ctFit(optimize = FALSE)` sets.
  "maximumcheck", "maximumstop",
  # Whether a joint sample of a Laplace fit reads the random-effects check,
  # making it where the fit has none, and starts from a variational fit where
  # it flags a standard error or more (`.ctSampleStart()`): `checks` says
  # (`ctFitUncertainty()`, `optimcontrol$checks`).
  "randomeffectscheck",
  # Whether the map places each unit of one block at its mode and curvature
  # given the parameters at every evaluation (`placed` in `ctsem_sample_map`,
  # sample_map.jl) rather than through its members' learnt summaries: TRUE, or
  # FALSE (the default). Read by `.ctBackendSampleControl()`.
  "placeUnits",
  # The map's three learnt corrections, each TRUE by default: a common
  # scale on the units' latent coordinates (`unit_scale`), each member's
  # summary as a function of the parameters fitted to exact solves
  # (`unit_functions`, sample_map_units.jl), and refits during the kept draws
  # (`keep_learning`). The functions' solves, memory and matrix form grow with
  # the square of a member's random effects, so a wide model may need them off;
  # all three FALSE is the map without them, the oracle. Read by
  # `.ctBackendSampleControl()`.
  "unitScale", "unitFunctions", "keepLearning",
  # Each member coupled to the parameters through the model cells its effects
  # reach, not by a straight line in the parameters alone (`cell_coupling`,
  # sample_map_cells.jl): TRUE by default, FALSE the oracle.
  "cellCoupling",
  "callback")

# Whether the deprecation has already been said this session.
.ct_sample_deprecation <- new.env(parent = emptyenv())

#' Fold the deprecated sampling arguments into \code{sampleControl}
#'
#' \code{ctFit()} took \code{iter}, \code{chains} and \code{control} as
#' arguments of its own, which put three of a sampler's settings in the
#' signature and the rest in a list -- and made \code{control} mean rstan's
#' control list on one backend and the julia sampler's settings on the other.
#' They are all entries of \code{sampleControl} now.
#'
#' Resolved here rather than threaded through: everything downstream, on both
#' backends, still receives \code{iter}, \code{chains} and \code{control} as
#' it always did, so the rename cannot change what a fit does. In particular
#' \code{control} still reaches \code{\link[rstan]{stan}} unchanged on the
#' stan path.
#'
#' Precedence is \code{sampleControl} first, because it is the argument being
#' kept. A deprecated argument that was *explicitly supplied* is used only for
#' what \code{sampleControl} does not say, and is reported either way -- a
#' silent deprecation teaches nobody, and a silently ignored one is worse.
#'
#' @param sampleControl The new list.
#' @param given Names the caller actually used, from \code{names(match.call())}
#'   in the calling function -- a default cannot be told from a value that
#'   happens to equal it any other way.
#' @param iter,chains,control The deprecated arguments, as they arrived.
#' @return A list of \code{iter}, \code{chains} and \code{control} to carry on
#'   with.
#' @keywords internal
.ctSampleControlResolve <- function(sampleControl = list(), given = character(0),
  iter = 1000L, chains = 2L, control = list()) {
  sampleControl <- .ctJuliaOr(sampleControl, list())
  control <- .ctJuliaOr(control, list())
  if (!is.list(sampleControl)) {
    stop("sampleControl must be a list of named sampler settings.", call. = FALSE)
  }
  deprecated <- intersect(c("iter", "chains", "control"), given)
  if (length(deprecated) && !isTRUE(.ct_sample_deprecation$said)) {
    .ct_sample_deprecation$said <- TRUE
    warning("ctFit(", paste(paste0(deprecated, " = "), collapse = ", "),
      ") is deprecated: sampling settings are entries of sampleControl now, ",
      "as in sampleControl = list(iter = 2000, chains = 4, warmup = 500). ",
      "What was passed here still takes effect when sampling. Said once per ",
      "session.",
      call. = FALSE)
  }

  # The deprecated `control` sits *under* `sampleControl`: an entry in both is
  # the new argument's.
  merged <- sampleControl
  for (name in setdiff(names(control), names(sampleControl))) {
    merged[[name]] <- control[[name]]
  }

  # `iter` and `chains` move into the list, so the list is where they are read
  # from; the arguments fill in only when the list is silent about them.
  resolved_iter <- if (!is.null(merged$iter)) merged$iter else iter
  resolved_chains <- if (!is.null(merged$chains)) merged$chains else chains
  merged$iter <- NULL
  merged$chains <- NULL

  list(iter = as.integer(resolved_iter)[1L],
    chains = as.integer(resolved_chains)[1L], control = merged)
}

# Refuse a control name nothing reads.
#
# `control$minESS` on `list(minEss = 100)` is NULL -- `$` on a list matches
# exactly or by unique prefix, and neither folds case. So the
# setting was accepted, ignored, and the run reported nothing about it: reported
# from a real session as a sampler that would not stop at an effective size the
# user had asked for. That is the shape this package refuses by name elsewhere
# (see the note on arguments honoured by one backend and ignored by the other),
# and there is no reason for the control list to be the exception.
#
# An error rather than a warning, and before any fitting rather than at the
# sampler: the whole cost of getting this wrong is a long run that answers a
# different question, and the cure is one character. A near match is named
# because case is what goes wrong most.
#' @keywords internal
.ctBackendSampleCheckControl <- function(control, listname = "control") {
  control <- .ctJuliaOr(control, list())
  if (!length(control)) return(invisible(NULL))
  if (is.null(names(control)) || any(!nzchar(names(control)))) {
    stop("Every entry of ", listname, " must be named. Accepted names: ",
      paste(sort(.CT_SAMPLE_CONTROL_NAMES), collapse = ", "), ".", call. = FALSE)
  }
  # ctFit()'s own `intoverpop` says what it samples; a second one in its
  # sampler settings could only contradict it.
  if (identical(listname, "sampleControl") && "intoverpop" %in% names(control)) {
    stop("sampleControl$intoverpop: ctFit()'s own intoverpop argument says ",
      "what is sampled ('none' the joint posterior, 'augmented' the filter's ",
      "marginal).", call. = FALSE)
  }
  if (identical(listname, "sampleControl") && "tipredMissing" %in% names(control)) {
    stop("sampleControl$tipredMissing: ctFit() takes it as ",
      "optimcontrol$tipredMissing.", call. = FALSE)
  }
  unknown <- setdiff(names(control), .CT_SAMPLE_CONTROL_NAMES)
  if (!length(unknown)) return(invisible(NULL))
  retired <- c(target = paste0("intoverpop says what is sampled: 'none' for ",
    "the joint posterior, 'augmented' for the filter's marginal"))
  hint <- vapply(unknown, function(name) {
    if (name %in% names(retired)) return(paste0(" (", retired[[name]], ")"))
    near <- .CT_SAMPLE_CONTROL_NAMES[tolower(.CT_SAMPLE_CONTROL_NAMES) ==
        tolower(name)]
    if (length(near)) paste0(" (did you mean ", near[1L], "?)") else ""
  }, character(1))
  stop(listname, " has ", if (length(unknown) > 1L) "entries" else "an entry",
    " the julia sampler does not read: ",
    paste0(unknown, hint, collapse = ", "),
    ". Accepted names: ", paste(sort(.CT_SAMPLE_CONTROL_NAMES),
      collapse = ", "), ".", call. = FALSE)
}

# The kernel `control$sampler` names: one default on every target (Charles,
# 2026-12-15), and the others by name.
#
# 'nuts', the default, runs NUTS adapting through a learnt map
# (`ctsem_sample_map`, sample_map.jl) wherever the target is a density of the
# parameters and the random effects the filter does not integrate: on the
# joint target, on the hybrid objective, where any effects the filter
# integrates exactly are integrated and each unit's remaining effects are
# partially non-centred from Gaussian summaries of its members' likelihoods,
# learnt from their scores in warm-up windows; and on a marginal target (a
# model without random effects, or an augmented fit), which is the joint's
# with no effect left to draw, from DAIS's normal where the call made one. It
# starts from the fit's estimate, not SAEM's placement. On the state-explicit
# target, which the map cannot run on, 'nuts' runs NUTS with the fit's metric
# (`ctsem_sample_marginal` over `[theta; z]`).
#
# Until 2026-12-15 'nuts' named NUTS with a fixed metric on every target and
# 'map' named it through the map. On the joint target the map was the
# default: through `ctFitUncertainty()` on the posterior race's 20 fixtures,
# two seeds each (dev2, review/SAMPLING-general-joint-map-2026-10-25.md), it
# reached the target in 39 runs of 40 and SAEM's kernel in 23, and took 2.3
# times less time an effective draw. With missing TI predictor values
# sampled, on 60 subjects with a random drift, intercept and initial mean and
# 8 subjects' predictor missing, it reached the target at all three seeds, at
# 1.9-4.3 effective draws a second, and SAEM's kernel at none (dev3, 6 cores;
# scripts/uncert-items-2026-10/map_ti.R). NUTS with a fixed metric on the
# joint vector never reached ESS 200 on three variance and nested models
# (review/POSTERIOR-race-2026-10-02.md). On a marginal target the interval
# check chose between tempered SMC, where it named directions in which the
# posterior departs from the Hessian's normal, and fixed-metric NUTS
# otherwise; SMC was then found to miss a scale parameter's lower tail while
# reporting convergence (review/SAMPLING-ess-diffusion-2026-12.md).
#
# 'smc' runs tempered sequential Monte Carlo (`ctsem_sample_smc`,
# sample_smc.jl), its moves NUTS through the learnt map. Where the sampled
# vector is the parameters alone (a marginal target, or the joint target where
# the filter integrates every effect, sampled as the marginal it is,
# `.ctSampleDrawsEffects()`), particles are carried from the check's normal --
# the DAIS normal where the fit has one -- to the posterior, then every
# particle a chain (review/SAMPLING-smc-2026-10-23.md). Where random effects
# are drawn they start from the map built at the estimate, move through the
# map refitted at each stage, and at the posterior hand over to NUTS's kept
# draws through the map (sample_smc_joint.jl,
# review/SAMPLING-smc-joint-target-2026-12.md). It is refused where the
# latent states are drawn.
#
# 'saem' runs SAEM's kernel (`ctsem_saem_sample`) on the joint target: the
# effects by SAEM's sweeps, the parameters given them by NUTS, placed by its
# own SAEM run. A marginal or state-explicit target has no effects for its
# sweeps.
#
# 'map', the old name of the default, is refused with the new one. NUTS with
# a fixed metric, which 'nuts' named until then, is `control$map = FALSE`
# (`.ctSampleLearns()`): the same runner with nothing learnt, on every target
# the map covers.
#' @keywords internal
.ctBackendSamplerName <- function(sampler) {
  if (is.null(sampler)) return("nuts")
  if (identical(sampler, "map")) {
    stop("control$sampler = 'map' is now 'nuts', the default: NUTS adapting ",
      "through a learnt map.", call. = FALSE)
  }
  if (!is.character(sampler) || length(sampler) != 1L ||
      !sampler %in% c("nuts", "smc", "saem")) {
    stop("control$sampler must be 'nuts', 'smc' or 'saem'.", call. = FALSE)
  }
  sampler
}

# Whether a run's NUTS runs through the map (`ctsem_sample_map`): wherever it
# is asked for, but on the state-explicit target.
.ctSampleMapped <- function(sampler, state_explicit = FALSE) {
  identical(sampler, "nuts") && !isTRUE(state_explicit)
}

# Whether a run's NUTS learns its map: wherever it runs through one, unless
# `control$map = FALSE` keeps the map built from the fit.
.ctSampleLearns <- function(sampler, state_explicit = FALSE, map = NULL) {
  .ctSampleMapped(sampler, state_explicit) && !isFALSE(map)
}

# `control$map`, TRUE unless the control says FALSE. It is NUTS's: with
# another sampler it is refused, since `sampler` and `map` together name the
# method and each other sampler has one way to run.
#' @keywords internal
#' @noRd
.ctSampleMapSetting <- function(control, sampler) {
  if (!is.null(control$map) && !identical(sampler, "nuts")) {
    stop("control$map says whether NUTS learns its map, and this run samples ",
      "with control$sampler = '", sampler, "'. Drop it.", call. = FALSE)
  }
  .ctMapSwitch(control, "map")
}

# Whether a run is tempered SMC on the joint target, whose particles hand over
# at the posterior to NUTS through the map's kept draws (sample_smc_joint.jl):
# its chains, budget, R-hat target and map settings are NUTS's. On a marginal
# target SMC's final phase is many short chains with no R-hat.
.ctSampleSmcJoint <- function(sampler, target) {
  identical(sampler, "smc") && !isTRUE(target$marginal) &&
    !isTRUE(target$state_explicit)
}

# The engine kernel a run takes, for what its settings mean: 'nuts' through
# the learnt map, 'fitmap' (NUTS through the map built from the fit, nothing
# learnt: `control$map = FALSE`), 'fixed' (NUTS with the fit's metric, on the
# state-explicit target), 'smc' (on a marginal target), 'smc_joint' or
# 'saem'.
.ctSampleKernel <- function(sampler, state_explicit = FALSE, marginal = FALSE,
  map = NULL) {
  if (identical(sampler, "nuts") && isTRUE(state_explicit)) "fixed" else
  if (identical(sampler, "nuts") && isFALSE(map)) "fitmap" else
  if (.ctSampleSmcJoint(sampler, list(marginal = marginal,
    state_explicit = state_explicit))) "smc_joint" else sampler
}

# Whether a sample's record has no R-hat to read: tempered SMC's final phase
# on a marginal target, whose many short chains start from particles already
# drawn from the posterior (sample_smc.jl). On the joint target its particles
# hand over to NUTS's chains through the map, which carry a map record.
.ctSampleNoRhat <- function(diagnostics) {
  identical(diagnostics$sampler, "smc") && is.null(diagnostics$map)
}

# No setting chooses the sampler: the default runs unless `control$sampler`
# names another (`.ctBackendSamplerName()`), and a setting the kernel that
# runs does not read is said to be unused. Charles decided it for the chain
# count on 2026-11-27 and for the rest on 2026-12-14. `ctFit(chains = 4)` is
# how 3.x asked for four chains.
#
# The kernels (`.ctSampleKernel()`) that read each setting some sampler does
# not, as `.ctBackendSampleEngine()` and `.ctBackendSampleRun()` pass them.
# A setting every kernel reads has no entry. The one table for the warning
# below and for the help page's list (`?ctFitUncertainty`): a setting added
# for one sampler gets its line here.
#
# Tempered SMC's chains start from its particles, so it has no warmup, step
# size or start spread to set, runs in the session, and on a marginal target
# reports no R-hat and decides its own chain count; on the joint target its
# particles hand over to NUTS's chains through the map, which take the chain
# count, the R-hat target and the map's learnt parts. NUTS through the learnt
# map takes its warm-up from its learning windows, none of them long enough
# for the metric's adaptation (`_adapt_windows`, 150 iterations); with nothing
# learnt (`fitmap`) its warm-up is `warmup` and the metric can adapt over it.
# SAEM's kernel keeps the parameters' metric it was placed with. A coreset
# runs under SMC on a marginal target only: the joint target's SMC has none
# (sample_smc_joint.jl), NUTS through the map has none, and the
# state-explicit objective is no sum over units (`_smc_coreset_capable`).
.CT_SAMPLE_SETTING_READERS <- list(
  chains = c("nuts", "fitmap", "fixed", "saem", "smc_joint"),
  warmup = c("fitmap", "fixed", "saem"),
  stepsize = c("nuts", "fitmap", "fixed", "saem"),
  init_scale = c("nuts", "fitmap", "fixed", "saem"),
  rhatTarget = c("nuts", "fitmap", "fixed", "saem", "smc_joint"),
  settleTol = "fixed",
  particles = c("smc", "smc_joint"),
  adapt_metric = c("fitmap", "fixed"),
  coreset = "smc",
  processes = c("nuts", "fitmap", "fixed", "saem"),
  map = c("nuts", "fitmap"),
  placeUnits = c("nuts", "fitmap"),
  unitScale = c("nuts", "smc_joint"),
  unitFunctions = c("nuts", "smc_joint"),
  keepLearning = c("nuts", "smc_joint"),
  cellCoupling = c("nuts", "fitmap", "smc_joint"))

# The settings among those that are switches. A kernel that does not read a
# switch has nothing for it to turn on, so FALSE written for one asks for
# what happens anyway and is not reported.
.CT_SAMPLE_SWITCHES <- c("adapt_metric", "coreset", "processes", "map",
  "placeUnits", "unitScale", "unitFunctions", "keepLearning", "cellCoupling")

# What a warning calls each kernel.
.CT_SAMPLE_KERNEL_LABELS <- c(nuts = "NUTS through the learnt map",
  fitmap = "NUTS without a learnt map (map = FALSE)",
  fixed = "NUTS on the latent states", saem = "SAEM's kernel",
  smc = "tempered SMC", smc_joint = "tempered SMC")

# The settings of the table above that `control` holds: those its caller
# wrote, where nothing has been added to it since.
.ctSampleSettingsGiven <- function(control) {
  settings <- names(.CT_SAMPLE_SETTING_READERS)
  settings[vapply(settings, function(name) !is.null(control[[name]]), logical(1))]
}

# A warning naming the settings the caller wrote (`given`) that `kernel`
# (`.ctSampleKernel()`) does not read. One rule for every setting: it replaced
# an error for the map's switches, a warning for the chain controls and
# silence for `coreset`, `particles` and `rhatTarget`.
.ctSampleSettingsUnused <- function(control, kernel,
  given = .ctSampleSettingsGiven(control)) {
  asks <- vapply(given, function(name) !(name %in% .CT_SAMPLE_SWITCHES &&
    isFALSE(control[[name]])), logical(1))
  read <- vapply(given, function(name)
    kernel %in% .CT_SAMPLE_SETTING_READERS[[name]], logical(1))
  unused <- given[asks & !read]
  if (!length(unused)) return(invisible(character()))
  warning(paste(unused, collapse = ", "), if (length(unused) > 1L) " are" else
    " is", " not used by ", .CT_SAMPLE_KERNEL_LABELS[[kernel]],
    ", the sampler for this fit.", call. = FALSE)
  invisible(unused)
}

# Where the chains start, `control$placement` resolved against the sampler
# (`control$sampler`, already resolved) and the target. 'fit' starts them
# around the fit's estimate, with its Hessian as the metric: NUTS's start,
# from which it learns its map. 'saem'
# runs SAEM from the fit's estimate (or, under `ctFit(optimize = FALSE)`, from
# the start and prior warm-up alone) and starts the chains from its state --
# its estimate, which targets the exact marginal posterior where the fit's
# optimum targets the Laplace approximation to it, and its chains' effects --
# which is SAEM's kernel's own start and its default. A marginal or
# state-explicit target has no effects to start, and takes 'fit'.
#' @keywords internal
.ctBackendPlacementFor <- function(control, marginal) {
  placement <- control$placement
  if (!is.null(placement) && (!is.character(placement) || length(placement) != 1L ||
      !placement %in% c("saem", "fit"))) {
    stop("control$placement must be 'saem' or 'fit'.", call. = FALSE)
  }
  if (isTRUE(marginal)) {
    if (identical(placement, "saem")) {
      stop("control$placement = 'saem' starts the chains from SAEM's draws of the ",
        "random effects, and this run samples the marginal or the latent states, ",
        "which has none to start. Use placement = 'fit'.", call. = FALSE)
    }
    return("fit")
  }
  if (!identical(control$sampler, "saem")) {
    if (identical(placement, "saem")) {
      stop("control$placement = 'saem' does not apply to control$sampler = '",
        .ctJuliaOr(control$sampler, "nuts"), "', which starts from the fit's ",
        "estimate. SAEM's placement is for control$sampler = 'saem'.", call. = FALSE)
    }
    return("fit")
  }
  .ctJuliaOr(placement, "saem")
}

# One of the map's learnt corrections (`unitScale`, `unitFunctions`,
# `keepLearning`, `cellCoupling`): TRUE unless the control says FALSE.
#' @keywords internal
#' @noRd
.ctMapSwitch <- function(control, name) {
  value <- control[[name]]
  if (is.null(value)) return(TRUE)
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop("control$", name, " must be TRUE or FALSE.", call. = FALSE)
  }
  value
}

# The sampler settings, from either spelling of the control list.
#
# `ctFit(optimize = FALSE)` took Stan's names for two of these and
# `ctFitUncertainty(fit, 'sample')` takes the engine's, so both are read here
# rather than each entry point quietly ignoring what the other documents. The
# rest are spelled the same on both, and the whole list is assembled in one
# place so that a knob added for one cannot go missing from the other -- which
# is how `minESS` and its three companions came to be documented on the
# sampler alone and passed only by `ctFit()`.
#' @keywords internal
.ctBackendSampleControl <- function(control) {
  control <- .ctJuliaOr(control, list())
  settings <- list(
    maxdepth = as.integer(.ctJuliaOr(control$maxdepth,
      .ctJuliaOr(control$max_treedepth, 10L))),
    target_accept = as.numeric(.ctJuliaOr(control$target_accept,
      .ctJuliaOr(control$adapt_delta, 0.8))),
    maxdelta = as.numeric(.ctJuliaOr(control$maxdelta, 1000)),
    # How widely the chains' starts are spread about the placement's centre.
    # From the fit's estimate (`placement = 'fit'`, every sampler's start but
    # SAEM's kernel's) the spread is one draw from the metric the chains
    # start with, the Laplace approximation's; under SAEM's placement it is
    # one draw from SAEM's complete-data information, which is narrower than
    # the posterior by the information the random effects hide.
    #
    # 2, not 1? The Laplace draw has the right shape and the wrong width: Laplace understates spread
    # wherever the posterior is skewed or heavy-tailed, which is the case
    # `likelihood = 'quadrature'` exists to repair. Starting every chain from that
    # narrower distribution makes R-hat compare chains that began already
    # agreeing, so it reads low exactly where the approximation is worst and the
    # diagnostic is needed most. Over-dispersing costs a little warmup and
    # would restore the comparison Stan gets from its uniform [-2, 2] start.
    #
    # **Left at 1 until that is measured rather than argued.** The reasoning
    # above is the same shape as the reasoning that made `settle_tol` look
    # obviously right, and `settle_tol` lost by a factor of 5.5. Raising this
    # moves every user's diagnostics, so it needs a comparison on an identified
    # model -- the one attempted here diverged on every transition at 1, 1.5 and
    # 2 alike, so it discriminated nothing. `control$init_scale` takes any value
    # meanwhile.
    init_scale = as.numeric(.ctJuliaOr(control$init_scale, 1)),
    # A step size for every chain to start from, instead of each estimating
    # its own. `_init_stepsize` doubles or halves from 1 until one leapfrog
    # step under one momentum draw crosses an acceptance of a half, at that
    # chain's own starting point, so its answer differs between chains for
    # reasons that carry no information. Warmup erases that; `warmup = 0` has
    # nothing to erase it with, which is why chains asked for no warmup came
    # back some fast and divergent and others fine.
    #
    # Supplied here rather than shared inside the engine, deliberately: one
    # estimate computed per run there answers differently in a worker process
    # than in this session, because a worker runs the subject loop at its own
    # width, which shifts the last bits of the density, and the ladder's
    # threshold turns that into a factor of two.
    stepsize = as.numeric(.ctJuliaOr(control$stepsize, 0)),
    # `adapt_metric` defaults to FALSE, which is a change, and it is measured
    # rather than argued. Warmup re-estimates the metric from 150 iterations
    # up; the metric it replaces is `inv(-H)` for the *exact* Hessian at the
    # mode. Stan shrinks its estimate toward the identity because the identity
    # is all it starts with -- here the starting point is already the right
    # answer, and a few hundred draws cannot improve on it.
    #
    # Three models on dev1, 4 chains x 200 draws, adapt against Laplace-only:
    #
    #   model        warmup   eps (adapt)   eps (laplace)   s (adapt)   s (lap)
    #   informative     200   0.533-0.580   0.708-0.726         393       324
    #   informative     500   0.510-0.668   0.762-0.781         650       533
    #   sparse          200   0.198-0.525   0.613-0.629          99        75
    #   sparse          500   0.243-0.503   0.632-0.699         175       126
    #   wider           200   0.284-0.431   0.616-0.665         218       169
    #   wider           500   0.428-0.443   0.638-0.676         320       275
    #
    # Every cell: a smaller step size, deeper trees, 15-40% more time, and
    # never more effective draws (`sparse` at 200 gave 800 against 595, and
    # `wider` at 500 782 against 688). Below 150 the two are the same run,
    # which is the control -- and those cells agree.
    #
    # It is a setting rather than a removal because the reasoning for it is
    # sound wherever the starting metric is *not* exact, which is any route
    # whose curvature had to be repaired or floored.
    adapt_metric = isTRUE(.ctJuliaOr(control$adapt_metric, FALSE)),
    sampler = .ctBackendSamplerName(control$sampler),
    # Whether NUTS learns its map (`.ctSampleLearns()`).
    map = .ctSampleMapSetting(control, .ctBackendSamplerName(control$sampler)),
    particles = max(2L, as.integer(.ctJuliaOr(control$particles, 200L))[1L]),
    # Tempered SMC's particles on a marginal target move on a coreset of the
    # units: the full density, evaluated once a particle a stage for the
    # weights anyway, corrects the moves exactly (sample_smc.jl). This costs
    # accuracy nothing and `FALSE` is the oracle, as for the importance
    # sampler's coreset (`.ctCoresetLpg()`). Inert with fewer than two units.
    # The engine's fixed-metric NUTS has one on a parameter-only objective
    # (`ctsem_sample_marginal`, sample_surrogate.jl), which R reaches on the
    # state-explicit target only, whose objective is no sum over units.
    coreset = !isFALSE(control$coreset),
    placed = isTRUE(control$placeUnits),
    unit_scale = .ctMapSwitch(control, "unitScale"),
    unit_functions = .ctMapSwitch(control, "unitFunctions"),
    keep_learning = .ctMapSwitch(control, "keepLearning"),
    cell_coupling = .ctMapSwitch(control, "cellCoupling"))

  # A setting the sampler does not read is said to be unused before any
  # engine call (`.ctSampleSettingsUnused()`), and the engine call leaves it
  # out (`.ctBackendSampleEngine()`).

  # Sampling targets, when asked for, and absent from the call when not: the
  # engine reads zero as "no target", so an unset element here and an omitted
  # argument there mean the same thing. Left unset the sampler takes exactly
  # the draws it was told to; set, it keeps going until the effective sample
  # size is there or the budget runs out, which is usually what a user wanted
  # from a draw count they had to guess at.
  #
  # `settleTol` ends warmup early once the metric stops moving between windows.
  # It is off by default and should stay off: measured on the N=200 augmented
  # marginal route it cost 1795 s for min ESS 142.8 where the fixed schedule
  # spent 559 s for min ESS 246.3, a factor of 5.5 against. A settled metric is
  # not a good metric, and the sampling phase pays for the shortened warmup on
  # every draw.
  # `.ctEssTarget` (200) by default, the target every draw-producing route
  # shares: "stop once every parameter has 200 effective draws and the chains
  # agree", within a budget of `.ctSampleBudgetMultiple` times the draws asked
  # for (see `.ctBackendSampleBudget()`), and a run that ends short of it says
  # so (`.ctSampleWarn()`).
  #
  # It is the *worst* coordinate that has to reach it, not the mean, which is
  # what makes 200 a defensible floor rather than a loose one -- the 2.5% and
  # 97.5% quantiles `summary()` reports are the part that needs the draws, and
  # they need them for every parameter, not on average. `minESS = 0` turns it
  # off and takes exactly the draws asked for.
  settings$min_ess <- as.numeric(.ctJuliaOr(control$minESS, .ctEssTarget))
  if (!isTRUE(settings$min_ess > 0)) settings$min_ess <- NULL
  if (!is.null(control$meanESS)) settings$mean_ess <- as.numeric(control$meanESS)
  if (!is.null(control$maxDraws)) settings$max_draws <- as.integer(control$maxDraws)
  if (!is.null(control$rhatTarget)) settings$rhat_target <- as.numeric(control$rhatTarget)
  if (!is.null(control$settleTol)) settings$settle_tol <- as.numeric(control$settleTol)
  settings
}

# What to sample, in a form that survives a process boundary.
#
# A Julia objective is a handle into one session and cannot be sent anywhere, so
# a worker has to build its own. A chain is therefore described by what that
# rebuild needs -- where to start, how many of those coordinates are parameters,
# which of the engine's two entry points, and whether the objective is the
# state-explicit one -- and `.ctBackendSampleObjective()` turns the description
# back into a handle wherever it lands. The Hessian travels as the plain matrix
# it is, so the workers metre their chains with the parent's rather than each
# spending 2n gradients recomputing it.
#
# `marginal` and `state_explicit` are separate because they are different
# questions. `marginal` says the random effects are integrated out rather than
# sampled, which selects the engine's marginal entry point; `state_explicit`
# says the latent trajectory is sampled alongside the parameters, which changes
# the objective rather than the entry. The second implies the first -- the state
# route cannot be combined with the Laplace effect route at all -- but not the
# reverse.
#' @keywords internal
# The curvature the marginal sampler's metric and starting spread are read
# from, where it is not the fit's Hessian itself (`NULL` then): that Hessian,
# rescaled along each direction where
# `uncertainty = 'checked'` measured the posterior's width to differ from it,
# to the width it measured (`$normalcheck$widths`, variances in units of the
# Hessian's). In the coordinates where the Hessian's normal is N(0, I) that
# sets the precision along each such direction `w` to `1 / width`; in raw ones
# it adds `(P w)(1 / width - 1)(P w)'`, `P` the information.
#
# A metric many times too wide along a direction makes the leapfrog
# overshoot there, so the step size shrinks to cope and every other direction
# moves at the deepest tree; this sets each measured direction to the width
# measured. Not shown to help on a shell: on a 100-subject model whose item
# loading has one (scripts/gsm-uncertainty-2026-10/trial_metric.R and
# metric_flat.R, dev1/dev2), NUTS failed with the Hessian's metric (R-hat 4.2)
# and with this one (3.9), and also with the shell's flat rotation, which the
# check cannot see, given its measured width (2.6). It converged (1.06) only
# when that rotation was pinned, which samples a slice of the posterior; a
# curved shell is beyond any constant metric. The joint route recomputes its
# population block and reads this only as a fallback. Only the engine reads
# it: the sampled fit keeps the exact Hessian as `uncertainty$hessian`, which
# the identifiability report reads.
# Where the sampler's metric comes from, best first: 'is', the covariance of
# `'checked'`'s importance draws where they were used, weighted, and number at
# least twice the dimension in effective size (`fit$estimate$cov`); 'dais', the
# normal DAIS moved to the posterior's moments; 'check', the Hessian rescaled
# to the widths the normal check measured; 'hessian', nothing better.
#
# The draws first, because a metric from draws of the posterior beat DAIS's
# damped covariance by 6.8 times in effective sample per gradient on the
# 75-parameter time series (the same seed and stopping rule; 5-13 times at
# three seeds in the chart session's fixed-budget runs,
# review/SAMPLING-smc-2026-10-23.md): DAIS's spread is 0.75 of the posterior's
# by design, 0.39 in its worst direction there, and NUTS pays for a metric
# that is too narrow with slow mixing along what it underestimates. The
# importance draws are draws of the posterior wherever the check passed them;
# fewer effective draws than twice the dimension make a covariance noisier in
# its small directions than the damped one, which is where the bar sits.
#' @keywords internal
#
# A covariance serves only the coordinates it was made on. Where missing TI
# predictor values are sampled they join the parameters
# (`.ctJuliaTIMissingSampleFit()`), and the importance draws' and DAIS's
# covariances, made on the parameters alone, do not cover them.
.ctBackendMetricSource <- function(fit) {
  d <- fit$uncertainty$details
  npar <- length(fit$estimate$raw)
  covers <- function(C) is.matrix(C) && nrow(C) == npar && all(is.finite(C))
  is <- d$importance_sampling
  if (isTRUE(is$used) && isTRUE(is$weighted) && is.numeric(is$ess) &&
      isTRUE(is$ess >= 2 * npar) && covers(fit$estimate$cov)) return("is")
  if (covers(d$dais$cov)) return("dais")
  if (!is.null(fit$uncertainty$hessian) && length(d$normalcheck$widths)) return("check")
  "hessian"
}

# A covariance's precision along the directions it holds, and nothing along
# the rest: a direction the check's covariance dropped as unidentified is a
# null direction of the posterior's covariance too, and the engine's
# `_bounded_inverse` then floors it and gives it a wide momentum, as it does
# for the Hessian's. A plain `solve` here was singular on such a fit
# (reciprocal condition number 1e-25) and stopped the first sample after it.
# Returned with the Hessian's sign, which is what the engine reads.
#' @keywords internal
.ctBackendCovPrecision <- function(C) {
  C <- as.matrix(C)
  e <- eigen((C + t(C)) / 2, symmetric = TRUE)
  keep <- e$values > .ctFlatDirectionRtol() * max(e$values)
  V <- e$vectors[, keep, drop = FALSE]
  P <- V %*% (t(V) / e$values[keep])
  -(P + t(P)) / 2
}

.ctBackendSampleMetric <- function(fit) {
  # The posterior's own covariance where `'checked'` has one -- its importance
  # draws' where they passed, else the normal DAIS moved to the posterior's
  # moments (`.ctBackendMetricSource()`) -- which is what warmup adaptation
  # would estimate and measurement says not to re-estimate; read before the
  # Hessian's rescaling, which it supersedes.
  source <- .ctBackendMetricSource(fit)
  C <- switch(source, is = fit$estimate$cov, dais = fit$uncertainty$details$dais$cov, NULL)
  if (!is.null(C)) {
    metric <- .ctBackendCovPrecision(C)
  } else if (identical(source, "check")) {
    H <- fit$uncertainty$hessian
    check <- fit$uncertainty$details$normalcheck
    information <- -(H + t(H)) / 2
    # The check's directions are units of the parameters' normal. Where sampled
    # TI values extend the Hessian, the parameters' information is its leading
    # block, so the directions padded with zeros there rescale the extended
    # normal along the same directions by the same widths.
    D <- check$directions
    D <- rbind(D, matrix(0, nrow(information) - nrow(D), ncol(D)))
    PW <- information %*% D
    rescaled <- information + PW %*% diag(1 / check$widths - 1, length(check$widths)) %*% t(PW)
    metric <- -(rescaled + t(rescaled)) / 2
  } else metric <- NULL
  metric
}

# The fit with the check `uncertainty = 'checked'` makes
# (`.ctOptimNormalCheck()`) where it has a Hessian and no check: the placement
# of `ctFit(optimize = FALSE)`, which forms only the Hessian, and a fit made
# with another method. Also where the fit's check named directions and made
# no centre, as `'hessian'`'s does not: DAIS below starts there. The marginal sampler starts from the posterior the check
# expects (`.ctBackendSampleMetric()`), which the Hessian alone is not. The check
# costs a few hundred gradients, a small share of a sampler's thousands. On a
# 75-parameter time series (one subject, six coupled processes) the check took
# 5 s and named 67 directions, and in 25 minutes of NUTS from it two runs
# reached min ESS 48 and 101, against 28 from the Hessian's metric
# (scripts/gsm-uncertainty-2026-10/nuts_default_ts.R and nuts_metric_ts.R,
# dev1).
#
# A fit that ended on a jump keeps its Hessian, the continuation's: the
# Laplace objective jumps where the check would look, which is why ctFit()
# does not run 'checked' on it before the correction.
#
# Where the check names directions and the fit carries no posterior covariance
# of its own -- neither 'checked''s importance draws nor its DAIS normal, as a
# fit with the default 'hessian' does not -- 'checked''s DAIS stage is run
# here too (`.ctPlaceDais()`), on the Laplace objective, and its normal is the
# metric (`.ctBackendMetricSource()`, 'dais') and SMC's start. The fit's own
# record is what the sampled fit replaces, so nothing else is kept. A default
# fit's sample call with and without it (2026-11-01,
# review/SAMPLING-dais-in-sample-2026-11-01.md): on the 75-parameter time
# series, 67 directions named, its 28 s took SMC from 22-23 stages to 8-10
# and the call from 559-742 s to 326-358, at the same accuracy; on five small
# models, 2-9 named, DAIS took 1-9 s and the calls were level within their
# seeds' spread.
#
# `seed` draws both from a stream of their own, the caller's left as it was:
# seeded from R's stream, two sample calls one after the other, the same
# `control$seed` given, took different DAIS normals and so different metrics
# and draws (test-julia-sample.R's processes test, dev2).
#' @keywords internal
.ctBackendSampleCheck <- function(fit, cores = 1L, verbose = 0, seed = NULL) {
  u <- fit$uncertainty
  if (is.null(u$hessian) || !is.null(fit$laplace$jump)) return(fit)
  if (!is.null(seed)) {
    restore <- .ctStreamKeep(seed)
    on.exit(restore(), add = TRUE)
  }
  previous <- .ctBackendSetMaxChunks(cores)
  on.exit(.ctBackendRestoreMaxChunks(previous), add = TRUE)
  made <- u$details$normalcheck
  if (is.null(made) || (is.matrix(made$directions) && ncol(made$directions) > 0L &&
      is.null(made$centre))) {
    checked <- tryCatch(ctOptimComputeUncertainty(est = as.numeric(fit$estimate$raw),
      standata = .ctBackendDataShape(fit), sm = NULL, lpgFunc = .ctBackendLpgFunc(fit),
      uncertainty = "checked", finishsamples = 2L, cores = cores, matsetup = NA,
      verbose = verbose, hessian = u$hessian),
      error = function(e) {
        warning("The interval check for the sampler's metric failed (",
          conditionMessage(e), "); sampling from the Hessian's.", call. = FALSE)
        NULL
      })
    if (!is.null(checked$details$normalcheck))
      fit$uncertainty$details$normalcheck <- checked$details$normalcheck
  }
  check <- fit$uncertainty$details$normalcheck
  if (!.ctBackendMetricSource(fit) %in% c("check", "hessian") ||
      !is.matrix(check$directions) || !ncol(check$directions)) return(fit)
  est <- as.numeric(fit$estimate$raw)
  place <- list(uncertaintyfit = list(cov = ctOptimCovFromHessian(u$hessian, warn = FALSE),
    details = list()), directions = check$directions, widths = check$widths,
    centre = .ctJuliaOr(check$centre, est), guard = NULL, dais = NULL)
  lpg <- .ctCoresetLpg(fit, .ctBackendLpgFunc(fit, gradient = FALSE))
  placed <- tryCatch(.ctPlaceDais(place, lpg, est, control = list(),
    hold = u$details$flatdirections$vectors, named = NULL, verbose = verbose),
    error = function(e) {
      warning("DAIS for the sampler's metric failed (", conditionMessage(e),
        "); sampling from the check's.", call. = FALSE)
      NULL
    })
  dais <- placed$uncertaintyfit$details$dais
  if (isTRUE(dais$used)) fit$uncertainty$details$dais <- dais
  fit
}

.ctBackendSampleTarget <- function(estimate, npar, marginal = FALSE,
  state_explicit = FALSE, hessian = NULL, gradient = "adjoint", placement = "fit",
  metric = NULL, smcstart = NULL, widen = 2) {
  list(estimate = as.numeric(estimate), npar = as.integer(npar)[1L],
    marginal = isTRUE(marginal), state_explicit = isTRUE(state_explicit),
    hessian = if (is.null(hessian)) NULL else as.matrix(hessian),
    # What the engine reads in its place, when not the Hessian itself; see
    # `.ctBackendSampleMetric()`.
    metric = if (is.null(metric)) NULL else as.matrix(metric),
    placement = placement,
    gradient = gradient,
    # Where tempered SMC's particles start, and how many times the metric's
    # sds wide: the DAIS normal at 1x where the fit has one, the check's at
    # 2x otherwise (`.ctBackendSmcStart()`).
    smcstart = if (is.null(smcstart)) as.numeric(estimate) else as.numeric(smcstart),
    widen = as.numeric(widen))
}

# Where tempered SMC starts its particles: the DAIS normal's centre where
# `'checked'` moved one (`$details$dais$centre`), the check's centre where it
# made one, the estimate otherwise. Each is nearer the mass than the one
# before: from the DAIS normal the closed forms took one to three stages
# against six to fourteen from the check's.
#' @keywords internal
.ctBackendSmcStart <- function(fit, estimate) {
  d <- fit$uncertainty$details
  start <- .ctJuliaOr(d$dais$centre, .ctJuliaOr(d$normalcheck$centre, estimate))
  start <- as.numeric(start)
  if (length(start) != length(estimate) || any(!is.finite(start))) return(as.numeric(estimate))
  start
}

# How many draws each of tempered SMC's final chains takes, and may extend
# to. The chains start from particles already at the posterior, so there is no
# warmup and every draw counts; twenty a chain is where the per-chain
# autocorrelation can be estimated at all, and the budget is the same
# multiple of the draws asked for as the chains', spread over the particles.
# The engine runs as many of them as the effective-size target needs and
# shares the particles' budget among those (sample_smc.jl).
#' @keywords internal
.ctBackendSmcBudget <- function(draws, particles, settings) {
  particles <- max(2L, as.integer(particles)[1L])
  ess_target <- max(.ctJuliaOr(settings$min_ess, 0), .ctJuliaOr(settings$mean_ess, 0))
  first <- max(20L, as.integer(ceiling(ess_target / particles)))
  max_draws <- if (!is.null(settings$max_draws))
    max(first, as.integer(ceiling(settings$max_draws / particles))) else
    max(first, as.integer(ceiling(.ctSampleBudgetMultiple * max(1L, as.integer(draws)) /
      particles)))
  list(first = first, max_draws = max_draws)
}

# The objective a target names, in whichever process asks for it. Both branches
# are cached per process and keyed on content, so a worker pays for the build
# once and the parent's own handle is reused rather than rebuilt.
#
# Every sampler samples the fit's objective: on the joint target the effects
# its filter integrates are integrated in the density, whichever sampler
# draws it, and reported from their exact conditional (`report` in
# `.ctBackendSampleEngine()`). The one exception is SAEM's kernel, which
# steps a full-rank covariance from sampled deviations and so samples every
# effect, on the layer.
#' @keywords internal
.ctBackendSampleObjective <- function(fit, target, sampler = NULL) {
  if (isTRUE(target$state_explicit)) .ctJuliaJointObjective(fit, target$npar) else {
    # A variational fit's joint target is the Laplace objective's of the same
    # specification: the joint posterior holds no approximation of the
    # effects, and the chains start at the variational estimate. Its bound is
    # never sampled (`.ctBackendSampleRoute()`).
    if (.ctBackendVariational(fit$model_spec)) fit$model_spec$laplace$variational <- NULL
    .ctJuliaObjective(fit, layer = identical(sampler, "saem") && !isTRUE(target$marginal))
  }
}

# How many draws per chain a run starts with and may extend to, given the count
# asked for and the effective-size target.
#
# A target turns the draw count into a size to aim at rather than a count to
# take. It used to be inert without `maxDraws`: the engine takes `ndraws` and
# then extends towards `max_draws`, which defaulted to `ndraws` itself, so
# there was nothing to extend into and the target could only ever be reported
# after the fact. Then the count asked for became the budget, which could only
# shorten a run -- and at the defaults it stopped short on most models that
# needed sampling at all: job M's runs (dev2, 2026-09-29) ended at min ESS 100
# (cf6), 70 (gA1p), 165 (gD1p), 107 (gN1p) and 32 (smallp) against the target
# of 200. So the budget is `.ctSampleBudgetMultiple` times the count asked
# for, which those numbers would have reached on all but smallp -- whose
# chains disagreed (R-hat 1.12), where more draws are not the answer and the
# shortfall is warned about instead (`.ctSampleWarn()`). `maxDraws`, given,
# is the budget instead; `minESS = 0` takes exactly the count asked for.
#
# The first batch is sized from the *target*, not from the budget, and that
# distinction is the whole of whether the target does anything. A quarter of
# the budget was the first rule here and it is useless for a small target: on
# a 1900-draw budget with `minESS = 100` the first batch was 475 draws, which
# on five chains is already about 2300 effective ones, so the target was met
# before it could ever bind and the run returned 29 times what was asked for.
#
# Effective size cannot exceed the draws behind it, so `minESS` needs at least
# `minESS / nchains` draws per chain and there is no point asking for fewer.
# The floor of 50 is about the estimators rather than the target: split R-hat
# and effective size read off a few dozen draws are too noisy to stop on, and
# `rhatTarget` is ANDed with the size target so a batch that cannot support
# an R-hat estimate just spends a round of scheduling.
#
# Which is worth saying plainly, because it is the other half of the surprise:
# a small `minESS` does not buy a short run. The rule is min ESS *and* mean
# ESS *and* R-hat, and at a small size target R-hat is what binds -- so a run
# asked for `minESS = 100` stops when the chains agree, with whatever
# effective size that took, which is usually far more than 100.
.ctSampleBudgetMultiple <- 4L

#' @keywords internal
.ctBackendSampleBudget <- function(draws, chains, settings) {
  draws <- max(1L, as.integer(draws)[1L])
  # Not `target`: that name is the sampling target elsewhere in this file, and
  # shadowing it once replaced the target with a number.
  ess_target <- max(.ctJuliaOr(settings$min_ess, 0), .ctJuliaOr(settings$mean_ess, 0))
  # A stated `maxDraws` caps the run, the first batch included: the engine runs
  # to the larger of the two, so a first batch past it was the run's length.
  if (!is.null(settings$max_draws)) {
    cap <- max(1L, as.integer(settings$max_draws)[1L])
    return(list(first = min(draws, cap), max_draws = cap))
  }
  if (!isTRUE(ess_target > 0)) return(list(first = draws, max_draws = NULL))
  first <- max(50L, ceiling(ess_target / max(1L, as.integer(chains))))
  list(first = max(1L, min(draws, as.integer(first))),
    max_draws = .ctSampleBudgetMultiple * draws)
}

# The target a run aimed for, as recorded on the fit (`$sample$ess_target`), or
# NA when it had none.
#' @keywords internal
.ctBackendSampleTargetESS <- function(control) {
  .ctJuliaOr(.ctBackendSampleControl(control)$min_ess, NA_real_)
}

# The R-hat a run stopped at, as recorded on the fit (`$sample$rhat_target`);
# 1.01 unless `rhatTarget` said otherwise, as in the engine's stopping rule.
#' @keywords internal
.ctBackendSampleTargetRhat <- function(control, target = NULL) {
  settings <- .ctBackendSampleControl(control)
  # Tempered SMC on a marginal target reports no R-hat (sample_smc.jl): its
  # many short chains start from particles already drawn from the posterior,
  # so their agreement says nothing, and their split R-hat reads
  # autocorrelation. The effective size is what it stops on. On the joint
  # target its particles hand over to NUTS's chains, which stop by R-hat.
  if (identical(settings$sampler, "smc") &&
      !.ctSampleSmcJoint(settings$sampler, target)) return(Inf)
  as.numeric(.ctJuliaOr(settings$rhat_target, 1.01))
}

# Call the engine's sampler, and return what it returned.
#
# The one place either entry point reaches the sampler from, and the one place a
# worker reaches it from too. Everything above it was duplicated until it
# drifted: the two argument lists had diverged over five settings, and the ones
# only `ctFit()` passed were documented on the standalone sampler as though
# they worked there too.
#
# `progress` is separate from `verbose` because the two paths decide it
# differently -- a `control` entry on `ctFitUncertainty(fit, 'sample')`, and on
# the fitting path anyone watching
# a console, since sampling there follows an optimisation that has already been
# printing and silence after it reads as a finished run rather than a running
# one.
#' @keywords internal
.ctBackendSampleEngine <- function(fit, target, chains, warmup, draws, cores,
  saveEffects, seed, control, verbose, progress = .ctVerboseOn(verbose),
  callback = control$callback, coordinate = NULL) {

  settings <- .ctBackendSampleControl(control)
  smc <- identical(settings$sampler, "smc")
  smcjoint <- .ctSampleSmcJoint(settings$sampler, target)
  budget <- if (smc && !smcjoint) .ctBackendSmcBudget(draws, settings$particles,
    settings) else .ctBackendSampleBudget(draws, chains, settings)
  draws <- budget$first
  settings$max_draws <- budget$max_draws
  module <- .ctJuliaModule(fit$model_spec$project)
  # NUTS on the map's runner, and whether it learns the map there or keeps
  # the one built from the fit (`control$map = FALSE`). A setting of the map
  # that this run's sampler does not read was said to be unused before the
  # call (`.ctSampleSettingsUnused()`) and is left out of it below.
  mapped <- .ctSampleMapped(settings$sampler, target$state_explicit)
  learns <- mapped && settings$map
  saem <- identical(settings$sampler, "saem")
  objective <- .ctBackendSampleObjective(fit, target, settings$sampler)
  # A marginal target is the fit's objective, read at the fit's modes held:
  # a function of the parameters given the fit, which a chain's own history
  # would not give (R/ctJuliaFitModes.R).
  if (isTRUE(target$marginal) && !isTRUE(target$state_explicit)) {
    .ctJuliaHoldModes(fit$model_spec, .ctJuliaFitModes(fit))
  }
  # NUTS reports the effects in the layer's layout, which
  # labels them (`.ctBackendEffectIndex()`): on the hybrid objective a unit
  # whose effects are all integrated keeps no block. Where nothing is
  # integrated the layer is the same cached objective. SAEM's kernel samples
  # on the layer, and a marginal sample reports no effects.
  report <- if (!isTRUE(target$marginal) && !isTRUE(target$state_explicit) && !saem)
    .ctJuliaObjective(fit, layer = TRUE) else NULL

  # Chains are the parallel axis, and in one session they can only be concurrent
  # if it was started with threads for them. Said once, here, because the
  # alternative is a user concluding the sampler is slow when it is running four
  # chains on one thread. Not said in a worker, which runs a single chain.
  if (chains > 1L) {
    threads <- tryCatch(as.integer(.ctJuliaEval("Threads.nthreads()")),
      error = function(e) NA_integer_)
    if (!is.na(threads) && threads < chains) {
      message("The Julia session has ", threads, " thread(s) and ", chains,
        " chains were asked for, so they will run one after another. ",
        "ctJuliaSetup(threads = ", chains, ", force = TRUE) before fitting ",
        "runs them together.")
    }
  }

  # On a marginal target the map starts where tempered SMC's particles would
  # (`.ctBackendSmcStart()`), the DAIS normal's centre where the call made one,
  # with its covariance as the whitening (`target$metric`).
  start <- if (mapped && isTRUE(target$marginal)) target$smcstart else target$estimate
  arguments <- list(objective, .ctJuliaNumericVector(start),
    nchains = as.integer(chains), nwarmup = as.integer(warmup),
    ndraws = as.integer(draws), seed = as.integer(seed)[1L],
    maxdepth = settings$maxdepth, target_accept = settings$target_accept,
    maxdelta = settings$maxdelta, init_scale = settings$init_scale,
    stepsize = settings$stepsize,
    verbose = isTRUE(progress),
    progress_overwrite = .ctProgressOverwrite(verbose),
    progress_sink = if (isTRUE(progress)) .ctProgressSink(
      .ctProgressOverwrite(verbose)) else NULL)
  # The metric's adaptation belongs to NUTS with a warm-up of its own: SAEM's
  # kernel has none, and the learnt map's warm-ups are its windows', too
  # short for it (`.CT_SAMPLE_SETTING_READERS`).
  if (!saem && !learns) arguments$adapt_metric <- settings$adapt_metric
  for (name in c("min_ess", "mean_ess", "max_draws", "rhat_target",
    if (!saem && !mapped) "settle_tol")) {
    if (!is.null(settings[[name]])) arguments[[name]] <- settings[[name]]
  }
  # A worker process's chains stop when the parent says, not by their own
  # targets: `.ctBackendChainCoordinate()` (R/ctBackendSampleProcesses.R).
  if (!is.null(coordinate)) arguments$coordinate <- coordinate
  # A live callback into R while the chains run, mirroring
  # `optimcontrol$callback` on `.ctJuliaOptimise()`: a front end that wants to
  # draw sampling progress rather than read it afterwards. It is handed what
  # the printed line shows, the chain the run waits on, one call at a time
  # however many chains run (`_ChainsReport`, progress.jl).
  callback_failure <- NULL
  if (!is.null(callback)) {
    if (!is.function(callback)) {
      stop("control$callback must be a function of (phase, iteration, ",
        "total, logp, divergent).", call. = FALSE)
    }
    # Wrapped exactly as the optimiser's callback is: an error thrown out of
    # an R callback does not reach the engine, it desynchronises the
    # JuliaConnectoR bridge, and a reporting convenience must never be able to
    # take the sample down with it. The message is stored rather than warned
    # immediately, for the same reason as there: `options(warn = 2)` would
    # turn this warning into exactly the error it exists to prevent.
    alive <- TRUE
    arguments$progress_callback <- function(phase, iteration, total, logp,
      divergent) {
      if (alive) {
        tryCatch(callback(phase, iteration, total, logp, divergent),
          error = function(e) {
            alive <<- FALSE
            callback_failure <<- conditionMessage(e)
          })
      }
      NULL
    }
  }
  # `npar` and `save_effects` describe an effect block the marginal entry
  # does not have, which is the whole structural difference between the calls.
  if (!isTRUE(target$marginal) || mapped) {
    arguments$npar <- as.integer(target$npar)
    arguments$save_effects <- isTRUE(saveEffects) && !isTRUE(target$marginal)
    if (saem && identical(target$placement, "saem")) arguments$saem <- TRUE
    if (!is.null(report)) arguments$report <- report
    if (mapped) {
      # Learning takes its warm-up from its windows; with nothing learnt the
      # warm-up asked for is the chains' own (`fixed` in `ctsem_sample_map`).
      if (learns) arguments$nwarmup <- NULL else arguments$fixed <- TRUE
      # The map's window lines name theta's coordinates, and where its last
      # learning window says it fits poorly the sampler says so before the
      # kept draws start (`.ctMapFitNotice()`).
      parnames <- .ctBackendRawParameterNames(fit, as.integer(target$npar))
      arguments$parameter_names <- parnames
      arguments$notice <- .ctMapFitNotice(parnames)
    }
    if (mapped && isTRUE(settings$placed)) arguments$placed <- TRUE
    if (learns && !settings$unit_scale) arguments$unit_scale <- FALSE
    if (learns && !settings$unit_functions) arguments$unit_functions <- FALSE
    if (learns && !settings$keep_learning) arguments$keep_learning <- FALSE
    if (mapped && !settings$cell_coupling) arguments$cell_coupling <- FALSE
  } else if (!identical(target$gradient, "adjoint")) {
    # `ctsem_sample_marginal`'s own default is `:adjoint`; only said
    # explicitly when something asked for the other one.
    arguments$gradient_method <- target$gradient
  }
  if (isTRUE(target$marginal) && !mapped) arguments$coreset <- isTRUE(settings$coreset)
  metric <- .ctJuliaOr(target$metric, target$hessian)
  if (!is.null(metric)) arguments$hessian <- .ctJuliaPut(as.matrix(metric))
  # How many of the sampled coordinates are model parameters. Only differs
  # from all of them on the state-explicit route, where the vector is
  # `[theta; innovations]` -- and there the engine needs to know, or it builds
  # one dense block over every innovation in the data by inverting an arrow
  # Hessian that is indefinite at the point it is handed. See the note at the
  # metric in `ctsem_sample_marginal`.
  if (isTRUE(target$marginal) && isTRUE(target$state_explicit)) {
    arguments$nparameters <- as.integer(target$npar)
  }
  # NUTS through the map, SAEM's kernel, or NUTS with a fixed metric on the
  # state-explicit target, the one target the map does not cover.
  entry <- if (mapped) module$ctsem_sample_map else
    if (saem) module$ctsem_saem_sample else module$ctsem_sample_marginal
  # Tempered SMC takes the start, the metric, the particle count and the final
  # phase's targets; none of NUTS's warmup settings, and no R-hat target -- its
  # final phase is many short chains, whose split R-hat reads their
  # autocorrelation, not any disagreement (sample_smc.jl). The particles are
  # independent by construction; the effective size decides.
  if (smc) {
    callback_fn <- arguments$progress_callback
    # On the joint target the particles start from the map built at the
    # estimate, and the effects are reported in the layer's layout as NUTS
    # reports them (sample_smc_joint.jl).
    joint <- !isTRUE(target$marginal)
    arguments <- list(objective, .ctJuliaNumericVector(
      if (joint) target$estimate else target$smcstart),
      nparticles = as.integer(settings$particles), maxdepth = settings$maxdepth,
      target_accept = settings$target_accept, maxdelta = settings$maxdelta,
      seed = as.integer(seed)[1L], ndraws = as.integer(draws),
      widen = as.numeric(target$widen), coreset = isTRUE(settings$coreset),
      verbose = isTRUE(progress),
      progress_overwrite = .ctProgressOverwrite(verbose),
      progress_sink = if (isTRUE(progress)) .ctProgressSink(
        .ctProgressOverwrite(verbose)) else NULL)
    for (name in c("min_ess", "mean_ess", "max_draws", if (joint) "rhat_target")) {
      if (!is.null(settings[[name]])) arguments[[name]] <- settings[[name]]
    }
    if (!identical(target$gradient, "adjoint")) arguments$gradient_method <- target$gradient
    if (!is.null(metric)) arguments$hessian <- .ctJuliaPut(as.matrix(metric))
    if (!is.null(callback_fn)) arguments$progress_callback <- callback_fn
    if (joint) {
      arguments$joint <- TRUE
      arguments$nchains <- as.integer(chains)
      if (is.null(arguments$rhat_target)) arguments$rhat_target <- 1.01
      if (!settings$unit_scale) arguments$unit_scale <- FALSE
      if (!settings$unit_functions) arguments$unit_functions <- FALSE
      if (!settings$keep_learning) arguments$keep_learning <- FALSE
      if (!settings$cell_coupling) arguments$cell_coupling <- FALSE
      arguments$npar <- as.integer(target$npar)
      arguments$save_effects <- isTRUE(saveEffects)
      if (!is.null(report)) arguments$report <- report
    }
    entry <- module$ctsem_sample_smc
  }

  # The maximum check (R/ctBackendMaximumCheck.R): the map's first learning
  # window alone, read for where its chains are centred, and the same call
  # then goes on from that window. The bar is for the parameters, without any
  # sampled missing TI predictor values among `npar`.
  maximumcheck <- NULL
  unmade <- .ctMaximumCheckUnmade(control$maximumcheck,
    .ctSampleKernel(settings$sampler, target$state_explicit, target$marginal,
      settings$map), hessian = !is.null(metric), processes = !is.null(coordinate),
    atestimate = identical(as.numeric(start), as.numeric(target$estimate)))
  if (is.null(unmade)) {
    parameters <- target$npar - NROW(fit$model_spec$ti_missing)
    first <- .ctBackendWithMaxChunks(cores, do.call(entry, c(arguments,
      list(first_only = TRUE, centre_bar = .ctMaximumBar(parameters)))))
    maximumcheck <- .ctBackendMaximumCheck(fit,
      .ctJuliaGet(module$ctsem_map_centre(first)), cores = cores,
      verbose = verbose, progress = progress,
      stop = isTRUE(control$maximumstop))
    arguments$resume <- first
  }
  result <- .ctBackendWithMaxChunks(cores,
    .ctJuliaGet(do.call(entry, arguments)))
  # `[[`: an engine result's names would answer `$` by prefix.
  if (!is.null(maximumcheck)) result[["maximumcheck"]] <- maximumcheck
  result[["nomaximumcheck"]] <- unmade
  if (!is.null(callback_failure)) {
    warning("The progress callback failed and was disabled after the first ",
      "error; sampling itself is unaffected. The error was: ",
      callback_failure, call. = FALSE)
  }
  result
}

# Sample, in this session or in one process per chain, and assemble the fit.
#
# The process branch returns a finished fit because the pooling has to happen
# before the assembly can: R-hat and effective sample size are properties of the
# whole run and cannot be averaged from per-chain values. A `NULL` back means
# the workers could not be used and sampling continues here rather than failing
# -- a slower answer beats none.
#
# `processes` is off by default: the chains run at once in this session,
# NUTS through the map's in one pool region on either target
# (`_run_chains_on`), and SMC's, and fixed-metric NUTS's on the state-explicit
# target, each on an objective of its own (`_marginal_chains_points`). Measured
# on 2026-10-25 (scripts/gsm-uncertainty-2026-10/chains_layout.R; dev1 at 8
# cores, dev3 at 4), the session was faster on every kind of run: marginal NUTS
# on a coreset 2.5 s against 5.3, on a one-subject time series 0.010 s an
# effective draw against 0.019, the joint SAEM kernel 100 s against 126-131.
# Processes were the default while the marginal sampler's chains could only
# run one after another in the session, which left a small filter objective on
# one core; a worker still costs a Julia start, which a short run does not
# recover. `processes = TRUE` keeps them.
#' @keywords internal
.ctBackendSampleRun <- function(fit, target, chains, warmup, draws, cores,
  saveEffects, seed, control, verbose, progress = .ctVerboseOn(verbose),
  processes = FALSE, handles = NULL) {

  # What `warmup = 0` costs, said where it is asked for.
  #
  # Warmup is not only a burn-in here: it is the whole of the adaptation. With
  # none, dual averaging never updates, so each chain samples for its whole run
  # at the step size `_init_stepsize` guessed -- doubling or halving from 1
  # until a *single* leapfrog step, under a *single* momentum draw, crosses an
  # acceptance of one half. One step rather than a trajectory, aimed at 0.5
  # rather than at `target_accept`, and evaluated only where the chain starts,
  # so it is a different guess in every chain. Chains then differ in speed and
  # in divergences, which is easy to read as one chain being broken when it is
  # the setting.
  #
  # The metric is not what is lost. It is the Laplace one to begin with, and
  # warmup only re-estimates it at `warmup >= 150` -- 75 of initial buffer, a
  # 25-iteration window, 50 of terminal buffer -- so every shorter warmup
  # already keeps the curvature the fit measured.
  #
  # `target_accept` is what dual averaging aims at, so with no warmup it is not
  # used at all. Said only when the caller set it, because that is the case
  # where something was asked for and is not happening.
  if (warmup < 1L) {
    message("warmup = 0, so nothing adapts: each chain keeps the step size ",
      "found by a single trial leapfrog step, so chains will differ in speed ",
      "and in divergences. The metric keeps its starting value either way.",
      if (!is.null(control$target_accept) || !is.null(control$adapt_delta))
        " target_accept only reaches the dual averaging that warmup runs, so it is unused here." else "")
  }

  # What this run will do, in one line, before it does it.
  #
  # The effective-size target belongs in it: it decides when the run stops, so
  # a reader who does not know it is there cannot tell a sample that finished
  # early from one that was cut short. Reported wherever progress is --
  # someone watching a console is exactly the someone who needs it.
  smc <- identical(.ctBackendSampleControl(control)$sampler, "smc")
  if (isTRUE(progress) || .ctProgressConsole()) {
    settings <- .ctBackendSampleControl(control)
    target_ess <- max(.ctJuliaOr(settings$min_ess, 0),
      .ctJuliaOr(settings$mean_ess, 0))
    # Which posterior this run draws from, said once here rather than left to
    # be inferred from `$sample$target` after the fact.
    mapped <- .ctSampleMapped(settings$sampler, target$state_explicit)
    learns <- mapped && settings$map
    targetlabel <- if (isTRUE(target$state_explicit))
        "the joint posterior over parameters and the latent states"
      else if (isTRUE(target$marginal))
        "the marginal posterior over population parameters"
      else "the joint posterior over population parameters and random effects"
    smcjoint <- .ctSampleSmcJoint(settings$sampler, target)
    budget <- if (smc && !smcjoint) .ctBackendSmcBudget(draws, settings$particles,
      settings) else .ctBackendSampleBudget(draws, chains, settings)
    if (smcjoint) message("Sampling ", targetlabel, " by tempered SMC: ",
      settings$particles, " particles carried from the normal to the posterior, ",
      "then ", chains, " chain", if (chains == 1L) "" else "s",
      " of NUTS through the map from them, ",
      if (target_ess > 0) paste0("up to ", .ctJuliaOr(budget$max_draws, draws))
        else draws,
      " draws each",
      if (target_ess > 0) paste0(", stopping once min ESS ",
        .ctJuliaOr(settings$min_ess, target_ess), " and R-hat ",
        .ctJuliaOr(settings$rhat_target, 1.01), " are reached") else "", ".") else
    if (smc) message("Sampling ", targetlabel, " by tempered SMC: ",
      settings$particles, " particles carried from the normal to the posterior, ",
      "then ", budget$first, " draws from ",
      if (target_ess > 0) paste0("as many of them as min ESS ",
        .ctJuliaOr(settings$min_ess, target_ess), " needs, extended until it is reached")
      else "each",
      ".") else
    message("Sampling ", targetlabel,
      if (identical(settings$sampler, "saem")) " with the SAEM kernel" else
      if (learns) " by NUTS through a learnt map" else
      if (mapped) " by NUTS with the fit's metric, no map learnt" else " by NUTS",
      ": ", chains, " chain",
      if (chains == 1L) "" else "s",
      # The map is learnt over windows of its own before any draw is kept,
      # and takes no warmup (`.ctBackendUncertaintySample()`).
      if (learns) ", learning the map first, then "
      else paste0(", ", warmup, " warmup + "),
      if (target_ess > 0) paste0("up to ", .ctJuliaOr(budget$max_draws, draws))
        else draws,
      " draws each",
      if (target_ess > 0) paste0(", stopping once min ESS ",
        .ctJuliaOr(settings$min_ess, target_ess), " and R-hat ",
        .ctJuliaOr(settings$rhat_target, 1.01), " are reached") else "", ".")
  }

  # Tempered SMC runs its particles in this session: they share one cloud at
  # every stage, which chains in worker processes do not.
  if (isTRUE(processes) && !smc && .ctBackendSampleWorkers(chains, cores) > 1L &&
      .ctBackendCanWarm()) {
    out <- .ctBackendSampleProcesses(fit, target, chains = chains,
      warmup = warmup, draws = draws, cores = cores, handles = handles,
      control = control, saveEffects = saveEffects, seed = seed,
      verbose = verbose, progress = progress)
    if (!is.null(out)) {
      out$sample$nomaximumcheck <- .ctMaximumCheckUnmade(control$maximumcheck,
        .ctSampleKernel(.ctBackendSamplerName(control$sampler),
          target$state_explicit, target$marginal, control$map), processes = TRUE)
      return(out)
    }
    message("Sampling in this session instead.")
  }

  result <- .ctBackendSampleEngine(fit, target, chains = chains,
    warmup = warmup, draws = draws, cores = cores, saveEffects = saveEffects,
    seed = seed, control = control, verbose = verbose, progress = progress)
  # `result$ndraws` rather than the count asked for: with an effective sample
  # size target the sampler decides when to stop, and reporting the request
  # would describe a run that did not happen.
  out <- .ctBackendSampleAssemble(fit, result, target$npar,
    isTRUE(saveEffects) && !isTRUE(target$marginal),
    if (smc) as.integer(result$nchains) else as.integer(chains),
    if (smc) 0L else .ctBackendRanWarmup(result, warmup),
    as.integer(result$ndraws), target$hessian,
    target$estimate[seq_len(target$npar)], marginal = isTRUE(target$marginal),
    ess_target = .ctBackendSampleTargetESS(control),
    rhat_target = .ctBackendSampleTargetRhat(control, target))
  # The maximum check's record, or why the run made none.
  out$sample$maximumcheck <- result[["maximumcheck"]]
  out$sample$nomaximumcheck <- result[["nomaximumcheck"]]
  out
}

# How many of up to `n` thinned posterior draws have a subject whose
# predictions grow more than 100-fold between observations, and which subjects
# (their ids), with a warning when any do. The fit's objective is evaluated at
# each draw's parameters, so on a Laplace fit each subject sits at its effects'
# mode given the draw rather than at its sampled effects.
#' @keywords internal
.ctBackendExplosiveDraws <- function(fit, posterior, cores, n = 20L) {
  rows <- unique(round(seq(1, nrow(posterior), length.out = min(n, nrow(posterior)))))
  module <- .ctJuliaModule(fit$model_spec$project)
  res <- try(.ctJuliaGet(.ctBackendWithMaxChunks(cores,
    module$ctsem_explosive_draws(.ctJuliaObjective(fit),
      .ctJuliaPut(t(posterior[rows, , drop = FALSE]))))), silent = TRUE)
  if (inherits(res, "try-error")) return(list(draws = NULL, subjects = NULL))
  draws <- c(explosive = as.integer(res$explosive), checked = as.integer(res$checked))
  ids <- .ctJuliaExplosiveIds(list(explosive_subjects = res$subjects),
    fit$model_spec, .ctFitModelObject(fit))
  if (draws[["explosive"]] > 0L) {
    warning(sprintf(paste0("In %d of %d posterior draws checked, predictions ",
      "grow more than 100-fold between observations for some subjects ",
      "(%s%s): explosive dynamics over the gaps. See ",
      "fit$sample$explosive_subjects."), draws[["explosive"]],
      draws[["checked"]], paste(utils::head(ids, 5), collapse = ", "),
      if (length(ids) > 5) ", ..." else ""), call. = FALSE)
  }
  list(draws = draws, subjects = ids)
}

# Turn an engine sample result into a fit object.
#
# Shared by `ctFitUncertainty(fit, 'sample')` and by `ctFit(optimize = FALSE)`,
# which differ only in which engine entry point produced the draws: the joint
# sampler returns
# population parameters and effects, the marginal ones return population
# parameters with the effects already integrated out. Everything after that --
# where the draws go, what becomes the point estimate, which diagnostics warn --
# is the same, and was worth having in one place rather than two that drift.
#' @keywords internal
.ctBackendSampleAssemble <- function(fit, result, npar, saveEffects, chains,
  warmup, draws, hessian, startvalues, marginal = FALSE, ess_target = NA_real_,
  rhat_target = 1.01) {

  # The row count is `ndim` when the effects were saved and `npar` when they
  # were not, so it is read off the result rather than assumed -- reshaping an
  # effects-carrying matrix to `npar` rows would silently interleave parameters
  # and effects into plausible-looking nonsense.
  kept <- if (isTRUE(saveEffects)) as.integer(result$ndim) else as.integer(result$npar)
  raw <- matrix(as.numeric(result$draws), nrow = kept)
  # One count per chain when chains in worker processes ran to different
  # lengths (`.ctBackendChainCoordinator()`); `draws` is then their mean, and
  # `$sample$chain_draws` keeps them.
  lengths <- as.integer(draws)
  draws <- if (length(lengths) > 1L) as.integer(round(mean(lengths))) else lengths
  posterior <- t(raw[seq_len(npar), , drop = FALSE])
  # Named here rather than through `.ctFitNameRawUncertainty()`, because the
  # covariance and the standard errors below are computed *from* this matrix and
  # inherit its names. Same contract, one step earlier.
  colnames(posterior) <- .ctBackendRawParameterNames(fit, npar)

  out <- fit
  out$estimate$rawposterior <- posterior
  # The median of each raw coordinate, not the mode, is now the fit's point:
  # pushed through the transforms it is each parameter's posterior median,
  # the value summary() reports, so ctKalman(), ctPredict() and the other
  # functions evaluated at one point describe the fit summarised. 3.11.1's
  # sampled fits took the same point (stan's `rawest`); the raw mean is no
  # reported value of any parameter with a nonlinear transform.
  # Where the chains were placed: SAEM's estimate under `placement = 'saem'`,
  # the fit's otherwise. `startvalues` stays the fit's estimate, which is where
  # any Hessian on the fit was taken.
  placed <- if (!is.null(result$placement$theta))
    as.numeric(result$placement$theta)[seq_len(npar)] else as.numeric(startvalues)
  out$estimate$placed_raw <- placed
  out$estimate$raw <- as.numeric(apply(posterior, 2L, stats::median))
  out$estimate$cov <- stats::cov(posterior)
  out$estimate$se <- sqrt(diag(out$estimate$cov))
  # `evaluated_at` is the Laplace estimate, not `$estimate$raw`: the exact
  # Hessian was taken at the point the sampler was placed from, and `$raw` is
  # now the posterior median. Saying so is what stops it being reused as
  # curvature at the median -- see `.ctBackendHessian()` -- and what lets a
  # reader of the conditional SEs know which point they belong to.
  out$uncertainty <- list(method = "sampling", hessian = hessian,
    evaluated_at = as.numeric(startvalues),
    settings = list(chains = chains, warmup = warmup, draws = draws,
      processes = FALSE))
  # The same for the random-effect check the placement fit made "at the
  # estimate": that estimate was the optimum, and the fit's estimate is now
  # the posterior median. Its `values` say exactly where; this says it in words.
  if (!is.null(out$identifiability[["effects"]])) {
    out$identifiability$effects$point <- "at the optimum that placed the sampler"
  }

  out$sample <- list(
    chains = chains, warmup = warmup, draws = draws,
    chain_draws = if (length(unique(lengths)) > 1L) lengths else NULL,
    rhat = stats::setNames(as.numeric(result$rhat)[seq_len(npar)], colnames(posterior)),
    ess = stats::setNames(as.numeric(result$ess)[seq_len(npar)], colnames(posterior)),
    # The tails' effective size (`ctsem_sample_diagnostics`): what the 5% and
    # 95% points rest on, and the one a chain that has missed a tail lowers.
    # The verdict, the warning and the run's stopping rule take the worse of
    # the two.
    ess_tail = if (is.null(result$ess_tail)) NULL else
      stats::setNames(as.numeric(result$ess_tail)[seq_len(npar)], colnames(posterior)),
    divergent = as.integer(result$ndivergent),
    # Of those, the ones on a stretch of trajectory that had crossed the
    # random-effect correlation bound (the engine's `_divergence_at_bound`):
    # the parameter space's own edge, past which there is no mass. Only NUTS
    # through the map places them; any other kernel counts none here.
    divergent_bound = as.integer(.ctJuliaOr(result$ndivergent_bound, 0L))[1L],
    warmup_divergent = as.integer(result$warmup_divergent),
    # Subject filter passes over the run, warmup included, whose predictions
    # grew more than 100-fold between observations, and the gradients taken by
    # forward mode for them (`optimcontrol$explosive_forward`).
    explosive_passes = as.integer(.ctJuliaOr(result$explosive_passes, 0L))[1L],
    forward_gradients = as.integer(.ctJuliaOr(result$forward_gradients, 0L))[1L],
    saturated = as.integer(result$nsaturated),
    max_depth = as.integer(result$max_depth),
    stepsize = as.numeric(result$stepsize),
    # Under WALNUTS in the kept draws (sample_nuts.jl, `_walnuts_leaf!`), each
    # draw's most halvings of a macro step and the macro steps that halved.
    # Empty where the sampler does not record them.
    walnuts_halvings = as.integer(.ctJuliaOr(result[["walnuts_halvings"]], integer())),
    walnuts_halved = as.integer(.ctJuliaOr(result[["walnuts_halved"]], integer())),
    # The acceptance target each chain's step size was tuned for, after the
    # raises the engine makes on divergences (sample_run.jl, sample_smc.jl);
    # the divergence warning and summary() report it.
    target_accept = as.numeric(.ctJuliaOr(result$target_accept, NA_real_)),
    ebfmi = as.numeric(result$ebfmi),
    accept = as.numeric(result$accept),
    depth = as.integer(result$depth),
    energy = as.numeric(result$energy),
    effect_mean = as.numeric(result$effect_mean),
    effect_sd = as.numeric(result$effect_sd),
    effect_cov = as.numeric(result$effect_cov),
    effect_cov_rows = as.integer(result$effect_cov_rows),
    effect_cov_cols = as.integer(result$effect_cov_cols),
    marginal = identical(as.integer(result$ndim), as.integer(result$npar)),
    # Which posterior was sampled, 'joint' (`intoverpop = 'none'`) or
    # 'marginal' (`'augmented'`, or a model without random effects) -- distinct from
    # `marginal` above, which asks a narrower question (whether the sampled
    # space was exactly `npar`-dimensional) that reads FALSE for both the
    # `'none'` route and the state-explicit one alike.
    target = if (isTRUE(marginal)) "marginal" else "joint",
    # Which kernel drew it (`control$sampler`). Under 'saem' the step size,
    # tree depth, divergences and energy describe the parameters' NUTS
    # transitions given the effects, E-BFMI is not computed (an energy taken
    # at different effects every iteration does not measure it), and the two
    # acceptance rates are the level scale moves' (centred and non-centred).
    sampler = if (is.null(result$sampler)) "nuts" else as.character(result$sampler),
    # Tempered SMC's record: stages run, `beta` at each, and the tempering's
    # seconds before the final phase.
    nstages = if (is.null(result$nstages)) NULL else as.integer(result$nstages),
    stage_beta = if (is.null(result$stage_beta)) NULL else as.numeric(result$stage_beta),
    smc_seconds = if (is.null(result$smc_secs)) NULL else as.numeric(result$smc_secs),
    stage_pilot_seconds = if (is.null(result$stage_pilot_secs)) NULL else
      as.numeric(result$stage_pilot_secs),
    # The particles carried, and the draws an effective draw took in the last
    # stage's moves, which set how many of them the final phase ran as chains.
    nparticles = if (is.null(result$nparticles)) NULL else as.integer(result$nparticles),
    final_tau = if (is.null(result$final_tau)) NULL else as.numeric(result$final_tau),
    # The coreset tempered SMC's particles moved on: how many of the units
    # each stage's coreset held (0 where a
    # stage ran on the full objective), the units, the correction's effective
    # size a stage as a fraction, the final chains' coreset and the fraction
    # of the draws' effective size their correction to the full density kept;
    # and how the particles ran ('serial', 'pool' or 'copies').
    coreset = isTRUE(result$coreset),
    nunits = if (is.null(result$nunits)) NULL else as.integer(result$nunits),
    stage_coreset_size = if (is.null(result$stage_coreset_size)) NULL else
      as.integer(result$stage_coreset_size),
    # Each stage's coreset's held-out error over the cloud (NaN where the
    # stage moved in full), which its price read.
    stage_coreset_error = if (is.null(result$stage_coreset_error)) NULL else
      as.numeric(result$stage_coreset_error),
    stage_correction_ess = if (is.null(result$stage_correction_ess)) NULL else
      as.numeric(result$stage_correction_ess),
    final_coreset_size = if (is.null(result$final_coreset_size)) NULL else
      as.integer(result$final_coreset_size),
    # Its held-out error over the posterior's cloud, and the share of the
    # draws' effective size its price expected the correction to keep.
    final_coreset_error = if (is.null(result$final_coreset_error)) NULL else
      as.numeric(result$final_coreset_error),
    final_kept_expected = if (is.null(result$final_kept_expected)) NULL else
      as.numeric(result$final_kept_expected),
    final_correction_ess = if (is.null(result$final_correction_ess)) NULL else
      as.numeric(result$final_correction_ess),
    particles_parallel = if (is.null(result$parallel)) NULL else as.character(result$parallel),
    # On the joint target, tempered SMC's passes over the subjects: every
    # evaluation of the joint density, the map's build, the stages' refits and
    # the integrated effects' report, and the effect coordinates it moved
    # (sample_smc_joint.jl).
    smc_joint = if (is.null(result[["joint"]])) NULL else result[["joint"]],
    # NUTS's chains on a coreset, per chain: its units (0 where the chain
    # sampled in full), the moved endpoints the full density tested and the
    # ones it accepted, and whether the chain gave its coreset up.
    chain_coreset_size = if (is.null(result$coreset_size)) NULL else
      as.integer(result$coreset_size),
    chain_coreset_proposed = if (is.null(result$coreset_proposed)) NULL else
      as.integer(result$coreset_proposed),
    chain_coreset_accepted = if (is.null(result$coreset_accepted)) NULL else
      as.integer(result$coreset_accepted),
    chain_coreset_abandoned = if (is.null(result$coreset_abandoned)) NULL else
      as.logical(result$coreset_abandoned),
    # And the held-out error over its training states of the coreset it last
    # fitted, which its price read beside the acceptance it then had.
    chain_coreset_error = if (is.null(result$coreset_error)) NULL else
      as.numeric(result$coreset_error),
    scale_accept = as.numeric(result$scale_accept),
    ncp_accept = as.numeric(result$ncp_accept),
    processes = FALSE,
    placement = if (is.null(result$placement)) list(method = "fit") else
      list(method = "saem", saem_iterations = as.integer(result$placement$saem_iterations),
        saem_settled = isTRUE(result$placement$saem_settled),
        saem_seconds = as.numeric(result$placement$saem_secs)),
    map = if (is.null(result$map)) NULL else
      .ctBackendMapRecord(result$map, colnames(posterior), npar),
    start = placed)
  if (length(out$sample$effect_mean)) {
    out$sample$effectIndex <- .ctBackendEffectIndex(fit)
    labels <- out$sample$effectIndex$label
    if (length(labels) == length(out$sample$effect_mean)) {
      names(out$sample$effect_mean) <- labels
      names(out$sample$effect_sd) <- labels
    }
  }
  if (isTRUE(saveEffects) && kept > npar) {
    out$sample$effects <- t(raw[-seq_len(npar), , drop = FALSE])
    if (!is.null(out$sample$effectIndex) &&
        ncol(out$sample$effects) == nrow(out$sample$effectIndex)) {
      colnames(out$sample$effects) <- out$sample$effectIndex$label
    }
  }
  # What an effective draw cost, against a normal target of the sample's size.
  if (!is.null(out$sample$map)) {
    out$sample$map <- .ctMapFitCost(out$sample$map, out$sample$ess, npar)
  }
  class(out$sample) <- "ctSampleDiagnostics"

  # Constrained draws describe the *new* draws, so the cached ones are stale.
  # Neither report is worth the draws: where one fails the fit keeps them.
  out$transformedpars <- .ctBackendStoredReport(.ctBackendConstrainCache(out,
    fresh = TRUE), "Computing the transformed parameters")
  out$priorerrors <- .ctBackendStoredReport(.ctBackendPriorErrors(out),
    "Computing the prediction errors")
  # Each group's posterior of its effects: from the draws when the effects were
  # sampled, and otherwise -- a marginal sample -- from the Laplace or
  # augmented posterior at the fit's point, as an optimised fit stores it.
  out$randomeffects <- tryCatch(.ctRandomEffectsFromSample(out),
    error = function(e) NULL)

  # Which sampled coordinates reached the flat region of their transform.
  # Computed here because the warner sees only the diagnostics, and the draws
  # and the parameter names both live at this level.
  out$sample$unidentified <- .ctBackendFlatParameters(out, npar)
  # Where transitions stopped at the random-effect correlation bound, the rank
  # the population covariance points to across the draws, so the message that
  # says so can suggest the `poprank` an estimate on the bound gets
  # (`.ctCorBoundDrawRank()`, `.ctSampleBoundRankNote()`).
  if (.ctSampleDivergentBound(out$sample) > 0L) {
    out$sample$corbound_rank <- tryCatch(.ctCorBoundDrawRank(out),
      error = function(e) NULL)
  }
  # The effective size the run aimed for, so the verdict, the warning and the
  # summary judge it against that rather than against a number of their own.
  out$sample$ess_target <- as.numeric(ess_target)[1L]
  out$sample$rhat_target <- as.numeric(rhat_target)[1L]
  # The verdict, kept on the fit rather than only shouted once. A warning is
  # seen by whoever is at the console at the time and by nobody afterwards --
  # and `suppressWarnings()` around a fitting call, which any batch script has,
  # removes it entirely. A failed sample has to be readable from the object.
  verdict <- .ctSampleDiagnosis(out$sample)
  out$sample$converged <- verdict$converged
  out$sample$diagnosis <- verdict$problems
  .ctSampleWarn(out$sample, randomeffects = tryCatch(.ctFitHasRandomEffects(fit),
    error = function(e) TRUE))
  out
}

# Draws per chain, one entry per chain. Chains in worker processes are
# extended in proportion to their speed (`.ctBackendChainCoordinator()`), so
# they need not share a length; `$sample$chain_draws` is set only when they
# do not.
#' @keywords internal
.ctSampleChainDraws <- function(sample) {
  if (!is.null(sample$chain_draws)) return(as.integer(sample$chain_draws))
  rep(as.integer(sample$draws)[1L], as.integer(sample$chains)[1L])
}

# "4 chains x 500 draws", or "4 chains, 2120 draws (461-612 per chain)".
#' @keywords internal
.ctSampleDrawsLabel <- function(sample) {
  lengths <- .ctSampleChainDraws(sample)
  chains <- length(lengths)
  word <- if (chains == 1L) " chain" else " chains"
  if (length(unique(lengths)) <= 1L) {
    return(paste0(chains, word, " x ", lengths[1L], " draws"))
  }
  paste0(chains, word, ", ", sum(lengths), " draws (", min(lengths), "-",
    max(lengths), " per chain)")
}

# What went wrong with this sample, as short phrases, and whether the chains
# agreed at all.
#
# `converged` is whether the chains describe one distribution: a bad R-hat
# says they do not. Divergent transitions are reported beside it, as the share
# of transitions and the acceptance target the run ended at, and do not set it
# (Charles, 2026-11-27): one divergent transition in 5,764, with every R-hat at
# 1.005 or under, read as "not converged" on the ctsem book's N = 1 model. A
# small effective sample size or a saturated tree depth means the chains did
# describe one distribution, and did so inefficiently. A sampler with no R-hat
# (tempered SMC) has converged where its tempering reached the posterior.
#
# A divergence on a trajectory that crossed the random-effect correlation bound
# is not of that kind. The bound is a cubic wall in the objective, part of the
# parameter space, and past it there is no mass; a trajectory that crosses it
# meets a wall that steepens without limit, so its energy error grows past any
# threshold. On the race's joint samples nine divergent steps in ten were
# themselves past the bound, from trajectories that started near a correlation
# the posterior reaches or anywhere at all, and the draws' share near the
# bound matched the long references'
# (review/SAMPLING-verdict-divergences-2026-10-30.md). So it is reported, as the
# posterior reaching the bound, and does not set `converged`.
#' @keywords internal
.ctSampleDiagnosis <- function(diagnostics) {
  total <- sum(.ctSampleChainDraws(diagnostics))
  problems <- character(0)
  divergent <- .ctSampleDivergent(diagnostics)
  if (divergent > 0L) {
    problems <- c(problems,
      paste0(divergent, " of ", total, " transitions diverged"))
  }
  bound <- .ctSampleDivergentBound(diagnostics)
  if (bound > 0L) {
    problems <- c(problems, paste0(bound, " of ", total, " transitions stopped ",
      "at the random-effect correlation bound"))
  }
  flat <- if (is.null(diagnostics$unidentified)) character(0) else
    diagnostics$unidentified
  if (length(flat)) {
    problems <- c(problems, paste0(length(flat),
      " parameter(s) reached a flat region of their transform: ",
      paste(utils::head(flat, 5), collapse = ", ")))
  }
  worst <- suppressWarnings(max(diagnostics$rhat, na.rm = TRUE))
  rhatmax <- .ctSampleRhatCeiling(diagnostics)
  if (is.finite(worst) && worst > rhatmax) {
    problems <- c(problems, paste0("largest R-hat ", signif(worst, 4),
      if (rhatmax != 1.01) paste0(" (target ", rhatmax, ")") else ""))
  }
  fewest <- .ctSampleFewest(diagnostics)
  if (is.finite(fewest) && fewest < .ctSampleEssFloor(diagnostics)) {
    problems <- c(problems,
      paste0("smallest effective sample size ", round(fewest),
        if (is.finite(.ctJuliaOr(diagnostics$ess_target, NA_real_)))
          paste0(" (target ", diagnostics$ess_target, ")") else ""))
  }
  saturated <- suppressWarnings(as.integer(diagnostics$saturated)[1L])
  if (!is.na(saturated) && saturated > 0L) {
    problems <- c(problems, paste0(saturated, " of ", total,
      " transitions hit the maximum tree depth"))
  }
  # NA, not TRUE, when nothing could be computed: every R-hat is NaN only when
  # every chain sat still, and calling that convergence is the failure mode this
  # whole field exists to avoid. A sampler that reports no R-hat by design
  # (tempered SMC, whose ceiling is Inf) is judged by its divergences alone.
  converged <- if (!is.finite(rhatmax)) {
    beta <- suppressWarnings(as.numeric(diagnostics$stage_beta))
    !length(beta) || isTRUE(utils::tail(beta, 1L) >= 1)
  } else if (!is.finite(worst)) {
    problems <- c(problems, "R-hat could not be computed for any parameter")
    NA
  } else !(worst > rhatmax)
  list(converged = converged, problems = problems)
}

# The divergent transitions away from the correlation bound, and those at it
# (`$divergent_bound`; zero for a fit sampled before it was recorded, or by a
# sampler that does not place its divergences). One reading for the verdict,
# the warning, the print method and the summary's note.
#' @keywords internal
.ctSampleDivergent <- function(diagnostics) {
  all <- suppressWarnings(as.integer(diagnostics$divergent)[1L])
  if (!length(all) || is.na(all)) return(0L)
  max(all - .ctSampleDivergentBound(diagnostics), 0L)
}

# "22 of 2100 transitions (1%) diverged": the count with its share of the
# run's transitions, for the warning and the summary's note.
#' @keywords internal
.ctSampleDivergentShare <- function(diagnostics) {
  divergent <- .ctSampleDivergent(diagnostics)
  total <- sum(.ctSampleChainDraws(diagnostics))
  share <- if (is.finite(total) && total > 0)
    format(signif(100 * divergent / total, 2), scientific = FALSE) else NA
  paste0(divergent, " of ", total, " transition", if (total == 1L) "" else "s",
    if (!is.na(share)) paste0(" (", share, "%)") else "", " diverged")
}

# The acceptance target the chains' steps were tuned for, as ", at
# target_accept 0.95" ("0.85-0.95" where chains differ); empty for a fit
# sampled before the engine reported it.
#' @keywords internal
.ctSampleTargetText <- function(diagnostics) {
  target <- suppressWarnings(as.numeric(diagnostics$target_accept))
  target <- target[is.finite(target)]
  if (!length(target)) return("")
  range <- unique(signif(range(target), 3))
  paste0(", at target_accept ", paste(range, collapse = "-"))
}

# What to try after divergent transitions. Where the kept draws split their
# steps (WALNUTS), a divergent step is one that diverged at a 32nd of its
# length, so its draw records halvings, and a higher target barely shortens
# it: priors or a change of model. So too past a target of 0.99, where shorter
# steps buy little. Otherwise (plain NUTS, by `ctsem_set_walnuts!(false)`, or
# a sampler whose steps are not split) the next target up is named.
#' @keywords internal
.ctSampleDivergentRemedy <- function(diagnostics) {
  target <- suppressWarnings(max(as.numeric(diagnostics$target_accept), na.rm = TRUE))
  if (!is.finite(target)) target <- 0.8
  if (target >= 0.99 || any(diagnostics$walnuts_halvings > 0L)) {
    return(paste0("The steps are already short, so stronger priors or fixing ",
      "parameters the data barely inform are more likely to help."))
  }
  paste0("A higher target shortens the steps and usually removes them: ",
    "sampleControl = list(target_accept = ", if (target < 0.95) 0.95 else 0.99,
    ") in ctFit, or control in ctFitUncertainty.")
}

#' @keywords internal
.ctSampleDivergentBound <- function(diagnostics) {
  bound <- suppressWarnings(as.integer(diagnostics$divergent_bound)[1L])
  if (!length(bound) || is.na(bound)) 0L else bound
}

# Past |raw| ~ 20 every ctsem transform is flat to machine precision. A sampled
# coordinate that gets there is not mixing badly, it has no posterior to mix
# over: the likelihood cannot separate those values and, without a prior, the
# density is improper in that direction.
#' @keywords internal
.ctBackendFlatParameters <- function(fit, npar) {
  draws <- fit$estimate$rawposterior
  if (is.null(draws) || !length(draws)) return(character(0))
  reach <- suppressWarnings(apply(abs(as.matrix(draws)), 2, max, na.rm = TRUE))
  flat <- which(is.finite(reach) & reach >= 20)
  flat <- flat[flat <= npar]
  if (!length(flat)) return(character(0))
  labels <- .ctBackendRawParameterNames(fit, npar)
  if (length(labels) < npar) labels <- paste0("par", seq_len(npar))
  labels[flat]
}

# The smallest effective sample size of a run, bulk or tail: the one the
# engine's stopping rule compared with the target. A fit sampled before tail
# sizes were recorded has only the bulk ones.
#' @keywords internal
.ctSampleFewest <- function(diagnostics) {
  suppressWarnings(min(c(diagnostics$ess, diagnostics$ess_tail), na.rm = TRUE))
}

# The smallest effective sample size a run should end with: the target it
# aimed for (`$ess_target`, `.ctEssTarget` by default), or 100 for a run with
# none -- `minESS = 0`, or a fit sampled before the target was recorded. One
# rule for the verdict, the warning and the summary's note.
#' @keywords internal
.ctSampleEssFloor <- function(diagnostics) {
  target <- suppressWarnings(as.numeric(diagnostics$ess_target)[1L])
  if (length(target) && is.finite(target) && target > 0) target else 100
}

# The largest R-hat a run should end with: the target it stopped by
# (`$rhat_target`, from `rhatTarget`), or 1.01 for a fit sampled before the
# target was recorded. A run asked for a looser target -- the quick,
# approximate posterior the documentation describes -- is judged by it, as its
# effective size is by `.ctSampleEssFloor()`, rather than warned about for
# meeting it. One rule for the verdict, the warning and the summary's note.
#' @keywords internal
.ctSampleRhatCeiling <- function(diagnostics) {
  target <- suppressWarnings(as.numeric(diagnostics$rhat_target)[1L])
  # `Inf` is a target too: tempered SMC's, whose short chains' R-hat is not
  # read (`.ctBackendSampleTargetRhat()`).
  if (length(target) && !is.na(target) && target > 1) target else 1.01
}

# What the placement fit finds about the model itself, said before the
# sampling it slows. The placement's warnings are kept rather than raised,
# since they judge an optimisation that only placed the chains, so without
# this a sampled fit never mentions them. Along a direction the data do not
# identify, or a population covariance held on its correlation bound, the
# posterior is the prior's, and where such a direction curves -- rotations
# among a reduced-rank level's empty dimensions, correlations pressed on the
# bound -- the sampler crawls. On an ESM model (follhim/dis_ctsem, 2026-11-21)
# a rank-7 population with empty dimensions, and the full-rank one on the
# bound, learnt the map at 0.1 draws a second, where rank 2 with own variances
# sampled to its targets in under three hours. A variance near zero is not
# such a direction: the map non-centres its effects at every draw, and the two
# own variances near zero there mixed best of all the parameters.
.ctSamplePlacementNote <- function(fit) {
  identify <- fit$identifiability
  weak <- if (isTRUE(identify$nweak > 0L)) identify$parameters else character()
  bound <- fit$corbound
  nlevels <- 1L
  if (!is.null(bound)) {
    bound <- bound[bound$matrix %in% "population", , drop = FALSE]
    nlevels <- length(unique(bound$level))
    bound <- bound[bound$at_bound, , drop = FALSE]
  }
  if (!length(weak) && !NROW(bound)) return(invisible(NULL))
  name5 <- function(x) paste0(paste(utils::head(x, 5), collapse = ", "),
    if (length(x) > 5) ", ..." else "")
  parts <- "The optimisation that starts the sampler finds"
  if (length(weak)) {
    parts <- c(parts, paste0(identify$nweak, " direction",
      if (identify$nweak > 1L) "s" else "", " of this model that the data do not ",
      "identify (", name5(weak), "). See fit$identifiability."))
  }
  for (lv in unique(bound$level)) {
    r <- bound[bound$level == lv, , drop = FALSE]
    parts <- c(parts, if (length(weak) || lv != bound$level[1L]) "It also finds",
      paste0("the population covariance",
        if (nlevels > 1L) paste0(" at level ", lv) else "",
        " near singular, about rank ", r$rank[1L], " of ", r$k[1L], "."),
      if (nlevels > 1L) .ctCorBoundAdvice(r$rank[1L], TRUE))
  }
  # Where the reduction has a change for any of them, the call that tries it.
  findings <- tryCatch(.ctReduceFindings(fit, candidates = FALSE),
    error = function(e) list())
  reducible <- (nlevels <= 1L && NROW(bound) > 0L) ||
    any(vapply(findings, function(f) isTRUE(f$reducible), logical(1)))
  message(paste(parts, collapse = " "), " Sampling along such directions is slow.",
    if (reducible) paste0(" ctModelImprove(fit, reduceOnly = TRUE) refits the changes ",
      "that remove them and keeps those the data allow."))
  invisible(NULL)
}

# The three failures worth interrupting for, in the order a user should read
# them. Deliberately not silent: a divergent transition means the sampler could
# not follow the geometry there, and a posterior summarised over draws it could
# not reach is wrong in a way no amount of averaging fixes.
#
# `randomeffects` says whether the model has population standard deviations,
# the usual place a divergence comes from; a model without them is not sent
# looking for one.
.ctSampleWarn <- function(diagnostics, randomeffects = TRUE) {
  total <- sum(.ctSampleChainDraws(diagnostics))
  divergent <- .ctSampleDivergent(diagnostics)
  if (divergent > 0L) {
    warning(.ctSampleDivergentShare(diagnostics), .ctSampleTargetText(diagnostics),
      ". The draws may under-represent the region the sampler could not follow",
      if (isTRUE(randomeffects)) ", most often a population standard deviation near zero",
      ". ", .ctSampleDivergentRemedy(diagnostics), call. = FALSE)
  }
  bound <- .ctSampleDivergentBound(diagnostics)
  if (bound > 0L) {
    message(bound, " of ", total, " transitions stopped at the random-effect ",
      "correlation bound: the posterior reaches it.",
      .ctSampleBoundRankNote(diagnostics))
  }
  # Checked before R-hat, because it changes what a bad R-hat means.
  #
  # Past |raw| ~ 20 every ctsem transform is flat to machine precision, so the
  # likelihood cannot distinguish one value from another and, with no prior to
  # hold it, the posterior is improper in that direction. A chain does the only
  # thing it can: it random-walks away. Measured on a model sampled with
  # priors=FALSE, two of six parameters had per-chain means of -1439, -672865
  # and -546340 while the other four returned R-hat 1.000 at an effective size
  # of 3000 -- so the fit was perfectly good apart from directions that had no
  # posterior at all.
  #
  # Reported separately because R-hat sends the reader to the wrong problem.
  # Running longer cannot fix an improper posterior, and neither can a smaller
  # step size; a prior can, and so can removing the parameter.
  flat <- if (is.null(diagnostics$unidentified)) character(0) else
    diagnostics$unidentified
  if (length(flat)) {
    warning(length(flat), " sampled parameter(s) reached the region where ",
      "their transform is flat to machine precision: ",
      paste(utils::head(flat, 5), collapse = ", "),
      if (length(flat) > 5) ", ..." else "",
      ". The likelihood cannot tell those values apart, so with no prior the ",
      "posterior is improper there and the chains wander rather than mix. ",
      "More draws will not help. Set priors=TRUE, or fix or remove the ",
      "parameter. See fit$estimate$rawposterior.", call. = FALSE)
  }
  worst <- suppressWarnings(max(diagnostics$rhat, na.rm = TRUE))
  # Where NUTS's learnt map fits poorly, what its kept draws say replaces
  # the advice to raise the draws, said once over the two warnings below.
  mapped <- if (length(flat)) NULL else .ctMapFitShortText(diagnostics)
  if (is.finite(worst) && worst > .ctSampleRhatCeiling(diagnostics) &&
      !is.null(mapped)) {
    warning("Largest R-hat is ", signif(worst, 4), ". The chains have not ",
      "agreed on the same distribution, so the draws are not yet a posterior. ",
      mapped, "See fit$sample$rhat and fit$sample$map.", call. = FALSE)
    mapped <- ""
  } else if (is.finite(worst) && worst > .ctSampleRhatCeiling(diagnostics)) {
    # Naming the arguments, because "run longer" is advice the reader then has
    # to go and look up. Both entry points land here and they are controlled
    # differently: `ctFit` takes `iter`, which counts warmup and sampling
    # together, and `ctFitUncertainty(fit, 'sample')` takes `control$draws`
    # directly.
    # With an effective-size target the run chose its own length within its
    # budget, so the budget is what to raise; without one, the count asked for.
    remedy <- if (is.finite(.ctJuliaOr(diagnostics$ess_target, NA_real_)))
      paste0("aise sampleControl$maxDraws in ctFit (control$maxDraws in ",
        "ctFitUncertainty) past the ", diagnostics$draws, " draws per chain ",
        "this run took. ")
    else paste0("aise the draw count -- iter in ctFit (now ",
      diagnostics$warmup + diagnostics$draws, ", of which ",
      diagnostics$warmup, " is warmup, leaving ", diagnostics$draws,
      " per chain) or control$draws -- or set sampleControl$minESS to keep ",
      "sampling until an effective size is reached. ")
    warning("Largest R-hat is ", signif(worst, 4), ". The chains have not ",
      "agreed on the same distribution, so the draws are not yet a posterior. ",
      if (length(flat))
        "That is expected for the unidentified parameter(s) named above, which more draws cannot fix. For the rest, r"
      else "R",
      remedy, "See fit$sample$rhat.", call. = FALSE)
  }
  fewest <- .ctSampleFewest(diagnostics)
  target <- .ctJuliaOr(diagnostics$ess_target, NA_real_)
  if (is.finite(fewest) && fewest < .ctSampleEssFloor(diagnostics)) {
    # With a target the run stopped at its budget, so the budget is what to
    # raise; without one the draw count asked for was all it was going to take.
    warning("Smallest effective sample size is ", round(fewest), ", from ",
      total, " draws",
      if (is.finite(target)) paste0(", short of the target of ", target,
        ": the sampler stopped at its budget") else "",
      ". Interval estimates rest on that many effective draws. ",
      if (!is.null(mapped)) mapped
      else if (is.finite(target)) paste0("Raise sampleControl$maxDraws in ctFit ",
        "(control$maxDraws in ctFitUncertainty) to let it run longer. ")
      else paste0("Raise the draw count (iter in ctFit, control$draws ",
        "otherwise), or set sampleControl$minESS to keep sampling until an ",
        "effective size is reached. "),
      "See fit$sample$ess and fit$sample$ess_tail.", call. = FALSE)
  }
  if (diagnostics$saturated > 0L) {
    # Raising the cap is the mechanical answer and rarely the right first one.
    # Saturation means the sampler wanted longer trajectories than it was
    # allowed, and it wants them because the geometry is hard -- a badly scaled
    # metric, or a funnel. Raising `maxdepth` buys those trajectories at double
    # the cost per draw without touching the cause, so the cause is named first.
    message(diagnostics$saturated, " of ", total, " transitions hit the maximum ",
      "tree depth of ", diagnostics$max_depth, ", so the sampler was cut off ",
      "before it finished exploring. That costs efficiency rather than ",
      "correctness. It usually reflects difficult posterior geometry rather ",
      "than a cap set too low",
      if (divergent > 0L)
        " -- the divergences above point the same way" else "",
      "; check the divergence count and any near-zero population standard ",
      "deviation before raising control$maxdepth.")
  }
  invisible(diagnostics)
}

#' @export
print.ctSampleDiagnostics <- function(x, ...) {
  total <- x$chains * x$draws
  saem <- identical(x$sampler, "saem")
  smc <- identical(x$sampler, "smc")
  cat(if (saem) "ctsem sample, SAEM kernel (effects by SAEM's sweeps, parameters by NUTS given them)\n"
    else if (smc) "ctsem sample, tempered SMC (particles carried to the posterior by NUTS moves)\n"
    else "ctsem Hamiltonian sample\n")
  if (!is.null(x$target)) cat("  target: ", x$target, " posterior\n", sep = "")
  # On the joint target SMC's particles hand over to NUTS's chains through the
  # map, which report as NUTS's do (`.ctSampleNoRhat()`).
  smcchains <- smc && !.ctSampleNoRhat(x)
  smc <- smc && !smcchains
  if (smcchains) cat("  ", x$chains, " chains x ", x$draws, " draws of NUTS ",
    "through the map, from ", x$nparticles, " particles after ", x$nstages,
    " tempering stages\n", sep = "")
  else if (smc) cat("  ", x$chains,
    if (isTRUE(x$nparticles > x$chains)) paste0(" of ", x$nparticles) else "",
    " particles x ", x$draws, " draws each, after ",
    x$nstages, " tempering stages (no warmup; no R-hat: the chains start from ",
    "particles already drawn from the posterior, and the effective size is ",
    "the stop)\n", sep = "")
  else cat("  ", x$chains, " chains x ", x$draws, " draws (", x$warmup,
    " warmup discarded)", if (isTRUE(x$map$fixed)) ", no map learnt" else "",
    "\n", sep = "")
  if (!smc && isTRUE(x$coreset) && any(x$chain_coreset_size > 0)) {
    sizes <- x$chain_coreset_size[x$chain_coreset_size > 0]
    cat("  chains moved on a coreset of ", paste(unique(range(sizes)), collapse = "-"),
      " of ", x$nunits, " units; the full density accepted ",
      round(100 * sum(x$chain_coreset_accepted) / max(1L, sum(x$chain_coreset_proposed))),
      "% of their moves", if (any(x$chain_coreset_abandoned))
        paste0(" (", sum(x$chain_coreset_abandoned), " chain(s) gave it up)") else "",
      "\n", sep = "")
  }
  if (smc && isTRUE(x$coreset)) {
    sizes <- x$stage_coreset_size[x$stage_coreset_size > 0]
    if (length(sizes)) cat("  particles moved on a coreset of ",
      paste(unique(range(sizes)), collapse = "-"), " of ", x$nunits,
      " units; the final chains' correction to the full density kept ",
      round(100 * x$final_correction_ess), "% of their effective size, ",
      "and the sizes reported are after it\n", sep = "")
  }
  bound <- .ctSampleDivergentBound(x)
  cat("  divergent: ", x$divergent, " of ", total,
    if (bound > 0L) paste0(" (", bound, " at the correlation bound)") else "",
    "   max tree depth reached: ", x$saturated, "\n", sep = "")
  cat("  step size: ", paste(signif(x$stepsize, 3), collapse = ", "),
    "\n", sep = "")
  map <- x$map
  if (!is.null(map)) {
    # How well the map fits, in place of E-BFMI, which says less: what an
    # effective draw cost against a normal target of this size, where steps
    # split, and how far the random effects' spread is from a map that fits.
    named <- .ctMapFitNamed(map$kept)
    if (isTRUE(is.finite(map$cost))) cat("  gradients per effective draw: ",
      signif(map$cost, 3), ", ", signif(map$cost_normal, 2),
      " times a normal posterior of this size\n", sep = "")
    if (isTRUE(is.finite(map$kept$split))) cat("  steps split (WALNUTS): ",
      signif(100 * map$kept$split, 2), "% of transitions",
      if (length(named$split)) paste0(", most where ", .ctMapFitNames(named$split)),
      "\n", sep = "")
    if (isTRUE(is.finite(map$kept$spread))) cat("  random effects' spread: ",
      signif(map$kept$spread, 2), " times a map that fits",
      if (length(named$link)) paste0(", changing with ", .ctMapFitNames(named$link)),
      "\n", sep = "")
  } else if (length(x$walnuts_halved)) cat("  steps split (WALNUTS): ",
    signif(100 * mean(x$walnuts_halved > 0L), 2), "% of transitions\n", sep = "")
  target <- suppressWarnings(as.numeric(x$target_accept))
  if (any(is.finite(target))) cat("  target_accept: ",
    paste(unique(signif(target, 3)), collapse = ", "), "\n", sep = "")
  if (saem) {
    cat("  scale moves accepted, centred / non-centred: ",
      paste(signif(x$scale_accept, 2), collapse = ", "), " / ",
      paste(signif(x$ncp_accept, 2), collapse = ", "), "\n", sep = "")
  } else if (is.null(map)) {
    cat("  E-BFMI:    ", paste(signif(x$ebfmi, 3), collapse = ", "),
      if (any(x$ebfmi < 0.3, na.rm = TRUE)) "  (below 0.3 suggests a funnel)" else "",
      "\n", sep = "")
  }
  # SMC reports no R-hat, so its table is the smallest effective sizes.
  worst <- (if (smc) order(x$ess) else order(-x$rhat))[seq_len(min(5L, length(x$ess)))]
  cat(if (smc) "  smallest effective sample size (bulk, tail):\n" else
    "  worst R-hat and effective sample size (bulk, tail):\n")
  labels <- if (is.null(names(x$ess))) names(x$rhat) else names(x$ess)
  table <- data.frame(parameter = labels[worst])
  if (!smc) table$rhat <- round(x$rhat[worst], 4)
  table$ess <- round(x$ess[worst])
  if (length(x$ess_tail) == length(x$ess)) table$ess_tail <- round(x$ess_tail[worst])
  print(table, row.names = FALSE)
  maximum <- .ctMaximumCheckText(x)
  if (!is.null(maximum)) cat("  check for a higher maximum than the estimate: ",
    maximum, "\n", sep = "")
  # Last, because it is the conclusion. A reader who stops at the table above
  # has to know what the numbers in it mean; this says it.
  if (!is.null(x$converged)) {
    cat("  chains converged: ", if (is.na(x$converged)) "unknown" else
      as.character(isTRUE(x$converged)), "\n", sep = "")
    if (length(x$diagnosis)) {
      cat("  ", paste(x$diagnosis, collapse = "; "), "\n", sep = "")
    }
  }
  invisible(x)
}

# `ctFit(backend='julia', optimize=FALSE)`: fit by sampling rather than by
# maximising.
#
# What is sampled depends on `intoverpop` (`.ctBackendSampleRoute()`):
#
#   'none'       the joint posterior over population parameters and the
#                random effects, those the filter integrates exactly
#                integrated (the hybrid). Exact whatever the model. A Laplace
#                route, TRUE's among them, is sampled so.
#   'augmented'  the population parameters, with the effects integrated by the
#                filter itself as states. `npar` dimensions.
#
# 'laplace' is refused by ctFit() before anything is prepared.
#
# An optimisation runs first regardless, and is not merely a convenience: the
# sampler reads its metric from the fit's curvature, which is the difference
# between a chain that starts well conditioned and one that spends its warmup
# discovering what the model could have told it.
#
# That placement optimisation is `.ctJuliaOptimiseFit()` (R/ctJuliaBackend.R)
# -- the same pipeline `ctFit(optimize=TRUE)` runs: start, prior warm-up,
# substep mesh, the approach, the endgame's certification and its resume, and
# opt-in restarts -- not a lesser one, and not a second fit constructor: the
# placement fit it returns carries `$optim`, `$laplace`, `$uncertainty` and
# `$identifiability` exactly as an optimised fit does, and
# `.ctBackendSampleAssemble()` (shared with `ctFitUncertainty(fit, 'sample')`)
# turns it into the sampled fit by replacing only `$estimate$raw` and adding
# `$sample`. Its
# Hessian is the endgame's own -- reused via `.ctBackendStoredHessian()`
# inside `ctOptimUncertainty()` rather than recomputed here -- so the common
# case costs one Hessian for the whole call, not one for the fit and a second
# for the sampler. The checks are off for the placement: the
# Laplace fit only places the chains, from its own optimum and curvature, and
# the quadrature-corrected point answers a question the placement does not
# ask.
# review/OPTIM-consolidation-plan-2026-09-25.md P5.
#
# What is optimised is always an *integrated* objective, never the joint one,
# and that distinction matters more than it looks. Maximising over individual
# random effects is not a defensible thing to do: the joint density of
# parameters and effects has no interior maximum in the scale direction --
# drive a population standard deviation to zero with the effects at their
# centre and it diverges -- so a joint mode is an artefact of where the
# optimiser stopped rather than a location worth starting from.
#
# For `intoverpop='none'`, which samples the effects, the metric therefore
# comes from the *Laplace* fit of the same specification. That works because
# 'none' and 'laplace' prepare identically -- same parameters, same ordering,
# same number of them -- and differ only in whether the effects are integrated
# or sampled afterwards. So the population block of the metric is a Laplace
# outer curvature, the effect blocks are the per-unit conditional curvatures,
# and the parameter vector they index is the one being sampled. The integration
# approach used for the metric is deliberately not the one being sampled, and
# it does not have to be.
#' @keywords internal
.ctJuliaSampleFit <- function(model_spec, datalong, model, prepared_data,
  inits, cores, optimcontrol, chains, iter, control, priors, priorscope,
  intoverpop, gradient, verbose, intoverstates = TRUE) {

  # `chains` is NULL where ctFit()'s caller did not set it. The chain count and
  # warmup are resolved below whether set or not and folded into the control
  # the sampler reads, so which settings the caller wrote is said here, for
  # the warning on those the sampler does not read
  # (`.ctSampleSettingsGiven()`, `.ctSampleSettingsUnused()`).
  given <- c(if (!is.null(chains)) "chains",
    setdiff(.ctSampleSettingsGiven(control), "chains"))
  chains <- as.integer(.ctJuliaOr(chains, 4L))[1L]

  # First, because everything after it takes minutes and this takes none.
  # Named as the caller wrote it: ctFit takes these as sampleControl.
  .ctBackendSampleCheckControl(control, listname = "sampleControl")
  # A sampler's name, and a `map` written for a sampler other than NUTS, are
  # refused here too, before the placement is fitted.
  .ctSampleMapSetting(control, .ctBackendSamplerName(control$sampler))
  npar <- .ctBackendNpar(model_spec)
  # As in the optimising path: the zero keeps `max` from warning and returning
  # -Inf on a fully fixed model, and the refusal replaces the "invalid
  # arguments" that -Inf produced two lines later. A sampler with no
  # dimensions to move in is worse than a sentence saying so.
  if (npar < 1L) {
    stop("This model has no free parameters, so there is nothing to sample. ",
      "Free a parameter, or use fit = FALSE to prepare the model without ",
      "fitting it.", call. = FALSE)
  }

  # Stan's vocabulary, because these were Stan's arguments: `iter` counts warmup
  # and sampling together and warmup is half of it unless said otherwise.
  # `draws` says the post-warmup count directly and wins when given; see the
  # measurements this cap and default were set from in `dev/` history. 200 is
  # the point at which step-size adaptation has converged and chains agree;
  # capped by half of `iter` so a small `iter` still splits sensibly.
  warmup <- as.integer(.ctJuliaOr(control$warmup,
    max(1L, min(200L, floor(iter / 2)))))
  draws <- if (!is.null(control$draws)) max(1L, as.integer(control$draws)[1L]) else
    max(1L, as.integer(iter) - warmup)
  seed <- as.integer(.ctJuliaOr(control$seed, 20260828L))
  # `optimcontrol$saveEffects` is where this lived, which was always the wrong
  # list -- it is a sampling setting, and the optimiser has no effects to save.
  # Still read, because scripts pass it.
  saveEffects <- isTRUE(.ctJuliaOr(control$saveEffects,
    optimcontrol$saveEffects))
  processes <- isTRUE(.ctJuliaOr(control$processes, FALSE))

  # Whenever the progress line below it will be drawn, not only at `verbose`.
  #
  # Sampling begins with an optimisation, to place the sampler and build its
  # metric, and that optimisation prints its own progress lines (warm-up,
  # approach, endgame) exactly as `optimize=TRUE` does. Without this sentence
  # in front of it a user who asked for HMC watches what looks like an
  # ordinary fit and concludes the sampler never started -- which is exactly
  # what was reported when the placement was a single bare call. The
  # explanation costs one line and was previously hidden behind `verbose > 0`,
  # which is not the default.
  announce <- .ctBackendReporting(verbose)
  if (announce) {
    message("Sampling: placing the sampler first, through the same pipeline ",
      "an optimised fit runs (warm-up, mesh, endgame), which is also where ",
      "its metric comes from. Sampling follows.")
  }

  # The workers, started before the placement rather than after it. A worker
  # costs 26-43 s of Julia startup and engine compilation, and the placement
  # that has to run first anyway is where that cost belongs: measured, workers
  # warmed alongside a 39.8 s optimisation were ready with 0.0 s of waiting.
  # `ctFitUncertainty(fit, 'sample')` starts from a fit that is already
  # optimised and so has nothing to overlap, and pays the compile serially.
  #
  # Any finite point compiles the same code, so a pre-placement start is as
  # good as the placement's own estimate for this -- only compilation is being
  # bought here, not a value the chains will actually start from.
  #
  # Any substep mesh does too, but the maxtimestep rule does not: the engine's
  # subject objective is typed on its substep policy, a `Float64` rule or a
  # per-row `Vector{Int}` mesh. Under `maxtimestep = 'auto'` the placement
  # replaces the rule with a mesh and the chains filter with that, so a worker
  # warmed at the rule compiled code no chain calls, then compiled the filter
  # and its gradient again when its chain began. Ones are a valid mesh on any
  # rows. Only a start where the likelihood is not finite keeps the rule, and
  # pays that.
  #
  # `cores` counts every core the call uses at once, in every process. A
  # warming worker takes one (`.ctBackendWarmSession()`), so warming overlaps
  # the placement only where the placement keeps at least one of its own, and
  # the placement then runs at `cores - workers`. Where it cannot -- two cores
  # and four chains, the default -- the workers start after the placement,
  # from `.ctBackendSampleProcesses()`, while this session waits. Overlapping
  # regardless ran the placement at every core while each worker compiled.
  start0 <- .ctJuliaInitialValues(npar, inits,
    initsd = .ctJuliaOr(optimcontrol$initsd, .01),
    spec = if (inherits(inits, "ctFit")) model_spec)
  spec0 <- structure(model_spec, class = c("ctJuliaModel", "ctFitModel"))
  if (!is.null(spec0$substeps)) spec0$max_timestep <- rep(1L, length(spec0$times))
  # The chains sample missing TI predictor values the placement imputes, and
  # their subjects compile differently, so the workers warm on that.
  if (NROW(spec0$ti_imputed) && .ctJuliaTIMissingSamples(spec0)) {
    start0 <- c(start0, spec0$ti_imputed$mu)
    spec0 <- .ctJuliaTIMissingSampled(spec0)
  }
  workers <- .ctBackendSampleWorkers(chains, cores)
  # What is sampled (`.ctBackendSampleRoute()`): a Laplace route, TRUE's
  # among them, as 'none'.
  sampled <- .ctBackendSampleRoute(intoverpop)
  # Only where the chains will run in worker processes: tempered SMC runs its
  # particles in this session.
  overlap <- processes && !identical(control$sampler, "smc") && workers > 1L &&
    as.integer(cores) > workers && .ctBackendCanWarm()
  placementcores <- if (overlap) as.integer(cores) - workers else cores
  handles <- if (overlap) {
    .ctBackendWarmWorkers(spec0, workers = workers, values = start0,
      threads = .ctBackendWorkerThreads(cores, workers),
      layer = isTRUE(intoverstates) && identical(sampled, "none") &&
        identical(control$sampler, "saem"))
  } else NULL

  # Placement: `.ctJuliaOptimiseFit()` (R/ctJuliaBackend.R) is the whole
  # pipeline `ctFit(optimize=TRUE)` runs -- start, prior warm-up, substep
  # mesh, the approach, the endgame's certification and its resume, restarts
  # only if asked -- not a bare `.ctJuliaOptimise()` call. `intoverstates` is
  # forced TRUE here regardless of what was asked: optimising the joint
  # density of the parameters and the latent states is a category error, not
  # a lesser estimate (`state-explicit-generation.md`) -- the joint mode is
  # degenerate and not a place to start a sampler from. The checks are
  # off here and `uncertainty` forced to `'hessian'`: the fit only places the
  # chains, from its optimum and curvature, so only the Hessian is needed, not
  # importance draws. The random-effects check is made by the sampling call
  # below, which starts from a variational fit where it flags a standard
  # error or more (`.ctSampleStart()`). `finishsamples = 2` (the least
  # `ctFitUncertainty()` accepts) for the same reason: it would otherwise
  # draw a thousand Gaussian pseudo-posterior samples around the placement
  # point only for `.ctBackendSampleAssemble()` to overwrite them with the
  # real ones below.
  placementcontrol <- utils::modifyList(optimcontrol,
    list(checks = FALSE, uncertainty = "hessian", estonly = FALSE,
      finishsamples = 2L))
  # When SAEM places the chains (`control$placement = 'saem'`, the default on
  # the joint target for its kernel), it runs from this fit's point, so this
  # fit needs only the start and the prior warm-up: the Laplace approximation's optimum is
  # not where the exact posterior is, and SAEM is what finds that. No
  # Hessian, so no identifiability report from a placement optimum either; the
  # sampler's own flat-region check stands in.
  #
  # `intoverpop` here is the route ctFit() resolved, and `sampled` what is
  # sampled on it. Handed on by name below, so the placement and the sampler
  # cannot disagree about it -- the placement fit carries no record of how
  # its route was chosen.
  marginal <- !identical(sampled, "none")
  jointtarget <- isTRUE(intoverstates) && !marginal
  # The joint target's sampler, settled before the placement: NUTS starts
  # from an optimised fit and its Hessian, SAEM from the start alone.
  if (jointtarget) control$sampler <- .ctBackendSamplerName(control$sampler)
  if (jointtarget && identical(.ctBackendPlacementFor(control, FALSE), "saem")) {
    placementcontrol <- utils::modifyList(placementcontrol,
      list(estonly = TRUE, maxiter = 0L))
  }
  # The placement's own warnings are a verdict on an optimisation that only
  # placed the chains, so they are kept rather than raised: under SAEM
  # placement it runs no iterations at all, and "no progress from its
  # starting values ... Treat this fit as failed" came with every default
  # sampled fit. The sampler's diagnostics are what judge a sampled fit.
  # `resume`: the modes that go with `inits`, where the maximum check found
  # the point (its record's `modes`). `spec`: the variational fit a flagged
  # placement is sampled from places on the variational specification
  # (`.ctSampleStart()`), from the Laplace placement's estimate and curvature.
  place <- function(inits, cores, resume = NULL, spec = model_spec) {
    placementwarnings <- character()
    placementfit <- withCallingHandlers(.ctJuliaOptimiseFit(model_spec = spec,
      datalong = datalong, model = model, prepared_data = prepared_data,
      inits = inits, cores = cores,
      optimcontrol = placementcontrol, verbose = verbose, priors = priors,
      priorscope = priorscope, intoverpop = intoverpop, intoverstates = TRUE,
      gradient = gradient, correctlaplace = FALSE, resume = resume),
      warning = function(w) {
        placementwarnings <<- c(placementwarnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    if (length(placementwarnings)) {
      placementfit$optim$placement_warnings <- unique(placementwarnings)
    }
    .ctSamplePlacementNote(placementfit)
    placementfit
  }
  placementfit <- place(inits, placementcores)
  variationalspec <- model_spec
  if (!is.null(variationalspec$laplace))
    variationalspec$laplace$variational <- list(family = "auto", rule = "auto")
  variationalfit <- function(fit) place(fit, placementcores, spec = variationalspec)

  # From here, sampling is exactly `ctFitUncertainty(placementfit, 'sample')`:
  # one function for both entry points (`.ctBackendUncertaintySample()`,
  # above), so a field it adds is on both routes and a bug in it is one bug,
  # not two to keep in step. `chains`/`warmup`/`draws`/`seed`/`saveEffects`/
  # `processes` were resolved above from `ctFit()`'s own `iter`/`optimcontrol`
  # vocabulary; folded into `control` here so the shared function reads them
  # exactly as it reads a caller's own `control` list, and `target` as
  # resolved above.
  checks <- .ctUncertaintyChecks(.ctJuliaOr(optimcontrol$checks, TRUE))
  samplecontrol <- utils::modifyList(control,
    list(chains = chains, warmup = warmup, draws = draws, seed = seed,
      saveEffects = saveEffects, processes = processes,
      intoverpop = sampled, maximumcheck = "maximum" %in% checks,
      randomeffectscheck = "randomeffects" %in% checks))
  # The maximum check (R/ctBackendMaximumCheck.R) may find, from the sampler's
  # first draws, a point above the placement's estimate. The fit is then made
  # again from that point, so that the estimate, its Hessian and the map the
  # sampler starts from are the higher maximum's, up to `.ctMaximumRounds`
  # times; past that the sampler warns and samples from where it is.
  rounds <- 0L
  repeat {
    samplecontrol$maximumstop <- rounds < .ctMaximumRounds
    out <- tryCatch(.ctBackendUncertaintySample(placementfit,
      control = samplecontrol, cores = cores, verbose = verbose,
      state_explicit = !isTRUE(intoverstates),
      handles = if (rounds == 0L) handles else NULL,
      checkcores = placementcores, given = given,
      variationalfit = variationalfit),
      ctHigherMaximum = function(e) e)
    if (!inherits(out, "ctHigherMaximum")) break
    rounds <- rounds + 1L
    found <- out$record
    message("A log posterior ", format(round(found$gain, 2)), " above the ",
      "estimate's was reached from where the sampler's first draws are ",
      "centred. Fitting again from there before sampling.")
    placementfit <- place(found$raw, cores, resume = found$modes)
  }
  # How often the fit was made again, with the check's record.
  if (!is.null(out$sample$maximumcheck)) out$sample$maximumcheck$rounds <- rounds
  out
}
