# ctFitUncertainty(fit, uncertainty = 'sample'): sampling a julia backend fit.
# The default sampler, control$sampler = 'nuts', is NUTS through a learnt map.
# It samples the joint posterior over parameters and random effects, with the
# effects the filter integrates exactly integrated, and a marginal target (a
# model without random effects, or one fitted with intoverpop = 'augmented').
# 'smc' is tempered SMC, whose particles hand over to NUTS's chains, on
# either.
# `control$map = FALSE` is NUTS with the fit's metric and nothing learnt, on
# the same targets. Samples that draw the latent states too
# (`intoverstates = FALSE`) are tested in test-julia-intoverstates.R.
#
# The statistics of the samplers are tested in the engine suite, against
# posteriors known in closed form (test_sample_map.jl for the default sampler
# and for `map = FALSE`, test_smc.jl, test_smc_joint.jl, test_sampler.jl).
# What is tested here is the R side of it: that
# a sampled fit is a `ctJuliaFit` the existing summary machinery can read, that
# the diagnostics arrive intact, and that the failure modes are refused rather
# than half-performed.
#
# Deliberately small and short. A sample that mixes well enough to assert
# R-hat on takes minutes, which does not belong in a unit suite; the engine
# tests carry the correctness argument.
#
# `ctFitUncertainty(fit, 'sample')` on the `.sample_fixture()` below, a
# maximum-likelihood fit that named `intoverpop='laplace'`, samples the joint
# posterior (`.ctBackendSampleRoute()`). Its one effect, on a manifest mean,
# is integrated by the filter, so the chains move the parameters alone and the
# effects are reported from their exact conditional.
#
# The separate exported sampling function this file used to call was removed
# (it was julia-only and never released); every call below that used to reach
# it now reaches `ctFitUncertainty()` instead, with the same settings folded
# into `control` -- `chains`, `warmup`, `draws`, `seed`, `saveEffects`,
# `processes` and `intoverpop` are all entries of one list now, where that
# function had them split across its own arguments and a separate list.

# One fit, shared by every test that asks for it: `laplace_fixture()`
# (helper-julia.R), which test-backend-generate.R generates from too. Each test
# here samples from it or asks it something, and none writes into it. It was
# refitted sixteen times.
.sample_fixture <- function() laplace_fixture()

# One run of the default sampler on the fixture, at two chains, which the two
# tests below read and neither writes into.
.sampled_fixture <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) cached <<- suppressWarnings(suppressMessages(
      ctFitUncertainty(.sample_fixture(), method = "sample", intoverpop = "none",
        cores = 1, control = list(chains = 2, draws = 80))))
    cached
  }
})

test_that("a sampled fit carries draws the summary machinery can read", {
  skip_without_julia()
  fit <- .sample_fixture()
  npar <- length(fit$estimate$raw)
  sampled <- .sampled_fixture()

  expect_s3_class(sampled, "ctJuliaFit")
  # And as a fit, not as a model spec: "ctFitModel" marks an unfitted handle,
  # and the optimised path gives its fits "ctFit".
  expect_s3_class(sampled, "ctFit")
  # The draws are where an optimised fit's normal-approximation draws live, so
  # everything downstream reads them without knowing which produced them.
  # Every draw of every chain, however many the effective-size target took:
  # 80 asked for is the size aimed at, not a fixed count (see the budget test
  # below), so the shape is checked against what was drawn.
  expect_equal(dim(sampled$estimate$rawposterior),
    c(2L * sampled$sample$draws, npar))
  expect_gte(sampled$sample$draws, 1L)
  expect_lte(sampled$sample$draws, 4L * 80L)
  expect_true(all(is.finite(sampled$estimate$rawposterior)))
  expect_equal(colnames(sampled$estimate$rawposterior),
    ctsem:::.ctBackendRawParameterNames(fit, npar))

  # The fit's point becomes the median of each raw coordinate, and the point
  # the chains were placed from, the fit's estimate, is kept rather than
  # overwritten.
  expect_equal(sampled$estimate$raw,
    as.numeric(apply(sampled$estimate$rawposterior, 2L, stats::median)))
  expect_equal(sampled$estimate$placed_raw, as.numeric(fit$estimate$raw))
  expect_equal(sampled$sample$start, sampled$estimate$placed_raw)
  expect_equal(sampled$estimate$se,
    sqrt(diag(stats::cov(sampled$estimate$rawposterior))))

  # And the cached constrained draws describe the new draws, not the old ones.
  expect_false(is.null(sampled$transformedpars))
  expect_equal(dim(sampled$transformedpars$samples),
    dim(sampled$estimate$rawposterior))
  expect_no_error(suppressWarnings(summary(sampled)))

  # Its predictions use each subject's earlier rows alone, as an optimised
  # fit's do: they are those of a fit whose estimate is the draws' median.
  at <- fit
  at$estimate$raw <- sampled$estimate$raw
  k <- ctKalmanArray(sampled)
  expect_equal(as.numeric(k$errprior),
    as.numeric(suppressMessages(ctKalmanArray(at))$errprior), tolerance = 1e-8)
  expect_equal(as.numeric(k$errprior), as.numeric(sampled$priorerrors), tolerance = 1e-8)
})

test_that("the diagnostics come back per parameter and per chain", {
  skip_without_julia()
  fit <- .sample_fixture()
  npar <- length(fit$estimate$raw)
  sampled <- .sampled_fixture()
  diagnostics <- sampled$sample

  expect_s3_class(diagnostics, "ctSampleDiagnostics")
  expect_length(diagnostics$rhat, npar)
  expect_length(diagnostics$ess, npar)
  expect_equal(names(diagnostics$rhat), colnames(sampled$estimate$rawposterior))
  expect_true(all(diagnostics$rhat > 0.99, na.rm = TRUE))
  expect_true(all(diagnostics$ess > 0, na.rm = TRUE))
  expect_length(diagnostics$stepsize, 2L)
  expect_true(all(diagnostics$stepsize > 0))
  expect_length(diagnostics$ebfmi, 2L)
  expect_true(diagnostics$divergent >= 0L)
  expect_length(diagnostics$accept, 2L * diagnostics$draws)
  # The point the chains started from.
  expect_equal(diagnostics$start, sampled$estimate$placed_raw)
  expect_identical(diagnostics$sampler, "nuts")
  expect_output(print(diagnostics), "ctsem Hamiltonian sample")

  # Everything above is asserted at chains > 1 on purpose, because that is the
  # branch that runs each chain in its own process, and it is the branch whose
  # result-assembly tail was once a separate copy that had lost the class, the
  # start, the constrained draws and the effect summaries. The summaries were
  # only ever checked at chains = 1, which is the one count that never reaches
  # the process path -- so a fit could return no random effects at the default
  # setting and the suite stayed green.
  #
  # `processes` records which path ran rather than gating the assertions on it:
  # these hold either way, and a test that skipped when the path was not taken
  # would go quiet in exactly the case worth watching. Note that under
  # `load_all()` a worker cannot load the development tree, so the path falls
  # back to this session and this runs against the in-process tail; an installed
  # library, as `R CMD check` uses, exercises the other one.
  expect_true(is.logical(diagnostics$processes) &&
    length(diagnostics$processes) == 1L)
  neffects <- length(fit$model_spec$subject_starts) *
    length(fit$model_spec$laplace$re_index)
  expect_length(diagnostics$effect_mean, neffects)
  expect_length(diagnostics$effect_sd, neffects)
  expect_true(all(diagnostics$effect_sd > 0))
})

test_that("sampled effects are each parameter's natural deviation, at reduced rank and nested", {
  skip_without_julia()
  # What a sampled fit reports as its effects is each parameter's deviation
  # from its population value, per subject or group -- not the sampler's
  # standardised coordinates, which depend on a choice of square root of the
  # population covariance and, at reduced rank, are fewer than the parameters.
  data <- laplace_fixture_data(12L, 6L, 31L)
  data$study <- ceiling(data$id / 3)
  model <- laplace_fixture_model()
  model$pars$indvarying[model$pars$matrix == "T0MEANS" & is.na(model$pars$value)] <- TRUE
  warned <- character()
  run <- function(m, ...) withCallingHandlers(suppressMessages(ctFit(data, m,
    backend = "julia", cores = 1, priors = TRUE, sample = TRUE, ...,
    sampleControl = list(chains = 1L, draws = 20L, minESS = 0,
      saveEffects = TRUE, processes = FALSE))),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })

  # Rank one, a loading matrix over both effects -- on the joint route
  # ('none'), which builds it as laplace does: one coordinate per subject, two
  # parameters, so two deviations each.
  reduced <- run(model, poprank = 1)
  expect_identical(reduced$sample$sampler, "nuts")
  expect_length(reduced$sample$effect_mean, 12L * 2L)
  expect_false(is.null(names(reduced$sample$effect_mean)))
  expect_equal(dim(reduced$sample$effects), c(reduced$sample$draws, 24L))
  expect_true(all(is.finite(reduced$sample$effects)))
  # The verdict of the optimisation that placed the chains is kept on the fit
  # rather than raised, and neither it nor that optimisation's log likelihood
  # is reported as the sampled fit's.
  expect_false(any(grepl("Treat this fit as failed", warned)))
  printed <- utils::capture.output(print(reduced))
  expect_false(any(grepl("^  converged:|log likelihood", printed)))
  s <- summary(reduced)
  expect_null(s$loglik)
  expect_null(s$aic)

  # Nested: a study-level effect on the manifest mean too -- 12 subjects x 2
  # plus 4 studies x 1, labelled from the engine's deviation layout.
  nested <- model
  nested$groupIDnames <- "study"
  nested$pars$indvarying <- ifelse(nested$pars$indvarying %in% TRUE,
    ifelse(nested$pars$matrix == "MANIFESTMEANS", TRUE, nested$subjectIDname),
    FALSE)
  twolevel <- run(nested)
  expect_length(twolevel$sample$effect_mean, 12L * 2L + 4L)
  expect_false(is.null(twolevel$sample$effectIndex))
  expect_equal(nrow(twolevel$sample$effectIndex), 28L)
  expect_identical(colnames(twolevel$sample$effects), twolevel$sample$effectIndex$label)
})

test_that("the effects come back summarised, or in full when asked for", {
  skip_without_julia()
  fit <- .sample_fixture()
  neffects <- length(fit$model_spec$subject_starts) *
    length(fit$model_spec$laplace$re_index)

  # By default only the summary crosses the bridge: the draws themselves are
  # nsubjects x neffects x chains x draws numbers, and the bridge moves about
  # 1 MB/s.
  lean <- suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", intoverpop = "none", cores = 1,
      control = list(chains = 1, draws = 60))))
  expect_null(lean$sample$effects)
  expect_length(lean$sample$effect_mean, neffects)
  expect_length(lean$sample$effect_sd, neffects)
  expect_true(all(lean$sample$effect_sd > 0))

  full <- suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", intoverpop = "none", cores = 1,
      control = list(chains = 1, draws = 60, saveEffects = TRUE))))
  expect_equal(dim(full$sample$effects), c(full$sample$draws, neffects))
  expect_true(all(is.finite(full$sample$effects)))
})

# NUTS through the learnt map on one fit, and what it is checked against. Its change of
# variables first, deterministically (`ctsem_sample_map_check`: the latent
# density's gradient and the map's log Jacobian against differences), then its
# draws against NUTS on the layer (`.fixed_nuts_reference(layer = TRUE)`), which draws
# every effect: the parameters' means as z on both runs' effective sizes, and
# the reported effects' means in the reference's sds. Widths are not
# compared: a reference that mixes slowly along this fixture's ridge between
# the initial and manifest means reads narrow there (SAEM's kernel, the
# reference until 2026-12-16, had sds 0.065 against the exact marginal's
# 0.138), so a width ratio reads the reference's error.
# The laplace fixture's initial and manifest means trade off along a ridge that
# only the trajectories' decay separates: their sum is identified, their split
# barely. At four chains of 1,500 draws SAEM's kernel and the map each put the split's
# sd anywhere from 0.065 to 0.23 from run to run, with effective sizes of
# hundreds that do not show it (`scripts/marginal-default-2026-10/
# map_start_diag.R`), and the sum the same in every run. So the means are
# compared with the pair's sum in place of the pair.
.map_ridge <- function(X) {
  pair <- c("T0m_eta1", "mm_Y1")
  if (!all(pair %in% colnames(X))) return(X)
  cbind(X[, setdiff(colnames(X), pair), drop = FALSE],
    ridge_sum = X[, pair[1]] + X[, pair[2]])
}

# The largest difference between two samples' parameter means, in Monte Carlo
# errors of the difference: the reference's sd over both samples' effective
# sizes, the ridge pair's the smaller of its two.
.map_z <- function(x, ref) {
  a <- .map_ridge(x$estimate$rawposterior)
  b <- .map_ridge(ref$estimate$rawposterior)
  sb <- apply(b, 2, stats::sd)
  ess <- function(r) {
    e <- pmax(as.numeric(r$sample$ess), 1)
    names(e) <- colnames(r$estimate$rawposterior)
    keep <- e[setdiff(names(e), c("T0m_eta1", "mm_Y1"))]
    if (length(keep) == length(e)) e else
      c(keep, ridge_sum = min(e[c("T0m_eta1", "mm_Y1")]))
  }
  max(abs(colMeans(a) - colMeans(b)) / (sb * sqrt(1 / ess(x) + 1 / ess(ref))))
}

# A random drift beside the manifest mean, which the filter integrates.
.map_drift_fixture <- function() fit_cached("map fixture: random drift", {
  model <- laplace_fixture_model()
  model$pars$indvarying[model$pars$matrix == "DRIFT"] <- TRUE
  suppressWarnings(suppressMessages(ctsem::ctFit(laplace_fixture_data(), model,
    backend = "julia", cores = 1, intoverpop = "laplace", priors = TRUE,
    optimcontrol = list(finishsamples = 20))))
})

# NUTS through the map as built from the fit with nothing learnt (`fixed`),
# called in the engine. On the fit's own objective it draws the density the
# default sampler draws where there are no random effects. On the layer, where
# every random effect is a coordinate and the filter integrates none, it is
# the reference for the effects, which the default sampler reports from their
# exact conditional where the filter integrates them, and for the parameters
# where the fit's objective is no exact marginal. Shaped as a sampled fit for
# `.map_z()`.
#
# It mixes slowly, so its length is measured. On the fixture without random
# effects (dev4, 2026-12-16, three seeds of it against three runs each of the
# default and of `map = FALSE`) two chains of 300 had a smallest effective
# size of 63 to 71, four of 1,000 had 131 to 263 and z up to 2.6, in 14 s, and
# four of 4,000 had 880 to 1,087 and z up to 2.5, in 49 s.
#
# On the layer its length is the fixture's (dev2, 2026-12-16, five seeds of it
# against the default sampler). Where the filter integrates the one effect, four chains
# of 600 had a smallest effective size of 111 to 154, z up to 3.2 (three
# seeds of it against six runs of the default) and the effects within 0.16
# sd. With a random drift four of 600 had 91 to 132, and
# at one seed z was 5.0 and an effect 0.42 sd off; four of 1,500 had 150 to
# 202, z up to 2.0 and the effects within 0.25 sd, against three runs of the
# default. Adapting its metric over a warm-up of 400 made it worse (R-hat
# 1.07 to 1.14).
.fixed_nuts_reference <- function(fit, chains = 4L, draws = 1000L, seed = 1L,
  layer = FALSE) {
  npar <- length(fit$estimate$raw)
  module <- ctsem:::.ctJuliaModule(fit$model_spec$project)
  result <- ctsem:::.ctJuliaGet(ctsem:::.ctBackendWithMaxChunks(1L,
    module$ctsem_sample_map(ctsem:::.ctJuliaObjective(fit, layer = layer),
      as.numeric(fit$estimate$raw), npar = as.integer(npar),
      nchains = as.integer(chains), nwarmup = 200L, ndraws = as.integer(draws),
      seed = as.integer(seed), fixed = TRUE, coreset = FALSE,
      hessian = ctsem:::.ctJuliaPut(as.matrix(fit$uncertainty$hessian)))))
  posterior <- t(matrix(as.numeric(result$draws), nrow = npar))
  colnames(posterior) <- ctsem:::.ctBackendRawParameterNames(fit, npar)
  list(estimate = list(rawposterior = posterior),
    sample = list(ess = as.numeric(result$ess)[seq_len(npar)],
      effect_mean = as.numeric(result$effect_mean),
      effect_sd = as.numeric(result$effect_sd)))
}

# `reference` is the draws a chain of NUTS on the layer.
.map_checked <- function(fit, draws = 300L, reference = 600L) {
  ask <- function(intoverpop = NULL, chains = 2, size = draws, ...)
    suppressWarnings(suppressMessages(
      ctFitUncertainty(fit, method = "sample", intoverpop = intoverpop, cores = 1,
        control = list(chains = chains, draws = size, processes = FALSE, ...))))
  map <- ask(intoverpop = "none", saveEffects = TRUE)
  layer <- .fixed_nuts_reference(fit, draws = reference, layer = TRUE)
  # And with a random triangular map on theta (`_JMapTri`), whose log
  # Jacobian and pullback the learnt one uses.
  checks <- lapply(c(FALSE, TRUE), function(tri)
    ctsem:::.ctJuliaGet(ctsem:::.ctJuliaModule(fit$model_spec$project)$
      ctsem_sample_map_check(ctsem:::.ctJuliaObjective(fit),
        as.numeric(fit$estimate$raw),
        hessian = ctsem:::.ctJuliaPut(as.matrix(fit$uncertainty$hessian)), tri = tri)))
  check <- checks[[1]]
  check$gradient <- max(checks[[1]]$gradient, checks[[2]]$gradient)
  check$jacobian <- max(checks[[1]]$jacobian, checks[[2]]$jacobian)
  list(map = map, layer = layer, check = check, z = .map_z(map, layer),
    effects = max(abs(map$sample$effect_mean - layer$sample$effect_mean) /
      layer$sample$effect_sd))
}

test_that("NUTS through the learnt map draws the joint posterior with the filter's effects integrated", {
  skip_without_julia()
  fit <- .sample_fixture()
  npar <- length(fit$estimate$raw)
  neffects <- length(fit$model_spec$subject_starts) *
    length(fit$model_spec$laplace$re_index)
  # The default sampler (`ctsem_sample_map`): NUTS through a learnt map on the
  # hybrid objective. The fixture's one effect is on a manifest mean, which
  # the filter integrates exactly, so no unit keeps a coordinate: the chains
  # move the parameters alone, and every effect is reported from its exact
  # conditional given each draw. That density is the exact marginal of the
  # layer's joint, so NUTS on the layer is the reference for the parameters
  # as it is for the effects. NUTS with a fixed metric on the marginal itself
  # was the parameters' reference until 2026-12-16 and does not mix there
  # (`.fixed_nuts_reference()`).
  r <- .map_checked(fit)
  expect_equal(r$check$coordinates, 0L)
  expect_lt(r$check$gradient, 1e-5)
  expect_lt(r$check$jacobian, 1e-6)
  d <- r$map$sample
  expect_identical(d$sampler, "nuts")
  expect_identical(d$target, "joint")
  # The divergences the sampler placed past the correlation bound, a part
  # of them; this fixture has no correlation to bound.
  expect_type(d$divergent_bound, "integer")
  expect_lte(d$divergent_bound, d$divergent)
  expect_equal(dim(r$map$estimate$rawposterior), c(2L * d$draws, npar))
  expect_true(all(is.finite(r$map$estimate$rawposterior)))
  expect_length(d$effect_mean, neffects)
  expect_false(is.null(names(d$effect_mean)))
  expect_length(r$layer$sample$effect_mean, neffects)
  expect_equal(ncol(d$effects), neffects)
  expect_true(all(is.finite(d$effects)))
  expect_true(all(d$effect_sd > 0))
  # A wrong Jacobian or conditional moves a mean by many Monte Carlo errors
  # and an effect's mean by a good part of its sd; these see that.
  expect_lt(r$z, 4)
  expect_lt(r$effects, 0.5)
  expect_match(summary(r$map)$intervals, "posterior draws (NUTS)", fixed = TRUE)
  # How well the map fits (`_jmap_fit_reading`): every effect integrated, so
  # no unit keeps a coordinate and there is no random effects' spread to read.
  # Learning ends with a word, and a direction, only where its last full
  # window's steps split on a fifth of draws or more: the rule, not whether
  # this run's chains met it.
  expect_true(is.na(d$map$kept$spread))
  expect_length(d$map$kept$link, 0L)
  expect_true(d$map$kept$split >= 0 && d$map$kept$split <= 1)
  last <- d$map$windows[d$map$windows$window > 0, ]
  last <- last[nrow(last), ]
  expect_identical(!is.null(d$map$learnt), last$split >= 0.2)
  if (!is.null(d$map$learnt)) {
    expect_true(all(names(d$map$learnt$direction) %in% colnames(r$map$estimate$rawposterior)))
    expect_gt(d$map$learnt$direction_gradients, 0)
  }
  expect_gt(d$map$kept_gradients, 0)
  expect_equal(d$map$cost, d$map$kept_gradients / min(d$ess))
  expect_equal(d$map$cost_normal, d$map$cost / ctsem:::.ctMapNormalCost(d$map$dimension))
  expect_true(all(c("split", "units_spread", "units_link") %in% names(d$map$windows)))
  printed <- capture.output(print(d))
  expect_true(any(grepl("gradients per effective draw", printed, fixed = TRUE)))
  expect_false(any(grepl("E-BFMI", printed, fixed = TRUE)))

  # The map's learning windows report, as one phase counted over the whole
  # schedule, before the kept draws' warm-up and draws. They reported nothing
  # once, and a run in worker processes, which reports only through this
  # callback, showed nothing until its kept draws began: hours on a hard model.
  seen <- list()
  warned <- character()
  withr::local_options(ctsem.progress.overwrite = TRUE)
  said <- testthat::capture_messages(out <- withCallingHandlers(ctFitUncertainty(fit,
    method = "sample", intoverpop = "none", cores = 1, verbose = 1,
    control = list(chains = 2, warmup = 2000L, draws = 20L, minESS = 0,
      processes = FALSE,
      callback = function(phase, iteration, total, logp, divergent)
        seen[[length(seen) + 1L]] <<- list(phase = phase, iteration = iteration,
          total = total))), warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }))
  phase <- vapply(seen, `[[`, "", "phase")
  learning <- which(phase == "learning")
  # The refit after each window reports too, theta's triangular map
  # ("mapping") and, where units keep coordinates, its rows ("scoring"), each
  # counted to its own total: after a window of the reanalysis they ran 13
  # hours with nothing said.
  refitting <- which(phase %in% c("scoring", "mapping"))
  expect_gt(length(learning), 3L)
  expect_true("mapping" %in% phase)
  schedule <- sort(c(learning, refitting))
  expect_true(all(schedule < min(which(!phase %in% c("learning", "scoring", "mapping")))))
  expect_true(all(vapply(seen[refitting], function(s) s$iteration <= s$total, TRUE)))
  at <- vapply(seen[learning], `[[`, 0, "iteration")
  total <- vapply(seen[learning], `[[`, 0, "total")
  expect_false(is.unsorted(at))
  expect_equal(unique(total), max(at))
  expect_setequal(unique(phase[-schedule]), c("warmup", "sampling"))
  # And the record says what each window's refit cost.
  expect_true(all(c("refit_secs", "map_secs", "step_min", "step_max",
    "depth_max") %in% names(out$sample$map$windows)))
  # Announced as what it does, and recorded so: the map takes no NUTS warmup
  # of 200, and its chains ran the whole schedule and a final warm-up first.
  expect_true(any(grepl("2 chains of 20 draws.", said, fixed = TRUE)))
  expect_false(any(grepl("200 warmup", said, fixed = TRUE)))
  # On screen the run is the announcement and one line, which every stage and
  # check writes over and the run's end leaves as its summary.
  screen <- strsplit(paste(said, collapse = ""), "\n", fixed = TRUE)[[1L]]
  expect_length(screen, 2L)
  shown <- trimws(strsplit(screen[[2L]], "\r", fixed = TRUE)[[1L]])
  expect_true(all(nchar(shown) <= 100L))
  expect_match(shown[[length(shown)]],
    "^sampling done in .* \\| 2 chains of 20 draws \\| min ESS [0-9]+ \\| R-hat [0-9.]+ \\| div [0-9]+")
  expect_gt(out$sample$warmup, max(at))
  # A warmup written is unused, and said to be: it would only lengthen the
  # first window's step-size tuning, which settles no chain further.
  expect_true(any(grepl("warmup is not used by NUTS through the learnt map", warned,
    fixed = TRUE)))
  expect_lt(max(at), 2000)
})

test_that("NUTS through the learnt map maps the effects the filter cannot integrate", {
  skip_without_julia()
  # A random drift beside the manifest mean: the drift is not affine in the
  # filter, so it stays a coordinate, partially non-centred through the
  # subjects' summaries, while the filter integrates the manifest mean beside
  # it. The parameters' means are read against NUTS's on the layer, which
  # mixes slowly here with nothing learnt and takes four chains of 1,500
  # (`.fixed_nuts_reference(layer = TRUE)`).
  fit <- .map_drift_fixture()
  r <- .map_checked(fit, reference = 1500L)
  expect_gte(r$check$coordinates, length(fit$model_spec$subject_starts))
  expect_lt(r$check$gradient, 1e-5)
  expect_lt(r$check$jacobian, 1e-6)
  expect_identical(r$map$sample$sampler, "nuts")
  expect_length(r$map$sample$effect_mean, length(r$layer$sample$effect_mean))
  expect_lt(r$z, 4)
  expect_lt(r$effects, 0.5)
  # The random drift keeps a coordinate in each unit, so the kept draws read
  # the units' spread and what it moves with, named.
  kept <- r$map$sample$map$kept
  expect_true(is.finite(kept$spread) && kept$spread > 0)
  expect_length(kept$link, 3L)
  expect_true(all(names(kept$link) %in% colnames(r$map$estimate$rawposterior)))
  expect_true(all(abs(kept$link) <= 1))
  # Each unit takes whichever of its summaries and its learnt functions
  # scores higher on the draws (`_jmap_choose_unitfns`), so the choice scores
  # at least as well as either for every unit: the rule, not which units this
  # run's took. The functions read a few combinations of theta's features,
  # chosen on held-out solves, and predict those solves at least as well as
  # their mean does.
  m <- r$map$sample$map
  fn <- m$functions
  expect_false(is.null(fn$score_chosen))
  expect_gt(fn$units, 0)
  expect_lte(fn$taken, fn$units)
  best <- max(fn$score_today, fn$score_functions)
  expect_gte(fn$score_chosen, best - 1e-9 * abs(best))
  expect_lte(fn$combinations, fn$features)
  expect_lte(fn$heldout, 1)
  # The map is refitted from every kept draw so far at 160, 320, 640, ...
  # draws a chain, and a leading stretch drawn under a map that fits poorly
  # (the units' spread at 3 or more) is dropped as warm-up: the rule, not
  # whether this run's stretches fit.
  rl <- m$relearned
  expect_gte(nrow(rl), 1L)
  expect_equal(rl$draws, 160 * 2^(seq_len(nrow(rl)) - 1))
  poor <- !is.na(rl$units_spread) & rl$units_spread >= 3
  lead <- cumprod(poor) == 1
  expect_identical(as.logical(rl$dropped), lead)
  expect_equal(m$relearn_dropped, sum(diff(c(0, rl$draws))[lead]))
  expect_true(all(rl$refit > 0))
  # Each learnt correction can be turned off, and with all three off the map
  # learns none of them and samples the same posterior.
  plain <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method = "sample",
    intoverpop = "none", cores = 1, control = list(chains = 2, draws = 300L,
      processes = FALSE, unitScale = FALSE, unitFunctions = FALSE,
      keepLearning = FALSE))))
  pl <- plain$sample$map
  expect_null(pl$functions)
  expect_null(pl$scale)
  expect_equal(NROW(pl$relearned), 0L)
  expect_lt(.map_z(plain, r$layer), 4)
  expect_error(ctsem:::.ctBackendSampleControl(list(unitFunctions = "no")),
    "control$unitFunctions must be TRUE or FALSE", fixed = TRUE)
  # `map` is NUTS's, and refused with another sampler.
  expect_error(ctFitUncertainty(fit, method = "sample", intoverpop = "none",
    control = list(sampler = "smc", map = FALSE)),
    "control$map says whether NUTS learns its map, and this run samples with control$sampler = 'smc'",
    fixed = TRUE)
  # With `map = FALSE` nothing is learnt at all: NUTS with the metric the fit
  # gives, here the parameters whitened by the Hessian and each subject's
  # drift non-centred by its summary at the estimate. `warmup` is then the
  # chains' own, and the maximum check, which reads the first learning
  # window, is not made. Four chains of 1,500, the length NUTS with nothing
  # learnt needs here (`.fixed_nuts_reference()`): two of 300 ended
  # unconverged at 19 of 22 seeds, with a person's effect mean up to 0.34 sd
  # from the reference's, and 0.56 at the test's seed on some of CI's
  # runners. Four of 1,500 stopped converged at 0.10 to 0.22, in 32 to 80 s
  # (dev1 and dev2, 2026-12-30, three seeds each).
  fixed <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method = "sample",
    intoverpop = "none", cores = 1, control = list(chains = 4, draws = 1500L,
      warmup = 150L, processes = FALSE, map = FALSE, saveEffects = TRUE))))
  fx <- fixed$sample
  expect_identical(fx$sampler, "nuts")
  expect_identical(fx$target, "joint")
  expect_true(fx$map$fixed)
  expect_false(r$map$sample$map$fixed)
  expect_null(fx$map$windows)
  expect_null(fx$map$functions)
  expect_equal(NROW(fx$map$relearned), 0L)
  expect_identical(fx$warmup, 150L)
  expect_null(fx$maximumcheck)
  expect_length(fx$effect_mean, length(r$map$sample$effect_mean))
  expect_lt(.map_z(fixed, r$layer), 4)
  expect_lt(max(abs(fx$effect_mean - r$layer$sample$effect_mean) /
    r$layer$sample$effect_sd), 0.5)
  expect_true(any(grepl("no map learnt", capture.output(print(fx)), fixed = TRUE)))
  # Sampling never uses the Laplace approximation, and 'laplace' is refused by
  # name.
  expect_error(ctFitUncertainty(fit, method = "sample", intoverpop = "laplace"),
    "Sampling does not use the Laplace approximation", fixed = TRUE)
})

test_that("units placed at their modes by name sample the same posterior", {
  skip_without_julia()
  # Every unit of one block at its mode at every evaluation from the start
  # (`placeUnits`): an inner solve for each unit at each gradient, about 12
  # minutes on this fixture where the default map takes half a minute.
  skip_unless_slow("sampling with every unit placed at its mode")
  fit <- .map_drift_fixture()
  ask <- function(...) suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", intoverpop = "none", cores = 1,
    control = list(chains = 2, draws = 300L, processes = FALSE, ...))))
  placed <- ask(placeUnits = TRUE, seed = 3L)
  pm <- placed$sample$map
  expect_true(pm$placed)
  expect_true(all(as.logical(pm$windows$placed)))
  expect_null(pm$functions)
  expect_lt(.map_z(placed, ask(seed = 4L)), 4)
})

test_that("a map that fits poorly says so after learning and at the end, naming parameters", {
  # What the engine hands R once learning ends where its last full window
  # reads the map as fitting poorly (`notice`): the units' spread and what it
  # moves with, where steps split, and the direction the map fits worst along.
  parnames <- c("cint1", "drift_eta1", "popsd_cint1", "mvar")
  learnt <- list(draws = 640L, split = 0.25, split_at = c(2L, 1L, 3L),
    split_shift = c(-1.2, 0.9, 0.1), spread = 4.2, link_at = c(1L, 2L, 3L),
    link = c(0.8, -0.7, 0.1), direction_at = c(2L, 3L, 4L),
    direction = c(1, -0.6, 0.1), direction_value = 25, direction_gradients = 240L)
  said <- testthat::capture_messages(ctsem:::.ctMapFitNotice(parnames)(learnt))
  expect_length(said, 1L)
  expect_match(said, "fits this posterior poorly", fixed = TRUE)
  expect_match(said, "changes with cint1 and drift_eta1.", fixed = TRUE)
  expect_match(said, "moves drift_eta1 and popsd_cint1.", fixed = TRUE)
  expect_false(grepl("mvar", said, fixed = TRUE))
  # Where the units fit, steps splitting alone: nothing said of the units.
  fitting <- utils::modifyList(learnt, list(spread = 1.1))
  said <- testthat::capture_messages(ctsem:::.ctMapFitNotice(parnames)(fitting))
  expect_false(grepl("random effects", said, fixed = TRUE))
  expect_match(said, "moves drift_eta1 and popsd_cint1.", fixed = TRUE)
  # Nothing the engine can hand it makes the notice throw into the engine.
  expect_null(suppressMessages(ctsem:::.ctMapFitNotice(parnames)(list())))

  # At the end: a sample short of its targets where an effective draw cost ten
  # times a normal target's or more says why and names the parameters, in
  # place of the advice to raise the draws; under ten it does not.
  kept <- ctsem:::.ctMapFitReading(learnt[c("draws", "split", "split_at",
    "split_shift", "spread", "link_at", "link")], parnames)
  expect_equal(kept$link, c(cint1 = 0.8, drift_eta1 = -0.7, popsd_cint1 = 0.1))
  text <- ctsem:::.ctMapFitShortText(list(map = list(cost_normal = 40, kept = kept)))
  expect_match(text, "cost 40 times", fixed = TRUE)
  expect_match(text, "changes with cint1 and drift_eta1", fixed = TRUE)
  expect_match(text, "where drift_eta1 is low and cint1 is high", fixed = TRUE)
  expect_match(text, "the map the sampler learnt fits this one poorly", fixed = TRUE)
  # With map = FALSE no map was learnt, and the reason given is that.
  text <- ctsem:::.ctMapFitShortText(list(map = list(cost_normal = 40, kept = kept,
    fixed = TRUE)))
  expect_match(text, "with map = FALSE the sampler does not learn", fixed = TRUE)
  expect_false(grepl("the map the sampler learnt", text, fixed = TRUE))
  expect_null(ctsem:::.ctMapFitShortText(list(map = list(cost_normal = 5, kept = kept))))
  expect_null(ctsem:::.ctMapFitShortText(list(map = NULL)))
  # A normal target's cost: 2^depth - 1 at the depth measured for its size.
  expect_equal(ctsem:::.ctMapNormalCost(10), 2^2.9 - 1)
  expect_equal(ctsem:::.ctMapNormalCost(1e5), 2^5 - 1)
})

# The laplace fixture's model without random effects: a marginal target.
.no_effects_fixture <- function() fit_cached("map fixture: no random effects", {
  model <- laplace_fixture_model()
  model$pars$indvarying <- FALSE
  suppressWarnings(suppressMessages(ctsem::ctFit(laplace_fixture_data(), model,
    backend = "julia", cores = 1, priors = TRUE,
    optimcontrol = list(finishsamples = 20))))
})

test_that("NUTS through the learnt map draws a fit without random effects", {
  skip_without_julia()
  # No random effects: the marginal posterior is the joint's with no effect
  # to draw, and the map takes the filter objective through its Laplace view
  # of none. Read against NUTS with nothing learnt on the same target, at the
  # length it needs there (`.fixed_nuts_reference()`).
  fit <- .no_effects_fixture()
  ask <- function(...) suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", cores = 1,
    control = list(chains = 2, draws = 300L, processes = FALSE, ...))))
  map <- ask()
  expect_identical(map$sample$sampler, "nuts")
  expect_identical(map$sample$target, "marginal")
  expect_equal(ncol(map$estimate$rawposterior), length(fit$estimate$raw))
  reference <- .fixed_nuts_reference(fit)
  expect_lt(.map_z(map, reference), 4)
  # The parameters are all it samples, so its chains may move on a coreset of
  # the subjects (sample_map_coreset.jl, checked on closed forms in the engine
  # suite), and `coreset = FALSE` reaches the engine.
  expect_true(map$sample$coreset)
  expect_true(all(map$sample$chain_coreset_size > 0L))
  expect_equal(map$sample$nunits, length(fit$model_spec$subject_starts))
  expect_lt(map$sample$map$full_gradients, map$sample$map$gradients)
  expect_lt(map$sample$map$learn_full_gradients, map$sample$map$full_gradients)
  full <- ask(coreset = FALSE)
  expect_false(full$sample$coreset)
  expect_equal(full$sample$map$full_gradients, full$sample$map$gradients)
  # `map = FALSE` on the same target: nothing learnt, no maximum check, the
  # warm-up the caller's, and the chains on a coreset too.
  fixed <- suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", cores = 1, control = list(chains = 2, draws = 300L,
      warmup = 150L, map = FALSE, processes = FALSE))))
  expect_identical(fixed$sample$sampler, "nuts")
  expect_identical(fixed$sample$target, "marginal")
  expect_true(fixed$sample$map$fixed)
  expect_false(map$sample$map$fixed)
  expect_identical(fixed$sample$warmup, 150L)
  expect_null(fixed$sample$maximumcheck)
  expect_true(fixed$sample$coreset)
  expect_lt(fixed$sample$map$full_gradients, fixed$sample$map$gradients)
  expect_lt(.map_z(fixed, reference), 4)
})

test_that("the map couples each member to what its subject reads, its own TI values alone", {
  skip_without_julia()
  # Sampled TI predictor values are free parameters, and a subject reads only
  # its own, so a member's score at another subject's values is exactly zero.
  # Coupled to every one of them, each member carried that many zero columns:
  # 2,860 on the reanalysis, where it read 62 and its own (`_jmap_layout`).
  # The change of variables stays exact.
  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = diag(1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix(.2, 1, 1),
    MANIFESTVAR = matrix(.1, 1, 1), MANIFESTMEANS = matrix(0, 1, 1),
    T0VAR = matrix(1, 1, 1), T0MEANS = matrix("t0m", 1, 1), n.TIpred = 1,
    TIpredNames = "group", tipredDefault = FALSE))
  model$pars$indvarying[model$pars$param == "drift"] <- TRUE
  model$pars$group_effect[model$pars$param %in% c("t0m", "drift")] <- TRUE
  set.seed(7)
  n <- 8
  group <- rnorm(n)
  group[c(2, 5, 6)] <- NA
  dat <- data.frame(id = rep(seq_len(n), each = 5),
    time = rep(c(0, .8, 1.7, 2.9, 4.1), n), Y1 = rnorm(5 * n),
    group = rep(group, each = 5))
  spec <- ctsem:::.ctJuliaTIMissingSampled(suppressWarnings(suppressMessages(
    ctFit(dat, model, backend = "julia", intoverpop = "laplace", fit = FALSE))))
  npar <- ctsem:::.ctBackendNpar(spec)
  cells <- spec$ti_missing
  expect_equal(nrow(cells), 3L)
  x <- seq(-.2, .2, length.out = npar)
  x[cells$parameter] <- cells$mu + c(.3, -.4, .5)
  obj <- ctsem:::.ctJuliaObjective(spec)
  ctsem:::.ctJuliaEval(paste(
    "function __jmap_coupling(laplace, x::Vector{Float64})",
    "  CT = ContinuousTimeSEM",
    "  npar = length(x)",
    "  sampler = CT.ctsem_sampler(laplace, npar)",
    "  m, _ = CT._jmap_build(sampler, x, Matrix{Float64}(CT.I, npar, npar); cross=true)",
    "  th = CT._laplace_extend(laplace, x)",
    "  tis = laplace.objective.ti_missing_parameter",
    "  aws = CT._laplace_workspace!(laplace, Float64, length(th))",
    "  ekf = CT._laplace_ekf_workspace!(laplace, Float64)",
    "  g = similar(th)",
    "  zero = true; widths = true",
    "  subject = Int[]; own = Int[]; ownof = Int[]",
    "  for s in CT._jmap_flat(m)",
    "    U = sampler.flat_unit[s]",
    "    i = laplace.units.members[U][sampler.flat_member[s]]",
    "    CT._jmap_score!(g, laplace, i, aws, th, ekf)",
    "    zero &= all(g[setdiff(tis, m.own[s])] .== 0)",
    "    widths &= size(m.G[s], 2) == length(m.R) + length(m.own[s])",
    "    push!(subject, i)",
    "    append!(own, m.own[s]); append!(ownof, fill(i, length(m.own[s])))",
    "  end",
    "  return (R=m.R, P=m.P, zero=zero, widths=widths, subject=subject, own=own,",
    "    ownof=ownof)",
    "end", sep = "\n"))
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main.__jmap_coupling", obj,
    ctsem:::.ctJuliaNumericVector(x)))
  expect_true(r$zero)
  expect_true(r$widths)
  expect_length(r$subject, n)
  # Every subject reads the population parameters outside P; each reads its
  # own cells' values and no other's.
  expect_length(intersect(r$R, cells$parameter), 0L)
  expect_setequal(c(r$R, cells$parameter), setdiff(seq_len(npar), r$P))
  expect_equal(as.integer(sort(r$own)), as.integer(sort(cells$parameter)))
  expect_equal(as.integer(r$ownof[order(r$own)]),
    as.integer(cells$subject[order(cells$parameter)]))
  module <- ctsem:::.ctJuliaModule(spec$project)
  for (tri in c(FALSE, TRUE)) {
    check <- ctsem:::.ctJuliaGet(module$ctsem_sample_map_check(obj,
      ctsem:::.ctJuliaNumericVector(x), tri = tri, scale = tri, fns = tri))
    expect_gt(check$coordinates, 0L)
    expect_lt(check$gradient, 1e-5)
    expect_lt(check$jacobian, 1e-6)
  }
  # Placed at theta (`placed`), each subject's drift at its mode and curvature
  # there, which move with the sampled TI values: exact too, and a point maps
  # back to the latent it came from.
  check <- ctsem:::.ctJuliaGet(module$ctsem_sample_map_check(obj,
    ctsem:::.ctJuliaNumericVector(x), placed = TRUE))
  expect_gt(check$coordinates, 0L)
  expect_lt(check$gradient, 1e-5)
  expect_lt(check$jacobian, 1e-6)
  roundtrip <- ctsem:::.ctJuliaEval(paste(
    "(o, x) -> begin",
    "  C = ContinuousTimeSEM",
    "  npar = length(x)",
    "  sampler = C.ctsem_sampler(o, npar)",
    "  m, _ = C._jmap_build(sampler, collect(Float64, x),",
    "    Matrix{Float64}(C.I, npar, npar); cross = true, placed = true)",
    "  xt = 0.4 .* sin.(1.3 .* (1:sampler.ndim))",
    "  theta, u = C._jmap_point(m, xt)",
    "  maximum(abs, C._jmap_inverse(m, theta, u) .- xt)",
    "end", sep = "\n"))
  expect_lt(as.numeric(roundtrip(obj, ctsem:::.ctJuliaNumericVector(x))), 1e-8)
})

# A member is coupled to theta through the cells its effects reach
# (sample_map_cells.jl). A study's shift on a person's drift written as a
# spread times one value a study is a product of two parameters inside the
# drift's transform, which the members' straight lines in each raw parameter
# follow only near the map's reference. The coupling keeps the change of
# variables exact, and reads each cell's move through its inverse along the
# effects: for `-log1p_exp(a)` that is `-logistic(a_ref) (a - a_ref)`, which
# the tabulated inverse matches where the cell's own move does not.
test_that("the map follows a product of parameters inside a cell", {
  skip_without_julia()
  set.seed(11)
  dat <- do.call(rbind, lapply(1:8, function(id) {
    d <- data.frame(id = id, time = cumsum(rexp(8, 1)), Y1 = cumsum(rnorm(8, 0, .4)))
    d$st1 <- as.numeric(id <= 4)
    d$st2 <- 1 - d$st1
    d
  }))
  model <- suppressWarnings(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "e1", LAMBDA = diag(1),
    DRIFT = matrix("-log1p_exp(dr + sdst * (st1 * z1 + st2 * z2))", 1, 1),
    DIFFUSION = matrix("df|log1p_exp(param)", 1, 1), CINT = matrix(0, 1, 1),
    T0MEANS = matrix(0, 1, 1), MANIFESTMEANS = matrix("mm", 1, 1),
    MANIFESTVAR = matrix("mv", 1, 1), TIpredNames = c("st1", "st2"),
    tipredDefault = FALSE, silent = TRUE,
    PARS = matrix(c("dr|param|TRUE", "sdst|log1p_exp(param)|FALSE", "z1|param|FALSE",
      "z2|param|FALSE"), ncol = 1)))
  spec <- suppressWarnings(suppressMessages(ctFit(dat, model, backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 2)))
  obj <- ctsem:::.ctJuliaObjective(spec)
  module <- ctsem:::.ctJuliaModule(spec$project)
  npar <- ctsem:::.ctBackendNpar(spec)
  set.seed(3)
  x <- ctsem:::.ctJuliaNumericVector(rnorm(npar, 0, .3))
  for (extra in c(FALSE, TRUE)) {
    check <- ctsem:::.ctJuliaGet(module$ctsem_sample_map_check(obj, x, nu = 12L,
      cells = TRUE, tri = extra, scale = extra, fns = extra))
    expect_equal(as.integer(check$cells), 8L)
    expect_lt(check$gradient, 1e-6)
    expect_lt(check$jacobian, 1e-8)
  }
  prod <- which(ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), npar) %in%
    c("sdst", "z1", "z2"))
  expect_length(prod, 3L)
  inverse <- ctsem:::.ctJuliaEval(paste(
    "(o, x, step, prod) -> begin",
    "  C = ContinuousTimeSEM",
    "  npar = length(x)",
    "  s = C.ctsem_sampler(o, npar)",
    "  x = collect(Float64, x)",
    "  m = C._jmap_build(s, x, Matrix{Float64}(C.I, npar, npar); cross = true,",
    "    cells = true)[1]",
    "  theta = copy(x); theta[Int.(prod)] .+= step",
    "  lap = s.laplace",
    "  th = C._laplace_extend(lap, theta)",
    "  w = C._JMapCellWork(lap, length(th))",
    "  err = 0.0; line = 0.0",
    "  for c in m.cells",
    "    c === nothing && continue",
    "    y = zeros(length(c.cells))",
    "    C._jmap_cells_eval!(y, w, lap, c, C._jmap_cells_theta!(zeros(length(th)), c, th))",
    "    for k in eachindex(y)",
    "      aref = log(expm1(-c.gref[k]))",
    "      want = -(log(expm1(-y[k])) - aref) / (1 + exp(-aref))",
    "      err = max(err, abs(first(C._jmap_cell_inverse(c, k, y[k])) - want))",
    "      line = max(line, abs(y[k] - c.gref[k] - want))",
    "    end",
    "  end",
    "  [err, line]",
    "end", sep = "\n"))
  for (step in c(.5, 2)) {
    r <- inverse(obj, x, step, ctsem:::.ctJuliaNumericVector(prod))
    if (!is.numeric(r)) r <- ctsem:::.ctJuliaGet(r)
    expect_lt(r[1], 1e-4)
    expect_gt(r[2], 100 * r[1])
  }
})

test_that("cellCoupling = FALSE reaches the engine, and the default says nothing", {
  skip_without_julia()
  # What the engine is asked for, read at its entry points; what the switch
  # does there is test_sample_map.jl's.
  fit <- .map_drift_fixture()
  invisible(ctsem:::.ctJuliaObjective(fit, layer = TRUE))
  invisible(ctsem:::.ctJuliaObjective(fit))
  target <- ctsem:::.ctBackendSampleTarget(fit$estimate$raw, length(fit$estimate$raw),
    hessian = fit$uncertainty$hessian)
  asked <- NULL
  entry <- function(...) {
    asked <<- list(...)
    base::stop("asked")
  }
  testthat::local_mocked_bindings(.package = "ctsem", .ctJuliaModule =
    function(project = NULL) list(ctsem_sample_map = entry, ctsem_sample_smc = entry))
  ask <- function(...) {
    asked <<- NULL
    expect_error(ctsem:::.ctBackendSampleEngine(fit, target, chains = 1L,
      warmup = 10L, draws = 10L, cores = 1L, saveEffects = FALSE, seed = 1L,
      control = list(...), verbose = 0), "asked", fixed = TRUE)
    asked$cell_coupling
  }
  expect_false(ask(cellCoupling = FALSE))
  expect_false(ask(cellCoupling = FALSE, map = FALSE))
  expect_false(ask(cellCoupling = FALSE, sampler = "smc"))
  # The engine's default is on (`ctsem_sample_map`).
  expect_null(ask())
  expect_null(ask(cellCoupling = TRUE))
})

# A nested unit's conditional precision in the learnt map is built and factored
# on the unit's blocks (`_jmap_unit_blocked`), its root the block elimination's
# `K'`; dense, it was the unit's width squared in storage and cubed a leapfrog
# step. Either root makes the change of variables exact, which the map's own
# check measures, and at one joint point the latent density is the same under
# the dense root (`ctsem_set_map_blocks!(false)`, the oracle).
test_that("a nested unit's map conditional is built and factored on its blocks", {
  skip_without_julia()
  withr::local_options(ctsem.laplace.hybrid = FALSE)
  spec <- suppressMessages(ctFit(.nested_panel_data(), .nested_panel_model("intercepts"),
    backend = "julia", intoverpop = "laplace", fit = FALSE, cores = 2))
  obj <- ctsem:::.ctJuliaObjective(spec, layer = TRUE)
  module <- ctsem:::.ctJuliaModule(spec$project)
  set.seed(7)
  x <- ctsem:::.ctJuliaNumericVector(rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.1))
  check <- ctsem:::.ctJuliaGet(module$ctsem_sample_map_check(obj, x, nu = 20L))
  expect_gt(check$coordinates, 100L)
  expect_lt(check$gradient, 1e-7)
  expect_lt(check$jacobian, 1e-9)
  # The units' common scale and the members' learnt summaries take a nested
  # unit's blocked reverse pass too.
  learnt <- ctsem:::.ctJuliaGet(module$ctsem_sample_map_check(obj, x, nu = 20L,
    scale = TRUE, fns = TRUE))
  expect_lt(learnt$gradient, 1e-6)
  expect_lt(learnt$jacobian, 1e-8)
  matched <- ctsem:::.ctJuliaEval(paste(
    "(o, x) -> begin",
    "  C = ContinuousTimeSEM",
    "  npar = length(x)",
    "  sampler = C.ctsem_sampler(o, npar)",
    "  m, _ = C._jmap_build(sampler, collect(Float64, x),",
    "    Matrix{Float64}(C.I, npar, npar); cross = true)",
    "  d = C.CTSEMJointMapDensity(m, Threads.Atomic{Int}(0))",
    "  xt = 0.4 .* sin.(1.3 .* (1:sampler.ndim))",
    "  prev = C.ctsem_set_map_blocks!(true)",
    "  try",
    "    theta, u = C._jmap_point(m, xt)",
    "    v1 = d(zeros(sampler.ndim), xt)",
    "    back = C._jmap_inverse(m, theta, u)",
    "    C.ctsem_set_map_blocks!(false)",
    "    v2 = d(zeros(sampler.ndim), C._jmap_inverse(m, theta, u))",
    "    [v1, v2, maximum(abs.(back .- xt))]",
    "  finally",
    "    C.ctsem_set_map_blocks!(prev)",
    "  end",
    "end", sep = "\n"))
  r <- as.numeric(matched(obj, x))
  expect_equal(r[1], r[2], tolerance = 1e-12)
  expect_lt(r[3], 1e-12)
})

test_that("a learning window's chains share one step and split it where it is too long", {
  skip_without_julia()
  # Each chain of a window settles a step and all then draw at the median of
  # them (`_jmap_window_chains`). A step far too long for a standard normal
  # diverges at every transition under plain NUTS and never moves, as one chain
  # of the reanalysis did for 140 of a window's 160 draws; split (WALNUTS) it
  # moves at the same step.
  ctsem:::.ctJuliaEval(paste(
    "function __window_probe(walnuts::Bool)",
    "  CT = ContinuousTimeSEM",
    "  d = 20",
    "  ld = (g, x) -> (g .= .-x; -sum(abs2, x) / 2)",
    "  metric = CT._metric_from_covariances([1:d], [Matrix{Float64}(CT.I, d, d)])",
    "  previous = CT.ctsem_set_walnuts!(walnuts)",
    "  try",
    "    r = CT._run_chain(ld, zeros(d), metric, CT.Random.Xoshiro(3), 0, 80, 10, 0.8,",
    "      1000.0, 1.0, false, nothing; init_eps=20.0)",
    "    w, settled = CT._jmap_window_chains(4, false, 11, zeros(d), metric, 25, 40,",
    "      10, 0.8, 1000.0, 1.0, false, nothing, c -> ld; init_eps=0.5)",
    "    moved = sum(r.draws[:, t] != r.draws[:, t - 1] for t in 2:80)",
    "    return (divergent=sum(r.divergent), moved=moved, stepsize=r.stepsize,",
    "      steps=[c.stepsize for c in w], settled=settled,",
    "      draws=[size(c.draws, 2) for c in w])",
    "  finally",
    "    CT.ctsem_set_walnuts!(previous.on; delta=previous.delta,",
    "      halvings=previous.halvings)",
    "  end",
    "end", sep = "\n"))
  probe <- function(walnuts)
    ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main.__window_probe", walnuts))
  plain <- probe(FALSE)
  expect_lt(plain$moved, 5L)
  expect_gt(plain$divergent, 70L)
  split <- probe(TRUE)
  expect_gt(split$moved, 50L)
  expect_equal(split$divergent, 0L)
  expect_equal(split$stepsize, 20)
  expect_length(unique(split$settled), 4L)
  expect_equal(split$steps, rep(stats::median(split$settled), 4L))
  expect_equal(as.integer(split$draws), rep(40L, 4L))

  # The learning line follows every chain: chain 1 alone fell silent once it
  # finished a window ahead of the others. Its count is the chains' mean
  # position, its log density the furthest-behind chain's, its divergences
  # every chain's.
  ctsem:::.ctJuliaEval(paste(
    "function __learn_report()",
    "  CT = ContinuousTimeSEM",
    "  seen = []",
    "  r = CT._JMapLearnReport(CT.CTSEMProgress(false),",
    "    CT.CTSEMCallback((a...) -> push!(seen, a); every=0.0), 100, 2)",
    "  r.offset = 20",
    "  CT._jmap_learn_window!(r, 10)",
    "  CT._JMapChainWatch(r, 1)(\"sampling\", 30, 40, -5.0, 2)",
    "  CT._JMapChainWatch(r, 2)(\"warmup\", 4, 10, -9.0, 1)",
    "  a = seen[end]",
    "  return (phase=a[1], at=a[2], total=a[3], logp=a[4], div=a[5], n=length(seen))",
    "end", sep = "\n"))
  lr <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main.__learn_report"))
  expect_identical(lr$phase, "learning")
  expect_equal(lr$at, ((20 + 10 + 30) + (20 + 4)) %/% 2)
  expect_equal(lr$total, 100)
  expect_equal(lr$logp, -9)
  expect_equal(lr$div, 3)
  expect_equal(lr$n, 2L)

  # The kept draws' line follows every chain too (`_ChainsReport`): chain 1
  # alone reported, and `sampling done` printed when it ended while a second
  # chain of the affect pilot sampled for 14 more hours. The line is the chain
  # the run waits on, with `details` the others' counts beside it, and the
  # chains' end does not end it: the run goes on writing over it.
  ctsem:::.ctJuliaEval(paste(
    "function __chains_report()",
    "  CT = ContinuousTimeSEM",
    "  lines = String[]; kinds = String[]; seen = []",
    "  line = CT.CTSEMSampleLine(true; overwrite=true, details=true,",
    "    sink=(t, k) -> (push!(lines, t); push!(kinds, k)))",
    "  line.total = 100; line.draws = 40",
    "  r = CT._ChainsReport(line, 2, 10, 20; callback=(a...) -> push!(seen, a))",
    "  r.reporter.every = 0.0; r.callback.every = 0.0",
    "  h1 = CT._chain_handle(r, 1); h2 = CT._chain_handle(r, 2)",
    "  CT._chain_begin!(h1, true); CT._chain_begin!(h2, true)",
    "  for i in 1:10; CT._chain_report!(h1, true, i, -1.0; eps=0.1, depth=3.0); end",
    "  CT._chain_begin!(h1, false)",
    "  for i in 1:20; CT._chain_report!(h1, false, i, -1.0; depth=3.0, divergent=1); end",
    "  CT._chain_end!(h1)",
    "  CT._chain_report!(h2, true, 5, -7.0; eps=0.01, depth=9.0, divergent=2)",
    "  mid = lines[end]; midcb = collect(seen[end])",
    "  CT._chain_begin!(h2, false)",
    "  CT._chain_report!(h2, false, 4, -6.0; depth=8.0)",
    "  late = lines[end]; latecb = collect(seen[end])",
    "  for i in 5:20; CT._chain_report!(h2, false, i, -6.0; depth=8.0); end",
    "  CT._chain_end!(h2)",
    "  CT._chains_done!(r)",
    "  return (mid=mid, midcb=midcb, late=late, latecb=latecb, kinds=unique(kinds),",
    "    last=collect(seen[end]))",
    "end", sep = "\n"))
  cr <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main.__chains_report"))
  # Chain 1 has ended and chain 2 is in its warm-up: the line is chain 2's.
  expect_match(cr$mid, "warmup +5/10")
  expect_match(cr$mid, "logp +-7.00")
  expect_match(cr$mid, "depth +9.0")
  expect_match(cr$mid, "chains 10+20 5", fixed = TRUE)
  expect_equal(cr$midcb[[1]], "warmup")
  expect_equal(cr$midcb[[2]], 5L)
  expect_equal(cr$midcb[[5]], 2L)
  # In its draws, counted on from the run's 40, divergences are both chains'
  # (chain 1's one, chain 2's none).
  expect_match(cr$late, "sampling +44/100")
  expect_match(cr$late, "div 1 ")
  expect_match(cr$late, "chains 20 4", fixed = TRUE)
  expect_equal(cr$latecb[[1]], "sampling")
  # Every one of them wrote over the last.
  expect_identical(as.character(cr$kinds), "update")
  expect_equal(cr$last[[1]], "sampling")
  expect_equal(cr$last[[2]], 20L)
})

test_that("theta's triangular map is the same fitted on the pool, and says how far it is", {
  skip_without_julia()
  # Its components depend on the draws alone, so the window-end refit fits
  # them on the pool (`_jmap_tri_fit(parallel = true)`); on the reanalysis
  # 2,868 of them were fitted one after another with nothing said.
  fit <- .sample_fixture()
  obj <- ctsem:::.ctJuliaObjective(fit)
  ctsem:::.ctJuliaEval(paste(
    "function __tri_pool(laplace)",
    "  CT = ContinuousTimeSEM",
    "  CT._laplace_ensure_pool!(laplace)",
    "  rng = CT.Random.Xoshiro(11)",
    "  U = randn(rng, 9, 240)",
    "  U[4, :] .+= 0.8 .* tanh.(U[1, :]) .+ 0.3 .* U[2, :] .^ 2",
    "  U[7, :] .*= exp.(0.4 .* U[3, :])",
    "  seen = Int[]",
    "  a = CT._jmap_tri_fit(U)",
    "  b = CT._jmap_tri_fit(U; parallel=true, progress=(d, n) -> push!(seen, d))",
    "  same = all(getfield(a, f) == getfield(b, f) for f in fieldnames(typeof(a)))",
    "  return (same=same, last=isempty(seen) ? 0 : seen[end], parents=length(a.parents[4]))",
    "end", sep = "\n"))
  r <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main.__tri_pool", obj))
  expect_true(r$same)
  expect_equal(r$last, 9L)
  expect_gt(r$parents, 0L)
})

# The maximum check (R/ctBackendMaximumCheck.R) on the random-drift fixture,
# whose units keep a coordinate each.
.maximum_fixture <- function() fit_cached("map fixture: random drift", {
  model <- laplace_fixture_model()
  model$pars$indvarying[model$pars$matrix == "DRIFT"] <- TRUE
  suppressWarnings(suppressMessages(ctsem::ctFit(laplace_fixture_data(), model,
    backend = "julia", cores = 1, intoverpop = "laplace", priors = TRUE,
    optimcontrol = list(finishsamples = 20))))
})

test_that("the maximum check reads the map's first window, climbs only past its bar, and leaves the draws as they were", {
  skip_without_julia()
  fit <- .maximum_fixture()
  ask <- function(...) suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", intoverpop = "none", cores = 1, ...,
    control = list(chains = 2, draws = 60L, minESS = 0, processes = FALSE))))
  on <- ask()
  off <- ask(checks = c("randomeffects", "intervals"))
  # This fixture's posterior is centred at the estimate (its mean 8.6 of a
  # bar of 27.9 away), but its sds are 1.5 to 4.6 times the Hessian's, most
  # along the ridge between the initial and manifest means, which the chains
  # cross slowly, so a window's chain mean is near one draw. In the Hessian's
  # metric alone it passed the bar in 23 runs of 80; against the window's own
  # spread too, in none, the largest 26.1 (seeds 1-80, Julia 1.13.3, dev2).
  # Which chains pass depends on the seed and the platform's last bits, so
  # the test reads the check's rule, never whether this run's chains passed.
  mc <- on$sample$maximumcheck
  expect_identical(on$sample$sampler, "nuts")
  expect_length(mc$distance, 2L)
  expect_true(all(is.finite(mc$distance)))
  expect_equal(mc$bar, stats::qchisq(0.999, length(fit$estimate$raw)))
  expect_identical(mc$flagged, mc$distance > mc$bar)
  # A climb only from a chain past the bar, and nothing higher where the
  # estimate is the maximum.
  expect_identical(mc$climbed, any(mc$flagged))
  expect_false(mc$higher)
  expect_null(off$sample$maximumcheck)
  expect_output(print(on$sample), "higher maximum than the estimate: none found", fixed = TRUE)
  expect_output(print(off$sample), "higher maximum than the estimate: not made: checks",
    fixed = TRUE)
  # Climbed or not, the run went on from the window it was read at, to the
  # draws of a run that was not read.
  expect_equal(on$estimate$rawposterior, off$estimate$rawposterior)
  expect_identical(on$sample$draws, off$sample$draws)
  expect_error(ctFitUncertainty(fit, method = "sample", checks = "maxima"),
    "'maximum'", fixed = TRUE)
})

test_that("the maximum check reads a chain's mean against the wider of the Hessian's normal and the window's spread", {
  skip_without_julia()
  ctsem:::.ctJuliaEval(paste0("_ctsem_test_window_distances(X, k, spread) = ",
    "ContinuousTimeSEM._jmap_window_distances(",
    "[X[:, (c - 1) * div(size(X, 2), k) .+ (1:div(size(X, 2), k))] for c in 1:k], collect(Bool, spread))"))
  distances <- function(chains, spread = rep(TRUE, length(chains))) as.numeric(
    ctsem:::.ctBackendJuliaValue(ctsem:::.ctJuliaCall("_ctsem_test_window_distances",
      do.call(cbind, chains), length(chains), spread)))
  # Each mean against the within-chain covariance of the chains whose spread
  # counts, pooled, its eigenvalues floored at the Hessian's (the identity in
  # these whitened coordinates).
  reference <- function(chains, spread = rep(TRUE, length(chains))) {
    S <- Reduce(`+`, lapply(chains[spread], function(W) stats::cov(t(W)))) / sum(spread)
    e <- eigen(S, symmetric = TRUE)
    vapply(chains, function(W) {
      z <- crossprod(e$vectors, rowMeans(W))
      sum(z^2 / pmax(e$values, 1))
    }, 0)
  }
  hessian <- function(chains) vapply(chains, function(W) sum(rowMeans(W)^2), 0)
  set.seed(4)
  npar <- 5L
  n <- 40L
  narrow <- function(first = 0) {
    W <- matrix(stats::rnorm(npar * n, 0, 0.3), npar)
    W[1, ] <- W[1, ] + first
    W
  }
  # Wide along the first coordinate (sd 4) and 5 out along it: far less than
  # its 25 in the Hessian's metric.
  wide <- narrow()
  wide[1, ] <- stats::rnorm(n, 5, 4)
  still <- narrow()
  d <- distances(list(wide, still))
  expect_equal(d, reference(list(wide, still)), tolerance = 1e-10)
  expect_lt(d[1], hessian(list(wide, still))[1] / 3)
  # Narrower than the Hessian's normal everywhere: its metric, whole.
  away <- narrow(5)
  expect_equal(distances(list(away, still)), hessian(list(away, still)), tolerance = 1e-10)
  # Chains apart from each other, each narrow: the spread between them does
  # not count, so each that left is as far as the Hessian's metric says.
  apart <- list(narrow(5), narrow(-5))
  expect_equal(distances(apart), hessian(apart), tolerance = 1e-10)
  # A chain whose spread is not counted (one that stopped) widens nothing.
  expect_equal(distances(list(away, wide), c(TRUE, FALSE)),
    hessian(list(away, wide)), tolerance = 1e-10)
})

test_that("the maximum check climbs from where the chains are centred, and says what it found", {
  skip_without_julia()
  fit <- .maximum_fixture()
  npar <- length(fit$estimate$raw)
  # An estimate that is not the maximum, with the maximum's Hessian: moved
  # along the widest direction to four times the bar, about twice the bar in
  # log posterior below the maximum.
  margin <- ctsem:::.ctMaximumMargin
  bar <- ctsem:::.ctMaximumBar(npar)
  moved <- fit
  e <- eigen(as.matrix(fit$estimate$cov), symmetric = TRUE)
  # eigen() gives a direction up to its sign, and the sign follows the
  # machine's linear algebra: two of three julia-tests runs on 2026-12-26 had
  # it turned, and moved the estimate to the maximum's other side. The largest
  # entry is made positive, the side those two runs were on (dev1, dev3 and
  # Windows give it negative): from there the check's point has a raw
  # parameter that gains 9.84 pulled back, which the run of no iterations
  # below is not to go on from.
  widest <- e$vectors[, 1]
  widest <- sign(widest[which.max(abs(widest))]) * widest
  step <- sqrt(4 * bar * e$values[1]) * widest
  moved$estimate$raw <- fit$estimate$raw + step
  muffled <- function(expr) {
    warned <- character()
    value <- suppressMessages(withCallingHandlers(expr, warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }))
    list(value = value, warned = warned)
  }
  # A sample from it: the chains go to where the posterior is, so their first
  # window's means are far from the moved estimate. Whether a mean is past
  # the bar against the window's own spread is that run's: a chain still on
  # its way spreads along its path. Both of two chains passed in 20 seeds on
  # Windows (the nearer at 35 of 27.9, Julia 1.13.3) and not on AVX2 Linux at
  # juliaFit 584554d9, where asserting that they pass failed. So this run is
  # read for the rule, and the climb below from centres given to it.
  run <- muffled(ctFitUncertainty(moved, method = "sample", intoverpop = "none",
    cores = 1, control = list(chains = 2, draws = 40L, minESS = 0, processes = FALSE)))
  far <- run$value
  seen <- far$sample$maximumcheck
  expect_length(seen$distance, 2L)
  expect_equal(seen$bar, bar)
  expect_identical(seen$flagged, seen$distance > seen$bar)
  expect_identical(seen$climbed, any(seen$flagged))
  if (seen$climbed) expect_identical(seen$higher, seen$gain > margin)
  expect_identical(any(grepl("not the highest maximum", run$warned, fixed = TRUE)),
    seen$higher)
  # The sample itself does not depend on where the estimate was.
  expect_true(all(is.finite(far$estimate$rawposterior)))

  # The climb, from centres given to it, past the bar in the moved estimate's
  # metric: a point further from the maximum than the moved estimate is, on
  # the maximum's other side, which starts below the moved estimate and has
  # to climb; and the maximum itself, which is above it before any step.
  S <- as.matrix(fit$estimate$cov)
  centres <- cbind(fit$estimate$raw - 1.25 * step, fit$estimate$raw)
  distance <- apply(centres - moved$estimate$raw, 2, function(d) sum(d * solve(S, d)))
  expect_true(all(distance > bar))
  centre <- function(at) list(bar = bar, distance = distance[at],
    flagged = distance[at] > bar, means = centres[, at, drop = FALSE],
    draws = 40L, secs = 0, gradients = 0)
  along <- function(point) sum((point - fit$estimate$raw) * solve(S, step)) /
    sum(step * solve(S, step))
  climb <- muffled(ctsem:::.ctBackendMaximumCheck(moved, centre(1L), cores = 1,
    progress = FALSE))
  mc <- climb$value
  expect_true(mc$climbed)
  expect_lt(mc$start_values, mc$reference)
  expect_gt(mc$iterations, 0L)
  expect_true(mc$higher)
  expect_gt(mc$gain, margin)
  expect_length(mc$raw, npar)
  expect_true(any(grepl("not the highest maximum", climb$warned, fixed = TRUE)))
  # It stops once past the margin, nearer the maximum than it started.
  expect_lt(abs(along(mc$raw)), 1.25)
  # A start already past the margin is the point, with no climb, and ends the
  # search: the other start is not climbed.
  both <- muffled(ctsem:::.ctBackendMaximumCheck(moved, centre(1:2), cores = 1,
    progress = FALSE))$value
  expect_true(both$higher)
  expect_equal(both$raw, centres[, 2L])
  expect_identical(both$iterations, c(0L, 0L))
  expect_gt(both$start_values[2L], both$reference + margin)
  # The climb started on the estimate's covariance, and says when it passed.
  expect_true(mc$metric)
  expect_true(all(mc$passed[mc$iterations > 0] >= 1L))
  # Its end is read by a search there, and the maxima that search ended on
  # come back with the point, a column a unit's mode.
  climbed <- mc$iterations > 0
  expect_true(all(is.finite(mc$end_values[climbed])))
  expect_true(all(is.finite(mc$climb_values[climbed])))
  expect_equal(mc$value, max(mc$end_values, na.rm = TRUE))
  expect_gte(length(mc$modes$units), 1L)
  expect_true(all(mc$modes$units >= 1L))
  expect_equal(ncol(mc$modes$values), length(mc$modes$units))
  expect_true(all(is.finite(mc$modes$values[1L, ])))
  # A run from the point with those modes among its first search's starts
  # begins at the value the check read there. A run of no iterations stays
  # there: it is not resumed from the better point its end-of-run probe
  # measures (`.ctJuliaOptimise()`), as it once was, to another point and a
  # value 9.84 above the check's.
  begun <- suppressWarnings(suppressMessages(ctsem:::.ctJuliaOptimise(
    moved$model_spec, mc$raw, optimcontrol = list(estonly = TRUE),
    cores = 1, maxiter = 0L, resume = mc$modes)))
  expect_equal(as.numeric(begun$minimizer), mc$raw)
  expect_equal(as.numeric(begun$maximum_loglik), mc$value, tolerance = 1e-6)
  expect_identical(as.integer(begun$stall_escapes), 0L)
  # Asked to finish, it climbs every start to its own end and keeps each end:
  # what a sampled fit's check does before the fit is made again from the
  # highest.
  ended <- suppressWarnings(ctsem:::.ctBackendMaximumCheck(moved, centre(1:2),
    cores = 1, progress = FALSE, finish = TRUE))
  expect_true(ended$higher)
  expect_equal(dim(ended$ends), c(npar, 2L))
  expect_true(all(is.finite(ended$ends)))
  expect_true(all(ended$passed >= 1L))
  expect_true(all(ended$end_values > ended$reference + margin))
  expect_equal(ended$value, max(ended$end_values))
  expect_gte(ended$value, mc$value - 1e-6)
  # Each end is far nearer the maximum than the moved estimate is, along the
  # direction it was moved (0 at the maximum, 1 at the moved estimate, in the
  # Hessian's metric). Across the other directions an end lies where the
  # climb's own rule stopped it: the posterior is up to 4.6 times wider than
  # the Hessian's normal, most along the ridge between the initial and
  # manifest means.
  expect_lt(max(abs(apply(ended$ends, 2, along))), 0.5)
})

test_that("the maximum check is of the parameters where missing TI predictor values are sampled", {
  skip_without_julia()
  # A predictor of a random drift and of the manifest mean, missing for two
  # subjects: the fit integrates their values with the units, and the sample
  # draws them beside the parameters.
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    n.TIpred = 1, TIpredNames = "x", tipredDefault = FALSE)))
  on <- model$pars$matrix %in% c("DRIFT", "MANIFESTMEANS")
  model$pars$indvarying <- on
  model$pars$x_effect <- on
  data <- laplace_fixture_data()
  set.seed(8)
  data$x <- stats::rnorm(12)[data$id]
  data$x[data$id %in% c(3, 8)] <- NA
  # Without the fit's own checks, which nothing here reads.
  fit <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    cores = 1, priors = TRUE, optimcontrol = list(finishsamples = 20, checks = FALSE))))
  npar <- length(fit$estimate$raw)
  bar <- stats::qchisq(0.999, npar)

  # The default sampler makes the check, read here for its rule, as the fit
  # without missing values is above.
  seen <- NULL
  real <- ctsem:::.ctBackendMaximumCheck
  testthat::local_mocked_bindings(.package = "ctsem",
    .ctBackendMaximumCheck = function(fit, centre, ...) {
      seen <<- centre
      real(fit, centre, ...)
    })
  s <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method = "sample",
    cores = 1, control = list(chains = 2, draws = 40L, minESS = 0))))
  expect_equal(ncol(s$estimate$rawposterior), npar + 2L)
  mc <- s$sample$maximumcheck
  expect_null(s$sample$nomaximumcheck)
  expect_length(mc$distance, 2L)
  expect_true(all(is.finite(mc$distance)))
  expect_equal(mc$bar, bar)
  expect_identical(mc$flagged, mc$distance > mc$bar)
  expect_identical(mc$climbed, any(mc$flagged))

  # The distance is the parameters', in their covariance with the values
  # integrated out: never past what the Hessian alone gives them, since the
  # window's own spread only widens it.
  placed <- ctsem:::.ctJuliaTIMissingSampleFit(fit)
  cov <- solve(-placed$uncertainty$hessian)
  own <- seq_len(npar)
  apart <- function(point) {
    d <- point[own] - placed$estimate$raw[own]
    sum(d * solve(cov[own, own], d))
  }
  expect_equal(dim(seen$means), c(npar + 2L, 2L))
  expect_true(all(mc$distance <= apply(seen$means, 2, apart) * (1 + 1e-6)))
  at <- placed$estimate$raw + sqrt(diag(cov)) * rep_len(c(1, -2, 0.5), npar + 2L)
  read <- ctsem:::.ctJuliaEval(paste("(o, centre, cov, theta) -> begin",
    "C = ContinuousTimeSEM",
    "m = C._jmap_build(C.ctsem_sampler(o, length(centre)),",
    "  collect(Float64, centre), collect(Float64, cov); cross = true, cells = true)[1]",
    "p = C._jmap_parameters(m)",
    "[p, sum(abs2, C._jmap_theta_inverse(m, collect(Float64, theta))[1:p])]",
    "end", sep = "\n"))
  whitened <- as.numeric(ctsem:::.ctBackendJuliaValue(read(
    ctsem:::.ctJuliaObjective(placed), ctsem:::.ctJuliaNumericVector(placed$estimate$raw),
    ctsem:::.ctJuliaPut(cov), ctsem:::.ctJuliaNumericVector(at))))
  expect_equal(whitened, c(npar, apart(at)), tolerance = 1e-6)

  # The climb is of the fit's own objective, which integrates the values. An
  # estimate moved from the maximum, and one centre given to the check, at
  # the maximum, with values no objective would take: the point comes back
  # without them, worth what the fit's objective is worth there.
  e <- eigen(cov[own, own], symmetric = TRUE)
  moved <- placed
  moved$estimate$raw[own] <- moved$estimate$raw[own] +
    sqrt(4 * bar * e$values[1]) * e$vectors[, 1]
  climb <- suppressWarnings(suppressMessages(real(moved, list(bar = bar,
    distance = 4 * bar, flagged = TRUE, draws = 40L, secs = 0, gradients = 0,
    means = matrix(c(fit$estimate$raw, 50, -50))), cores = 1, progress = FALSE)))
  expect_true(climb$higher)
  expect_equal(climb$raw, as.numeric(fit$estimate$raw))
  expect_equal(climb$start_values, ctsem:::.ctMaximumHeldValue(fit, 1L),
    tolerance = 1e-6)
})

test_that("a sample without a maximum check says why", {
  unmade <- ctsem:::.ctMaximumCheckUnmade
  expect_null(unmade(TRUE, "nuts"))
  expect_match(unmade(FALSE, "nuts"), "'maximum'", fixed = TRUE)
  expect_match(unmade(TRUE, "fitmap"), "map = FALSE", fixed = TRUE)
  expect_match(unmade(TRUE, "smc"), "tempered SMC", fixed = TRUE)
  expect_match(unmade(TRUE, "start"), "optimize = FALSE", fixed = TRUE)
  expect_match(unmade(TRUE, "nuts", processes = TRUE), "worker processes", fixed = TRUE)
  expect_match(unmade(TRUE, "nuts", hessian = FALSE), "no Hessian", fixed = TRUE)
  expect_match(unmade(TRUE, "nuts", atestimate = FALSE), "away from the estimate",
    fixed = TRUE)
  # The line print() gives it, beside what a check that was made found.
  said <- ctsem:::.ctMaximumCheckText
  expect_identical(said(list(nomaximumcheck = "a reason")), "not made: a reason")
  expect_identical(said(list(maximumcheck = list(higher = FALSE))), "none found")
  expect_match(said(list(maximumcheck = list(higher = TRUE, gain = 3.25))), "3.25",
    fixed = TRUE)
  # A sample made before the reason was kept.
  expect_null(said(list()))
})

test_that("ctFit(sample = TRUE) fits again from a higher point before it samples", {
  skip_without_julia()
  # The check's verdict is put in its place, once: a higher point a little
  # from the placement's estimate. The fit is then made again from that
  # point, and the second check is the real one.
  model <- laplace_fixture_model()
  model$pars$indvarying[model$pars$matrix == "DRIFT"] <- TRUE
  real <- ctsem:::.ctBackendMaximumCheck
  calls <- 0L
  stops <- logical()
  testthat::local_mocked_bindings(.package = "ctsem",
    .ctBackendMaximumCheck = function(fit, centre, ..., stop = FALSE) {
      calls <<- calls + 1L
      stops <<- c(stops, isTRUE(stop))
      # With a mode for its first unit, as a climb's record has them for
      # every unit: the fit made again takes it to its first search.
      if (calls == 1L) base::stop(ctsem:::.ctMaximumCondition(list(higher = TRUE,
        gain = 5, raw = as.numeric(fit$estimate$raw) + 0.01,
        modes = list(units = 1L, values = matrix(0, 1L, 1L)))))
      real(fit, centre, ..., stop = stop)
    })
  said <- testthat::capture_messages(fit <- suppressWarnings(ctFit(
    laplace_fixture_data(), model, backend = "julia", cores = 1, sample = TRUE,
    priors = TRUE, sampleControl = list(chains = 2, draws = 40L, minESS = 0))))
  expect_identical(calls, 2L)
  expect_identical(stops, c(TRUE, TRUE))
  expect_identical(fit$sample$maximumcheck$rounds, 1L)
  # The second check is the real one, on a fixture whose estimate is its
  # maximum: whether its chains pass the bar is the seed's (the test above),
  # and a climb from them finds nothing higher.
  mc <- fit$sample$maximumcheck
  expect_identical(mc$climbed, any(mc$flagged))
  expect_false(mc$higher)
  expect_true(any(grepl("Fitting again from there before sampling", said, fixed = TRUE)))
  expect_true(all(is.finite(fit$estimate$rawposterior)))
})

test_that("optimize = FALSE samples from the starting values, with nothing fitted first", {
  skip_without_julia()
  # Beside the same model sampled from its fit: a random drift, whose effects
  # are coordinates of the chains, and an intercept the filter integrates.
  fit <- .map_drift_fixture()
  # `sample` left out, as in scripts from 3.11.1.
  run <- function(...) ctFit(laplace_fixture_data(), fit$modelbase,
    backend = "julia", cores = 1, optimize = FALSE, ...)
  warned <- testthat::capture_warnings(direct <- suppressMessages(run(
    sampleControl = list(chains = 2, saveEffects = TRUE))))
  expect_length(grep("sample=TRUE with optimize=TRUE is recommended", warned,
    fixed = TRUE), 1L)
  d <- direct$sample
  expect_s3_class(direct, "ctJuliaFit")
  expect_true(d$map$fromstart)
  expect_identical(d$sampler, "nuts")
  # Half of `iter`, Stan's split, and nothing of a fit that was not made.
  expect_identical(d$warmup, 500L)
  expect_null(direct$optim)
  expect_null(direct$uncertainty$hessian)
  expect_null(d[["maximumcheck"]])
  expect_match(d[["nomaximumcheck"]], "optimize = FALSE", fixed = TRUE)
  expect_true(any(grepl("from the starting values", capture.output(print(d)),
    fixed = TRUE)))
  expect_identical(direct$args$resolved$optimize, FALSE)
  expect_identical(direct$args$resolved[["sample"]], TRUE)
  # The same posterior.
  placed <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method = "sample",
    cores = 1, control = list(chains = 2))))
  expect_lt(.map_z(direct, placed), 4)
  expect_lt(max(abs(d$effect_mean - placed$sample$effect_mean) /
    placed$sample$effect_sd), 0.5)
  # What reads a sampled fit reads this one.
  expect_false(is.null(summary(direct)$popmeans))
  expect_true(all(is.finite(ctSubjectPars(direct))))

  # Tempered SMC starts from a fit's normal.
  expect_error(suppressMessages(run(sampleControl = list(sampler = "smc"))),
    "Use sample = TRUE with optimize = TRUE", fixed = TRUE)
  # Where the chains start: `inits` as given, with no mesh to choose and no
  # other start tried.
  inits <- as.numeric(fit$estimate$raw) + 0.3
  at <- ctsem:::.ctJuliaFitAtStart(fit$model_spec, laplace_fixture_data(),
    fit$modelbase, inits = inits, cores = 1L, optimcontrol = list(), verbose = 0,
    priors = TRUE, intoverpop = "none", gradient = "auto")
  expect_equal(at$estimate$raw, inits)
  # A warmup too short for Stan's windows says so.
  expect_message(suppressWarnings(run(sampleControl = list(chains = 1,
    warmup = 60L, draws = 20L, minESS = 0))), "too short to learn")
})

test_that("a sampler or setting that was removed is refused by name", {
  skip_without_julia()
  # SAEM's kernel as a sampler, and the `placement` it started from, were
  # removed on 2026-12-16: every chain starts around the fit's estimate.
  expect_error(ctFitUncertainty(.no_effects_fixture(), method = "sample",
    control = list(sampler = "saem")),
    "control$sampler must be 'nuts' or 'smc'", fixed = TRUE)
  expect_error(ctFitUncertainty(.sample_fixture(), method = "sample",
    control = list(placement = "fit")),
    "placement (every chain starts around the fit's estimate; drop it)", fixed = TRUE)
  # One default on every target, and the name it replaced refused with it.
  fit <- .sample_fixture()
  expect_identical(ctsem:::.ctBackendSamplerName(NULL), "nuts")
  expect_error(ctFitUncertainty(fit, method = "sample",
    control = list(sampler = "map")), "control$sampler = 'map' is now 'nuts'",
    fixed = TRUE)
  expect_error(ctFitUncertainty(fit, method = "sample",
    control = list(sampler = "hmc")), "'nuts' or 'smc'", fixed = TRUE)
})

test_that("a setting the sampler that runs does not read is said to be unused", {
  # NUTS learns its map but with `map = FALSE`.
  kernel <- ctsem:::.ctSampleKernel
  expect_identical(kernel("nuts"), "nuts")
  expect_identical(kernel("smc"), "smc")
  expect_identical(kernel("nuts", map = FALSE), "fitmap")
  expect_identical(kernel("nuts", map = TRUE), "nuts")
  # With no fit to build a map from there is none to learn or to keep.
  expect_identical(kernel("nuts", fromstart = TRUE), "start")
  expect_identical(kernel("nuts", map = FALSE, fromstart = TRUE), "start")
  # It is NUTS's, refused with another sampler whichever way it is set.
  mapsetting <- ctsem:::.ctSampleMapSetting
  expect_true(mapsetting(list(), "smc"))
  expect_false(mapsetting(list(map = FALSE), "nuts"))
  expect_error(mapsetting(list(map = TRUE), "smc"),
    "control$map says whether NUTS learns its map", fixed = TRUE)
  expect_error(mapsetting(list(map = "no"), "nuts"),
    "control$map must be TRUE or FALSE", fixed = TRUE)
  # The settings a caller wrote, as ctFit(sample = TRUE) reads them before
  # it folds its own resolved ones into the control.
  given <- ctsem:::.ctSampleSettingsGiven
  expect_identical(given(list()), character(0))
  # Those every sampler reads are never reported.
  expect_identical(given(list(draws = 10, chains = 2, seed = 1)), character(0))
  expect_setequal(given(list(stepsize = 0.1, warmup = 50, chains = NULL,
    coreset = FALSE, minESS = 100)), c("warmup", "stepsize", "coreset"))
  # Every kernel has a label, and every reader named is a kernel.
  readers <- ctsem:::.CT_SAMPLE_SETTING_READERS
  labels <- ctsem:::.CT_SAMPLE_KERNEL_LABELS
  expect_true(all(unlist(readers) %in% names(labels)))
  expect_true(all(ctsem:::.CT_SAMPLE_SWITCHES %in% names(readers)))
  expect_true(all(names(readers) %in% ctsem:::.CT_SAMPLE_CONTROL_NAMES))
  # A setting the sampler that runs does not read is said to be unused, and
  # one it reads is not: the warmup under SMC and under the learnt map.
  unused <- ctsem:::.ctSampleSettingsUnused
  expect_warning(unused(list(), "smc", c("warmup", "stepsize")),
    "warmup, stepsize are not used by tempered SMC", fixed = TRUE)
  expect_warning(unused(list(warmup = 100), "nuts"),
    "warmup is not used by NUTS through the learnt map", fixed = TRUE)
  expect_no_warning(unused(list(adapt_metric = TRUE,
    chains = 2, warmup = 100, stepsize = 0.1), "fitmap"))
  expect_no_warning(unused(list(chains = 2, stepsize = 0.1, unitScale = FALSE,
    placeUnits = TRUE, map = TRUE), "nuts"))
  # SMC's kept draws are NUTS's, so the chain count and R-hat target are its
  # settings too, as they are every sampler's.
  expect_no_warning(unused(list(draws = 400, particles = 40, chains = 2,
    rhatTarget = 1.05, unitScale = TRUE), "smc"))
  # A coreset where the parameters are all that is sampled, and the settings
  # that were ignored without a word: a coreset where more than they is drawn,
  # a particle count under NUTS, and the metric's adaptation under the learnt
  # map, whose warm-ups are too short for it.
  for (k in c("nuts", "fitmap", "smc")) {
    expect_no_warning(unused(list(coreset = TRUE), k))
    expect_warning(unused(list(coreset = TRUE), k, parametersonly = FALSE),
      "coreset is not used by", fixed = TRUE)
    expect_no_warning(unused(list(coreset = FALSE), k, parametersonly = FALSE))
  }
  expect_warning(unused(list(particles = 100), "nuts"),
    "particles is not used by NUTS through the learnt map", fixed = TRUE)
  expect_warning(unused(list(adapt_metric = TRUE), "nuts"),
    "adapt_metric is not used by NUTS through the learnt map", fixed = TRUE)
  expect_warning(unused(list(processes = TRUE), "smc"),
    "processes is not used by tempered SMC", fixed = TRUE)
  # With nothing learnt the warm-up and the metric's adaptation are read, and
  # the parts that are learnt are not there to turn on.
  expect_no_warning(unused(list(warmup = 300, adapt_metric = TRUE,
    placeUnits = TRUE, map = FALSE), "fitmap"))
  expect_warning(unused(list(keepLearning = TRUE, unitScale = TRUE), "fitmap"),
    "unitScale, keepLearning are not used by NUTS without a learnt map (map = FALSE)",
    fixed = TRUE)
  # From the starting values the warm-up learns the metric, and no map is there
  # for the rest to act on.
  expect_no_warning(unused(list(warmup = 300, adapt_metric = FALSE,
    init_scale = 1, processes = TRUE, map = FALSE), "start"))
  expect_warning(unused(list(coreset = TRUE, unitScale = TRUE, map = TRUE), "start"),
    "coreset, map, unitScale are not used by NUTS from the starting values",
    fixed = TRUE)
  # A switch written FALSE where the sampler has nothing for it to turn on
  # asks for what happens anyway. These were errors for the map's switches.
  expect_no_warning(unused(list(coreset = FALSE, adapt_metric = FALSE,
    processes = FALSE, keepLearning = FALSE, unitFunctions = FALSE,
    map = FALSE), "fitmap", parametersonly = FALSE))
  expect_no_warning(unused(list(adapt_metric = FALSE, processes = FALSE,
    placeUnits = FALSE), "smc"))
  # A setting added by a caller of the sampler is not one its user wrote.
  expect_no_warning(unused(list(warmup = 100), "smc", given = character(0)))
})

test_that("tempered SMC of the parameters alone hands over to NUTS's chains, and reports as they do", {
  skip_without_julia()
  fit <- .no_effects_fixture()
  npar <- length(fit$estimate$raw)
  # control$sampler = 'smc' (`ctsem_sample_smc`, checked on closed forms in
  # the engine suite): particles carried from the check's normal to the
  # posterior, then the chains asked for through the map from them. What is
  # left for here is the assembly, the record, and agreement with NUTS on the
  # same posterior.
  ask <- function(fit, ...) suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", cores = 1, control = list(processes = FALSE, seed = 2L, ...))))
  smc <- ask(fit, sampler = "smc", particles = 40, chains = 2, draws = 400)
  d <- smc$sample
  expect_identical(d$sampler, "smc")
  expect_identical(d$target, "marginal")
  expect_identical(d$nparticles, 40L)
  expect_gte(d$nstages, 1L)
  expect_equal(utils::tail(d$stage_beta, 1), 1)
  expect_identical(d$chains, 2L)
  expect_equal(dim(smc$estimate$rawposterior), c(d$chains * d$draws, npar))
  expect_true(all(is.finite(smc$estimate$rawposterior)))
  # Judged by R-hat as NUTS's chains are.
  expect_equal(d$rhat_target, 1.01)
  expect_true(all(is.finite(d$rhat)))
  expect_true(all(is.finite(summary(smc)$popmeans$Rhat)))
  expect_false(is.null(d$map))
  expect_output(print(d), "2 chains x [0-9]+ draws of NUTS through the map")
  expect_output(print(d), "not made: tempered SMC does not make it", fixed = TRUE)
  # No random effect, so no coordinate beside the parameters.
  expect_equal(d$smc_joint$coordinates, 0)
  # Against NUTS through the map from the fit's estimate. Fixed-metric NUTS at
  # two chains of 400 was no reference here: over six seeds its smallest
  # effective size was 4 to 72, and its means stood 0.14 to 0.28 sd from four
  # chains of 4,000, where SMC's stood 0.12 to 0.27 (dev2, 2026-12-16).
  nuts <- ask(fit, chains = 2, draws = 300)$estimate$rawposterior
  expect_lt(max(abs(colMeans(smc$estimate$rawposterior) - colMeans(nuts)) /
    apply(nuts, 2, stats::sd)), 0.5)
  # A fit whose one effect the filter integrates: the joint posterior, its
  # parameters drawn and its effects reported, as NUTS reports them.
  joint <- .sample_fixture()
  expect_false(ctsem:::.ctSampleDrawsEffects(joint))
  integrated <- ask(joint, sampler = "smc", particles = 40, chains = 2, draws = 100)
  reference <- ask(joint, chains = 2, draws = 100)
  expect_identical(integrated$sample$target, "joint")
  expect_equal(ncol(integrated$estimate$rawposterior), length(joint$estimate$raw))
  expect_equal(integrated$sample$smc_joint$coordinates, 0)
  expect_identical(names(integrated$sample$effect_mean),
    names(reference$sample$effect_mean))
  expect_lt(max(abs(integrated$sample$effect_mean - reference$sample$effect_mean) /
    reference$sample$effect_sd), 0.5)
  # The coreset its moves and its chains take is a choice of speed.
  full <- ask(joint, sampler = "smc", particles = 40, chains = 2, draws = 100,
    coreset = FALSE)
  expect_false(isTRUE(full$sample$coreset))
})

test_that("tempered SMC samples the joint posterior through the same assembly", {
  skip_without_julia()
  # The random drift stays a coordinate in each unit, so the particles carry
  # the effects (sample_smc_joint.jl, checked on closed forms in the engine
  # suite), and at the posterior hand over to NUTS's chains through the map.
  # What is left for here is the call, the record and agreement with NUTS
  # through the map on the same joint posterior.
  fit <- .map_drift_fixture()
  expect_true(ctsem:::.ctSampleDrawsEffects(fit))
  npar <- length(fit$estimate$raw)
  ask <- function(...) suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", intoverpop = "none", cores = 1,
    control = list(processes = FALSE, seed = 2L, ...))))
  smc <- ask(sampler = "smc", particles = 60, chains = 2, draws = 300)
  d <- smc$sample
  expect_identical(d$sampler, "smc")
  expect_identical(d$target, "joint")
  expect_equal(utils::tail(d$stage_beta, 1), 1)
  # The chains asked for, judged by R-hat as NUTS's are.
  expect_equal(d$chains, 2L)
  expect_true(all(is.finite(d$rhat)))
  expect_false(is.null(d$map))
  expect_equal(ncol(smc$estimate$rawposterior), npar)
  expect_true(all(is.finite(smc$estimate$rawposterior)))
  j <- d$smc_joint
  expect_gte(j$coordinates, length(fit$model_spec$subject_starts))
  expect_equal(j$tempering, j$density + j$build + j$refit_rows)
  expect_equal(j$gradients, j$tempering + j$kept)
  nuts <- ask(chains = 2, draws = 300)
  expect_length(d$effect_mean, length(nuts$sample$effect_mean))
  expect_lt(.map_z(smc, nuts), 4)
  expect_lt(max(abs(d$effect_mean - nuts$sample$effect_mean) /
    nuts$sample$effect_sd), 0.5)
  # A setting it does not read is said to be unused, before anything runs: the
  # call stops at the warning here.
  said <- tryCatch(suppressMessages(ctFitUncertainty(fit, method = "sample",
    intoverpop = "none", cores = 1, control = list(sampler = "smc",
      warmup = 100))), warning = conditionMessage)
  expect_identical(said, paste("warmup is not used by tempered SMC, the sampler",
    "for this fit."))
})

test_that("a sampled fit keeps the exact Hessian it was built from", {
  skip_without_julia()
  fit <- .sample_fixture()
  npar <- length(fit$estimate$raw)

  # The sampler asks the engine for the exact Hessian at the Laplace estimate,
  # and it is not only the metric's starting point: it is what the fit carries
  # as `uncertainty$hessian` and what the identifiability report reads. The
  # call site used to hand `.ctBackendHessian()` an unclassed list, which the
  # objective lookup rejects, so the request errored before the engine saw it
  # -- and because that failure is caught and warned about, every sampled fit
  # said the engine could not differentiate its gradient and then carried no
  # Hessian at all. The warning is asserted against because it is the only
  # thing that was ever visible.
  # Collected rather than `expect_no_warning`d, because a 40-draw chain warns
  # about its own R-hat and effective sample size and those are expected here.
  warnings <- character()
  sampled <- withCallingHandlers(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 1,
      control = list(chains = 1, draws = 40))),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("could not differentiate", warnings)))

  hessian <- sampled$uncertainty$hessian
  expect_true(is.matrix(hessian))
  expect_equal(dim(hessian), c(npar, npar))
  expect_true(all(is.finite(hessian)))
  # Exact rather than differenced, so the two triangles agree exactly.
  expect_identical(hessian, t(hessian))

  # And the identifiability report is the Hessian's, not the empty one that a
  # NULL silently produces.
  expect_false(is.null(sampled$identifiability))
  expect_true(is.finite(sampled$identifiability$condition))
})

test_that("a marginal target's sample starts from the normal check, made where the fit has none", {
  skip_without_julia()
  fit <- .sample_fixture()
  expect_false(is.null(fit$uncertainty$details$normalcheck))
  # A default fit's check measures no centre, which 'hessian' does not read.
  expect_null(fit$uncertainty$details$normalcheck$centre)
  fit$uncertainty$details$normalcheck$centre <- as.numeric(fit$estimate$raw)
  # A fit that has its check keeps it, gaining only DAIS's normal where the
  # check named directions and the fit has no posterior covariance of its own;
  # one without gets 'checked''s; one whose climb took a jump in keeps its
  # Hessian.
  kept <- ctsem:::.ctBackendSampleCheck(fit)
  expect_identical(kept$uncertainty$details$normalcheck,
    fit$uncertainty$details$normalcheck)
  added <- setdiff(names(kept$uncertainty$details), names(fit$uncertainty$details))
  expect_true(all(added %in% "dais"))
  # A check that names a direction and has a centre is kept, and DAIS is
  # made for the metric from that centre, as 'checked' would have made it.
  named <- fit
  named$uncertainty$details[c("importance_sampling", "dais")] <- NULL
  named$uncertainty$details$normalcheck$directions <-
    diag(length(fit$estimate$raw))[, 1L, drop = FALSE]
  named$uncertainty$details$normalcheck$widths <- 1.5
  named$uncertainty$details$normalcheck$centre <- as.numeric(fit$estimate$raw)
  set.seed(2)
  daised <- ctsem:::.ctBackendSampleCheck(named)
  expect_identical(daised$uncertainty$details$normalcheck,
    named$uncertainty$details$normalcheck)
  expect_identical(ctsem:::.ctBackendMetricSource(daised), "dais")
  # A default fit's check measures no centre; where it names a direction,
  # which DAIS would start from the centre, the check is made again with one.
  centreless <- named
  centreless$uncertainty$details$normalcheck$centre <- NULL
  set.seed(3)
  remade <- ctsem:::.ctBackendSampleCheck(centreless)$uncertainty$details$normalcheck
  expect_length(remade$centre, length(fit$estimate$raw))
  expect_gt(remade$centredraws, 0)
  bare <- fit
  bare$uncertainty$details$normalcheck <- NULL
  set.seed(1)
  made <- ctsem:::.ctBackendSampleCheck(bare)$uncertainty$details$normalcheck
  expect_true(all(c("directions", "widths", "centre") %in% names(made)))
  expect_gt(made$draws, 0)
  jumped <- bare
  jumped$laplace$jump <- list(units = 1L)
  expect_identical(ctsem:::.ctBackendSampleCheck(jumped), jumped)

  # Asked for on the marginal target, not on the joint one, whose engine
  # builds its own population block.
  asked <- list()
  testthat::local_mocked_bindings(
    .ctBackendSampleCheck = function(fit, cores = 1L, verbose = 0, seed = NULL) {
      asked[[length(asked) + 1L]] <<- cores
      fit
    },
    .ctBackendSampleRun = function(fit, target, ...) stop("no sampling here"))
  for (f in list(.no_effects_fixture(), bare)) expect_error(ctFitUncertainty(f,
    "sample", cores = 1), "no sampling here")
  expect_length(asked, 1L)
})

test_that("processes = TRUE reproduces the in-process draws to numerical noise", {
  skip_without_julia()
  fit <- .sample_fixture()

  # `.ctBackendSampleProcesses`'s own comment: `seed + k - 1` makes each
  # worker draw the stream the in-process chain would have used, so with
  # `warmup = 0` -- the first kept draw sitting as near the shared start as
  # the sampler ever gets -- the two routes should agree to numerical noise,
  # not bit for bit: measured there at 6.2e-10 on the first draw. A normal
  # warmup lets NUTS's chaos carry the difference to order 1 within a few
  # dozen transitions, which is why this stays at `warmup = 0`.
  #
  # `map = FALSE`, whose chains each draw from their own stream. NUTS through
  # the learnt map learns one map from all of its chains, so a worker's
  # chains, learning their own, are not the in-session ones.
  #
  # Four chains on two workers, two to a block, so a block's second chain has
  # to find its stream from the block's seed. `minESS = 0`: every chain draws
  # exactly the count asked for, so the two routes draw the same chains whole.
  run <- function(processes, minESS) suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 2,
      control = list(map = FALSE, chains = 4, warmup = 0, draws = 3,
        seed = 777, processes = processes, minESS = minESS))))
  inprocess <- run(FALSE, 0)
  viaprocess <- run(TRUE, 0)

  expect_false(isTRUE(inprocess$sample$processes))
  # If the workers could not be used -- in particular, a `future` worker
  # cannot load an uninstalled development tree, so this is the expected
  # outcome under `devtools::load_all()` -- sampling silently falls back to
  # the in-process path, and comparing that fallback against itself would
  # trivially "pass" without checking anything. Skip rather than pass
  # silently; an installed library, as `R CMD check` uses, takes the branch
  # this test is for.
  skip_if_not(isTRUE(viaprocess$sample$processes),
    "processes = TRUE fell back to in-process sampling in this session")

  expect_identical(viaprocess$sample$draws, inprocess$sample$draws)
  expect_equal(dim(viaprocess$estimate$rawposterior),
    dim(inprocess$estimate$rawposterior))
  expect_equal(viaprocess$estimate$rawposterior,
    inprocess$estimate$rawposterior, tolerance = 1e-6)

  # With the default effective-size target, which three draws cannot meet, the
  # run is extended to its budget: in one session every chain by the same
  # amount, across the workers by amounts in proportion to each worker's
  # speed, so the chains may end at different lengths. Every draw is kept --
  # the pool once cut every chain to the shortest -- and each chain's first
  # batch is still the in-session chain's.
  targeted <- run(TRUE, 200)
  inprocessTargeted <- run(FALSE, 200)
  expect_gt(inprocessTargeted$sample$draws, 3L)
  skip_if_not(isTRUE(targeted$sample$processes),
    "processes = TRUE fell back to in-process sampling in this session")
  lengths <- ctsem:::.ctSampleChainDraws(targeted$sample)
  expect_length(lengths, 4L)
  expect_identical(sum(lengths), nrow(targeted$estimate$rawposterior))
  expect_true(all(lengths > 3L))
  first <- function(f) {
    L <- ctsem:::.ctSampleChainDraws(f$sample)
    starts <- cumsum(c(0L, L[-length(L)]))
    f$estimate$rawposterior[as.vector(outer(1:3, starts, "+")), , drop = FALSE]
  }
  expect_equal(first(targeted), first(inprocessTargeted), tolerance = 1e-6)
  expect_length(targeted$sample$rhat, ncol(targeted$estimate$rawposterior))
  expect_true(all(is.finite(targeted$sample$ess)))
})

test_that("intoverpop alone says what is sampled", {
  route <- ctsem:::.ctBackendSampleRoute
  # The joint posterior over parameters and random effects, the effects the
  # filter integrates exactly integrated, whatever integral the fit optimised
  # with; a fit made with intoverpop = 'augmented' keeps its filter's
  # marginal. Before 2026-10-07 a separate `target` said the same thing a
  # second way, and until 2026-12-15 a Laplace route the caller named was
  # sampled as the Laplace marginal.
  expect_identical(route("laplace"), "none")
  expect_identical(route("none"), "none")
  expect_identical(route("augmented"), "augmented")
  # ctFitUncertainty's intoverpop overrides, in the same words, within what
  # the fit's specification can carry, and 'laplace' is refused by name.
  expect_identical(route("laplace", override = "none"), "none")
  expect_identical(route("laplace", override = "auto"), "none")
  expect_identical(route("augmented", override = "auto"), "augmented")
  expect_error(route("laplace", override = "laplace"),
    "Sampling does not use the Laplace approximation", fixed = TRUE)
  expect_error(route("augmented", override = "none"), "Refit with intoverpop = 'none'",
    fixed = TRUE)
  expect_error(route("laplace", override = "augmented"), "needs a fit made with",
    fixed = TRUE)
  expect_error(route("laplace", override = "joint"), "'auto', 'none' or 'augmented'",
    fixed = TRUE)
  # The retired name, and ctFit's own argument given a second time, are refused
  # by name rather than accepted beside intoverpop.
  expect_error(ctsem:::.ctBackendSampleCheckControl(list(target = "joint")),
    "intoverpop says what is sampled", fixed = TRUE)
  expect_error(ctsem:::.ctBackendSampleCheckControl(list(intoverpop = "none"),
    listname = "sampleControl"), "ctFit()'s own intoverpop", fixed = TRUE)
  expect_null(ctsem:::.ctBackendSampleCheckControl(list(intoverpop = "none")))
})

test_that("ctFit(sample = TRUE) samples the joint posterior and refuses intoverpop = 'laplace'", {
  skip_without_julia()
  data <- laplace_fixture_data()
  prep <- function(model, ...) suppressWarnings(suppressMessages(ctFit(data, model,
    backend = "julia", cores = 1, sample = TRUE, fit = FALSE, ...)))
  route <- function(x) ctsem:::.ctBackendIntOverPop(ctsem:::.ctBackendSpec(x))
  # 'auto' samples the joint posterior, whether the filter integrates every
  # effect (a random manifest mean) or not (a random drift).
  expect_identical(route(prep(laplace_fixture_model())), "none")
  drift <- laplace_fixture_model()
  drift$pars$indvarying <- drift$pars$matrix == "DRIFT"
  approx <- prep(drift)
  expect_identical(route(approx), "none")
  expect_identical(approx$args$resolved$intoverpop, "none")
  # TRUE resolves to the Laplace route, which is sampled as the joint and
  # recorded so; 'laplace' by name is refused before anything is prepared.
  expect_identical(prep(drift, intoverpop = TRUE)$args$resolved$intoverpop, "none")
  expect_error(prep(drift, intoverpop = "laplace"),
    "Sampling does not use the Laplace approximation", fixed = TRUE)
})

test_that("ctFit(sample = TRUE) samples through the learnt map in worker processes", {
  skip_without_julia()
  # Each worker builds the joint objective and learns its own map for its own
  # chain. This is the ctFit() entry.
  fit <- suppressWarnings(suppressMessages(ctFit(laplace_fixture_data(),
    laplace_fixture_model(), backend = "julia", cores = 2,
    priors = TRUE, sample = TRUE,
    sampleControl = list(chains = 2, draws = 30, minESS = 0, processes = TRUE))))
  expect_identical(fit$sample$target, "joint")
  expect_identical(fit$sample$sampler, "nuts")
  expect_identical(fit$args$resolved$intoverpop, "none")
  expect_identical(ncol(fit$estimate$rawposterior), length(fit$estimate$raw))
  expect_true(all(is.finite(fit$estimate$rawposterior)))
  skip_if_not(isTRUE(fit$sample$processes),
    "processes = TRUE fell back to in-process sampling in this session")
  # A chain from each worker, each to the count asked for.
  expect_identical(nrow(fit$estimate$rawposterior), 60L)
})

test_that("sampling workers start Julia at their share of the cores", {
  skip_without_julia()
  skip_if_not(ctsem:::.ctBackendCanWarm(), "future is not installed")
  fit <- .sample_fixture()
  # A Julia session's thread count is fixed when it starts. Workers were warmed
  # at one thread whatever a chain later asked for, so processes mode at 16
  # cores and four chains ran on four (bigre: 352 s against 106 s for the same
  # chains as threads in one session, dev1), and nothing noticed.
  nthreads <- function(handles) {
    skip_if(ctsem:::.ctBackendWarmWait(handles) < 1L,
      "no worker could be warmed in this session")
    future::value(future::future(as.integer(utils::getFromNamespace(
      ".ctJuliaEval", "ctsem")("Threads.nthreads()")), seed = TRUE))
  }
  on.exit(ctsem:::.ctBackendWarmStop(NULL), add = TRUE)
  expect_equal(nthreads(ctsem:::.ctBackendWarmWorkers(fit, workers = 2L,
    threads = 2L)), 2L)
  # A pool warmed at another width is replaced, not reused.
  expect_equal(nthreads(ctsem:::.ctBackendWarmWorkers(fit, workers = 2L,
    threads = 1L)), 1L)
})

test_that("chains in worker processes stop together, by the run's rule", {
  skip_without_julia()
  fit <- .sample_fixture()
  npar <- length(fit$estimate$raw)
  # Workers that stopped on their own share of the target returned chains of
  # different lengths, and the pool cut them all to the shortest: 230 of 930,
  # 1365, 230 and 696 draws on one run (dev2, 2026-10-07), below the target.
  # Now a worker judges nothing and the parent decides every batch.
  wc <- ctsem:::.ctBackendWorkerControl(list(minESS = 400, meanESS = 800,
    maxDraws = 50L, chains = 4L))
  expect_identical(wc$minESS, 0)
  expect_null(wc$meanESS)
  expect_null(wc$maxDraws)
  expect_identical(wc$chains, 4L)
  # A run without a target has nothing to decide.
  expect_null(ctsem:::.ctBackendChainCoordinator(fit,
    ctsem:::.ctBackendSampleControl(list(minESS = 0)), list(first = 20L), 4L, 2L))

  settings <- ctsem:::.ctBackendSampleControl(list(minESS = 1000))
  budget <- ctsem:::.ctBackendSampleBudget(100L, 4L, settings)
  first <- as.integer(budget$first)
  co <- ctsem:::.ctBackendChainCoordinator(fit, settings, budget, chains = 4L,
    workers = 2L)
  on.exit(co$close(), add = TRUE)
  set.seed(3)
  # A worker's batch as `.ctBackendChainCoordinate()` writes it: two chains
  # each, the first worker's running twice as fast as the second's.
  batch <- function(rate = 1) list(draws = matrix(stats::rnorm(npar * 2L * first), npar),
    total = first, nchains = 2L, rate = rate)
  verdict <- function(r, w = 1L) file.path(co$dir, sprintf("verdict_w%d_r%d.rds", w, r))
  # One worker of two has written its batch: nothing is decided yet.
  # Each tick is called outside the expectation: it acts, and an expectation
  # may evaluate its argument more than once.
  saveRDS(batch(2), file.path(co$dir, "w1_r1.rds"))
  said <- co$tick(c(FALSE, FALSE))
  expect_null(said)
  expect_false(file.exists(verdict(1L)))
  # Both have: every chain is judged at once, and every chain is asked for the
  # same number more -- 400 independent draws are well short of ESS 1000.
  saveRDS(batch(), file.path(co$dir, "w2_r1.rds"))
  said <- co$tick(c(FALSE, FALSE))
  expect_match(said, "^min ESS [0-9]+ \\| R-hat [0-9.]+$")
  wanted <- readRDS(verdict(1L))
  expect_gt(wanted, 0L)
  # Shared by speed: the faster worker's chains are asked for twice as many,
  # so both finish the round together.
  expect_equal(wanted / readRDS(verdict(1L, 2L)), 2, tolerance = 0.05)
  expect_identical(ctsem:::.ctBackendShareDraws(600L, c(2, 1), c(2L, 2L)),
    c(200L, 100L))
  expect_identical(ctsem:::.ctBackendShareDraws(600L, c(NA, 1), c(2L, 2L)),
    c(150L, 150L))
  expect_identical(ctsem:::.ctBackendWorkerThreads(6L, 4L), c(2L, 2L, 1L, 1L))
  expect_identical(ctsem:::.ctBackendWorkerThreads(16L, 4L), rep(4L, 4L))
  expect_identical(ctsem:::.ctBackendWorkerThreads(2L, 4L), rep(1L, 4L))
  # A worker's half writes its batch and returns the parent's answer.
  answered <- ctsem:::.ctBackendChainCoordinate(co$dir, 1L)(batch()$draws, first)
  expect_identical(answered, wanted)
  # A worker that ended without writing stops the others rather than leaving
  # them waiting on a batch that is never coming.
  saveRDS(batch(), file.path(co$dir, "w1_r2.rds"))
  said <- co$tick(c(FALSE, TRUE))
  expect_null(said)
  expect_identical(readRDS(verdict(2L)), 0L)
  expect_identical(readRDS(verdict(2L, 2L)), 0L)
  # And a worker still waiting when the parent finishes is released.
  co$close()
  answered <- ctsem:::.ctBackendChainCoordinate(co$dir, 2L)(batch()$draws, first)
  expect_identical(answered, 0L)
})

test_that("chains sampled at once in this session keep to their own streams, whatever the pool holds", {
  skip_without_julia()
  fit <- .sample_fixture()
  # With one thread there is no second worker to put a chain on, and nothing
  # here can fail.
  skip_if(!isTRUE(ctsem:::.ctBackendSessionThreads() >= 2L),
    "the julia session has a single thread")

  # An evaluation outside any `cores` ceiling spreads over every thread and
  # leaves the worker pool at full width, its workers idle -- where a fit's
  # random-effect check once left it too. In-process chains share one
  # objective, so a chain runner that handed the second chain to an idle
  # worker had two chains writing the same workspaces at once, and the draws
  # came out order-1 different from the same seeds.
  invisible(ctFitObjective(fit))
  # `map = FALSE`, whose chains each draw from their own stream; NUTS's chains
  # through the learnt map share the map they learn, so the second of two is
  # no run's only chain.
  draws <- function(chains, seed) suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 2,
      control = list(map = FALSE, chains = chains, warmup = 0, draws = 3,
        seed = seed, processes = FALSE, minESS = 0))))$estimate$rawposterior
  both <- draws(2L, 777L)
  # Chain `c` of a run seeded `s` draws the stream `s + c`, so the second
  # chain of the pair is the only chain of a run seeded 778.
  expect_equal(both, rbind(draws(1L, 777L), draws(1L, 778L)),
    tolerance = 1e-6)
})

test_that("ctFitUncertainty(fit, 'sample') refuses what it cannot sample", {
  skip_without_julia()
  expect_error(ctFitUncertainty(list(), method = "sample"),
    "backend='julia'")

  # A stan fit is refused by name, pointing at its own sampling entry point
  # rather than at a julia-only error about model structure.
  expect_error(ctFitUncertainty(ctstantestfit, method = "sample"),
    "backend='stan'.*sample.*TRUE")

  # The augmented route has no separate posterior over the random effects --
  # they are carried in the state, integrated by the filter -- so the joint
  # target is refused by name. The marginal is not: it is the same augmented
  # marginal `ctFit(sample=TRUE, intoverpop='augmented')` already samples, and
  # `uncertainty = 'sample'` reaches it by the same route.
  set.seed(4)
  data <- do.call(rbind, lapply(1:8, function(i)
    data.frame(id = i, time = 0:4, Y1 = cumsum(stats::rnorm(5)) * 0.5)))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1))))
  # With priors: without them this posterior is improper, and its sample of
  # 20 draws ran most trees to the depth limit (37 s against 2 s on dev2).
  augmented <- suppressWarnings(suppressMessages(ctFit(data, model,
    backend = "julia", cores = 1, optimcontrol = list(estonly = TRUE),
    intoverpop = "augmented", priors = TRUE)))
  expect_error(ctFitUncertainty(augmented, method = "sample", intoverpop = "none"), "made with intoverpop = 'augmented'",
    fixed = TRUE)

  marginal <- suppressWarnings(suppressMessages(ctFitUncertainty(augmented,
    method = "sample", cores = 1,
    control = list(chains = 1, draws = 20))))
  expect_s3_class(marginal, "ctJuliaFit")
  expect_false(is.null(marginal$sample))
  expect_null(marginal$sample$effects)
})

test_that("ctOptimUncertainty() refuses a sampled julia fit instead of silently discarding its posterior", {
  skip_without_julia()
  # ctOptimUncertainty()'s whole premise is a point estimate plus curvature.
  # Before this guard, handing it a sampled fit treated fit$estimate$raw (the
  # posterior mean here, not a mode) as that point estimate and overwrote
  # fit$estimate$rawposterior -- the real draws -- with fresh Gaussian draws
  # built from the curvature there. Wrong in a way nothing downstream would
  # notice, since the replacement is the same shape and a plausible size; see
  # review/J7-sampled-fit-support.md.
  #
  # Called by its 3.11.1 name deliberately, since this test is also what
  # confirms that name still means exactly what it did once it became a thin
  # wrapper over ctFitUncertainty().
  fit <- .sample_fixture()
  sampled <- suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 1,
      control = list(chains = 2, draws = 40))))
  expect_false(is.null(sampled$sample))
  before <- sampled$estimate$rawposterior

  err <- tryCatch({
    ctOptimUncertainty(sampled, uncertainty = "hessian", finishsamples = 20, cores = 1)
    NA_character_
  }, error = function(e) conditionMessage(e))
  expect_false(is.na(err))
  expect_match(err, "sampled", fixed = TRUE)
  expect_match(err, "rawposterior", fixed = TRUE)

  # The refusal happens before anything is touched.
  expect_identical(sampled$estimate$rawposterior, before)

  # The Laplace fit this was sampled from is a genuinely optimized fit
  # (fit$sample is NULL there) -- unaffected by the new check, still works.
  expect_false(is.null(fit$estimate$raw))
  out <- ctOptimUncertainty(fit, uncertainty = "hessian", finishsamples = 20, cores = 1)
  expect_s3_class(out, "ctJuliaFit")
})

# ---------------------------------------------------------------------------
# Convergence diagnostics, reported the way the stan backend reports them.
#
# The case behind these: a julia sampling run on intensive-longitudinal data
# returned in five minutes with two chains 384,000 log units apart and a
# parameter whose true value is -0.5 estimated at 29.1. Nothing a reader would
# meet said so -- `summary()` had `mean`, `sd` and quantiles where a `ctStanFit`
# has `n_eff` and `Rhat` too, and the fit-time warnings are gone the moment a
# script wraps its call in `suppressWarnings()`, which every batch script does.
#
# The detection itself is tested on constructed draws rather than on a fit,
# because a test that has to make a real sampler fail on cue is a flaky test.
# The fit tests below check that the columns arrive, on the right scale, and
# only for a genuine sample.

test_that("split R-hat and effective size separate agreeing chains from disagreeing ones", {
  set.seed(11)
  # 2 chains x 400 draws, stacked chain-major, which is the layout
  # `estimate$rawposterior` carries.
  healthy <- cbind(a = stats::rnorm(800), b = stats::rnorm(800))
  good <- ctsem:::.ctBackendDrawDiagnostics(healthy, chains = 2L)
  expect_equal(rownames(good), c("a", "b"))
  expect_true(all(good$Rhat < 1.01))
  expect_true(all(good$n_eff > 100))

  # The failure this exists for: chain 2 somewhere else entirely.
  broken <- healthy
  broken[401:800, "a"] <- broken[401:800, "a"] + 5000
  bad <- ctsem:::.ctBackendDrawDiagnostics(broken, chains = 2L)
  expect_gt(bad["a", "Rhat"], 1.01)
  expect_lt(bad["a", "n_eff"], 10)
  # And it is the parameter that moved, not both.
  expect_lt(bad["b", "Rhat"], 1.01)

  # Nothing to diagnose is NULL rather than a number: an optimised fit's draws
  # come from a covariance fitted at the mode and have no chains at all.
  expect_null(ctsem:::.ctBackendDrawDiagnostics(healthy, chains = NULL))
  expect_null(ctsem:::.ctBackendDrawDiagnostics(healthy[1:3, , drop = FALSE], chains = 1L))
})

test_that("the summary's opening line says whether the chains agreed", {
  set.seed(12)
  healthy <- cbind(a = stats::rnorm(800), b = stats::rnorm(800))
  broken <- healthy
  broken[401:800, "a"] <- broken[401:800, "a"] + 5000

  note <- function(values, divergent = 0L) {
    fit <- list(estimate = list(rawposterior = values),
      sample = list(chains = 2L, draws = 400L, divergent = divergent))
    sections <- list(popmeans = ctsem:::.ctBackendSampleSummary(
      list(draws = values), chains = 2L))
    ctsem:::.ctBackendSampleNote(fit, sections, 2L)
  }

  good <- note(healthy)
  expect_match(good, "2 chains x 400 draws")
  expect_match(good, "The chains converged: worst R-hat", fixed = TRUE)
  expect_false(grepl("have not converged", good, fixed = TRUE))

  bad <- note(broken)
  expect_match(bad, "have not converged", fixed = TRUE)
  expect_match(bad, "(a)", fixed = TRUE)

  # Divergences are given as a share of the transitions, beside a verdict that
  # is R-hat's: one in 5,764 with every R-hat at 1.005 read as "not converged"
  # on the book's N = 1 model.
  diverged <- note(healthy, divergent = 3L)
  expect_match(diverged, "3 of 800 transitions (0.38%) diverged", fixed = TRUE)
  expect_match(diverged, "The chains converged", fixed = TRUE)
  expect_false(grepl("have not converged", diverged, fixed = TRUE))
  expect_match(ctsem:::.ctSampleTargetText(list(target_accept = c(0.9, 0.95))),
    "at target_accept 0.9-0.95", fixed = TRUE)
  expect_identical(ctsem:::.ctSampleTargetText(list()), "")
})

test_that("a sampled fit reports n_eff and Rhat where a ctStanFit does, and an optimised one does not", {
  skip_without_julia()
  fit <- .sample_fixture()
  npar <- length(fit$estimate$raw)
  sampled <- suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 1,
      control = list(chains = 2, draws = 120))))
  total <- 2L * sampled$sample$draws

  summarised <- suppressWarnings(summary(sampled))
  expect_true(all(c("n_eff", "Rhat") %in% names(summarised$popmeans)))
  # Stan's column order: the moments, the interval, then the diagnostics.
  expect_equal(names(summarised$popmeans),
    c("mean", "sd", "2.5%", "50%", "97.5%", "n_eff", "Rhat"))
  # Not `npar` rows: the individually varying parameter is reported under
  # popsd rather than popmeans, exactly as on the stan backend.
  expect_gt(nrow(summarised$popmeans), 0L)
  expect_lt(nrow(summarised$popmeans), npar + 1L)
  expect_true(all(is.finite(summarised$popmeans$Rhat)))
  # Sane rather than converged: a 120-draw run is not asked to mix, only to
  # produce numbers that are numbers.
  expect_true(all(summarised$popmeans$Rhat > 0.9))
  expect_true(all(summarised$popmeans$n_eff > 0))
  expect_true(all(summarised$popmeans$n_eff <= total * 1.5))
  expect_true(all(c("n_eff", "Rhat") %in% names(summarised$popsd)))

  # The verdict is on the object, not only in a warning that a batch script
  # suppresses, and it is a decision rather than a table to read.
  expect_true(is.logical(sampled$sample$converged))
  expect_length(sampled$sample$converged, 1L)
  expect_true(is.character(sampled$sample$diagnosis))
  expect_output(print(sampled), "chains converged")

  # And the summary opens with it.
  expect_true(is.character(summarised$sampleNote))
  expect_match(summarised$sampleNote,
    paste0("2 chains x ", sampled$sample$draws, " draws"), fixed = TRUE)
  expect_identical(names(summarised)[1L], "sampleNote")
  # A sampled fit did not run an uncertainty pass, and used to say it had.
  # Naming the sampler that drew them, the default.
  expect_match(summarised$intervals, "posterior draws (NUTS)", fixed = TRUE)
  expect_false(grepl("ctFitUncertainty", summarised$intervals, fixed = TRUE))

  # The optimised fit it started from has draws too -- from a covariance fitted
  # at the mode -- and there is no between-chain variance for those. Same
  # treatment as summary.ctStanFit gives an optimised stan fit.
  optimised <- suppressWarnings(summary(fit))
  expect_false(any(c("n_eff", "Rhat") %in% names(optimised$popmeans)))
  expect_null(optimised$sampleNote)
})

test_that("a run too short to mix says so rather than returning quietly", {
  skip_without_julia()
  fit <- .sample_fixture()
  # Twelve draws a chain: far too few to mix, whatever the map learnt first.
  # The assertion is on the verdict, not on a threshold being crossed by a
  # particular margin.
  broken <- suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 1,
      control = list(chains = 2, draws = 12, minESS = 0))))
  expect_false(isTRUE(broken$sample$converged))
  expect_gt(length(broken$sample$diagnosis), 0L)
  note <- suppressWarnings(summary(broken))$sampleNote
  expect_match(note, "have not converged|Too few effective draws")
})

test_that("the process-path progress line holds every chain on one line", {
  info <- function(phase, iteration, total, logp, divergent = 0L) {
    list(phase = phase, iteration = iteration, total = total, logp = logp,
      divergent = divergent)
  }
  two <- list(info("warmup", 8L, 500L, -2321546.15),
    info("warmup", 4L, 500L, -29733.03))
  line <- .ctBackendProcessLine(two, 2L, c(200, 200), width = 100L)

  # One line, whatever the chain count: it is overwritten in place, and a
  # carriage return only returns to the start of the last visual row.
  expect_length(line, 1L)
  expect_false(grepl("\n", line, fixed = TRUE))
  expect_lte(nchar(line), 99L)
  # The phase and the target are said once for chains that agree on them; the
  # iteration and the log posterior are per chain, because a single chain stuck
  # in a bad region is the failure this line exists to reveal.
  expect_match(line, "warmup 8, 4/500", fixed = TRUE)
  expect_match(line, "-2.32155e+06", fixed = TRUE)
  expect_match(line, "-29733", fixed = TRUE)
  # And the estimate is the slowest chain's: chain 2 has 496 iterations left at
  # 4 per 200s, so it decides when the run ends.
  expect_match(line, "6h 53m at this rate", fixed = TRUE)

  # Divergences appear once there are any, and not before.
  expect_false(grepl("div", line, fixed = TRUE))
  expect_match(.ctBackendProcessLine(list(info("warmup", 8L, 500L, -12.5, 3L),
    info("warmup", 9L, 500L, -12.1, 0L)), 2L, c(10, 10), width = 100L),
    "div 3, 0", fixed = TRUE)

  # Chains in different phases keep their own group rather than being merged
  # into one count that means neither.
  mixed <- .ctBackendProcessLine(list(info("sampling", 12L, 500L, -12.5),
    info("warmup", 498L, 500L, -12.1)), 2L, c(10, 10), width = 100L)
  expect_match(mixed, "sampling 12/500", fixed = TRUE)
  expect_match(mixed, "warmup 498/500", fixed = TRUE)

  # A chain that has not written yet is absent, not an NA, and no chain having
  # written is nothing to print rather than an empty line.
  expect_match(.ctBackendProcessLine(list(info("warmup", 5L, 500L, -12.5), NULL),
    2L, c(10, 10), width = 100L), "warmup 5/500", fixed = TRUE)
  expect_null(.ctBackendProcessLine(list(NULL, NULL), 2L, c(10, 10)))

  # The narrow case is the one that matters, because 80 columns is the default
  # and four chains do not fit in it with everything on. What has to survive is
  # the log posteriors -- truncation used to take exactly those.
  four <- lapply(1:4, function(k) info("warmup", 300L + k, 500L, -5300 + k, 0L))
  narrow <- .ctBackendProcessLine(four, 4L, rep(600, 4), width = 80L)
  expect_lte(nchar(narrow), 79L)
  expect_match(narrow, "logp -5299, -5298, -5297, -5296", fixed = TRUE)
})

test_that("the process-path poll stops waiting on a worker that has gone", {
  skip_if_not_installed("future")
  # `resolved()` erroring is one way `future` reports a worker process that has
  # died. The poll has to count that chain as over and let the `value()` pass
  # after it report the failure, rather than stop the whole sample -- and
  # rather than read it as "not yet", which waits forever.
  testthat::local_mocked_bindings(
    resolved = function(x, ...) stop("simulated: the worker process has gone"),
    .package = "future")
  gone <- structure(list(), class = "Future")
  expect_null(ctsem:::.ctBackendReportProcesses(list(gone, gone),
    tempfile(c("chain1_", "chain2_")), chains = 2L, interval = 0.01,
    overwrite = FALSE))
})

test_that("a run in worker processes ends on the line one in this session does", {
  done <- ctsem:::.ctBackendProcessesDone
  run <- list(chains = 2L, draws = 120L, ess = c(a = 80, b = 71.4),
    ess_tail = c(a = 90, b = 95), rhat = c(a = 1.004, b = 1.012), divergent = 3L)
  expect_identical(done(run, 75), paste("  sampling done in 1m 15s",
    "2 chains of 120 draws", "min ESS 71", "R-hat 1.012", "div 3", sep = " | "))
  # Workers of different speeds leave chains of different lengths, and one
  # chain has no R-hat.
  run$chain_draws <- c(110L, 130L)
  run$rhat[] <- NA
  expect_identical(done(run, 75), paste("  sampling done in 1m 15s",
    "2 chains of 110-130 draws", "min ESS 71", "div 3", sep = " | "))
})

test_that("an effective-size target turns the draw count into a budget", {
  skip_without_julia()
  fit <- .sample_fixture()

  # `minESS` used to do nothing at all without `maxDraws`: the engine extends
  # towards a budget that defaulted to exactly the draws asked for, so there
  # was nothing to extend into and the target could only be reported after the
  # fact. Now a target met early stops the run, and one not met extends it to
  # four times the count asked for (`.ctBackendSampleBudget()`).
  #
  # `rhatTarget` is raised out of the way because this fixture is twelve
  # subjects and will not reach 1.01; what is under test is the stopping rule,
  # not whether a small fixture mixes.
  met <- suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", cores = 1,
    control = list(chains = 2, draws = 200, processes = FALSE,
      minESS = 0.5, rhatTarget = 100))))
  expect_lt(met$sample$draws, 200L)
  expect_gt(met$sample$draws, 0L)

  # `minESS = 0` is the off switch, and then it takes exactly what it was
  # asked for. Needed explicitly now that 200 is the default target -- a
  # default fit stops early, which is the point of it.
  full <- suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", cores = 1,
    control = list(chains = 2, draws = 200, processes = FALSE,
      minESS = 0))))
  expect_equal(full$sample$draws, 200L)

  # And the default is a target with a budget of four times the count asked
  # for: the run draws a first batch of 100 a chain, goes on until it meets
  # min ESS 200, stops at the budget at most, and says where it fell short.
  # Warned about as well; the recorded diagnosis is what is asserted.
  default <- suppressWarnings(suppressMessages(ctFitUncertainty(fit,
    method = "sample", cores = 1,
    control = list(chains = 2, draws = 200, processes = FALSE))))
  expect_gte(default$sample$draws, 100L)
  expect_lte(default$sample$draws, 800L)
  expect_identical(default$sample$ess_target, 200)
  if (min(default$sample$ess) < 200) {
    expect_match(paste(default$sample$diagnosis, collapse = "; "),
      "(target 200)", fixed = TRUE)
  }

  # The old spelling is refused with the new one named, rather than dropped by
  # `$` and silently ignored.
  expect_error(ctFitUncertainty(fit, method = "sample",
    control = list(minEss = 100)), "did you mean minESS")
})

test_that("a fixed stepsize is what every chain of NUTS with a fixed metric starts from", {
  skip_without_julia()
  # NUTS with nothing learnt (`map = FALSE`), on a model without random
  # effects and with one parameter, whose names and start cross to the engine
  # as vectors of one.
  data <- laplace_fixture_data(4L, 6L, 31L)
  model <- laplace_fixture_model()
  model$pars$indvarying <- FALSE
  free <- which(!is.na(model$pars$param) & model$pars$matrix != "DRIFT")
  model$pars$value[free] <- c(T0MEANS = 0, MANIFESTMEANS = 0, CINT = 0,
    DIFFUSION = .5, MANIFESTVAR = .5, T0VAR = 1)[model$pars$matrix[free]]
  model$pars$param[free] <- NA
  warned <- character()
  run <- function(...) withCallingHandlers(suppressMessages(ctFit(data, model,
    backend = "julia", cores = 1, sample = TRUE, priors = TRUE,
    sampleControl = list(map = FALSE, minESS = 0, ...))),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })

  # With no warmup there is nothing to move the step size from where it began,
  # so this is the one setting where the initial value *is* the value -- and
  # where each chain estimating its own showed up as chains that behaved
  # differently for no reason.
  fixed <- run(chains = 3, warmup = 0, draws = 20, stepsize = 0.05)
  expect_identical(fixed$sample$sampler, "nuts")
  expect_equal(fixed$sample$stepsize, rep(0.05, 3L))
  expect_length(fixed$estimate$raw, 1L)
  # Every setting written here is read, `chains` by every sampler.
  expect_false(any(grepl("not used by", warned, fixed = TRUE)))

  # Left unset, the chains estimate their own and need not agree; what is
  # asserted is only that the setting is not silently ignored.
  free <- run(chains = 3, warmup = 0, draws = 20)
  expect_false(isTRUE(all.equal(free$sample$stepsize, rep(0.05, 3L))))

  # And with warmup it is a starting point rather than the answer.
  moved <- run(chains = 2, warmup = 60, draws = 20, stepsize = 0.05)
  expect_false(isTRUE(all.equal(moved$sample$stepsize, rep(0.05, 2L))))
})

test_that("WALNUTS in the kept draws is recorded draw by draw", {
  skip_without_julia()
  fit <- .sample_fixture()
  control <- list(chains = 2, draws = 20, minESS = 0, processes = FALSE)
  # The default is put back at the end: on, delta 1.
  on.exit(.ctJuliaEval(
    "ContinuousTimeSEM.ctsem_set_walnuts!(true; delta = 1.0, halvings = 5); 0"),
    add = TRUE)
  .ctJuliaEval("ContinuousTimeSEM.ctsem_set_walnuts!(false); 0")
  off <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method = "sample",
    cores = 1, control = control)))
  expect_length(off$sample$walnuts_halvings, length(off$sample$accept))
  expect_true(all(off$sample$walnuts_halvings == 0L))
  expect_true(all(off$sample$walnuts_halved == 0L))

  # A tolerance far under any step's energy change halves every macro step.
  # At most twice here: the default's five take up to 32 gradients a macro
  # step, through the map's learning windows too.
  .ctJuliaEval("ContinuousTimeSEM.ctsem_set_walnuts!(true; delta = 1e-4, halvings = 2); 0")
  on <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method = "sample",
    cores = 1, control = control)))
  expect_length(on$sample$walnuts_halvings, length(on$sample$accept))
  expect_gt(mean(on$sample$walnuts_halvings > 0L), 0.9)
  expect_true(all(on$sample$walnuts_halved <= 2^on$sample$max_depth))
})

# --- the posterior predictive uses the effect draws, not conditional modes ----
#
# `ctsem_generate(laplace, ...)` puts each subject at its conditional mode,
# solved from that subject's own data. For a fit that integrated the random
# effects out that is the quantity to use. For a fit that *sampled* them it is
# not: the draws exist, and generating at modes conditions the predictive on a
# point estimate of each effect instead of integrating over its posterior.
#
# Asserted on the mechanism rather than on the generated data's statistics,
# because the two routes are not far apart in distribution -- with
# fullposterior=TRUE the modes are re-solved at each parameter draw, so they
# move with it, and the aligned correlation between a subject's generated mean
# and its own effect draw measured 0.378 through the draws against 0.241
# through the modes. A difference in the right direction, and far too small a
# gap to test on. The per-subject exactness below is decisive instead.
# The joint-target sample with its effect draws saved, which the four tests
# below read and none writes into. It was drawn four times, identically -- the
# same fixture, settings and random number stream -- and is drawn once now,
# as the fixture is.
.sample_joint_effects <- function() fit_cached("sample_joint_effects",
  suppressWarnings(suppressMessages(ctFitUncertainty(.sample_fixture(),
    method = "sample", intoverpop = "none", cores = 1,
    control = list(chains = 1, draws = 60, saveEffects = TRUE)))))

test_that("generation at given effects is exact and per-subject", {
  skip_without_julia()
  # Each of these reads fit$sample$effects, which only the joint target has.
  fit <- .sample_joint_effects()
  expect_false(is.null(fit$sample$effects))

  raw <- fit$estimate$raw
  nrows <- length(fit$model_spec$times)
  nsub <- length(fit$model_spec$subject_starts)
  rowid <- rep(seq_len(nsub), each = nrows / nsub)
  set.seed(1)
  base <- matrix(stats::rnorm(nrows), 1, nrows)
  effects <- as.numeric(fit$sample$effects[1, ])

  first <- .ctBackendGenerate(fit, raw, base, effects = effects)
  again <- .ctBackendGenerate(fit, raw, base, effects = effects)
  # The effects are data, not a draw: the same ones reproduce the dataset.
  expect_identical(as.numeric(first$Y), as.numeric(again$Y))

  # One subject's effect moves that subject and nothing else. The filter runs
  # per subject at that subject's own parameter vector, so the others are not
  # merely close -- they are the same numbers. Anything that reached them would
  # mean an effect had been applied to the wrong subject, which is the failure
  # this is here to catch.
  moved <- effects
  moved[1] <- moved[1] + 2
  shifted <- .ctBackendGenerate(fit, raw, base, effects = moved)
  y0 <- as.numeric(first$Y)
  y1 <- as.numeric(shifted$Y)
  expect_gt(abs(mean(y1[rowid == 1]) - mean(y0[rowid == 1])), 0.1)
  expect_identical(y1[rowid != 1], y0[rowid != 1])

  # And the effects are actually being used: modes are a different answer.
  modes <- .ctBackendGenerate(fit, raw, base)
  expect_false(isTRUE(all.equal(as.numeric(modes$Y), y0)))
})

test_that("a sampled fit without saved effects says it fell back to modes", {
  skip_without_julia()
  # Each of these reads fit$sample$effects, which only the joint target has.
  fit <- .sample_joint_effects()
  # Silence is the failure mode: the draws are summarised by default, so
  # without a message a user asking for a posterior predictive would get one
  # conditioned on point estimates and no way to notice.
  stripped <- fit
  stripped$sample$effects <- NULL
  # effects = 'fitted': the default draws new subjects and needs no draws.
  expect_message(ctGenerateFromFit(stripped, nsamples = 3,
    fullposterior = TRUE, cores = 1, effects = "fitted"), "saveEffects=TRUE")
  # With them, nothing to report.
  expect_no_message(ctGenerateFromFit(fit, nsamples = 3,
    fullposterior = TRUE, cores = 1, effects = "fitted"))
})

test_that("a sampled fit reports subject parameters from its own effects", {
  skip_without_julia()
  fit <- .sample_joint_effects()
  posterior <- fit$estimate$rawposterior
  draws <- ctSubjectPars(fit, pointest = FALSE)
  expect_equal(dim(draws)[1], nrow(posterior))

  # Draw s of a subject is its draw-s parameters plus its draw-s deviation:
  # on the raw scale exactly, so through a monotone transform the ranks over
  # draws agree perfectly. Modes linearised around the estimate would not.
  index <- fit$sample$effectIndex
  shared <- intersect(as.character(unique(index$parameter)),
    intersect(colnames(posterior), dimnames(draws)$param))
  expect_gt(length(shared), 0L)
  # Checked as monotonicity over the draws rather than a rank correlation of
  # exactly one: the engine rebuilds a draw's raw value through the population
  # factor, equal to `posterior + effects` only to rounding, so two draws whose
  # raw values agree to rounding may sort either way -- one such pair in 400
  # draws is a Spearman correlation of 1 - 2e-7. Pairs further apart than
  # rounding must all move the same way.
  for (p in shared) for (i in c(1L, max(index$subject))) {
    raw <- posterior[, p] + fit$sample$effects[, which(index$parameter == p &
      index$subject == i)]
    o <- order(raw)
    apart <- diff(raw[o]) > 1e-9 * max(1, abs(raw))
    steps <- sign(diff(draws[o, i, p]))[apart]
    expect_gt(sum(apart), length(raw) / 2)
    expect_equal(length(unique(steps[steps != 0])), 1L,
      info = paste(p, "subject", i))
  }

  # The same pairing through the point path: a fit whose estimate and mean
  # effects are draw s reports draw s.
  for (s in c(1L, nrow(posterior))) {
    one <- fit
    one$estimate$raw <- as.numeric(posterior[s, ])
    one$sample$effect_mean <- as.numeric(fit$sample$effects[s, ])
    expect_equal(as.numeric(ctSubjectPars(one)[1, , , drop = FALSE]),
      as.numeric(draws[s, , , drop = FALSE]))
  }

  # Without the effect draws the draws fall back to linearised modes, and say so.
  stripped <- fit
  stripped$sample$effects <- NULL
  expect_message(ctSubjectPars(stripped, pointest = FALSE), "saveEffects=TRUE")
})

# Which route generates the states, as a choice rather than a consequence.
#
# What a fit contributes to generated data is its sampled individual
# differences. The states are always regenerated -- nothing a fit sampled is
# carried over -- and `intoverstates` says how: through the filter's
# one-step-ahead predictive, or by drawing the trajectory from the process at
# each subject's own parameters and then each observation given its state.
# `'fit'` mirrors what the fit did, which is the default because it keeps the
# identity that a generated dataset's llrow is the likelihood reported while
# generating it.
test_that("ctGenerateFromFit can resample the trajectory or mirror the fit", {
  skip_without_julia()
  # Each of these reads fit$sample$effects, which only the joint target has.
  fit <- .sample_joint_effects()
  expect_true(isTRUE(fit$args$resolved$intoverstates))

  generate <- function(io) {
    set.seed(11)
    suppressMessages(ctGenerateFromFit(fit, nsamples = 6, fullposterior = TRUE,
      cores = 1, intoverstates = io))$generated$Y
  }
  mirror <- generate("fit")
  forced <- generate(TRUE)
  resampled <- generate(FALSE)

  # This fit integrated its states, so mirroring it is the filter route.
  expect_equal(mirror, forced)
  expect_false(isTRUE(all.equal(mirror, resampled)))
  expect_true(all(is.finite(resampled)))
  # Not merely finite: a route that had lost the process or the measurement
  # model would still be finite and would not be on this scale.
  expect_equal(stats::sd(resampled), stats::sd(mirror), tolerance = 0.25)

  # The state-explicit generator and the innovation count both used to throw
  # for a random-effect objective, which is what made this route unreachable
  # from a fit that had any.
  expect_gt(.ctBackendStateDimension(fit), 0L)
})

test_that("the resampled trajectory is drawn at each subject's own parameters", {
  skip_without_julia()
  # Each of these reads fit$sample$effects, which only the joint target has.
  fit <- .sample_joint_effects()
  raw <- fit$estimate$raw
  nrows <- length(fit$model_spec$times)
  nsub <- length(fit$model_spec$subject_starts)
  rowid <- rep(seq_len(nsub), each = nrows / nsub)
  set.seed(2)
  base <- matrix(stats::rnorm(nrows), 1, nrows)
  set.seed(3)
  z <- stats::rnorm(.ctBackendStateDimension(fit))
  effects <- as.numeric(fit$sample$effects[1, ])
  moved <- effects
  moved[1] <- moved[1] + 2

  y0 <- as.numeric(.ctBackendGenerateStates(fit, raw, z, base, effects = effects)$Y)
  y1 <- as.numeric(.ctBackendGenerateStates(fit, raw, z, base, effects = moved)$Y)
  expect_gt(abs(mean(y1[rowid == 1]) - mean(y0[rowid == 1])), 0.1)
  # Bit-identical, as on the filter route: an effect reaching another subject
  # would mean it had been applied to the wrong one.
  expect_identical(y1[rowid != 1], y0[rowid != 1])
})

test_that("intoverstates is refused on the stan path rather than ignored", {
  # An argument that means something on one backend and nothing on the other is
  # the shape of mistake ctsem keeps paying for, so it is refused by name.
  expect_error(ctGenerateFromFit(ctstantestfit, nsamples = 2,
    intoverstates = FALSE), "backend='julia'", fixed = TRUE)
  expect_error(ctGenerateFromFit(ctstantestfit, nsamples = 2,
    intoverstates = TRUE), "backend='julia'", fixed = TRUE)
})

test_that("a sampled fit's Hessian is not reused as curvature at its mean", {
  skip_without_julia()
  fit <- .sample_fixture()
  sampled <- suppressWarnings(suppressMessages(
    ctFitUncertainty(fit, method = "sample", cores = 1,
      control = list(chains = 1, draws = 40))))

  # The exact Hessian a sampled fit carries was taken at the point the sampler
  # was placed from, and `$estimate$raw` is the posterior mean -- a different
  # point. `evaluated_at` is what says which, and it is what stops
  # `.ctBackendHessian()` reusing the matrix for the mean.
  at <- sampled$uncertainty$evaluated_at
  expect_false(is.null(at))
  # The fit's estimate, where its Hessian was taken.
  expect_equal(as.numeric(at), as.numeric(fit$estimate$raw))
  # The premise: the two points really are different, or this guards nothing.
  expect_false(isTRUE(all.equal(as.numeric(at),
    as.numeric(sampled$estimate$raw), tolerance = 1e-8)))

  stored <- sampled$uncertainty$hessian
  # Asked about the point it was evaluated at, the cache answers with it.
  expect_identical(.ctBackendHessian(sampled, as.numeric(at)), stored)
  # Asked about the posterior mean, it must not: a guard written against
  # `$estimate$raw` instead of `evaluated_at` passes here and returns curvature
  # from the Laplace point, which is the defect this exists to prevent.
  atmean <- .ctBackendHessian(sampled, as.numeric(sampled$estimate$raw))
  expect_false(isTRUE(all.equal(atmean, stored, tolerance = 0)))

  # And an optimised fit's Hessian describes its estimate -- evaluated there,
  # or within a hundredth of a standard error where the finish kept the
  # Hessian it took at the hand-over -- so the same guard reuses it there,
  # which is the saving the field exists to keep.
  expect_lte(.ctBackendHessianDistance(fit$uncertainty$hessian,
    fit$uncertainty$evaluated_at, fit$estimate$raw), .ctBackendHessianReuse())
  expect_identical(.ctBackendHessian(fit, as.numeric(fit$estimate$raw)),
    fit$uncertainty$hessian)
})

# The placement pipeline: `ctFit(sample = TRUE)` places the sampler through
# the same stages `optimize = TRUE` runs -- start, prior warm-up, substep
# mesh, the approach, the endgame's certification and its resume -- rather
# than a bare, uncertified optimisation (section 2f,
# review/OPTIM-consolidation-plan-2026-09-25.md). Before this, a start whose
# curvature had the wrong sign in some direction reached the sampler's metric
# exactly as it stood; certification is what a healthy `optimize = TRUE` fit
# always had and a sampled one never did.
test_that("a mixed-curvature start is certified before the sampler's metric is built", {
  skip_without_julia()
  # The fixture's data and model, not its fit: this test also needs the bare
  # `model_spec` (`fit = FALSE`) to verify its own precondition before trusting
  # what placement does with it.
  data <- laplace_fixture_data()
  model <- laplace_fixture_model()

  spec <- suppressWarnings(suppressMessages(ctFit(data, model,
    backend = "julia", cores = 1, intoverpop = "laplace", priors = TRUE,
    fit = FALSE)))
  npar <- .ctBackendNpar(spec)
  saddle <- rep(0, npar)
  saddle[1] <- 6

  # The precondition, checked directly rather than assumed: at this point the
  # exact Hessian genuinely has both signs present (a direction the objective
  # can still climb, alongside directions where it cannot), so certifying it
  # is not a no-op. `.ctBackendEndgameAt()` forms the Hessian at an arbitrary
  # point without optimising -- the same fit-free-assertion shape CLAUDE.md
  # asks for a matsetup column move, applied here to a starting point instead.
  before <- ctsem:::.ctBackendEndgameAt(spec, saddle)
  skip_if(is.null(before), "engine could not evaluate the endgame at this point")
  ev_before <- eigen(before$hessian, symmetric = TRUE, only.values = TRUE)$values
  skip_if_not(any(ev_before > 1e-6) && any(ev_before < -1e-6),
    "this start is no longer a mixed-curvature point on this engine version; pick a new one")

  sampled <- suppressWarnings(suppressMessages(ctFit(data, model,
    backend = "julia", cores = 1, priors = TRUE,
    sample = TRUE, inits = saddle,
    sampleControl = list(chains = 1, draws = 20))))

  # Certified, not merely run: the placement's own verdict, which is what
  # `$optim$converged` reports on a sampled fit now (decision 5,
  # review/OPTIM-consolidation-plan-2026-09-25.md) rather than the hardcoded
  # `TRUE` it used to be. `$optim$hessian_evaluations` is on the fit at all
  # only because the certification stage ran -- the bare `.ctJuliaOptimise()`
  # call this replaced had no such field to report.
  expect_true(isTRUE(sampled$optim$converged))
  expect_false(is.null(sampled$optim$hessian_evaluations))
  expect_gte(sampled$optim$hessian_evaluations, 1L)

  # The decisive check: the metric handed to the sampler has no direction the
  # objective can still climb. The starting point above did; this is what
  # "certified away before the metric is built" means, not merely that the
  # run finished.
  ev_after <- eigen(sampled$uncertainty$hessian, symmetric = TRUE,
    only.values = TRUE)$values
  expect_true(all(is.finite(ev_after)))
  expect_true(all(ev_after < 1e-6))
})
