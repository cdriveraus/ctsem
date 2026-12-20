if (!identical(Sys.getenv("NOT_CRAN"), "true")) skip_on_cran()

# A per-level `poprank` under intoverpop='laplace'.
#
# The restriction is applied where the covariance is built -- a loading matrix
# per level in the engine -- rather than by rewriting the model into a basis
# and regressions, which is what the augmented route does and which reaches the
# innermost level only. So these tests assert on the parameter allocation each
# level receives, because that is the thing that differs.

levelframe <- function(nstudy = 6L, nperson = 10L, nburst = 4L) {
  d <- expand.grid(time = c(0, .1, .25, .4), burst_local = seq_len(nburst),
    person = seq_len(nperson), study = seq_len(nstudy))
  d <- d[order(d$study, d$person, d$burst_local, d$time), ]
  d$subject <- (d$study - 1L) * nperson + d$person
  d$burst <- (d$subject - 1L) * nburst + d$burst_local
  set.seed(1)
  d$PA <- stats::rnorm(nrow(d))
  d$NEG <- stats::rnorm(nrow(d))
  d$RNT <- stats::rnorm(nrow(d))
  d
}

levelmodel <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(
    type = "ct", manifestNames = c("PA", "NEG", "RNT"),
    latentNames = c("PA", "NEG", "RNT"), LAMBDA = diag(3),
    T0MEANS = matrix(paste0("t0_", 1:3), 3, 1), T0VAR = diag(3),
    MANIFESTMEANS = matrix(paste0("mm_", 1:3), 3, 1), MANIFESTVAR = "diag",
    DRIFT = "auto", CINT = matrix(0, 3, 1), DIFFUSION = "auto",
    id = c("burst", "subject", "study"), time = "time", tipredDefault = FALSE)))
  diagonal <- m$pars$row == m$pars$col
  wide <- (m$pars$matrix == "MANIFESTMEANS") |
    (m$pars$matrix == "DRIFT" & diagonal) |
    (m$pars$matrix == "DIFFUSION" & diagonal)
  m$pars$indvarying <- ifelse(m$pars$matrix == "T0MEANS", "burst",
    ifelse(wide & is.na(m$pars$value), "subject,study", FALSE))
  m
}

levelspec <- function(d, ..., model = levelmodel()) {
  suppressMessages(ctFit(d, model, backend = "julia",
    intoverpop = "laplace", cores = 2, fit = FALSE, ...))
}

bylevel <- function(spec) {
  out <- lapply(spec$laplace$levels, function(lv) data.frame(
    name = lv$name, k = length(lv$re_index),
    rank = if (is.null(lv$rank)) length(lv$re_index) else lv$rank,
    nsd = length(lv$sd_index), ncor = length(lv$cor_index),
    nload = length(lv$load_index), stringsAsFactors = FALSE))
  do.call(rbind, out)
}

test_that("without poprank every level keeps its full covariance", {
  d <- levelframe()
  tab <- bylevel(levelspec(d))
  expect_equal(tab$name, c("burst", "subject", "study"))
  expect_equal(tab$k, c(3L, 9L, 9L))
  expect_equal(tab$rank, tab$k)
  expect_equal(tab$nsd, tab$k)
  expect_equal(tab$ncor, as.integer(tab$k * (tab$k - 1) / 2))
  expect_equal(tab$nload, rep(0L, 3))
})

test_that("a named poprank reduces only the level it names", {
  d <- levelframe()
  full <- levelspec(d)
  reduced <- levelspec(d, poprank = c(study = 2))
  tab <- bylevel(reduced)
  # burst and subject untouched, study a rank-2 loading: 9*2 - 1 = 17.
  expect_equal(tab$rank, c(3L, 9L, 2L))
  expect_equal(tab$nload, c(0L, 0L, 17L))
  expect_equal(tab$nsd, c(3L, 9L, 0L))
  expect_equal(tab$ncor, c(3L, 36L, 0L))
  # Exactly the study level's saving: 9 + 36 scales and correlations replaced
  # by 17 loadings.
  expect_equal(full$laplace$npar - reduced$laplace$npar, 9L + 36L - 17L)
})

test_that("a length-one named poprank is not read as one rank for every level", {
  # `c(study = 2)` is length one and names a level. Reading it as "2
  # everywhere" reduces every level while looking like it did as it was told.
  tab <- bylevel(levelspec(levelframe(), poprank = c(study = 2)))
  expect_equal(tab$rank[tab$name == "burst"], 3L)
  expect_equal(tab$rank[tab$name == "subject"], 9L)
})

test_that("an unnamed single poprank applies to every level", {
  tab <- bylevel(levelspec(levelframe(), poprank = 2))
  expect_equal(tab$rank, c(2L, 2L, 2L))
  # 3*2 - 1 = 5 at the burst level, 9*2 - 1 = 17 at the other two.
  expect_equal(tab$nload, c(5L, 17L, 17L))
  expect_equal(tab$nsd, c(0L, 0L, 0L))
})

test_that("several levels can be reduced at once", {
  tab <- bylevel(levelspec(levelframe(), poprank = c(subject = 3, study = 2)))
  expect_equal(tab$rank, c(3L, 3L, 2L))
  expect_equal(tab$nload, c(0L, 24L, 17L))
})

test_that("a per-level rank stated on the model is the rank passed to ctFit", {
  # The model's rank was read and then ignored here, because laplace gated on
  # the argument alone: a two-level model with `model$poprank` set ran at full
  # rank and said nothing.
  d <- levelframe()
  m <- levelmodel()
  m$poprank <- c(subject = 3, study = 2)
  onmodel <- levelspec(d, model = m)
  passed <- levelspec(d, poprank = c(subject = 3, study = 2))
  expect_equal(bylevel(onmodel), bylevel(passed))
  expect_equal(onmodel$laplace$npar, passed$laplace$npar)
  # and the argument still wins over it
  expect_equal(levelspec(d, model = m, poprank = NA)$laplace$npar,
    levelspec(d)$laplace$npar)
})

test_that("a rank at or above the level's own k is the full covariance", {
  tab <- bylevel(levelspec(levelframe(), poprank = c(study = 50)))
  expect_equal(tab$rank[tab$name == "study"], 9L)
  expect_equal(tab$nload[tab$name == "study"], 0L)
})

test_that("poprank refuses what it cannot mean", {
  d <- levelframe()
  expect_error(levelspec(d, poprank = c(nosuchlevel = 2)), "no level called")
  expect_error(levelspec(d, poprank = c(study = 0)), "below 1")
  expect_error(levelspec(d, poprank = c(2, 3)), "must be named")
  expect_error(levelspec(d, poprank = c(study = 2.5)), "whole number")
  expect_error(levelspec(d, poprank = c(study = 2, study = 3)), "more than once")
})

test_that("auto resolves to each level's own mean-affecting count", {
  # MANIFESTMEANS and the DRIFT diagonal reach the observation mean; the
  # DIFFUSION diagonal does not. So the burst level (T0MEANS only) is already
  # full rank and is left alone, while subject and study drop from 9 to 6.
  tab <- bylevel(levelspec(levelframe(), poprank = "auto"))
  expect_equal(tab$rank, c(3L, 6L, 6L))
  expect_equal(tab$nload, c(0L, 9L * 6L - 15L, 9L * 6L - 15L))
  expect_equal(tab$nsd, c(3L, 0L, 0L))
})

test_that("each named entry is read for its own level, auto and NA included", {
  # A named 'auto' once resolved every level, and beside a number it dropped
  # the number: `is.character()` on the whole vector decided.
  d <- levelframe()
  expect_equal(bylevel(levelspec(d, poprank = c(study = "auto")))$rank,
    c(3L, 9L, 6L))
  expect_equal(bylevel(levelspec(d,
    poprank = c(subject = "auto", study = 2)))$rank, c(3L, 6L, 2L))
  # NA at a level is that level at full rank, as NA is for the whole model.
  expect_equal(bylevel(levelspec(d, poprank = c(subject = NA, study = 2)))$rank,
    c(3L, 9L, 2L))
})

test_that("off laplace a named rank may name the subject level and no other", {
  # The augmented rewrite works from `pars$indvarying`, the innermost level, so
  # a rank naming another level would have been read as a number for this one.
  d <- levelframe()
  m <- levelmodel()
  m$pars$indvarying <- ifelse(m$pars$matrix == "T0MEANS", "burst", FALSE)
  augmented <- function(...) suppressWarnings(suppressMessages(ctFit(d, m,
    backend = "julia", intoverpop = "augmented", cores = 1, fit = FALSE, ...)))
  expect_error(augmented(poprank = c(study = 2)), "subject level \\('burst'\\) alone")
  expect_error(augmented(poprank = c(nosuchlevel = 2)), "no level called")
  expect_error(augmented(poprank = c(2, 3)), "must be named")
  expect_equal(ctsem:::.ctBackendNpar(augmented(poprank = c(burst = NA))),
    ctsem:::.ctBackendNpar(augmented(poprank = NA)))
})

test_that("a reduced level's parameters are named as loadings, not scales", {
  d <- levelframe()
  spec <- levelspec(d, poprank = c(study = 2))
  npar <- spec$laplace$npar
  # `.ctBackendRawParameterNames()` reads `fit$model_spec`, and a `fit = FALSE`
  # call returns exactly that object, so this is the same input a fitted object
  # would hand it.
  names <- ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), npar)
  loadings <- grep("^poploading_", names, value = TRUE)
  expect_equal(length(loadings), 17L)
  expect_true(all(grepl("\\.study$", loadings)))
  # Two dimensions, and nothing at the study level still called a scale or a
  # correlation: reporting a loading as a standard deviation would be a
  # plausible number with the wrong meaning.
  expect_true(any(grepl("_dim1\\.study$", loadings)))
  expect_true(any(grepl("_dim2\\.study$", loadings)))
  expect_false(any(grepl("^popsd_.*\\.study$", names)))
  expect_false(any(grepl("^rawcor_.*\\.study$", names)))
})

test_that("a reduced fit runs and reports a likelihood", {
  d <- levelframe()
  expected <- levelspec(d, poprank = c(subject = 3, study = 2))$laplace$npar
  fit <- suppressMessages(ctFit(d, levelmodel(), backend = "julia",
    intoverpop = "laplace", cores = 2, poprank = c(subject = 3, study = 2),
    optimcontrol = list(estonly = TRUE, maxiter = 5)))
  expect_true(is.finite(as.numeric(fit$estimate$loglik)))
  # The fitted object keeps the spec under `model_spec`; `fit$laplace` is the
  # run's own inner-loop report and carries no `npar`.
  expect_equal(length(fit$estimate$raw), expected)
  expect_equal(fit$model_spec$laplace$levels[[3]]$rank, 2L)
})

test_that("priors cover a reduced level's loadings", {
  # The prior layout is built from each level's scale and correlation blocks,
  # and a reduced level has neither -- so before this was handled, `priors =
  # TRUE` refused the model outright with "the Laplace layout accounts for 45
  # of 156 free parameters". Nothing in a fit without priors would have shown
  # it, which is why this is its own test.
  d <- levelframe()
  fit <- suppressMessages(ctFit(d, levelmodel(), backend = "julia",
    intoverpop = "laplace", cores = 2, priors = TRUE,
    poprank = c(subject = 3, study = 2),
    optimcontrol = list(estonly = TRUE, maxiter = 3)))
  expect_true(is.finite(as.numeric(fit$estimate$loglik)))
})

test_that("a loading's prior scale is the same at any rank", {
  d <- levelframe()
  for (rank in 1:2) {
    spec <- levelspec(d, poprank = c(study = rank))
    prior <- ctsem:::.ctBackendLaplacePriorSpec(spec$standata, spec$laplace,
      spec$laplace$npar)
    expect_equal(length(prior$index), spec$laplace$npar)
    study <- spec$laplace$levels[[3]]
    expect_equal(unique(prior$scale[match(study$load_index, prior$index)]),
      ctsem:::.ctLoadingPriorSd[["sd"]])
  }
  # An effect's loadings cost what a full-rank level's sd does, across the sds
  # a fit meets.
  sd <- c(0.3, 0.5, 1, 1.5, 2, 3)
  full <- ((log(expm1(sd)) + 1) / 2)^2 / 2
  expect_lt(max(abs(sd^2 / (2 * ctsem:::.ctLoadingPriorSd[["sd"]]^2) - full)), 0.15)
  # Loadings that set correlations cost what those correlations do on a
  # full-rank level: normals about zero on the cells below the diagonal of
  # their 'z' coordinates.
  set.seed(1)
  for (rank in 1:2) {
    cost <- t(replicate(200, {
      L <- matrix(stats::rnorm(8 * rank, 0, 0.6), 8)
      R <- tcrossprod(ctsem:::.ctLoadingShares(L))
      diag(R) <- 1
      c(sum(L^2) / (2 * ctsem:::.ctLoadingPriorSd[["correlation"]]^2),
        sum(ctsem:::.ctCovHollowLog(R)[lower.tri(R)]^2) / 2)
    }))
    expect_equal(mean(cost[, 1]), mean(cost[, 2]), tolerance = 0.3, info = rank)
  }
})

test_that("a reduced level's gradient matches finite differences", {
  # The one that matters. The seeded gradient assembly writes the population
  # factor's derivative through `X = L \ dL`, which needs L square; a reduced
  # level's loading is k by rank, and a square padded L with zero columns is
  # exactly singular. The first version of this feature shipped that, so every
  # gradient evaluation threw SingularException inside a per-unit loop and came
  # back as "bad trial point" -- a fit that crawled rather than one that failed.
  # Nothing short of differencing the objective would have caught it.
  d <- levelframe(nstudy = 5L, nperson = 6L, nburst = 3L)
  for (pr in list(NA, c(study = 1), c(subject = 2, study = 1))) {
    # The fit only builds the objective; the warm-up would find nothing the
    # comparison uses.
    args <- list(d, levelmodel(), backend = "julia", intoverpop = "laplace",
      cores = 2, optimcontrol = list(estonly = TRUE, maxiter = 3,
        carefulfit = FALSE))
    if (!identical(pr, NA)) args$poprank <- pr
    fit <- suppressMessages(suppressWarnings(do.call(ctFit, args)))
    # A fixed point near the prior's centre, not where the fit stopped. These
    # data are noise, and a three-iteration fit at two cores stops wherever its
    # arithmetic leads, at times where a unit has two maxima and its term
    # jumps: 0.15-0.8 nats under a step of 1e-5 there, which a difference
    # quotient reads as a gradient of thousands (juliaFit 38328d67, once the
    # prior warm-up ran to convergence and moved where the fit stops).
    set.seed(1)
    at <- stats::rnorm(length(fit$estimate$raw), 0, 0.1)
    with_gradient <- ctsem:::.ctBackendLpgFunc(fit, gradient = TRUE)
    value_only <- ctsem:::.ctBackendLpgFunc(fit, gradient = FALSE)
    analytic <- as.numeric(attr(with_gradient(at), "gradient"))
    expect_true(all(is.finite(analytic)))
    # A step of 1e-4: every perturbation re-solves the inner modes, so the
    # difference quotient carries that solve's own error as well as its
    # truncation error. At this point the two agreed to 7e-7 or better at
    # every rank (local, 2026-11-08).
    numeric <- vapply(seq_along(at), function(i) {
      h <- 1e-4 * max(1, abs(at[[i]]))
      up <- lo <- at
      up[[i]] <- up[[i]] + h
      lo[[i]] <- lo[[i]] - h
      (value_only(up) - value_only(lo)) / (2 * h)
    }, numeric(1))
    relative <- abs(analytic - numeric) /
      pmax(1, abs(analytic), abs(numeric))
    # A hundredfold margin over that, and nowhere near loose enough to pass a
    # broken gradient: the defect this guards against made the seeded assembly
    # throw, so the comparison was not close, it was absent.
    expect_lt(stats::median(relative), 1e-5)
    expect_lt(max(relative), 1e-4)
  }
})

test_that("a reduced level's block spans its rank, not its effect count", {
  # What makes a reduced level cheap rather than merely smaller to describe.
  # The deviation is L u, so a block of width k with k - rank zero columns is
  # mathematically fine and costs k^3 per block in the curvature regardless of
  # the rank asked for.
  d <- levelframe()
  full <- levelspec(d)
  reduced <- levelspec(d, poprank = c(subject = 2, study = 1))
  latent <- function(spec) vapply(spec$laplace$levels, function(lv)
    as.integer(if (is.null(lv$rank)) length(lv$re_index) else lv$rank), integer(1))
  expect_equal(latent(full), c(3L, 9L, 9L))
  expect_equal(latent(reduced), c(3L, 2L, 1L))
})

test_that("a reduced fit does not silently fall back from the seeded gradient", {
  # The seeded assembly returns `false` on a failed factorization and the
  # caller quietly recomputes that unit's gradient by the fallback route. That
  # is correct and slower, and from outside it is indistinguishable
  # from the seeded route having worked: the numbers agree with finite
  # differences either way, because the fallback is what produced them. An
  # earlier version of this feature failed on every gradient for exactly that
  # reason and the finite-difference tests above all passed.
  #
  # Cost is the one place the difference shows from R. A reduced model has
  # fewer parameters than the full-rank one it is reduced from, so its gradient
  # should not be *slower*; the fallback made it about five times slower. The
  # bar is set at three times to leave room for a loaded machine while still
  # catching that.
  d <- levelframe(nstudy = 4L, nperson = 5L, nburst = 3L)
  elapsed <- function(...) {
    args <- list(d, levelmodel(), backend = "julia", intoverpop = "laplace",
      cores = 2, optimcontrol = list(estonly = TRUE, maxiter = 3))
    fit <- suppressMessages(suppressWarnings(do.call(ctFit, c(args, list(...)))))
    at <- as.numeric(fit$estimate$raw)
    gradient <- ctsem:::.ctBackendLpgFunc(fit, gradient = TRUE)
    invisible(gradient(at))
    start <- Sys.time()
    for (i in 1:3) invisible(gradient(at))
    as.numeric(difftime(Sys.time(), start, units = "secs")) / 3
  }
  full <- elapsed()
  reduced <- elapsed(poprank = c(subject = 2, study = 1))
  expect_lt(reduced, 3 * full)
})

test_that("a level says so when its rank exceeds its groups, and not before", {
  # What a level's groups cannot support is rank, not parameter count. The
  # scatter of n deviations has rank at most n, so a covariance of rank r is
  # estimable for r <= n and degenerate above it. An earlier version of this
  # message tested the parameter count and fired on cases that are perfectly
  # estimable: 18 loadings over 13 groups is a rank-1 structure, and 13 points
  # determine a line in 18 dimensions comfortably.
  d <- levelframe(nstudy = 4L, nperson = 6L, nburst = 3L)
  grab <- function(...) {
    messages <- character()
    withCallingHandlers(
      ctFit(d, levelmodel(), backend = "julia", intoverpop = "laplace",
        cores = 2, fit = FALSE, ...),
      message = function(m) {
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
      })
    messages
  }
  # 9 study effects at full rank over 4 studies: rank 9 > 4, degenerate.
  full <- grab()
  study <- grep("Level 'study'", full, value = TRUE)
  expect_gt(length(study), 0L)
  expect_match(study[[1]], "rank-9 covariance over 4 groups")
  expect_match(study[[1]], "poprank")
  # The same effects at rank 2 are fine, however many loadings that is.
  reduced <- grab(poprank = c(study = 2))
  expect_equal(length(grep("Level 'study'", reduced)), 0L)
  # And the burst level, with hundreds of groups, never fires.
  expect_equal(length(grep("Level 'burst'", full)), 0L)
})

test_that("the gradient fallback count reaches the fit", {
  # The seeded assembly falls back to another route on a failed
  # factorization, silently, because the answer is right either way. A
  # reduced-rank level once failed on every gradient and the only symptom was
  # a slow fit.
  d <- levelframe(nstudy = 4L, nperson = 4L, nburst = 3L)
  fit <- suppressMessages(suppressWarnings(ctFit(d, levelmodel(),
    backend = "julia", intoverpop = "laplace", cores = 2,
    poprank = c(subject = 2, study = 1),
    optimcontrol = list(estonly = TRUE, maxiter = 3))))
  expect_false(is.null(fit$laplace$gradient_fallbacks))
  expect_equal(fit$laplace$gradient_fallbacks, 0L)
})
