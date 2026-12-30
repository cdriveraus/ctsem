# The loading prior of a reduced-rank level under priors = TRUE, and the
# effects that lead its triangle (R/ctPopBlocks.R, `.ctLoadingJacobian()`).
#
# What a fit maximises is the same at one covariance whichever effects lead, so
# its maximum does not depend on them. A density over the loadings needs the
# triangle's Jacobian beside it: without, the j-th leading effect has j loadings
# where the rest have the rank. And it takes out the volume that loadings on
# several dimensions have, so that an effect's sd has the same prior at any
# rank. Checked in ways that do not share the formula: the density at one
# covariance in two anchorings differs by the log Jacobian of the map between
# the two layouts, taken by differences; draws of the prior give every effect
# the same sd distribution, at any rank; and the draws satisfy Stein's identity
# under the terms' slopes. A fit's own start is checked by writing the model in
# another order.

# `weak` names an effect (lev, dr, mm2 or mm3) whose person-level variation is
# cut to a fiftieth.
.lp_data <- function(nsub = 30L, nt = 8L, seed = 5L, weak = "") {
  set.seed(seed)
  w <- stats::setNames(ifelse(c("lev", "dr", "mm2", "mm3") == weak, 0.02, 1),
    c("lev", "dr", "mm2", "mm3"))
  do.call(rbind, lapply(seq_len(nsub), function(i) {
    times <- cumsum(c(0, stats::runif(nt - 1L, 0.5, 1.5)))
    z <- stats::rnorm(3)
    a <- -0.6 + w[["dr"]] * 0.15 * z[2]
    cint <- w[["lev"]] * (0.6 * z[1] - 0.1 * z[2])
    mm <- c(0, w[["mm2"]] * (0.4 * z[3] + 0.2 * z[2]),
      w[["mm3"]] * (-0.3 * z[3] + 0.1 * z[1]))
    eta <- numeric(nt); eta[1] <- stats::rnorm(1)
    for (t in 2:nt) {
      e <- exp(a * (times[t] - times[t - 1]))
      eta[t] <- e * eta[t - 1] + (e - 1) / a * cint +
        stats::rnorm(1, 0, sqrt((1 - e^2) / (-2 * a)))
    }
    y <- sapply(1:3, function(j) c(1, 0.8, 1.2)[j] * eta + mm[j] +
      stats::rnorm(nt, 0, 0.3))
    data.frame(id = i, time = times, Y1 = y[, 1], Y2 = y[, 2], Y3 = y[, 3])
  }))
}

# `order` is the order the three items are written in.
.lp_model <- function(dr = "dr||TRUE", order = 1:3) suppressMessages(ctModel(type = "ct",
  manifestNames = c("Y1", "Y2", "Y3")[order], latentNames = "eta",
  LAMBDA = matrix(c(1, 0.8, 1.2)[order]), DRIFT = matrix(dr),
  CINT = matrix("lev||TRUE"), DIFFUSION = matrix("q"),
  MANIFESTVAR = ifelse(diag(3) > 0, c("e1", "e2", "e3")[order], 0),
  MANIFESTMEANS = matrix(c(0, "mm2||TRUE", "mm3||TRUE")[order]), T0MEANS = matrix(0),
  T0VAR = matrix(1)))

.lp_prep <- function(data, priors = TRUE, rank = 3L, order = 1:3, ...) {
  suppressMessages(ctFit(data, .lp_model(order = order), backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 2, priors = priors,
    popblocks = list(all = list(rank = rank, effects = TRUE)), ...))
}

# `spec` with its block led by `anchors`, as the fit writes it when it chooses
# them (`.ctLoadingAnchorsChoose()`).
.lp_anchor <- function(spec, anchors) {
  level <- spec$laplace$levels[[1]]
  blocks <- ctsem:::.ctLoadingBlockList(level)
  blocks[[1]]$anchors <- anchors
  spec$laplace$levels[[1]] <- ctsem:::.ctLoadingRelead(level, blocks)
  ctsem:::.ctLoadingPriorRefresh(spec)
}

# The raw vector of spec `to` holding the covariance that `theta` holds in spec
# `from`: each block's loadings rotated onto `to`'s triangle, `L Q` with `Q`
# from the LQ decomposition of the rows `to`'s anchors lead.
.lp_rotate <- function(theta, from, to) {
  out <- theta
  bf <- ctsem:::.ctLoadingBlocks(from$laplace$levels[[1]])
  bt <- ctsem:::.ctLoadingBlocks(to$laplace$levels[[1]])
  for (b in seq_along(bf)) {
    Mf <- bf[[b]]$index
    L <- matrix(0, nrow(Mf), ncol(Mf))
    L[Mf > 0L] <- theta[Mf[Mf > 0L]]
    rows <- match(bt[[b]]$rows, bf[[b]]$rows)
    L <- L[rows, , drop = FALSE]
    r <- ncol(L)
    Q <- qr.Q(qr(t(L[seq_len(r), , drop = FALSE])))
    Lt <- L %*% Q
    Mt <- bt[[b]]$index
    out[Mt[Mt > 0L]] <- Lt[Mt > 0L]
  }
  out
}

# A level's raw covariance at `x`, by its effects' names.
.lp_cov <- function(spec, x) {
  level <- spec$laplace$levels[[1]]
  parts <- ctsem:::.ctLevelFactor(level, x)
  (tcrossprod(parts$shared) + diag(parts$own^2))[c("dr", "lev", "mm2", "mm3"),
    c("dr", "lev", "mm2", "mm3")]
}

test_that("a fit starts its loadings along the gradient, whatever the order of the effects", {
  skip_without_julia()
  data <- .lp_data()
  # Loadings that carry the sds, and ones that set correlations.
  for (own in c(FALSE, TRUE)) {
    covs <- lapply(list(1:3, 3:1), function(order) {
      p <- .lp_prep(data, rank = 2L, order = order, popunique = own)
      x <- numeric(ctsem:::.ctBackendNpar(p))
      s <- ctsem:::.ctLoadingGradientStart(p, x, "adjoint", 2)
      level <- s$spec$laplace$levels[[1]]
      L <- ctsem:::.ctLoadingMatrix(ctsem:::.ctLoadingBlocks(level)[[1]], s$values)
      # Two orthogonal directions of length 1, led by the pivots.
      expect_equal(sort(eigen(crossprod(L))$values), c(1, 1))
      expect_equal(ctsem:::.ctLoadingPivots(L)$rows, 1:2)
      expect_true(all(diag(L) > 0))
      expect_equal(s$values[-as.integer(level$load_index)],
        x[-as.integer(level$load_index)])
      # The directions are those in which the log posterior rises fastest: no
      # others of length 1 raise it as much from loadings near zero.
      at <- function(L, size = 0.02) {
        M <- ctsem:::.ctLoadingBlocks(level)[[1]]$index
        y <- s$values
        y[M[M > 0L]] <- size * L[M > 0L]
        ctFitObjective(s$spec, y, gradient = FALSE, cores = 2)$value
      }
      set.seed(1)
      others <- replicate(5, at(ctsem:::.ctLoadingRotate(
        qr.Q(qr(matrix(stats::rnorm(8), 4))), 1:2)))
      expect_true(all(others < at(L)))
      list(cov = .lp_cov(s$spec, s$values), leaders = level$blocks[[1]]$anchors)
    })
    # The passes take the same effects together in either order, so the start
    # is the same to rounding.
    expect_equal(covs[[2]]$cov, covs[[1]]$cov, tolerance = 1e-9, info = paste("own", own))
    expect_identical(covs[[2]]$leaders, covs[[1]]$leaders)
  }
})

test_that("a default start gives each parameter the same value in any order of the variables", {
  skip_without_julia()
  data <- .lp_data()
  starts <- lapply(list(1:3, 3:1), function(order) {
    p <- .lp_prep(data, rank = 2L, order = order, popunique = TRUE)
    npar <- ctsem:::.ctBackendNpar(p)
    set.seed(3)
    x <- ctsem:::.ctJuliaInitialValues(npar, spec = p)
    stats::setNames(x, ctsem:::.ctBackendRawParameterNames(list(model_spec = p), npar))
  })
  expect_setequal(names(starts[[2]]), names(starts[[1]]))
  # Loadings are numbered by dimension and set by the start's own rule.
  keep <- !grepl("^poploading_", names(starts[[1]]))
  expect_identical(starts[[2]][names(starts[[1]])[keep]], starts[[1]][keep])
})

# Where the gradient is no guide the start gives every effect the same shared
# sd, whichever lead. Not zero, where the covariance `L L'` does not respond to
# the loadings.
test_that("every effect's loadings start at one shared sd", {
  skip_without_julia()
  spec <- .lp_prep(.lp_data())
  for (s in list(spec, .lp_anchor(spec, c("mm3", "mm2", "dr")))) {
    block <- ctsem:::.ctLoadingBlocks(s$laplace$levels[[1]])[[1]]
    starts <- lapply(1:2, function(seed) {
      set.seed(seed)
      ctsem:::.ctJuliaInitialValues(ctsem:::.ctBackendNpar(s), spec = s)
    })
    S <- lapply(starts, function(x) tcrossprod(ctsem:::.ctLoadingMatrix(block, x)))
    for (x in S) expect_equal(sqrt(diag(x)), rep(log1p(exp(-1)), 4))
    # In directions of their own.
    expect_gt(max(abs(S[[1]] - S[[2]])), 0.01)
    expect_gt(min(eigen(S[[1]])$values[1:3]), 1e-6)
    expect_lt(max(abs(starts[[1]][-as.integer(s$laplace$levels[[1]]$load_index)])), 0.05)
  }
})

test_that("the objective and the density are the same whichever effects lead", {
  skip_without_julia()
  data <- .lp_data()
  pa <- .lp_prep(data)
  pb <- .lp_anchor(pa, c("mm3", "mm2", "dr"))
  la <- pa$laplace$levels[[1]]
  lb <- pb$laplace$levels[[1]]
  # The anchors lead, the rest follow in the level's order.
  expect_equal(as.character(la$param)[ctsem:::.ctLoadingBlocks(lb)[[1]]$rows],
    c("mm3", "mm2", "dr", "lev"))
  # The last terms are the triangle's. Two leaders a block of rank 3, powers 2
  # and 1: each dimension's first loading, whichever effect it is.
  da <- ctsem:::.ctJuliaDensityPrior(pa)
  db <- ctsem:::.ctJuliaDensityPrior(pb)
  mb <- ctsem:::.ctLoadingBlocks(lb)[[1]]$index
  expect_equal(utils::tail(db$index, 2), c(mb[1, 1], mb[2, 2]))
  expect_equal(utils::tail(db$value, 2),
    sprintf("%d * log(abs(param[%d]))", 2:1, c(mb[1, 1], mb[2, 2])))
  # The rest are the rows': one value an effect and a slope a loading.
  expect_setequal(utils::head(db$index, -2), mb[mb > 0L])
  expect_equal(sum(nzchar(utils::head(db$value, -2))), 4L)
  # None where the loadings have no prior, a fit by maximum likelihood.
  expect_equal(nrow(ctsem:::.ctJuliaDensityPrior(.lp_prep(data, priors = FALSE))), 0L)

  npar <- ctsem:::.ctBackendNpar(pa)
  set.seed(11)
  ta <- stats::rnorm(npar, 0, 0.3)
  tb <- .lp_rotate(ta, pa, pb)
  # Back again is where it started, up to each column's sign.
  back <- .lp_rotate(tb, pb, pa)
  expect_equal(abs(back), abs(ta), tolerance = 1e-10)

  # The objective a fit maximises, the normal prior on the loadings in it, is
  # the same at the same covariance.
  expect_true(all(as.integer(la$load_index) %in% pa$priors$index))
  va <- ctFitObjective(pa, ta, cores = 2)$value
  vb <- ctFitObjective(pb, tb, cores = 2)$value
  expect_equal(vb, va, tolerance = 1e-8)

  # The two densities over the loadings differ by the log Jacobian of the map
  # between the layouts, which differences give.
  free <- sort(as.integer(la$load_index))
  map <- function(x) {
    t <- ta
    t[free] <- x
    .lp_rotate(t, pa, pb)[sort(as.integer(lb$load_index))]
  }
  J <- vapply(seq_along(free), function(j) {
    h <- 1e-6
    xp <- ta[free]; xp[j] <- xp[j] + h
    xm <- ta[free]; xm[j] <- xm[j] - h
    (map(xp) - map(xm)) / (2 * h)
  }, numeric(length(free)))
  logdet <- as.numeric(determinant(J, logarithm = TRUE)$modulus)
  pa$densityprior <- da
  pb$densityprior <- db
  wa <- ctFitObjective(pa, ta, cores = 2)$value
  wb <- ctFitObjective(pb, tb, cores = 2)$value
  expect_equal(abs(wa - wb), abs(logdet), tolerance = 1e-5)
  expect_gt(abs(logdet), 0.01)
})

test_that("draws of the loading prior give every effect the same sd, at any rank", {
  skip_without_julia()
  data <- .lp_data()
  sd <- ctsem:::.ctLoadingPriorSd[["sd"]]
  floor <- ctsem:::.ctLoadingRowFloor
  probs <- c(.1, .25, .5, .75, .9)
  for (rank in 2:3) {
    p <- .lp_anchor(.lp_prep(data, rank = rank), utils::head(c("mm3", "mm2", "dr"), rank))
    level <- p$laplace$levels[[1]]
    block <- ctsem:::.ctLoadingBlocks(level)[[1]]
    set.seed(2)
    n <- 6000L
    draws <- ctsem:::.ctPriorRawDraws(NULL, ctsem:::.ctBackendNpar(p), n,
      spec = p$priors)
    M <- block$index
    s <- vapply(seq_len(nrow(M)), function(i) sqrt(rowSums(
      draws[, M[i, M[i, ] > 0L], drop = FALSE]^2)), numeric(n))
    # The norm's density, by its own integral: half normal, less the share the
    # floor takes near zero.
    f <- function(x) exp(-x^2 / (2 * sd^2)) * (x^2 / (x^2 + floor^2))^((rank - 1) / 2)
    total <- stats::integrate(f, 0, Inf)$value
    for (i in seq_len(ncol(s))) for (q in probs) {
      at <- unname(stats::quantile(s[, i], q))
      expect_equal(stats::integrate(f, 0, at)$value / total, q, tolerance = 0.03 / q,
        info = paste("rank", rank, "effect", i))
    }
    # The draws are of the density the terms and the normal prior make: under
    # it E[x d log p / dx] is -1 for every loading.
    terms <- ctsem:::.ctJuliaDensityPrior(p)
    slope <- -draws / sd^2
    for (k in seq_len(nrow(terms))) slope[, terms$index[k]] <-
      slope[, terms$index[k]] + eval(str2lang(gsub("param\\[([0-9]+)\\]",
        "param[, \\1]", terms$slope[k])), list(param = draws))
    use <- as.integer(level$load_index)
    expect_lt(max(abs(colMeans((draws * slope)[, use]) + 1)), 0.08)
  }
})

test_that("a weakly led triangle is written again on the effects that vary most", {
  skip_without_julia()
  data <- .lp_data()
  p <- .lp_prep(data, priors = FALSE)
  level <- p$laplace$levels[[1]]
  block <- ctsem:::.ctLoadingBlocks(level)[[1]]
  npar <- ctsem:::.ctBackendNpar(p)
  set.seed(4)
  theta <- stats::rnorm(npar, 0, 0.3)
  M <- block$index
  L <- matrix(stats::rnorm(length(M), 0, 0.8), nrow(M), ncol(M))
  L[M == 0L] <- 0
  L[1L, 1L] <- 0.02
  theta[M[M > 0L]] <- L[M > 0L]

  chosen <- ctsem:::.ctLoadingAnchorsChoose(p, theta)
  expect_false(is.null(chosen))
  l2 <- chosen$spec$laplace$levels[[1]]
  b2 <- ctsem:::.ctLoadingBlocks(l2)[[1]]
  # The greedy pivots of the covariance lead, and the weak effect is not first.
  piv <- ctsem:::.ctLoadingPivots(L)
  expect_equal(l2$blocks[[1]]$anchors, as.character(level$param)[block$rows[piv$rows]])
  expect_false(as.character(level$param)[block$rows[1L]] %in% l2$blocks[[1]]$anchors[1L])
  # The same covariance and the same likelihood.
  L2 <- ctsem:::.ctLoadingMatrix(b2, chosen$values)
  S1 <- (L %*% t(L))[order(block$rows), order(block$rows)]
  S2 <- (L2 %*% t(L2))[order(b2$rows), order(b2$rows)]
  expect_equal(S2, S1, tolerance = 1e-10)
  expect_equal(ctFitObjective(chosen$spec, chosen$values, cores = 2)$value,
    ctFitObjective(p, theta, cores = 2)$value, tolerance = 1e-8)
  # A unit's maximum is the same deviation under either triangle: the modes
  # the model has at the point, turned with its dimensions, are the modes the
  # model written again has there, found by its own search.
  module <- ctsem:::.ctJuliaModule(p$project)
  modesat <- function(s, x) as.matrix(ctsem:::.ctBackendJuliaValue(
    module$ctsem_laplace_modes(ctsem:::.ctJuliaObjective(s),
      ctsem:::.ctJuliaNumericVector(x), 1L))$z)
  z1 <- modesat(p, theta)
  z2 <- modesat(chosen$spec, chosen$values)
  expect_gt(max(abs(z2 - z1)), 0.05)
  expect_length(chosen$turns, 1L)
  expect_equal(crossprod(chosen$turns[[1]]), diag(ncol(M)), tolerance = 1e-12)
  held <- list(units = seq_len(nrow(z1)), values = t(z1), at = theta)
  turned <- ctsem:::.ctLoadingModesTurned(ctsem:::.ctJuliaObjective(p), chosen$turns, held)
  expect_equal(t(turned$values), z2, tolerance = 1e-6)
  expect_identical(turned[c("units", "at")], held[c("units", "at")])
  # A column that is not a mode of its unit there, another layout's length,
  # stays as it is beside one that is.
  mixed <- cbind(c(z1[1L, ], NaN), c(z1[2L, -1L], NaN, NaN))
  part <- ctsem:::.ctLoadingModesTurned(ctsem:::.ctJuliaObjective(p), chosen$turns,
    list(units = 1:2, values = mixed))$values
  expect_equal(part[seq_len(ncol(z1)), 1L], z2[1L, ], tolerance = 1e-6)
  expect_identical(part[, 2L], mixed[, 2L])
  expect_true(is.nan(part[ncol(z1) + 1L, 1L]))
  # Nothing held, nothing turned; and the specification written again has no
  # known modes of the old triangle.
  expect_null(ctsem:::.ctLoadingModesTurned(ctsem:::.ctJuliaObjective(p), chosen$turns, NULL))
  expect_null(chosen$spec$laplace$known)
  # A triangle its pivots already lead stays as it is.
  expect_null(ctsem:::.ctLoadingAnchorsChoose(chosen$spec, chosen$values))
  # What a checkpoint keeps of the choice writes the same triangle again.
  kept <- ctsem:::.ctLoadingLeadersKept(chosen$spec)
  expect_equal(ctsem:::.ctLoadingLeadersSet(p, kept)$laplace$levels,
    chosen$spec$laplace$levels)
  expect_null(ctsem:::.ctLoadingLeadersKept(p))
  expect_identical(ctsem:::.ctLoadingLeadersSet(p, NULL), p)
})

test_that("a fit led by an effect that barely varies is written again where it is", {
  skip_without_julia()
  # The intercepts alone vary, so the data inform every effect's spread, and
  # the one that leads the triangle in the model's order is made to barely
  # vary between persons. (Anchors are chosen on the raw loadings, the scale
  # the prior and the sampler work on: a random drift whose spread the data
  # leave to the prior can lead there with the largest loading.)
  m <- .lp_model(dr = "dr")
  spec <- suppressMessages(ctFit(.lp_data(), m, backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 2, priors = TRUE, poprank = 2))
  first <- as.character(spec$laplace$levels[[1]]$param)[1L]
  data <- .lp_data(nsub = 60L, weak = first)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(c(path, paste0(path, ".hessian"))), add = TRUE)
  # The fit's own start would choose other leaders already, so the fit is given
  # the start in directions at random.
  led <- ctsem:::.ctLoadingGradientStart(spec, numeric(ctsem:::.ctBackendNpar(spec)),
    "adjoint", 2)
  expect_length(led$spec$laplace$levels[[1]]$blocks[[1]]$anchors, 2L)
  local_mocked_bindings(.ctLoadingGradientStart = function(...) NULL)
  # The stages of the fit, and the triangles each was run on.
  stages <- list()
  optimise <- ctsem:::.ctJuliaOptimise
  local_mocked_bindings(.ctJuliaOptimise = function(model_spec, start, ...) {
    result <- optimise(model_spec, start, ...)
    stages[[length(stages) + 1L]] <<- list(
      leaders = ctsem:::.ctLoadingLeadersKept(model_spec),
      hessians = as.integer(result$newton_hessians),
      handed = list(...)$resume, spec = model_spec, start = as.numeric(start))
    result
  })
  fitto <- function() suppressWarnings(ctFit(data, m, backend = "julia",
    intoverpop = "laplace", cores = 2, priors = TRUE, poprank = 2,
    optimcontrol = list(checkpoint = path)))
  cache <- ctsem:::.ct_julia_cache$objectives
  cachedbefore <- ls(cache, all.names = TRUE)
  fit <- suppressMessages(fitto())
  expect_true(isTRUE(fit$optim$reanchored))
  # The objective on the triangle the fit left does not stay in the cache
  # (`settle()` in `.ctJuliaOptimiseFit()`): what the cache gained is the
  # fit's own.
  gained <- setdiff(ls(cache, all.names = TRUE), cachedbefore)
  expect_gt(length(gained), 0L)
  expect_length(gained[!ctsem:::.ctJuliaKeyIn(gained,
    ctsem:::.ctJuliaObjectiveKeys(fit))], 0L)
  # The choice comes before any Hessian: every one is formed on the triangle
  # the fit reports.
  chosen <- vapply(stages, function(s) !is.null(s$leaders), logical(1))
  hessians <- vapply(stages, function(s) sum(s$hessians), numeric(1))
  expect_true(any(!chosen) && any(chosen))
  expect_equal(sum(hessians[!chosen]), 0)
  expect_gt(sum(hessians[chosen]), 0)
  # The stage on the chosen triangle is handed every person's maximum from the
  # stage before, turned with the dimensions: the maxima the model written
  # again has where that stage starts.
  onchosen <- stages[[which(chosen)[1L]]]
  expect_identical(sort(as.integer(onchosen$handed$units)), seq_len(60L))
  module <- ctsem:::.ctJuliaModule(onchosen$spec$project)
  z <- as.matrix(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_modes(
    ctsem:::.ctJuliaObjective(structure(onchosen$spec,
      class = c("ctJuliaModel", "ctFitModel"))),
    ctsem:::.ctJuliaNumericVector(onchosen$start), 1L))$z)
  handed <- t(as.matrix(onchosen$handed$values))[order(as.integer(onchosen$handed$units)), ,
    drop = FALSE]
  expect_gt(max(abs(z)), 0.05)
  expect_equal(unname(handed[, seq_len(ncol(z)), drop = FALSE]), unname(z), tolerance = 1e-5)
  level <- fit$model_spec$laplace$levels[[1]]
  anchors <- level$blocks[[1]]$anchors
  expect_length(anchors, 2L)
  expect_false(first %in% anchors)
  block <- ctsem:::.ctLoadingBlocks(level)[[1]]
  L <- ctsem:::.ctLoadingMatrix(block, fit$estimate$raw)
  piv <- ctsem:::.ctLoadingPivots(L)
  expect_true(all(diag(L[1:2, , drop = FALSE])^2 >=
    ctsem:::.ctLoadingAnchorBar * piv$pivots))
  # The estimate is a maximum of the objective in the model's order too, so
  # the leading effects change nothing it describes.
  prepared <- suppressMessages(ctFit(data, m, backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 2, priors = TRUE, poprank = 2))
  own <- .lp_rotate(fit$estimate$raw, fit$model_spec, prepared)
  there <- ctFitObjective(prepared, own, cores = 2)
  here <- ctFitObjective(fit, fit$estimate$raw, cores = 2)
  expect_equal(there$value, here$value, tolerance = 1e-8)
  # The Jacobian's slope there would be one over the leading loading, over 100.
  expect_lt(max(abs(there$gradient)), 0.1)

  # A sampler's target has the triangle's Jacobian, which the fit's objective
  # does not.
  density <- ctsem:::.ctJuliaDensityPrior(fit$model_spec)
  expect_false(any(duplicated(utils::head(density$index, -1))))
  expect_null(fit$model_spec$densityprior)
  engine <- function(objective) ctsem:::.ctJuliaCall(
    "ContinuousTimeSEM._ctsem_log_prior",
    ctsem:::.ctJuliaCall("getproperty", objective, as.name("objective")),
    ctsem:::.ctJuliaNumericVector(fit$estimate$raw))
  sampled <- ctsem:::.ctBackendSampleObjective(fit, list(state_explicit = FALSE))
  expect_equal(engine(sampled) - engine(ctsem:::.ctJuliaObjective(fit)),
    log(abs(L[1, 1])) - sum(log(rowSums(L^2) + ctsem:::.ctLoadingRowFloor^2)) / 2,
    tolerance = 1e-10)

  # So has the density 'checked' integrates over, and not what the default
  # intervals read. The fit keeps its own Hessian under either.
  terms <- integer()
  lpg <- ctsem:::.ctBackendLpgFunc
  local_mocked_bindings(.ctBackendLpgFunc = function(fit, ...) {
    terms <<- c(terms, NROW(fit$model_spec$densityprior))
    lpg(fit, ...)
  })
  for (method in c("checked", "hessian")) {
    terms <- integer()
    set.seed(3)
    other <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, method, cores = 2)))
    expect_equal(any(terms == nrow(density)), method == "checked", info = method)
    expect_equal(other$uncertainty$hessian, fit$uncertainty$hessian,
      tolerance = 1e-6, info = method)
    expect_true(all(is.finite(other$estimate$se)), info = method)
  }

  # A resume reads the loadings on the triangle they were written on.
  stages <- list()
  expect_message(second <- fitto(), "Resuming from the checkpoint")
  expect_equal(second$model_spec$laplace$levels[[1]]$blocks[[1]]$anchors, anchors)
  expect_equal(second$estimate$raw, fit$estimate$raw, tolerance = 1e-4)
  expect_true(all(vapply(stages, function(s) !is.null(s$leaders), logical(1))))
  # The summary states the rank, and names no loading or leading effect.
  note <- summary(fit)$popsdNote
  expect_match(note, "vary along 2 shared dimensions, so their correlation matrix has rank 2",
    fixed = TRUE)
  expect_false(grepl("loading|lead", note))
})
