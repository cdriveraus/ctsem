# The loading prior of a reduced-rank level under priors = TRUE, and the
# effects that lead its triangle (R/ctPopBlocks.R, `.ctLoadingLeaders()`;
# `prior_logabs_index` in the engine).
#
# Independent normal loadings on the triangle gave the j-th leading effect j
# loadings where the rest have the rank, so its prior variance was j / rank of
# theirs, and which effects that was depended on the order of the model's
# parameters. The triangle's Jacobian makes the prior on the covariance that of
# a loading matrix with no zeros. Checked two ways that do not share the
# formula: the objective at one covariance in two anchorings differs by the log
# Jacobian of the map between the two layouts, taken by differences; and draws
# of the prior give every effect the same variance.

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

.lp_model <- function(dr = "dr||TRUE") suppressMessages(ctModel(type = "ct",
  manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta",
  LAMBDA = matrix(c(1, 0.8, 1.2)), DRIFT = matrix(dr),
  CINT = matrix("lev||TRUE"), DIFFUSION = matrix("q"),
  MANIFESTVAR = matrix(c("e1", 0, 0, 0, "e2", 0, 0, 0, "e3"), 3),
  MANIFESTMEANS = matrix(c(0, "mm2||TRUE", "mm3||TRUE")), T0MEANS = matrix(0),
  T0VAR = matrix(1)))

.lp_prep <- function(data, anchors = NULL, priors = TRUE, rank = 3L) {
  block <- list(rank = rank, effects = TRUE)
  if (!is.null(anchors)) block$anchors <- anchors
  suppressMessages(ctFit(data, .lp_model(), backend = "julia",
    intoverpop = "laplace", fit = FALSE, cores = 2, priors = priors,
    popblocks = list(all = block)))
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

test_that("the loading prior is the same whichever effects lead the triangle", {
  skip_without_julia()
  data <- .lp_data()
  pa <- .lp_prep(data)
  pb <- .lp_prep(data, anchors = c("mm3", "mm2", "dr"))
  la <- pa$laplace$levels[[1]]
  lb <- pb$laplace$levels[[1]]
  # The anchors lead, the rest follow in the level's order.
  expect_equal(as.character(la$param)[ctsem:::.ctLoadingBlocks(lb)[[1]]$rows],
    c("mm3", "mm2", "dr", "lev"))
  # Two leaders a block of rank 3, powers 2 and 1: each dimension's first
  # loading, whichever effect it is.
  expect_equal(pa$priors$logabs_power, c(2, 1))
  expect_equal(pb$priors$logabs_power, c(2, 1))
  mb <- ctsem:::.ctLoadingBlocks(lb)[[1]]$index
  expect_equal(pb$priors$logabs_index, c(mb[1, 1], mb[2, 2]))

  npar <- ctsem:::.ctBackendNpar(pa)
  set.seed(11)
  ta <- stats::rnorm(npar, 0, 0.3)
  tb <- .lp_rotate(ta, pa, pb)
  # Back again is where it started, up to each column's sign.
  back <- .lp_rotate(tb, pb, pa)
  expect_equal(abs(back), abs(ta), tolerance = 1e-10)

  # The likelihood is the same at the same covariance.
  qa <- .lp_prep(data, priors = FALSE)
  qb <- .lp_prep(data, anchors = c("mm3", "mm2", "dr"), priors = FALSE)
  va <- ctJuliaEvaluate(qa, ta, cores = 2)$value
  vb <- ctJuliaEvaluate(qb, tb, cores = 2)$value
  expect_equal(vb, va, tolerance = 1e-8)

  # With the prior, the two densities over the loadings differ by the log
  # Jacobian of the map between the layouts, which differences give.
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
  wa <- ctJuliaEvaluate(pa, ta, cores = 2)$value
  wb <- ctJuliaEvaluate(pb, tb, cores = 2)$value
  expect_equal(abs(wa - wb), abs(logdet), tolerance = 1e-5)
  expect_gt(abs(logdet), 0.01)
})

test_that("draws of the loading prior give every effect the same variance", {
  skip_without_julia()
  data <- .lp_data()
  p <- .lp_prep(data, anchors = c("mm3", "mm2", "dr"))
  level <- p$laplace$levels[[1]]
  block <- ctsem:::.ctLoadingBlocks(level)[[1]]
  set.seed(2)
  n <- 6000L
  draws <- ctsem:::.ctPriorRawDraws(NULL, ctsem:::.ctBackendNpar(p), n,
    spec = p$priors)
  M <- block$index
  v <- vapply(seq_len(nrow(M)), function(i) rowSums(
    draws[, M[i, M[i, ] > 0L], drop = FALSE]^2), numeric(n))
  # Each effect's variance is chi-square on 3 over 3: mean 1, variance 2 / 3.
  # Independent normals on the triangle gave the first anchor mean 1 / 3.
  expect_true(all(abs(colMeans(v) - 1) < 0.06))
  expect_true(all(abs(apply(v, 2, stats::var) - 2 / 3) < 0.12))
})

test_that("anchors are refused unless they are the block's own effects", {
  skip_without_julia()
  data <- .lp_data()
  expect_error(.lp_prep(data, anchors = c("mm3", "nope")), "anchors")
  expect_error(.lp_prep(data, anchors = c("mm3", "mm3")), "anchors")
  expect_error(.lp_prep(data, anchors = c("mm3", "mm2", "dr", "lev"), rank = 2L),
    "anchors")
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
  expect_equal(ctJuliaEvaluate(chosen$spec, chosen$values, cores = 2)$value,
    ctJuliaEvaluate(p, theta, cores = 2)$value, tolerance = 1e-8)
  # A triangle its pivots already lead stays as it is.
  expect_null(ctsem:::.ctLoadingAnchorsChoose(chosen$spec, chosen$values))
  expect_match(ctsem:::.ctLoadingAnchorsNote(chosen$spec),
    paste(l2$blocks[[1]]$anchors, collapse = ", "), fixed = TRUE)
})

test_that("a fit led by an effect that barely varies is written again and redone", {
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
  fit <- suppressWarnings(suppressMessages(ctFit(data, m, backend = "julia",
    intoverpop = "laplace", cores = 2, priors = TRUE, poprank = 2)))
  expect_true(isTRUE(fit$optim$reanchored))
  level <- fit$model_spec$laplace$levels[[1]]
  anchors <- level$blocks[[1]]$anchors
  expect_length(anchors, 2L)
  expect_false(first %in% anchors)
  block <- ctsem:::.ctLoadingBlocks(level)[[1]]
  L <- ctsem:::.ctLoadingMatrix(block, fit$estimate$raw)
  piv <- ctsem:::.ctLoadingPivots(L)
  expect_true(all(diag(L[1:2, , drop = FALSE])^2 >=
    ctsem:::.ctLoadingAnchorBar * piv$pivots))
  expect_true(is.finite(fit$estimate$loglik))
  expect_match(summary(fit)$popsdNote, anchors[1L], fixed = TRUE)
})
