# ctFit(stationary = TRUE): each subject's latent processes start from the
# distribution DRIFT, CINT and DIFFUSION settle into, in place of T0MEANS and
# T0VAR. The moments are checked against that distribution worked out here by
# a Kronecker solve -- not by the engine's Lyapunov solver or its intercept
# solve -- at the filter's first prior, per subject when a TI predictor moves
# CINT, and in what the summary reports. Where the drift's time scale passes
# the longest subject span the start is instead integrated over a horizon that
# falls to ten times that span, which gives a drift with no stationary
# distribution a start, checked by matrix exponentials. The reverse pass is
# checked against forward mode, and each refusal by the setting or cell that
# causes it.

skip_without_julia()

# Two latents, a DRIFT cell written by a PARS transform (so the predict group
# has to run before the stationary moments read it), and a TI predictor on
# CINT (so subjects have different stationary means).
.stat_model <- function(type = "ct",
    DRIFT = matrix(c("d11", "d21", "PARS[1,1]", "d22"), 2, 2),
    PARS = matrix("p1", 1, 1)) {
  # The effect is set below; ctModel warns that none is, first.
  m <- suppressWarnings(suppressMessages(ctModel(type = type, LAMBDA = diag(2),
    latentNames = c("a", "b"), manifestNames = c("y1", "y2"),
    DRIFT = DRIFT, PARS = PARS, MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.3, 2), CINT = matrix(c("c1", "c2"), 2, 1),
    n.TIpred = 1, TIpredNames = "g", tipredDefault = FALSE, silent = TRUE)))
  m$pars$indvarying <- FALSE
  m$pars$g_effect[m$pars$param %in% "c1"] <- TRUE
  m
}

.stat_data <- function(nsubjects = 8, seed = 3) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(nsubjects), function(i) {
    time <- cumsum(c(0, stats::rexp(3, 1)))
    data.frame(id = i, time = time, y1 = stats::rnorm(4), y2 = stats::rnorm(4),
      g = i / nsubjects - 0.5)
  }))
}

# The stationary moments by Kronecker solve.
.stat_moments <- function(A, cint, Q) {
  n <- nrow(A)
  list(mean = -solve(A, cint), cov = matrix(-solve(kronecker(diag(n), A) +
    kronecker(A, diag(n)), as.numeric(Q)), n, n))
}

# One materialised matrix from the engine's summary layout, its
# state-dependent cells at `state` where given.
.stat_matrices <- function(spec, raw, tipreds = NULL, state = NULL) {
  objective <- ctsem:::.ctJuliaObjective(spec)
  layout <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_parameter_layout",
    objective)
  arguments <- list("ContinuousTimeSEM.ctsem_parameter_matrices", objective,
    ctsem:::.ctJuliaNumericVector(raw))
  if (length(tipreds)) arguments$tipreds <- ctsem:::.ctJuliaVector(tipreds)
  if (length(state)) arguments$state <- ctsem:::.ctJuliaNumericVector(state)
  flat <- as.numeric(do.call(ctsem:::.ctJuliaCall, arguments))
  function(name) {
    i <- which(unlist(layout$matrix) == name)
    nr <- unlist(layout$nrow)[i]
    matrix(flat[unlist(layout$offset)[i] + seq_len(nr * unlist(layout$ncol)[i])],
      nr)
  }
}

test_that("each subject starts from the stationary distribution of its own dynamics", {
  m <- .stat_model()
  dat <- .stat_data()
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE,
    stationary = TRUE))
  expect_true(spec$stationary)
  t0 <- spec$parameter_table$matrix %in% c("T0MEANS", "T0VAR")
  expect_true(all(is.na(spec$parameter_table$parnumber[t0])))

  npar <- ctsem:::.ctBackendNpar(spec)
  set.seed(5)
  raw <- stats::rnorm(npar, 0, .3)
  k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman",
    ctsem:::.ctJuliaObjective(spec), ctsem:::.ctJuliaNumericVector(raw))
  first <- match(unique(k$subject), k$subject)
  means <- vector("list", length(first))
  for (i in seq_along(first)) {
    get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
    expected <- .stat_moments(get("DRIFT"), get("CINT"), get("DIFFUSIONcov"))
    expect_equal(k$eta[1, first[i], ], as.numeric(expected$mean),
      tolerance = 1e-8)
    expect_equal(k$etacov[1, first[i], , ], expected$cov, tolerance = 1e-8)
    # The summary reports the same start the filter used.
    expect_equal(as.numeric(get("T0MEANS")), as.numeric(expected$mean),
      tolerance = 1e-8)
    expect_equal(get("T0cov"), expected$cov, tolerance = 1e-8)
    means[[i]] <- expected$mean
  }
  # The TI predictor really did move the start, or the loop above proved
  # nothing per subject.
  expect_gt(abs(means[[1]][1] - means[[length(means)]][1]), 1e-3)
})

test_that("the reverse pass differentiates the stationary start", {
  m <- .stat_model()
  spec <- suppressMessages(ctFit(.stat_data(), m, backend = "julia",
    fit = FALSE, stationary = TRUE))
  npar <- ctsem:::.ctBackendNpar(spec)
  set.seed(6)
  raw <- stats::rnorm(npar, 0, .3)
  adjoint <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "adjoint")$gradient)
  forward <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "forward")$gradient)
  expect_equal(adjoint, forward, tolerance = 1e-9)
  # Every parameter the start reads has a gradient through it, so a dropped
  # term would show; and none is exactly zero by accident of the data.
  expect_true(all(abs(adjoint) > 0))
  objective <- ctsem:::.ctJuliaObjective(spec)
  over_reverse <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian",
    objective, ctsem:::.ctJuliaNumericVector(raw))
  over_forward <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian_forward",
    objective, ctsem:::.ctJuliaNumericVector(raw))
  expect_equal(as.numeric(over_reverse), as.numeric(over_forward),
    tolerance = 1e-8)
})

# The moments at `H` of a process begun at zero, `int_0^H e^{As} Q e^{A's} ds`
# and `int_0^H e^{As} ds c`, through the eigenvectors of A: with A = S L S^-1,
# entry (i, j) of S^-1 Q S^-* integrates to (exp(s H) - 1) / s, s the sum of
# the i-th eigenvalue and the j-th's conjugate.
.stat_horizon_moments <- function(A, cint, Q, H) {
  e <- eigen(A)
  S <- e$vectors
  Si <- solve(S)
  l <- e$values
  s <- outer(l, Conj(l), "+")
  V <- S %*% ((Si %*% Q %*% t(Conj(Si))) * (exp(s * H) - 1) / s) %*% t(Conj(S))
  Phi <- S %*% diag((exp(l * H) - 1) / l, length(l)) %*% Si
  list(mean = Re(as.numeric(Phi %*% cint)), cov = Re((V + t(Conj(V))) / 2))
}

test_that("past the edge the start is integrated over ten times the longest span", {
  m <- .stat_model()
  dat <- .stat_data()
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE,
    stationary = TRUE))
  H <- 10 * max(tapply(dat$time, dat$id, function(t) diff(range(t))))
  expect_equal(spec$t0horizon, H)
  # Data with a single time each have no span: the stationary moments as such.
  one <- dat[!duplicated(dat$id), ]
  expect_identical(ctsem:::.ctStationaryHorizon(one, m), Inf)

  # Cross effects large enough for an eigenvalue of DRIFT past zero, where
  # there is no stationary distribution.
  npar <- ctsem:::.ctBackendNpar(spec)
  table <- spec$parameter_table
  cross <- unique(table$parnumber[table$param %in% c("d21", "p1")])
  raw <- numeric(npar)
  edge <- NA
  for (v in seq(0.5, 3, by = 0.05)) {
    raw[cross] <- v
    A <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[1, ])("DRIFT")
    edge <- max(Re(eigen(A, only.values = TRUE)$values))
    if (edge > 0.02) break
  }
  expect_gt(edge, 0.02)
  expect_lt(edge * H, 30)
  k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman",
    ctsem:::.ctJuliaObjective(spec), ctsem:::.ctJuliaNumericVector(raw))
  first <- match(unique(k$subject), k$subject)
  for (i in c(1, length(first))) {
    get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
    expected <- .stat_horizon_moments(get("DRIFT"), get("CINT"), get("DIFFUSIONcov"), H)
    expect_equal(k$eta[1, first[i], ], expected$mean, tolerance = 1e-8)
    expect_equal(k$etacov[1, first[i], , ], expected$cov, tolerance = 1e-8)
    expect_equal(as.numeric(get("T0MEANS")), expected$mean, tolerance = 1e-8)
    expect_equal(get("T0cov"), expected$cov, tolerance = 1e-8)
  }
  at <- as.numeric(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_stationary_horizon",
    ctsem:::.ctJuliaObjective(spec), ctsem:::.ctJuliaNumericVector(raw)))
  expect_equal(at, c(Inf, H))
  expect_match(ctsem:::.ctStationaryHorizonNote(spec, raw),
    "no stationary distribution")
  out <- ctFitObjective(spec, raw, gradient = TRUE, gradient_method = "adjoint")
  expect_true(is.finite(out$value))
  forward <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "forward")$gradient)
  expect_equal(as.numeric(out$gradient), forward, tolerance = 1e-9)
})

test_that("the start is the stationary one while the drift settles within the span, then falls to the horizon", {
  m <- .stat_model()
  dat <- .stat_data()
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE,
    stationary = TRUE))
  H <- spec$t0horizon
  npar <- ctsem:::.ctBackendNpar(spec)
  set.seed(5)
  raw <- stats::rnorm(npar, 0, .3)
  # The drift's time scale, 2 ||P||_F with A P + P A' + I = 0.
  timescale <- function(A) 2 * norm(.stat_moments(A, c(0, 0), diag(2))$cov, "F")
  get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[1, ])
  expect_lt(timescale(get("DRIFT")), H / 10)
  # Settled within the span: the start is the stationary one, to the bit.
  none <- spec
  none$t0horizon <- NULL
  expect_identical(ctFitObjective(spec, raw, gradient = FALSE)$value,
    ctFitObjective(none, raw, gradient = FALSE)$value)
  expect_null(ctsem:::.ctStationaryHorizonNote(spec, raw))

  # Slower auto effects, until the time scale is half way between one span
  # and ten, where the horizon is H (1 + e^q), q = 1/u - 1/(1 - u).
  table <- spec$parameter_table
  auto <- unique(table$parnumber[table$param %in% c("d11", "d22")])
  uat <- function(v) {
    raw[auto] <- v
    A <- .stat_matrices(spec, raw)("DRIFT")
    if (max(Re(eigen(A, only.values = TRUE)$values)) >= 0) return(Inf)
    (timescale(A) - H / 10) / (0.9 * H)
  }
  lo <- 0
  hi <- 12
  expect_lt(uat(lo), 0.5)
  expect_gt(uat(hi), 0.5)
  for (i in 1:30) {
    mid <- (lo + hi) / 2
    if (uat(mid) < 0.5) lo <- mid else hi <- mid
  }
  raw[auto] <- lo
  u <- uat(lo)
  expect_gt(u, 0.45)
  expect_lt(u, 0.55)
  h <- H * (1 + exp(1 / u - 1 / (1 - u)))
  # What a fit reports at such an estimate: the time scale and horizon the
  # filter takes, and the line that says so.
  at <- as.numeric(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_stationary_horizon",
    ctsem:::.ctJuliaObjective(spec), ctsem:::.ctJuliaNumericVector(raw)))
  expect_equal(at, c(timescale(.stat_matrices(spec, raw)("DRIFT")), h),
    tolerance = 1e-8)
  expect_match(ctsem:::.ctStationaryHorizonNote(spec, raw),
    "take [0-9.]+ time units to settle, longer than the longest subject span")
  k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman",
    ctsem:::.ctJuliaObjective(spec), ctsem:::.ctJuliaNumericVector(raw))
  first <- match(unique(k$subject), k$subject)
  for (i in c(1, length(first))) {
    get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
    expected <- .stat_horizon_moments(get("DRIFT"), get("CINT"), get("DIFFUSIONcov"), h)
    expect_equal(k$eta[1, first[i], ], expected$mean, tolerance = 1e-8)
    expect_equal(k$etacov[1, first[i], , ], expected$cov, tolerance = 1e-8)
  }
  adjoint <- as.numeric(ctFitObjective(spec, raw, gradient_method = "adjoint")$gradient)
  forward <- as.numeric(ctFitObjective(spec, raw, gradient_method = "forward")$gradient)
  expect_equal(adjoint, forward, tolerance = 1e-9)
})

test_that("a fit says when the processes at its estimate are too slow for a stationary start", {
  dat <- .stat_data()
  span <- max(tapply(dat$time, dat$id, function(t) diff(range(t))))
  # A drift fixed at five spans a process: slower than the span, so the start
  # is the horizon's at any estimate.
  slow <- .stat_model(DRIFT = diag(-1 / (5 * span), 2), PARS = NULL)
  said <- testthat::capture_messages(ctFit(dat, slow, backend = "julia",
    stationary = TRUE, cores = 1, optimcontrol = list(estonly = TRUE)))
  expect_length(grep("^Stationary start: the processes at the estimate take",
    said), 1L)
})

test_that("stationary = TRUE is refused where there is no one distribution to start from", {
  dat <- .stat_data(4)
  prep <- function(m, ...) suppressMessages(ctFit(dat, m, backend = "julia",
    fit = FALSE, stationary = TRUE, ...))
  expect_error(suppressMessages(ctFit(dat, .stat_model(), backend = "stan",
    fit = FALSE, stationary = TRUE)), "needs backend = 'julia'")
  expect_error(prep(.stat_model(type = "dt")), "continuous time")
  expect_error(suppressMessages(ctFit(dat, .stat_model(), backend = "julia",
    fit = FALSE, stationary = NA)), "TRUE or FALSE")

  # A state reaching DRIFT through PARS.
  statedep <- .stat_model(PARS = matrix(c("p1", "p1 * b"), 2, 1),
    DRIFT = matrix(c("d11", "d21", "PARS[2,1]", "d22"), 2, 2))
  expect_error(prep(statedep), "DRIFT\\[1,2\\] depend on the latent states")

  # A latent that never settles while noise moves it: a random walk.
  static <- .stat_model()
  rows <- static$pars$matrix %in% "DRIFT" & static$pars$row == 2
  static$pars$param[rows] <- NA
  static$pars$value[rows] <- 0
  expect_error(prep(static), "keeps b from settling while DIFFUSION moves it")
  # Nor does a clock with noise, which used to evaluate to NaN.
  expect_error(prep(.stat_model(DRIFT = matrix(c(0, 1, -1, 0), 2, 2))),
    "keeps a, b from settling while DIFFUSION moves it")

  # A single stationary element in a latent that depends on one that never
  # settles: a is driven by b, a random walk.
  walk <- .stat_model()
  rows <- walk$pars$matrix %in% "DRIFT" & walk$pars$row == 2
  walk$pars$param[rows] <- NA
  walk$pars$value[rows] <- 0
  walk$pars$param[walk$pars$matrix %in% "T0MEANS" & walk$pars$row == 1] <- "stationary"
  expect_error(suppressMessages(ctFit(dat, walk, backend = "julia", fit = FALSE)),
    "depend on b, which DRIFT, as fixed, keeps from settling while DIFFUSION moves it")
})

# Single elements: T0MEANS and T0VAR cells named 'stationary', on the model
# above -- a driven by b through PARS, and a TI predictor on a's CINT, so the
# stationary moments are the joint system's and differ by subject.
.stat_marked <- function(T0MEANS = c("stationary", "t0b"),
    T0VAR = matrix(c("stationary", "t0ab", 0, "t0bb"), 2, 2), type = "ct") {
  m <- .stat_model(type = type)
  for (cell in list(list("T0MEANS", matrix(T0MEANS, 2, 1)), list("T0VAR", T0VAR))) {
    for (r in 1:2) for (c in 1:ncol(cell[[2]])) {
      k <- m$pars$matrix %in% cell[[1]] & m$pars$row == r & m$pars$col == c
      if (!any(k)) next
      value <- cell[[2]][r, c]
      if (value %in% "0") {
        m$pars$param[k] <- NA
        m$pars$value[k] <- 0
      } else {
        m$pars$param[k] <- value
        m$pars$value[k] <- NA
      }
    }
  }
  m
}

.stat_names <- function(spec) as.character(ctsem:::.ctBackendRawParameterNames(
  list(model_spec = spec), ctsem:::.ctBackendNpar(spec)))

test_that("a 'stationary' element is the stationary distribution given its driver's start", {
  # a is marked and b, which drives it and settles, starts as written: a
  # starts at the joint stationary distribution conditioned on b's start,
  # mean mu_a + R (x_b - mu_b) and variance S_aa - R S_ba + R P_bb R, with
  # covariance R P_bb with b, R = S_ab / S_bb.
  dat <- .stat_data()
  spec <- suppressMessages(ctFit(dat, .stat_marked(), backend = "julia", fit = FALSE))
  expect_false(isTRUE(spec$stationary))
  expect_equal(as.logical(spec$t0stationary$given_mean), c(FALSE, TRUE))
  expect_equal(as.logical(spec$t0stationary$given_cov), c(FALSE, TRUE))
  free <- suppressMessages(ctFit(dat, .stat_marked(T0MEANS = c("t0a", "t0b"),
    T0VAR = matrix(c("t0aa", "t0ab", 0, "t0bb"), 2, 2)), backend = "julia", fit = FALSE))
  nm <- .stat_names(spec)
  nf <- .stat_names(free)
  # The marked cells, and a's covariance with b, are no longer parameters;
  # nothing else changed.
  expect_setequal(setdiff(nf, nm), c("t0a", "t0aa", "t0ab"))
  set.seed(7)
  rawf <- setNames(stats::rnorm(length(nf), 0, .3), nf)
  raw <- unname(rawf[nm])
  rawf <- unname(rawf)

  objective <- ctsem:::.ctJuliaObjective(spec)
  k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman", objective,
    ctsem:::.ctJuliaNumericVector(raw))
  kf <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman",
    ctsem:::.ctJuliaObjective(free), ctsem:::.ctJuliaNumericVector(rawf))
  first <- match(unique(k$subject), k$subject)
  for (i in seq_along(first)) {
    get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
    S <- .stat_moments(get("DRIFT"), get("CINT"), get("DIFFUSIONcov"))
    f <- first[i]
    # b as written.
    xb <- kf$eta[1, f, 2]
    Pbb <- kf$etacov[1, f, 2, 2]
    expect_equal(k$eta[1, f, 2], xb, tolerance = 1e-10)
    expect_equal(k$etacov[1, f, 2, 2], Pbb, tolerance = 1e-10)
    # a: the joint stationary distribution given b's start.
    R <- S$cov[1, 2] / S$cov[2, 2]
    expect_equal(k$eta[1, f, 1], S$mean[1] + R * (xb - S$mean[2]), tolerance = 1e-8)
    expect_equal(k$etacov[1, f, 1, 1], S$cov[1, 1] - R * S$cov[2, 1] + R^2 * Pbb,
      tolerance = 1e-8)
    expect_equal(k$etacov[1, f, 1, 2], R * Pbb, tolerance = 1e-8)
    # The summary reports the start the filter used.
    expect_equal(as.numeric(get("T0MEANS")), k$eta[1, f, ], tolerance = 1e-8)
    expect_equal(get("T0cov"), k$etacov[1, f, , ], tolerance = 1e-8)
  }
  expect_gt(abs(k$etacov[1, 1, 1, 2]), 1e-6)

  adjoint <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "adjoint")$gradient)
  forward <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "forward")$gradient)
  expect_equal(adjoint, forward, tolerance = 1e-9)
})

test_that("a stationary block beside a settling driver and a clock is conditioned on their starts", {
  # a and b one marked block, a's mean marked too; z drives a, settles and
  # carries noise, and starts as written; a clock pair drives a and z. The
  # block starts at the closure's stationary distribution given the start of
  # z and the clock: with D the closure's path on the clock (A D - D Om = -B),
  # k its settled means (A k = D c_clock - c), S its noise's stationary
  # covariance and R regressions in S, a's mean is k_a + D_a c0 + R (x_G -
  # k_G - D_G c0) over G = (b, z), and the block's covariance S_BB - R S_zB
  # + E P_UU E', with E = (D_B - R D_z, R) over U = (clock, z) and R the
  # block's regression on z. Without the clock the same with D = 0. Worked
  # out here by Kronecker solves, not by the engine's own.
  set.seed(5)
  dat <- do.call(rbind, lapply(1:6, function(i) {
    time <- cumsum(c(0, stats::rexp(3, 1)))
    data.frame(id = i, time = time, y1 = stats::rnorm(4), y2 = stats::rnorm(4),
      y3 = stats::rnorm(4), g = i / 6 - 0.5)
  }))
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(3),
    latentNames = c("a", "b", "z"), manifestNames = c("y1", "y2", "y3"),
    DRIFT = matrix(c("d11", "d21", 0, "d12", "d22", 0, "d13", 0, "d33"), 3, 3),
    MANIFESTMEANS = matrix(0, 3, 1), MANIFESTVAR = diag(.3, 3),
    CINT = matrix(c("c1", "c2", "c3"), 3, 1),
    T0MEANS = matrix(c("stationary", "t0b", "t0z"), 3, 1),
    T0VAR = matrix(c("stationary", "stationary", "t0za", 0, "stationary", 0, 0, 0, "t0zz"),
      3, 3),
    n.TIpred = 1, TIpredNames = "g", tipredDefault = FALSE, silent = TRUE)))
  m$pars$indvarying <- FALSE
  m$pars$g_effect[m$pars$param %in% c("c1", "c3")] <- TRUE
  for (clock in c(FALSE, TRUE)) {
    model <- if (clock) ctModelPeriodicComponent(m, 24, indices = c(1, 3)) else m
    spec <- suppressMessages(ctFit(dat, model, backend = "julia", fit = FALSE))
    nl <- if (clock) 5 else 3
    expect_equal(as.logical(spec$t0stationary$given_mean), c(FALSE, TRUE, TRUE,
      rep(FALSE, nl - 3)))
    expect_equal(as.logical(spec$t0stationary$given_cov), c(FALSE, FALSE, TRUE,
      rep(FALSE, nl - 3)))
    # The block's covariance with z is the conditioning's, not a parameter.
    expect_false("t0za" %in% .stat_names(spec))
    set.seed(12)
    raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .3)
    objective <- ctsem:::.ctJuliaObjective(spec)
    k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman", objective,
      ctsem:::.ctJuliaNumericVector(raw))
    first <- match(unique(k$subject), k$subject)
    for (i in seq_along(first)) {
      f <- first[i]
      get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
      drift <- get("DRIFT")
      cint <- as.numeric(get("CINT"))
      A <- drift[1:3, 1:3]
      D <- if (clock) matrix(solve(kronecker(diag(2), A) - kronecker(t(drift[4:5, 4:5]),
        diag(3)), -as.numeric(drift[1:3, 4:5])), 3, 2) else matrix(0, 3, 0)
      c0 <- if (clock) k$eta[1, f, 4:5] else numeric(0)
      kk <- as.numeric(solve(A, D %*% cint[seq_len(ncol(D)) + 3] - cint[1:3]))
      S <- .stat_moments(A, rep(0, 3), get("DIFFUSIONcov")[1:3, 1:3])$cov
      x <- k$eta[1, f, ]
      P <- k$etacov[1, f, , ]
      Rm <- S[1, 2:3, drop = FALSE] %*% solve(S[2:3, 2:3])
      e <- x[2:3] - kk[2:3] - D[2:3, , drop = FALSE] %*% c0
      expect_equal(x[1], as.numeric(kk[1] + D[1, , drop = FALSE] %*% c0 + Rm %*% e),
        tolerance = 1e-8)
      Rc <- S[1:2, 3, drop = FALSE] / S[3, 3]
      U <- c(seq_len(ncol(D)) + 3, 3)
      E <- unname(cbind(D[1:2, , drop = FALSE] - Rc %*% D[3, , drop = FALSE], Rc))
      expect_equal(P[1:2, 1:2], S[1:2, 1:2] - Rc %*% S[3, 1:2, drop = FALSE] +
        E %*% P[U, U, drop = FALSE] %*% t(E), tolerance = 1e-8)
      expect_equal(P[1:2, U, drop = FALSE], E %*% P[U, U, drop = FALSE], tolerance = 1e-8)
      expect_equal(as.numeric(get("T0MEANS")), x, tolerance = 1e-8)
      expect_equal(get("T0cov"), P, tolerance = 1e-8)
    }
    # z's start reaches the block's.
    expect_gt(min(abs(k$etacov[1, first, 1, 3])), 1e-6)

    adjoint <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
      gradient_method = "adjoint")$gradient)
    forward <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
      gradient_method = "forward")$gradient)
    expect_equal(adjoint, forward, tolerance = 1e-9)
    over_reverse <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian",
      objective, ctsem:::.ctJuliaNumericVector(raw))
    over_forward <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian_forward",
      objective, ctsem:::.ctJuliaNumericVector(raw))
    expect_equal(as.numeric(over_reverse), as.numeric(over_forward), tolerance = 1e-8)
  }
})

test_that("every element named is stationary = TRUE, and a named block is the stationary block", {
  dat <- .stat_data()
  all <- .stat_marked(T0MEANS = c("stationary", "stationary"),
    T0VAR = matrix(c("stationary", "stationary", 0, "stationary"), 2, 2))
  spec <- suppressMessages(ctFit(dat, all, backend = "julia", fit = FALSE))
  whole <- suppressMessages(ctFit(dat, .stat_model(), backend = "julia", fit = FALSE,
    stationary = TRUE))
  ns <- .stat_names(spec)
  nw <- .stat_names(whole)
  expect_setequal(ns, nw)
  set.seed(9)
  raw <- setNames(stats::rnorm(length(nw), 0, .3), nw)
  rs <- unname(raw[ns])
  expect_equal(ctFitObjective(spec, rs, gradient = FALSE)$value,
    ctFitObjective(whole, unname(raw), gradient = FALSE)$value, tolerance = 1e-9)

  adjoint <- as.numeric(ctFitObjective(spec, rs, gradient = TRUE,
    gradient_method = "adjoint")$gradient)
  forward <- as.numeric(ctFitObjective(spec, rs, gradient = TRUE,
    gradient_method = "forward")$gradient)
  expect_equal(adjoint, forward, tolerance = 1e-9)
  objective <- ctsem:::.ctJuliaObjective(spec)
  over_reverse <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian",
    objective, ctsem:::.ctJuliaNumericVector(rs))
  over_forward <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian_forward",
    objective, ctsem:::.ctJuliaNumericVector(rs))
  expect_equal(as.numeric(over_reverse), as.numeric(over_forward), tolerance = 1e-8)
})

test_that("a 'stationary' element needs only its own latents to settle", {
  # b a random walk that a does not depend on: stationary = TRUE has no
  # distribution to start from, while a's elements do.
  dat <- .stat_data()
  m <- .stat_marked(T0MEANS = c("stationary", "t0b"))
  m$pars$param[m$pars$matrix %in% "DRIFT" & m$pars$row == 1 & m$pars$col == 2] <- NA
  m$pars$value[m$pars$matrix %in% "DRIFT" & m$pars$row == 1 & m$pars$col == 2] <- 0
  rows <- m$pars$matrix %in% "DRIFT" & m$pars$row == 2
  m$pars$param[rows] <- NA
  m$pars$value[rows] <- 0
  m$pars$g_effect[] <- FALSE
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE))
  set.seed(10)
  raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .3)
  k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman",
    ctsem:::.ctJuliaObjective(spec), ctsem:::.ctJuliaNumericVector(raw))
  get <- .stat_matrices(spec, raw)
  A <- get("DRIFT"); Q <- get("DIFFUSIONcov"); cint <- as.numeric(get("CINT"))
  expect_equal(k$eta[1, 1, 1], -cint[1] / A[1, 1], tolerance = 1e-8)
  expect_equal(k$etacov[1, 1, 1, 1], Q[1, 1] / (-2 * A[1, 1]), tolerance = 1e-8)
  expect_error(suppressMessages(ctFit(dat, .stat_model(DRIFT = matrix(c("d11", 0, 0, 0),
    2, 2)), backend = "julia", fit = FALSE, stationary = TRUE)),
    "settling while DIFFUSION moves it")
})

test_that("a stationary start beside a clock settles onto the clock's path", {
  # A clock pair drives a. It never settles and carries no noise, so a and b
  # start where they would have settled given the clock's start, which varies
  # by subject: their covariance is their own noise's stationary covariance
  # plus D Sigma D', and their covariance with the clock D Sigma, with
  # A D - D Omega = -B (A their drift, Omega the clock's, B its effect on them)
  # and Sigma the clock's starting covariance; a's mean is the point on the
  # clock's path at its start, D z + k with A k = -c. Worked out here by
  # Kronecker solves, not by the engine's own.
  dat <- .stat_data()
  m <- ctModelPeriodicComponent(.stat_marked(T0MEANS = c("stationary", "t0b"),
    T0VAR = matrix(c("stationary", "stationary", 0, "stationary"), 2, 2)), 24, indices = 1)
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE))
  expect_equal(as.logical(spec$t0stationary$closure), c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(as.logical(spec$t0stationary$drivers), c(FALSE, FALSE, TRUE, TRUE))
  set.seed(11)
  raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .3)
  objective <- ctsem:::.ctJuliaObjective(spec)
  k <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_kalman", objective,
    ctsem:::.ctJuliaNumericVector(raw))
  first <- match(unique(k$subject), k$subject)
  for (i in seq_along(first)) {
    f <- first[i]
    get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
    drift <- get("DRIFT")
    A <- drift[1:2, 1:2]
    Om <- drift[3:4, 3:4]
    B <- drift[1:2, 3:4]
    D <- matrix(solve(kronecker(diag(2), A) - kronecker(t(Om), diag(2)), -as.numeric(B)), 2, 2)
    Sigma <- k$etacov[1, f, 3:4, 3:4]
    noise <- .stat_moments(A, c(0, 0), get("DIFFUSIONcov")[1:2, 1:2])$cov
    expect_equal(k$etacov[1, f, 1:2, 1:2], noise + D %*% Sigma %*% t(D), tolerance = 1e-8)
    expect_equal(k$etacov[1, f, 1:2, 3:4], D %*% Sigma, tolerance = 1e-8)
    # a's mean on the clock's path, given b's mean as written.
    kk <- -solve(A, as.numeric(get("CINT"))[1:2])
    settled <- kk + as.numeric(D %*% k$eta[1, f, 3:4])
    expect_equal(k$eta[1, f, 1], settled[1] + noise[1, 2] / noise[2, 2] *
      (k$eta[1, f, 2] - settled[2]), tolerance = 1e-8)
  }
  # The clock's spread reaches a's start, and its phase a's mean.
  expect_gt(max(abs(k$etacov[1, first, 1, 3:4])), 1e-4)
  expect_gt(stats::sd(k$eta[1, first, 1]), 1e-4)

  adjoint <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "adjoint")$gradient)
  forward <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "forward")$gradient)
  expect_equal(adjoint, forward, tolerance = 1e-9)
  over_reverse <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian",
    objective, ctsem:::.ctJuliaNumericVector(raw))
  over_forward <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian_forward",
    objective, ctsem:::.ctJuliaNumericVector(raw))
  expect_equal(as.numeric(over_reverse), as.numeric(over_forward), tolerance = 1e-8)

  # stationary = TRUE takes the same start: the clock's as written, the rest
  # stationary.
  whole <- suppressMessages(ctFit(dat, ctModelPeriodicComponent(.stat_model(), 24,
    indices = 1), backend = "julia", fit = FALSE, stationary = TRUE))
  marked <- suppressMessages(ctFit(dat, ctModelPeriodicComponent(.stat_marked(
    T0MEANS = c("stationary", "stationary"),
    T0VAR = matrix(c("stationary", "stationary", 0, "stationary"), 2, 2)), 24, indices = 1),
    backend = "julia", fit = FALSE))
  nw <- .stat_names(whole)
  expect_setequal(nw, .stat_names(marked))
  rw <- setNames(stats::rnorm(length(nw), 0, .3), nw)
  expect_equal(ctFitObjective(whole, unname(rw), gradient = FALSE)$value,
    ctFitObjective(marked, unname(rw[.stat_names(marked)]), gradient = FALSE)$value,
    tolerance = 1e-9)

  # The clock itself has no stationary state.
  own <- m
  own$pars$param[own$pars$matrix %in% "T0VAR" & own$pars$row == 3 & own$pars$col == 3] <-
    "stationary"
  expect_error(suppressMessages(ctFit(dat, own, backend = "julia", fit = FALSE)),
    "has no stationary state of its own")
})

test_that("'stationary' elements are refused where they name no stationary value", {
  dat <- .stat_data(4)
  prep <- function(m, ...) suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE, ...))
  # A covariance without both variances.
  expect_error(prep(.stat_marked(T0VAR = matrix(c("t0aa", "stationary", 0, "t0bb"), 2, 2))),
    "needs both their variances")
  # Not an initial condition.
  drift <- .stat_marked()
  drift$pars$param[drift$pars$matrix %in% "DRIFT" & drift$pars$row == 2 &
    drift$pars$col == 1] <- "stationary"
  expect_error(prep(drift), "Only T0MEANS and T0VAR cells")
  # A random initial mean with a stationary variance.
  random <- .stat_marked(T0MEANS = c("t0a", "t0b"))
  random$pars$indvarying[random$pars$param %in% "t0a"] <- TRUE
  expect_error(prep(random), "Name the T0MEANS cell 'stationary' too")
  expect_error(suppressMessages(ctFit(dat, .stat_marked(), backend = "stan",
    fit = FALSE)), "needs backend = 'julia'")
  expect_error(prep(.stat_marked(type = "dt")), "continuous time")
})

test_that("score tests extend the dynamics a 'stationary' element does not need", {
  # a, its mean and variance stationary, is driven by nothing; b is free. The
  # drift terms leave a out; the volatility terms do not, since the start
  # takes a's noise at the start mean.
  m <- .stat_marked(T0MEANS = c("stationary", "t0b"))
  m$pars$param[m$pars$matrix %in% "DRIFT" & m$pars$row == 1 & m$pars$col == 2] <- NA
  m$pars$value[m$pars$matrix %in% "DRIFT" & m$pars$row == 1 & m$pars$col == 2] <- 0
  m$pars$g_effect[] <- FALSE
  expect_identical(ctsem:::.ctStationaryClosure(m), c(TRUE, FALSE))
  expect_setequal(unique(ctsem:::.ctScoreStateModel(m)$terms$equation), "b")
  expect_setequal(unique(ctsem:::.ctScoreVolatilityModel(m)$terms$equation), c("a", "b"))
  # Except where a's mean is conditioned on b's start, through the covariance
  # the noise of both builds: then neither's noise reads a.
  given <- .stat_marked(T0MEANS = c("stationary", "t0b"))
  given$pars$g_effect[] <- FALSE
  vol <- ctsem:::.ctScoreVolatilityModel(given)$terms
  expect_setequal(vol$equation, c("a", "b"))
  expect_setequal(vol$by, "b")
  fixed <- ctsem:::.ctScoreFixedModel(m)$terms
  expect_false(any(fixed$matrix == "DRIFT" & fixed$row == 1L))
  # On a fit, every extended family is tested, none refused.
  fit <- suppressMessages(ctFit(.stat_data(), m, backend = "julia", cores = 1))
  st <- suppressMessages(ctScoreTest(fit, tests = c("statedependence", "volatility",
    "fixed"), cores = 1, verbose = FALSE))
  expect_length(st$info$errors, 0L)
  expect_false(is.null(st$statedependence))
  expect_false(is.null(st$volatility))
  expect_false(is.null(st$fixed))
})

test_that("generation starts 'stationary' elements where a fit does", {
  # Fixed: the first observation is the stationary distribution, mean
  # -CINT / DRIFT = 4 and variance DIFFUSION^2 / (-2 DRIFT) = 1, plus the
  # measurement error's 0.01.
  one <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(1),
    latentNames = "a", manifestNames = "y1", DRIFT = matrix(-0.5),
    DIFFUSION = matrix(1), CINT = matrix(2), MANIFESTMEANS = matrix(0),
    MANIFESTVAR = matrix(.1), T0MEANS = matrix("stationary"),
    T0VAR = matrix("stationary"), silent = TRUE)))
  set.seed(11)
  dat <- suppressMessages(ctGenerate(one, n = 4000, Tpoints = 2))
  first <- dat[dat[, "time"] == 0, "y1"]
  expect_lt(abs(mean(first) - 4), 0.1)
  expect_lt(abs(stats::var(first) - 1.01), 0.1)
  expect_error(ctGenerate(one, n = 5, Tpoints = 2, backend = "r"),
    "cannot place")
})

test_that("random effects on the dynamics take the route that keeps them fixed per subject", {
  dat <- .stat_data(6)
  m <- .stat_model()
  m$pars$indvarying[m$pars$param %in% "c1"] <- TRUE
  expect_error(suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE,
    stationary = TRUE, intoverpop = "augmented")),
    "carries the individual variation in CINT\\[1,1\\] as a state")
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE,
    stationary = TRUE))
  expect_false(is.null(spec$laplace))
  expect_true(spec$stationary)
  # The stationary mean reads the intercept, which the filter's intercept
  # column does not carry from the start, so the effect stays a coordinate.
  expect_null(spec$laplace$hybrid)
})

# Noise that reads a latent state: b drives a, and a's innovation sd reads the
# state named in `reads` through `ka`, so `ka` at 0 is the model with a's noise
# as `plain` writes it. The start takes the noise at the start mean, as the
# filter takes it at the predicted mean on every later row.
.stat_noise <- function(T0MEANS = c("t0a", "t0b"),
    T0VAR = matrix(c("stationary", 0, 0, "t0bb"), 2, 2), reads = "b",
    plain = FALSE) {
  diffusion <- if (plain) "log1p_exp(sa)" else
    paste0("log1p_exp(sa + ka * ", reads, ")")
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
    latentNames = c("a", "b"), manifestNames = c("y1", "y2"),
    DRIFT = matrix(c("d11", 0, "d12", "d22"), 2, 2),
    DIFFUSION = matrix(c(diffusion, 0, 0, "q22"), 2, 2),
    PARS = matrix(if (plain) "sa" else c("sa", "ka"), ncol = 1),
    MANIFESTMEANS = matrix(0, 2, 1), MANIFESTVAR = diag(.3, 2),
    CINT = matrix(c("c1", "c2"), 2, 1), T0MEANS = matrix(T0MEANS, 2, 1),
    T0VAR = T0VAR, n.TIpred = 1, TIpredNames = "g", tipredDefault = FALSE,
    silent = TRUE)))
  m$pars$indvarying <- FALSE
  m$pars$g_effect[m$pars$param %in% "c1"] <- TRUE
  m
}

# The adjoint gradient against forward mode, and the hand-coded Hessian
# against forward mode, at `raw`.
.stat_derivatives <- function(spec, raw) {
  adjoint <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "adjoint")$gradient)
  forward <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE,
    gradient_method = "forward")$gradient)
  expect_equal(adjoint, forward, tolerance = 1e-9)
  objective <- ctsem:::.ctJuliaObjective(spec)
  over_reverse <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian",
    objective, ctsem:::.ctJuliaNumericVector(raw))
  over_forward <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_hessian_forward",
    objective, ctsem:::.ctJuliaNumericVector(raw))
  expect_equal(as.numeric(over_reverse), as.numeric(over_forward), tolerance = 1e-8)
  adjoint
}

.stat_kalman <- function(spec, raw) ctsem:::.ctJuliaCall(
  "ContinuousTimeSEM.ctsem_kalman", ctsem:::.ctJuliaObjective(spec),
  ctsem:::.ctJuliaNumericVector(raw))

test_that("noise that reads a state, its coefficient at zero, starts as the model without it", {
  dat <- .stat_data()
  free <- matrix(c("t0aa", "t0ab", 0, "t0bb"), 2, 2)
  # a's variance marked, b as written; then stationary = TRUE, whose solved
  # means a's noise reads, so the start evaluates it again at them.
  for (whole in c(FALSE, TRUE)) {
    T0VAR <- if (whole) free else matrix(c("stationary", 0, 0, "t0bb"), 2, 2)
    spec <- suppressMessages(ctFit(dat, .stat_noise(T0VAR = T0VAR), backend = "julia",
      fit = FALSE, stationary = whole))
    plain <- suppressMessages(ctFit(dat, .stat_noise(T0VAR = T0VAR, plain = TRUE),
      backend = "julia", fit = FALSE, stationary = whole))
    expect_identical(spec$stationary_reevaluate, whole)
    ns <- .stat_names(spec)
    np <- .stat_names(plain)
    expect_setequal(setdiff(ns, np), "ka")
    set.seed(13)
    raw <- setNames(stats::rnorm(length(ns), 0, .3), ns)
    raw["ka"] <- 0
    expect_equal(as.numeric(.stat_matrices(spec, unname(raw))("PARS"))[2], 0)
    rp <- unname(raw[np])
    raw <- unname(raw)
    expect_equal(ctFitObjective(spec, raw, gradient = FALSE)$value,
      ctFitObjective(plain, rp, gradient = FALSE)$value, tolerance = 1e-12)
    k <- .stat_kalman(spec, raw)
    kp <- .stat_kalman(plain, rp)
    first <- match(unique(k$subject), k$subject)
    expect_equal(k$eta[1, first, ], kp$eta[1, first, ], tolerance = 1e-12)
    expect_equal(k$etacov[1, first, , ], kp$etacov[1, first, , ], tolerance = 1e-12)
    gradient <- .stat_derivatives(spec, raw)
    expect_equal(gradient[match(np, ns)], as.numeric(ctFitObjective(plain, rp,
      gradient = TRUE)$gradient), tolerance = 1e-9)
    # The coefficient's own gradient, its score, is the start's and the rows'.
    expect_gt(abs(gradient[ns == "ka"]), 1e-4)
  }
})

test_that("a stationary start takes noise that reads a state at the start mean", {
  dat <- .stat_data()
  check <- function(spec, solved, set = list(ka = 0.8)) {
    ns <- .stat_names(spec)
    set.seed(14)
    raw <- setNames(stats::rnorm(length(ns), 0, .3), ns)
    for (n in names(set)) raw[n] <- set[[n]]
    raw <- unname(raw)
    k <- .stat_kalman(spec, raw)
    first <- match(unique(k$subject), k$subject)
    for (i in seq_along(first)) {
      f <- first[i]
      get <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ])
      A <- get("DRIFT")
      x <- k$eta[1, f, ]
      # The solved means as -DRIFT^-1 CINT over the latents they are solved over.
      for (j in solved) expect_equal(x[j], as.numeric(-solve(A[solved, solved, drop = FALSE],
        get("CINT")[solved]))[match(j, solved)], tolerance = 1e-8)
      # The noise at the start mean, and the start's covariance solved with it.
      at <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ], state = x)
      Q <- at("DIFFUSIONcov")
      S <- .stat_moments(A, c(0, 0), Q)$cov
      P <- k$etacov[1, f, , ]
      if (is.null(spec$t0stationary) || all(spec$t0stationary$block > 0)) {
        expect_equal(P, S, tolerance = 1e-8)
      } else {
        # a alone, given b as written.
        R <- S[1, 2] / S[2, 2]
        expect_equal(P[1, 1], S[1, 1] - R * S[2, 1] + R^2 * P[2, 2], tolerance = 1e-8)
        expect_equal(P[1, 2], R * P[2, 2], tolerance = 1e-8)
      }
      # The summary reports that start, wherever the other matrices are
      # evaluated.
      away <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[i, ], state = x + 3)
      expect_equal(away("T0cov"), P, tolerance = 1e-8)
      expect_gt(abs(away("DIFFUSIONcov")[1, 1] - Q[1, 1]), 1e-3)
    }
    # The noise at the start is not the noise at zero, or none of this showed
    # where it was taken.
    zero <- .stat_matrices(spec, raw, tipreds = spec$tipred_data[1, ], state = c(0, 0))
    expect_gt(abs(zero("DIFFUSIONcov")[1, 1] - Q[1, 1]), 1e-3)
    .stat_derivatives(spec, raw)
    invisible(raw)
  }
  free <- matrix(c("t0aa", "t0ab", 0, "t0bb"), 2, 2)
  # a's variance marked, b as written and starting well away from zero.
  spec <- suppressMessages(ctFit(dat, .stat_noise(), backend = "julia", fit = FALSE))
  expect_false(spec$stationary_reevaluate)
  check(spec, integer(0), list(ka = 0.8, t0b = 1.5))
  # stationary = TRUE: a's noise reads b's solved mean.
  spec <- suppressMessages(ctFit(dat, .stat_noise(T0VAR = free), backend = "julia",
    fit = FALSE, stationary = TRUE))
  expect_true(spec$stationary_reevaluate)
  check(spec, 1:2, list(ka = 0.8, c2 = 1))
  # The elements the same way: b's mean and the block of both marked.
  spec <- suppressMessages(ctFit(dat, .stat_noise(T0MEANS = c("t0a", "stationary"),
    T0VAR = matrix(c("stationary", "stationary", 0, "stationary"), 2, 2)),
    backend = "julia", fit = FALSE))
  expect_true(spec$stationary_reevaluate)
  check(spec, 2L, list(ka = 0.8, c2 = 1))
})

test_that("noise that reads a state is refused where the start mean needs the noise", {
  dat <- .stat_data(4)
  # a's mean conditioned on b's start through the stationary covariance, which
  # a's noise builds from a's own state.
  expect_error(suppressMessages(ctFit(dat, .stat_noise(T0MEANS = c("stationary", "t0b"),
    reads = "a"), backend = "julia", fit = FALSE)),
    "conditioned on the start of b through the stationary covariance")
  # Noise that reads b, whose start is as written, is fine there.
  spec <- suppressMessages(ctFit(dat, .stat_noise(T0MEANS = c("stationary", "t0b")),
    backend = "julia", fit = FALSE))
  expect_false(spec$stationary_reevaluate)
  # Nor may a time dependent predictor move the noise.
  td <- .stat_data(4)
  td$u <- stats::rnorm(nrow(td))
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
    latentNames = c("a", "b"), manifestNames = c("y1", "y2"), TDpredNames = "u",
    DRIFT = matrix(c("d11", 0, "d12", "d22"), 2, 2),
    DIFFUSION = matrix(c("log1p_exp(sa + u)", 0, 0, "q22"), 2, 2),
    PARS = matrix("sa", 1, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.3, 2), CINT = matrix(c("c1", "c2"), 2, 1),
    T0MEANS = matrix(c("t0a", "t0b"), 2, 1),
    T0VAR = matrix(c("stationary", 0, 0, "t0bb"), 2, 2), silent = TRUE)))
  m$pars$indvarying <- FALSE
  expect_error(suppressMessages(ctFit(td, m, backend = "julia", fit = FALSE)),
    "DIFFUSION\\[1,1\\] depend on the latent states or on time dependent predictors")
})

test_that("random effects beside noise that reads a state, on the Laplace route", {
  dat <- .stat_data(6)
  m <- .stat_noise(T0VAR = matrix(c("t0aa", "t0ab", 0, "t0bb"), 2, 2))
  m$pars$indvarying[m$pars$param %in% "c1"] <- TRUE
  spec <- suppressMessages(ctFit(dat, m, backend = "julia", fit = FALSE,
    stationary = TRUE, intoverpop = "laplace"))
  expect_true(spec$stationary_reevaluate)
  set.seed(15)
  raw <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, .2)
  raw[.stat_names(spec) == "ka"] <- 0.8
  analytic <- as.numeric(ctFitObjective(spec, raw, gradient = TRUE)$gradient)
  numeric <- vapply(seq_along(raw), function(j) {
    h <- 1e-4 * max(1, abs(raw[j]))
    up <- raw; up[j] <- up[j] + h
    lo <- raw; lo[j] <- lo[j] - h
    (ctFitObjective(spec, up, gradient = FALSE)$value -
      ctFitObjective(spec, lo, gradient = FALSE)$value) / (2 * h)
  }, numeric(1))
  expect_equal(analytic, numeric, tolerance = 1e-4)
})

test_that("generation starts noise that reads a state at the start mean", {
  # a's innovation sd 0.5 exp(b / 2), b at 1: a's stationary variance at b's
  # mean is 0.25 e / (2 * 0.5) = 0.68, plus the measurement error's 0.01; at
  # b = 0 it would be 0.26.
  two <- suppressWarnings(suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
    latentNames = c("a", "b"), manifestNames = c("y1", "y2"),
    DRIFT = diag(c(-0.5, -1)), DIFFUSION = matrix(c("0.5 * exp(0.5 * b)", 0, 0, 1), 2, 2),
    CINT = matrix(c(2, 1), 2, 1), MANIFESTMEANS = matrix(0, 2, 1),
    MANIFESTVAR = diag(.1, 2), T0MEANS = matrix("stationary", 2, 1),
    T0VAR = matrix(c("stationary", "stationary", 0, "stationary"), 2, 2),
    silent = TRUE)))
  set.seed(16)
  dat <- suppressMessages(ctGenerate(two, n = 4000, Tpoints = 2))
  first <- dat[dat[, "time"] == 0, "y1"]
  expect_lt(abs(mean(first) - 4), 0.1)
  expect_lt(abs(stats::var(first) - (0.25 * exp(1) + 0.01)), 0.07)
})
