# Choice and response time indicators (manifesttype 5): the drift diffusion
# model's Wiener first-passage density as one observation of the drift
# (inst/julia/ContinuousTimeSEM/src/wiener_measurement.jl), and ctModelDDM().
#
# The engine's density is checked against an independent reference, the
# large-time series to 200 terms, written here; its gradient against central
# differences on the Laplace route, which reaches the hand-written partials,
# their second order at the sweeps' duals and the third order in the jets.

# The large-time series of Navarro & Fuss (2009), many terms: a reference
# where the decision time is not small against the boundary squared.
.wiener_reference <- function(rt, up, v, a, tau, w, K = 200) {
  t <- rt - tau
  if (up) {
    v <- -v
    w <- 1 - w
  }
  k <- seq_len(K)
  g <- pi * sum(k * exp(-k^2 * pi^2 * t / (2 * a^2)) * sin(k * pi * w))
  log(g) - 2 * log(a) - v * a * w - v^2 * t / 2
}

# Trials simulated by small Euler steps, enough for data to fit. `tau_x` moves
# the nondecision time with x, which ctModelDDM(drift = ~ x) leaves out.
.wiener_data <- function(nsub = 8, ntrial = 60, a = 1.2, tau = 0.25,
    seed = 11, tau_x = 0) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(nsub), function(i) {
    v <- stats::rnorm(1, 1, 0.4) + 0.5 * (x <- sample(c(-0.5, 0.5), ntrial, TRUE))
    pos <- rep(a / 2, ntrial)
    time <- rep(0, ntrial)
    open <- rep(TRUE, ntrial)
    dt <- 1e-3
    while (any(open)) {
      pos[open] <- pos[open] + v[open] * dt + stats::rnorm(sum(open), 0, sqrt(dt))
      time[open] <- time[open] + dt
      open <- open & pos > 0 & pos < a
    }
    data.frame(id = i, time = seq_len(ntrial), x = x,
      rt = ifelse(pos >= a, 1, -1) * (time + tau + tau_x * x))
  }))
}

.wiener_model <- function(...) suppressMessages(ctModel(type = "ct",
  manifestNames = "rt", manifesttype = 5, latentNames = "v", LAMBDA = matrix(1),
  MANIFESTVAR = matrix(0), DRIFT = matrix(0), DIFFUSION = matrix(0),
  CINT = matrix(0), T0MEANS = matrix("v0||TRUE"), T0VAR = matrix(1e-3), ...))

test_that("a choice and response time indicator gets WIENER defaults and checks", {
  w <- .wiener_model()$pars
  w <- w[w$matrix %in% "WIENER", ]
  w <- w[order(w$col), ]
  expect_identical(w$param, c("boundary_rt", "ndt_rt", rep(NA, 3)))
  expect_equal(w$value[3:5], c(0.5, 0, 0))
  expect_error(.wiener_model(WIENER = c("a", "tau", 0.5, 0, 1.2)), "biasrange")
  expect_error(.wiener_model(WIENER = c("a", "tau", 0.5, -0.1, 0)), "ndtrange")
  expect_error(.wiener_model(WIENER = c("a", "tau", 0.5, 0)), "3 or 5")
  # Contaminant trials are a uniform density under a TDrandom value, not
  # further columns; the message says so.
  expect_error(.wiener_model(WIENER = c("a", "tau", 0.5, 0, 0, 0.05, 3)),
    "TDrandom")
  expect_error(suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "v", LAMBDA = matrix(1), WIENER = c(1, 0.2, 0.5))),
    "WIENER applies")
  expect_error(.wiener_model(WIENER = c("a", "tau", 1.5)), "between 0 and 1")
  expect_error(.wiener_model(WIENER = c(-1, "tau", 0.5)), "positive")
  ctm <- list(manifestNames = "rt", manifesttype = 5L)
  expect_warning(ctsem:::.ctDataWiener(data.frame(rt = c(0.5, 0.7)), ctm),
    "upper boundary")
  expect_error(ctsem:::.ctDataWiener(data.frame(rt = c(0.5, 0)), ctm), "zero")
  expect_error(suppressMessages(ctFit(data.frame(id = 1, time = 1:3,
    rt = c(0.5, -0.6, 0.7)), .wiener_model(), backend = "stan", fit = FALSE)),
    "julia")
})

test_that("ctModelDDM writes the drift, boundary, ndt and bias cells", {
  m <- ctModelDDM(name = "rt", drift = ~ x, boundary = ~ x, bias = ~ x,
    dynamic = TRUE, sv = TRUE, random = c("drift", "ndt"))
  p <- m$pars
  cell <- function(mat, col = 1) p$param[p$matrix %in% mat & p$col == col]
  expect_identical(m$manifesttype, 5)
  expect_identical(cell("WIENER", 1), "boundary * exp(boundary_x * x)")
  expect_identical(cell("WIENER", 3), "inv_logit(bias + bias_x * x)")
  expect_identical(cell("MANIFESTMEANS"), "drift_x * x")
  expect_identical(cell("MANIFESTVAR"), "sv")
  expect_identical(cell("CINT"), "drift_cint")
  expect_true(p$indvarying[p$matrix %in% "CINT"])
  expect_true(p$indvarying[p$matrix %in% "WIENER" & p$col == 2])
  expect_false(any(p$indvarying[p$param %in% c("boundary", "bias")]))
  s <- ctModelDDM(name = "rt")$pars
  expect_identical(s$param[s$matrix %in% "T0MEANS"], "drift_mean")
  expect_equal(s$value[s$matrix %in% "WIENER" & s$col == 3], 0.5)
  # Persons spread by about 30 percent in the cells on the log and logit scales.
  sds <- ctModelDDM(name = "rt", bias = ~ 1, random = c("drift", "boundary", "ndt", "bias"))$pars
  expect_equal(sds$sdscale[match(c("drift_mean", "boundary", "ndt", "bias"), sds$param)],
    c(1, 0.3, 0.3, 0.3))
  hm <- ctModelDDM(name = "rt", ndtrange = TRUE, biasrange = 0.2, contaminant = TRUE)
  h <- hm$pars[hm$pars$matrix %in% "WIENER", ]
  h <- h[order(h$col), ]
  expect_identical(h$param[4:5], c("ndtrange", NA))
  expect_equal(h$value[5], 0.2)
  expect_identical(ctsem:::.ctWienerHidden(h, 5), TRUE)
  expect_false(ctsem:::.ctWienerHidden(s, 5))
  # Contaminant trials are the value `contaminated`, under which the
  # indicator is uniform: its proportion the parameter `contaminant` and its
  # longest time left to the data.
  expect_identical(ctsem:::.ctMixtureComponents(hm)$name, "contaminated")
  expect_identical(ctsem:::.ctMixtureComponents(hm)$body, 2L)
  mix <- hm$pars[hm$pars$matrix %in% "MIXTURE", ]
  expect_identical(mix$param[mix$col == 1], "contaminant")
  filled <- ctsem:::.ctMixtureFillMaxrt(ctModelDDM(name = "rt", contaminant = TRUE),
    data.frame(rt = c(0.4, -1.7, 0.9)))$pars
  expect_equal(filled$value[filled$matrix %in% "MIXTURE" & filled$col == 2], 1.7)
  fixed <- ctModelDDM(name = "rt", contaminant = 0.05)$pars
  expect_equal(fixed$value[fixed$matrix %in% "MIXTURE" & fixed$col == 1], 0.05)
  expect_null(ctModelDDM(name = "rt")$TDrandom)
  # A value the caller gives comes after the contaminant's.
  both <- ctModelDDM(name = "rt", contaminant = TRUE, TDrandom = list(name = "slow",
    manifest = "rt", proportion = "pslow", WIENER = c(ndt = "ndt_slow")))
  expect_identical(ctsem:::.ctMixtureComponents(both)$name, c("contaminated", "slow"))
  expect_equal(s$value[s$matrix %in% "WIENER" & s$col %in% 4:5], c(0, 0))
  expect_error(ctModelDDM(biasrange = 1), "biasrange")
  expect_error(ctModelDDM(drift = ~ x:z), "interactions")
  expect_error(ctModelDDM(random = "bias"), "fixed bias")
  expect_error(ctModelDDM(LAMBDA = matrix(2)), "set by ctModelDDM")
})

test_that("the engine's Wiener density matches the large-time series", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  cases <- expand.grid(rt = c(0.6, 1.1, 2.5), up = c(0, 1), v = c(-1, 0.4, 2),
    a = c(0.9, 1.6), tau = 0.2, w = c(0.4, 0.6))
  ours <- vapply(seq_len(nrow(cases)), function(i) with(cases[i, ],
    as.numeric(ctsem:::.ctJuliaEval(sprintf(
      "ContinuousTimeSEM._wiener_loglikelihood(%.17g, %.17g, (0.0, %.17g, %.17g, %.17g))",
      v, if (up == 1) rt else -rt, a, tau, w)))), numeric(1))
  ref <- vapply(seq_len(nrow(cases)), function(i) with(cases[i, ],
    .wiener_reference(rt, up == 1, v, a, tau, w)), numeric(1))
  expect_equal(ours, ref, tolerance = 1e-6)
  # Drift variability: the density integrated over a normal drift by
  # quadrature in R.
  sv <- 0.7
  z <- seq(-8, 8, length.out = 801)
  dens <- vapply(z, function(e) exp(.wiener_reference(0.9, TRUE, 0.5 + sv * e,
    1.3, 0.2, 0.45)), numeric(1))
  ref_sv <- log(sum(dens * stats::dnorm(z)) * (z[2] - z[1]))
  expect_equal(as.numeric(ctsem:::.ctJuliaEval(
    "ContinuousTimeSEM._wiener_loglikelihood(0.5, 0.9, (0.7, 1.3, 0.2, 0.45))")),
    ref_sv, tolerance = 1e-7)
})

# The density from the small-time series where the decision time is short
# against the boundary squared and the large-time series elsewhere, many terms
# of each: a reference for the density with hidden variables and for the
# distribution function.
.wiener_density <- function(t, up, v, a, w) {
  if (t <= 0) return(0)
  if (up) {
    v <- -v
    w <- 1 - w
  }
  u <- t / a^2
  g <- if (u < 1) {
    k <- -20:20
    sum((w + 2 * k) * exp(-(w + 2 * k)^2 / (2 * u))) / sqrt(2 * pi * u^3)
  } else {
    k <- 1:200
    pi * sum(k * exp(-k^2 * pi^2 * u / 2) * sin(k * pi * w))
  }
  g / a^2 * exp(-v * a * w - v^2 * t / 2)
}
# The density with a uniform nondecision time and start and contaminants, by
# adaptive quadrature.
.wiener_hidden_reference <- function(rt, up, v, a, tau, w, st0, sz, pc, cmax) {
  f <- function(tt, ww) .wiener_density(rt - tt, up, v, a, ww)
  inner <- function(tt) vapply(tt, function(t1) {
    if (sz > 0) stats::integrate(function(ww) vapply(ww, function(w1) f(t1, w1), 0),
      w - sz / 2, w + sz / 2, rel.tol = 1e-11)$value / sz else f(t1, w)
  }, 0)
  d <- if (st0 > 0) stats::integrate(inner, tau - st0 / 2, min(tau + st0 / 2, rt),
    rel.tol = 1e-11)$value / st0 else inner(tau)
  log((1 - pc) * d + pc * 0.5 / cmax * (rt <= cmax))
}

# A Wiener row's log density given the drift, from the engine: its extras
# (sv, boundary, nondecision time, start, ndtrange, biasrange, nodes), and
# with `pc` above zero a uniform mixture component at that proportion whose
# longest time is `cmax`, laid out as the engine assembles a manifest's
# components (component_mixture.jl): the proportion, the component's
# parameter, then its body, value and columns, and the counts.
.wiener_engine_ll <- function(v, y, extras, pc = 0, cmax = 3) {
  base <- paste(sprintf("%.17g", extras), collapse = ", ")
  call <- if (pc > 0) sprintf(paste0("ContinuousTimeSEM._category_loglikelihood(%.17g, ",
    "%.17g, [%s, %.17g, %.17g, 2.0, 0.0, 1.0, 2.0, 0.0, 1.0, %d.0], ",
    "ContinuousTimeSEM.CTSEM_OBS_MIXED + ContinuousTimeSEM.CTSEM_OBS_WIENER)"),
    v, y, base, pc, cmax, length(extras)) else sprintf(
    "ContinuousTimeSEM._wiener_loglikelihood(%.17g, %.17g, (%s))", v, y, base)
  as.numeric(ctsem:::.ctJuliaEval(call))
}

test_that("variability of the nondecision time and start and contaminants integrate", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  cases <- expand.grid(rt = c(0.45, 0.9, 3), up = c(FALSE, TRUE), v = c(-0.8, 1.5),
    st0 = c(0, 0.25), sz = c(0, 0.3), pc = c(0, 0.05))
  cases <- cases[cases$st0 + cases$sz + cases$pc > 0, ]
  ours <- function(nodes) vapply(seq_len(nrow(cases)), function(i) with(cases[i, ],
    .wiener_engine_ll(v, if (up) rt else -rt,
      c(0, 1.3, 0.32, 0.45, st0, sz, nodes), pc)), numeric(1))
  ref <- vapply(seq_len(nrow(cases)), function(i) with(cases[i, ],
    .wiener_hidden_reference(rt, up, v, 1.3, 0.32, 0.45, st0, sz, pc, 3)), numeric(1))
  # The slowest response, at maxrt, keeps its contaminant density.
  expect_true(all(is.finite(ours(41))))
  expect_equal(ours(41), ref, tolerance = 1e-4)
  expect_lt(max(abs(ours(5) - ref)), 0.02)
  # The density over both responses and every time integrates to one.
  total <- as.numeric(ctsem:::.ctJuliaEval("
    let M = ContinuousTimeSEM, h = 1e-3
      [sum(exp(M._wiener_loglikelihood(0.8, s * r,
        (0.0, 1.3, 0.32, 0.45, 0.25, sz, 11.0)))
        for s in (-1, 1), r in (h / 2):h:15.0) * h for sz in (0.0, 0.3)]
    end"))
  expect_equal(total, c(1, 1), tolerance = 1e-4)
})

# A rule whose nodes follow the response is not a density of it. With nodes
# from the shortest decision time a range leaves to the longest, a decision
# time much narrower than a wide nondecision range was credited at every
# node: the rule's total over responses and times was 3.98 at 3 nodes and
# 1.26 at 11 where the exact total is 0.55 (half the range lies at negative
# nondecision times), and fits climbed to where it was largest. The rule's
# nodes are held where the decision time's density is, so the total holds at
# any width. The cases: a narrow decision time, the values a fit that ran away
# passed through, and an ordinary decision time, each under a wide range.
test_that("the nondecision rule's total over responses holds as the decision time narrows", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  total <- as.numeric(ctsem:::.ctJuliaEval("
    let M = ContinuousTimeSEM, h = 5e-4
      [sum(exp(M._wiener_moments(ebar, sqrt(b), s * r,
        (0.0, a, tau, 0.5, st0, 0.0, k))[1])
        for s in (-1, 1), r in (h / 2):h:8.0) * h
        for (a, tau, st0, ebar, b) in ((16.0, 0.0, 1.6, 100.0, 0.01),
          (4.05, 0.282, 0.843, 5.8, 0.01), (1.35, 0.8, 1.6, 4.8, 0.01)), k in (3.0, 7.0)]
    end"))
  expect_equal(total, c(0.55, 1, 1, 0.55, 1, 1), tolerance = 5e-3)
})

# A nondecision range that lies inside the span where the decision time's
# density is has the nodes of a rule over the whole range, so the row equals
# that rule written out by hand: 7 nodes at the count 3.
test_that("a nondecision range inside the density's span is integrated whole", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  worst <- as.numeric(ctsem:::.ctJuliaEval("
    let M = ContinuousTimeSEM
      function whole(y, a, tau, w, st0, ebar, b, K)
        rt = abs(y)
        top = rt - (tau - st0 / 2)
        bot = top - st0
        low = M._WIENER_T0 + M._wiener_softplus(M._WIENER_EDGE * (bot - M._WIENER_T0)) /
          M._WIENER_EDGE
        xl, xh = log(low), log(top)
        u, wt = M._gauss_legendre01(K)
        s = 0.0
        for i in 1:K
          t = exp(xl + (xh - xl) * u[i])
          z, q, h = M._wiener_kernel(y, a, rt - t, w)
          V = q + b
          s += wt[i] * (xh - xl) * t / st0 *
            exp(h - (z - ebar)^2 / (2V) - log(V) / 2 - 0.5 * log(2pi))
        end
        log(s)
      end
      worst = 0.0
      for y in (0.3, 0.36, 0.45, 0.6, 0.9, -0.33, -0.5, -0.8), (a, tau, st0, ebar, b) in
          ((1.35, 0.226, 0.092, 4.8, 0.01), (1.35, 0.226, 0.092, 4.8, 5.0),
           (1.0, 0.2, 0.05, 2.0, 0.3))
        v = M._wiener_moments(ebar, sqrt(b), y, (0.0, a, tau, 0.5, st0, 0.0, 3.0))[1]
        worst = max(worst, abs(v - whole(y, a, tau, 0.5, st0, ebar, b, 7)))
      end
      worst
    end"))
  expect_lt(worst, 1e-12)
})

# The mixture's partials are by hand, and the sweeps take the row's second
# order from them. Rows whose nondecision range lies below the response, ends
# at it, and lies past it, each column against forward mode. Not against
# differences: a response before the nondecision time has a log density of
# order 1e5, the continuation's charge, and a difference quotient of it loses
# its digits to rounding (1e-5 at a step of 1e-6, where the partials agree
# with forward mode to 2e-10). A contaminant once kept those rows' density
# moderate; it is a mixture component now (R/ctTDrandom.R).
test_that("the Wiener mixture's partials match forward mode", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  err <- as.numeric(ctsem:::.ctJuliaEval('
    let M = ContinuousTimeSEM, FD = M.ForwardDiff
      worst = 0.0
      for y in (0.9, -0.55, 0.36, 0.21, 0.19, 2.4),
          (st0, sz) in ((0.2, 0.3), (0.2, 0.0), (0.0, 0.3))
        ex0 = [0.0, 1.2, 0.3, 0.45, st0, sz, 5.0]
        f(eb, s, ex) = collect(M._wiener_mixture!(nothing, promote(eb, s)..., y,
          Tuple(ex))[1:3])
        J = zeros(3, 9)
        M._wiener_mixture!(J, 0.8, 0.6, y, Tuple(ex0))
        fw = zeros(3, 9)
        fw[:, 1] = FD.derivative(e -> f(e, 0.6, ex0), 0.8)
        fw[:, 2] = FD.derivative(s -> f(0.8, s, ex0), 0.6) / (2 * 0.6)
        # A width at zero is left out of the mixture, not differentiated
        # there.
        for c in setdiff(4:8, (st0 == 0 ? (7,) : ())..., (sz == 0 ? (8,) : ())...)
          fw[:, c] = FD.derivative(0.0) do d
            e = Vector{typeof(d)}(ex0)
            e[c - 2] += d
            f(0.8 + zero(d), 0.6 + zero(d), e)
          end
        end
        worst = max(worst, maximum(abs.(J - fw) ./ (1 .+ abs.(fw))))
      end
      worst
    end'))
  expect_lt(err, 1e-8)
})

# Where a nondecision range's shortest decision time reaches the edge, the
# rule's lower end stops moving with tau. A rule's slope that jumps there by
# its own error puts a unit's mode on the jump at few nodes, where Newton
# cannot end; the slope either side of the edge must agree.
test_that("the Wiener mixture's slope in the nondecision time is continuous at the edge", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  jump <- as.numeric(ctsem:::.ctJuliaEval('
    let M = ContinuousTimeSEM
      worst = 0.0
      for k in (3.0, 5.0), y in (0.416, -0.6)
        tc = abs(y) - 0.05 - M._WIENER_T0
        slope(t) = (J = zeros(3, 9);
          M._wiener_mixture!(J, 1.5, 0.5, y, (0.0, 1.2, t, 0.5, 0.1, 0.0, k));
          J[1, 5])
        worst = max(worst, abs(slope(tc + 1e-6) - slope(tc - 1e-6)))
      end
      worst
    end'))
  expect_lt(jump, 0.05)
})

# A row's second order seeds only the inputs some parameter moves: here the
# bias and the contaminant component's longest response time are fixed between
# free inputs, and the free ones take more than one pass of the moment
# function.
test_that("the hand-coded Hessian of a Wiener row with variability matches differences", {
  skip_on_cran()
  skip_without_julia()
  dat <- .wiener_data(nsub = 3, ntrial = 25)
  m <- ctModelDDM(name = "rt", drift = ~ x, sv = TRUE, ndtrange = TRUE,
    biasrange = TRUE, contaminant = TRUE)
  m$pars$indvarying <- FALSE
  prep <- suppressMessages(ctFit(dat, m, fit = FALSE, priors = FALSE, cores = 1))
  obj <- ctsem:::.ctJuliaObjective(prep)
  invisible(ctsem:::.ctJuliaEval(paste0('ContinuousTimeSEM.eval(:(_wiener_test_grad(o, x) = ',
    'collect(ctsem_adjoint_gradient(o, x).gradient)))')))
  grad <- function(z) as.numeric(ctsem:::.ctJuliaCall('ContinuousTimeSEM._wiener_test_grad',
    obj, ctsem:::.ctJuliaNumericVector(z)))
  set.seed(4)
  x <- stats::rnorm(ctsem:::.ctBackendNpar(prep), 0, 0.3)
  hess <- as.matrix(ctsem:::.ctJuliaCall('ContinuousTimeSEM.ctsem_hessian', obj,
    ctsem:::.ctJuliaNumericVector(x)))
  fd <- vapply(seq_along(x), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (grad(xp) - grad(xm)) / (2 * h)
  }, numeric(length(x)))
  expect_equal(hess, fd, tolerance = 1e-6)
})

# The Laplace gradient's trace terms run a row at a jet. Where a decision time
# is a few milliseconds the large-time series is outside its range and held at
# a floor; its log there was NaN in the jet's second part, and every unit fell
# back to differences of its term, 20 to 90 times the cost.
test_that("a Wiener row is finite at a trace jet for responses just past the nondecision time", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  expect_true(ctsem:::.ctJuliaEval('
    let M = ContinuousTimeSEM, J = M.CTSEMTraceJet{2}
      fin(x) = isfinite(x.v) && all(isfinite, x.d) && isfinite(x.s)
      kernel = all(Iterators.product((0.004, 0.01, 0.04), (0.36, 0.5, 0.64))) do (t, w)
        all(fin, M._wiener_kernel(0.3 + t, J(1.2, (1.0, 0.3), 0.1),
          J(0.3, (0.5, 1.0), 0.2), J(w, (0.0, 0.2), 0.0)))
      end
      mixture = all(Iterators.product((0.31, 0.35, -0.33), (1.0, 5.0))) do (y, k)
        ex = [J(x) for x in (0.0, 1.2, 0.3, 0.5, 0.2, 0.3, k)]
        ex[2] = J(1.2, (1.0, 0.3), 0.1)
        ex[5] = J(0.2, (0.0, 1.0), 0.0)
        Jm = zeros(J, 3, 9)
        r = M._wiener_mixture!(Jm, J(0.8, (0.2, 0.1), 0.05), J(0.5, (0.0, 0.1), 0.0),
          y, ex)
        all(fin, r[1:3]) && all(fin, Jm)
      end
      kernel && mixture
    end'))
})

test_that("contaminants need a longest response time, from the data or the design", {
  skip_on_cran()
  skip_without_julia()
  m <- ctModelDDM(name = "rt", contaminant = 0.3, ndtrange = 0.1)
  expect_error(ctsem:::.ctMixtureCheckMaxrt(m), "maxrt")
  expect_error(suppressMessages(ctGenerate(m, n = 2, Tpoints = 5)), "maxrt")
  set.seed(2)
  design <- data.frame(id = rep(1:4, each = 60), time = rep(1:60, 4),
    rt = c(2.5, stats::runif(239, 0.4, 1.2)))
  g <- suppressMessages(ctGenerate(m, datastruct = design,
    values = c(boundary = 1.2, ndt = 0.3, drift_mean = 1)))
  rt <- abs(g$rt)
  expect_true(all(is.finite(rt) & rt > 0))
  expect_lte(max(rt), 2.5)
  # Contaminants are as fast as any decision; without them nothing is faster
  # than the nondecision time's lower end.
  expect_gt(sum(rt < 0.25), 0)
})

test_that("the Wiener objective's gradient matches differences on the Laplace route", {
  skip_on_cran()
  skip_without_julia()
  dat <- .wiener_data(nsub = 4, ntrial = 30)
  m <- ctModelDDM(name = "rt", drift = ~ x, boundary = ~ x, bias = ~ 1,
    sv = TRUE, dynamic = TRUE, ndtrange = TRUE, biasrange = TRUE, contaminant = TRUE)
  prep <- suppressMessages(ctFit(dat, m, fit = FALSE))
  np <- ctsem:::.ctBackendNpar(prep)
  # A point where every unit has one maximum; elsewhere a unit can change
  # basin within a difference step. Under the seed 5 this had until the
  # nondecision rule changed, one person's term now jumps by 3e-7 at 6e-6
  # from the point, and the differences at steps under that agree with the
  # gradient.
  set.seed(1)
  x <- stats::rnorm(np, 0, 0.3)
  g <- as.numeric(ctFitObjective(prep, pars = x, cores = 2)$gradient)
  fd <- vapply(seq_len(np), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (ctFitObjective(prep, pars = xp, gradient = FALSE, cores = 2)$value -
      ctFitObjective(prep, pars = xm, gradient = FALSE, cores = 2)$value) / (2 * h)
  }, numeric(1))
  expect_equal(g, fd, tolerance = 1e-6)
})

test_that("a ctModelDDM fit recovers its parameters, predicts choices and generates", {
  skip_on_cran()
  skip_without_julia()
  dat <- .wiener_data()
  fit <- fit_cached("wiener-static", suppressWarnings(suppressMessages(ctFit(dat,
    ctModelDDM(name = "rt", drift = ~ x), cores = 2))))
  pm <- summary(fit)$popmeans
  expect_true(abs(pm["boundary", "50%"] - 1.2) < 0.2)
  expect_true(abs(pm["ndt", "50%"] - 0.25) < 0.03)
  expect_true(abs(pm["drift_x", "50%"] - 0.5) < 0.3)
  k <- suppressMessages(ctKalmanArray(fit, timestep = "asdata", subjects = 1))
  expect_setequal(unique(as.numeric(k$y)), c(0, 1))
  expect_true(all(k$yprior > 0 & k$yprior < 1))
  g <- suppressMessages(ctGenerateFromFit(fit, nsamples = 1))
  y <- as.numeric(g$generated$Y)
  expect_true(all(is.finite(y) & y != 0))
  expect_true(mean(y > 0) > 0.55 && mean(y > 0) < 0.95)
  expect_true(min(abs(y)) > 0.2)
})

test_that("a choice-RT item's distribution function matches its density", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  cases <- expand.grid(rt = c(0.4, 1.1, 3), up = c(FALSE, TRUE),
    ebar = c(-1, 0.6, 2.5), s2 = c(0, 0.6), a = c(0.8, 1.7), w = c(0.5, 0.35))
  tau <- 0.25
  z <- seq(-7, 7, length.out = 57)
  wz <- stats::dnorm(z) / sum(stats::dnorm(z))
  res <- t(vapply(seq_len(nrow(cases)), function(i) with(cases[i, ], {
    out <- as.numeric(ctsem:::.ctJuliaEval(sprintf(paste0(
      "collect(ContinuousTimeSEM._wiener_item_cdf(%.17e, %.17e, %.17e, ",
      "(0.0, %.17e, %.17e, %.17e)))"), ebar, s2, if (up) rt else -rt, a, tau, w)))
    v <- if (s2 > 0) ebar + sqrt(s2) * z else ebar
    wv <- if (s2 > 0) wz else 1
    J <- sum(wv * vapply(v, function(vk) stats::integrate(function(s) vapply(s,
      .wiener_density, 0, up = up, v = vk, a = a, w = w), 0, rt - tau,
      rel.tol = 1e-10)$value, 0))
    k <- 2 * v * a
    plower <- sum(wv * (exp(-k * w) - exp(-k)) / -expm1(-k))
    c(out, if (up) c(plower, 1) else c(0, plower), J)
  }), numeric(6)))
  expect_lt(max(abs(res[, 1:2] - res[, 4:5])), 1e-10)
  expect_lt(max(abs(res[, 3] - res[, 6])), 1e-9)
})

test_that("a choice-RT item's two transforms are independent uniforms under the model", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  ctsem:::.ctJuliaEval("import Random")
  u <- as.matrix(ctsem:::.ctJuliaEval("
    let rng = Random.Xoshiro(3), n = 3000, ebar = 0.8, s2 = 0.5, a = 1.3,
        tau = 0.3, w = 0.45
      u = zeros(n, 3)
      for i in 1:n
        v = ebar + sqrt(s2) * randn(rng)
        up, t = ContinuousTimeSEM._wiener_draw(v, a, w, rand(rng), rand(rng))
        lo, hi, J = ContinuousTimeSEM._wiener_item_cdf(ebar, s2,
          (up ? 1 : -1) * (t + tau), (0.0, a, tau, w))
        u[i, 1] = lo + rand(rng) * (hi - lo)
        u[i, 2] = J / (hi - lo)
        u[i, 3] = up
      end
      u
    end"))
  expect_gt(stats::ks.test(u[, 1], "punif")$p.value, 1e-3)
  for (up in 0:1) expect_gt(stats::ks.test(u[u[, 3] == up, 2], "punif")$p.value, 1e-3)
  expect_lt(abs(stats::cor(stats::qnorm(u[, 1]), stats::qnorm(u[, 2]))), 0.06)
})

# With variability of the nondecision time and start: the distribution
# function's slope in the response time is the density, and generation's draws
# are uniform under it.
test_that("a choice-RT item with variability generates as it is integrated", {
  skip_on_cran()
  skip_without_julia()
  ctsem:::.ctJuliaModule()
  ctsem:::.ctJuliaEval("import Random")
  slope <- as.numeric(ctsem:::.ctJuliaEval("
    let M = ContinuousTimeSEM, worst = 0.0, h = 1e-5
      for y in (0.42, -0.8, 1.6, -2.7), (st0, sz) in ((0.2, 0.0), (0.0, 0.2), (0.2, 0.2))
        ex = (0.0, 1.3, 0.3, 0.45, st0, sz, 41.0)
        J(r) = M._wiener_item_cdf(0.7, 0.0, sign(y) * r, ex)[3]
        d = (J(abs(y) + h) - J(abs(y) - h)) / 2h
        f = exp(M._wiener_loglikelihood(0.7, y, ex))
        worst = max(worst, abs(d - f) / f)
      end
      worst
    end"))
  expect_lt(slope, 1e-4)
  u <- as.matrix(ctsem:::.ctJuliaEval("
    let M = ContinuousTimeSEM, rng = Random.Xoshiro(5), n = 3000, ebar = 0.8,
        a = 1.3, tau = 0.3, w = 0.45
      ex = (0.0, a, tau, w, 0.15, 0.2, 5.0)
      u = zeros(n, 3)
      for i in 1:n
        u1, u2 = rand(rng), rand(rng)
        td, wd = M._wiener_hidden_draw(ex, tau, w, rng)
        up, t = M._wiener_draw(ebar, a, wd, u1, u2)
        y = (up ? 1 : -1) * (t + td)
        lo, hi, J = M._wiener_item_cdf(ebar, 0.0, y, ex)
        u[i, 1] = lo + rand(rng) * (hi - lo)
        u[i, 2] = J / (hi - lo)
        u[i, 3] = y > 0
      end
      u
    end"))
  expect_gt(stats::ks.test(u[, 1], "punif")$p.value, 1e-3)
  for (up in 0:1) expect_gt(stats::ks.test(u[u[, 3] == up, 2], "punif")$p.value, 1e-3)
})

test_that("ctResiduals and ctFitAdequacy read a choice-RT item's response time", {
  skip_on_cran()
  skip_without_julia()
  dat <- .wiener_data()
  fit <- fit_cached("wiener-static", suppressWarnings(suppressMessages(ctFit(dat,
    ctModelDDM(name = "rt", drift = ~ x), cores = 2))))
  r <- suppressMessages(ctResiduals(fit))
  expect_true(all(is.finite(r$rt_rt)))
  expect_lt(abs(mean(r$rt_rt)), 0.15)
  expect_lt(abs(stats::sd(r$rt_rt) - 1), 0.15)
  # A nondecision time that moves with x, left out of the model, shows in the
  # response times' errors against x.
  dat2 <- .wiener_data(tau_x = 0.15)
  fit2 <- fit_cached("wiener-ndt-x", suppressWarnings(suppressMessages(ctFit(dat2,
    ctModelDDM(name = "rt", drift = ~ x), cores = 2))))
  a <- suppressMessages(ctFitAdequacy(fit2, families = 'tvcovariates',
    tvcovariates = dat2[c('id', 'time', 'x')], cores = 2))
  s <- a$statistics
  z_rt <- s$z[s$variable %in% 'rt_rt' & s$covariate %in% 'x']
  z_choice <- s$z[s$variable %in% 'rt' & s$covariate %in% 'x']
  expect_gt(max(abs(z_rt)), 4)
  expect_gt(max(abs(z_rt)), 2 * max(abs(z_choice)))
})
