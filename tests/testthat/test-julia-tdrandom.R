# Values drawn at each occasion: ctModel(TDrandom = ), R/ctTDrandom.R and the
# engine's drawn_update.jl and component_mixture.jl.
#
# The engine's own tests hold one row of a manifest's components against the
# built-in mixtures, forward mode and a dense integral
# (test_component_mixture.jl), and a row run once per value against closed
# forms and a filter written out (test_drawn.jl). This file checks the
# argument, and the whole filter from R: that `ctModelDDM(contaminant = )` is
# a uniform density under a value, the objective's gradient against
# differences in a two-state model, a value shared by several items and one a
# cell reads against answers computed without them, and that generating and
# fitting a zero inflated count agree. test-julia-wiener.R holds a uniform
# density against adaptive quadrature.

.mix_names <- function(prep) ctsem:::.ctBackendRawParameterNames(
  list(model_spec = prep), ctsem:::.ctBackendNpar(prep))

test_that("TDrandom is checked and stored as cells of TDRANDOM and MIXTURE", {
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("drinks", "item3"),
    latentNames = "eta", LAMBDA = matrix(c(1, "l2"), 2, 1), manifesttype = c(3, 2),
    ncategories = c(NA, 5), TDpredNames = "stress", TDrandom = list(
      list(name = "zero", manifest = "drinks", proportion = "pz", density = "point", at = 0),
      list(name = "careless", manifest = "item3", density = "uniform"),
      list(name = "shifted", manifest = "item3", proportion = "pshift", shift = "dshift"),
      list(name = "u", distribution = "normal"))))
  # A value's proportion is its row of TDRANDOM, named after the value unless
  # given, and a manifest's row of MIXTURE holds a copy with its other cells.
  rand <- m$pars[m$pars$matrix %in% "TDRANDOM", ]
  expect_identical(rand$param, c("pz", "proportion_careless", "pshift", NA))
  expect_identical(rand$value[4], 0)
  mix <- m$pars[m$pars$matrix %in% "MIXTURE", ]
  expect_identical(mix$param[mix$row == 1], c("pz", NA, NA))
  expect_identical(mix$param[mix$row == 2], c("proportion_careless", "pshift", "dshift"))
  # A proportion is a probability, the same in both matrices, and a shift is
  # on the predictor's scale.
  expect_match(mix$transform[mix$param %in% "pz"], "exp")
  expect_identical(rand$transform[rand$param %in% "pz"], mix$transform[mix$param %in% "pz"])
  expect_identical(mix$transform[mix$param %in% "dshift"], "param")
  comp <- ctsem:::.ctMixtureComponents(m)
  expect_identical(comp$manifest, c(1L, 2L, 2L))
  expect_identical(comp$body, c(3L, 2L, 1L))
  expect_identical(comp$value, c(0, 5, 0))
  expect_identical(comp$name, c("zero", "careless", "shifted"))
  expect_identical(comp$source, 1:3)
  spec <- ctsem:::.ctMixtureSpec(m)
  expect_identical(spec$proportion, c(1L, 1L, 2L))
  expect_identical(spec$cell, c(0L, 0L, 3L))
  expect_identical(spec$source, 1:3)
  # A value is a time dependent predictor after those in the data, with no
  # effect on the processes.
  # After them the mark of the rows they are drawn at, 1 at each row of data.
  expect_identical(m$TDpredNames, c("stress", "zero", "careless", "shifted", "u",
    "TDrandomRow"))
  expect_identical(ctsem:::.ctTDobservedNames(m), "stress")
  expect_identical(ctsem:::.ctTDrandomSpec(m), list(kind = c(1L, 1L, 1L, 2L), slot = 2:5,
    mark = 6L))
  filled <- ctsem:::.ctTDrandomData(m, data.frame(id = 1, time = 1:2, drinks = 0:1))
  expect_identical(filled$TDrandomRow, c(1, 1))
  expect_identical(filled$zero, c(0, 0))
  # A frame that has the mark keeps it: zero at a row a function added.
  filled$TDrandomRow[2] <- 0
  expect_identical(ctsem:::.ctTDrandomData(m, filled)$TDrandomRow, c(1, 0))
  # A time grid's rows have zero there, as in every time dependent predictor.
  own <- ctsem:::.ctTDrandomData(m, data.frame(id = 1, time = c(0, 1, 2), drinks = 0:2,
    item3 = 1, stress = 0.5))
  grid <- ctsem:::.ctBackendFillTime(own, seq(0, 2, by = 0.5), "id", "time",
    m$manifestNames, m$TDpredNames)
  grid <- grid[order(grid$time), ]
  expect_identical(grid$TDrandomRow, c(1, 0, 1, 0, 1))
  expect_identical(grid$stress, c(0.5, 0, 0.5, 0, 0.5))
  expect_error(ctModel(type = "ct", manifestNames = "TDrandomRow", latentNames = "eta",
    LAMBDA = matrix(1), TDrandom = list(name = "zero")), "marks the rows")
  effect <- m$pars[m$pars$matrix %in% "TDPREDEFFECT", ]
  expect_true(all(is.na(effect$param[effect$col > 1]) & effect$value[effect$col > 1] == 0))
  expect_output(print(m), "drawn at each occasion: zero \\(binary, proportion pz; drinks: point at 0\\)")
  expect_output(print(m), "1 time dependent predictor: stress")
  expect_false(any(grepl("TDrandomRow", utils::capture.output(print(m)))))
  # Its data column is zero, and a column of the data with its name is not.
  filled <- ctsem:::.ctTDrandomData(m, data.frame(id = 1, time = 1:2, stress = 0))
  expect_identical(filled$careless, c(0, 0))
  expect_error(ctsem:::.ctTDrandomData(m, data.frame(id = 1, time = 1:2, u = c(0.3, 0))),
    "not observed")

  # One value without the outer list, and replaced cells.
  d <- suppressMessages(ctModel(type = "ct", manifestNames = "rt", latentNames = "drift",
    LAMBDA = matrix(1), manifesttype = 5, MANIFESTMEANS = matrix(0),
    MANIFESTVAR = matrix(0), TDrandom = list(name = "late", manifest = "rt",
      proportion = "pd", WIENER = c(ndt = "ndt_late"))))
  expect_identical(ctsem:::.ctMixtureSpec(d)$replace, c(1L, 3L, 2L))
  late <- d$pars[d$pars$param %in% "ndt_late", ]
  ndt <- d$pars[d$pars$matrix %in% "WIENER" & d$pars$col == 2, ]
  expect_identical(gsub(" ", "", late$transform), gsub(" ", "", ndt$transform))

  one <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), ...))
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", manifest = "y",
    density = "uniform")), "no uniform density")
  expect_error(one(manifesttype = 0, TDrandom = list(name = "v", manifest = "y",
    density = "uniform")), "read the value in its cells")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", manifest = "y",
    density = "point", at = 1.5)), "all its mass")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", manifest = "z",
    density = "point", at = 0)), "not different manifest variables")
  expect_error(one(manifesttype = 2, ncategories = 4, TDrandom = list(name = "v",
    manifest = "y", MANIFESTVAR = "s")), "cannot be replaced")
  expect_error(one(manifesttype = 4, censormin = 0, TDrandom = list(name = "v",
    manifest = "y", density = "uniform")), "needs both")
  expect_error(one(manifesttype = 3, TDrandom = list(manifest = "y", density = "point",
    at = 0)), "gives its name")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "y")), "already that of")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", proportion = "v")),
    "different names")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", density = "point",
    at = 0)), "names none in manifest")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", manifest = "y")),
    "a density, a shift or replaced cells")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", distribution = "normal",
    proportion = 0.2)), "go with a binary value")
  expect_error(one(manifesttype = 3, TDrandom = list(name = "v", distribution = "t")),
    "'binary' or 'normal'")
})

test_that("ctModelDDM's contaminant is a uniform density under a value", {
  skip_on_cran()
  skip_without_julia()
  set.seed(3)
  design <- data.frame(id = rep(1:6, each = 40), time = rep(1:40, 6),
    rt = c(3.5, stats::runif(239, 0.4, 1.5)))
  # The value as ctModelDDM() writes it, and written by hand.
  builtin <- ctModelDDM(name = "rt", sv = TRUE, dynamic = TRUE, contaminant = TRUE)
  dat <- suppressMessages(ctGenerate(builtin, datastruct = design,
    values = c(boundary = 1.2, ndt = 0.3)))
  component <- ctModelDDM(name = "rt", sv = TRUE, dynamic = TRUE,
    TDrandom = list(name = "contaminated", manifest = "rt", proportion = "contaminant",
      density = "uniform"))
  p1 <- suppressMessages(ctFit(dat, builtin, fit = FALSE))
  p2 <- suppressMessages(ctFit(dat, component, fit = FALSE))
  n1 <- .mix_names(p1)
  n2 <- .mix_names(p2)
  expect_setequal(n2, n1)
  x1 <- stats::rnorm(length(n1), 0, 0.3)
  x2 <- x1[match(n2, n1)]
  e1 <- ctJuliaEvaluate(p1, pars = x1, cores = 2)
  e2 <- ctJuliaEvaluate(p2, pars = x2, cores = 2)
  expect_equal(e2$value, e1$value, tolerance = 1e-9)
  expect_equal(as.numeric(e2$gradient), as.numeric(e1$gradient)[match(n2, n1)],
    tolerance = 1e-7)
})

test_that("the gradient of a model with values mixed inside a manifest matches differences", {
  skip_on_cran()
  skip_without_julia()
  set.seed(11)
  ns <- 8
  nt <- 25
  dat <- data.frame(id = rep(seq_len(ns), each = nt), time = rep(seq_len(nt), ns))
  dat$y <- stats::rpois(nrow(dat), 2) * stats::rbinom(nrow(dat), 1, 0.8)
  dat$z <- stats::rnorm(nrow(dat))
  # Two states and two indicators, the count with a dispersion, structural
  # zeros and a second state of its intercept and dispersion.
  m <- suppressMessages(ctModel(type = "ct", latentNames = c("e1", "e2"),
    manifestNames = c("y", "z"), manifesttype = c(3, 0),
    DRIFT = matrix(c("d11", "d21", "d12", "d22"), 2, 2),
    DIFFUSION = matrix(c("q11", 0, 0, "q22"), 2, 2), CINT = matrix(0, 2, 1),
    T0MEANS = matrix(c("t1", "t2"), 2, 1), T0VAR = diag(2),
    LAMBDA = matrix(c(1, "l21", "l12", 1), 2, 2),
    MANIFESTMEANS = matrix(c("my", "mz"), 2, 1),
    MANIFESTVAR = matrix(c("dispersion", 0, 0, "sz"), 2, 2),
    TDrandom = list(
      list(name = "zero", manifest = "y", proportion = "pzero", density = "point", at = 0),
      list(name = "high", manifest = "y", proportion = "phigh", shift = "dhigh",
        MANIFESTVAR = "disp2"))))
  prep <- suppressMessages(ctFit(dat, m, fit = FALSE))
  np <- ctsem:::.ctBackendNpar(prep)
  x <- stats::rnorm(np, 0, 0.3)
  g <- as.numeric(ctJuliaEvaluate(prep, pars = x, cores = 2)$gradient)
  fd <- vapply(seq_len(np), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (ctJuliaEvaluate(prep, pars = xp, gradient = FALSE, cores = 2)$value -
      ctJuliaEvaluate(prep, pars = xm, gradient = FALSE, cores = 2)$value) / (2 * h)
  }, numeric(1))
  expect_equal(g, fd, tolerance = 1e-5)
})

# A value's cells are ordinary cells of the parameter table: one name in
# several values is one parameter, and a PARS parameter serves a value and
# the dynamics.
test_that("a value's parameters are shared by name, across items and with the dynamics", {
  skip_on_cran()
  skip_without_julia()
  set.seed(1)
  dat <- data.frame(id = rep(1:6, each = 12), time = rep(1:12, 6))
  for (v in c("i1", "i2", "i3")) dat[[v]] <- sample(1:5, nrow(dat), TRUE)
  items <- function(...) suppressMessages(ctModel(type = "ct",
    manifestNames = c("i1", "i2", "i3"), manifesttype = c(2, 2, 2), ncategories = 5,
    latentNames = "eta", LAMBDA = matrix(c(1, "l2", "l3"), 3, 1), ...))
  careless <- function(p) lapply(seq_along(p), function(i) list(
    name = paste0("careless", i), manifest = paste0("i", i), proportion = p[i],
    density = "uniform"))
  prepared <- function(m, ...) suppressWarnings(suppressMessages(ctFit(dat, m,
    fit = FALSE, ...)))
  shared <- .mix_names(prepared(items(DRIFT = matrix("drift"),
    TDrandom = careless(rep("pcareless", 3)))))
  own <- .mix_names(prepared(items(DRIFT = matrix("drift"),
    TDrandom = careless(c("p1", "p2", "p3")))))
  expect_identical(sum(shared %in% "pcareless"), 1L)
  expect_length(shared, length(own) - 2L)
  # A name in cells with different transforms is refused as for any cell, and
  # the message names PARS, which carries one parameter to both: here to
  # DRIFT and to two proportions.
  expect_error(items(MANIFESTMEANS = matrix(c(0, 0, "pcareless"), 3, 1),
    TDrandom = careless("pcareless")), "PARS")
  m <- items(PARS = "rate", DRIFT = matrix("-exp(rate)"), TDrandom = list(
    list(name = "c1", manifest = "i1", proportion = "inv_logit(rate)", density = "uniform"),
    list(name = "c2", manifest = "i2", proportion = "inv_logit(rate - 1)",
      density = "uniform")))
  m$pars$indvarying <- FALSE
  prep <- prepared(m, priors = FALSE)
  np <- ctsem:::.ctBackendNpar(prep)
  expect_identical(sum(.mix_names(prep) %in% "rate"), 1L)
  x <- stats::rnorm(np, 0, 0.3)
  g <- as.numeric(ctJuliaEvaluate(prep, pars = x, cores = 2)$gradient)
  fd <- vapply(seq_len(np), function(k) {
    h <- 1e-5
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (ctJuliaEvaluate(prep, pars = xp, gradient = FALSE, cores = 2)$value -
      ctJuliaEvaluate(prep, pars = xm, gradient = FALSE, cores = 2)$value) / (2 * h)
  }, numeric(1))
  expect_equal(g, fd, tolerance = 1e-5)
})

test_that("a zero inflated count is generated and fitted", {
  skip_on_cran()
  skip_without_julia()
  model <- function(mixture) suppressMessages(ctModel(type = "ct", latentNames = "eta",
    manifestNames = c("y", "z"), manifesttype = c(3, 0),
    LAMBDA = matrix(c(1, "lz"), 2, 1), DRIFT = matrix("drift"),
    DIFFUSION = matrix("diffusion"), CINT = matrix(0), T0MEANS = matrix(0),
    T0VAR = matrix("stationary"),
    MANIFESTMEANS = matrix(c("my|param|FALSE", "mz|param|FALSE"), 2, 1),
    MANIFESTVAR = matrix(c(0, 0, 0, "sz"), 2, 2), TDrandom = mixture,
    silent = TRUE))
  m <- model(list(name = "zero", manifest = "y", proportion = "pzero", density = "point",
    at = 0))
  set.seed(21)
  dat <- as.data.frame(suppressMessages(ctGenerate(m, n = 40, Tpoints = 25,
    values = c(pzero = 0.3, my = 1, lz = 0.8, drift = -0.5, diffusion = 0.7,
      mz = 0.2, sz = 0.5))))
  # More zeros than the count alone gives: its mean is about exp(1).
  expect_gt(mean(dat$y == 0), 0.3)
  fit <- suppressMessages(ctFit(dat, m, cores = 2))
  expect_true(isTRUE(fit$optim$converged))
  est <- summary(fit)$popmeans
  expect_equal(unname(est["pzero", "mean"]), 0.3, tolerance = 0.08)
  expect_equal(unname(est["my", "mean"]), 1, tolerance = 0.2)
  # The count without the component fits these data far worse.
  plain <- suppressMessages(ctFit(dat, model(NULL), cores = 2))
  expect_gt(as.numeric(logLik(fit)) - as.numeric(logLik(plain)), 50)
  # The predicted count is the mixture's mean.
  k <- as.data.frame(ctKalman(fit, subjects = 1))
  expect_gt(nrow(k), 0)
})

# A value that names several items, or that a cell reads, makes the row run
# once per value (the engine's `_ekf_drawn_update!`). These hold that row
# against answers computed without it.
.drawn_prep <- function(m, dat, ...) {
  m$pars$indvarying <- FALSE
  suppressWarnings(suppressMessages(ctFit(dat, m, fit = FALSE, priors = FALSE, ...)))
}
.drawn_value <- function(prep, x) ctJuliaEvaluate(prep, pars = x, gradient = FALSE,
  cores = 2)$value
.drawn_gradient_error <- function(prep, x, h = 1e-5) {
  g <- as.numeric(ctJuliaEvaluate(prep, pars = x, cores = 2)$gradient)
  fd <- vapply(seq_along(x), function(k) {
    xp <- xm <- x
    xp[k] <- xp[k] + h
    xm[k] <- xm[k] - h
    (.drawn_value(prep, xp) - .drawn_value(prep, xm)) / (2 * h)
  }, numeric(1))
  max(abs(g - fd))
}

test_that("one value for several items is one draw for them all", {
  skip_on_cran()
  skip_without_julia()
  items <- function(...) suppressMessages(ctModel(type = "ct",
    manifestNames = c("i1", "i2", "i3"), manifesttype = c(2, 2, 2), ncategories = 5,
    latentNames = "eta", LAMBDA = matrix(c(1, "l2", "l3"), 3, 1), ...))
  careless <- function(p) list(name = "careless", proportion = p,
    manifest = c("i1", "i2", "i3"), density = "uniform")
  set.seed(11)
  ordinal <- function(nsub, nrow) {
    d <- data.frame(id = rep(seq_len(nsub), each = nrow), time = rep(seq_len(nrow), nsub))
    for (v in c("i1", "i2", "i3")) d[[v]] <- sample(1:5, nrow(d), TRUE)
    d
  }
  # One row a subject: its likelihood is (1 - p) L + p (1/5)^3, L the row's
  # without the value.
  dat <- ordinal(30, 1)
  with <- .drawn_prep(items(TDrandom = careless(0.3)), dat)
  without <- .drawn_prep(items(), dat)
  expect_identical(.mix_names(with), .mix_names(without))
  x <- stats::rnorm(ctsem:::.ctBackendNpar(with), 0, 0.3)
  each <- function(p) as.numeric(ctJuliaEvaluate(p, pars = x, gradient = FALSE,
    contributions = TRUE, cores = 2)$subject_loglik)
  expect_equal(each(with), log(0.7 * exp(each(without)) + 0.3 * (1 / 5)^3),
    tolerance = 1e-12)
  # Several rows a subject, where each row's posterior is the mixture's.
  free <- .drawn_prep(items(TDrandom = careless("pcareless")), ordinal(8, 6))
  expect_true("pcareless" %in% .mix_names(free))
  expect_lt(.drawn_gradient_error(free, stats::rnorm(ctsem:::.ctBackendNpar(free), 0, 0.3)),
    1e-5)
  # A draw for each item is another model: the same proportion, three draws.
  own <- .drawn_prep(items(TDrandom = lapply(1:3, function(i) list(
    name = paste0("careless", i), proportion = 0.3, manifest = paste0("i", i),
    density = "uniform"))), dat)
  expect_gt(max(abs(each(own) - each(with))), 1e-4)
})

test_that("a value a cell reads is integrated at each row", {
  skip_on_cran()
  skip_without_julia()
  # A scalar process observed with error, run once per value and collapsed to
  # one Gaussian after each row, as the engine's row is.
  kalman <- function(y, dt, a, q, m0, p0sd, mu, sds, w) {
    qinf <- q^2 / (-2 * a)
    m <- m0
    P <- p0sd^2
    ll <- 0
    for (t in seq_along(y)) {
      if (t > 1) {
        A <- exp(a * dt[t])
        m <- A * m
        P <- A^2 * P + qinf * (1 - A^2)
      }
      lw <- log(w) - 0.5 * (log(2 * pi) + log(P + sds^2) + (y[t] - mu - m)^2 / (P + sds^2))
      top <- max(lw)
      ll <- ll + top + log(sum(exp(lw - top)))
      post <- exp(lw - top) / sum(exp(lw - top))
      K <- P / (P + sds^2)
      mq <- m + K * (y[t] - mu - m)
      Pq <- (1 - K) * P
      m <- sum(post * mq)
      P <- sum(post * (Pq + (mq - m)^2))
    }
    ll
  }
  set.seed(8)
  d <- do.call(rbind, lapply(1:4, function(s) {
    time <- cumsum(c(0, stats::runif(19, 0.3, 1.7)))
    data.frame(id = s, time = time, y = 0.4 + stats::rnorm(20) +
      stats::rnorm(20, 0, 0.3 + 1.5 * stats::rbinom(20, 1, 0.15)))
  }))
  fixed <- c(a = -0.6, q = 0.9, t0m = 0.2, t0sd = 1.1)
  cont <- function(sd, ...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), DRIFT = matrix(fixed[["a"]]),
    DIFFUSION = matrix(fixed[["q"]]), T0MEANS = matrix(fixed[["t0m"]]),
    T0VAR = matrix(fixed[["t0sd"]]), MANIFESTMEANS = matrix("mu|param"),
    MANIFESTVAR = matrix(sd), ...))
  reference <- function(mu, sds, w) sum(vapply(unique(d$id), function(s) {
    one <- d[d$id == s, ]
    kalman(one$y, c(0, diff(one$time)), fixed[["a"]], fixed[["q"]], fixed[["t0m"]],
      fixed[["t0sd"]], mu, sds, w)
  }, numeric(1)))
  mu <- 0.37
  # The reference filter is the engine's where there is no value.
  expect_equal(.drawn_value(.drawn_prep(cont(0.3), d), mu), reference(mu, 0.3, 1),
    tolerance = 1e-8)
  # A binary value: the error sd is 0.3, and 1.8 at 15% of occasions.
  outlier <- .drawn_prep(cont("0.3 + 1.5 * outlier", TDrandom = list(name = "outlier",
    proportion = 0.15)), d)
  expect_equal(.drawn_value(outlier, mu), reference(mu, c(0.3, 1.8), c(0.85, 0.15)),
    tolerance = 1e-8)
  # A normal value, at the row's Gauss-Hermite nodes: nodes and weights for
  # three, sqrt(2) times the roots of the third Hermite polynomial.
  heavy <- .drawn_prep(cont("0.3 * exp(0.8 * u)", TDrandom = list(name = "u",
    distribution = "normal")), d, nlcontrol = list(measurementnodes = 3))
  expect_equal(.drawn_value(heavy, mu), reference(mu, 0.3 * exp(0.8 * c(-1, 0, 1) * sqrt(3)),
    c(1, 4, 1) / 6), tolerance = 1e-8)
  # Free parameters, the proportion among them.
  free <- function(sd, ...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), DRIFT = matrix("a"), DIFFUSION = matrix("q"),
    T0MEANS = matrix("t0m"), T0VAR = matrix("t0sd"), MANIFESTMEANS = matrix("mu"),
    MANIFESTVAR = matrix(sd), ...))
  for (m in list(free("0.3 + 1.5 * outlier", TDrandom = list(name = "outlier",
      proportion = "poutlier")), free("exp(lsd + tau * u)", PARS = c("lsd", "tau"),
      TDrandom = list(name = "u", distribution = "normal")))) {
    p <- .drawn_prep(m, d)
    expect_lt(.drawn_gradient_error(p, stats::rnorm(ctsem:::.ctBackendNpar(p), 0, 0.3)), 1e-5)
  }
  # A value is read where the engine draws it: a cell of the dynamics would
  # read the zero its data column holds.
  dyn <- suppressMessages(ctModel(type = "ct", manifestNames = "y", latentNames = "eta",
    LAMBDA = matrix(1), DRIFT = matrix("-exp(v)"), TDrandom = list(name = "v",
      distribution = "normal")))
  expect_error(suppressMessages(ctFit(d, dyn, fit = FALSE)), "is read by DRIFT")
  # Nor a PARS cell, which is evaluated with the dynamics.
  viapars <- free("sdcell", PARS = "exp(-1 + 0.5 * u)", TDrandom = list(name = "u",
    distribution = "normal"))
  expect_error(suppressMessages(ctFit(d, viapars, fit = FALSE)), "is read by PARS")
})

test_that("a value held by the row is the value mixed inside its item", {
  skip_on_cran()
  skip_without_julia()
  one <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    manifesttype = 2, ncategories = 5, latentNames = "eta", LAMBDA = matrix(1),
    PARS = "m", TDrandom = list(name = "lapse", proportion = "plapse", manifest = "y",
      shift = "dshift"), ...))
  set.seed(6)
  d <- data.frame(id = rep(1:6, each = 8), time = rep(1:8, 6))
  d$y <- sample(1:5, nrow(d), TRUE)
  inside <- .drawn_prep(one(MANIFESTMEANS = matrix("m + 0")), d)
  # The intercept reads the value, so the row is run once per value; with a
  # shift 0.3 less the model is the same.
  byrow <- .drawn_prep(one(MANIFESTMEANS = matrix("m + 0.3 * lapse")), d)
  expect_identical(.mix_names(inside), .mix_names(byrow))
  x <- stats::rnorm(ctsem:::.ctBackendNpar(inside), 0, 0.3)
  xrow <- x
  xrow[.mix_names(byrow) == "dshift"] <- x[.mix_names(inside) == "dshift"] - 0.3
  expect_equal(.drawn_value(byrow, xrow), .drawn_value(inside, x), tolerance = 1e-10)
  # And it is the row that makes it so: at the same parameters they differ.
  expect_gt(abs(.drawn_value(byrow, x) - .drawn_value(inside, x)), 1e-4)
  expect_lt(.drawn_gradient_error(byrow, xrow), 1e-5)
})

test_that("generating draws one value for the items it names, and returns it", {
  skip_on_cran()
  skip_without_julia()
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("i1", "i2", "i3"),
    manifesttype = c(2, 2, 2), ncategories = 5, latentNames = "eta",
    LAMBDA = matrix(1, 3, 1), DRIFT = matrix(-0.5), DIFFUSION = matrix(0.05),
    T0MEANS = matrix(0), T0VAR = matrix(0.01),
    MANIFESTMEANS = matrix(rep("m1|param|FALSE", 3), 3, 1),
    TDrandom = list(name = "careless", proportion = "pcareless",
      manifest = c("i1", "i2", "i3"), density = "uniform"), silent = TRUE))
  for (states in c(FALSE, TRUE)) {
    set.seed(33)
    dat <- suppressMessages(ctGenerate(m, n = 40, Tpoints = 30, intoverstates = states,
      values = c(m1 = 6, pcareless = 0.25)))
    drawn <- attr(dat, "TDrandom")
    expect_identical(colnames(drawn)[3], "careless")
    expect_false("careless" %in% colnames(dat))
    d <- as.data.frame(dat)
    expect_equal(mean(drawn$careless), 0.25, tolerance = 0.15)
    # At an intercept of 6 an item mostly answers 5 unless the occasion is
    # careless, where the three are uniform together: all 5 at (1/5)^3.
    all5 <- d$i1 == 5 & d$i2 == 5 & d$i3 == 5
    expect_gt(mean(all5[drawn$careless == 0]), 0.5)
    expect_lt(mean(all5[drawn$careless == 1]), 0.05)
  }
})

test_that("a value acts on the processes through its TDPREDEFFECT, at each row of the data", {
  skip_on_cran()
  skip_without_julia()
  # The scalar filter, each run's prior moved by its shift and widened by its
  # added variance, at the rows the values are drawn at: every row of the
  # data, also one with nothing observed, where the state is the runs'
  # mixture with no update.
  kalman <- function(y, dt, a, q, m0, p0sd, mu, sd, w, shift, addvar,
    drawn = rep(TRUE, length(y))) {
    qinf <- q^2 / (-2 * a)
    m <- m0
    P <- p0sd^2
    ll <- 0
    for (t in seq_along(y)) {
      if (t > 1) {
        A <- exp(a * dt[t])
        m <- A * m
        P <- A^2 * P + qinf * (1 - A^2)
      }
      if (!drawn[t]) next
      mq <- m + shift
      Pq <- P + addvar
      if (is.na(y[t])) {
        m <- sum(w * mq)
        P <- sum(w * (Pq + (mq - m)^2))
        next
      }
      lw <- log(w) - 0.5 * (log(2 * pi) + log(Pq + sd^2) + (y[t] - mu - mq)^2 / (Pq + sd^2))
      top <- max(lw)
      ll <- ll + top + log(sum(exp(lw - top)))
      post <- exp(lw - top) / sum(exp(lw - top))
      K <- Pq / (Pq + sd^2)
      mq <- mq + K * (y[t] - mu - mq)
      Pq <- (1 - K) * Pq
      m <- sum(post * mq)
      P <- sum(post * (Pq + (mq - m)^2))
    }
    ll
  }
  set.seed(18)
  d <- do.call(rbind, lapply(1:3, function(s) {
    time <- cumsum(c(0, stats::runif(19, 0.3, 1.7)))
    y <- 0.4 + stats::rnorm(20) + cumsum(1.5 * stats::rbinom(20, 1, 0.1)) * 0.5
    y[sample(20, 4)] <- NA
    data.frame(id = s, time = time, y = y)
  }))
  fixed <- c(a = -0.6, q = 0.9, t0m = 0.2, t0sd = 1.1)
  jump <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), DRIFT = matrix(fixed[["a"]]),
    DIFFUSION = matrix(fixed[["q"]]), T0MEANS = matrix(fixed[["t0m"]]),
    T0VAR = matrix(fixed[["t0sd"]]), MANIFESTMEANS = matrix("mu|param"),
    MANIFESTVAR = matrix(0.3), ...))
  reference <- function(mu, w, shift, addvar, dat = d) sum(vapply(unique(dat$id),
    function(s) {
      one <- dat[dat$id == s, ]
      kalman(one$y, c(0, diff(one$time)), fixed[["a"]], fixed[["q"]], fixed[["t0m"]],
        fixed[["t0sd"]], mu, 0.3, w, shift, addvar)
    }, numeric(1)))
  mu <- 0.37
  expect_equal(.drawn_value(.drawn_prep(jump(), d), mu), reference(mu, 1, 0, 0),
    tolerance = 1e-8)
  # The effect is a cell of the value's column of TDPREDEFFECT.
  m <- jump(TDrandom = list(name = "shock", proportion = 0.1, TDPREDEFFECT = c(eta = 1.5)))
  effect <- m$pars[m$pars$matrix %in% "TDPREDEFFECT" & m$pars$col == 1, ]
  expect_identical(effect$value, 1.5)
  # A binary value: the process jumps by 1.5 at a tenth of the rows.
  expect_equal(.drawn_value(.drawn_prep(m, d), mu),
    reference(mu, c(0.9, 0.1), c(0, 1.5), c(0, 0)), tolerance = 1e-8)
  # A jump whose size is normal: a normal value whose effect reads the
  # binary one, taken in the run's covariance.
  sized <- jump(TDrandom = list(
    list(name = "shock", proportion = 0.1, TDPREDEFFECT = c(eta = 1.5)),
    list(name = "size", distribution = "normal", TDPREDEFFECT = c(eta = "0.7 * shock"))))
  expect_equal(.drawn_value(.drawn_prep(sized, d), mu),
    reference(mu, c(0.9, 0.1), c(0, 1.5), c(0, 0.49)), tolerance = 1e-8)
  # A normal value alone is noise added at each row.
  noise <- jump(TDrandom = list(name = "u", distribution = "normal",
    TDPREDEFFECT = c(eta = 0.5)))
  expect_equal(.drawn_value(.drawn_prep(noise, d), mu), reference(mu, 1, 0, 0.25),
    tolerance = 1e-8)
  # Rows a function adds between the data's, as a prediction's time grid
  # does, have every time dependent predictor zero, the mark of the data's
  # rows among them: no value is drawn there and nothing changes.
  extra <- data.frame(id = rep(unique(d$id), each = 3), time = rep(c(0.11, 5.3, 9.7), 3),
    y = NA_real_)
  dense <- rbind(cbind(d, TDrandomRow = 1), cbind(extra, TDrandomRow = 0))
  dense <- dense[order(dense$id, dense$time), ]
  expect_equal(.drawn_value(.drawn_prep(sized, dense), mu),
    .drawn_value(.drawn_prep(sized, d), mu), tolerance = 1e-9)
  # The same rows as rows of the data are rows the process can jump at.
  dense$TDrandomRow <- NULL
  expect_equal(.drawn_value(.drawn_prep(sized, dense), mu),
    reference(mu, c(0.9, 0.1), c(0, 1.5), c(0, 0.49), dense), tolerance = 1e-8)
  expect_gt(abs(.drawn_value(.drawn_prep(sized, dense), mu) -
    .drawn_value(.drawn_prep(sized, d), mu)), 1e-3)
  free <- suppressMessages(ctModel(type = "ct", manifestNames = "y", latentNames = "eta",
    LAMBDA = matrix(1), DRIFT = matrix("a"), DIFFUSION = matrix("q"),
    T0MEANS = matrix("t0m"), T0VAR = matrix("t0sd"), MANIFESTMEANS = matrix("mu"),
    MANIFESTVAR = matrix("sd"), PARS = "jumpsd", TDrandom = list(
      list(name = "shock", proportion = "pshock", TDPREDEFFECT = c(eta = "jump")),
      list(name = "size", distribution = "normal",
        TDPREDEFFECT = c(eta = "exp(jumpsd) * shock")))))
  p <- .drawn_prep(free, d)
  expect_true(all(c("pshock", "jump", "jumpsd") %in% .mix_names(p)))
  expect_lt(.drawn_gradient_error(p, stats::rnorm(ctsem:::.ctBackendNpar(p), 0, 0.3)), 1e-5)
  # Sampling the states does not take such a value, and its effect reads no
  # state.
  expect_error(suppressMessages(ctFit(d, m, optimize = FALSE, intoverstates = FALSE,
    fit = FALSE)), "intoverstates = TRUE")
  expect_error(suppressMessages(ctFit(d, jump(TDrandom = list(name = "shock",
    TDPREDEFFECT = c(eta = "0.5 * eta"))), fit = FALSE)), "reads a latent state")
  expect_error(jump(TDrandom = list(name = "shock", TDPREDEFFECT = c(other = 1))),
    "named by process")
})

test_that("rows a function adds change no state and predict the observation as the data's rows do", {
  skip_on_cran()
  skip_without_julia()
  kal <- function(p, x) {
    k <- ctsem:::.ctBackendKalmanRaw(p, x)
    list(yvar = k$ycov[1, , 1, 1], eta = k$eta[1, , 1], etavar = k$etacov[1, , 1, 1],
      upd = k$eta[2, , 1], updvar = k$etacov[2, , 1, 1])
  }
  # Five rows of data, the one at time 2 with nothing observed, and three
  # rows as a time grid adds them: every time dependent predictor zero, the
  # mark of the data's rows among them.
  rows <- data.frame(id = 1, time = c(0, 0.5, 1, 1.5, 2, 3, 3.5, 4),
    y = c(0.4, NA, 0.1, NA, NA, 0.7, NA, 0.3), TDrandomRow = c(1, 0, 1, 0, 1, 1, 0, 1))
  at <- rows$TDrandomRow == 1
  own <- rows[at, c("id", "time", "y")]
  base <- function(...) suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = "eta", LAMBDA = matrix(1), DRIFT = matrix(-0.5), DIFFUSION = matrix(0.6),
    T0MEANS = matrix(0.2), T0VAR = matrix(0.8), MANIFESTMEANS = matrix("mu|param"), ...))
  # An error sd of 0.3, and of 1.8 at 15% of rows.
  m <- base(MANIFESTVAR = matrix("0.3 + 1.5 * outlier"),
    TDrandom = list(name = "outlier", proportion = 0.15))
  # To the filter's own rounding over an interval taken in two steps, which
  # is about 1e-10 of a state with or without values.
  full <- kal(.drawn_prep(m, rows), 0.3)
  data <- kal(.drawn_prep(m, own), 0.3)
  expect_equal(full$eta[at], data$eta, tolerance = 1e-8)
  expect_equal(full$upd[at], data$upd, tolerance = 1e-8)
  expect_equal(full$updvar[at], data$updvar, tolerance = 1e-8)
  # The predicted observation has the mixture's variance at every row: the
  # data's with an observation, the data's without, and the added ones.
  expect_equal(full$yvar, full$etavar + 0.85 * 0.3^2 + 0.15 * 1.8^2, tolerance = 1e-10)
  # With nothing observed the state after the row is the state predicted.
  expect_equal(full$upd[is.na(rows$y)], full$eta[is.na(rows$y)], tolerance = 1e-14)
  # A jump of 1.5 at 20% of rows.
  j <- base(MANIFESTVAR = matrix(0.3), TDrandom = list(name = "shock", proportion = 0.2,
    TDPREDEFFECT = c(eta = 1.5)))
  full <- kal(.drawn_prep(j, rows), 0.3)
  data <- kal(.drawn_prep(j, own), 0.3)
  expect_equal(full$eta[at], data$eta, tolerance = 1e-8)
  expect_equal(full$upd[at], data$upd, tolerance = 1e-8)
  expect_equal(full$updvar[at], data$updvar, tolerance = 1e-8)
  # An added row is the plain prediction from the row before it: no jump.
  A <- exp(-0.5 * 0.5)
  added <- which(!at)
  expect_equal(full$eta[added], A * full$upd[added - 1], tolerance = 1e-10)
  expect_equal(full$etavar[added], A^2 * full$updvar[added - 1] + 0.36 * (1 - A^2),
    tolerance = 1e-10)
  # The data's row with nothing observed is one the process can jump at: its
  # state is the plain prediction moved by the mean jump and widened by the
  # jump's variance.
  missing <- which(at & is.na(rows$y))
  expect_equal(full$eta[missing], A * full$upd[missing - 1] + 0.2 * 1.5, tolerance = 1e-10)
  expect_equal(full$etavar[missing], A^2 * full$updvar[missing - 1] + 0.36 * (1 - A^2) +
    0.2 * 0.8 * 1.5^2, tolerance = 1e-10)
})
