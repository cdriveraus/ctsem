# Own variances on a reduced-rank level: `ctFit(..., popunique =)`.
#
# A level's covariance under `poprank = r` with own variances is
# `L L' + diag(psi^2)`, the factor-analytic form; `poprank = 0` with every
# effect selected is a diagonal covariance. With own variances on every effect
# its parameters are an sd for each effect and loadings that set the
# correlations (`.ctLoadingCorrelations()`); with them on some, loadings and own
# sds, which the engine builds as one root, `F = [L | Psi]`
# (`_laplace_poploading`). These tests check the covariance against one computed
# here from the raw values, the diagonal case against a full-rank level whose
# correlations are stated zero (the same model by another route), the
# gradient against forward mode, the names, and the refusals.

.pu_model <- function(levels = "id") {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = levels, manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta1",
    LAMBDA = matrix(c(1, 0.8, 1.2), 3, 1), DRIFT = matrix(-0.5),
    DIFFUSION = matrix(0.5), MANIFESTVAR = diag(0.4, 3),
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
  m$pars$indvarying <- m$pars$param %in% c("mm1", "mm2", "mm3")
  # With a study level: mm1 and mm2 at both levels, mm3 between subjects only.
  if ("study" %in% levels) m$pars$indvarying <- ifelse(m$pars$param %in%
    c("mm1", "mm2"), TRUE, ifelse(m$pars$param %in% "mm3", levels[1], FALSE))
  m
}

.pu_data <- function(study = FALSE) {
  set.seed(11)
  n <- 24; t <- 5
  d <- data.frame(id = rep(seq_len(n), each = t), time = rep(seq_len(t) - 1, n))
  person <- matrix(rnorm(n * 3), n, 3)
  for (j in 1:3) d[[paste0("Y", j)]] <- person[d$id, j] + rnorm(n * t)
  if (study) d$study <- ceiling(d$id / 6)
  d
}

.pu_spec <- function(d, m, ...) {
  args <- list(d, m, backend = "julia", intoverpop = "laplace", fit = FALSE, ...)
  # The one-step term for a test that asks (`.pu_onestep_term()`), through the
  # option a user sets.
  if (isTRUE(getOption("pu.onestep"))) args$optimcontrol <- utils::modifyList(
    if (is.list(args$optimcontrol)) args$optimcontrol else list(),
    list(laplace_onestep = TRUE))
  suppressMessages(do.call(ctFit, args))
}

# Shared effects on DRIFT and DIFFUSION beside own intercepts, and data with one
# item missing for a third of the subjects: the deviations' curvature depends
# on the shared effect, so the filter's profile and the layer must agree through
# that dependence.
.pu_dyn_model <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = "id", manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta1",
    LAMBDA = matrix(c(1, 0.8, 1.2), 3, 1), DRIFT = matrix("drift"),
    DIFFUSION = matrix("diffusion"), MANIFESTVAR = diag(0.4, 3),
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
  m$pars$indvarying <- m$pars$param %in% c("drift", "diffusion", "mm1", "mm2", "mm3")
  m
}

.pu_dyn_data <- function() {
  d <- .pu_data()
  d$Y2[d$id > 16] <- NA
  d
}

.pu_names <- function(spec) {
  npar <- ctsem:::.ctBackendNpar(spec)
  ctsem:::.ctBackendRawParameterNames(list(model_spec = spec), npar)
}

.pu_eval <- function(spec, x, method = "adjoint") ctFitObjective(
  structure(spec, class = c("ctJuliaModel", "ctFitModel")), x,
  gradient = TRUE, gradient_method = method, cores = 1L)

# The one-step Laplace term over coordinates and the deviations the filter
# integrates together, which is the layer's, for every hybrid spec the calling
# test prepares (`optimcontrol$laplace_onestep`). The default, two-step term
# integrates the deviations exactly given the coordinates. Where every
# coordinate is a mean effect the two are equal; beside a random drift or
# diffusion they are not, and a comparison of the filter's integration with
# the layer holding the deviations as coordinates compares one-step terms.
.pu_joint_term <- function(env = parent.frame()) {
  withr::local_options(pu.onestep = TRUE, .local_envir = env)
}

test_that("poprank 0 with own variances is the diagonal covariance", {
  skip_without_julia()
  d <- .pu_data()
  diag_spec <- .pu_spec(d, .pu_model(), poprank = 0, popunique = TRUE)
  # The same model the long way: full rank, every correlation coordinate stated 0.
  m <- ctsem:::.ctModelRawPopVarSync(.pu_model())
  for (a in c("mm1", "mm2", "mm3")) for (b in c("mm1", "mm2", "mm3")) {
    if (a != b) m$RAWPOPVAR[a, b] <- 0
  }
  full_spec <- .pu_spec(d, m)
  nd <- .pu_names(diag_spec)
  nf <- .pu_names(full_spec)
  expect_setequal(grep("^popunique_", nd, value = TRUE),
    paste0("popunique_", c("mm1", "mm2", "mm3")))
  expect_length(grep("^poploading_", nd), 0L)
  expect_equal(length(nd), length(nf))
  set.seed(3)
  xf <- rnorm(length(nf), 0, 0.3)
  xd <- xf[match(sub("^popunique_", "popsd_", nd), nf)]
  expect_false(anyNA(xd))
  rf <- .pu_eval(full_spec, xf)
  rd <- .pu_eval(diag_spec, xd)
  expect_equal(rd$value, rf$value, tolerance = 1e-9)
  expect_equal(as.numeric(rd$gradient),
    as.numeric(rf$gradient)[match(sub("^popunique_", "popsd_", nd), nf)],
    tolerance = 1e-7)
})

test_that("each population parameter has a raw position of its own", {
  # The loadings of a level with an own variance on every effect once took its
  # sds' positions: the fit moved both as one, and nothing read the rest.
  d <- .pu_data()
  for (pu in list(TRUE, "MANIFESTMEANS", c("mm1", "mm3"), FALSE)) {
    for (rank in 1:2) {
      s <- .pu_spec(d, .pu_model(), poprank = rank, popunique = pu)
      at <- unlist(lapply(s$laplace$levels, function(x) c(x$sd_index, x$cor_index,
        x$load_index, x$unique_index)))
      at <- at[at > 0L]
      expect_false(anyDuplicated(at) > 0L)
      model <- unique(s$parameter_table$parnumber)
      expect_setequal(c(at, model[!is.na(model) & model > 0L]), seq_len(s$laplace$npar))
    }
  }
})

test_that("a reduced level started from a full-rank fit takes its sds and leading correlations", {
  skip_without_julia()
  d <- .pu_data()
  full <- suppressMessages(suppressWarnings(ctFit(d, .pu_model(), backend = "julia",
    intoverpop = "laplace", priors = TRUE, cores = 1,
    optimcontrol = list(estonly = TRUE))))
  lv1 <- full$model_spec$laplace$levels[[1]]
  module <- ctsem:::.ctJuliaModule(full$model_spec$project)
  popcov <- function(of, x) {
    P <- as.matrix(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_popcov(
      ctsem:::.ctJuliaObjective(of), ctsem:::.ctJuliaNumericVector(x), 1L)))
    dimnames(P) <- list(as.character(lv1$param), as.character(lv1$param))
    P
  }
  P1 <- popcov(full, ctsem:::.ctFitRawEstimate(full))
  e <- eigen(stats::cov2cor(P1), symmetric = TRUE)
  W <- e$vectors[, 1] * sqrt(e$values[1])
  expected <- tcrossprod(W)
  diag(expected) <- 1
  s <- .pu_spec(d, .pu_model(), poprank = 1, popunique = TRUE)
  npar <- ctsem:::.ctBackendNpar(s)
  init <- suppressMessages(ctsem:::.ctJuliaInitsFromFit(full, s, npar))
  P2 <- popcov(structure(s, class = c("ctJuliaModel", "ctFitModel")), init)
  expect_equal(sqrt(diag(P2)), sqrt(diag(P1)), tolerance = 1e-8)
  expect_equal(unname(stats::cov2cor(P2)), expected, tolerance = 1e-8)
})

test_that("a level whose loadings set its correlations sits beside a level with a stated sd", {
  skip_without_julia()
  # Its sds are free, one for each effect, and the engine splits the stated
  # values level by level by the count of sds.
  d <- .pu_data(study = TRUE)
  m <- ctsem:::.ctModelRawPopVarSync(.pu_model(c("id", "study")))
  m$RAWPOPVAR_study["mm1", "mm1"] <- 0.3
  s <- .pu_spec(d, m, poprank = c(id = 1), popunique = list(id = TRUE))
  levels <- s$laplace$levels
  expect_true(ctsem:::.ctLoadingCorrelations(levels[[1]]))
  expect_length(levels[[1]]$sd_fixed, 3L)
  handle <- structure(s, class = c("ctJuliaModel", "ctFitModel"))
  npar <- ctsem:::.ctBackendNpar(s)
  pop <- ctsem:::.ctJuliaModule(s$project)$ctsem_laplace_popcov(
    ctsem:::.ctJuliaObjective(handle), ctsem:::.ctJuliaNumericVector(rep(0.4, npar)), 2L)
  expect_equal(sqrt(as.numeric(ctsem:::.ctBackendJuliaValue(pop))[1]), 0.3, tolerance = 1e-8)
  expect_true(is.finite(ctFitObjective(handle, rep(0.1, npar), cores = 1)$value))
})

test_that("rank 1 with own variances builds the factor covariance, and its gradient matches forward mode", {
  skip_without_julia()
  d <- .pu_data()
  softplus <- function(x) log1p(exp(2 * x - 1))
  for (own in list("MANIFESTMEANS", c("mm1", "mm3"))) {
    every <- identical(own, "MANIFESTMEANS")
    spec <- .pu_spec(d, .pu_model(), poprank = 1, popunique = own)
    nm <- .pu_names(spec)
    set.seed(5)
    x <- rnorm(length(nm), 0, 0.3)
    level <- spec$laplace$levels[[1]]
    expect_equal(level$rank, 1L)
    sds <- if (every) paste0("popsd_mm", 1:3) else paste0("popunique_mm", c(1, 3))
    expect_setequal(setdiff(grep("^pop", nm, value = TRUE), paste0("poploading_mm",
      1:3, "_dim1")), sds)
    # The covariance the engine builds against one written out here from the raw
    # values. With every effect's own variance: sds through the full-rank sd
    # transform, and each effect's correlation with the dimension the hyperbolic
    # tangent of its loading. Else loadings and own sds.
    l <- x[level$load_index]
    expected <- if (every) {
      R <- tcrossprod(tanh(l))
      diag(R) <- 1
      R * tcrossprod(softplus(x[level$sd_index]) * level$sd_scale + 1e-10)
    } else tcrossprod(l * level$sd_scale) + diag(ifelse(level$unique_index > 0,
      softplus(x[pmax(level$unique_index, 1)]) * level$sd_scale + 1e-10, 0)^2)
    module <- ctsem:::.ctJuliaModule(spec$project)
    handle <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
    got <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_popcov(
      ctsem:::.ctJuliaObjective(handle), ctsem:::.ctJuliaNumericVector(x), 1L))
    expect_equal(unname(as.matrix(got)), unname(expected), tolerance = 1e-10)
    # As R reads the level where another model starts from it.
    parts <- ctsem:::.ctLevelFactor(level, x)
    expect_equal(unname(tcrossprod(parts$shared)) + diag(parts$own^2), unname(expected),
      tolerance = 1e-8)
    adjoint <- .pu_eval(spec, x, "adjoint")
    forward <- .pu_eval(spec, x, "forward")
    expect_equal(adjoint$value, forward$value, tolerance = 1e-10)
    expect_equal(as.numeric(adjoint$gradient), as.numeric(forward$gradient),
      tolerance = 1e-6)
    # Each sd moves the objective: a coordinate the engine ignored would have a
    # gradient of exactly zero.
    expect_true(all(abs(as.numeric(adjoint$gradient)[nm %in% sds]) > 0))
  }
})

test_that("own variances are named per level and selected by matrix or parameter", {
  skip_without_julia()
  d <- .pu_data(study = TRUE)
  spec <- .pu_spec(d, .pu_model(c("id", "study")), poprank = c(id = 1, study = 1),
    popunique = list(id = "MANIFESTMEANS", study = "mm2"))
  nm <- .pu_names(spec)
  # Own variances on every effect leave an sd each, the level's loadings its
  # correlations; on one effect of two, that effect's own.
  expect_setequal(grep("^pop(sd|unique)_", nm, value = TRUE),
    c(paste0("popsd_", c("mm1", "mm2", "mm3"), ".id"), "popunique_mm2.study"))
  # The layout is contiguous: every raw position is named exactly once.
  expect_false(anyNA(nm))
  expect_false(any(duplicated(nm)))
})

test_that("popunique is refused where it cannot apply, by name", {
  skip_without_julia()
  d <- .pu_data()
  m <- .pu_model()
  expect_error(.pu_spec(d, m, popunique = TRUE), "reduced rank")
  expect_error(.pu_spec(d, m, poprank = NA, popunique = TRUE), "reduced rank")
  expect_error(.pu_spec(d, m, poprank = 3, popunique = TRUE), "reduced rank")
  expect_error(.pu_spec(d, m, poprank = 0, popunique = "mm1"), "every parameter")
  expect_error(.pu_spec(d, m, poprank = 1, popunique = "LAMBDA"), "neither a matrix")
  expect_error(.pu_spec(d, m, poprank = 1, popunique = c(nolevel = TRUE)), "no level")
  expect_error(suppressMessages(ctFit(d, m, backend = "julia",
    intoverpop = "augmented", fit = FALSE, poprank = 1, popunique = TRUE)),
    "popunique requires")
  expect_error(suppressMessages(ctFit(d, m, backend = "stan", fit = FALSE,
    popunique = TRUE)), "popunique requires")
  # FALSE asks for nothing.
  expect_silent(nofit <- .pu_spec(d, m, popunique = FALSE))
})

test_that("own variances of items a subject never answers are skipped, exactly", {
  skip_without_julia()
  # Half the subjects never answer Y3, so its own variance cannot reach their
  # data; the engine skips that coordinate for them. Pruning on and off must
  # give the same value and gradient, on a single-level unit and on the block
  # route of a nested one (forced at any unit size by the block threshold).
  d <- .pu_data(study = TRUE)
  d$Y3[d$id > 12] <- NA
  set.seed(7)
  threshold <- NULL
  on.exit({
    ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(true)")
    if (!is.null(threshold)) ctsem:::.ctJuliaEval(sprintf(
      "ContinuousTimeSEM.ctsem_set_block_threshold!(%d)", threshold))
  }, add = TRUE)
  for (levels in list("id", c("id", "study"))) {
    rank <- if (length(levels) == 1L) 1 else c(id = 1, study = 1)
    pu <- if (length(levels) == 1L) "MANIFESTMEANS" else list(id = "MANIFESTMEANS")
    spec <- .pu_spec(d, .pu_model(levels), poprank = rank, popunique = pu)
    inert <- spec$laplace$inert
    expect_false(is.null(inert))
    # Y3's intercept (effect 3), for subjects 13-24 at the subject level.
    expect_setequal(inert[inert[, "level"] == 1, "group"], 13:24)
    expect_true(all(inert[, "effect"] == 3L))
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    prune <- function(on) ctsem:::.ctJuliaEval(sprintf(
      "ContinuousTimeSEM.ctsem_set_laplace_prune!(%s)", tolower(on)))
    if (length(levels) > 1L) {
      threshold <- as.integer(ctsem:::.ctJuliaEval(
        "ContinuousTimeSEM._LAPLACE_BLOCK_THRESHOLD[]"))
      ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_block_threshold!(1)")
    }
    prune(FALSE)
    full <- .pu_eval(spec, x)
    prune(TRUE)
    pruned <- .pu_eval(spec, x)
    expect_equal(pruned$value, full$value, tolerance = 1e-10)
    expect_equal(as.numeric(pruned$gradient), as.numeric(full$gradient),
      tolerance = 1e-8)
  }
})

test_that("the check's draws and the refined rules span only the coordinates a unit's data reach", {
  skip_without_julia()
  # Two binary items with an intercept each, the second never answered by six
  # people: their second coordinate's integrand is the prior. On product rules
  # the screen and the refined objective are the same over the first
  # coordinate alone; the check's draws over one dimension instead of two
  # leave those units' errors smaller and the others' as they were.
  set.seed(5)
  data <- do.call(rbind, lapply(1:16, function(i) {
    eta <- as.numeric(stats::arima.sim(list(ar = 0.6), 8))
    b <- stats::rnorm(2, 0, 0.8)
    y2 <- stats::rbinom(8, 1, stats::plogis(eta + b[2]))
    if (i <= 6) y2[] <- NA
    data.frame(id = i, time = 0:7, Y1 = stats::rbinom(8, 1, stats::plogis(eta + b[1])),
      Y2 = y2)
  }))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    manifestNames = c("Y1", "Y2"), latentNames = "eta1", LAMBDA = matrix(1, 2, 1),
    manifesttype = c(1, 1), MANIFESTMEANS = matrix(c("mm1", "mm2"), 2, 1),
    MANIFESTVAR = matrix(0, 2, 2), T0MEANS = matrix(0), CINT = matrix(0), silent = TRUE)))
  model$pars$indvarying <- model$pars$param %in% c("mm1", "mm2")
  spec <- .pu_spec(data, model)
  handle <- structure(spec, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(spec$project)
  num <- function(v) ctsem:::.ctJuliaNumericVector(as.numeric(v))
  set.seed(2)
  x <- stats::rnorm(ctsem:::.ctBackendNpar(spec), 0, 0.2)
  cache <- get(".ct_julia_cache", envir = asNamespace("ctsem"))
  on.exit({
    ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(true)")
    cache$objectives <- new.env(parent = emptyenv())
  }, add = TRUE)
  read <- function(prune) {
    ctsem:::.ctJuliaEval(sprintf("ContinuousTimeSEM.ctsem_set_laplace_prune!(%s)",
      tolower(prune)))
    cache$objectives <- new.env(parent = emptyenv())
    o <- ctsem:::.ctJuliaObjective(handle)
    q <- ctsem:::.ctJuliaGet(module$ctsem_laplace_quadrature(o, num(x), nodes = 5L))
    cont <- do.call(module$ctsem_laplace_continuation, c(list(o, num(x)),
      ctsem:::.ctLaplaceContinuationArgs(ctsem:::.ctLaplaceContinueDefaults, force = 1:16)))
    placed <- module$ctsem_laplace_placed(cont)
    e <- ctsem:::.ctJuliaGet(module$ctsem_laplace_placed_evaluate(placed, num(x),
      gradient = TRUE))
    ck <- ctsem:::.ctJuliaGet(module$ctsem_laplace_check(o, num(x), draws = 128L,
      seeds = ctsem:::.ctJuliaVector(1:4), expansion = FALSE))
    list(screen = as.numeric(q$value), value = as.numeric(e$value),
      gradient = as.numeric(e$gradient), se = rowMeans(as.matrix(ck$check_se)))
  }
  all <- read(FALSE)
  reached <- read(TRUE)
  expect_equal(reached$screen, all$screen, tolerance = 1e-10)
  expect_equal(reached$value, all$value, tolerance = 1e-10)
  expect_equal(reached$gradient, all$gradient, tolerance = 1e-8)
  expect_true(all(reached$se[1:6] < all$se[1:6]))
  expect_equal(reached$se[7:16], all$se[7:16], tolerance = 1e-12)

  # The affect pilot's shape: a shared dimension beside own variances, the
  # first item unanswered by the six, so their reached coordinates are the
  # shared one and the second item's own, with the first item's own between
  # them. A leaf's vectors over them are placed in the block before the
  # level's root reads them (`_placed_level`): read as they stood, entries past
  # their end went into the refined objective's gradient, 8 to 310 off here and
  # NaN on the pilot. Over two coordinates and three the units take different
  # rules, so the value agrees to the rules' error, and the gradient is
  # checked as the value's own. The drift varies without an own variance: with
  # one on every effect the level has a coordinate for each effect, and none of
  # the shared dimension's own.
  own <- data
  own[c("Y1", "Y2")] <- data[c("Y2", "Y1")]
  omodel <- model
  omodel$pars$indvarying <- omodel$pars$param %in% c("mm1", "mm2") |
    omodel$pars$matrix %in% "DRIFT"
  ospec <- .pu_spec(own, omodel, poprank = 1, popunique = "MANIFESTMEANS")
  expect_false(ctsem:::.ctJuliaFullRoot(ospec$laplace$levels[[1]]))
  ohandle <- structure(ospec, class = c("ctJuliaModel", "ctFitModel"))
  set.seed(3)
  ox <- stats::rnorm(ctsem:::.ctBackendNpar(ospec), 0, 0.2)
  placed_at <- function(prune) {
    ctsem:::.ctJuliaEval(sprintf("ContinuousTimeSEM.ctsem_set_laplace_prune!(%s)",
      tolower(prune)))
    cache$objectives <- new.env(parent = emptyenv())
    o <- ctsem:::.ctJuliaObjective(ohandle)
    cont <- do.call(module$ctsem_laplace_continuation, c(list(o, num(ox)),
      ctsem:::.ctLaplaceContinuationArgs(ctsem:::.ctLaplaceContinueDefaults, force = 1:16)))
    placed <- module$ctsem_laplace_placed(cont)
    at <- function(v, gradient) ctsem:::.ctJuliaGet(
      module$ctsem_laplace_placed_evaluate(placed, num(v), gradient = gradient))
    e <- at(ox, TRUE)
    info <- ctsem:::.ctJuliaGet(module$ctsem_laplace_placed_info(placed))
    points <- as.numeric(info$points)[match(1:16, as.integer(info$placed))]
    list(value = as.numeric(e$value), gradient = as.numeric(e$gradient), points = points,
      at = at)
  }
  oall <- placed_at(FALSE)
  oreached <- placed_at(TRUE)
  expect_true(all(oreached$points[1:6] < oall$points[1:6]))
  expect_equal(oreached$value, oall$value, tolerance = 1e-4)
  h <- 1e-5
  differences <- vapply(seq_along(ox), function(j) {
    step <- replace(numeric(length(ox)), j, h)
    (as.numeric(oreached$at(ox + step, FALSE)$value) -
      as.numeric(oreached$at(ox - step, FALSE)$value)) / (2 * h)
  }, numeric(1))
  expect_equal(oreached$gradient, differences, tolerance = 1e-5)
})

test_that("an asymptote reaches its own binary item, not the manifest its row number names", {
  skip_without_julia()
  # Fit-free. ASYMPTOTES row 2 is the second binary indicator, Y3; read as a
  # manifest number it would be Y2. With Y2 missing for subjects 13-24 and Y3
  # for 1-6, Y3's guessing parameter is inert for 1-6 alone.
  set.seed(11)
  n <- 24; t <- 6
  d <- data.frame(id = rep(seq_len(n), each = t), time = rep(seq_len(t) - 1, n))
  eta <- rnorm(n)[d$id] + rnorm(n * t, 0, 0.5)
  d$Y1 <- rbinom(n * t, 1, plogis(eta))
  d$Y2 <- eta + rnorm(n * t, 0, 0.6)
  d$Y3 <- rbinom(n * t, 1, plogis(0.8 * eta))
  d$Y2[d$id > 12] <- NA
  d$Y3[d$id <= 6] <- NA
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", id = "id",
    manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta1",
    manifesttype = c(1, 0, 1), LAMBDA = matrix(c(1, 0.8, 0.8), 3, 1),
    DRIFT = matrix(-0.5), DIFFUSION = matrix(0.5), MANIFESTVAR = diag(c(0, 0.4, 0)),
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    ASYMPTOTES = rbind(c(NA, NA), c("g3", NA)),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
  m$pars$indvarying <- m$pars$param %in% c("mm2", "g3")
  spec <- .pu_spec(d, m, poprank = 1, popunique = TRUE)
  inert <- spec$laplace$inert
  effects <- spec$laplace$levels[[1]]$param
  groups <- function(name) sort(unname(inert[effects[inert[, "effect"]] == name, "group"]))
  expect_equal(groups("g3"), 1:6)
  expect_equal(groups("mm2"), 13:24)
})

test_that("any measurement effect reaches only its own items, and is skipped where unanswered", {
  skip_without_julia()
  # Y2 and Y3 share an intercept mmA, and Y3 adds mmB times a time dependent
  # predictor, both held in PARS and read by the intercept cells' expressions;
  # Y3 also has a random loading and a random error variance. Everything of
  # Y3's own cannot reach the subjects who never answer it -- reading a
  # predictor joins nothing -- while mmA reaches Y2 as well, which everyone
  # answers. With Y3's error correlated with Y2's, its error variance reaches
  # Y2 through the covariance's construction, and is no longer inert; the
  # loading still is, since the update reads only the observed rows.
  d <- .pu_data()
  d$tp <- rnorm(nrow(d))
  d$Y3[d$id > 12] <- NA
  on.exit(ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(true)"),
    add = TRUE)
  for (coupled in c(FALSE, TRUE)) {
    m <- suppressWarnings(suppressMessages(ctModel(type = "ct", id = "id",
      manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta1",
      TDpredNames = "tp", TDPREDEFFECT = matrix(0),
      LAMBDA = matrix(c(1, 0.8, "lam3||TRUE"), 3, 1), DRIFT = matrix(-0.5),
      DIFFUSION = matrix(0.5),
      MANIFESTVAR = matrix(c(0.4, 0, 0, 0, 0.4, if (coupled) "mvc" else 0,
        0, 0, "mv3||TRUE"), 3),
      MANIFESTMEANS = matrix(c("mm1", "mmA", "mmA + mmB * tp"), 3, 1),
      PARS = matrix(c("mmA||TRUE", "mmB||TRUE")),
      T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
    spec <- .pu_spec(d, m, poprank = 1, popunique = TRUE)
    inert <- spec$laplace$inert
    expect_false(is.null(inert))
    expect_setequal(inert[, "group"], 13:24)
    effects <- spec$laplace$levels[[1]]$param
    expect_setequal(effects[unique(inert[, "effect"])],
      c("mmB", "lam3", if (!coupled) "mv3"))
    set.seed(8)
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    pruned <- .pu_eval(spec, x)
    ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(false)")
    full <- .pu_eval(spec, x)
    ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(true)")
    expect_equal(pruned$value, full$value, tolerance = 1e-10, info = coupled)
    expect_equal(as.numeric(pruned$gradient), as.numeric(full$gradient),
      tolerance = 1e-8, info = coupled)
  }
})

test_that("a process measured by one item reaches that item alone, and is skipped where unanswered", {
  skip_without_julia()
  # eta2 is measured by Y3 alone and fed by eta1, not the reverse, so its
  # drift, intercept, noise, initial mean and predictor effect cannot reach
  # the subjects who never answer Y3 -- linear, and with eta2's noise
  # depending on eta1. eta1's predictor effect reaches everyone. Once eta2
  # feeds what Y1 or Y2 read, nothing of it is inert.
  d <- .pu_data()
  d$tp <- rnorm(nrow(d))
  d$Y3[d$id > 12] <- NA
  build <- function(drift = matrix(c("d11", "d21", 0, "d22"), 2),
    diffusion = matrix(c("q1", 0, 0, "q2"), 2), manifestvar = diag(0.4, 3)) {
    m <- suppressWarnings(suppressMessages(ctModel(type = "ct", id = "id",
      manifestNames = c("Y1", "Y2", "Y3"), latentNames = c("eta1", "eta2"),
      TDpredNames = "tp", TDPREDEFFECT = matrix(c("tpe1", "tpe2"), 2, 1),
      LAMBDA = matrix(c(1, 0.8, 0, 0, 0, 1), 3, 2), DRIFT = drift,
      DIFFUSION = diffusion, MANIFESTVAR = manifestvar,
      MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
      T0VAR = diag(1, 2), T0MEANS = matrix(c("t0m1", "t0m2"), 2),
      CINT = matrix(c(0, "cint2"), 2))))
    m$pars$indvarying <- m$pars$param %in% c("mm1", "d21", "d22", "cint2", "q2",
      "t0m2", "tpe1", "tpe2")
    .pu_spec(d, m, poprank = 1, popunique = TRUE)
  }
  inert_effects <- function(spec) {
    inert <- spec$laplace$inert
    if (is.null(inert)) return(character())
    expect_setequal(inert[, "group"], 13:24)
    spec$laplace$levels[[1]]$param[unique(inert[, "effect"])]
  }
  expect_length(inert_effects(build(drift = matrix(c("d11", "d21", "d12", "d22"), 2))), 0)
  expect_length(inert_effects(build(
    diffusion = matrix(c("0.5 * exp(0.1 * state[2])", 0, 0, "q2"), 2))), 0)
  expect_length(inert_effects(build(manifestvar = matrix(c("0.4 * exp(0.1 * state[2])",
    0, 0, 0, 0.4, 0, 0, 0, 0.4), 3))), 0)

  on.exit(ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(true)"),
    add = TRUE)
  for (noise in c("q2", "0.5 * exp(0.1 * state[1])")) {
    spec <- build(diffusion = matrix(c("q1", 0, 0, noise), 2))
    expect_setequal(inert_effects(spec),
      c("d21", "d22", "cint2", "t0m2", "tpe2", if (noise == "q2") "q2"))
    set.seed(9)
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    pruned <- .pu_eval(spec, x)
    ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(false)")
    full <- .pu_eval(spec, x)
    ctsem:::.ctJuliaEval("ContinuousTimeSEM.ctsem_set_laplace_prune!(true)")
    expect_equal(pruned$value, full$value, tolerance = 1e-10, info = noise)
    expect_equal(as.numeric(pruned$gradient), as.numeric(full$gradient),
      tolerance = 1e-8, info = noise)
  }
})

test_that("own intercept variances the filter integrates match the Laplace coordinates", {
  skip_without_julia()
  # A linear Gaussian model with own variances on intercepts: the Laplace layer
  # is exact over them and so is the filter's closed form (`CTSEMHybrid`), so
  # taking them out of the layer, the default, and leaving them in must give
  # the same value and gradient. Missing items exercise the per-row observed
  # subset, rank 0 a level left with no Laplace coordinate at all, and the
  # study level that a nested level is untouched.
  d <- .pu_data(study = TRUE)
  d$Y3[d$id > 12 & d$time > 1] <- NA
  d$Y1[d$id %% 3 == 0 & d$time == 2] <- NA
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  set.seed(9)
  cases <- list(
    list(levels = "id", rank = 1, pu = "MANIFESTMEANS"),
    list(levels = "id", rank = 0, pu = TRUE),
    list(levels = c("id", "study"), rank = c(id = 1, study = 1),
      pu = list(id = "MANIFESTMEANS")))
  for (case in cases) {
    m <- .pu_model(case$levels)
    options(ctsem.laplace.hybrid = TRUE)
    hy <- .pu_spec(d, m, poprank = case$rank, popunique = case$pu)
    options(ctsem.laplace.hybrid = FALSE)
    la <- .pu_spec(d, m, poprank = case$rank, popunique = case$pu)
    expect_equal(hy$laplace$hybrid$effect, 1:3)
    expect_null(la$laplace$hybrid)
    x <- rnorm(length(.pu_names(hy)), 0, 0.3)
    rh <- .pu_eval(hy, x)
    rl <- .pu_eval(la, x)
    expect_equal(rh$value, rl$value, tolerance = 1e-9)
    expect_equal(as.numeric(rh$gradient), as.numeric(rl$gradient), tolerance = 1e-7)
  }
})

# Own variances on an initial mean and a continuous intercept beside the
# manifest intercepts: every cell affine in a linear Gaussian model, so the
# filter integrates each kind exactly (an initial mean's column starts at its
# slope, a continuous intercept's gains the discrete intercept's Jacobian at
# every substep), and must equal the layer holding them as coordinates.
.pu_means_model <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = "id", manifestNames = c("Y1", "Y2", "Y3"), latentNames = c("eta1", "eta2"),
    LAMBDA = matrix(c(1, 0.8, 0, 0, 0.5, 1), 3, 2),
    DRIFT = matrix(c(-0.6, 0.2, -0.1, -0.4), 2, 2),
    DIFFUSION = matrix(c(0.5, 0, 0.1, 0.4), 2, 2), MANIFESTVAR = diag(0.4, 3),
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = diag(1, 2), T0MEANS = matrix(c("t0m1", 0), 2, 1),
    CINT = matrix(c(0, "cint2"), 2, 1))))
  m$pars$indvarying <- m$pars$param %in% c("t0m1", "cint2", "mm1", "mm2", "mm3")
  m
}

.pu_means_data <- function() {
  set.seed(17)
  n <- 20; t <- 6
  d <- data.frame(id = rep(seq_len(n), each = t), time = rep(seq_len(t) - 1, n) * 0.7)
  person <- matrix(rnorm(n * 3), n, 3)
  for (j in 1:3) d[[paste0("Y", j)]] <- person[d$id, j] + rnorm(n * t)
  d$Y3[d$id > 14 & d$time > 2] <- NA
  d
}

test_that("own variances on an initial mean and a continuous intercept are integrated by the filter, exactly", {
  skip_without_julia()
  m <- .pu_means_model()
  d <- .pu_means_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  cases <- list(
    list(rank = 0, pu = TRUE, kinds = c(2L, 3L, 1L, 1L, 1L)),
    list(rank = 1, pu = c("T0MEANS", "CINT"), kinds = c(2L, 3L)),
    list(rank = 1, pu = TRUE, kinds = c(2L, 3L, 1L, 1L, 1L)))
  set.seed(23)
  for (case in cases) {
    options(ctsem.laplace.hybrid = TRUE)
    hy <- .pu_spec(d, m, poprank = case$rank, popunique = case$pu)
    options(ctsem.laplace.hybrid = FALSE)
    la <- .pu_spec(d, m, poprank = case$rank, popunique = case$pu)
    expect_equal(sort(hy$laplace$hybrid$kind), sort(case$kinds))
    expect_null(la$laplace$hybrid)
    for (draw in 1:2) {
      x <- rnorm(length(.pu_names(hy)), 0, 0.3)
      rh <- .pu_eval(hy, x)
      rl <- .pu_eval(la, x)
      expect_equal(rh$value, rl$value, tolerance = 1e-9)
      expect_equal(as.numeric(rh$gradient), as.numeric(rl$gradient), tolerance = 1e-7)
      fw <- .pu_eval(hy, x, "forward")
      expect_equal(rh$value, fw$value, tolerance = 1e-10)
      expect_equal(as.numeric(rh$gradient), as.numeric(fw$gradient), tolerance = 1e-6)
    }
  }
  # A stationary fit's initial mean is -A^-1 b, which moves with the continuous
  # intercept's deviation; the filter's intercept column starts at zero, so the
  # deviation stays in the layer (test-ctScoreTest.R's level form was 39 nats
  # out when it was integrated).
  options(ctsem.laplace.hybrid = TRUE)
  st <- .pu_spec(d, m, poprank = 1, popunique = "CINT", stationary = TRUE)
  expect_null(st$laplace$hybrid)
})

test_that("integrated own intercepts beside shared effects on the dynamics are still Laplace exactly", {
  skip_without_julia()
  .pu_joint_term()
  # The shared effect loads on DRIFT and DIFFUSION, so the deviations'
  # curvature depends on it and the Laplace layer over everything is an
  # approximation. The filter's profile of the deviations, with their logdet
  # added at the mode, is that same approximation: the joint mode, the Schur
  # complement for the curvature, and the joint logdet. So the joint term's
  # value and gradient must match the layer holding them as coordinates, and
  # the adjoint must match forward mode through the logdet's dependence on the
  # mode. The default term, on the deviations' exact integral, is the next
  # test's.
  m <- .pu_dyn_model()
  d <- .pu_dyn_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  spec <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  options(ctsem.laplace.hybrid = FALSE)
  layer <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  expect_equal(length(spec$laplace$hybrid$effect), 3L)
  set.seed(13)
  for (draw in 1:2) {
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    adjoint <- .pu_eval(spec, x, "adjoint")
    forward <- .pu_eval(spec, x, "forward")
    full <- .pu_eval(layer, x, "adjoint")
    expect_equal(adjoint$value, full$value, tolerance = 1e-9)
    expect_equal(as.numeric(adjoint$gradient), as.numeric(full$gradient),
      tolerance = 1e-7)
    expect_equal(adjoint$value, forward$value, tolerance = 1e-10)
    expect_equal(as.numeric(adjoint$gradient), as.numeric(forward$gradient),
      tolerance = 1e-6)
  }
})

test_that("beside a random drift the term is Laplace over the deviations' exact integral", {
  skip_without_julia()
  # The deviations' posterior precision depends on the drift and diffusion
  # effects, so Laplace over the coordinates of their exact integral is not the
  # joint term. The O(1/n) expansion computes the same term by a Newton of its
  # own (`ctsem_laplace_expansion`'s `term`), unit for unit; the reverse pass's
  # gradient is checked against forward mode, the sequential rows sum to the
  # objective, and the soft-direction quadrature's reverse pass, with units
  # flagged, against its forward one.
  m <- .pu_dyn_model()
  d <- .pu_dyn_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  spec <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS", priors = FALSE)
  expect_equal(length(spec$laplace$hybrid$effect), 3L)
  module <- ctsem:::.ctJuliaModule(spec$project)
  o <- ctsem:::.ctJuliaObjective(handle(spec))
  set.seed(13)
  for (draw in 1:2) {
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    xx <- ctsem:::.ctJuliaNumericVector(x)
    adjoint <- .pu_eval(spec, x, "adjoint")
    units <- as.numeric(ctsem:::.ctBackendJuliaValue(
      module$ctsem_laplace_evaluate(o, xx))$unit_loglik)
    term <- as.numeric(ctsem:::.ctBackendJuliaValue(
      module$ctsem_laplace_expansion(o, xx, gate = 1e300))$term)
    expect_equal(units, term, tolerance = 1e-7)
    expect_equal(adjoint$value, sum(units), tolerance = 1e-9)
    forward <- .pu_eval(spec, x, "forward")
    expect_equal(adjoint$value, forward$value, tolerance = 1e-10)
    expect_equal(as.numeric(adjoint$gradient), as.numeric(forward$gradient),
      tolerance = 1e-6)
    seq <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(o, xx))
    expect_equal(sum(seq$llrow), adjoint$value, tolerance = 1e-8)
    joint <- .pu_eval(ctsem:::.ctLaplaceOneStep(spec), x)
    expect_gt(abs(joint$value - adjoint$value), 1e-4)
  }
  # With the deviations integrated the units' curvature is far stiffer than
  # the joint one's (smallest eigenvalues 3.7-33 at these draws, where the
  # joint term flags 10 and 18 units below 0.95), so nothing falls in the
  # default band; it is moved up to where these eigenvalues are, which tests
  # the rule's reverse pass, not its accuracy.
  sq <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS",
    optimcontrol = list(laplace_soft_directions = "quadrature"))
  so <- ctsem:::.ctJuliaObjective(handle(sq))
  on.exit(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_quadrature_adjoint!", TRUE),
    add = TRUE)
  prev <- ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_directions!", so,
    "quadrature", lo = 2, hi = 40)
  on.exit(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_directions!", so,
    "quadrature", lo = prev$lo, hi = prev$hi), add = TRUE)
  scored <- function(o) as.integer(ctsem:::.ctJuliaCall("getfield", o,
    ctsem:::.ctJuliaEval(":soft_quadrature_units")))
  for (seed in 4) {
    set.seed(seed)
    x <- rnorm(length(.pu_names(sq)), 0, 1)
    reverse <- .pu_eval(sq, x)
    expect_gt(scored(so), 0L)
    ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_quadrature_adjoint!", FALSE)
    forward <- .pu_eval(sq, x)
    ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_quadrature_adjoint!", TRUE)
    expect_equal(reverse$value, forward$value, tolerance = 1e-12)
    expect_equal(as.numeric(reverse$gradient), as.numeric(forward$gradient),
      tolerance = 1e-7)
  }
})

# A full-rank level hands the filter every affine effect, integrated given the
# level's other effects (a block): the layer keeps those as its coordinates,
# the leading columns of its root taken with the block last, which carry the
# block's conditional mean, and the filter integrates the rest of the root.
# With a random drift beside them the Laplace term is an approximation, the
# same one either way. A subject that never observes an item keeps that
# item's column.
.pu_block_model <- function(ind) {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = "id", manifestNames = c("Y1", "Y2", "Y3"), latentNames = c("eta1", "eta2"),
    LAMBDA = matrix(c(1, 0.8, 0, 0, 0.5, 1), 3, 2),
    DRIFT = matrix(c("drift11", 0.2, -0.1, -0.4), 2, 2),
    DIFFUSION = matrix(c(0.5, 0, 0.1, 0.4), 2, 2), MANIFESTVAR = diag(0.4, 3),
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = diag(1, 2), T0MEANS = matrix(c("t0m1", 0), 2, 1),
    CINT = matrix(c(0, "cint2"), 2, 1))))
  m$pars$indvarying <- m$pars$param %in% ind
  m
}

test_that("a full-rank level's affine effects are integrated given the rest, exactly", {
  skip_without_julia()
  .pu_joint_term()
  d <- .pu_means_data()
  d$Y2[d$id == 3] <- NA
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  cases <- list(
    list(ind = c("t0m1", "cint2", "mm1", "mm2", "mm3"), kinds = c(1L, 1L, 1L, 2L, 3L)),
    list(ind = c("drift11", "mm1", "mm3"), kinds = c(1L, 1L)),
    list(ind = c("drift11", "t0m1", "cint2", "mm2"), kinds = c(1L, 2L, 3L)))
  set.seed(29)
  for (case in cases) {
    m <- .pu_block_model(case$ind)
    options(ctsem.laplace.hybrid = TRUE)
    hy <- .pu_spec(d, m)
    options(ctsem.laplace.hybrid = FALSE)
    la <- .pu_spec(d, m)
    expect_true(isTRUE(hy$laplace$hybrid$block))
    expect_equal(sort(hy$laplace$hybrid$kind), case$kinds)
    expect_null(la$laplace$hybrid)
    for (draw in 1:2) {
      x <- rnorm(length(.pu_names(hy)), 0, 0.3)
      rh <- .pu_eval(hy, x)
      rl <- .pu_eval(la, x)
      expect_equal(rh$value, rl$value, tolerance = 1e-9)
      expect_equal(as.numeric(rh$gradient), as.numeric(rl$gradient), tolerance = 1e-7)
      fw <- .pu_eval(hy, x, "forward")
      expect_equal(as.numeric(rh$gradient), as.numeric(fw$gradient), tolerance = 1e-6)
    }
  }
  # SAEM samples every effect of the level, so a fit that runs it keeps them
  # in the layer.
  options(ctsem.laplace.hybrid = TRUE)
  sa <- .pu_spec(d, .pu_block_model(c("drift11", "mm1", "mm3")),
    optimcontrol = list(saem = 5))
  expect_null(sa$laplace$hybrid)
  # One affine effect beside the level's others is the filter's too: held as
  # a coordinate it would be approximated with the random drift, a different
  # objective, whatever it saves.
  expect_true(isTRUE(.pu_spec(d, .pu_block_model(c("drift11", "mm1")))$laplace$hybrid$block))
  expect_true(isTRUE(.pu_spec(d, .pu_block_model("mm1"))$laplace$hybrid$block))
})

test_that("each spec says which Laplace term it takes, and which compare", {
  skip_without_julia()
  # Two-step where the filter integrates intercepts beside a random drift,
  # one-step where asked for (and kept by a rebuild from `inner`), exact where
  # every effect is a mean effect, and one-step where the dynamics read the
  # state, so the filter cannot integrate them.
  d <- .pu_dyn_data()
  two <- .pu_spec(d, .pu_dyn_model(), poprank = 1, popunique = "MANIFESTMEANS")
  one <- .pu_spec(d, .pu_dyn_model(), poprank = 1, popunique = "MANIFESTMEANS",
    optimcontrol = list(laplace_onestep = TRUE))
  exact <- .pu_spec(d, .pu_model(), poprank = 1, popunique = "MANIFESTMEANS")
  # The score test's own state-dependence extension, which writes terms
  # reading the state into CINT.
  nl <- ctsem:::.ctScoreStateModel(.pu_dyn_model(), 2L)$model
  state <- .pu_spec(d, nl, poprank = 1, popunique = "MANIFESTMEANS")
  expect_identical(vapply(list(two, one, exact, state), ctsem:::.ctLaplaceTerm, ""),
    c("twostep", "onestep", "exact", "onestep"))
  expect_true(isTRUE(one$laplace$inner$onestep))
  expect_true(ctsem:::.ctLaplaceTermsDiffer(two, state))
  expect_false(ctsem:::.ctLaplaceTermsDiffer(one, state))
  expect_false(ctsem:::.ctLaplaceTermsDiffer(two, exact))
  # Whose coordinates differ: a hybrid beside no hybrid, unless the hybrid's
  # side is quadratic, where every unit has one maximum.
  expect_true(ctsem:::.ctLaplaceCoordinatesDiffer(two, state))
  expect_true(ctsem:::.ctLaplaceCoordinatesDiffer(one, state))
  expect_false(ctsem:::.ctLaplaceCoordinatesDiffer(two, one))
  expect_false(ctsem:::.ctLaplaceCoordinatesDiffer(exact, state))
  expect_identical(ctsem:::.ctLaplaceTerm(ctsem:::.ctLaplaceOneStep(two)), "onestep")
  # The option reaches the engine: the one-step spec evaluates as the layer.
  layer <- withr::with_options(list(ctsem.laplace.hybrid = FALSE),
    .pu_spec(d, .pu_dyn_model(), poprank = 1, popunique = "MANIFESTMEANS"))
  set.seed(3)
  x <- rnorm(length(.pu_names(two)), 0, 0.3)
  expect_equal(.pu_eval(one, x)$value, .pu_eval(layer, x)$value, tolerance = 1e-9)
  expect_gt(abs(.pu_eval(two, x)$value - .pu_eval(layer, x)$value), 1e-4)
})

# The same in discrete time, and a time dependent predictor's effect: affine
# too, so the filter integrates them -- a discrete model's intercept enters as
# it stands, a predictor's effect moves its column at the impulse -- and they
# must equal the layer holding them as coordinates. The predictor is nonzero on
# about a third of the rows, the first row among them for some subjects.
.pu_affine_model <- function(type = "ct", td = FALSE, ind) {
  args <- list(type = type, id = "id", manifestNames = c("Y1", "Y2", "Y3"),
    latentNames = c("eta1", "eta2"), LAMBDA = matrix(c(1, 0.8, 0, 0, 0.5, 1), 3, 2),
    DRIFT = if (type == "ct") matrix(c(-0.6, 0.2, -0.1, -0.4), 2, 2) else
      matrix(c(0.5, 0.1, -0.05, 0.6), 2, 2),
    DIFFUSION = matrix(c(0.5, 0, 0.1, 0.4), 2, 2), MANIFESTVAR = diag(0.4, 3),
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = diag(1, 2), T0MEANS = matrix(c("t0m1", 0), 2, 1),
    CINT = matrix(c(0, "cint2"), 2, 1))
  if (td) {
    args$TDpredNames <- "TD1"
    args$TDPREDEFFECT <- matrix(c("td1", 0), 2, 1)
  }
  m <- suppressWarnings(suppressMessages(do.call(ctModel, args)))
  m$pars$indvarying <- m$pars$param %in% ind
  m
}

.pu_affine_data <- function(type = "ct", td = FALSE) {
  d <- .pu_means_data()
  if (type == "dt") d$time <- round(d$time / 0.7)
  if (td) {
    set.seed(41)
    d$TD1 <- ifelse(stats::runif(nrow(d)) < 0.35, stats::rnorm(nrow(d), 1, 0.5), 0)
  }
  d
}

test_that("discrete time and a predictor's effect are integrated by the filter, exactly", {
  skip_without_julia()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  means <- c("t0m1", "cint2", "mm1", "mm2", "mm3")
  cases <- list(
    list(type = "dt", td = FALSE, ind = means, kinds = c(1L, 1L, 1L, 2L, 3L)),
    list(type = "dt", td = FALSE, ind = means, rank = 0, pu = TRUE,
      kinds = c(1L, 1L, 1L, 2L, 3L)),
    list(type = "ct", td = TRUE, ind = c("td1", "t0m1", "mm1", "mm2", "mm3"),
      kinds = c(1L, 1L, 1L, 2L, 4L)),
    list(type = "ct", td = TRUE, ind = c("td1", "cint2", "mm1"), rank = 0, pu = TRUE,
      kinds = c(1L, 3L, 4L)),
    list(type = "dt", td = TRUE, ind = c("td1", "cint2", "mm2"), kinds = c(1L, 3L, 4L)))
  set.seed(43)
  for (case in cases) {
    m <- .pu_affine_model(case$type, case$td, case$ind)
    d <- .pu_affine_data(case$type, case$td)
    spec <- function() if (is.null(case$rank)) .pu_spec(d, m) else
      .pu_spec(d, m, poprank = case$rank, popunique = case$pu)
    options(ctsem.laplace.hybrid = TRUE)
    hy <- spec()
    options(ctsem.laplace.hybrid = FALSE)
    la <- spec()
    label <- paste(case$type, if (case$td) "td" else "", case$rank)
    expect_equal(sort(hy$laplace$hybrid$kind), case$kinds, info = label)
    if (case$td) expect_equal(hy$laplace$hybrid$pred[hy$laplace$hybrid$kind == 4L], 1L,
      info = label)
    expect_null(la$laplace$hybrid)
    for (draw in 1:2) {
      x <- rnorm(length(.pu_names(hy)), 0, 0.3)
      rh <- .pu_eval(hy, x)
      rl <- .pu_eval(la, x)
      expect_equal(rh$value, rl$value, tolerance = 1e-9, info = label)
      expect_equal(as.numeric(rh$gradient), as.numeric(rl$gradient), tolerance = 1e-7,
        info = label)
      fw <- .pu_eval(hy, x, "forward")
      expect_equal(as.numeric(rh$gradient), as.numeric(fw$gradient), tolerance = 1e-6,
        info = label)
    }
  }
})

test_that("an objective with every effect in the filter sums its units as the marginal route does", {
  skip_without_julia()
  # No unit holds a coordinate -- a block of five affine effects, and own
  # variances at rank 0 -- so the Laplace evaluation sums the members' filter
  # integrals through the marginal route's chunk (`_laplace_filter_evaluate`)
  # rather than the unit loop. Against that loop on the same objective: its
  # value (`nested_gradient` keeps it), and its units' terms differentiated by
  # forward mode (`_laplace_subject_gradients_forward`), which give the rows
  # and, summed, the gradient. Then a coreset, which the samplers pass, against
  # the full evaluation's own unit terms.
  d <- .pu_means_data()
  d$Y2[d$id == 3] <- NA
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  specs <- list(
    block = .pu_spec(d, .pu_block_model(c("t0m1", "cint2", "mm1", "mm2", "mm3"))),
    own = .pu_spec(d, .pu_means_model(), poprank = 0, popunique = TRUE))
  set.seed(31)
  for (spec in specs) {
    module <- ctsem:::.ctJuliaModule(spec$project)
    get <- ctsem:::.ctJuliaGet
    o <- ctsem:::.ctJuliaObjective(handle(spec))
    expect_true(isTRUE(ctsem:::.ctJuliaCall("ContinuousTimeSEM._laplace_filter_only", o)))
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    xx <- ctsem:::.ctJuliaNumericVector(x)
    summed <- get(module$ctsem_laplace_evaluate(o, xx, gradient = TRUE))
    loop <- get(module$ctsem_laplace_evaluate(o, xx, gradient = FALSE,
      nested_gradient = TRUE))
    expect_true(isTRUE(summed$converged))
    expect_equal(summed$value, loop$value, tolerance = 1e-10)
    expect_equal(as.numeric(summed$unit_loglik), as.numeric(loop$unit_loglik),
      tolerance = 1e-10)
    rows <- get(module$ctsem_subject_gradients(o, xx))
    ref <- get(ctsem:::.ctJuliaCall(
      "ContinuousTimeSEM._laplace_subject_gradients_forward", o, xx))
    expect_equal(as.numeric(rows$scores), as.numeric(ref$scores), tolerance = 1e-7)
    expect_equal(as.numeric(summed$gradient), colSums(as.matrix(ref$scores)),
      tolerance = 1e-7)
    nunits <- length(summed$unit_loglik)
    units <- c(2L, 5L, nunits)
    w <- c(1.5, 2, 0.5)
    cs <- ctsem:::.ctJuliaCall("ContinuousTimeSEM._laplace_coreset", o, units, w)
    part <- get(module$ctsem_laplace_evaluate(o, xx, gradient = TRUE, coreset = cs))
    prior <- summed$value - sum(summed$unit_loglik)
    expect_equal(part$value - prior, sum(w * summed$unit_loglik[units]),
      tolerance = 1e-10)
    expect_true(all(is.na(part$unit_loglik[-units])))
    expect_equal(as.numeric(part$unit_loglik[units]),
      as.numeric(summed$unit_loglik[units]), tolerance = 1e-10)
    ploop <- get(module$ctsem_laplace_evaluate(o, xx, gradient = FALSE,
      nested_gradient = TRUE, coreset = cs))
    expect_equal(part$value, ploop$value, tolerance = 1e-10)
    # The importance sampler's entry points (laplace_coreset.jl) on two
    # columns, as test-julia-coreset.R checks them on a model with
    # coordinates: a subset's gradient is the full one less the scores off it,
    # and a gradient batch that teaches returns the units' rows.
    vec <- ctsem:::.ctJuliaVector
    value <- ctsem:::.ctBackendJuliaValue
    X <- cbind(x, rnorm(length(x), 0, 0.3))
    gfull <- matrix(as.numeric(value(module$ctsem_evaluate_batch_gradient(o, X))),
      ncol = 2)
    g <- matrix(as.numeric(value(module$ctsem_coreset_batch_gradient(o, X,
      vec(units), vec(w)))), ncol = 2)
    noprior <- as.matrix(get(module$ctsem_subject_gradients(o, xx, prior = FALSE))$scores)
    expect_equal(g[1, 1], part$value, tolerance = 1e-10)
    expect_equal(g[-1, 1], as.numeric(part$gradient), tolerance = 1e-10)
    expect_equal(g[-1, 1], gfull[-1, 1] - colSums(noprior) +
      colSums(noprior[units, ] * w), tolerance = 1e-8)
    tg <- value(module$ctsem_coreset_terms_gradient(o, X, vec(1L)))
    expect_equal(matrix(as.numeric(tg$gradient), ncol = 2), gfull[-1, ],
      tolerance = 1e-10)
    expect_equal(array(as.numeric(tg$scores), c(nunits, length(x), 1))[, , 1],
      noprior, tolerance = 1e-8)
    # The Hessian is the marginal route's, forward mode over the adjoint
    # (`_laplace_filter_hessian`): against central differences of the forward
    # reference's gradient, and its columns alone against it.
    H <- as.matrix(value(module$ctsem_hessian(o, xx)))
    forward <- function(y) colSums(as.matrix(get(ctsem:::.ctJuliaCall(
      "ContinuousTimeSEM._laplace_subject_gradients_forward", o,
      ctsem:::.ctJuliaNumericVector(y)))$scores))
    step <- 1e-5
    fd <- vapply(seq_along(x), function(j) {
      e <- replace(numeric(length(x)), j, step)
      (forward(x + e) - forward(x - e)) / (2 * step)
    }, numeric(length(x)))
    expect_equal(H, (fd + t(fd)) / 2, tolerance = 1e-6)
    cols <- c(1L, length(x))
    expect_equal(as.matrix(value(module$ctsem_hessian_columns(o, xx, vec(cols)))),
      H[, cols], tolerance = 1e-10)
  }
})

test_that("a measurement error written in a time dependent predictor keeps the deviations integrated, exactly", {
  skip_without_julia()
  .pu_joint_term()
  # A study's known response rounding as a per-row variance q added to each
  # item's error, MANIFESTVAR = sqrt(q + sd^2): a calculation, but in a
  # predictor and parameters only, so each row's covariances and gains are fixed
  # and the filter still integrates the own intercept deviations exactly. The
  # hybrid applies, and equals the layer holding them as coordinates.
  error <- matrix("0", 3, 3)
  diag(error) <- c("sqrt(q + mvar1^2)", "sqrt(q + mvar2^2)", "sqrt(q + mvar3^2)")
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = "id", manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta1",
    TDpredNames = "q", TDPREDEFFECT = matrix(0, 1, 1),
    LAMBDA = matrix(c(1, 0.8, 1.2), 3, 1), DRIFT = matrix("drift"),
    DIFFUSION = matrix("diffusion"),
    PARS = c("mvar1|1e-10 + 5 * log1p_exp(2 * param)",
      "mvar2|1e-10 + 5 * log1p_exp(2 * param)",
      "mvar3|1e-10 + 5 * log1p_exp(2 * param)"),
    MANIFESTVAR = error,
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
  m$pars$indvarying <- m$pars$param %in% c("drift", "diffusion", "mm1", "mm2", "mm3")
  d <- .pu_dyn_data()
  d$q <- ifelse(d$id <= 12, (10 / 6)^2 / 12, 0.1^2 / 12)
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  spec <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  options(ctsem.laplace.hybrid = FALSE)
  layer <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  expect_equal(length(spec$laplace$hybrid$effect), 3L)
  set.seed(17)
  for (draw in 1:2) {
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    adjoint <- .pu_eval(spec, x, "adjoint")
    forward <- .pu_eval(spec, x, "forward")
    full <- .pu_eval(layer, x, "adjoint")
    expect_equal(adjoint$value, full$value, tolerance = 1e-9)
    expect_equal(as.numeric(adjoint$gradient), as.numeric(full$gradient),
      tolerance = 1e-7)
    expect_equal(as.numeric(adjoint$gradient), as.numeric(forward$gradient),
      tolerance = 1e-6)
  }
  # A calculation reading a state still keeps the deviations in the layer.
  m2 <- m
  m2$pars$param[m2$pars$matrix == "MANIFESTVAR" & m2$pars$row == 1 &
    m2$pars$col == 1] <- "sqrt(q + mvar1^2 + 0.01 * state[1]^2)"
  options(ctsem.laplace.hybrid = TRUE)
  expect_null(.pu_spec(d, m2, poprank = 1, popunique = "MANIFESTMEANS")$laplace$hybrid)

  # The same rounding read from a time independent predictor: one value per
  # subject, so exactly the time dependent version's value and gradient, with
  # the deviations still integrated. The stan backend has no such
  # reference.
  mt <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = "id", manifestNames = c("Y1", "Y2", "Y3"), latentNames = "eta1",
    TIpredNames = "r", tipredDefault = FALSE,
    LAMBDA = matrix(c(1, 0.8, 1.2), 3, 1), DRIFT = matrix("drift"),
    DIFFUSION = matrix("diffusion"),
    PARS = c("mvar1|1e-10 + 5 * log1p_exp(2 * param)",
      "mvar2|1e-10 + 5 * log1p_exp(2 * param)",
      "mvar3|1e-10 + 5 * log1p_exp(2 * param)"),
    MANIFESTVAR = {
      e <- matrix("0", 3, 3)
      diag(e) <- c("sqrt(r + mvar1^2)", "sqrt(r + mvar2^2)", "sqrt(r + mvar3^2)")
      e
    },
    MANIFESTMEANS = matrix(c("mm1", "mm2", "mm3"), 3, 1),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0))))
  mt$pars$indvarying <- mt$pars$param %in% c("drift", "diffusion", "mm1", "mm2", "mm3")
  dt <- d
  dt$r <- dt$q
  tispec <- .pu_spec(dt, mt, poprank = 1, popunique = "MANIFESTMEANS")
  expect_equal(length(tispec$laplace$hybrid$effect), 3L)
  expect_equal(.pu_names(tispec), .pu_names(spec))
  set.seed(17)
  for (draw in 1:2) {
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    viatd <- .pu_eval(spec, x)
    viati <- .pu_eval(tispec, x)
    expect_equal(viati$value, viatd$value, tolerance = 1e-12)
    expect_equal(as.numeric(viati$gradient), as.numeric(viatd$gradient),
      tolerance = 1e-10)
  }
  # Population matrices read the predictor at zero, or at a value supplied,
  # though it has no effect on any parameter.
  classed <- structure(tispec, class = c("ctJuliaModel", "ctFitModel"))
  at0 <- ctBackendParMatrices(classed, raw = x, trim = FALSE)$MANIFESTVAR
  at5 <- ctBackendParMatrices(classed, raw = x, tipreds = 0.5, trim = FALSE)$MANIFESTVAR
  expect_equal(unname(diag(at5)^2 - diag(at0)^2), rep(0.5, 3), tolerance = 1e-10)
  # A subject's missing value of a predictor a cell reads is imputed, and the
  # cell reads the imputed value; or sampled, a parameter the cell reads, whose
  # gradient comes back through the cell. The model has no effect of the
  # predictor, so without that route only the imputation's own term would.
  gappy <- dt
  gappy$r[gappy$id == 3] <- NA
  imputed <- suppressWarnings(.pu_spec(gappy, mt, poprank = 1,
    popunique = "MANIFESTMEANS"))
  expect_equal(imputed$ti_imputed$subject, 3L)
  expect_true(is.finite(imputed$tipred_data[3, 1]))
  sampled <- ctsem:::.ctJuliaTIMissingSampled(imputed)
  slot <- sampled$ti_missing$parameter
  expect_equal(slot, length(x) + 1L)
  xs <- c(x, imputed$ti_imputed$mu + 0.3)
  at <- .pu_eval(sampled, xs)
  h <- 1e-5
  e <- replace(numeric(length(xs)), slot, h)
  fd <- (.pu_eval(sampled, xs + e)$value - .pu_eval(sampled, xs - e)$value) / (2 * h)
  expect_equal(as.numeric(at$gradient)[slot], fd, tolerance = 1e-6)
  expect_error(suppressWarnings(suppressMessages(ctFit(dt, mt, fit = FALSE,
    backend = "stan"))), "the stan backend does not", fixed = TRUE)
})

test_that("the soft-direction quadrature on integrated deviations is the layer's, unit for unit", {
  skip_without_julia()
  .pu_joint_term()
  # The gate reads the joint curvature's smallest eigenvalue, which the
  # profile's can exceed, and a unit it flags is scored in joint coordinates
  # with the filter at fixed deviations. The band is widened (hi 0.95) so that
  # units are flagged on this fixture at all, and the count is asserted so the
  # comparison cannot pass without the quadrature running.
  m <- .pu_dyn_model()
  d <- .pu_dyn_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  spec <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS",
    optimcontrol = list(laplace_soft_directions = "quadrature"))
  options(ctsem.laplace.hybrid = FALSE)
  layer <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS",
    optimcontrol = list(laplace_soft_directions = "quadrature"))
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  objectives <- list(ctsem:::.ctJuliaObjective(handle(spec)),
    ctsem:::.ctJuliaObjective(handle(layer)))
  on.exit(ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_quadrature_adjoint!", TRUE),
    add = TRUE)
  previous <- lapply(objectives, function(o) ctsem:::.ctJuliaCall(
    "ContinuousTimeSEM.ctsem_set_soft_directions!", o, "quadrature", hi = 0.95))
  on.exit(for (i in seq_along(objectives)) ctsem:::.ctJuliaCall(
    "ContinuousTimeSEM.ctsem_set_soft_directions!", objectives[[i]], "quadrature",
    hi = previous[[i]]$hi), add = TRUE)
  # The count the last evaluation left, read as the field it is.
  scored <- function(o) as.integer(ctsem:::.ctJuliaCall("getfield", o,
    ctsem:::.ctJuliaEval(":soft_quadrature_units")))
  # 10 and 18 units flagged at these two draws.
  for (seed in c(2, 4)) {
    set.seed(seed)
    x <- rnorm(length(.pu_names(spec)), 0, 1)
    full <- .pu_eval(layer, x)
    expect_gt(scored(objectives[[2]]), 0L)
    hybrid <- .pu_eval(spec, x)
    expect_equal(scored(objectives[[1]]), scored(objectives[[2]]))
    expect_equal(hybrid$value, full$value, tolerance = 1e-9)
    expect_equal(as.numeric(hybrid$gradient), as.numeric(full$gradient),
      tolerance = 1e-7)
    # The quadrature's units' gradient by the reverse pass (the default) against
    # forward mode over the parameters, for the layer and the hybrid.
    for (s in list(layer, spec)) {
      ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_quadrature_adjoint!", FALSE)
      forward <- .pu_eval(s, x)
      ctsem:::.ctJuliaCall("ContinuousTimeSEM.ctsem_set_soft_quadrature_adjoint!", TRUE)
      reverse <- .pu_eval(s, x)
      expect_equal(reverse$value, forward$value, tolerance = 1e-12)
      expect_equal(as.numeric(reverse$gradient), as.numeric(forward$gradient),
        tolerance = 1e-7)
    }
  }
  # At full rank the intercepts are a block integrated given the dynamics'
  # effects, and the gate decides on the same joint curvature. At these points
  # the two inner solves reach the same modes. At seed 2 they do not: 16 units
  # reach a lower mode with the block, its term at the layer's mode being the
  # layer's -- a mode search over two coordinates instead of five, not the
  # gate (review/FITTING-filter-effects-2026-10-24.md).
  options(ctsem.laplace.hybrid = TRUE)
  fspec <- .pu_spec(d, m, optimcontrol = list(laplace_soft_directions = "quadrature"))
  options(ctsem.laplace.hybrid = FALSE)
  flayer <- .pu_spec(d, m, optimcontrol = list(laplace_soft_directions = "quadrature"))
  expect_true(isTRUE(fspec$laplace$hybrid$block))
  fobj <- list(ctsem:::.ctJuliaObjective(handle(fspec)),
    ctsem:::.ctJuliaObjective(handle(flayer)))
  fprev <- lapply(fobj, function(o) ctsem:::.ctJuliaCall(
    "ContinuousTimeSEM.ctsem_set_soft_directions!", o, "quadrature", hi = 0.95))
  on.exit(for (i in seq_along(fobj)) ctsem:::.ctJuliaCall(
    "ContinuousTimeSEM.ctsem_set_soft_directions!", fobj[[i]], "quadrature",
    hi = fprev[[i]]$hi), add = TRUE)
  for (seed in c(3, 4)) {
    set.seed(seed)
    x <- rnorm(length(.pu_names(fspec)), 0, 1)
    full <- .pu_eval(flayer, x)
    hybrid <- .pu_eval(fspec, x)
    expect_equal(scored(fobj[[1]]), scored(fobj[[2]]))
    expect_equal(hybrid$value, full$value, tolerance = 1e-9)
    expect_equal(as.numeric(hybrid$gradient), as.numeric(full$gradient),
      tolerance = 1e-7)
  }
})

test_that("quadrature integrates the filter's deviations at every node, and spans the shared effects alone", {
  skip_without_julia()
  # Under the hybrid a node's integrand is the members' likelihood with their
  # own deviations integrated exactly (the profile less logdet M / 2), so the
  # rule spans the one shared effect; on the layer it spans the effect and all
  # three deviations. Both converge on the same integral. The continuation on
  # the hybrid is that quadrature at its centre, and its gradient is its
  # value's, frozen and placed alike -- the own variances, which the filter
  # reads, seeded with the parameters it reads -- as central differences
  # confirm.
  m <- .pu_dyn_model()
  d <- .pu_dyn_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  spec <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  options(ctsem.laplace.hybrid = FALSE)
  layer <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(spec$project)
  oh <- ctsem:::.ctJuliaObjective(handle(spec))
  ol <- ctsem:::.ctJuliaObjective(handle(layer))
  set.seed(5)
  x <- rnorm(length(.pu_names(spec)), 0, 0.3)
  xx <- ctsem:::.ctJuliaNumericVector(x)
  quad <- function(o, nodes) ctsem:::.ctBackendJuliaValue(
    module$ctsem_laplace_quadrature(o, xx, nodes = as.integer(nodes),
      contributions = TRUE))
  h9 <- quad(oh, 9)
  l9 <- quad(ol, 9)
  # Per subject, against the layer's 9^4-node rule.
  expect_equal(as.numeric(h9$subject_loglik), as.numeric(l9$subject_loglik),
    tolerance = 1e-6)
  expect_equal(quad(oh, 15)$value, h9$value, tolerance = 1e-10)

  cont <- module$ctsem_laplace_continuation(oh, xx, nodes = 5L, tolerance = -1)
  info <- ctsem:::.ctJuliaGet(module$ctsem_laplace_continuation_info(cont))
  expect_equal(as.integer(info$nflagged), 24L)
  expect_equal(as.numeric(info$value), quad(oh, 5)$value, tolerance = 1e-10)
  value <- function(z) as.numeric(ctsem:::.ctJuliaGet(
    module$ctsem_laplace_continuation_evaluate(cont,
      ctsem:::.ctJuliaNumericVector(z), gradient = FALSE))$value)
  g <- as.numeric(ctsem:::.ctJuliaGet(module$ctsem_laplace_continuation_evaluate(
    cont, xx))$gradient)
  v <- rnorm(length(x))
  v <- v / sqrt(sum(v^2))
  h <- 1e-4
  expect_equal((value(x + h * v) - value(x - h * v)) / (2 * h), sum(g * v),
    tolerance = 1e-6)
  # The refined fit's objective on the same hybrid, each unit's rule placed at
  # every point: its value at the centre is the placement's, and its gradient,
  # through the placement, is its value's.
  placed <- module$ctsem_laplace_placed(cont)
  pvalue <- function(z) as.numeric(ctsem:::.ctJuliaGet(
    module$ctsem_laplace_placed_evaluate(placed, ctsem:::.ctJuliaNumericVector(z),
      gradient = FALSE))$value)
  pg <- as.numeric(ctsem:::.ctJuliaGet(module$ctsem_laplace_placed_evaluate(
    placed, xx))$gradient)
  expect_equal(pvalue(x), as.numeric(info$value), tolerance = 1e-10)
  expect_equal((pvalue(x + h * v) - pvalue(x - h * v)) / (2 * h), sum(pg * v),
    tolerance = 1e-6)
})

test_that("leave-one-out and linearised draws through the hybrid are the layer's", {
  skip_without_julia()
  .pu_joint_term()
  # The deviations each filter integrates are drawn with the shared effect from
  # their joint Laplace posterior, in the layer's coordinates and order -- an
  # item a subject never answers from its prior -- so with one seed the draws,
  # their densities and every row's likelihood at them are the layer's. The
  # unit terms at parameter draws are the objective's, which is the layer's.
  m <- .pu_dyn_model()
  d <- .pu_dyn_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  spec <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  options(ctsem.laplace.hybrid = FALSE)
  layer <- .pu_spec(d, m, poprank = 1, popunique = "MANIFESTMEANS")
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(spec$project)
  objectives <- list(hybrid = ctsem:::.ctJuliaObjective(handle(spec)),
    layer = ctsem:::.ctJuliaObjective(handle(layer)))
  set.seed(9)
  x <- rnorm(length(.pu_names(spec)), 0, 0.3)
  draws <- lapply(objectives, function(o) ctsem:::.ctBackendJuliaValue(
    module$ctsem_laplace_effect_draws(o, ctsem:::.ctJuliaNumericVector(x), 12L,
      seed = 7L, scale = 1.2)))
  expect_true(all(as.logical(draws$hybrid$converged)))
  for (f in c("logq", "logprior", "llrow")) {
    expect_equal(as.numeric(draws$hybrid[[f]]), as.numeric(draws$layer[[f]]),
      tolerance = 1e-6, info = f)
  }
  at <- cbind(x, x + rnorm(length(x), 0, 0.05))
  terms <- lapply(objectives, function(o) ctsem:::.ctBackendJuliaValue(
    module$ctsem_unit_terms(o, ctsem:::.ctJuliaPut(at))))
  expect_equal(as.numeric(terms$hybrid$unit_loglik),
    as.numeric(terms$layer$unit_loglik), tolerance = 1e-8)
  # Subject parameters at parameter draws. Linearised around the estimate
  # (`tolerance = Inf`), the deviations' modes move with the parameters,
  # directly and through the shared effect's, as the layer's coordinates do.
  # Checked at a small tolerance, both are the modes at each draw; at the
  # default each is within 0.1 posterior sd of them, and the two differ by up
  # to 0.03.
  values <- function(o, tol) as.numeric(ctsem:::.ctBackendJuliaValue(
    module$ctsem_laplace_subject_values(o, ctsem:::.ctJuliaPut(t(at)),
      ctsem:::.ctJuliaNumericVector(x), tolerance = tol)))
  for (tol in c(Inf, 1e-8)) {
    v <- lapply(objectives, values, tol = tol)
    expect_equal(v$hybrid, v$layer, tolerance = 1e-6, info = format(tol))
  }
})

test_that("reporting through the hybrid is the layer's: population, subjects, modes, Kalman", {
  skip_without_julia()
  .pu_joint_term()
  # Each subject's parameters carry its filter-integrated deviations at their
  # conditional modes, the population sds their own variances, the modes
  # report their joint posterior sd, and the Kalman output is a plug-in filter
  # at those parameters: all what the layer holding the deviations as
  # coordinates reports, on a model with shared effects on the dynamics and on
  # the diagonal (rank 0) one.
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  d <- .pu_dyn_data()
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  # The third case is full rank: the intercepts are a block integrated given
  # the dynamics' effects.
  cases <- list(list(m = .pu_dyn_model(), rank = 1, pu = "MANIFESTMEANS"),
    list(m = .pu_model(), rank = 0, pu = TRUE),
    list(m = .pu_dyn_model()))
  spec_of <- function(case) if (is.null(case$rank)) .pu_spec(d, case$m) else
    .pu_spec(d, case$m, poprank = case$rank, popunique = case$pu)
  set.seed(21)
  for (case in cases) {
    options(ctsem.laplace.hybrid = TRUE)
    hy <- spec_of(case)
    options(ctsem.laplace.hybrid = FALSE)
    la <- spec_of(case)
    expect_false(is.null(hy$laplace$hybrid))
    x <- rnorm(length(.pu_names(hy)), 0, 0.3)
    module <- ctsem:::.ctJuliaModule(hy$project)
    report <- function(s) {
      o <- ctsem:::.ctJuliaObjective(handle(s))
      xx <- ctsem:::.ctJuliaNumericVector(x)
      list(
        population = as.matrix(ctsem:::.ctBackendJuliaValue(
          module$ctsem_laplace_popcov(o, xx, 1L))),
        subjects = as.numeric(ctsem:::.ctBackendJuliaValue(
          module$ctsem_laplace_subject_values(o, xx))),
        modes = ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_modes(o, xx, 1L)),
        kalman = ctsem:::.ctBackendJuliaValue(module$ctsem_kalman(o, xx,
          subject_matrices = FALSE)))
    }
    rh <- report(hy)
    rl <- report(la)
    expect_equal(rh$population, rl$population, tolerance = 1e-10)
    expect_equal(rh$subjects, rl$subjects, tolerance = 1e-7)
    expect_equal(as.numeric(rh$modes$raw), as.numeric(rl$modes$raw), tolerance = 1e-7)
    expect_equal(as.numeric(rh$modes$raw_sd), as.numeric(rl$modes$raw_sd),
      tolerance = 1e-7)
    for (f in c("eta", "etacov", "y", "ycov", "llrow")) {
      expect_equal(as.numeric(rh$kalman[[f]]), as.numeric(rl$kalman[[f]]),
        tolerance = 1e-7, info = f)
    }
  }
})

test_that("sequential predictions are the fitted model's own, row by row", {
  skip_without_julia()
  .pu_joint_term()
  # Each row's prediction from the subject's earlier rows alone, the effects at
  # their Laplace posterior given those rows. Checked: the rows' log predictive
  # densities sum to the objective (no priors, so it is the subjects' terms
  # alone); the last row's updated values, conditional on the whole record,
  # are the plug-in filter's at the fitted modes; a subject's first prediction,
  # with nothing observed, adds the population covariance of the intercepts to
  # the filter's own; and the hybrid and the layer agree.
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  d <- .pu_dyn_data()
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  set.seed(31)
  cases <- list(list(m = .pu_model(), linear = TRUE),
    list(m = .pu_dyn_model(), linear = FALSE))
  for (case in cases) {
    out <- list()
    x <- NULL
    for (h in c(TRUE, FALSE)) {
      options(ctsem.laplace.hybrid = h)
      spec <- .pu_spec(d, case$m, poprank = 1, popunique = "MANIFESTMEANS",
        priors = FALSE)
      if (is.null(x)) x <- rnorm(length(.pu_names(spec)), 0, 0.3)
      module <- ctsem:::.ctJuliaModule(spec$project)
      o <- ctsem:::.ctJuliaObjective(handle(spec))
      xx <- ctsem:::.ctJuliaNumericVector(x)
      seq <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(o, xx))
      value <- ctFitObjective(handle(spec), x, gradient = FALSE, cores = 1L)$value
      expect_equal(sum(seq$llrow), value, tolerance = 1e-8)
      kal <- ctsem:::.ctBackendJuliaValue(module$ctsem_kalman(o, xx,
        subject_matrices = FALSE))
      subject <- as.integer(seq$subject)
      last <- as.integer(tapply(seq_along(subject), subject, max))
      expect_equal(seq$eta[2, last, , drop = FALSE], kal$eta[2, last, , drop = FALSE],
        tolerance = 1e-7)
      expect_equal(seq$y[2, last, , drop = FALSE], kal$y[2, last, , drop = FALSE],
        tolerance = 1e-7)
      # Smoothed: the plug-in smoother's means at the modes, its covariance
      # widened by the effects' posterior given the whole record, and at a
      # subject's last row the updated values.
      expect_equal(seq$eta[3, , , drop = FALSE], kal$eta[3, , , drop = FALSE],
        tolerance = 1e-7)
      expect_equal(seq$y[3, , , drop = FALSE], kal$y[3, , , drop = FALSE],
        tolerance = 1e-7)
      for (f in c("eta", "y")) {
        expect_equal(seq[[f]][3, last, , drop = FALSE], seq[[f]][2, last, , drop = FALSE],
          tolerance = 1e-10)
      }
      for (f in c("etacov", "ycov")) {
        expect_equal(seq[[f]][3, last, , , drop = FALSE],
          seq[[f]][2, last, , , drop = FALSE], tolerance = 1e-10)
      }
      # The manifest intercepts' uncertainty widens both the observations and
      # the states inferred from them.
      for (f in c("etacov", "ycov")) {
        added <- lapply(seq_along(subject), function(r)
          matrix(seq[[f]][3, r, , ] - kal[[f]][3, r, , ], dim(seq[[f]])[3]))
        expect_gt(min(vapply(added, function(a) min(eigen(a, symmetric = TRUE,
          only.values = TRUE)$values), numeric(1))), -1e-8)
        expect_gt(max(vapply(added, function(a) sum(diag(a)), numeric(1))), 1e-3)
      }
      if (case$linear && h) {
        first <- as.integer(tapply(seq_along(subject), subject, min))
        base <- ctsem:::.ctBackendJuliaValue(module$ctsem_kalman(o, xx,
          subject_matrices = FALSE, from_level = 2L))
        popcov <- as.matrix(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_popcov(o,
          xx, 1L)))
        slope <- spec$laplace$hybrid$slope
        rows <- spec$laplace$hybrid$target[spec$laplace$hybrid$kind == 1L]
        added <- matrix(0, 3, 3)
        added[rows, rows] <- diag(slope, 3) %*% popcov %*% diag(slope, 3)
        for (r in first) {
          expect_equal(seq$ycov[1, r, , ], base$ycov[1, r, , ] + added, tolerance = 1e-8)
        }
      }
      out[[as.character(h)]] <- seq
    }
    for (f in c("eta", "etacov", "y", "ycov", "llrow")) {
      expect_equal(out[["TRUE"]][[f]], out[["FALSE"]][[f]], tolerance = 1e-7, info = f)
    }
  }
})

test_that("a subject with nothing observed is predicted and reported as the layer does", {
  skip_without_julia()
  .pu_joint_term()
  # A new patient with no data, as ctPredict(newdata =) is asked for: its
  # effects reach no observed item, so its coordinate is inactive and its
  # curvature takes no Jacobian (`_laplace_unit_curvature_pruned`), while the
  # filter still integrates the initial mean's and intercept's deviations,
  # whose columns need no observation. The curvature's hook saw no pass for
  # it, and the sequential predictions stopped laying out the joint
  # coordinates ("integrates 0 deviations ... laid out for 3").
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  d <- .pu_means_data()
  d[d$id == 5, c("Y1", "Y2", "Y3")] <- NA
  m <- .pu_block_model(c("drift11", "t0m1", "cint2", "mm2"))
  set.seed(37)
  x <- NULL
  out <- list()
  for (h in c(TRUE, FALSE)) {
    options(ctsem.laplace.hybrid = h)
    spec <- .pu_spec(d, m, priors = FALSE)
    if (h) expect_true(isTRUE(spec$laplace$hybrid$block))
    if (is.null(x)) x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    module <- ctsem:::.ctJuliaModule(spec$project)
    o <- ctsem:::.ctJuliaObjective(handle(spec))
    xx <- ctsem:::.ctJuliaNumericVector(x)
    out[[as.character(h)]] <- list(
      seq = ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(o, xx)),
      modes = ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_modes(o, xx, 1L)))
  }
  for (f in c("eta", "etacov", "y", "ycov", "llrow")) {
    expect_equal(out[["TRUE"]]$seq[[f]], out[["FALSE"]]$seq[[f]], tolerance = 1e-7,
      info = f)
  }
  for (f in c("raw", "raw_sd")) {
    expect_equal(as.numeric(out[["TRUE"]]$modes[[f]]),
      as.numeric(out[["FALSE"]]$modes[[f]]), tolerance = 1e-7, info = f)
  }
})

test_that("a unit with every effect in the filter predicts its rows from one pass", {
  skip_without_julia()
  # No coordinate, so one filter pass gives every row
  # (`_laplace_sequential_filtered!`); the layer holds the same effects as
  # coordinates and re-solves every prefix. A block with a predictor's effect
  # in continuous time, and own variances in discrete time, with a manifest
  # missing on some rows.
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  means <- c("t0m1", "cint2", "mm1", "mm2", "mm3")
  cases <- list(
    list(type = "ct", td = TRUE, ind = c("td1", "t0m1", "mm1", "mm2", "mm3")),
    list(type = "dt", td = FALSE, ind = means, rank = 0, pu = TRUE))
  set.seed(47)
  for (case in cases) {
    m <- .pu_affine_model(case$type, case$td, case$ind)
    d <- .pu_affine_data(case$type, case$td)
    d$Y2[d$id %in% c(2, 5) & seq_len(nrow(d)) %% 3 == 0] <- NA
    label <- paste(case$type, if (case$td) "td" else "", case$rank)
    out <- list()
    x <- NULL
    for (h in c(TRUE, FALSE)) {
      options(ctsem.laplace.hybrid = h)
      spec <- if (is.null(case$rank)) .pu_spec(d, m, priors = FALSE) else
        .pu_spec(d, m, poprank = case$rank, popunique = case$pu, priors = FALSE)
      if (is.null(x)) x <- rnorm(length(.pu_names(spec)), 0, 0.3)
      module <- ctsem:::.ctJuliaModule(spec$project)
      o <- ctsem:::.ctJuliaObjective(handle(spec))
      expect_identical(isTRUE(ctsem:::.ctJuliaCall("ContinuousTimeSEM._laplace_filter_only",
        o)), h, info = label)
      xx <- ctsem:::.ctJuliaNumericVector(x)
      seq <- ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(o, xx))
      value <- ctFitObjective(handle(spec), x, gradient = FALSE, cores = 1L)$value
      expect_equal(sum(seq$llrow), value, tolerance = 1e-8, info = label)
      out[[as.character(h)]] <- seq
    }
    for (f in c("eta", "etacov", "y", "ycov", "llrow", "effect", "effectcov")) {
      expect_equal(out[["TRUE"]][[f]], out[["FALSE"]][[f]], tolerance = 1e-7,
        info = paste(label, f))
    }
  }
})

test_that("a sequential prediction does not see the subject's later data", {
  skip_without_julia()
  # Subject 1's observations after time 2 withheld: its predicted and updated
  # values up to then are unchanged. The plug-in filter, at modes from the
  # whole record, moves -- which is what makes this a test of anything.
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  d <- .pu_dyn_data()
  cut <- d
  cut[cut$id == 1 & cut$time > 2, c("Y1", "Y2", "Y3")] <- NA
  m <- .pu_dyn_model()
  set.seed(41)
  x <- NULL
  report <- function(dd) {
    spec <- .pu_spec(dd, m, poprank = 1, popunique = "MANIFESTMEANS")
    if (is.null(x)) x <<- rnorm(length(.pu_names(spec)), 0, 0.3)
    module <- ctsem:::.ctJuliaModule(spec$project)
    o <- ctsem:::.ctJuliaObjective(handle(spec))
    xx <- ctsem:::.ctJuliaNumericVector(x)
    list(seq = ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_sequential(o, xx)),
      plug = ctsem:::.ctBackendJuliaValue(module$ctsem_kalman(o, xx,
        subject_matrices = FALSE)))
  }
  full <- report(d)
  part <- report(cut)
  rows <- which(full$seq$subject == 1)[d$time[d$id == 1] <= 2]
  # Predicted and updated; the smoothed rows condition on the whole record.
  at <- function(a) if (length(dim(a)) == 3L) a[1:2, rows, , drop = FALSE] else
    a[1:2, rows, , , drop = FALSE]
  for (f in c("eta", "etacov", "y", "ycov")) {
    expect_equal(at(full$seq[[f]]), at(part$seq[[f]]), tolerance = 1e-9, info = f)
  }
  expect_false(isTRUE(all.equal(full$plug$y[1, rows, , drop = FALSE],
    part$plug$y[1, rows, , drop = FALSE], tolerance = 1e-9)))
})

test_that("a fit with own variances converges and reports them", {
  skip_without_julia()
  skip_on_cran()
  d <- .pu_data()
  fit <- suppressMessages(suppressWarnings(ctFit(d, .pu_model(), backend = "julia",
    intoverpop = "laplace", poprank = 1, popunique = TRUE, priors = TRUE,
    cores = 1)))
  expect_true(isTRUE(fit$optim$converged))
  s <- summary(fit)
  expect_equal(nrow(s$popsd), 3L)
  # Each item's person means vary independently in the data, so the own
  # variances carry the spread: no sd collapses to zero.
  expect_true(all(s$popsd[, "mean"] > 0.3))
  # The fit integrates the own variances in its filter, and its reports read
  # them from that objective: the same as the layer holding them as
  # coordinates reports, which the fit with its hybrid record removed uses.
  expect_false(is.null(fit$model_spec$laplace$hybrid))
  layer <- fit
  layer$model_spec$laplace$hybrid <- NULL
  expect_equal(summary(layer)$popsd, s$popsd, tolerance = 1e-8)
  expect_equal(ctSubjectPars(layer), ctSubjectPars(fit), tolerance = 1e-6)
  quiet <- function(x) suppressWarnings(suppressMessages(x))
  kh <- quiet(ctKalman(fit, subjects = 1:3))
  kl <- quiet(ctKalman(layer, subjects = 1:3))
  numeric <- vapply(kh, is.numeric, logical(1))
  expect_equal(kh[numeric], kl[numeric], tolerance = 1e-6)
})

# Beside a categorical indicator the filter integrates initial means alone, by
# widening the first state's covariance (`_hybrid_fold!`): a Gaussian item
# on one process, a binary item on the other, each process's initial mean and
# intercept varying over people.
.pu_fold_model <- function(ind = c("t0m1", "t0m2", "cint1", "cint2")) {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct",
    id = "id", manifestNames = c("Y1", "B2"), latentNames = c("eta1", "eta2"),
    manifesttype = c(0, 1), LAMBDA = diag(2),
    DRIFT = matrix(c(-0.8, 0.4, 0, -0.7), 2, 2),
    DIFFUSION = matrix(c(0.8, 0, 0, 0.9), 2, 2), MANIFESTVAR = diag(c(0.5, 0)),
    MANIFESTMEANS = matrix(0, 2, 1), T0VAR = diag(1, 2),
    T0MEANS = matrix(c("t0m1", "t0m2"), 2, 1),
    CINT = matrix(c("cint1", "cint2"), 2, 1))))
  m$pars$indvarying <- m$pars$param %in% ind
  m
}

.pu_fold_data <- function() {
  set.seed(29)
  n <- 30; t <- 10
  d <- data.frame(id = rep(seq_len(n), each = t), time = rep(seq_len(t) - 1, n) * 0.5)
  start <- matrix(rnorm(n * 2), n, 2)
  level <- matrix(rnorm(n * 2, 0, 0.7), n, 2)
  eta <- matrix(0, n * t, 2)
  for (i in seq_len(n)) {
    e <- start[i, ]
    for (k in seq_len(t)) {
      if (k > 1) e <- c(0.7 * e[1], 0.2 * e[1] + 0.7 * e[2]) + 0.3 * level[i, ] +
        rnorm(2, 0, 0.6)
      eta[(i - 1) * t + k, ] <- e
    }
  }
  d$Y1 <- eta[, 1] + rnorm(n * t, 0, 0.5)
  d$B2 <- rbinom(n * t, 1, plogis(eta[, 2]))
  d$B2[d$id > 24 & d$time > 2] <- NA
  d
}

test_that("beside a categorical indicator the filter integrates initial means alone", {
  skip_without_julia()
  d <- .pu_fold_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  hy <- .pu_spec(d, .pu_fold_model())
  expect_equal(hy$laplace$hybrid$kind, c(2L, 2L))
  expect_true(isTRUE(hy$laplace$hybrid$fold))
  expect_identical(ctsem:::.ctLaplaceTerm(hy), "twostep")
  # A fold has no profile, so its one-step term is the layer's, every effect a
  # coordinate, whether a comparison asks or a user does.
  expect_null(ctsem:::.ctLaplaceOneStep(hy)$laplace$hybrid)
  withr::with_options(list(pu.onestep = TRUE),
    expect_null(.pu_spec(d, .pu_fold_model())$laplace$hybrid))
  # The intercepts stay coordinates: the adjoint, the hand-coded sweeps'
  # curvature and trace terms, against forward mode.
  set.seed(37)
  for (draw in 1:2) {
    x <- rnorm(length(.pu_names(hy)), 0, 0.3)
    rh <- .pu_eval(hy, x)
    fw <- .pu_eval(hy, x, "forward")
    expect_equal(rh$value, fw$value, tolerance = 1e-10)
    expect_equal(as.numeric(rh$gradient), as.numeric(fw$gradient), tolerance = 1e-6)
  }
  # One process's initial mean folded beside two latents: the fold's factor
  # is two latents by one deviation, where the cases above have it square.
  one <- .pu_spec(d, .pu_fold_model(c("t0m1", "cint1", "cint2")))
  expect_equal(one$laplace$hybrid$kind, 2L)
  x <- rnorm(length(.pu_names(one)), 0, 0.3)
  rh <- .pu_eval(one, x)
  fw <- .pu_eval(one, x, "forward")
  expect_equal(rh$value, fw$value, tolerance = 1e-10)
  expect_equal(as.numeric(rh$gradient), as.numeric(fw$gradient), tolerance = 1e-6)
})

test_that("initial means alone are folded as the augmented route integrates them", {
  skip_without_julia()
  skip_on_cran()
  # No coordinate is left, so the evaluation sums the members' filters through
  # the marginal route's chunk (`_laplace_filter_evaluate`): its value against
  # the unit loop, its rows against forward mode, and its Hessian (forward
  # over the adjoint, the fold's tangents through the factor) against central
  # differences of those.
  d <- .pu_fold_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  m <- .pu_fold_model(c("t0m1", "t0m2"))
  spec <- .pu_spec(d, m)
  expect_true(isTRUE(spec$laplace$hybrid$fold))
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(spec$project)
  get <- ctsem:::.ctJuliaGet
  value <- ctsem:::.ctBackendJuliaValue
  o <- ctsem:::.ctJuliaObjective(handle(spec))
  expect_true(isTRUE(ctsem:::.ctJuliaCall("ContinuousTimeSEM._laplace_filter_only", o)))
  set.seed(41)
  x <- rnorm(length(.pu_names(spec)), 0, 0.3)
  xx <- ctsem:::.ctJuliaNumericVector(x)
  summed <- get(module$ctsem_laplace_evaluate(o, xx, gradient = TRUE))
  loop <- get(module$ctsem_laplace_evaluate(o, xx, gradient = FALSE,
    nested_gradient = TRUE))
  expect_equal(summed$value, loop$value, tolerance = 1e-10)
  forward <- function(y) as.matrix(get(ctsem:::.ctJuliaCall(
    "ContinuousTimeSEM._laplace_subject_gradients_forward", o,
    ctsem:::.ctJuliaNumericVector(y)))$scores)
  expect_equal(as.numeric(summed$gradient), colSums(forward(x)), tolerance = 1e-7)
  H <- as.matrix(value(module$ctsem_hessian(o, xx)))
  step <- 1e-5
  fd <- vapply(seq_along(x), function(j) {
    e <- replace(numeric(length(x)), j, step)
    (colSums(forward(x + e)) - colSums(forward(x - e))) / (2 * step)
  }, numeric(length(x)))
  expect_equal(H, (fd + t(fd)) / 2, tolerance = 1e-6)
  # The augmented route adds the same population block to the first state's
  # covariance, under its own parameters: the two maxima are one.
  quiet <- function(x) suppressWarnings(suppressMessages(x))
  fl <- quiet(ctFit(d, m, backend = "julia", intoverpop = "laplace", cores = 1,
    optimcontrol = list(checks = FALSE)))
  fa <- quiet(ctFit(d, m, backend = "julia", intoverpop = "augmented", cores = 1,
    optimcontrol = list(checks = FALSE)))
  expect_equal(fl$estimate$loglik, fa$estimate$loglik, tolerance = 1e-4)
  sds <- function(fit) sqrt(diag(ctSummaryMatrices(fit)$estimate$popcov))
  expect_equal(sds(fl), sds(fa), tolerance = 1e-2)
  # Its predictions from earlier rows, the binary item's a probability.
  k <- quiet(ctKalman(fl, subjects = 1:3))
  p <- k$value[k$Element == "yprior" & k$Row == "B2"]
  expect_true(length(p) > 0 && all(is.finite(p) & p > 0 & p < 1))
})

test_that("a fold's deviations are reported at their modes given the coordinates", {
  skip_without_julia()
  # The fold keeps no posterior of the deviations, so reports find each
  # member's mode by Newton at fixed deviations (`_hybrid_fold_member_modes`):
  # Laplace given the unit's coordinates, where the layer takes the joint
  # mode. Both are modes of nearly the same posterior here.
  d <- .pu_fold_data()
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  hy <- .pu_spec(d, .pu_fold_model())
  options(ctsem.laplace.hybrid = FALSE)
  la <- .pu_spec(d, .pu_fold_model())
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  module <- ctsem:::.ctJuliaModule(hy$project)
  set.seed(43)
  x <- rnorm(length(.pu_names(hy)), 0, 0.2)
  subjects <- function(s) {
    o <- ctsem:::.ctJuliaObjective(handle(s))
    matrix(as.numeric(ctsem:::.ctBackendJuliaValue(module$ctsem_laplace_subject_values(o,
      ctsem:::.ctJuliaNumericVector(x)))), nrow = length(unique(d$id)))
  }
  sh <- subjects(hy)
  sl <- subjects(la)
  expect_true(all(is.finite(sh)))
  t0 <- which(apply(sl, 2, stats::sd) > 1e-8)
  expect_gt(length(t0), 0)
  expect_gt(min(diag(stats::cor(sh[, t0], sl[, t0]))), 0.98)

  # A sampled fit's report starts each draw's solve from the last draw's modes
  # and steps on their curvature (`previous`). It finds the modes and
  # curvature a solve from the origin finds, and a solve started at its own
  # modes forms one curvature: a pass for the score, one a deviation, and at
  # most one step.
  ctsem:::.ctJuliaEval(paste(
    "function __fold_warm(laplace, x)",
    "  CT = ContinuousTimeSEM",
    "  rng = CT.Random.Xoshiro(3)",
    "  x = collect(Float64, x)",
    "  th = CT._laplace_extend(laplace, x)",
    "  th2 = CT._laplace_extend(laplace, x .+ 0.05 .* randn(rng, length(x)))",
    "  aws = CT._laplace_workspace!(laplace, Float64, length(th))",
    "  Ls = CT._laplace_popchols(th, laplace.spec)",
    "  Ls2 = CT._laplace_popchols(th2, laplace.spec)",
    "  dmode = 0.0; dA = 0.0; again = 0.0; n = 0",
    "  for U in eachindex(laplace.units.members)",
    "    u = zeros(length(laplace.modes[U]))",
    "    near = CT._hybrid_member_modes(laplace, U, th2, Ls2, u, aws)",
    "    cold = CT._hybrid_member_modes(laplace, U, th, Ls, u, aws)",
    "    warm = CT._hybrid_member_modes(laplace, U, th, Ls, u, aws; previous=near)",
    "    c0 = CT.ctsem_opcounts().fold_passes",
    "    CT._hybrid_member_modes(laplace, U, th, Ls, u, aws; previous=cold)",
    "    again = max(again, (CT.ctsem_opcounts().fold_passes - c0) /",
    "      length(laplace.units.members[U]))",
    "    for m in eachindex(cold.dhat)",
    "      dmode = max(dmode, maximum(abs, warm.dhat[m] .- cold.dhat[m]))",
    "      dA = max(dA, maximum(abs, warm.A[m] .- cold.A[m]) / maximum(abs, cold.A[m]))",
    "      n += 1",
    "    end",
    "  end",
    "  return (dmode=dmode, dA=dA, again=again, n=n,",
    "    rd=CT._hybrid_items(laplace.objective.params.hybrid))",
    "end", sep = "\n"))
  fw <- ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall("Main.__fold_warm",
    ctsem:::.ctJuliaObjective(handle(hy)), ctsem:::.ctJuliaNumericVector(x)))
  expect_gt(fw$n, 0)
  expect_lt(fw$dmode, 1e-6)
  expect_lt(fw$dA, 1e-3)
  expect_lte(fw$again, fw$rd + 2)
})

test_that("a fold's predictions from earlier rows integrate the starts as its term does", {
  skip_without_julia()
  skip_on_cran()
  # The sequential predictive takes folded starts as the two-step term does:
  # the passes integrate them, and the coordinates' uncertainty comes from the
  # term's own curvature (laplace_sequential.jl). The joint curvature a
  # Gaussian hybrid's rows read is not the sweeps' beside a categorical item,
  # and asked for, it stopped ctKalman on such a fit ("the hand-coded second
  # order does not take integrated deviations beside categorical indicators").
  # The importance-sampled predictive integrates the starts in the filter at
  # each draw of the coordinates: the reference. Every third row leaves the
  # Gaussian item out, so that its binary item is the row's first.
  d <- .pu_fold_data()
  d$Y1[seq(2, nrow(d), by = 3)] <- NA
  old <- options(ctsem.laplace.hybrid = TRUE)
  on.exit(options(old), add = TRUE)
  handle <- function(s) structure(s, class = c("ctJuliaModel", "ctFitModel"))
  value <- ctsem:::.ctBackendJuliaValue
  set.seed(41)
  check <- function(ind, tol_y, tol_p, tol_pm) {
    spec <- .pu_spec(d, .pu_fold_model(ind))
    expect_true(isTRUE(spec$laplace$hybrid$fold))
    module <- ctsem:::.ctJuliaModule(spec$project)
    o <- ctsem:::.ctJuliaObjective(handle(spec))
    x <- rnorm(length(.pu_names(spec)), 0, 0.3)
    xx <- ctsem:::.ctJuliaNumericVector(x)
    s <- value(module$ctsem_laplace_sequential(o, xx, compact = TRUE))
    mx <- value(module$ctsem_laplace_sequential_mixture(o, xx, particles = 4096L,
      compact = TRUE))
    # A subject's rows sum to its term in the objective.
    ut <- ctsem:::.ctBackendUnitTerms(spec, matrix(x, ncol = 1))
    expect_equal(as.numeric(tapply(s$llrow, s$subject, sum)), as.numeric(ut$unit_loglik),
      tolerance = 1e-8)
    expect_true(all(is.finite(s$effect)))
    y <- matrix(s$y1, ncol = 2)
    expect_true(all(y[, 2] > 0 & y[, 2] < 1))
    # The Gaussian item's predicted mean, and the binary item's probability of
    # the answer given: the reference's from its distribution function bounds,
    # on rows where the binary item is the only one answered. Beside a Gaussian
    # item it comes second, and its bounds condition on that item.
    expect_lt(max(abs(y[, 1] - matrix(mx$y1, ncol = 2)[, 1])), tol_y)
    obs <- matrix(t(spec$manifest_data), ncol = 2)
    ob <- which(is.finite(obs[, 2]) & !is.finite(obs[, 1]))
    expect_gt(length(ob), 50)
    pm <- (matrix(mx$pitupper, ncol = 2) - matrix(mx$pitlower, ncol = 2))[ob, 2]
    pl <- ifelse(obs[ob, 2] > 0.5, y[ob, 2], 1 - y[ob, 2])
    expect_lt(max(abs(pl - pm)), tol_p)
    expect_lt(mean(abs(pl - pm)), tol_pm)
  }
  # With no coordinate there is nothing for the delta method to carry: both
  # are one pass of the filter with the starts integrated.
  check(c("t0m1", "t0m2"), 1e-8, 1e-5, 1e-6)
  # The intercepts as coordinates: Laplace and the delta method against the
  # integral. The binary item's probability takes the effects' uncertainty on
  # its linear predictor (laplace_sequential.jl, _laplace_sequential_response!);
  # added after the response map, its probabilities were 0.014 from the
  # integral on average, 0.004 when written.
  check(c("t0m1", "t0m2", "cint1", "cint2"), 0.05, 0.03, 0.008)
  # A variational fit's rows take the starts the same way.
  quiet <- function(x) suppressWarnings(suppressMessages(x))
  vf <- quiet(ctFit(d, .pu_fold_model(), backend = "julia", intoverpop = "variational",
    cores = 1, optimcontrol = list(checks = FALSE)))
  k <- quiet(ctKalman(vf, subjects = 1:3))
  p <- k$value[k$Element == "yprior" & k$Row == "B2"]
  expect_true(length(p) > 0 && all(is.finite(p) & p > 0 & p < 1))
})
