# nlcontrol$maxtimestep = 'auto': the julia engine chooses the number of
# prediction substeps per observation interval from how nonlinear each interval
# turns out to be, near the optimum and again at the estimate, at the loosest
# tolerance whose integration error moves the estimates by at most
# `substeptol` standard errors.

skip_without_julia()

.substep_linear_model <- function() {
  suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), DRIFT = matrix("drift", 1, 1),
    DIFFUSION = matrix("diffusion", 1, 1), MANIFESTVAR = matrix(.3, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1), T0MEANS = matrix(2, 1, 1)))
}

# dx = drift (1 + 0.5 x) x dt + diffusion dW: the drift's slope moves with the
# state, so one exponential step per interval is not exact.
.substep_nonlinear_model <- function() {
  suppressWarnings(ctModel(
    type = "ct", LAMBDA = diag(1), PARS = matrix("drift", 1, 1),
    DRIFT = matrix("PARS[1,1] * (1 + 0.5 * eta1)", 1, 1),
    DIFFUSION = matrix("diffusion", 1, 1), MANIFESTVAR = matrix(.3, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1), T0MEANS = matrix(2, 1, 1)))
}

# Simulate the nonlinear process with a fine Euler scheme; observed with noise.
.substep_data <- function(nsub = 30, nrow = 10, dt = 1, nonlinear = TRUE, seed = 3) {
  set.seed(seed)
  rows <- list()
  for (s in seq_len(nsub)) {
    x <- 2 + rnorm(1)
    y <- numeric(nrow)
    for (t in seq_len(nrow)) {
      y[t] <- x + 0.3 * rnorm(1)
      if (t == nrow) break
      for (k in 1:200) {
        slope <- if (nonlinear) -0.6 * (1 + 0.5 * x) else -0.6
        x <- x + slope * x * dt / 200 + 0.5 * sqrt(dt / 200) * rnorm(1)
      }
    }
    rows[[s]] <- data.frame(id = s, time = (seq_len(nrow) - 1) * dt, Y1 = y)
  }
  do.call(rbind, rows)
}

test_that("maxtimestep takes 'auto' on julia or a positive number", {
  dat <- .substep_data(nsub = 2, nrow = 3, nonlinear = FALSE)
  expect_error(ctFit(dat, .substep_linear_model(), backend = "stan",
    nlcontrol = list(maxtimestep = "auto")), "requires backend = 'julia'")
  for (bad in list(0, -1, NA_real_, "many", c(1, 2)))
    expect_error(ctFit(dat, .substep_linear_model(), backend = "julia",
      nlcontrol = list(maxtimestep = bad)), "'auto' or a positive number")
  expect_error(ctFit(dat, .substep_linear_model(), backend = "julia",
    nlcontrol = list(nsubsteps = 1)), "replaced by nlcontrol\\$maxtimestep")
})

# 'auto' is the default and starts the mesh from one step an interval; a
# number is the longest step whatever the dynamics, which turns the mesh off;
# Inf is one step an interval.
test_that("a number is the longest step and Inf one step an interval", {
  dat <- .substep_data(nsub = 4, nrow = 5, nonlinear = TRUE)
  spec <- function(...) suppressMessages(ctFit(dat, .substep_nonlinear_model(),
    backend = "julia", fit = FALSE, nlcontrol = list(...)))
  auto <- spec()
  expect_identical(auto$model$nlcontrol$maxtimestep, "auto")
  expect_equal(auto$max_timestep, Inf)
  expect_equal(auto$substeps$floor, Inf)
  one <- spec(maxtimestep = Inf)
  expect_null(one$substeps)
  quarter <- spec(maxtimestep = 0.25)
  expect_null(quarter$substeps)
  expect_equal(quarter$max_timestep, 0.25)
  value <- function(s) as.numeric(ctFitObjective(ctsem:::.ctBackendAsModel(s),
    c(0.1, -0.2), cores = 1)$value)
  expect_equal(value(auto), value(one), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(value(quarter), value(one), tolerance = 1e-6)))
})

test_that("a linear model keeps one step per interval and the same fit", {
  dat <- .substep_data(nonlinear = FALSE)
  inits <- c(0.1, -0.2)
  plain <- suppressMessages(ctFit(dat, .substep_linear_model(), backend = "julia",
    cores = 1, inits = inits, verbose = 0))
  auto <- suppressMessages(ctFit(dat, .substep_linear_model(), backend = "julia",
    cores = 1, inits = inits, verbose = 0, nlcontrol = list(maxtimestep = "auto")))
  # Dynamics that read no state have no mesh to choose, by default or when
  # asked: one step an interval is exact.
  expect_null(plain$substeps)
  expect_null(auto$substeps)
  expect_null(auto$model_spec$substeps)
  expect_false(is.integer(auto$model_spec$max_timestep))
  expect_equal(auto$estimate$loglik, plain$estimate$loglik, tolerance = 1e-6)
})

# Under intoverpop = 'laplace' a subject is filtered at the population vector
# shifted by its random effects, so the path a mesh is measured along depends
# on them. The engine had no method for a Laplace objective, and every such fit
# failed at its start -- including the default route of any model with a
# random effect above the subject, where intoverpop = 'auto' is 'laplace'.
#
# The data: the nonlinear process observed around a mean that varies between
# subjects. The means are spread evenly rather than drawn, so the offsets that
# separate a path at the modes from one at zero effects are there whatever the
# seed.
.substep_laplace_data <- function(nsub = 12, nrow = 8, dt = 1, seed = 3) {
  set.seed(seed)
  means <- seq(-1.5, 1.5, length.out = nsub)
  rows <- list()
  for (s in seq_len(nsub)) {
    x <- 2 + rnorm(1)
    y <- numeric(nrow)
    for (t in seq_len(nrow)) {
      y[t] <- x + means[s] + 0.3 * rnorm(1)
      if (t == nrow) break
      for (k in 1:200) {
        x <- x - 0.6 * (1 + 0.5 * x) * x * dt / 200 + 0.5 * sqrt(dt / 200) * rnorm(1)
      }
    }
    rows[[s]] <- data.frame(id = s, time = (seq_len(nrow) - 1) * dt, Y1 = y)
  }
  do.call(rbind, rows)
}

.substep_laplace_model <- function(id = "id") {
  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = diag(1),
    PARS = matrix("drift", 1, 1), DRIFT = matrix("PARS[1,1] * (1 + 0.5 * eta1)", 1, 1),
    DIFFUSION = matrix("diffusion", 1, 1), MANIFESTVAR = matrix(.3, 1, 1),
    MANIFESTMEANS = matrix("mm", 1, 1), T0VAR = matrix(1, 1, 1),
    T0MEANS = matrix(2, 1, 1), id = id))
  model$pars$indvarying <- model$pars$param %in% "mm"
  model
}

# `estonly`: nothing here reads a standard error, and the Laplace Hessian is
# most of what a fit this size costs.
.substep_laplace_fit <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) cached <<- withr::with_seed(1, suppressWarnings(
      suppressMessages(ctFit(.substep_laplace_data(), .substep_laplace_model(),
        backend = "julia", intoverpop = "laplace", cores = 1, verbose = 0,
        optimcontrol = list(estonly = TRUE),
        nlcontrol = list(maxtimestep = "auto", substeptol = 0.02)))))
    cached
  }
})

test_that("intoverpop = 'laplace' chooses a mesh and fits with it", {
  fit <- .substep_laplace_fit()
  expect_false(is.null(fit$model_spec$laplace))
  s <- fit$substeps
  expect_true(s$finite)
  expect_gt(s$refined, 0L)
  expect_equal(s$intervals, 12L * 7L)
  expect_true(is.integer(fit$model_spec$max_timestep))
  expect_length(fit$model_spec$max_timestep, 12L * 8L)
  expect_true(is.finite(fit$estimate$loglik))
})

# A level's stage is a new run on a new objective, and a run's opening search
# starts each unit's Newton from the origin. On a choice and response time
# model with contaminant trials that search put one or two of 20 persons on a
# maximum hundreds of log likelihood below the one the stage before had held,
# and the stage was optimised around it. Each stage's search therefore also
# starts from the modes the stage it follows ended with.
test_that("a level's stage is handed the modes of the stage it starts from", {
  optimise <- ctsem:::.ctJuliaOptimise
  stages <- list()
  local_mocked_bindings(.ctJuliaOptimise = function(model_spec, start, ..., resume = NULL) {
    result <- optimise(model_spec, start, ..., resume = resume)
    stages[[length(stages) + 1L]] <<- list(start = as.numeric(start), resume = resume,
      rough = identical(list(...)$progress_label, "choosing substeps"),
      end = as.numeric(result$minimizer)[seq_along(start)],
      modes = ctsem:::.ctJuliaResultModes(result))
    result
  })
  fit <- withr::with_seed(1, suppressWarnings(suppressMessages(ctFit(
    .substep_laplace_data(), .substep_laplace_model(), backend = "julia",
    intoverpop = "laplace", cores = 1, verbose = 0, optimcontrol = list(estonly = TRUE),
    nlcontrol = list(maxtimestep = "auto", substeptol = 0.02)))))
  rough <- which(vapply(stages, function(s) s$rough, logical(1)))
  expect_gte(length(rough), 2L)
  expect_false(is.null(stages[[rough[1]]]$modes))
  # Every stage after the first, and the stage that finishes on the level
  # kept: the modes of the earlier stage that ended where it starts.
  for (i in c(rough[-1], max(rough) + 1L)) {
    before <- Filter(function(s) isTRUE(all.equal(s$end, stages[[i]]$start)),
      rev(stages[rough[rough < i]]))
    expect_gte(length(before), 1L)
    expect_identical(stages[[i]]$resume, before[[1]]$modes)
  }
})

# A model with both meshes: a cubic drift, which the time mesh's substeps
# integrate, and a measurement variance that reads a second state, which the
# node mesh's nodes integrate. Each mesh is raised only on its own error: the
# move each comparison reads is replaced here, by which mesh it compares.
.substep_two_mesh_model <- function() {
  m <- suppressWarnings(suppressMessages(ctModel(type = "ct", manifestNames = "y",
    latentNames = c("x", "v"), LAMBDA = matrix(c(1, 0), 1),
    DRIFT = matrix(c("xdrift", 0, 0, "vdrift"), 2, byrow = TRUE),
    CINT = matrix(c("-0.3 * x^3", 0), 2),
    DIFFUSION = matrix(c("xdiff", 0, 0, 0.5), 2, byrow = TRUE),
    T0MEANS = matrix(0, 2), T0VAR = matrix(c(1, 0, 0, 0.6), 2),
    MANIFESTMEANS = matrix("mm"), MANIFESTVAR = matrix("exp(v)"))))
  m$pars$transform[m$pars$param %in% c("xdrift", "vdrift", "xdiff", "mm")] <- "param"
  m$pars$indvarying <- FALSE
  m
}
.substep_two_mesh_data <- function(nsub = 8, nobs = 15, seed = 4) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(nsub), function(i) {
    x <- stats::rnorm(1)
    y <- numeric(nobs)
    times <- cumsum(c(0, stats::rexp(nobs - 1) + 0.2))
    for (t in seq_len(nobs)) {
      if (t > 1) for (k in 1:100) {
        h <- (times[t] - times[t - 1]) / 100
        x <- x + (-0.5 * x - 0.3 * x^3) * h + sqrt(h) * stats::rnorm(1)
      }
      y[t] <- x + stats::rnorm(1, 0, exp(stats::rnorm(1, -1, 0.4) / 2))
    }
    data.frame(id = i, time = times, y = y)
  }))
}
.substep_two_mesh_fit <- function(moves) {
  calls <- list()
  testthat::local_mocked_bindings(.ctJuliaSubstepMove = function(coarse, fine, ...) {
    mesh <- c(time = !identical(fine$substeps$uniform, coarse$substeps$uniform),
      nodes = !identical(fine$measurement$nodes, coarse$measurement$nodes))
    calls[[length(calls) + 1L]] <<- mesh
    which <- names(mesh)[mesh]
    if (length(which) != 1L) return(NA_real_)
    seen <- sum(vapply(calls, function(m) m[[which]], logical(1)))
    moves[[which]][min(seen, length(moves[[which]]))]
  }, .env = parent.frame())
  fit <- withr::with_seed(1, suppressWarnings(suppressMessages(ctFit(
    .substep_two_mesh_data(), .substep_two_mesh_model(), backend = "julia",
    cores = 1, verbose = 0, optimcontrol = list(estonly = TRUE)))))
  list(fit = fit, calls = calls)
}

test_that("the time mesh and the node mesh are each raised only on their own error", {
  # Each read compares one mesh, never both.
  timeup <- .substep_two_mesh_fit(list(time = c(1, 0), nodes = 0))
  expect_true(all(vapply(timeup$calls, function(m) sum(m) == 1L, logical(1))))
  s <- timeup$fit$substeps
  expect_equal(s$level, 1L)
  expect_equal(s$uniform, 2L)
  expect_equal(s$nodelevel, 0L)
  expect_equal(s$nodes, 3L)
  expect_equal(s$shift, 0)
  expect_equal(s$nodeshift, 0)
  expect_identical(timeup$fit$model_spec$measurement$nodes, 3L)
  nodesup <- .substep_two_mesh_fit(list(time = 0, nodes = c(1, 1, 0)))
  s <- nodesup$fit$substeps
  expect_equal(s$level, 0L)
  expect_equal(s$uniform, 1L)
  expect_equal(s$nodelevel, 2L)
  expect_equal(s$nodes, 7L)
  expect_identical(nodesup$fit$model_spec$measurement$nodes, 7L)
  # The message reports each mesh apart.
  expect_match(ctsem:::.ctJuliaSubstepMessage(s), "^Substeps: .*[.] Measurement integrated at 7 nodes")
})

test_that("each mesh's tolerance is its own setting", {
  expect_error(ctsem:::.ctNlcontrolDefaults(list(nodetol = -1), "julia"),
    "nodetol must be a positive number")
  expect_error(ctsem:::.ctNlcontrolDefaults(list(substeptol = "a"), "julia"),
    "substeptol must be a positive number")
  set <- ctsem:::.ctNlcontrolDefaults(list(substeptol = 0.2), "julia")
  expect_equal(c(set$substeptol, set$nodetol), c(0.2, 0.5))
  # The node tolerance alone leaves the nodes at their default.
  expect_identical(ctsem:::.ctNlcontrolDefaults(list(nodetol = 0.3), "julia")$measurementnodes,
    "auto")
  spec <- suppressWarnings(suppressMessages(ctFit(.substep_two_mesh_data(nsub = 2, nobs = 4),
    .substep_two_mesh_model(), backend = "julia", fit = FALSE,
    nlcontrol = list(substeptol = 0.2, nodetol = 0.3))))
  expect_equal(c(spec$substeps$target, spec$measurement$target), c(0.2, 0.3))
})

test_that("the Laplace mesh is measured with each subject at its random-effect modes", {
  fit <- .substep_laplace_fit()
  spec <- fit$model_spec
  est <- fit$estimate$raw[seq_len(ctsem:::.ctBackendNpar(spec))]
  # Each subject's raw vector at its modes: the population vector shifted by
  # its effects, as the Laplace term filters it -- before TI-predictor effects,
  # which the plain filter below adds itself.
  module <- ctsem:::.ctJuliaModule(spec$project)
  persubject <- as.matrix(ctsem:::.ctBackendJuliaValue(
    module$ctsem_laplace_subject_values(ctsem:::.ctJuliaObjective(fit),
      ctsem:::.ctJuliaNumericVector(est), ti_effects = FALSE)))
  # Without its Laplace layer the specification is the plain filter, which
  # takes one vector for every subject: measure each subject at its own.
  plain <- spec
  plain$laplace <- NULL
  ids <- unique(spec$data$id)
  expect_equal(nrow(persubject), length(ids))
  atmodes <- integer(length(spec$max_timestep))
  for (s in seq_along(ids)) {
    rows <- spec$data$id == ids[s]
    atmodes[rows] <- ctsem:::.ctJuliaAutoSubsteps(plain,
      persubject[s, ])$spec$max_timestep[rows]
  }
  chosen <- ctsem:::.ctJuliaAutoSubsteps(spec, est)$spec$max_timestep
  expect_identical(chosen, atmodes)
  # And the modes decided it. At zero effects the filter moves each latent
  # state to absorb its subject's offset, and measures that path instead.
  expect_false(identical(chosen,
    ctsem:::.ctJuliaAutoSubsteps(plain, est)$spec$max_timestep))
})

test_that("a study-level effect takes the Laplace route by default, and meshes", {
  # intoverpop = 'auto' is 'laplace' whenever a parameter varies above the
  # subject, which is how the failure was reached without asking for it. Units
  # of three subjects each, where the fit above has units of one.
  dat <- .substep_laplace_data()
  dat$study <- (dat$id - 1) %/% 3 + 1
  # mm's indvarying is TRUE, which with a study level is both levels.
  model <- .substep_laplace_model(id = c("id", "study"))
  fit <- withr::with_seed(1, suppressWarnings(suppressMessages(ctFit(dat, model,
    backend = "julia", cores = 1, verbose = 0, optimcontrol = list(estonly = TRUE),
    nlcontrol = list(maxtimestep = "auto", substeptol = 0.02)))))
  expect_equal(ctsem:::.ctBackendIntOverPop(fit$model_spec), "laplace")
  s <- fit$substeps
  expect_true(s$finite)
  expect_gt(s$refined, 0L)
  expect_length(fit$model_spec$max_timestep, nrow(dat))
  expect_true(is.finite(fit$estimate$loglik))
})

# dx = drift x dt + log1p_exp(sa + ka x) dW: linear dynamics whose noise moves
# with the state, so the noise taken where a step starts is not the noise
# along it.
.substep_noise_model <- function(type = "ct") {
  m <- suppressWarnings(ctModel(
    type = type, LAMBDA = diag(1), DRIFT = matrix("drift", 1, 1),
    PARS = matrix(c("sa", "ka"), ncol = 1),
    DIFFUSION = matrix("log1p_exp(sa + ka * eta1)", 1, 1), MANIFESTVAR = matrix(.3, 1, 1),
    MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1), T0MEANS = matrix(2, 1, 1)))
  m$pars$indvarying <- FALSE
  m
}

.substep_noise_data <- function(nsub = 40, nrow = 10, dt = 3, seed = 4) {
  set.seed(seed)
  rows <- list()
  for (s in seq_len(nsub)) {
    x <- 2 + rnorm(1)
    y <- numeric(nrow)
    for (t in seq_len(nrow)) {
      y[t] <- x + sqrt(0.3) * rnorm(1)
      if (t == nrow) break
      for (k in 1:300) {
        x <- x - 0.3 * x * dt / 300 + log1p(exp(-0.5 + 0.6 * x)) * sqrt(dt / 300) * rnorm(1)
      }
    }
    rows[[s]] <- data.frame(id = s, time = (seq_len(nrow) - 1) * dt, Y1 = y)
  }
  do.call(rbind, rows)
}

# Noise reading a latent process is meshed in continuous time. Noise reading a
# random effect the augmented route carries as a state reads a mean that does
# not move between observations, and a discrete time model has no steps
# within an interval: one step each.
test_that("noise that reads a moving state is meshed, and only that noise", {
  dat <- .substep_noise_data(nsub = 4, nrow = 5)
  spec <- function(model, ...) suppressMessages(ctFit(dat, model, backend = "julia",
    fit = FALSE, ...))
  expect_false(is.null(spec(.substep_noise_model())$substeps))
  expect_null(spec(.substep_noise_model(type = "dt"))$substeps)
  expect_null(spec(.substep_linear_model())$substeps)
  carried <- .substep_linear_model()
  carried$pars$indvarying[carried$pars$matrix %in% "DIFFUSION"] <- TRUE
  # Warns that augmented variation in the noise is only partly identified.
  augmented <- suppressWarnings(spec(carried, intoverpop = "augmented"))
  noise <- augmented$parameter_table$matrix %in% "DIFFUSION"
  expect_true(any(grepl("state[", augmented$parameter_table$predicttransform[noise],
    fixed = TRUE)))
  expect_null(augmented$substeps)
})

test_that("a model whose noise reads the state meets the mesh's target", {
  dat <- .substep_noise_data()
  auto <- suppressMessages(ctFit(dat, .substep_noise_model(), backend = "julia",
    cores = 1, verbose = 0))
  s <- auto$substeps
  expect_true(s$finite)
  expect_gt(s$total, s$intervals)
  expect_true(is.finite(s$shift))
  expect_lte(s$shift, s$target)
  # Against a fixed step of 0.05 (60 an interval), the gradient at the
  # estimate through the fit's covariance.
  raw <- auto$estimate$raw
  fine <- suppressMessages(ctFit(dat, .substep_noise_model(), backend = "julia",
    fit = FALSE, nlcontrol = list(maxtimestep = 0.05)))
  gradient <- function(spec) unlist(ctFitObjective(ctsem:::.ctBackendAsModel(spec),
    raw, gradient = TRUE, cores = 1)$gradient)
  V <- auto$estimate$cov
  move <- as.numeric(V %*% (gradient(fine) - gradient(auto$model_spec)))
  expect_lte(max(abs(move) / sqrt(diag(V))), s$target)
})

test_that("a level's move is read from the two levels' gradients, or from the stages' ends where one fails", {
  hessian <- -diag(c(4, 1))
  from <- c(0, 0)
  at <- c(0.3, -0.2)
  gradients <- list(coarse = c(1, 0.5), fine = c(0, 0))
  local_mocked_bindings(.ctJuliaEvaluate = function(object, pars, ...)
    list(value = 0, gradient = gradients[[object$level]]))
  coarse <- list(level = "coarse")
  fine <- list(level = "fine")
  # The Newton step on the difference, (0.25, 0.5), over the standard errors
  # (0.5, 1).
  expect_equal(.ctJuliaSubstepMove(coarse, fine, from, at, hessian), 0.5)
  # (0.3, 0.2) over (0.5, 1).
  gradients$fine <- c(NaN, 0)
  expect_equal(.ctJuliaSubstepMove(coarse, fine, from, at, hessian), 0.6)
})

test_that("a nonlinear model gets refined intervals and a fit that runs", {
  dat <- .substep_data(nonlinear = TRUE)
  auto <- suppressMessages(ctFit(dat, .substep_nonlinear_model(), backend = "julia",
    cores = 1, inits = c(0.1, -0.2), verbose = 0,
    nlcontrol = list(maxtimestep = "auto")))
  s <- auto$substeps
  expect_true(s$finite)
  expect_gt(s$refined, 0L)
  expect_lte(s$max_substeps, 64L)
  expect_gt(s$total, s$intervals)
  expect_true(is.logical(s$refit))
  expect_equal(length(auto$model_spec$max_timestep), nrow(dat))
  expect_true(is.finite(auto$estimate$loglik))
  # A fit with the mesh already chosen reproduces itself: the mesh is data on
  # the spec, so refitting from the stored spec integrates the same way.
  expect_true(any(auto$model_spec$max_timestep > 1L))
  # The mesh meets its target by its own measure, and by one it does not use:
  # the gradient at the estimate against a fixed step of 0.01 (100 an
  # interval), through the fit's covariance.
  expect_true(is.finite(s$shift))
  expect_lte(s$shift, s$target)
  raw <- auto$estimate$raw
  fine <- suppressMessages(ctFit(dat, .substep_nonlinear_model(), backend = "julia",
    fit = FALSE, nlcontrol = list(maxtimestep = 0.01)))
  gradient <- function(spec) unlist(ctFitObjective(ctsem:::.ctBackendAsModel(spec),
    raw, gradient = TRUE, cores = 1)$gradient)
  V <- auto$estimate$cov
  move <- as.numeric(V %*% (gradient(fine) - gradient(auto$model_spec)))
  expect_lte(max(abs(move) / sqrt(diag(V))), s$target)
})

# optimize = FALSE places the sampler through the optimising pipeline, and the
# chains sample the model the placement meshed. The placement was once a bare
# optimisation that never meshed: the option was accepted and a nonlinear
# model sampled at one step per interval. The sampled fit is a copy of the
# placement, so its spec says nothing about the chains; the objective the
# sampler is handed does. Worker processes are warmed before any mesh exists
# and must compile the type the chains will use. No pool is returned, so the
# chains run in this session, where the sampler can be watched.
test_that("sampling uses the fitted mesh, on both targets and from ctFitUncertainty", {
  skip_if_not_installed("future")
  dat <- .substep_data(nsub = 12, nrow = 8)
  # Every fit here under priors = TRUE, so that the optimised fit and the
  # placement of each sampled one share one objective and so one mesh.
  run <- function(..., cores = 1) suppressWarnings(suppressMessages(ctFit(dat,
    .substep_nonlinear_model(), backend = "julia", cores = cores, verbose = 0,
    priors = TRUE, inits = c(0.1, -0.2),
    nlcontrol = list(maxtimestep = "auto", substeptol = 0.02), ...)))
  optimised <- run()
  mesh <- optimised$model_spec$max_timestep
  expect_true(is.integer(mesh))
  expect_true(any(mesh > 1L))

  # The state-explicit chain is stopped where the sampler is handed its
  # objective. Running it compiles the state-explicit engine for this shape,
  # most of two minutes, and test_substep_mesh.jl covers that engine on a mesh.
  warmed <- list()
  sampled <- list()
  sampleobjective <- ctsem:::.ctBackendSampleObjective
  local_mocked_bindings(
    .ctBackendWarmWorkers = function(object, ...) {
      warmed[[length(warmed) + 1L]] <<- object
      NULL
    },
    .ctBackendSampleObjective = function(fit, target, ...) {
      sampled[[length(sampled) + 1L]] <<- list(fit = fit, target = target)
      if (isTRUE(target$state_explicit)) stop("handed to the sampler")
      sampleobjective(fit, target, ...)
    }, .package = "ctsem")

  # Worker processes, so that the mesh they are handed is checked: chains run
  # in the session unless `processes = TRUE`, and get processes only when
  # there are cores for more than one; NUTS by name, whose chains get them
  # (tempered SMC, the default where the check names a direction, runs in the
  # session).
  marginal <- run(optimize = FALSE, cores = 2,
    sampleControl = list(sampler = "nuts", chains = 2, warmup = 10, draws = 10,
      processes = TRUE))
  expect_equal(marginal$substeps, optimised$substeps)
  expect_gt(length(sampled), 0L)
  for (s in sampled) expect_identical(s$fit$model_spec$max_timestep, mesh)
  rule <- function(object) if (inherits(object, "ctJuliaFit"))
    object$model_spec$max_timestep else object$max_timestep
  expect_gt(length(warmed), 0L)
  for (object in warmed) {
    expect_type(rule(object), typeof(mesh))
    expect_length(rule(object), length(mesh))
  }

  # Sampling a fit already made samples its own mesh.
  sampled <- list()
  suppressWarnings(suppressMessages(ctFitUncertainty(optimised, method = "sample",
    control = list(sampler = "nuts", chains = 1, warmup = 10, draws = 10))))
  expect_gt(length(sampled), 0L)
  for (s in sampled) expect_identical(s$fit$model_spec$max_timestep, mesh)

  # One innovation per substep, so the state-explicit target is longer on the
  # mesh than on the maxtimestep rule.
  sampled <- list()
  expect_error(run(optimize = FALSE, intoverstates = FALSE,
    sampleControl = list(chains = 1, warmup = 10, draws = 10)),
    "handed to the sampler")
  expect_length(sampled, 1L)
  s <- sampled[[1]]
  expect_true(s$target$state_explicit)
  expect_equal(s$fit$substeps, optimised$substeps)
  spec <- s$fit$model_spec
  expect_identical(spec$max_timestep, mesh)
  atrule <- spec
  atrule$max_timestep <- spec$substeps$floor
  expect_length(s$target$estimate,
    ctsem:::.ctBackendNpar(spec) + ctsem:::.ctJuliaStateDimension(spec))
  expect_gt(ctsem:::.ctJuliaStateDimension(spec),
    ctsem:::.ctJuliaStateDimension(atrule))
})

# A fitted mesh goes with the rows it was chosen for --------------------------
#
# The mesh is one count per row of the fitted data. Prediction and
# cross-validation re-prepare the fit over other rows -- ctPredictTIP()'s
# pseudo-subjects, a subset of subjects, a time grid, withheld observations.
# Copying the whole mesh there failed in the engine, or handed one subject's
# counts to another; dropping it filtered at the maxtimestep rule. The
# references below are not the code under test: the fit's own mesh and filter
# where the rows are the fit's, and otherwise the engine's choice over the
# fitted rows at the estimate. It chooses one subject at a time, so a subject's
# counts there are what any rows holding that subject's data should get.

# `TI1` is for ctPredictTIP(); the simulated process ignores it.
.substep_tip_fit <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    dat <- .substep_data(nsub = 12, nrow = 8)
    dat$TI1 <- rep(seq(-1, 1, length.out = 12), each = 8)
    model <- suppressWarnings(suppressMessages(ctModel(
      type = "ct", LAMBDA = diag(1), PARS = matrix("drift", 1, 1),
      DRIFT = matrix("PARS[1,1] * (1 + 0.5 * eta1)", 1, 1),
      DIFFUSION = matrix("diffusion", 1, 1), MANIFESTVAR = matrix(.3, 1, 1),
      MANIFESTMEANS = matrix(0, 1, 1), T0VAR = matrix(1, 1, 1),
      T0MEANS = matrix(2, 1, 1), TIpredNames = "TI1")))
    cached <<- withr::with_seed(1, suppressWarnings(suppressMessages(ctFit(dat,
      model, backend = "julia", cores = 1, verbose = 0,
      nlcontrol = list(maxtimestep = "auto", substeptol = 0.02)))))
    cached
  }
})

.substep_estimate <- function(fit) {
  fit$estimate$raw[seq_len(ctsem:::.ctBackendNpar(fit$model_spec))]
}

.substep_llrow <- function(spec, est) {
  as.numeric(ctsem:::.ctBackendKalmanRaw(ctsem:::.ctBackendAsModel(spec), est,
    subjectmatrices = FALSE, fields = "llrow")$llrow)
}

test_that("replaced data on the fitted rows keeps the fitted mesh", {
  fit <- .substep_tip_fit()
  spec <- fit$model_spec
  expect_true(is.integer(spec$max_timestep))
  # Observations withheld, as a cross-validation fold builds its training
  # data: the rows are the fit's, so the mesh is too.
  fold <- spec$data
  fold$Y1[c(3, 20, 41)] <- NA
  expect_identical(ctsem:::.ctFitReplaceData(fit, fold)$model_spec$max_timestep,
    spec$max_timestep)
})

test_that("replaced data on fewer subjects keeps their counts and their filter", {
  fit <- .substep_tip_fit()
  spec <- fit$model_spec
  est <- .substep_estimate(fit)
  # The whole mesh was copied, one count for every fitted row, and the engine
  # refused it.
  kept <- spec$data$id %in% c(2, 5, 9)
  fewer <- ctsem:::.ctFitReplaceData(fit, spec$data[kept, ])$model_spec
  expect_identical(fewer$max_timestep, spec$max_timestep[kept])
  expect_equal(.substep_llrow(fewer, est), .substep_llrow(spec, est)[kept],
    tolerance = 1e-10)
})

test_that("replaced data on new subjects gets the mesh chosen for their rows", {
  fit <- .substep_tip_fit()
  spec <- fit$model_spec
  est <- .substep_estimate(fit)
  # As many rows as the fit had, which is the case that did not fail: each new
  # subject was given the counts of the fitted subject in its position.
  # Relabelled in reverse, subject 113 - s holds subject s's data, so it needs
  # subject s's mesh at the estimate.
  relabelled <- spec$data
  relabelled$id <- 113 - relabelled$id
  moved <- ctsem:::.ctFitReplaceData(fit, relabelled)$model_spec
  # Chosen from the maxtimestep rule, as the relabelled rows are; the fitted
  # mesh would be the engine's fallback here and not theirs.
  rule <- spec
  rule$max_timestep <- spec$substeps$floor
  chosen <- ctsem:::.ctJuliaAutoSubsteps(rule, est)$spec$max_timestep
  expect_identical(moved$max_timestep,
    unlist(lapply(12:1, function(s) chosen[spec$data$id == s])))
})

test_that("prediction filters with the fit's mesh, or one chosen for its rows", {
  fit <- .substep_tip_fit()
  spec <- fit$model_spec
  est <- .substep_estimate(fit)
  five <- spec$data$id == 5

  # One subject at its observed times: the fit's rows, and so the fit's
  # filter. Re-preparing put the mesh back to the maxtimestep rule.
  one <- ctsem:::.ctBackendKalmanSpec(fit, subjects = 5, timestep = "asdata")
  expect_identical(one$max_timestep, spec$max_timestep[five])
  expect_equal(.substep_llrow(one, est), .substep_llrow(spec, est)[five],
    tolerance = 1e-10)

  # Withholding observations keeps every row.
  withheld <- ctsem:::.ctBackendKalmanSpec(fit, removeObs = TRUE)
  expect_identical(withheld$max_timestep, spec$max_timestep)

  # An interpolation grid is rows the fit never had, and gets a mesh of its
  # own: ctPredict()'s default.
  grid <- ctsem:::.ctBackendKalmanSpec(fit, subjects = 5, timestep = "auto")
  expect_gt(length(grid$times), sum(five))
  expect_true(is.integer(grid$max_timestep))
  expect_length(grid$max_timestep, length(grid$times))
})

test_that("ctPredictTIP filters its pseudo-subjects with a mesh chosen for them", {
  fit <- .substep_tip_fit()
  # What reaches the filter. Its pseudo-subjects are rows the fit never had,
  # and they were filtered at the maxtimestep rule.
  filtered <- list()
  original <- ctsem:::.ctBackendKalmanRaw
  testthat::local_mocked_bindings(.ctBackendKalmanRaw = function(fit, raw, ...) {
    filtered[[length(filtered) + 1L]] <<- ctsem:::.ctBackendSpec(fit)
    original(fit, raw, ...)
  }, .package = "ctsem")
  for (timestep in c("asdata", "auto")) {
    filtered <- list()
    predicted <- suppressWarnings(suppressMessages(ctPredictTIP(fit,
      plot = FALSE, doDynamics = FALSE, timestep = timestep)))
    expect_gt(nrow(predicted), 0L)
    expect_true(all(is.finite(predicted$value)))
    expect_gt(length(filtered), 0L)
    for (s in filtered) {
      expect_true(is.integer(s$max_timestep))
      expect_length(s$max_timestep, length(s$times))
    }
  }
})
