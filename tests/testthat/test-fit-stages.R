# The stages of a julia fit (R/ctFitStages.R): each run of the optimiser starts
# on everything the run before it ended with, and each change of the fit's
# objective carries it. About ten fixes in five months each handed one more item
# to one more call, so these tests hold the structure: one function runs the
# optimiser, one changes the objective, and both are read here item by item.
#
# Every julia fit of the suite is checked as well: helper-julia.R sets
# `options(ctsem.stagedrops = "stop")`, under which a run that opens below where
# the last ended, on the same objective, stops the fit (`.ctFitStageCheck()`).

# Which of ctsem's functions hold `name` in their code, as a symbol or a string.
.stage_users <- function(name) {
  ns <- asNamespace("ctsem")
  functions <- Filter(function(f) is.function(get(f, ns)), ls(ns, all.names = TRUE))
  holds <- function(e) {
    if (is.name(e)) return(identical(as.character(e), name))
    if (is.character(e)) return(name %in% e)
    if (!is.call(e) && !is.pairlist(e) && !is.expression(e)) return(FALSE)
    for (part in as.list(e)) if (!missing(part) && holds(part)) return(TRUE)
    FALSE
  }
  functions[vapply(functions, function(f) holds(body(get(f, ns))), NA)]
}

test_that("one function runs a fit's optimiser, and one changes its objective", {
  # Beside `.ctFitRun()`: a restart from a random start, a profile's point and a
  # cross-validation fold, each a single run that is no stage of a fit. A new
  # stage goes through `.ctFitRun()`, which hands it everything the fit holds.
  expect_setequal(.stage_users(".ctJuliaOptimise"), c(".ctFitRun",
    ".ctBackendRestartOne", ".ctFitProfilePoint", ".ctBackendLOOFold"))
  # And a new change of objective through `.ctFitMove()`. A call of the
  # optimiser moves its own run to an objective with the units' maxima it found.
  moves <- paste0("ContinuousTimeSEM.", c("ctsem_lbfgs_carry!", "ctsem_curvature_move!"))
  expect_setequal(.stage_users(moves[1L]), ".ctFitMove")
  expect_setequal(.stage_users(moves[2L]), c(".ctFitMove", ".ctOptimNewMaxima"))
})

test_that("one function makes an engine run", {
  # So that each has its row in the fit's record, and a setting added for one is
  # not missing from another.
  for (entry in c("ctsem_optimize", "ctsem_laplace_optimize"))
    expect_identical(.stage_users(entry), ".ctOptimRun")
})

# An optimiser call's record of its engine runs (`.ctOptimRecord()`), for a
# result made here.
.run_record <- function(opened, ended, iterations, run = "first", from = 0L,
  change = "", kept = TRUE) data.frame(run = run, from = from, change = change,
  opened = opened, ended = ended, iterations = iterations, gradients = iterations,
  hessians = 0L, seconds = 1, kept = kept)

# A state between two runs, with something in every field a run may hand on.
.stage_state <- function(...) {
  state <- list(spec = list(model = "m", laplace = list(nrandom = 1L)), npar = 2L,
    point = c(1, 2), modes = list(units = 1L, values = matrix(0.5), at = c(1, 2)),
    kept = list(hessian = -diag(2), at = c(1, 2)), inverse = NULL, pairs = TRUE,
    result = list(maximum_loglik = -10), run = 1L,
    spent = ctsem:::.ctJuliaRunCounts(list(iterations = 5)), moved = character(),
    stages = data.frame(stage = "fit", run = "first", from = 0L, change = "",
      opened = -20, ended = -10, iterations = 5L, gradients = 6L, hessians = 0L,
      seconds = 1),
    correction = list(certification = list(certified = TRUE)),
    start = c(0, 0), coldstart = c(0, 0), ownstart = TRUE, control = list(saem = 50,
      tol = 1e-9), gradient = "adjoint", cores = 1L, verbose = 0,
    checkpoint = list(path = "p", hessian_id = "h"))
  utils::modifyList(state, list(...))
}

test_that("a run starts on everything the fit holds, and its end is the fit's", {
  asked <- NULL
  local_mocked_bindings(
    .ctJuliaOptimise = function(model_spec, start, ...) {
      asked <<- c(list(spec = model_spec, start = start), list(...))
      # Two engine runs, the second resumed where a certification found the first
      # short, and not kept.
      list(minimizer = c(3, 4), maximum_loglik = -9, iterations = 7,
        runrecord = .run_record(c(-10, -9), c(-9, -9.5), c(4L, 3L),
          c("first", "resumed"), 0:1, kept = c(TRUE, FALSE)),
        newton_hessians = 1, retry = list(certification = list(certified = FALSE)),
        laplace_known = list(units = 2L, values = matrix(0.1)), end = "modes")
    },
    .ctJuliaResultModes = function(result) result$end,
    .ctJuliaCacheTrim = function(...) NULL)
  state <- .stage_state()
  after <- ctsem:::.ctFitRun(state, "certified", resumed = TRUE, settled = TRUE)
  expect_identical(asked$start, state$point)
  expect_identical(asked$resume, state$modes)
  expect_identical(asked$hessian, state$kept$hessian)
  expect_identical(asked$hessian_at, state$kept$at)
  expect_true(asked$pairs)
  expect_identical(asked$coldstart, state$coldstart)
  expect_identical(asked$checkpoint$hessian_id, "h")
  expect_true(asked$checkpoint$settled)
  # The early phases are the first run's, as is a start of ctsem's own to move.
  expect_false(asked$optimcontrol$saem)
  expect_equal(asked$optimcontrol$tol, 1e-9)
  expect_false(asked$fallback)

  expect_equal(after$point, c(3, 4))
  expect_identical(after$modes, "modes")
  expect_equal(after$spec$laplace$known$units, 2L)
  expect_false(after$correction$certification$certified)
  expect_equal(after$spent[["iterations"]], 12)
  # The Hessian was for that run, and the checkpoint names it no longer.
  expect_null(after$kept)
  expect_null(after$checkpoint$hessian_id)
  expect_null(after$checkpoint$settled)
  # A row for each engine run, and the fit is at the kept one's end.
  expect_equal(after$stages$stage, c("fit", "certified", "certified"))
  expect_equal(after$stages$run, c("first", "first", "resumed"))
  expect_equal(after$stages$from, 0:2)
  expect_equal(after$stages$opened, c(-20, -10, -9))
  expect_equal(after$run, 2L)

  # A run that ends on its walk certifies nothing: the last one's stands.
  walked <- ctsem:::.ctFitRun(state, "smoothing pass", walked = TRUE)
  expect_true(walked$correction$certification$certified)

  # The first run takes the early phases, and the inverse of the fit it starts
  # from, which no later run is given.
  first <- state
  first["result"] <- first["run"] <- list(NULL)
  first$inverse <- diag(2)
  after <- ctsem:::.ctFitRun(first, "fit")
  expect_equal(asked$optimcontrol$saem, 50)
  expect_identical(asked$inverse, diag(2))
  expect_true(asked$fallback)
  expect_null(after$inverse)
})

test_that("a trial that is not kept moves nothing, and its cost is counted", {
  state <- .stage_state()
  trial <- utils::modifyList(state, list(point = c(9, 9), modes = NULL))
  trial$spent[["iterations"]] <- 40
  trial$stages <- rbind(state$stages, state$stages)
  after <- ctsem:::.ctFitCharge(state, trial)
  expect_identical(after$point, state$point)
  expect_identical(after$modes, state$modes)
  expect_identical(after$run, 1L)
  expect_equal(after$spent[["iterations"]], 40)
  expect_equal(nrow(after$stages), 2L)
  # The fit reports its last run, with every run's counts.
  expect_equal(ctsem:::.ctFitResult(after)$iterations, 40)
})

test_that("a restart that wins is the fit's run, and the runs before it are counted", {
  local_mocked_bindings(
    .ctBackendRestartsWanted = function(...) 2L,
    .ctBackendRestarts = function(spec, start, npar, n, ...) list(best = list(
      minimizer = c(5, 6), maximum_loglik = -3, iterations = 20,
      runrecord = .run_record(-50, -3, 20L), retry = list(hessian = -diag(2)))),
    .ctJuliaResultModes = function(result) NULL,
    .ctJuliaCacheTrim = function(...) NULL)
  after <- ctsem:::.ctFitRestarts(.stage_state(joint = NULL, intoverstates = TRUE,
    given = FALSE, seconds = 1))
  expect_equal(after$point, c(5, 6))
  expect_null(after$modes)
  expect_equal(after$correction$hessian, -diag(2))
  # It goes on from no run, so it opens where it likes.
  expect_equal(after$stages$from, c(0L, 0L))
  expect_equal(ctsem:::.ctFitResult(after)$iterations, 25)
})

test_that("a change of objective carries what the fit has learnt, as the change allows", {
  calls <- list()
  local_mocked_bindings(
    .ctFitObjective = function(spec) spec$model,
    .ctJuliaVector = function(x) x,
    .ctJuliaCacheTrim = function(...) NULL,
    .ctLoadingModesTurned = function(objective, turns, modes) {
      if (!is.null(modes)) modes$values <- -modes$values
      modes
    },
    .ctJuliaCall = function(name, ...) {
      calls[[length(calls) + 1L]] <<- c(list(sub("ContinuousTimeSEM.", "", name,
        fixed = TRUE)), list(...))
      NULL
    })
  penalty <- data.frame(lambda = c(2, 3))
  penalty$index <- list(1L, 2:3)
  state <- .stage_state(spec = list(model = "old", penalty = penalty,
    laplace = list(known = list(units = 1L, values = matrix(2)))))
  spec <- state$spec
  spec$model <- "new"

  # The same objective integrated more closely: unchanged.
  after <- ctsem:::.ctFitMove(state, spec, "mesh")
  expect_identical(calls[[1L]], list("ctsem_curvature_move!", "new", "old"))
  expect_identical(after$modes, state$modes)
  expect_identical(after$moved, "mesh")

  # Smoothing parameters: each pair by the change of precision.
  spec$penalty$lambda <- c(5, 3)
  after <- ctsem:::.ctFitMove(state, spec, "smoothing parameters", point = c(7, 7),
    near = FALSE)
  expect_identical(calls[[2L]], list("ctsem_lbfgs_carry!", "new", "old", 1:3,
    c(3, 0, 0), FALSE))
  expect_equal(after$point, c(7, 7))
  expect_identical(after$modes, state$modes)

  # Rewritten loadings are other coordinates: the maxima turn with them, those
  # the last run ended on and the known ones, and no curvature goes.
  spec$penalty$lambda <- state$spec$penalty$lambda
  after <- ctsem:::.ctFitMove(state, spec, "loadings", point = c(8, 8), turns = "t")
  expect_identical(calls[[3L]], list("ctsem_lbfgs_forget!", "new"))
  expect_equal(after$modes$values, matrix(-0.5))
  expect_equal(after$modes$at, c(8, 8))
  expect_equal(after$spec$laplace$known$values, matrix(-2))

  # Another maximum of a unit, found on another mesh, is this objective's too.
  other <- state
  other$spec$laplace$known <- list(units = 1:2, values = matrix(c(2, 4), 1))
  other$point <- c(9, 9)
  after <- ctsem:::.ctFitKnown(state, other)
  expect_equal(after$spec$laplace$known$units, 1:2)
  expect_identical(after$point, state$point)
  expect_identical(calls[[4L]][[1L]], "ctsem_curvature_move!")

  # No change is no move.
  after <- ctsem:::.ctFitMove(state, state$spec, "mesh")
  expect_length(calls, 4L)
  expect_identical(after$moved, character())
})

test_that("a run that opens below where the last ended, on its objective, is named", {
  stages <- data.frame(stage = c("prior warm-up", "fit", "filter mesh", "smoothing pass",
      "certified", "certified"), from = c(0L, 1L, 2L, 2L, 4L, 5L),
    change = c("", "priors", "mesh", "smoothing parameters", "", "loadings"),
    opened = c(-50, -40, -35, -33, -37.8, -28.001), ended = c(-30, -30, -31, -30, -28, -27))
  drops <- ctsem:::.ctFitStageDrops(stages, 0.01)
  # Not a run on a changed objective, whose value there is another's, nor one
  # beside where the last ended.
  expect_equal(drops$stage, "certified")
  expect_equal(drops$opened, -37.8)
  expect_equal(nrow(ctsem:::.ctFitStageDrops(stages[1:4, ], 0.01)), 0L)
  # A run with no record of where it opened says nothing.
  stages$opened <- NA_real_
  expect_equal(nrow(ctsem:::.ctFitStageDrops(stages, 0.01)), 0L)

  state <- .stage_state()
  state$stages <- rbind(state$stages, state$stages)
  state$stages$from <- 0:1
  state$stages$opened[2L] <- -17.8
  withr::with_options(list(ctsem.stagedrops = NULL),
    expect_no_error(ctsem:::.ctFitStageCheck(state)))
  withr::with_options(list(ctsem.stagedrops = "stop"),
    expect_error(ctsem:::.ctFitStageCheck(state), "opened 7.8 below"))
})

# A loading of either sign for each person, so that each has two maxima, and a
# smooth of a covariate, so that the fit is a chain of runs: the warm-up, the
# first stage, the smoothing passes and the certified stage.
test_that("each run of a fit starts from the maxima its last ended on", {
  skip_without_julia()
  set.seed(3)
  n <- 20
  x <- seq(-1, 1, length.out = n)
  lambda <- 1.5 * sample(c(-1, 1), n, TRUE)
  data <- do.call(rbind, lapply(seq_len(n), function(i) {
    e <- numeric(8)
    e[1] <- rnorm(1)
    for (t in 2:8) e[t] <- 0.6 * e[t - 1] + rnorm(1, 0, 0.8)
    data.frame(id = i, time = 0:7, x = x[i],
      Y1 = lambda[i] * (e + sin(3 * x[i])) + rnorm(8, 0, 0.3))
  }))
  model <- suppressWarnings(suppressMessages(ctModel(type = "ct", id = "id",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix("lambda"),
    DRIFT = matrix(-0.5), DIFFUSION = matrix(0.8), MANIFESTVAR = matrix("merr"),
    MANIFESTMEANS = matrix(0), T0MEANS = matrix(0), T0VAR = matrix(1),
    CINT = matrix("cint||||x"), TIpredNames = ~ s(x, k = 5))))
  model$pars$indvarying <- model$pars$param %in% "lambda"
  model$pars$transform[model$pars$param %in% "lambda"] <- "param"
  optimise <- ctsem:::.ctJuliaOptimise
  runs <- list()
  local_mocked_bindings(.ctJuliaOptimise = function(model_spec, start, ...,
    resume = NULL) {
    result <- optimise(model_spec, start, ..., resume = resume)
    runs[[length(runs) + 1L]] <<- list(resume = resume,
      modes = ctsem:::.ctJuliaResultModes(result))
    result
  })
  fit <- withr::with_seed(1, suppressWarnings(suppressMessages(ctFit(data, model,
    backend = "julia", intoverpop = "laplace", cores = 1L,
    optimcontrol = list(checks = FALSE)))))
  stages <- fit$optim$stages
  # Each call of the optimiser starts on its first engine run.
  calls <- which(stages$run == "first")
  expect_length(calls, length(runs))
  expect_true(all(c("prior warm-up", "fit", "smoothing pass", "certified") %in% stages$stage))
  expect_true(all(vapply(runs, function(r) length(r$modes$units) >= n, NA)))
  for (i in which(stages$from[calls] > 0L)) expect_identical(runs[[i]]$resume,
    runs[[findInterval(stages$from[calls[i]], calls)]]$modes)
  # Where nothing has changed between two runs, the second opens where the first
  # ended, which the fit's record shows.
  same <- which(stages$from > 0L & stages$change == "")
  expect_gte(length(same), 1L)
  expect_lt(max(abs(stages$ended[stages$from[same]] - stages$opened[same])), 0.01)
  # Every run of the fit counted, the warm-up's aside.
  fitted <- stages$stage != "prior warm-up"
  expect_equal(fit$optim$iterations, sum(stages$iterations[fitted]))
  expect_equal(fit$optim$g_calls, sum(stages$gradients[fitted]))

  # A fit started from this one, and a fold of its cross-validation, are runs
  # from its estimate too, and take its maxima.
  held <- ctsem:::.ctJuliaFitModes(fit)
  expect_gte(length(held$units), n)
  runs <- list()
  again <- suppressWarnings(suppressMessages(ctFit(data, model, backend = "julia",
    intoverpop = "laplace", cores = 1L, inits = fit,
    optimcontrol = list(checks = FALSE))))
  expect_identical(runs[[1L]]$resume, held)
  # As does a refit of ctModelImprove's, whose start is values, here of a model
  # with the measurement error fixed.
  runs <- list()
  smaller <- model
  error <- smaller$pars$param %in% "merr"
  smaller$pars$param[error] <- NA
  smaller$pars$value[error] <- 0.3
  refit <- suppressWarnings(suppressMessages(ctsem:::.ctImproveRefit(fit, smaller,
    data, 1L)))
  expect_lt(length(refit$estimate$raw), length(fit$estimate$raw))
  expect_identical(runs[[1L]]$resume, held)
  expect_null(attributes(refit$args$input$inits))
  # Not where the units are others.
  spec <- fit$model_spec
  expect_identical(ctsem:::.ctJuliaModesFromFit(fit, spec), held)
  spec$laplace$levels[[1L]]$group <- rev(spec$laplace$levels[[1L]]$group)
  expect_null(ctsem:::.ctJuliaModesFromFit(fit, spec))
  runs <- list()
  set.seed(1)
  suppressWarnings(suppressMessages(ctLOO(fit, folds = 2, cores = 1)))
  expect_length(runs, 2L)
  for (r in runs) expect_identical(r$resume, held)
})
