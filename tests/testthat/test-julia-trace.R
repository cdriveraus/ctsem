# The optimisation trace and the live callback.
#
# Two consumers of the same information with different costs: the trace records
# every iteration in Julia and crosses the bridge once, the callback crosses it
# while the fit runs and so is rate-limited. The tests that matter are that the
# trace is always there, that the callback is not tied to `verbose`, and that a
# callback which fails cannot take the fit with it.

.trace_data <- function(nsubjects = 60, nobs = 8) {
  set.seed(5)
  gen <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    DRIFT = matrix(-0.4), DIFFUSION = matrix(0.6), MANIFESTVAR = matrix(0.3),
    T0VAR = matrix(1), T0MEANS = matrix(0), CINT = matrix(0),
    MANIFESTMEANS = matrix(0), Tpoints = nobs))
  ctGenerate(gen, n = nsubjects, Tpoints = nobs, backend = "r")
}

.trace_model <- function() {
  suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(0), CINT = matrix(0), MANIFESTMEANS = matrix(0)))
}

.trace_fit <- function(...) {
  suppressWarnings(suppressMessages(ctFit(.trace_data(), .trace_model(),
    backend = "julia", cores = 2, verbose = 0,
    optimcontrol = c(list(estonly = TRUE), list(...)))))
}

test_that("the trace is recorded even with reporting off", {
  skip_without_julia()
  fit <- .trace_fit()
  trace <- fit$optim$trace
  expect_s3_class(trace, "data.frame")
  expect_gt(nrow(trace), 1L)
  expect_named(trace, c("iteration", "objective", "gradient_norm",
    "predicted_gain", "discrepancy"))
  # `predicted_gain` is `1/2 g'Bg` off the line search, per iteration. It is
  # here because a fit that has stopped converging says so in this column long
  # before it says so anywhere else -- and because reading it afterwards is the
  # only way to tell a run that was closing on its tolerance from one that was
  # oscillating just above it. `Inf` until a line search has run.
  expect_true(all(trace$predicted_gain >= 0))
  expect_true(any(is.finite(trace$predicted_gain)))
  # `discrepancy`, what each L-BFGS step's value change missed the trapezoid
  # of its end gradients by: what the gap rule's tolerance rises to where the
  # objective resolves less than it asks. NaN on the finish's steps.
  d <- trace$discrepancy[is.finite(trace$discrepancy)]
  expect_gt(length(d), 0L)
  expect_true(all(d >= 0))
  # `verbose = 0` above: the fit whose trace turns out to be worth reading is
  # the one nobody thought to turn reporting on for.
  expect_true(all(diff(trace$iteration) > 0))
  # Ascent, and ending where the fit says it ended.
  expect_true(all(diff(trace$objective) >= -1e-8))
  expect_equal(trace$objective[nrow(trace)], fit$estimate$logposterior,
    tolerance = 1e-6)
  expect_lt(trace$gradient_norm[nrow(trace)], trace$gradient_norm[1])
})

test_that("the callback fires while the fit runs, rate limited, without verbose", {
  skip_without_julia()
  seen <- new.env()
  seen$iterations <- integer()
  registry <- get("pkgLocal", asNamespace("JuliaConnectoR"))$callbacks
  before <- ls(registry, all.names = TRUE)
  fit <- .trace_fit(callback = function(iteration, total, objective, gradnorm) {
    seen$iterations <- c(seen$iterations, as.integer(iteration))
    NULL
  })
  # JuliaConnectoR keeps every R function handed to Julia until Julia reports
  # it finalised, which it never does; the bridge drops each when its call
  # returns. The optimiser's callback keeps the frame that holds the objective,
  # so one left registered keeps the objective's workspaces for the session.
  expect_identical(setdiff(ls(registry, all.names = TRUE), before), character())
  # Not tied to `verbose`: a front end that draws rather than prints passes a
  # callback and leaves verbose at zero, which reported nothing at all when the
  # callback shared the printed line's enable flag.
  expect_gt(length(seen$iterations), 0L)
  # Rate limited on time, so fewer calls than iterations on any fit that is not
  # pathologically slow.
  expect_lte(length(seen$iterations), nrow(fit$optim$trace))
  # The last iteration is always reported, forced past the cadence, because a
  # fit finishing inside one interval would otherwise report nothing.
  expect_equal(max(seen$iterations), fit$optim$iterations)
})

test_that("a callback that errors is disabled and the fit survives", {
  skip_without_julia()
  # An error thrown out of an R callback never reaches the engine: it aborts
  # before a reply is sent and leaves the JuliaConnectoR bridge desynchronised,
  # so the fit is lost to a fault in a reporting function. It has to be caught
  # on the R side.
  reference <- .trace_fit()
  warned <- NULL
  fit <- withCallingHandlers(
    suppressMessages(ctFit(.trace_data(), .trace_model(), backend = "julia",
      cores = 2, verbose = 0, optimcontrol = list(estonly = TRUE,
        callback = function(...) stop("deliberate")))),
    warning = function(w) {
      if (grepl("progress callback failed", conditionMessage(w))) {
        warned <<- conditionMessage(w)
      }
      invokeRestart("muffleWarning")
    })
  expect_true(isTRUE(fit$optim$converged))
  expect_equal(fit$estimate$loglik, reference$estimate$loglik, tolerance = 1e-6)
  expect_false(is.null(warned))
  expect_match(warned, "deliberate")
})

test_that("a callback does not change the answer", {
  skip_without_julia()
  plain <- .trace_fit()
  watched <- .trace_fit(callback = function(...) NULL)
  expect_equal(watched$estimate$raw, plain$estimate$raw, tolerance = 1e-6)
})

test_that("the laplace route traces the inner solve as well", {
  skip_without_julia()
  model <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(0), CINT = matrix(0), MANIFESTMEANS = matrix("mm")))
  model$pars$indvarying <- FALSE
  model$pars$indvarying[model$pars$param %in% "mm"] <- TRUE
  fit <- suppressWarnings(suppressMessages(ctFit(.trace_data(), model,
    backend = "julia", cores = 2, intoverpop = "laplace", verbose = 0,
    optimcontrol = list(estonly = TRUE))))
  # A Laplace fit that stalls usually stalls in the inner solve, which the
  # outer objective alone does not show.
  expect_true("inner_converged" %in% names(fit$optim$trace))
  expect_gt(nrow(fit$optim$trace), 1L)
})

test_that("plot(fit, types = 'trace') draws, and refuses a fit with no trace", {
  skip_without_julia()
  fit <- .trace_fit()
  file <- file.path(tempdir(), "ctsem-trace-test.png")
  on.exit(unlink(file), add = TRUE)
  result <- suppressMessages(plot(fit, types = "trace"))
  expect_s3_class(result, "ggplot")
  grDevices::png(file, width = 600, height = 500)
  print(result)
  grDevices::dev.off()
  expect_true(file.exists(file))
  expect_gt(file.info(file)$size, 0)
  trace <- ctsem:::.ctTracePlot(fit, plot = FALSE)
  expect_s3_class(trace, "data.frame")
  expect_equal(nrow(trace), nrow(fit$optim$trace))

  bare <- fit
  bare$optim$trace <- NULL
  expect_error(suppressMessages(plot(bare, types = "trace")), "no optimisation trace")
  expect_error(ctsem:::.ctTracePlot(ctstantestfit), "types = 'trace'")
})

test_that("a sampled fit's trace is each chain's draws, and plot() offers it", {
  skip_without_julia()
  # NUTS by name: `chains` chooses no sampler, and this model's default, SMC,
  # runs chains of its own.
  model <- suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta1", LAMBDA = matrix(1)))
  model$pars$indvarying <- FALSE
  fit <- suppressMessages(ctFit(ctsemtestdat, model, backend = "julia",
    cores = 1, priors = TRUE))
  sampled <- suppressWarnings(suppressMessages(ctFitUncertainty(fit, "sample",
    cores = 1, control = list(sampler = "nuts", chains = 2, minESS = 50,
      rhatTarget = 1.1, processes = FALSE))))
  draws <- ctsem:::.ctTracePlot(sampled, plot = FALSE)
  expect_equal(levels(draws$chain), c("1", "2"))
  expect_equal(nrow(draws),
    nrow(sampled$estimate$rawposterior) * nlevels(draws$parameter))
  # The draws summary() reports, on its scale.
  expect_equal(mean(draws$value[draws$parameter == "drift_eta1"]),
    summary(sampled)$popmeans["drift_eta1", "mean"], tolerance = 1e-3)
  grDevices::pdf(NULL)
  expect_s3_class(suppressMessages(plot(sampled, types = "trace",
    which = "drift_eta1")), "ggplot")
  grDevices::dev.off()
  expect_error(suppressMessages(plot(sampled, types = "trace", which = "nope")),
    "Not a population parameter")

  file <- file.path(tempdir(), "ctsem-plot-julia-test.pdf")
  on.exit(unlink(file), add = TRUE)
  grDevices::pdf(file)
  expect_no_error(suppressMessages(plot(sampled, types = c("priorcheck", "trace"),
    wait = FALSE)))
  grDevices::dev.off()
  expect_error(plot(sampled, types = "density"), "'priorcheck' shows")
})

test_that("a callback that is not a function is refused before fitting", {
  skip_without_julia()
  expect_error(
    suppressMessages(ctFit(.trace_data(), .trace_model(), backend = "julia",
      cores = 1, optimcontrol = list(estonly = TRUE, callback = "nope"))),
    "must be a function")
})

test_that("the callback carries the point its numbers describe", {
  skip_without_julia()
  seen <- list()
  fit <- .trace_fit(callback = function(iteration, total, objective,
      gradnorm, parameters) {
    seen[[length(seen) + 1L]] <<- parameters
  })
  npar <- length(fit$estimate$raw)
  expect_gt(length(seen), 0L)
  expect_true(all(vapply(seen, is.numeric, logical(1))))
  expect_equal(unique(vapply(seen, length, integer(1))), npar)
  # The forced call at the end reports the minimizer, so the last point the
  # callback saw is the fit's answer. That equality is what makes the callback
  # usable as a checkpoint: nothing is written until `ctFit` returns, so an
  # interrupted fit has only what the callback kept.
  expect_equal(seen[[length(seen)]], as.numeric(fit$estimate$raw))
})

test_that("the callback's point moves with every iteration of a batch stage", {
  skip_without_julia()
  # The point was once read off the trials, and a batch stage's gradients do
  # not pass through them: on a 300-subject Laplace fit iterations 5-13 all
  # reported iteration 4's point while the objective moved, and a checkpoint
  # written then held the older point. With 200 subjects the run starts on a
  # batch of 20 and grows it. The engine's own callback, heard at every
  # iteration (R's is rate limited).
  spec <- suppressMessages(ctFit(.trace_data(nsubjects = 200, nobs = 6),
    .trace_model(), backend = "julia", cores = 2, fit = FALSE))
  ctsem:::.ctJuliaEval('
    function _ctsem_test_callback_points(o, start, sgd)
      M = ContinuousTimeSEM
      its = Int[]; vals = Float64[]; pts = Vector{Float64}[]
      cb = (it, total, value, gnorm, x, rest...) ->
        (push!(its, Int(it)); push!(vals, Float64(value)); push!(pts, copy(x)); nothing)
      r = M.ctsem_optimize(o, collect(Float64, start); maxiter=60,
        batch=!sgd, sgd=sgd, progress=false, overshoot_probe=:off,
        progress_callback=cb, callback_every=0.0)
      return (iterations=its, values=vals, points=reduce(hcat, pts),
        evaluated=[M.ctsem_evaluate(o, p; gradient=false).value for p in pts],
        minimizer=collect(Float64, r.minimizer),
        batch_sizes=collect(Int, r.batch_sizes),
        batch_iterations=collect(Int, r.batch_iterations))
    end')
  npar <- ctsem:::.ctBackendNpar(spec)
  run <- function(sgd) ctsem:::.ctJuliaGet(ctsem:::.ctJuliaCall(
    "_ctsem_test_callback_points", ctsem:::.ctJuliaObjective(spec),
    ctsem:::.ctJuliaNumericVector(rep(0, npar)), sgd))
  # Whether each iteration's point differs from the one before it. An
  # accepted step always moves the point; the closing call repeats the last
  # iteration's number and is left out.
  moved <- function(r) {
    at <- which(diff(r$iterations) > 0L) + 1L
    vapply(at, function(i) any(r$points[, i] != r$points[, i - 1L]), logical(1))
  }
  batched <- run(FALSE)
  expect_equal(nrow(batched$points), npar)
  sizes <- batched$batch_sizes
  expect_gt(length(sizes), 1L)
  expect_equal(sizes[length(sizes)], 200L)
  full <- batched$batch_iterations[length(sizes)]
  expect_gte(sum(batched$iterations > 0L & batched$iterations <= full), 3L)
  expect_true(all(moved(batched)))
  # Once the batch is the whole data the value is the objective's at the
  # point reported with it.
  after <- batched$iterations > full
  expect_gt(sum(after), 0L)
  expect_equal(batched$values[after], batched$evaluated[after], tolerance = 1e-8)
  expect_equal(batched$points[, ncol(batched$points)], batched$minimizer)
  # The sgd phase on the whole data, and L-BFGS after it.
  sgd <- run(TRUE)
  expect_true(all(moved(sgd)))
  expect_equal(sgd$values, sgd$evaluated, tolerance = 1e-8)
})

test_that("a checkpointed point restarts the fit where it stopped", {
  skip_without_julia()
  last <- NULL
  stopped <- suppressWarnings(suppressMessages(ctFit(.trace_data(),
    .trace_model(), backend = "julia", cores = 2, verbose = 0,
    optimcontrol = list(estonly = TRUE, maxiter = 3,
      callback = function(iteration, total, objective, gradnorm, parameters) {
        last <<- parameters
      }))))
  expect_false(is.null(last))
  resumed <- suppressWarnings(suppressMessages(ctFit(.trace_data(),
    .trace_model(), backend = "julia", cores = 2, verbose = 0, inits = last,
    optimcontrol = list(estonly = TRUE, maxiter = 3))))
  # Resuming from the recorded point starts at the objective the interrupted
  # fit reached, rather than back at the beginning.
  expect_gte(resumed$optim$trace$objective[1L],
    stopped$optim$trace$objective[nrow(stopped$optim$trace)] - 1e-6)
  expect_gte(resumed$estimate$logposterior, stopped$estimate$logposterior - 1e-6)
})
