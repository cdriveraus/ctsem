# User side generation: which route `ctGenerate()` takes, and what it returns.
#
# Distinct from test-backend-generate.R, which is the posterior predictive from
# a *fit* and has to match that fit's own conventions. This file is the
# specification-to-data direction, where the conventions are `ctGenerate`'s own.

.route_model <- function(...) {
  suppressMessages(suppressWarnings(ctModel(type = "ct", Tpoints = 5,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(0), CINT = matrix(0), DRIFT = matrix(-0.5),
    DIFFUSION = matrix(1), MANIFESTVAR = matrix(0.1), T0VAR = matrix(0.5),
    MANIFESTMEANS = matrix(0), ...)))
}

# The id and time columns are named as the model names them.
#
# Both generators hardcoded 'id' and 'time'. On the julia route that made every
# model with a custom name ungeneratable rather than merely oddly named: the
# skeleton's columns are looked up by `model$subjectIDname` and
# `model$timeName`, neither was found, and preparation died inside `order()`
# with "argument 1 is not a vector". On the R route the data came back with
# columns the model could not be fitted to without renaming them first.
test_that("a fit's prepared model is refused by name, with where the given one is", {
  # A fit's model has random effects added as states; the R generator's
  # matrices did not conform to it, and it failed "non-conformable arguments".
  expect_error(ctGenerate(ctstantestfit$ctstanmodel, n = 2, Tpoints = 3),
    "prepared for fitting")
  expect_s3_class(ctstantestfit$ctstanmodelbase, "ctStanModel")
})

# 'auto' is the julia generator, which draws from the model ctFit() reads. The
# matrix-list form has nothing for the engine to read and stays on R, and so
# does any model the R generator can take where Julia is not set up.
test_that("auto is the julia generator, and the R one with a warning without Julia", {
  reached <- function(...) stop("reached the julia generator")
  m <- .route_model()
  listed <- suppressMessages(ctModel(type = "omx", Tpoints = 4, LAMBDA = matrix(1),
    DRIFT = matrix(-0.5), DIFFUSION = matrix(1), CINT = matrix(0),
    T0MEANS = matrix(0), T0VAR = matrix(1), MANIFESTVAR = matrix(0),
    MANIFESTMEANS = matrix(0)))
  testthat::local_mocked_bindings(.ctJuliaFitReady = function() TRUE,
    .ctGenerateJulia = reached, .package = "ctsem")
  expect_error(ctGenerate(m, n = 2), "reached the julia generator")
  expect_no_warning(expect_equal(nrow(ctGenerate(listed, n = 2)), 8L))

  testthat::local_mocked_bindings(.ctJuliaFitReady = function() FALSE,
    .package = "ctsem")
  set.seed(1)
  expect_warning(d <- ctGenerate(m, n = 2), "Julia is not available")
  set.seed(1)
  expect_no_warning(expect_identical(ctGenerate(m, n = 2, backend = "r"), d))
  expect_no_warning(ctGenerate(listed, n = 2))
  # What only julia can do still goes there, to say what is missing.
  expect_error(ctGenerate(m, datastruct = data.frame(id = 1, time = 0:2)),
    "reached the julia generator")
})

test_that("the R generator says how its data differ from the model ctFit() reads", {
  two <- function(...) suppressMessages(suppressWarnings(ctModel(type = "ct",
    Tpoints = 4, LAMBDA = diag(2), DRIFT = diag(-1, 2), CINT = matrix(0, 2, 1),
    T0MEANS = matrix(0, 2, 1), T0VAR = diag(1, 2), MANIFESTVAR = diag(0, 2), ...)))
  zero <- matrix(0, 2, 1)
  cells <- matrix(c(1, 0.5, 0, 1), 2, 2)
  differs <- function(...) ctsem:::.ctGenerateRDiffers(two(...))
  expect_identical(differs(MANIFESTMEANS = zero, DIFFUSION = diag(2)), "")
  expect_match(differs(MANIFESTMEANS = zero, DIFFUSION = cells),
    "^reads DIFFUSION as a Cholesky factor")
  # A covariance given as one is the same covariance on both generators.
  expect_identical(differs(MANIFESTMEANS = zero,
    DIFFUSION = ctCov(matrix(c(1, 0.5, 0.5, 1), 2, 2))), "")
  expect_match(differs(MANIFESTMEANS = matrix(c("mm", 0)), DIFFUSION = diag(2)),
    "random effects on mm; sets free parameters to fixed defaults")
})

# The R generator integrated a type = 'dt' model's DRIFT as a continuous time
# one, so an auto effect of 0.5 grew by exp(0.5) at every step.
test_that("a discrete time model takes one step a row, whatever the interval", {
  m <- suppressMessages(suppressWarnings(ctModel(type = "dt", Tpoints = 6,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(4), CINT = matrix(1), DRIFT = matrix(0.5),
    DIFFUSION = matrix(0), MANIFESTVAR = matrix(0), T0VAR = matrix(0),
    MANIFESTMEANS = matrix(0))))
  path <- Reduce(function(x, i) 0.5 * x + 1, 1:5, 4, accumulate = TRUE)
  d <- ctGenerate(m, n = 2, dtmean = 0.4, logdtsd = 0.3, backend = "r")
  expect_equal(unname(d[, "Y1"]), rep(path, 2), tolerance = 1e-12)
  skip_without_julia()
  dj <- suppressMessages(ctGenerate(m, n = 2, dtmean = 0.4, logdtsd = 0.3,
    backend = "julia"))
  expect_equal(unname(dj[, "Y1"]), rep(path, 2), tolerance = 1e-10)
})

# Both generators give a model's predictors the same columns, and the same
# wide format. The R one stopped on any ctModel(type = 'ct') model with them.
test_that("predictors and the wide format are the same from both generators", {
  m <- .route_model(n.TIpred = 1, TIpredNames = "TI1", n.TDpred = 1,
    TDpredNames = "TD1", TDPREDEFFECT = matrix(1))
  long <- ctGenerate(m, n = 3, Tpoints = 4, backend = "r")
  wide <- suppressMessages(ctGenerate(m, n = 3, Tpoints = 4, wide = TRUE,
    backend = "r"))
  expect_true(all(long[, "TD1"] == 0))
  expect_true(all(tapply(long[, "TI1"], long[, "id"], stats::var) == 0))
  expect_gt(stats::var(long[, "TI1"]), 0)
  expect_true(all(c("Y1_T3", "dT3", "TI1") %in% colnames(wide)))
  skip_without_julia()
  expect_identical(colnames(suppressMessages(ctGenerate(m, n = 3, Tpoints = 4,
    backend = "julia"))), colnames(long))
  expect_identical(colnames(suppressMessages(ctGenerate(m, n = 3, Tpoints = 4,
    wide = TRUE, backend = "julia"))), colnames(wide))
})

test_that("generated column names follow the model, backend r", {
  d <- ctGenerate(.route_model(id = "subject", time = "age"), n = 3,
    Tpoints = 4, backend = "r")
  expect_true(all(c("subject", "age") %in% colnames(d)))
  expect_false(any(c("id", "time") %in% colnames(d)))
})

test_that("generated column names follow the model, backend julia", {
  skip_without_julia()
  d <- suppressMessages(ctGenerate(.route_model(id = "subject", time = "age"),
    n = 3, Tpoints = 4, backend = "julia"))
  expect_true(all(c("subject", "age") %in% colnames(d)))
  expect_false(any(c("id", "time") %in% colnames(d)))
  expect_equal(nrow(d), 12L)
  expect_true(all(is.finite(d[, "Y1"])))
})

test_that("generating leaves no objective in the session", {
  # A script that generates a subject or a data set at a time, with other
  # values each time, kept one more for every call.
  skip_without_julia()
  before <- .ctJuliaCacheKeys()
  suppressMessages(ctGenerate(.route_model(), n = 2, backend = "julia"))
  expect_identical(.ctJuliaCacheKeys(), before)
})

# A default-named model is the case every existing caller has, and it keeps the
# names it always had -- the point of the fix is the lookup, not a rename.
test_that("default names are unchanged on both routes", {
  d <- ctGenerate(.route_model(), n = 3, Tpoints = 4, backend = "r")
  expect_true(all(c("id", "time") %in% colnames(d)))
  skip_without_julia()
  dj <- suppressMessages(ctGenerate(.route_model(), n = 3,
    Tpoints = 4, backend = "julia"))
  expect_true(all(c("id", "time") %in% colnames(dj)))
})

# Burnin trimming and the wide conversion both indexed the time column by name,
# so they are the two places a custom name would have failed after the skeleton
# was fixed.
test_that("burnin and wide output honour a custom time name", {
  skip_without_julia()
  m <- .route_model(id = "subject", time = "age")
  d <- suppressMessages(ctGenerate(m, n = 2, Tpoints = 4,
    burnin = 3, backend = "julia"))
  expect_equal(nrow(d), 8L)
  # Time restarts at zero for each subject once the burnin is dropped.
  expect_equal(unname(d[1, "age"]), 0)
  expect_equal(unname(d[5, "age"]), 0)
  w <- suppressMessages(ctGenerate(m, n = 2, Tpoints = 4,
    wide = TRUE, backend = "julia"))
  expect_equal(nrow(w), 2L)
})

# Random effects are drawn from the population the model states: a
# RAWPOPVAR number is the raw-scale sd, exactly as a fit reports it.
.route_varying <- function(sd = NA) {
  m <- suppressMessages(suppressWarnings(ctModel(type = "ct", Tpoints = 8,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(0), CINT = matrix(0), DRIFT = matrix(-0.4),
    DIFFUSION = matrix(0.2), MANIFESTVAR = matrix(0.05), T0VAR = matrix(0.2),
    MANIFESTMEANS = matrix("mm"))))
  m$pars$indvarying <- m$pars$param %in% "mm"
  m <- ctsem:::.ctModelRawPopVarSync(m)
  if (!is.na(sd)) {
    mats <- m$matrices
    mats$RAWPOPVAR["mm", "mm"] <- sd
    m$matrices <- mats
  }
  m
}

test_that("a stated population sd reaches the data, and is named", {
  skip_without_julia()
  expect_message(ctGenerate(.route_varying(sd = 2), n = 3,
    Tpoints = 5, backend = "julia"), "random effect sds: mm = 20")
  spread <- function(sd) {
    set.seed(9)
    d <- suppressMessages(ctGenerate(.route_varying(sd = sd), n = 40,
      Tpoints = 8, backend = "julia"))
    stats::sd(tapply(d[, "Y1"], d[, "id"], mean))
  }
  # One seed gives the same standard normals, so the subject means scale with
  # the stated sd; the within-subject noise is small beside either.
  expect_equal(spread(4) / spread(0.5), 8, tolerance = 0.05)
})

test_that("the message prints the values used, as the argument that sets them", {
  skip_without_julia()
  # Two random effects, and all sds and correlations left to their defaults.
  m <- suppressMessages(ctModel(type = "ct", LAMBDA = matrix(1), Tpoints = 4,
    DRIFT = matrix(-1), DIFFUSION = matrix(1), MANIFESTVAR = matrix(.1),
    silent = TRUE))
  generate <- function(...) {
    said <- character()
    set.seed(5)
    data <- withCallingHandlers(ctGenerate(m, n = 6, ...), message = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleMessage")
    })
    line <- grep("^  values = ", unlist(strsplit(said, "\n")), value = TRUE)
    list(data = data, values = if (length(line)) eval(parse(text = line)))
  }
  first <- generate()
  expect_named(first$values, c("popmeans", "popsd", "rawpopcorr"))
  expect_equal(first$values$popsd, c(T0m_eta1 = 10, mm_Y1 = 10))
  expect_equal(first$values$rawpopcorr, c(mm_Y1__T0m_eta1 = 0))
  again <- generate(values = first$values)
  expect_equal(again$data, first$data, tolerance = 1e-6)
  # Nothing is left to a default, so there is nothing more to suggest.
  expect_null(again$values)
  # The names that would have been right.
  expect_error(generate(values = list(popsd = c(mm = 1))),
    "Varying there: T0m_eta1, mm_Y1")
  expect_error(generate(values = c(popsd_mm_Y1 = 1)), "popsd = c(", fixed = TRUE)
})

test_that("a grouping level draws its own effects", {
  skip_without_julia()
  m <- suppressMessages(suppressWarnings(ctModel(type = "ct", Tpoints = 5,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(0), CINT = matrix(0), DRIFT = matrix(-0.5),
    DIFFUSION = matrix(1), MANIFESTVAR = matrix(0.1), T0VAR = matrix(0.5),
    MANIFESTMEANS = matrix("mm"), id = c("subject", "study"))))
  m$pars$indvarying <- ifelse(m$pars$param %in% "mm", "study", FALSE)
  set.seed(1)
  expect_message(d <- ctGenerate(m, n = c(40, 4), Tpoints = 5,
    backend = "julia"), "random effect sds: mm = 10 \\[study\\]")
  expect_true(all(c("subject", "study", "Y1") %in% colnames(d)))
  # Subjects within a study share its effect: the study means spread far more
  # than the subjects within one.
  means <- tapply(d[, "Y1"], d[, "subject"], mean)
  study <- tapply(d[, "study"], d[, "subject"], `[`, 1)
  expect_gt(stats::sd(tapply(means, study, mean)),
    3 * mean(tapply(means, study, stats::sd)))
})

# A TI predictor effect fixed in the model is applied as a fit applies it: a
# shift of the raw parameter per unit of the predictor.
test_that("a fixed TI predictor effect reaches the data", {
  skip_without_julia()
  m <- suppressMessages(suppressWarnings(ctModel(type = "ct", Tpoints = 6,
    manifestNames = "Y1", latentNames = "eta1", n.TIpred = 1,
    TIpredNames = "TI1", LAMBDA = matrix(1), T0MEANS = matrix(0),
    CINT = matrix(0), DRIFT = matrix(-0.4), DIFFUSION = matrix(0.2),
    MANIFESTVAR = matrix(0.05), T0VAR = matrix(0.2),
    MANIFESTMEANS = matrix("mm||TRUE|1|TI1=0.3"))))
  m$RAWPOPVAR["mm", "mm"] <- 0.01
  set.seed(2)
  d <- suppressMessages(ctGenerate(m, n = 60, Tpoints = 6,
    backend = "julia"))
  ti <- tapply(d[, "TI1"], d[, "id"], mean)
  expect_gt(stats::sd(ti), 0.5)
  # mm = 10 * param: 0.3 raw is a slope of 3.
  expect_equal(unname(stats::coef(stats::lm(tapply(d[, "Y1"], d[, "id"], mean) ~
    ti))[2]), 3, tolerance = 0.1)
})

# What generated the data comes back with it: each subject's parameters, and
# the latent states. Exactly what generated it -- the data minus the state and
# the subject's own mean leave only measurement noise -- through burnin.
test_that("the subject parameters and states that generated the data are returned", {
  skip_without_julia()
  m <- suppressMessages(suppressWarnings(ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta1", n.TIpred = 1,
    TIpredNames = "TI1", LAMBDA = matrix(1), T0MEANS = matrix(0),
    CINT = matrix(0), DRIFT = matrix(-0.4), DIFFUSION = matrix(0.5),
    MANIFESTVAR = matrix(0.01), T0VAR = matrix(1),
    MANIFESTMEANS = matrix("mm||TRUE|1|TI1=0.2"))))
  set.seed(4)
  d <- suppressMessages(ctGenerate(m, n = 30, Tpoints = 5, burnin = 2,
    backend = "julia"))
  pars <- attr(d, "subjectpars")
  states <- attr(d, "states")
  expect_equal(nrow(pars), 30L)
  expect_equal(states[, "time"], d[, "time"])
  noise <- d[, "Y1"] - states[, "eta1"] - pars$mm[match(d[, "id"], pars$id)]
  expect_lt(abs(stats::sd(noise) - 0.01), 0.003)
  expect_null(attr(suppressMessages(ctGenerate(m, n = 3, Tpoints = 3,
    backend = "julia", intoverstates = TRUE)), "states"))
})

# A fixed auto effect of 0 is a trend: no equilibrium, and no inverse. The R
# generator integrated each interval through the asymptotic covariance and
# the drift's inverse, and stopped with a singular system; the julia setup
# moved the 0 to -1e-6, which is stan's need, not julia's. Noise-free, both
# generators must draw the line exactly.
.trend_model <- function() {
  suppressMessages(suppressWarnings(ctModel(type = "ct", Tpoints = 5,
    manifestNames = "Y1", latentNames = "trend", LAMBDA = matrix(1),
    T0MEANS = matrix(1), CINT = matrix(0.3), DRIFT = matrix(0),
    DIFFUSION = matrix(0), MANIFESTVAR = matrix(0), T0VAR = matrix(0),
    MANIFESTMEANS = matrix(0))))
}

test_that("a fixed auto effect of 0 stays 0 for julia and is moved off it for stan", {
  m <- .trend_model()
  drift <- function(ctm) ctm$pars$value[ctm$pars$matrix %in% "DRIFT"]
  expect_identical(drift(ctsem:::.ctFitModelSetup(m, backend = "julia",
    checks = FALSE)$ctm), 0)
  expect_message(stan <- ctsem:::.ctFitModelSetup(m, backend = "stan",
    checks = FALSE), "Setting DRIFT diagonals")
  expect_identical(drift(stan$ctm), -1e-6)
})

test_that("a trend with an auto effect of 0 generates its line", {
  m <- .trend_model()
  d <- ctGenerate(m, n = 2, Tpoints = 5, dtmean = 0.7, logdtsd = 0.4, backend = "r")
  expect_equal(unname(d[, "Y1"]), 1 + 0.3 * unname(d[, "time"]), tolerance = 1e-12)
  skip_without_julia()
  dj <- suppressMessages(ctGenerate(m, n = 2, Tpoints = 5, dtmean = 0.7,
    logdtsd = 0.4, backend = "julia"))
  expect_equal(unname(dj[, "Y1"]), 1 + 0.3 * unname(dj[, "time"]), tolerance = 1e-10)
})
