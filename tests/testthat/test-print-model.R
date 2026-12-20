# Printing a model.
#
# The thing worth testing is not the layout but the claim: a model whose
# `indvarying` defaults leave four parameters varying is a multilevel model
# estimating a 4x4 population covariance, and printing it should say so. That
# was true before and invisible -- present as a logical column in a dumped data
# frame, absent as a fact.

test_that("it states the model's size and what will be estimated", {
  m <- suppressMessages(ctModel(type = "ct", n.latent = 2, n.manifest = 2,
    manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), Tpoints = 5))
  out <- capture.output(print(m))
  text <- paste(out, collapse = "\n")
  expect_match(text, "continuous time")
  expect_match(text, "2 latent \\(eta1, eta2\\)")
  expect_match(text, "free parameters")
  # The implication, not just the flag.
  expect_match(text, "multilevel")
  expect_match(text, "4 x 4 population covariance")
  expect_match(text, "6 correlations")
  # Matrices are named on both axes, so a cell does not have to be located by
  # counting rows.
  expect_match(text, "DRIFT")
  expect_true(any(grepl("^eta1 ", out)))
})

test_that("a model without random effects says so rather than staying silent", {
  m <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    T0MEANS = matrix(0), CINT = matrix(0), MANIFESTMEANS = matrix(0),
    Tpoints = 5))
  text <- paste(capture.output(print(m)), collapse = "\n")
  expect_match(text, "No individually varying parameters")
  expect_false(grepl("multilevel", text))
})

test_that("predictors and non-Gaussian indicators are named", {
  m <- without_tipred_warning(suppressMessages(ctModel(type = "ct",
    n.latent = 1, n.manifest = 2, manifestNames = c("Y1", "Y2"),
    latentNames = "eta1", LAMBDA = matrix(1, 2, 1), n.TIpred = 1,
    TIpredNames = "age", Tpoints = 5)))
  m$manifesttype <- c(1L, 0L)
  text <- paste(capture.output(print(m)), collapse = "\n")
  expect_match(text, "time independent predictor: age")
  # Binary indicators change the measurement model entirely, so a model
  # carrying one should not look like any other model when printed.
  expect_match(text, "binary")
  expect_match(text, "Y1")
})

test_that("printing returns the model invisibly and does not alter it", {
  m <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    Tpoints = 5))
  invisible(capture.output(result <- print(m)))
  expect_identical(result$pars, m$pars)
})

test_that("matrices can be suppressed for a model too large to read", {
  m <- suppressMessages(ctModel(type = "ct", n.latent = 1, n.manifest = 1,
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    Tpoints = 5))
  text <- paste(capture.output(print(m, matrices = FALSE)), collapse = "\n")
  expect_false(grepl("DRIFT", text))
  expect_match(text, "ctModelMatrices")
})

# A fit gained a second class ('ctFit') after 3.11.1, which turned every
# `class(x) %in% ...` condition into a length-two logical and so into an error
# under R >= 4.2. The classes are set explicitly here so the test does not
# depend on how the bundled ctstantestfit was saved. `R CMD check
# --run-donttest` caught it as an error inside plot(fit).
test_that("post-fit functions accept a fit carrying both of its classes", {
  skip_on_cran()
  data("ctstantestfit", package = "ctsem")
  fit <- ctstantestfit
  class(fit) <- c("ctStanFit", "ctFit")
  expect_length(class(fit), 2L)

  # Each of these read the class with a membership test and errored with
  # "the condition has length > 1".
  expect_error(suppressWarnings(suppressMessages(ctPlotPosterior(fit))),
    regexp = NA)
  expect_error(suppressWarnings(suppressMessages(
    ctModelLatex(fit, folder = tempdir(), open = FALSE, compile = FALSE))),
    regexp = NA)

  # And the guard still refuses something that is neither.
  expect_error(ctPlotPosterior(list(a = 1)), regexp = "a fit from ctFit")
})

test_that("a nested model lists what varies at each level", {
  m <- suppressMessages(ctModel(type = "ct", manifestNames = c("Y1", "Y2"),
    latentNames = c("a", "b"), id = c("person", "couple"), LAMBDA = diag(2),
    TIpredNames = "ctx", tipredDefault = FALSE,
    MANIFESTMEANS = c("m1||TRUE", "m2||person"),
    DRIFT = c("d1", "c12||couple||ctx", "c21", "d2")))
  text <- paste(capture.output(print(m, matrices = FALSE)), collapse = "\n")
  expect_match(text, "Varying parameters, by level")
  # The unspecified T0MEANS vary at every level, m2 at the person alone and
  # c12 at the couple alone.
  expect_match(text, "person +T0m_a, T0m_b, m1, m2")
  expect_match(text, "couple +T0m_a, T0m_b, c12, m1")
  # Each level is its own population covariance.
  expect_match(text, "4 standard deviations and 6 correlations \\(person\\)")
  expect_match(text, "4 standard deviations and 6 correlations \\(couple\\)")
  expect_match(text, "Predictor effects: c12 \\(ctx\\)")
})

# The matrices that belong to one kind of indicator are part of the model, and
# what is counted is the parameters: not the cells written as expressions, nor
# the 'stationary' of an initial state.
test_that("printing shows every measurement matrix and counts parameters only", {
  ddm <- paste(capture.output(print(ctModelDDM(name = "rt", drift = ~ hard,
    boundary = ~ speed))), collapse = "\n")
  expect_match(ddm, "\n5 free parameters", fixed = TRUE)
  expect_match(ddm, "WIENER\n +boundary ndt bias ndtrange biasrange\nrt boundary \\* exp")

  m <- suppressMessages(ctModel(type = "ct", latentNames = "eta", silent = TRUE,
    manifestNames = c("y", "b", "o", "x"), manifesttype = c(0, 1, 2, 4),
    ncategories = c(0, 0, 4, 0), censormin = c(NA, NA, NA, 0),
    ASYMPTOTES = c("guess", NA), RESPONSE = c(0.5, "power"),
    LAMBDA = matrix(1, 4, 1), T0MEANS = matrix("stationary"),
    T0VAR = matrix("stationary")))
  text <- paste(capture.output(print(m)), collapse = "\n")
  # drift, diffusion, four means, three error sds, two gaps, guess, power
  labels <- unique(m$pars$param[!is.na(m$pars$param) & !m$pars$param %in% "stationary"])
  expect_match(text, paste0("\n", length(labels), " free parameters"), fixed = TRUE)
  # One row for each indicator the matrix is read for.
  expect_match(text, "THRESHOLDS\n +threshold1 +threshold2 +threshold3\no +0 threshold_o_2")
  expect_match(text, "ASYMPTOTES\n +lower upper\nb guess +1")
  expect_match(text, "RESPONSE\n +halfwidth power\nx +0.5 power")
  expect_no_match(text, "WIENER", fixed = TRUE)
})
