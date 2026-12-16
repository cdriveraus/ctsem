# ctFit checks the columns a model names before reading any of them: the
# missing ones are listed together with their roles, and text that does not
# read as a number is refused rather than turned into NA, which dropped those
# observations silently.

# The example data's name before version 4 is a data/ctstantestdat.R that
# reads ctsemtestdat.rda, so scripts written with it still run.
test_that("the example data are there under their old name", {
  expect_identical(ctstantestdat, ctsemtestdat)
  e <- new.env()
  utils::data("ctstantestdat", package = "ctsem", envir = e)
  expect_identical(e$ctstantestdat, ctsemtestdat)
})

.guard_model <- function() {
  without_tipred_warning(suppressMessages(ctModel(type = "ct",
    manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), TIpredNames = "TI1")))
}

test_that("missing columns are listed together, with their roles", {
  dat <- ctsemtestdat[, setdiff(colnames(ctsemtestdat), c("Y2", "TI1"))]
  expect_error(ctFit(dat, .guard_model(), fit = FALSE, backend = 'stan'),
    "Columns not found in the data: Y2 (manifest); TI1 (time independent predictor).", fixed = TRUE)
})

test_that("values that are not numbers are refused, not turned into NA", {
  dat <- as.data.frame(ctsemtestdat)
  dat$Y1 <- as.character(dat$Y1)
  dat$Y1[c(3, 8)] <- c("n/a", "missing")
  expect_error(ctFit(dat, .guard_model(), fit = FALSE, backend = 'stan'),
    "Column Y1 holds values that are not numbers: 'n/a', 'missing'.", fixed = TRUE)

  # Numbers held as text, and logical columns, still read.
  dat <- as.data.frame(ctsemtestdat)
  dat$Y1 <- as.character(dat$Y1)
  dat$TI1 <- dat$TI1 > 0
  expect_no_error(suppressWarnings(suppressMessages(ctFit(dat, .guard_model(), fit = FALSE, backend = 'stan'))))
})

# sameInitialTimes = TRUE adds the rows to the data ctFit() works on, so both
# backends read them. Added to stan's prepared data alone, they stopped every
# julia fit ("Prepared TD predictor rows do not match the fitted data").
test_that("sameInitialTimes adds an empty first row where a subject has none", {
  dat <- as.data.frame(ctsemtestdat)
  dat$TD1[is.na(dat$TD1)] <- 0
  dat <- dat[!(dat$id %in% c(2, 5) & dat$time == 0), ]
  m <- without_tipred_warning(suppressMessages(ctModel(type = "ct",
    manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), TDpredNames = "TD1", TIpredNames = "TI2")))
  added <- ctsem:::.ctSameInitialTimes(dat, m)
  expect_equal(nrow(added), nrow(dat) + 2)
  first <- added[added$id %in% c(2, 5) & added$time == 0, ]
  expect_true(all(is.na(first[, c("Y1", "Y2")])))
  expect_equal(first$TD1, c(0, 0))
  expect_equal(first$TI2, dat$TI2[match(c(2, 5), dat$id)])
  # A replayed fit's data have the rows already.
  expect_identical(ctsem:::.ctSameInitialTimes(added, m), added)
  # No warning of missing TD predictors: the added rows have no input.
  s <- expect_no_warning(suppressMessages(ctFit(dat, m, fit = FALSE,
    backend = 'stan', sameInitialTimes = TRUE)))
  expect_equal(s$standata$ndatapoints, nrow(added))
})

test_that("a julia fit with sameInitialTimes is the fit of the data with the rows added", {
  skip_without_julia()
  dat <- image_data(nsub = 12L, nobs = 6L, seed = 1L)
  dat <- dat[!(dat$id %in% c(3, 4, 9) & dat$time < 2), ]
  byhand <- rbind(dat, data.frame(id = c(3, 4, 9), time = 0, y1 = NA, y2 = NA))
  byhand <- byhand[order(byhand$id, byhand$time), ]
  set.seed(1)
  fa <- suppressMessages(ctFit(dat, image_model(), cores = 1, verbose = 0,
    sameInitialTimes = TRUE))
  set.seed(1)
  fb <- suppressMessages(ctFit(byhand, image_model(), cores = 1, verbose = 0))
  expect_equal(nrow(ctsem:::.ctFitLongData(fa)), nrow(byhand))
  expect_equal(ctsem:::.ctFitOptimisedLoglik(fa), ctsem:::.ctFitOptimisedLoglik(fb),
    tolerance = 1e-8)
  expect_equal(fa$estimate$raw, fb$estimate$raw, tolerance = 1e-6)
})

# ctFit()'s own lines about TI predictors: which of those that act on the model
# are not centred, or that none acts.
test_that("ctFit says which acting TI predictors are uncentred, or that none acts", {
  dat <- as.data.frame(ctsemtestdat)
  dat$TI1 <- dat$TI1 + 5
  dat$TI2 <- dat$TI2 + 5
  said <- function(model, priors = TRUE, backend = "stan") {
    out <- testthat::capture_messages(suppressWarnings(ctFit(dat, model,
      fit = FALSE, backend = backend, priors = priors)))
    grep("not centred|No parameter has an effect", out, value = TRUE)
  }
  model <- function(...) without_tipred_warning(suppressMessages(ctModel(
    type = "ct", manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), ...)))

  none <- model(TIpredNames = c("TI1", "TI2"))
  for (priors in c(TRUE, FALSE)) expect_identical(said(none, priors),
    "No parameter has an effect of the time independent predictors (TI1, TI2).\n")

  one <- model(TIpredNames = c("TI1", "TI2"), CINT = c("cint1||||TI1", "cint2"))
  expect_match(said(one), "^TI predictor TI1 is not centred")
  expect_length(said(one, priors = FALSE), 0L)
  both <- model(TIpredNames = c("TI1", "TI2"),
    CINT = c("cint1||||TI1", "cint2||||TI2"))
  expect_match(said(both), "^TI predictors TI1, TI2 are not centred")
  # A model with one predictor is told too.
  expect_match(said(model(TIpredNames = "TI1", CINT = c("cint1||||TI1", "cint2"))),
    "^TI predictor TI1 is not centred")

  # A cell that reads a predictor is an effect of it.
  reads <- model(TIpredNames = c("TI1", "TI2"), CINT = c("cint1 + TI2", "cint2"),
    PARS = "cint1")
  expect_match(said(reads, backend = "julia"), "^TI predictor TI2 is not centred")

  # A smooth's columns are ctsem's to centre, and are named by the covariate.
  smooth <- model(TIpredNames = ~ s(TI1, k = 4) + TI2,
    CINT = c("cint1||||TI1", "cint2"))
  expect_length(said(smooth, backend = "julia"), 0L)
  smooth <- model(TIpredNames = ~ s(TI1, k = 4) + TI2)
  expect_match(said(smooth, backend = "julia"), "predictors (TI1, TI2)", fixed = TRUE)
})
