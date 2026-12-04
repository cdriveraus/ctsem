# The symbolic Jacobian ctJacobian() writes for a state-dependent DRIFT cell,
# for each function of the engine's cell vocabulary, against central
# differences of the drift itself. Fit-free. min and max once came out 0 here
# (Deriv read an escaped comma as part of a name), and inv stopped the model.

test_that("each vocabulary function's drift Jacobian matches its differences", {
  cells <- c("-exp(eta2)", "-log(2 + eta2^2)", "-sqrt(1 + eta2^2)", "-abs(eta2)",
    "-log1p_exp(eta2)", "-inv_logit(eta2)", "-tanh(eta2)", "-log1p(eta2^2)",
    "-expm1(eta2)", "-sin(eta2)", "-cos(eta2)", "-inv(2 + eta2^2)",
    "-min(eta2, 1)", "-max(eta2, -1)", "-min(eta2, 0.2, 2*eta2)")
  env <- new.env(parent = asNamespace("ctsem"))
  for (cell in cells) {
    DRIFT <- matrix(c(cell, "0", "0", "-1"), 2, 2, byrow = TRUE)
    m <- suppressMessages(ctModel(type = "ct", LAMBDA = diag(2),
      manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
      DRIFT = DRIFT, silent = TRUE))
    m$pars <- ctsem:::ctModelStatesAndPARS(m$pars, statenames = m$latentNames,
      tdprednames = m$TDpredNames)
    J <- ctsem:::ctJacobian(m, types = "JAx")$JAx
    drift <- gsub("eta2", "state[2]", cell, fixed = TRUE)
    f <- function(s) eval(str2lang(paste0("(", drift, ") * state[1]")),
      list(state = s), env)
    for (s2 in c(-1.7, -0.3, 0.6, 1.4)) {
      s <- c(0.8, s2)
      h <- 1e-6
      numeric <- vapply(1:2, function(j) {
        e <- replace(numeric(2), j, h)
        (f(s + e) - f(s - e)) / (2 * h)
      }, numeric(1))
      written <- vapply(J[1, ], function(x) eval(str2lang(x), list(state = s), env),
        numeric(1))
      expect_equal(unname(written), numeric, tolerance = 1e-6,
        info = paste(cell, "at state", s2))
    }
  }
})

# Cell text reaches the engine as Julia (`.ctJuliaText()`). Deriv writes
# `x - -2.9` and space stripping made it `x--2.9`, which R reads as x + 2.9
# and Julia cannot parse: a smooth of a state written as Gaussian bumps
# stopped its first fit there. Each rewritten text must mean in R what it
# meant before, and text that needs nothing must come back byte for byte,
# since the engine recognises its default transforms by their text.
test_that("cell text is written so that Julia reads what R means", {
  cases <- c("state[1]--2.9", "s1*(exp(-(0.5*((x--2.9)/1.16)^2))--0.17--0.05*x)",
    "--x", "a*--b", "a++b", "x^--1", "2L*x+1L", "log(x,2)", "log(base=10,x=a)",
    "a<b&b<x", "a<b|b<x")
  out <- ctsem:::.ctJuliaText(cases)
  expect_false(any(grepl("--", out, fixed = TRUE) | grepl("++", out, fixed = TRUE) |
    grepl("[0-9]L", out)))
  expect_equal(out[8:11], c("(log(x)/log(2))", "(log(a)/log(10))",
    "(a<b)&(b<x)", "(a<b)|(b<x)"))
  env <- list(state = c(0.7, -0.3), x = 1.7, a = 1.3, b = -0.4, s1 = 0.9)
  for (i in seq_along(cases)) expect_equal(eval(str2lang(out[i]), env),
    eval(str2lang(cases[i]), env), tolerance = 1e-14, info = cases[i])
  untouched <- c("10*log1p_exp(2*param[3])+1e-10", "-log1p_exp(-param[2])",
    "log(state[1])", "x-(-0.12345678901234567)", NA)
  expect_identical(ctsem:::.ctJuliaText(untouched), untouched)
  expect_error(ctsem:::.ctJuliaText("a %% b"), "cannot evaluate %%")
})

test_that("a drift whose Jacobian subtracts a negative constant reaches the engine", {
  skip_without_julia()
  set.seed(4)
  d <- data.frame(id = rep(1:4, each = 6), time = rep(0:5, 4), Y1 = stats::rnorm(24))
  spec <- function(cint) suppressWarnings(suppressMessages(ctFit(d, ctModel(type = "ct",
    manifestNames = "Y1", latentNames = "eta1", LAMBDA = matrix(1),
    CINT = matrix(cint), MANIFESTMEANS = matrix(0), T0MEANS = matrix("t0m||FALSE"),
    silent = TRUE), fit = FALSE)))
  minus <- spec("-0.2 * (eta1 - (-1))^3")
  plus <- spec("-0.2 * (eta1 + 1)^3")
  table <- as.data.frame(minus$parameter_table)
  texts <- unlist(table[c("transform", "predicttransform", "updatetransform", "tdtransform")])
  expect_false(any(grepl("--", texts, fixed = TRUE)))
  raw <- seq(-0.3, 0.3, length.out = ctsem:::.ctBackendNpar(minus))
  a <- ctJuliaEvaluate(ctsem:::.ctBackendAsModel(minus), raw, gradient = TRUE)
  b <- ctJuliaEvaluate(ctsem:::.ctBackendAsModel(plus), raw, gradient = TRUE)
  expect_true(is.finite(a$value))
  expect_equal(a$value, b$value, tolerance = 1e-12)
  expect_equal(unlist(a$gradient), unlist(b$gradient), tolerance = 1e-10)
})
