# Every help page parses to its end.
#
# A single unmatched quote inside \code{} -- `\code{s' cov s}` in ctLOO's
# roxygen -- makes the Rd parser read the rest of the page as one string, so
# its Examples and References vanish from the help, and nothing else that runs
# on a push notices: roxygen writes the page without complaint and the package
# still loads. The parser warns, and that warning is what this turns into a
# failure. Cheap and always runs: it reads the Rd sources, it fits nothing.

test_that("every Rd file in man/ parses without a warning", {
  mandir <- normalizePath(file.path(testthat::test_path(), "..", "..", "man"),
    mustWork = FALSE)
  skip_if(!dir.exists(mandir), "package sources not available")
  files <- list.files(mandir, pattern = "[.]Rd$", full.names = TRUE)
  expect_gt(length(files), 50L)   # found the help pages, not nothing
  problems <- character(0)
  for (f in files) {
    withCallingHandlers(tools::parse_Rd(f), warning = function(w) {
      problems <<- c(problems, paste0(basename(f), ": ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  }
  expect_identical(problems, character(0))
})

# `R CMD check --as-cran` stops at an example that leaves a connection open, and
# a Julia session is one. CRAN's machines have no Julia, so only a check on a
# machine with it shows this.
test_that("an example that uses Julia ends its session", {
  man <- testthat::test_path("..", "..", "man")
  skip_if_not(dir.exists(man), "the source tree's man directory")
  open <- Filter(function(file) {
    text <- readLines(file, encoding = "UTF-8", warn = FALSE)
    text <- text[cumsum(grepl("^\\\\examples\\{", text)) > 0]
    any(grepl("if (isTRUE(ctJuliaStatus()$available))", text, fixed = TRUE)) &&
      !any(grepl("ctJuliaKill(\"session\")", text, fixed = TRUE))
  }, list.files(man, "[.]Rd$", full.names = TRUE))
  expect_identical(basename(as.character(open)), character(0))
})
