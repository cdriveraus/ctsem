# What the cran branch leaves out of the CRAN release, and a check that it
# still does.
#
#   Rscript dev/cran-branch-check.R            # from the package root
#   Rscript dev/cran-branch-check.R --build    # also build a tarball and read it
#
# CRAN releases are built from the `cran` branch: juliaFit with a few
# functions unexported and some vignettes left out of the tarball, while they
# are reviewed. juliaFit and master (GitHub, r-universe, the website) keep
# everything. The two lists below are the whole difference; to release one of
# them, delete it from its list and undo the matching change:
#
# - a function: put its `@export` back in place of `@noRd`, restore the links
#   to it in other help pages, and run `Rscript dev/document.R`;
# - a vignette: take its name out of the .Rbuildignore line that lists the
#   left-out vignettes, and restore the references to it in the shipped pages.
#
# A test that runs code in a fresh R session sees only the exports, so it
# calls a held back function as `ctsem:::name`; tests run in the package's
# namespace and need nothing.
#
# Bringing juliaFit in: `git merge juliaFit` on this branch, then
# `Rscript dev/document.R` and this script. A merge can bring back a link to a
# left-out function or a reference to a left-out vignette; this script names
# each one, and the fix is to remove it on this branch. Rendering the shipped
# vignettes again is part of each release, as on juliaFit.

held_back_functions <- c("ctReport", "ctParticleLik", "ctModelLatentLevel")

left_out_vignettes <- c("ddm", "dynamics", "interventions", "irt-items",
  "model-syntax", "ordinal-or-continuous", "sampling-weights", "uncertainty")

args <- commandArgs(trailingOnly = TRUE)
problems <- character(0)
problem <- function(...) problems <<- c(problems, paste0(...))

read <- function(path) readLines(path, warn = FALSE, encoding = "UTF-8")

# Exports.
ns <- read("NAMESPACE")
for (f in held_back_functions) {
  if (any(grepl(paste0("^export\\(", f, "\\)$"), ns)))
    problem("NAMESPACE exports ", f, ".")
  if (file.exists(file.path("man", paste0(f, ".Rd"))))
    problem("man/", f, ".Rd exists: its roxygen block needs @noRd.")
}

# Links to the held back functions from help pages that ship.
for (rd in list.files("man", "[.]Rd$", full.names = TRUE)) {
  text <- read(rd)
  for (f in held_back_functions) {
    hit <- grep(paste0("\\\\link(\\[[^]]*\\])?\\{", f, "\\}"), text)
    if (length(hit)) problem(rd, ":", hit[1], " links to ", f, ".")
  }
}

# Tests that start a fresh R session, where only the exports are visible.
for (test in list.files("tests/testthat", "[.]R$", full.names = TRUE)) {
  text <- read(test)
  if (!any(grepl("R[.]home\\(\"bin\"\\)|callr::", text))) next
  for (f in held_back_functions) {
    hit <- grep(paste0("(?<![:\\w.])", f, "\\("), text, perl = TRUE)
    if (length(hit)) problem(test, ":", hit[1], " calls ", f,
      " by name in a file that starts fresh R sessions: use ctsem:::", f, ".")
  }
}

# The .Rbuildignore line that leaves the vignettes out.
ignore <- read(".Rbuildignore")
for (v in left_out_vignettes) {
  for (file in paste0("vignettes/", v, c(".html", ".html.asis"))) {
    if (!any(vapply(ignore, function(p) grepl(p, file, perl = TRUE), TRUE)))
      problem(".Rbuildignore does not leave out ", file, ".")
  }
}
shipped_vignettes <- setdiff(
  sub("[.]html[.]asis$", "", list.files("vignettes", "[.]html[.]asis$")),
  left_out_vignettes)

# References to left-out vignettes in text that ships: help pages, the R
# sources' roxygen and messages, the shipped vignettes, README, NEWS.
shipped_text <- c(list.files("R", "[.]R$", full.names = TRUE),
  list.files("man", "[.]Rd$", full.names = TRUE),
  file.path("vignettes", paste0(shipped_vignettes, ".qmd")),
  file.path("vignettes", paste0(shipped_vignettes, ".html")),
  list.files("vignettes", "[.]rnw$", full.names = TRUE),
  "README.md", "NEWS.md", "DESCRIPTION")
shipped_text <- shipped_text[file.exists(shipped_text)]
for (v in left_out_vignettes) {
  vre <- gsub("-", "[-]", v, fixed = TRUE)
  # A rendered page writes the quotes as &#39; or &quot;.
  quote <- "(['\"]|&#39;|&quot;)"
  pattern <- paste0("vignette\\(", quote, vre, quote, "|articles/", vre,
    "[.]html|\\b", vre, "[.]html\\b")
  for (path in shipped_text) {
    hit <- grep(pattern, read(path), perl = TRUE)
    if (length(hit)) problem(path, ":", hit[1], " refers to the left-out vignette ", v, ".")
  }
}

# The tarball itself.
if ("--build" %in% args) {
  out <- tempfile("cranbuild")
  dir.create(out)
  pkg <- normalizePath(".", winslash = "/")
  old <- setwd(out)
  log <- system2(file.path(R.home("bin"), "R"),
    c("CMD", "build", "--no-build-vignettes", "--no-manual", shQuote(pkg)),
    stdout = TRUE, stderr = TRUE)
  setwd(old)
  tarball <- list.files(out, "[.]tar[.]gz$", full.names = TRUE)
  if (length(tarball) != 1L) {
    cat(log, sep = "\n")
    problem("R CMD build made no tarball.")
  } else {
    files <- untar(tarball, list = TRUE)
    stubs <- sub("^ctsem/vignettes/(.*)[.]html[.]asis$", "\\1",
      grep("^ctsem/vignettes/.*[.]html[.]asis$", files, value = TRUE))
    if (!setequal(stubs, shipped_vignettes))
      problem("The tarball's vignettes are ", paste(sort(stubs), collapse = ", "),
        "; expected ", paste(sort(shipped_vignettes), collapse = ", "), ".")
    cat("Tarball vignettes:", paste(sort(stubs), collapse = ", "), "\n")
    # Links from README.md and NEWS.md to files the tarball leaves out, such
    # as NEW-IN-4.md, found as CRAN's incoming check finds them. R checks
    # them only where this variable is set, and reads the markdown through
    # pandoc.
    if (!nzchar(Sys.which("pandoc"))) {
      problem("pandoc is not on the PATH, so the links in README.md and NEWS.md were not checked.")
    } else {
      untar(tarball, exdir = out, tar = "internal")
      Sys.setenv("_R_CHECK_CRAN_INCOMING_CHECK_FILE_URIS_" = "true")
      incoming <- tools:::.check_package_CRAN_incoming(file.path(out, "ctsem"),
        localOnly = TRUE)
      bad <- incoming$bad_file_URIs
      for (i in seq_len(NROW(bad))) problem(bad[i, 2], " links to ", bad[i, 1],
        ", which is not in the tarball: link to it on GitHub.")
      cat("File links checked in the tarball:", NROW(bad), "bad\n")
    }
  }
}

cat("Held back functions:", paste(held_back_functions, collapse = ", "), "\n")
cat("Left-out vignettes:", paste(left_out_vignettes, collapse = ", "), "\n")
cat("Shipped vignettes:", paste(shipped_vignettes, collapse = ", "), "\n")
if (length(problems)) {
  cat("\nPROBLEMS\n", paste0("- ", problems, collapse = "\n"), "\n", sep = "")
  quit(status = 1)
}
cat("CRAN BRANCH OK\n")
