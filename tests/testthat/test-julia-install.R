# Setting the julia backend up is the one part of it a user meets before it
# works, so its failure modes decide whether they ever get a fit out of it.
# Everything here runs offline and installs nothing: the URLs are constructed
# rather than fetched, the archive is a synthetic two-file one, and the consent
# checks assert that a session with nobody to ask installs nothing.

test_that("the download URL is built correctly for every supported platform", {
  expected <- c(
    `windows-x86_64` = "winnt/x64/1.13/julia-1.13.3-win64.zip",
    `linux-x86_64` = "linux/x64/1.13/julia-1.13.3-linux-x86_64.tar.gz",
    `linux-aarch64` = "linux/aarch64/1.13/julia-1.13.3-linux-aarch64.tar.gz",
    `macos-x86_64` = "mac/x64/1.13/julia-1.13.3-mac64.tar.gz",
    `macos-aarch64` = "mac/aarch64/1.13/julia-1.13.3-macaarch64.tar.gz")
  # Pinned to the version .ct_julia_archives records hashes for; if the pin
  # moves, these move with it and the hashes have to be refreshed too.
  skip_if_not(identical(ctsem:::.ct_julia_version, "1.13.3"))
  for (platform in names(expected)) {
    archive <- ctsem:::.ctJuliaArchive(ctsem:::.ct_julia_version, platform)
    expect_identical(archive$url,
      paste0("https://julialang-s3.julialang.org/bin/", expected[[platform]]))
    # Only possible because the version is pinned; see .ct_julia_archives.
    expect_match(archive$sha256, "^[0-9a-f]{64}$")
  }
  expect_null(ctsem:::.ctJuliaArchive(platform = "solaris-sparc"))
})

test_that("a version other than the pinned one is downloaded unverified", {
  archive <- ctsem:::.ctJuliaArchive("1.11.9", "linux-x86_64")
  # The minor-version directory has to track the version, or the URL 404s.
  expect_identical(archive$url,
    "https://julialang-s3.julialang.org/bin/linux/x64/1.11/julia-1.11.9-linux-x86_64.tar.gz")
  expect_true(is.na(archive$sha256))
  expect_message(expect_true(ctsem:::.ctJuliaChecksumOk(tempfile(), NA_character_)),
    "not verified")
})

test_that("the newest Julia is chosen by version, not by name", {
  # "julia-1.9" sorts after "julia-1.12" as a string, which is how a machine
  # with both ends up launching the older one.
  dirs <- file.path("root", c("julia-1.9.4", "julia-1.12.7", "julia-1.10.5"))
  expect_identical(basename(ctsem:::.ctJuliaNewestDir(dirs)), "julia-1.12.7")
  # juliaup's names carry a build suffix, and it leaves half-finished installs
  # behind next to the real ones.
  expect_identical(basename(ctsem:::.ctJuliaNewestDir(
    file.path("root", c("julia-1.12.5+0.x64.w64.mingw32", "julia-temp-t2zkBC")))),
    "julia-1.12.5+0.x64.w64.mingw32")
  expect_null(ctsem:::.ctJuliaNewestDir(character()))
})

test_that("a Julia older than the engine's standard library bounds is not usable", {
  # The engine's Project.toml bounds its standard libraries at 1.11, so no
  # resolve on 1.10 can satisfy it.
  expect_false(ctsem:::.ctJuliaVersionOk("1.10.12"))
  expect_true(ctsem:::.ctJuliaVersionOk("1.11.0"))
  expect_true(ctsem:::.ctJuliaVersionOk(ctsem:::.ct_julia_version))
})

test_that("a manifest resolved under another minor version of Julia is told apart", {
  # Where it is, a load failure resolves the engine again for the running
  # Julia: the 1.13.3 manifest instantiates on 1.11 and does not load there.
  dir <- tempfile("engine")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  expect_false(ctsem:::.ctJuliaManifestOtherJulia(dir))
  writeLines(c("# This file is machine-generated - editing it directly is not advised",
    "", 'julia_version = "1.13.3"', 'manifest_format = "2.1"'),
    file.path(dir, "Manifest.toml"))
  running <- "1.11.9"
  testthat::local_mocked_bindings(.ctJuliaEval = function(code, ...) running)
  expect_true(ctsem:::.ctJuliaManifestOtherJulia(dir))
  running <- "1.13.0"
  expect_false(ctsem:::.ctJuliaManifestOtherJulia(dir))
})

test_that("a JuliaConnectoR older than the backend runs on is not usable", {
  # 1.1.5 hangs translating a named tuple holding an empty vector, which every
  # sampled fit without an effective-size target returned.
  expect_false(ctsem:::.ctJuliaConnectoROk("1.1.5"))
  expect_true(ctsem:::.ctJuliaConnectoROk("1.1.6"))
  expect_true(ctsem:::.ctJuliaConnectoROk("1.2.0"))
  expect_false(ctsem:::.ctJuliaConnectoROk(NULL))
  expect_match(ctsem:::.ctJuliaConnectoRNeeded("1.1.5"), "1.1.6 or later",
    fixed = TRUE)
  expect_match(ctsem:::.ctJuliaConnectoRNeeded(NULL), "not installed",
    fixed = TRUE)
})

# A download for whatever platform runs the test, so the consent paths are
# reached where ctsem has none (Windows arm64). Nothing is fetched from it.
local_fake_archive <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(.ctJuliaArchive = function(...) list(
    url = "https://example.invalid/julia.tar.gz", ext = "tar.gz", mb = 1,
    sha256 = NA_character_), .env = env)
}

test_that("nothing is installed in a session with nobody to ask", {
  skip_if(interactive())
  withr::local_envvar(CTSEM_JULIA_AGREE = "")
  local_fake_archive()
  # The default is refusal, which is what keeps R CMD check -- and CRAN's own
  # runs -- from reaching the network.
  expect_false(ctsem:::.ctJuliaAgreed(NULL, "prompt"))
  expect_true(ctsem:::.ctJuliaAgreed(TRUE, "prompt"))
  expect_false(ctsem:::.ctJuliaAgreed(FALSE, "prompt"))
  expect_null(ctsem:::.ctJuliaInstallJulia(agree = FALSE))
})

test_that("a platform with no Julia download says where to get one, before asking", {
  testthat::local_mocked_bindings(.ctJuliaArchive = function(...) NULL)
  # agree = FALSE, so a mock that failed to apply cannot start a download.
  expect_error(ctsem:::.ctJuliaInstallJulia(agree = FALSE),
    "no Julia download for this platform")
})

test_that("consent can be given in advance by environment variable", {
  withr::local_envvar(CTSEM_JULIA_AGREE = "yes")
  expect_true(ctsem:::.ctJuliaAgreed(NULL, "prompt"))
  withr::local_envvar(CTSEM_JULIA_AGREE = "no")
  expect_false(ctsem:::.ctJuliaAgreed(NULL, "prompt"))
  # An explicit argument outranks it, in both directions.
  expect_true(ctsem:::.ctJuliaAgreed(TRUE, "prompt"))
  withr::local_envvar(CTSEM_JULIA_AGREE = "yes")
  expect_false(ctsem:::.ctJuliaAgreed(FALSE, "prompt"))
})

test_that("consent is declined under a Shiny reactive domain, not gated on interactive()", {
  # interactive() is TRUE inside a Shiny server process (stdout is captured for
  # a log pane), which is exactly why .ctJuliaAgreed() must not gate on it
  # directly: askYesNo() would block a server with no console to read from.
  # .ctProgressConsole() already detects a Shiny reactive domain for the same
  # underlying question, so this asserts .ctJuliaAgreed() reaches that check
  # rather than interactive() -- true regardless of whether *this* test session
  # happens to be interactive.
  skip_if_not_installed("shiny")
  withr::local_envvar(CTSEM_JULIA_AGREE = "")
  requireNamespace("shiny", quietly = TRUE)
  testthat::local_mocked_bindings(
    getDefaultReactiveDomain = function() structure(list(), class = "ShinySession"),
    .package = "shiny")
  expect_false(ctsem:::.ctJuliaAgreed(NULL, "prompt"))
})

test_that("each install question says what a yes installs", {
  # RStudio and Rgui ask in a window that shows the question alone, so it has
  # to make sense without the console, within Rgui's 255 characters.
  withr::local_envvar(CTSEM_JULIA_AGREE = "", CTSEM_JULIA_VERSION = NA)
  asked <- NULL
  testthat::local_mocked_bindings(.ctProgressConsole = function(...) TRUE,
    .ctJuliaConnectoRVersion = function(...) NULL)
  testthat::local_mocked_bindings(
    askYesNo = function(msg, ...) { asked <<- c(asked, msg); FALSE },
    .package = "utils")
  local_fake_archive()
  suppressMessages({
    expect_false(ctsem:::.ctJuliaInstallConnectoR())
    expect_null(ctsem:::.ctJuliaInstallJulia())
  })
  expect_length(asked, 2L)
  expect_match(asked[1], "Install the R package JuliaConnectoR")
  expect_match(asked[2], "Download and install Julia [0-9.]+ \\(about .* MB\\)")
  expect_true(all(nchar(asked) < 255L))
})

test_that("declining leaves an error that says how to proceed", {
  skip_if(interactive())
  skip_if_not_installed("JuliaConnectoR")
  withr::local_envvar(CTSEM_JULIA_AGREE = "no")
  local_fake_archive()
  expect_error(ctJuliaInstall(force = TRUE), "needs a Julia installation")
  expect_error(ctJuliaInstall(force = TRUE), "ctJuliaInstall\\(agree = TRUE\\)")
})

test_that("unpacking hoists the archive's wrapper directory and validates the result", {
  root <- withr::local_tempdir()
  # The official archives wrap everything in julia-<version>/, so the unpacked
  # layout has to end up at <target>/bin/julia either way. Written as a tarball
  # because R can write one without an external tool; the zip branch differs
  # only in which extractor is called.
  wrapped <- file.path(root, "src", "julia-9.9.9", "bin")
  dir.create(wrapped, recursive = TRUE)
  writeLines("not really julia", file.path(wrapped, ctsem:::.ctJuliaExeName()))
  tarball <- file.path(root, "wrapped.tar.gz")
  withr::with_dir(file.path(root, "src"),
    utils::tar(tarball, "julia-9.9.9", compression = "gzip", tar = "internal"))

  target <- file.path(root, "install", "julia-9.9.9")
  bin <- ctsem:::.ctJuliaUnpack(tarball, target, "tar.gz")
  expect_identical(normalizePath(bin, winslash = "/"),
    normalizePath(file.path(target, "bin"), winslash = "/"))
  expect_true(ctsem:::.ctJuliaIsBinDir(bin))
  # The staging directory is not left behind for a later session to find.
  expect_false(dir.exists(paste0(target, "-partial")))

  # An archive with no julia executable in it is a failed install, rather than
  # an install that fails later, deep inside Pkg.
  dir.create(file.path(root, "empty", "notjulia"), recursive = TRUE)
  writeLines("x", file.path(root, "empty", "notjulia", "readme.txt"))
  bad <- file.path(root, "empty.tar.gz")
  withr::with_dir(file.path(root, "empty"),
    utils::tar(bad, "notjulia", compression = "gzip", tar = "internal"))
  expect_error(ctsem:::.ctJuliaUnpack(bad, file.path(root, "install", "bad"), "tar.gz"),
    "does not contain")
})

test_that("a ctsem-installed Julia is found again without any environment variable", {
  # This is the step that used to cost a JULIA_BINDIR and a restart: a later
  # session has to rediscover the install on its own. R_user_dir() honours
  # R_USER_DATA_DIR, so the search can be pointed somewhere disposable.
  root <- withr::local_tempdir()
  withr::local_envvar(R_USER_DATA_DIR = root, JULIA_BINDIR = "")
  bin <- file.path(ctsem:::.ctJuliaInstallRoot(), "julia-1.12.7", "bin")
  dir.create(bin, recursive = TRUE)
  writeLines("not really julia", file.path(bin, ctsem:::.ctJuliaExeName()))

  expect_identical(normalizePath(ctsem:::.ctJuliaManagedBin(), winslash = "/"),
    normalizePath(bin, winslash = "/"))
  expect_identical(normalizePath(ctsem:::.ctJuliaBin(), winslash = "/"),
    normalizePath(bin, winslash = "/"))
  # ...and an explicitly configured Julia still outranks it.
  other <- file.path(root, "elsewhere", "bin")
  dir.create(other, recursive = TRUE)
  writeLines("not really julia", file.path(other, ctsem:::.ctJuliaExeName()))
  withr::local_envvar(JULIA_BINDIR = other)
  expect_identical(normalizePath(ctsem:::.ctJuliaBin(), winslash = "/"),
    normalizePath(other, winslash = "/"))
})

test_that("a juliaup launcher is followed to the Julia it starts", {
  # Set as JULIA_BINDIR, a launcher's directory makes Julia look for its system
  # image beside the launcher, and the session never starts.
  root <- withr::local_tempdir()
  launcher <- file.path(root, ".juliaup", "bin")
  real <- file.path(root, ".julia", "juliaup", "julia-1.12.7", "bin")
  for (bin in c(launcher, real)) {
    dir.create(bin, recursive = TRUE)
    writeLines("not really julia", file.path(bin, ctsem:::.ctJuliaExeName()))
  }
  dir.create(file.path(dirname(real), "lib", "julia"), recursive = TRUE)
  writeLines("", file.path(dirname(real), "lib", "julia", "sys.so"))
  asked <- 0L
  testthat::local_mocked_bindings(.ctJuliaAskBindir = function(bin) {
    asked <<- asked + 1L
    real
  }, .package = "ctsem")
  expect_identical(ctsem:::.ctJuliaLauncherTarget(launcher),
    normalizePath(real, winslash = "/"))
  # A real installation is used as found, without asking it anything.
  expect_identical(ctsem:::.ctJuliaLauncherTarget(real), real)
  expect_identical(asked, 1L)
})

test_that("a model still prepares on a machine with no Julia at all", {
  # ctFit(fit=FALSE) is pure R, and CRAN's check machines are exactly the case
  # it has to keep working on: JuliaConnectoR installed, because Suggests are,
  # and no Julia anywhere. Asking for the setup here would turn every
  # preparation test into an error rather than a skip.
  skip_if(interactive())
  withr::local_envvar(CTSEM_JULIA_AGREE = "no")
  bin <- ctsem:::.ctJuliaBin
  assignInNamespace(".ctJuliaBin", function(julia_bin = NULL) NULL, ns = "ctsem")
  on.exit(assignInNamespace(".ctJuliaBin", bin, ns = "ctsem"), add = TRUE)

  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = diag(1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diffusion", 1, 1),
    MANIFESTVAR = matrix("residual", 1, 1), MANIFESTMEANS = matrix(0, 1, 1),
    T0VAR = matrix(1, 1, 1), T0MEANS = matrix(0, 1, 1)))
  dat <- data.frame(id = rep(1:2, each = 3), time = rep(0:2, 2), Y1 = 0)
  prepared <- suppressMessages(ctFit(dat, model, backend = "julia", fit = FALSE))
  expect_s3_class(prepared, "ctJuliaModel")

  # ...and asking for the fit itself is the thing that says what is missing.
  expect_error(suppressMessages(ctFit(dat, model, backend = "julia")),
    "Julia was not found")
})

test_that("without Julia a fit that names no backend runs on stan, with a warning", {
  # CRAN's check machines have no Julia, and neither do packages' checks that
  # call ctFit() as ctsem 3.x was called, without a backend.
  withr::local_envvar(CTSEM_JULIA_AGREE = "no", JULIACONNECTOR_SERVER = NA)
  testthat::local_mocked_bindings(.ctJuliaBin = function(julia_bin = NULL) NULL,
    .ctJuliaSessionRunning = function() FALSE, .ctJuliaWire = function() NULL)
  expect_false(ctsem:::.ctJuliaFitReady())

  model <- suppressWarnings(ctModel(type = "ct", LAMBDA = diag(1),
    DRIFT = matrix("drift", 1, 1), DIFFUSION = matrix("diffusion", 1, 1),
    MANIFESTVAR = matrix("residual", 1, 1), MANIFESTMEANS = matrix(0, 1, 1),
    T0VAR = matrix(1, 1, 1), T0MEANS = matrix(0, 1, 1)))
  set.seed(1)
  dat <- data.frame(id = rep(1:4, each = 6), time = rep(0:5, 4), Y1 = rnorm(24))
  warned <- character()
  fit <- withCallingHandlers(suppressMessages(ctFit(dat, model, cores = 1)),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("Julia is not available", warned)))
  expect_s3_class(fit, "ctStanFit")
  # And a refit stays there.
  expect_identical(ctsem:::.ctFitReplayArgs(fit)$backend, "stan")

  # Where Julia is ready, the default stays julia.
  testthat::local_mocked_bindings(.ctJuliaFitReady = function() TRUE,
    .ctJuliaEnsureInstalled = function() stop("reached the julia path"))
  expect_error(suppressMessages(ctFit(dat, model, cores = 1)),
    "reached the julia path")
})

test_that("a stored julia fit reports without Julia, and says so where it cannot", {
  # A fit read on a machine with no Julia -- every CRAN machine: the extract and
  # the LaTeX are R work on the draws the fit carries, and setting the engine's
  # thread ceiling first used to make them demand Julia. What does need the
  # engine says Julia is missing, not "No admissable samples!?".
  skip_without_julia()
  skip_if(interactive())
  model <- suppressWarnings(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta1", LAMBDA = matrix(1)))
  fit <- suppressWarnings(suppressMessages(ctFit(ctsemtestdat, model,
    backend = "julia", cores = 1, verbose = 0)))
  suppressMessages(ctJuliaKill("session"))
  withr::local_envvar(CTSEM_JULIA_AGREE = "no")
  bin <- ctsem:::.ctJuliaBin
  assignInNamespace(".ctJuliaBin", function(julia_bin = NULL) NULL, ns = "ctsem")
  on.exit(assignInNamespace(".ctJuliaBin", bin, ns = "ctsem"), add = TRUE)
  expect_false(ctJuliaStatus()$available)

  extract <- ctExtract(fit)
  expect_true(all(c("pop_DRIFT", "popmeans") %in% names(extract)))
  expect_type(ctModelLatex(fit, compile = FALSE, open = FALSE,
    folder = withr::local_tempdir()), "character")
  expect_error(suppressMessages(ctSubjectPars(fit)),
    "Julia was not found")
})

test_that("ctJuliaStatus reports rather than errors, and installs nothing", {
  # It is what a user reaches for when the backend will not start, so it has to
  # work on the machine where nothing else does.
  withr::local_envvar(CTSEM_JULIA_AGREE = "no")
  status <- ctJuliaStatus()
  expect_type(status$available, "logical")
  expect_type(status$connectoR, "logical")
  expect_match(status$engine, "^[0-9a-f]{12}$")
})

test_that("ctJuliaStatus starts no session, so it leaves the session's width to the first call", {
  # It used to ask a Julia it had just started for its version, at mc.cores
  # threads; the guard `if (ctJuliaStatus()$available)` before a cores = 8 fit
  # then left the fit at two, and R CMD check counted the open connection it
  # left as an example error.
  skip_without_julia()
  ctsem:::.ctJuliaClearSession()
  expect_false(ctsem:::.ctJuliaSessionRunning())
  status <- ctJuliaStatus()
  expect_true(status$available)
  expect_false(is.na(status$julia))
  expect_true(is.na(status$threads))
  expect_false(ctsem:::.ctJuliaSessionRunning())
})

test_that("ctJuliaStatus says available only where a julia fit would run without asking", {
  # Reporting a Julia that printed a version was not enough: on a CI runner a
  # juliaup shim printed one and could not start, and a Julia with none of the
  # engine's packages made the first guarded example stop to ask for consent.
  skip_without_julia()
  ctsem:::.ctJuliaClearSession()
  cache <- ctsem:::.ct_julia_cache
  withr::defer(assign("engine_installed", NULL, envir = cache))
  bin <- ctJuliaStatus()$julia_bin
  # None of the engine's packages in this depot.
  assign("engine_installed", NULL, envir = cache)
  withr::local_envvar(JULIA_DEPOT_PATH = withr::local_tempdir(),
    CTSEM_JULIA_AGREE = "no")
  expect_identical(ctsem:::.ctJuliaEngineInstalled(bin), "absent")
  expect_false(ctJuliaStatus()$available)
  # Consent given in advance: a fit would install them without asking.
  withr::local_envvar(CTSEM_JULIA_AGREE = "yes")
  expect_true(ctJuliaStatus()$available)
  expect_false(ctsem:::.ctJuliaSessionRunning())
  # A binary directory whose julia cannot run.
  fake <- withr::local_tempdir()
  file.create(file.path(fake, ctsem:::.ctJuliaExeName()))
  expect_identical(ctsem:::.ctJuliaEngineInstalled(fake), "broken")
})

test_that("ctJuliaSetup declines to instantiate the engine's Julia dependencies without consent", {
  # Pkg.instantiate() is the network-touching step inside ctJuliaSetup(), and on
  # a machine that already has the environment instantiated -- every other test
  # in this suite -- it is never reached at all, because the environment loads
  # on the first try. To exercise the consent gate this test has to simulate an
  # environment that does *not* yet load, and it does that with the smallest
  # possible mock: every call into Julia is real except the engine's load
  # (`.ctJuliaUseEngine()`), which is made to report "not ready". Consent is explicitly
  # declined (CTSEM_JULIA_AGREE="no"), so the
  # function must stop before ever reaching Pkg.instantiate() -- this test
  # cannot itself trigger a download either way.
  skip_without_julia()
  skip_if(interactive())
  withr::local_envvar(CTSEM_JULIA_AGREE = "no")

  # Worded as Julia words a missing package, because only that failure reaches
  # the gate: any other is an engine that is broken, which installing cannot
  # fix, and ctJuliaSetup() says so instead of asking.
  testthat::local_mocked_bindings(
    .ctJuliaUseEngine = function() {
      stop("simulated: ArgumentError: Package ContinuousTimeSEM not found in ",
        "current path.")
    },
    .package = "ctsem")

  expect_error(ctJuliaSetup(), "consent was not given")
  expect_error(ctJuliaSetup(), "Julia package dependencies")
})

test_that("a missing package is told apart from a broken engine, in every wording Julia uses", {
  # Recorded from real failures. The parent-package one is what a first fit on
  # a fresh Julia 1.12 depot reports; it went unrecognised, and the user was
  # told installing would not help when installing was the whole remedy.
  missing <- c(
    'LoadError: failed to find source of parent package: "ChainRulesCore"',
    "ArgumentError: Package ContinuousTimeSEM not found in current path.",
    "ArgumentError: Package Optim [429524aa] not found during precompilation",
    "Package ForwardDiff [f6369f11] is required but does not seem to be installed:")
  for (m in missing) expect_true(ctsem:::.ctJuliaLoadFailIsMissing(m), label = m)
  # A docstring error fails at load too, and no install can fix it.
  broken <- c(
    "LoadError: cannot document the following expression:",
    "LoadError: UndefVarError: `optimcontrol` not defined in `ContinuousTimeSEM`")
  for (m in broken) expect_false(ctsem:::.ctJuliaLoadFailIsMissing(m), label = m)
})

# What ctsem keeps under R_user_dir() is removed once outdated, as CRAN asks,
# and never while it may still be in use.
test_that("engine environments go once unused for a month, the current one never", {
  root <- file.path(withr::local_tempdir(), "julia")
  make <- function(name, days_ago) {
    dir <- file.path(root, name)
    dir.create(dir, recursive = TRUE)
    writeLines("x", file.path(dir, "Project.toml"))
    stamp <- file.path(dir, ".ctsem-last-used")
    file.create(stamp)
    Sys.setFileTime(stamp, Sys.time() - days_ago * 86400)
    dir
  }
  current <- make("engine-current", 90)
  stale <- make("engine-stale", 45)
  recent <- make("engine-recent", 3)
  halfcopied <- make("engine-stale-partial", 2)
  other <- make("not-an-engine", 400)
  ctsem:::.ctJuliaPruneEngines(current)
  expect_true(dir.exists(current))
  expect_false(dir.exists(stale))
  expect_true(dir.exists(recent))
  expect_false(dir.exists(halfcopied))
  expect_true(dir.exists(other))
  # Using one is what keeps it: the stamp is touched on every setup.
  ctsem:::.ctJuliaTouchEngine(recent)
  expect_lt(as.numeric(difftime(Sys.time(), file.mtime(file.path(recent,
    ".ctsem-last-used")), units = "mins")), 5)
})

test_that("older ctsem-installed Julias go once a newer one is in", {
  root <- file.path(withr::local_tempdir(), "julia")
  for (name in c("julia-1.10.5", "julia-1.12.7", "julia-1.13.1", "julia-1.12.7-partial",
    "something-else")) {
    dir.create(file.path(root, name, "bin"), recursive = TRUE)
  }
  ctsem:::.ctJuliaPruneInstalls(file.path(root, "julia-1.12.7"))
  expect_setequal(list.files(root), c("julia-1.12.7", "julia-1.13.1", "something-else"))
})
