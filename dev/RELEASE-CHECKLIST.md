# Release checklist

Written 2026-09-03, from the things that actually went wrong during the review
rather than from a generic list. Each item exists because skipping it cost time
or shipped something wrong.

## Before anything else

**Push, and check what is already pushed.** `git rev-list --count
origin/juliaFit..juliaFit`. During the review this drifted to twenty-two
commits, and a stale remote makes every later question harder.

## The build

**Objects rebuild by themselves now; do not delete them.** Until 2026-09-03
the makefile did not declare the generated headers as prerequisites of their
objects, so a months-old object was silently relinked when a `.stan` file
changed, and the working advice was to delete `src/stanExports_*.o` before
installing. `configure` now emits an explicit rule per model, so make
rebuilds exactly the models whose headers changed and nothing else. The
deletion step is obsolete and should not be reinstated.

If you ever change how `src/` is produced, re-prove this from NOTHING rather
than from a tree that already has objects. The first version of that fix
passed a targeted rebuild on a fully built tree and broke installation from
scratch on every platform, because its rule became make's default goal: make
built one object, said "Nothing to be done", exited zero, and the install
failed only at the load step with no error anywhere in the log. A build fix
verified on a tree that already has everything built is not verified.

**Two things legitimately compile from scratch and are not faults.** `R CMD
build` runs `* cleaning src` before making a tarball, so testing a real build
costs a full recompile; keep that rare. And a fresh ship to dev1 excludes
objects and libraries deliberately, because Windows objects will not link on
Linux.

**Install into a library directory that already exists.** `R CMD INSTALL -l
../somewhere` fails immediately if the directory is absent, in a way that looks
like it ran.

## Shipped data

**Regenerate `ctstantestfit` whenever the fit object's structure changes.** It
stores `standata`, so a structural change makes anything feeding it back to stan
fail. This happened when the `stateref` column was added: the shipped fit still
carried a nine-column parameter setup array against code declaring ten, and
`ctGenerateFromFit(ctstantestfit)` errored.

**Do not regenerate `ctsemtestdat` at the same time without meaning to.**
`ctsem:::ctdataupdate()` rebuilds both. The data is produced under a fixed seed, but
generation behaviour changes, so regenerating it moves values that many tests
compare against. Refresh the fit alone unless the data change is the point.

**Regenerate `ctsemtestfit` when `test-ctsemtestfit.R` says it no longer
matches the engine**, with `ctsem:::ctdataupdate("juliafit")` (needs Julia).
The examples CRAN runs summarise it without Julia from the values it stores,
so a fit whose stored values the engine would no longer give reports numbers
the current ctsem does not compute.

## Tests

**`NOT_CRAN=true` or the julia tests silently skip** and a file reporting zero
assertions looks identical to a file that passed. Check assertion counts, not
just the absence of failures.

**One guard per axis, and no test reads an environment variable.**
`skip_without_julia()` means "this drives the julia backend" and asserts both
that this is not CRAN and that Julia is reachable; `skip_on_cran()` alone means
"too slow for CRAN"; `skip_on_32bit()` means the stan models will not build.
All three work at the top of a file as well as inside `test_that()`, and both
placements are reported with a reason -- which the `if (Sys.getenv("NOT_CRAN")
== "true")` wrappers they replaced were not. An example uses
`if (isTRUE(ctJuliaStatus()$available))`, the same question through public API.
`grep -rn NOT_CRAN tests/` should find nothing but comments.

**`testall()` is in `dev/testall.R`** -- `source("dev/testall.R")`, then
`testall()`. It used to be inside `R/`, reachable only as `ctsem:::testall()`.

**Do not trust a green run from `testall()` alone** for anything before
September 2026: its workers loaded whichever ctsem was installed rather than the
tree in hand, so it may have been testing something else entirely. Fixed now,
but historical results from it prove less than they appear to.

**A CRAN-tier test does not end a worker by force.** On Windows a worker's
Rscript launcher leaves its script file in the temp directory when the worker
is killed, and `--as-cran` reports it as detritus. CRAN's Windows check, and
the routine Windows run of `check-standard.yaml`, showed it from the test of a
busy worker pool, now skipped on CRAN. Run the tests with `TMPDIR` set to an
empty directory and list it afterwards to find such a test.

**Check the tarball as CRAN's incoming check does.** R checks links from
README.md and NEWS.md to files only where
`_R_CHECK_CRAN_INCOMING_CHECK_FILE_URIS_=true` and pandoc is on the PATH. CRAN
sets both; `--as-cran` alone does not. README's relative link to NEW-IN-4.md,
which `.Rbuildignore` leaves out, passed every check here and in CI and was
reported at submission (2026-12-22). `dev/cran-branch-check.R --build` runs
that check on the cran branch; for a full local check, set both.

**Run the release tier.** Checks that cannot be made cheap -- a recovery that
needs hundreds of subjects, a stan program compiled at test time -- skip
unless `CTSEM_SLOW_TESTS=true` (`skip_unless_slow()`); `dev/test-areas.csv`
lists the files under `release`, and `tt_area(<areas>, release = TRUE)` runs
them with the gate set. CI runs them weekly, so a failure there is the first
sign; confirm it before release rather than relying on the last weekly run.

**Run the stan-julia parity suite with the slow tests on.** Its models that
compile a stan program skip unless `CTSEM_SLOW_TESTS=true`, so an ordinary run
covers only part of it. It is the only mechanical check that the two backends
agree.

**Run the julia engine suite on both platforms.** Its assertions have not
historically been portable: one test passed on Windows and failed on Linux for
months because a fixture sat where a transform's derivative had collapsed. Both
platforms now give the same count, and keeping it that way needs both to be run.

## CI

**Four tiers, and only one of them is the CRAN check.** `fast-tests.yaml` runs
on every push in the CRAN configuration -- NOT_CRAN unset, no Julia -- so every
guard is exercised where it has to hold. `julia-tests.yaml` and
`julia-engine.yaml` run what CRAN never will, with Julia installed and
`NOT_CRAN=true`. `check-standard.yaml` is `--as-cran` on the full platform
matrix and no longer runs on a development-branch push; it runs on master, on a
pull request, weekly, and on demand.

**r-universe checks master where our CI does not.** `cdriveraus.r-universe.dev`
rebuilds master each time it moves and runs R CMD check without Julia on Linux,
macOS and Windows, x86_64 and arm64, oldrel to devel, with the vignettes built
from source as CRAN builds them. Read its results before a release: per platform
in `https://cdriveraus.r-universe.dev/api/packages/ctsem` (`_binaries`, `_jobs`),
logs by `gh run view --job <id> -R r-universe/cdriveraus --log`. Its first read
(2026-12-02) found a vignette that failed without Julia and two tests that
failed on arm64.

**A release needs the vignettes rendered again, then the manual run.** The
julia vignettes ship pre-rendered (`vignettes/<name>.html` beside a
`.html.asis` stub), so a check reads whatever was last rendered, not the tree:
a changed default or output since then reaches no user. Render them all from
an install of the release tree (`dev/render-vignettes-parallel.R`, see
CLAUDE.md), then dispatch `check-standard.yaml` with "Build vignettes" checked,
which routine runs skip. The website's articles are those same pages, so once
the release commit is on master, publish the site from it too
(`Rscript dev/build-site.R --publish`).

**Build the release tarball where Julia is.** `hierarchicalmanual.rnw` is the
one vignette `R CMD build` runs, and it runs its fits only where
`ctJuliaStatus()$available` is TRUE; elsewhere its PDF shows their code without
output, under a line saying the manual was built without Julia. CRAN shows the
PDF in the tarball, not one it builds, so open `inst/doc/hierarchicalmanual.pdf`
in the tarball and check its fit figures are there.

## Numbers and claims

**A fit reporting `converged = FALSE` is a finding, not noise.** Until September
2026 the saturation guard tested the magnitude of every raw parameter against a
single constant, so ordinary fits on data with a large mean reported themselves
as failures. It now tests whether a transform has stopped responding.

**Benchmark on dev1, not locally, and name the machine on every number.**
Contention alone has produced a 140% spread on identical work here.

## NEWS

Written last, in one deliberate pass, from the user's side. A bug introduced and
fixed within the same unreleased cycle gets no entry. See the house rules in
`CLAUDE.md`; the register is one line per change, no mechanism and no
measurements.
