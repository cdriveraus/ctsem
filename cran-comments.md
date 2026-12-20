## Submission

This is ctsem 4.0.0, a major update of ctsem 3.11.1.

It fixes the problem CRAN asked to have corrected by 2027-01-11. The
`ctLOO()` example failed in the donttest additional check since mize 0.3.0,
because ctsem passed `mize()` a one-column matrix of starting values. It now
passes a numeric vector, and the example runs with mize 0.3.0.

It also removes the second entry of RcppParallel in LinkingTo, which r-devel
reports for 3.11.1.

## Julia

4.0.0 adds a second estimation engine, written in Julia, whose source is in
`inst/julia`. Julia is optional and is listed in SystemRequirements. Where it is
not available, fits use Stan, as in 3.11.1.

Loading the package does not start Julia or download anything.
`ctJuliaInstall()` downloads Julia and the packages the engine needs, after
asking the user, and installs them under `tools::R_user_dir("ctsem", "data")`.
Examples that use Julia run only where it is already installed, so on CRAN
they are skipped, and no test that runs on CRAN starts it.

## Test environments

* Windows 11, R 4.6.0, with and without Julia.
* Ubuntu 26.04, R 4.6.1, with and without Julia.
* GitHub Actions: Windows (R release), macOS (R release), Ubuntu (R oldrel,
  release and devel), with Julia.
* R-universe: Linux, macOS and Windows, x86_64 and arm64, R oldrel to devel,
  without Julia.

## R CMD check results

0 errors | 0 warnings | 0 notes, apart from notes that come from the machine
used: compiler flags set by Ubuntu's R build, and V8 not installed.

Without Julia, as on CRAN, the examples take 40 seconds, the examples in
`\donttest` 3 minutes more, and the tests 2.5 minutes (Ubuntu).

## Size

The source package is 8.3 MB (3.11.1 was 1.9 MB). The increase is the Julia
engine and its tests, and twelve vignettes as HTML pages. The vignettes are
rendered before the package is built, because most of them fit models with
Julia.

The installed size is large because of the compiled Stan models in `libs`, as
in earlier versions.

## Reverse dependencies

CoTiMA 1.0.7 and tidyILD 0.4.1 pass `R CMD check --as-cran` with this version
installed, without Julia. semtree 0.10.0 suggests ctsem and uses only
ctsemOMX.
