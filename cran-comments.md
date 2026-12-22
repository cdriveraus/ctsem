## Submission

ctsem 4.0.0, a major update of 3.11.1. It fixes the donttest failure CRAN
asked to have corrected by 2027-01-11: the `ctLOO()` example failed under
mize 0.3.0 because ctsem passed `mize()` a one-column matrix of starting
values, and it now passes a vector. It also removes the duplicate RcppParallel
entry in LinkingTo that r-devel reports for 3.11.1.

## Julia

4.0.0 adds an optional estimation engine written in Julia, with its source in
`inst/julia` and Julia listed in SystemRequirements. Without Julia, fits use
Stan as in 3.11.1.

Loading ctsem does not start Julia. Julia is installed only after the user
agrees in an interactive session, through `ctJuliaInstall()` or the prompt at
the first Julia fit. A non-interactive session downloads nothing unless
consent was given beforehand (`CTSEM_JULIA_AGREE`). Julia itself, a fixed
version checked against its sha256, goes under
`tools::R_user_dir("ctsem", "data")`. The Julia packages the engine needs go
into Julia's own package folder (`~/.julia` by default). On CRAN, the examples
and tests that need Julia are skipped.

## Test environments

* Windows 11, R 4.6.0, with Julia.
* Ubuntu 26.04, R 4.6.1, with and without Julia.
* GitHub Actions: Windows (R release), Ubuntu (R oldrel, release and devel),
  without Julia.
* R-universe: Linux, macOS and Windows, from the development version on
  GitHub.

## R CMD check results

0 errors | 0 warnings | 0 notes, apart from Ubuntu's compiler flags and, on
Windows, CRLF line endings in the Stan C++ files that rstantools generates at
install, as for 3.11.1.

The source package is 7.4 MB, mostly the Julia engine and four vignettes
included as HTML, since they fit models with Julia. The installed size is large
because of the compiled Stan models, as in earlier versions.

## Reverse dependencies

CoTiMA and tidyILD pass `R CMD check --as-cran` with this version. semtree
suggests ctsem but uses only ctsemOMX.
