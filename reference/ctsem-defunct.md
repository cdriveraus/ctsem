# Defunct functions in ctsem

These functions were part of ctsem 3.11.1 and have since been removed.
Each now stops with a message naming its replacement.

- `ctCheckFit`: use
  [`ctPostPredPlots`](https://cdriveraus.github.io/ctsem/reference/ctPostPredPlots.md),
  whose `'LaggedCovariance'` and `'MeanTrajectory'` panels replace it,
  or
  [`ctFitCheckCov`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
  for the lagged covariance check alone.

- `ctFitUpdateModel` and `ctStanUpdModel`: use
  [`ctFitUpdate`](https://cdriveraus.github.io/ctsem/reference/ctFitUpdate.md),
  which takes new data and new arguments.

- `ctModelCoverage_check`: fit the model with
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md), then
  use
  [`ctPower`](https://cdriveraus.github.io/ctsem/reference/ctPower.md)
  on the fit.

- `ctEmpiricalBayesFit`: fit random effects with
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md), and
  get each subject's estimates with
  [`ctSubjectPars`](https://cdriveraus.github.io/ctsem/reference/ctSubjectPars.md).

## Usage

``` r
ctFitUpdateModel(...)

ctStanUpdModel(...)

ctCheckFit(...)

ctModelCoverage_check(...)

ctEmpiricalBayesFit(...)
```

## Arguments

- ...:

  Ignored.
