# Residuals of a ctsem fit

The one step ahead prediction errors of a fit. Each is an observation
minus its prediction from the same subject's earlier observations.

## Usage

``` r
# S3 method for class 'ctStanFit'
residuals(
  object,
  type = c("raw", "standardised"),
  cores = getOption("mc.cores", 2L),
  ...
)

# S3 method for class 'ctJuliaFit'
residuals(
  object,
  type = c("raw", "standardised"),
  cores = getOption("mc.cores", 2L),
  ...
)
```

## Arguments

- object:

  A fit from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md).

- type:

  `'raw'` for the observation minus its prediction, or `'standardised'`
  for that error standardised by the covariance of the prediction at its
  time point, as
  [`ctResiduals`](https://cdriveraus.github.io/ctsem/reference/ctResiduals.md)
  returns.

- cores:

  Number of cpu cores to use. For a julia fit, the engine's threads.

- ...:

  Not used.

## Value

A data table with a row for each subject and time point: `Subject`,
labelled by the ids in the data, `Time`, and a column for each manifest
variable. With `type = 'standardised'`, a choice and response time item
([`ctModelDDM`](https://cdriveraus.github.io/ctsem/reference/ctModelDDM.md))
also has a column named with `_rt` added, for its response time given
the choice.

## Examples

``` r
data.table::setDTthreads(1) #ignore this line
head(residuals(ctstantestfit))
head(residuals(ctstantestfit, type = 'standardised'))
```
