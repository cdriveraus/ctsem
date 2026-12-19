# Quantities computed from a fit's matrices, draw by draw

Computes a quantity from the model's matrices for each of a fit's draws,
so that it has its own median and interval. Use it for quantities ctsem
does not report, such as an explained variance or an indirect effect.

## Usage

``` r
ctCalcPerDraw(fit, FUN, ..., timeinterval = 1, state = NULL, nsamples = "all")
```

## Arguments

- fit:

  A fit from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md), on
  either backend.

- FUN:

  A function of a list of the model's matrices, named as
  [`ctSummaryMatrices`](https://cdriveraus.github.io/ctsem/reference/ctSummaryMatrices.md)
  names them (`DRIFT`, `DIFFUSIONcov`, `asymDIFFUSIONcov`, `dtDRIFT`,
  `popcov` and so on). It returns a number, a vector or a matrix, of the
  same size for every draw.

- ...:

  Further arguments passed to `FUN`.

- timeinterval:

  Time interval for `dtDRIFT`.

- state:

  The latent state at which state dependent matrix cells are evaluated,
  as in
  [`ctSummaryMatrices`](https://cdriveraus.github.io/ctsem/reference/ctSummaryMatrices.md).
  Needs `backend='julia'`.

- nsamples:

  `'all'`, or the number of draws to use.

## Value

An array of class `ctCalcPerDraw`, with one row per draw and the
quantity's own dimensions after it. For an optimised fit,
`attr(x, 'estimate')` holds the quantity at the fit's estimate.
[`summary()`](https://rdrr.io/r/base/summary.html) gives the mean, sd,
2.5%, 50% and 97.5% of each element, and printing shows that summary.

## Details

The 50% column is the point value. A quantity built from summaries of
the matrices, such as the drift matrix of medians, is neither the median
of that quantity nor a quantity of any one draw, so build it here
instead. For an optimised fit whose draws come from the normal
approximation at its estimate, an element that is a monotone function of
a single parameter has its median at the estimate, and the 50% column
holds that value. An element that depends on parameters the data do not
identify has no sd or interval: those columns are `NA`, as in
[`summary()`](https://rdrr.io/r/base/summary.html) of the fit.

## Examples

``` r
# The share of each process's stationary variance accounted for by the
# state one time unit earlier.
r2 <- ctCalcPerDraw(ctsemtestfit, function(m) {
  A <- m$dtDRIFT
  S <- m$asymDIFFUSIONcov
  diag(A %*% S %*% t(A)) / diag(S)
})
r2

# The draws themselves, one row per draw.
dim(r2)
```
