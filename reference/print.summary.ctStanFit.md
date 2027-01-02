# Print ctStanFit summaries

Print ctStanFit summaries

## Usage

``` r
# S3 method for class 'summary.ctStanFit'
print(
  x,
  width = getOption("width"),
  sections = names(x),
  row.names = TRUE,
  digits = NULL,
  ...
)
```

## Arguments

- x:

  Object returned by
  [`summary.ctStanFit`](https://cdriveraus.github.io/ctsem/reference/summary.ctStanFit.md).

- width:

  Console width to use for wrapping note text and formatting tables.

- sections:

  Optional character vector of summary sections to print.

- row.names:

  Logical. Print row names for data frame sections?

- digits:

  Number of significant digits for each number in the tables. `NULL`
  uses the `digits` given to
  [`summary()`](https://rdrr.io/r/base/summary.html), or else
  `max(3, getOption("digits") - 3)`. Log likelihoods, log posteriors and
  AIC are printed to 3 decimal places.

- ...:

  Additional arguments passed to
  [`print`](https://rdrr.io/r/base/print.html) for individual sections.

## Value

Invisibly returns `x`.

## Examples

``` r
s <- summary(ctsemtestfit)

# The section names are the names of the summary list.
names(s)

# Print only the population-level parameters and the log likelihood.
print(s, sections = c('popmeans', 'loglik'))
```
