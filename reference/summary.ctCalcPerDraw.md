# Summarise a quantity computed by ctCalcPerDraw

Summarise a quantity computed by ctCalcPerDraw

## Usage

``` r
# S3 method for class 'ctCalcPerDraw'
summary(object, probs = c(0.025, 0.5, 0.975), ...)
```

## Arguments

- object:

  Output of
  [`ctCalcPerDraw`](https://cdriveraus.github.io/ctsem/reference/ctCalcPerDraw.md).

- probs:

  Quantiles of each element over draws.

- ...:

  Not used.

## Value

A data frame with one row per element of the quantity, giving the mean,
sd and quantiles of its draws. For a matrix, the `row` and `col` columns
name the element.
