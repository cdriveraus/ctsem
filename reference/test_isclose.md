# Tests if 2 values are close to each other

This function is deprecated and will be removed in a later version. Use
`testthat::expect_equal()` or
[`all.equal()`](https://rdrr.io/r/base/all.equal.html).

## Usage

``` r
test_isclose(..., tol = 1e-08)
```

## Arguments

- ...:

  values to compare. At least two, and none of them empty. Comparing a
  zero-length or NULL value is an error.

- tol:

  tolerance

## Value

Logical or testthat output.
