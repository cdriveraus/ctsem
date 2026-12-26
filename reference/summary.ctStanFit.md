# Summarise a ctsem fit

Summarise a fit from
[`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md), on
either backend: population parameters with their uncertainty,
random-effect spreads and correlations, time independent predictor
effects, the parameter matrices, and the log likelihood and AIC.

## Usage

``` r
# S3 method for class 'ctJuliaFit'
summary(
  object,
  timeinterval = 1,
  digits = NULL,
  parmatrices = TRUE,
  priorcheck = TRUE,
  residualcov = "auto",
  ...
)

# S3 method for class 'ctStanFit'
summary(
  object,
  timeinterval = 1,
  digits = NULL,
  parmatrices = TRUE,
  priorcheck = TRUE,
  residualcov = "auto",
  ...
)
```

## Arguments

- object:

  fit object from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md), of
  class `ctStanFit` or `ctJuliaFit`.

- timeinterval:

  positive numeric indicating time interval to use for discrete time
  parameter calculations reported in summary.

- digits:

  Number of significant digits the `print` method shows. `NULL`, the
  default, shows `max(3, getOption("digits") - 3)`. The values returned
  are not rounded.

- parmatrices:

  if TRUE, also return additional parameter matrices – can be slow to
  compute for large models with many samples.

- priorcheck:

  Whether or not to use `priorchecking` to compare posterior mean and sd
  to prior mean and sd. `backend='stan'` only. `priorcheck = TRUE` is an
  error for a julia fit.

- residualcov:

  Whether to report the covariance of the one step ahead prediction
  errors, divided by the standard deviations of the observed variables.
  A diagonal value is the proportion of a variable's variance that is
  not predicted from the subject's earlier observations. The default
  `'auto'` reports it where the fit computed the errors, which it leaves
  out where they take long: models with nonlinear random effects, those
  on parameters other than intercepts and initial states, and more than
  about 20 observations per subject. `TRUE` computes them now, and
  `FALSE` leaves the covariance out. Not available with more than one
  level of random effects.

- ...:

  Additional arguments to pass to `priorcheckreport`, such as `meanlim`,
  or `sdlim`.

## Value

List containing summary items, with a `print` method for readable
console and knitr output. The values are not rounded. The parameter
tables and `parmatrices` give the mean, sd and quantiles of each
quantity's draws. The `50%` column, the median, is the point value. For
an optimised fit whose draws come from the normal approximation at its
estimate, the median of a quantity that is a monotone function of a
single parameter is that quantity at the estimate, and `50%` holds it.
The matrices at the estimate are `ctSummaryMatrices(fit)$estimate`.

`popmeans` reports each free parameter at the population level. For a
parameter that varies between subjects, this is the value of a subject
whose random effects are zero. It differs from the mean of the subjects'
values if the parameter's transform is not linear. A `T0VAR`,
`DIFFUSION` or `MANIFESTVAR` parameter on the diagonal is a standard
deviation. Off the diagonal it is a parameter that the model's
`covmattransform` turns into correlations. Under the default `'z'` it is
an entry of the logarithm of the correlation matrix. For two variables
this is the correlation's Fisher z
([`tanh()`](https://rdrr.io/r/base/Hyperbolic.html) of it is the
correlation), and for more variables it does not correspond to any
single correlation. The correlations are in `parmatrices`, as `T0cor`,
`DIFFUSIONcor`, `MANIFESTcor` and `asymDIFFUSIONcor` beside the
covariances, each summarised over the draws' own correlations.

Under the default `'z'`, a covariance parameter fixed to 0 gives a
covariance of exactly 0. An estimated parameter that is 0 or near 0 does
not show that the covariance is 0 when there are three or more
variables. To see whether a covariance or correlation is zero, or how
large it is, read `T0cov`, `DIFFUSIONcov`, `MANIFESTcov`,
`asymDIFFUSIONcov` and the correlation matrices.

## Examples

``` r
s <- summary(ctsemtestfit)

# Printing shows every section, some with a note on how to read them.
s

# The population-level parameters, and the standard deviations
# over subjects of those that vary, each with its uncertainty.
s$popmeans
s$popsd

# The model matrices. dtDRIFT holds the autoregressive and cross-lagged
# effects over one unit of time (the timeinterval argument).
s$parmatrices[s$parmatrices$matrix %in% c('DRIFT', 'dtDRIFT'), ]

s$loglik
s$aic
```
