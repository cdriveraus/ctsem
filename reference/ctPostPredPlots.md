# Posterior predictive checks for a ctsem fit

Compares data generated from the fitted model against the data it was
fitted to, as a set of diagnostic plots. Works for both the stan and
julia backends. `ctPostPredict` and `ctStanPostPredict` are maintained
as aliases.

## Usage

``` r
ctPostPredPlots(
  fit,
  panels = "all",
  variables = NULL,
  nsamples = NA,
  datarows = "all",
  diffsize = 1,
  interval = 0.95,
  resolution = 100,
  jitter = 0,
  residuals = FALSE,
  timebins = 10,
  lags = 0:5,
  lagcor = TRUE,
  notes = TRUE,
  by = NULL,
  bydata = NULL,
  plot = FALSE,
  wait = FALSE
)
```

## Arguments

- fit:

  A fitted ctsem model.

- panels:

  Which panels to produce. `'all'` (the default), `'structure'`,
  `'calibration'`, or a character vector of panel names (see Details).

- variables:

  Character vector of variable names to restrict to, or NULL for all.
  `'LogLik'` is a valid name here.

- nsamples:

  Integer or NA. Number of generated datasets to compare against. NA
  uses the datasets the fit carries.

- datarows:

  Integer vector of data rows to use, or `'all'`.

- diffsize:

  Integer vector \> 0. Lags, in observations, for the rate-of-change
  panels. One pair of panels is produced per lag.

- interval:

  Numeric in (0,1). Width of the central predictive interval used by the
  `PredictedVsObserved` and `IntervalCoverage` panels.

- resolution:

  Positive integer. Grid resolution of the shaded model regions in the
  bivariate panels.

- jitter:

  Non-negative numeric. Jitter added to the values in the rate-of-change
  panels, as a proportion of each variable's standard deviation, applied
  to observed and generated alike. Useful when data are rounded or
  ordinal. 0, the default, adds none.

- residuals:

  Logical. Include standardised prior residuals as extra variables.
  Slow, as it needs one Kalman filter pass per generated dataset.

- timebins:

  Positive integer. Number of equal-count bins of time for the
  `MeanTrajectory` panel, which shows the mean within each bin.

- lags:

  Non-negative integer vector. Observation lags for the
  `LaggedCovariance` panel, passed to
  [`ctFitCheckCov`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md).

- lagcor:

  Logical. If TRUE (the default) the `LaggedCovariance` panel shows
  correlations, which are usually easier to read; FALSE shows
  covariances.

- notes:

  Logical. If TRUE (the default), each panel carries a caption saying
  what it shows and what a departure from its reference line means. Set
  FALSE for bare plots.

- by:

  Groups of rows to draw each panel for. Either a character vector of
  column names, or a one-sided formula such as
  `~ condition + I(rt > 0)`. Each combination of the values of the
  columns or formula terms is a group. Columns can be the id, time,
  manifest variables and predictors of the fitted data, and the columns
  of `bydata`. A term that reads a manifest variable is evaluated on
  each generated dataset as well as on the observed data, so a generated
  row is in the group its own generated value puts it in. Such a term
  can take at most 20 values. NULL, the default, draws each panel once
  for all rows.

- bydata:

  Data frame with further columns for `by`, such as a condition the
  model does not use. It must contain the id and time columns, and its
  rows are matched to the fitted data by them. The fitted data's own
  columns are used where both have a column, so the data the model was
  fitted to can be passed whole.

- plot:

  Logical. If TRUE, prints the panels and returns them invisibly. If
  FALSE (the default) returns the list without printing.

- wait:

  Logical. If TRUE and `plot=TRUE`, waits for a keypress between panels.

## Value

A named list of ggplot objects, invisibly if `plot=TRUE`.

## Details

Two families of panel are produced.

**structure** panels check whether the model reproduces the shape of the
data: `Density` (marginal distributions), `QuantileProbability`
(quantiles of each group's values), `MeanTrajectory` (the mean over
subjects against time), `ValueByTime` and `ValueByOccasion` (the model's
predictive intervals for each variable at each time and occasion number,
with the observed data as points and their smoothed mean and central 95%
as lines), `ChangeByValue` and `ChangeByTime` (rate of change against
current value and against time), and `LaggedCovariance` (the lagged
covariance or correlation structure). `ChangeByValue` is the phase
plane. A linear model implies a straight band with a constant slope
there, so curvature in the observed points relative to the model shading
suggests nonlinear dynamics.

`QuantileProbability` shows the .1, .3, .5, .7 and .9 quantiles of each
variable's values in each group of rows, against the central interval of
the same quantiles over the generated datasets. Without `by` there is
one group. When `by` splits the rows by their values, the x axis is each
group's share of the rows that have the same values of the other terms.
If two or more terms do not read a manifest variable, the second and
later of these give one panel for each combination of their values, for
example one panel per instruction with `by = ~ difficulty + speed`. For
a choice and response time variable (`manifesttype = 5`) the panel shows
the response time, with the rows also split by the boundary reached.
With accuracy coding and `by` naming the condition, this is the quantile
probability plot of a drift diffusion model.

With `by`, each panel is drawn for each group, in facets or as separate
plots whose names end in the group. A row's group can depend on its
observed value, and then each generated dataset is grouped by its own
values. The calibration panels then compare an observation with the
generated values of its row in the datasets where that row is in the
same group. In the rate of change panels a pair of observations is in
the group of the later one. `LaggedCovariance` applies only the terms
that do not read a manifest variable.

`ValueByTime` shows where the model expects individual observations, so
its band is as wide as the data. `MeanTrajectory` shows where it expects
the mean of a bin of observations, which has a much narrower band, so a
bias in the average level is easier to see there.

`LaggedCovariance` shows
[`ctFitCheckCov`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
as a panel, with one plot per variable, faceted by the variable it is
paired with, comparing the empirical values to the central 95% of the
generated datasets at each lag. It is the only panel that looks at
dependence across time, and so the one most likely to show a wrong drift
or diffusion when the marginal distributions match. Call
[`ctFitCheckCov`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
directly to split it by a group or a predictor.

**calibration** panels check whether the predictive distribution has the
right width and location: `PredictedVsObserved`, `IntervalCoverage`,
`PIT`, and the PIT split by `CalibrationByInterval` and
`CalibrationBySubject`. A problem that depends on the time interval
points to the dynamics, since the measurement model does not depend on
the interval.

The row-wise log likelihood appears in most panels as an extra variable,
`LogLik`, whose distribution should match between model and data like
any other. It is left out of the rate-of-change panels. The observed log
likelihood is evaluated at the point estimate, so it has no parameter
uncertainty, while the generated one does.

`SubjectLogLik` compares each subject's total log likelihood, as a
cumulative distribution across subjects, against the same curve from
each generated dataset. This shows subjects the model fits badly over
many occasions, which the row-wise panels can miss. The reference is the
generated datasets of the same size, so it is valid for any number of
subjects.

The comparison is only as precise as the number of generated datasets
allows. With few draws the picture is coarse, and the PIT takes only
`nsamples + 1` distinct values.

## See also

[`ctPostPredData`](https://cdriveraus.github.io/ctsem/reference/ctPostPredData.md)
for the underlying table,
[`ctFitCheckCov`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
for the lagged covariance panel on its own, with splits by group or
predictor, and
[`ctPhasePortrait`](https://cdriveraus.github.io/ctsem/reference/ctPhasePortrait.md)
for the model-implied phase plane on its own.

## Examples

``` r
# \donttest{
plots <- ctPostPredPlots(ctstantestfit)
print(plots$PIT)

# Panels for rows with and without the time dependent predictor, and with Y1
# above and below 5 within each.
plots <- ctPostPredPlots(ctstantestfit, panels = c('Density', 'QuantileProbability'),
  by = ~ TD1 + I(Y1 > 5))
print(plots$QuantileProbability_Y1)
# }
```
