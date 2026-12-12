# Get Kalman filter estimates from a fit

Get Kalman filter estimates from a fit from
[`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md).
`ctStanKalman` is an alias for this function. `ctKalman`, despite the
similar name, is an alias for
[`ctPredict`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md),
which returns a long data frame.

## Usage

``` r
ctKalmanArray(
  fit,
  nsamples = NA,
  pointest = TRUE,
  collapsefunc = NA,
  cores = getOption("mc.cores", 2L),
  subjects = "all",
  timestep = "asdata",
  maxtime = "asdata",
  standardisederrors = FALSE,
  subjectpars = TRUE,
  indvarstates = FALSE,
  removeObs = F,
  realid = TRUE,
  newdata = NULL,
  ...
)
```

## Arguments

- fit:

  fit object from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md), from
  any backend.

- nsamples:

  either NA (to extract all) or a positive integer from 1 to maximum
  samples in the fit.

- pointest:

  If TRUE, uses the fit's point as the single sample: its estimate, or
  for a sampled fit the median of each raw parameter's draws.

- collapsefunc:

  function to apply over samples, such as `mean`

- cores:

  Integer number of cpu cores to use. For a julia fit, the engine's
  threads, over which subjects are computed side by side. For a stan
  fit, only needed if savescores was set to FALSE when fitting.

- subjects:

  'all' (the default), or the subjects to compute for, as ids in the
  data (see `realid`). The output numbers them in the order given,
  sorted.

- timestep:

  Either a positive numeric value, 'asdata' to use the times in the
  dataset, or 'auto' to select a timestep automatically (resulting in
  some interpolation but not excessive computation).

- maxtime:

  only relevant if timestep is not 'asdata'. Positive numeric denoting
  max time for computations.

- standardisederrors:

  If TRUE, computes standardised errors for prior, upd, smooth
  conditions.

- subjectpars:

  if TRUE, state estimates are not returned, instead, predictions of
  each subjects parameters are returned, for parameters that had random
  effects specified.

- indvarstates:

  if TRUE, do not remove indvarying states from output

- removeObs:

  Logical or integer. `FALSE` keeps all observations and `TRUE`
  withholds all of them. A positive integer N keeps the first observed
  occasion and every Nth occasion thereafter, separately for each
  subject. An occasion counts if at least one manifest variable is
  observed. Interpolated rows and rows with predictors only do not
  count. Withheld values remain in the output for comparison and
  covariates are retained.

- realid:

  If TRUE (the default), subjects are read as the ids in the data, and
  integers that are not ids there are read as ctsem's numbering of the
  subjects, 1 to N, with a message. If FALSE, they are read as that
  numbering.

- newdata:

  Optional long format data, in the same layout as the data the model
  was fitted to, to compute for instead of the fit's own data. It can
  hold new subjects, the fit's subjects with other covariate values, or
  a record cut short. The fit's estimates (or, with `pointest=FALSE`,
  its draws) are used without refitting. See
  [`ctPredict`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md).

- ...:

  additional arguments to collpsefunc.

## Value

list containing Kalman filter elements, each element in array of
iterations, data row, variables. llrow is the log likelihood for each
row of data.

For a binary or ordinal manifest variable the returned manifest
quantities are the \*linear predictor\* \\\nu = \Lambda \eta + \tau\\,
on the logit scale, not a probability and not a category. Turn one into
a probability with `plogis(nu)` for binary, or into cumulative category
probabilities with `plogis(tau_k - nu)` for ordinal, taking the
thresholds from `summary(fit)$popmeans`. The manifest covariance for
such a variable is likewise the covariance of the linear predictor.

## Examples

``` r
k=ctKalmanArray(ctstantestfit,subjectpars=TRUE,collapsefunc=mean)
```
