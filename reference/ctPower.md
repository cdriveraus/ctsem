# Simulate study designs to see what each can estimate

Generates datasets from a model at given population values for each of
several study designs, fits each dataset, and reports how well chosen
quantities are estimated: bias, root mean squared error, interval
coverage, and how often a decision rule succeeds. For a rule that
rejects a null hypothesis, the success rate is the power.

## Usage

``` r
ctPower(
  model,
  designs,
  values = NULL,
  targets = NULL,
  rule = NULL,
  truth = NULL,
  fitArgs = list(fit = list()),
  reps = 100,
  seed = 1L,
  cores = getOption("mc.cores", 2L)
)

# S3 method for class 'ctPower'
summary(object, ...)

# S3 method for class 'ctPower'
print(x, digits = 3, ...)
```

## Arguments

- model:

  A [`ctModel`](https://cdriveraus.github.io/ctsem/reference/ctModel.md)
  to generate data from. It is also the model fitted, unless an analysis
  in `fitArgs` gives another. Or a fit from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md): its
  model is used, `values` defaults to its estimates, and `designs` to
  the data it was fitted to.

- designs:

  A named list of study designs. Each is either a list of
  [`ctGenerate`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  design arguments (`n`, `Tpoints`, `dtmean`, `logdtsd`, `dtmat`,
  `burnin`), such as `list(n = 50, Tpoints = 20, dtmean = 1)`, or a long
  format data frame giving the subjects, times, predictor values and
  observations to generate, as `ctGenerate`'s `datastruct` argument.

- values:

  Population values to generate from, as in
  [`ctGenerate`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md).
  Values not given are set as `ctGenerate` sets them.

- targets:

  The quantities to report, named. A target is a row of `summary(fit)`,
  written as:

  - a parameter name, for its population-level value;

  - `popsd_` and a parameter name, for its population sd;

  - `a__b`, for the correlation of two parameters' random effects;

  - `tip_<predictor>_<parameter>`, for a TI predictor effect;

  - a matrix cell such as `'DIFFUSIONcor[2,1]'` or `'dtDRIFT[2,1]'`, for
    any matrix in `summary(fit)$parmatrices`.

  If random effects vary at more than one level, sd and correlation
  names end in `.<level>`, as in `'popsd_cint.couple'`. A list of
  targets may also hold functions of the model's matrices, which are
  computed for each draw by
  [`ctCalcPerDraw`](https://cdriveraus.github.io/ctsem/reference/ctCalcPerDraw.md)
  and must return one number, or a list of such a function and further
  `ctCalcPerDraw` arguments, such as `list(f, timeinterval = 5)`. `NULL`
  reports every population-level value and sd, random effect correlation
  and TI predictor effect.

- rule:

  A function of one target's result, returning `TRUE` when the rule
  succeeds, `FALSE` when it fails, or `NA`. It receives a one row data
  frame with `estimate`, `lower`, `upper` and `truth`, for example
  `function(x) x$lower > 0`. One function applies to every target. A
  named list applies each function to the target of that name.

- truth:

  True values of targets, named by target. Each target's true value is
  otherwise computed at the generating values, which needs the analysis
  to fit `model`. An analysis that fits another model needs a value here
  for every target.

- fitArgs:

  A named list of analyses, each a list of
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  arguments. An analysis fits `model` unless it gives its own `model`.
  Every analysis is fitted to every dataset.

- reps:

  Number of datasets generated for each design.

- seed:

  Random seed. Each dataset and each fit has its own seed, made from
  this one and its position and listed in the `fits` table, so any one
  can be repeated alone.

- cores:

  The most CPU cores used at once. With two or more, datasets are fitted
  in up to `cores` worker sessions, one core each.

- object:

  A `ctPower` object.

- ...:

  Not used.

- x:

  A `ctPower` object.

- digits:

  Significant digits to print.

## Value

A `ctPower` object, a list of:

- summary:

  One row per design, analysis and target: the true value, the number of
  datasets attempted, estimated and with an interval, bias, root mean
  squared error, sd of the estimates, mean interval width and interval
  coverage, with Monte Carlo standard errors. If a rule is given, also
  the datasets where it gave `TRUE` or `FALSE`, its successes and
  success rate with Monte Carlo standard error and 95% Wilson interval,
  and `yield`, the successes over every dataset attempted.

- estimates:

  One row per dataset, analysis and target: the estimate and 95%
  interval, the true value, whether the interval covers it, the rule's
  result, and a note where any of these is missing.

- fits:

  One row per dataset and analysis: the seeds, status, seconds,
  convergence, warnings and any error.

- settings:

  The call, package and Julia versions, models, values, designs,
  targets, rules, true values, fit arguments and seeds.

[`summary()`](https://rdrr.io/r/base/summary.html) returns the summary
table.

## Details

The estimate is the median, the `50%` column of `summary(fit)`, and the
interval its `2.5%` and `97.5%` columns. Bias and RMSE are over the
datasets with an estimate, and coverage over those with an interval.
Fits that warn are kept. A rule's success rate is out of the datasets
where it gave `TRUE` or `FALSE`. The yield also counts datasets that
failed to generate or fit, and those where the rule gave `NA`.

Changing `cores`, the targets or the rules leaves every dataset as it
was, and so does adding designs or analyses after the existing ones. To
repeat one dataset, call `set.seed(data_seed)` with R's default random
number generator and then `ctGenerate` with the model, values and
design. Its fit is repeated by `set.seed(fit_seed)` and then `ctFit`.
Fits on more than one core can differ in their last digits between runs.

To see how often a rule succeeds when an effect is absent, run it again
with that effect's generating value at zero.

Given a fit as `model`, the data are generated at the fit's estimates
with the subjects, times, predictor values and missing observations of
the data it was fitted to, so the summary shows how often each interval
of a fit like it covers the generating value.

## Examples

``` r
if (FALSE) { # \dontrun{
model <- ctModel(type = 'ct', manifestNames = 'Y1', latentNames = 'eta1',
  LAMBDA = matrix(1), MANIFESTMEANS = matrix(0), TIpredNames = 'TI1',
  tipredDefault = FALSE, CINT = matrix('cint||TRUE||TI1'))
values <- list(popmeans = c(drift_eta1 = -0.5, cint = 1),
  popsd = c(cint = 0.5), tipreds = c(tip_TI1_cint = 0.3))
power <- ctPower(model,
  designs = list(short = list(n = 50, Tpoints = 10),
    long = list(n = 50, Tpoints = 30)),
  values = values,
  targets = c(effect = 'tip_TI1_cint', spread = 'popsd_cint'),
  rule = list(effect = function(x) x$lower > 0),
  reps = 100, cores = 4)
summary(power)

# Do the Hessian and bootstrap intervals of a fit cover as often as they
# say? 100 datasets like ctsemtestdat, generated at the fit's estimates.
fit <- ctFit(ctsemtestdat, ctModel(type = 'ct', manifestNames = c('Y1', 'Y2'),
  latentNames = c('eta1', 'eta2'), LAMBDA = diag(2)))
check <- ctPower(fit,
  fitArgs = list(
    hessian = list(),
    bootstrap = list(optimcontrol = list(uncertainty = 'bootstrap'))),
  reps = 100, cores = 4)
summary(check)
} # }
```
