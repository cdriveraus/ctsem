# Expected trajectories of persons who differ

Plots or returns the expected trajectories of hypothetical persons who
differ in one time independent predictor, or in one individually varying
parameter, such as a random intercept, initial state or drift effect.

## Usage

``` r
ctPredictVarying(
  fit,
  vary = "all",
  sdValues = c(-1, 0, 1),
  correlated = FALSE,
  quantiles = c(0.16, 0.5, 0.84),
  TIPvalues = NA,
  subject = NULL,
  realid = TRUE,
  timestep = "auto",
  plot = TRUE,
  doDynamics = TRUE,
  discreteTimeQuantiles = c(0.025, 0.5, 0.975),
  dynamicsControl = list(),
  showUncertainty = TRUE
)
```

## Arguments

- fit:

  A fitted object from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md).

- vary:

  A character vector naming what to vary: time independent predictors,
  and parameters that vary between persons, by their names in the model
  (such as `'mmX'` or `'T0m_X'`). Each is varied on its own. `'all'`,
  the default, varies every time independent predictor and every
  parameter that varies between persons.

- sdValues:

  For a parameter that varies between persons, the values of its random
  effect to show, in standard deviations of the random effect. The
  default, `c(-1, 0, 1)`, shows a person one standard deviation either
  side of the population mean, and one at it.

- correlated:

  For a parameter that varies between persons. If FALSE (the default),
  the other random effects stay at their population means. If TRUE, they
  take their expected values given the varied one, from the estimated
  covariances of the random effects.

- quantiles:

  For a time independent predictor, the quantiles of its observed values
  to show. Default is c(.16,.5,.84): the median, and one standard
  deviation either side for a normally distributed predictor.

- TIPvalues:

  An nvalue \* nTIpred numeric matrix of values for the time independent
  predictors in `vary`, a column for each, in the order they are named.
  Default is NA, which uses `quantiles` instead.

- subject:

  The subject whose observation times and time dependent predictors the
  hypothetical persons take, as an id in the data (see `realid`), or
  NULL (the default) for the first subject.

- realid:

  If TRUE (the default), subject is read as an id in the data, and an
  integer that is not an id there as ctsem's numbering of the subjects,
  1 to N, with a message. If FALSE, it is read as that numbering.

- timestep:

  A numeric value specifying the time step for predictions. Default is
  'auto', which chooses one from the data.

- plot:

  If TRUE (the default), returns a list of ggplot objects. If FALSE,
  returns a data frame of the predictions.

- doDynamics:

  If TRUE (the default), also plots the discrete time effects (see
  [`ctDiscretePars`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md))
  at each value of a time independent predictor. Can be slow for systems
  with many processes.

- discreteTimeQuantiles:

  A numeric vector of length 3 specifying the quantiles of the discrete
  time effects to plot, when showUncertainty is TRUE.

- dynamicsControl:

  A named list of additional arguments to pass to
  [`ctDiscretePars`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md)
  and
  [`ctDiscreteParsPlot`](https://cdriveraus.github.io/ctsem/reference/ctDiscreteParsPlot.md)
  when `doDynamics=TRUE`. Arguments matching `ctDiscreteParsPlot` are
  automatically routed to the plot call. Internally controlled arguments
  `fit`, `ctstanfitobj`, `plot`, `subjects`, `realid`, `impulseType`
  (and its deprecated spelling `observational`), `x`, `quantiles`, and
  `splitSubjects` are ignored if supplied.

- showUncertainty:

  If TRUE (the default), plots uncertainty bands.

## Value

If plot is TRUE, a list of ggplot objects: `Process$Observed` and
`Process$Latent` hold the expected trajectories of the observed
variables and the latent processes, one plot for each name in `vary`,
and `Dynamics` the discrete time effects for each time independent
predictor. If plot is FALSE, a data frame of the predictions, with one
subject for each value, named by it, such as `'TI1 = 0.53'` or
`'mmX = -1'`.

## Details

Each value shown is a hypothetical person with no observations, observed
at the times of `subject` and with its time dependent predictors. For a
time independent predictor, the person has that value of the predictor
and the others at zero. For a parameter that varies between persons, the
person's random effect for it is the given number of standard deviations
from the population mean, on the parameter's raw scale, where the random
effects are normal.

For a time independent predictor the uncertainty bands show the spread
of persons with that value of the predictor, including the differences
between persons that the random effects describe. For a parameter that
varies between persons they show the spread of that one person's values
about their expected trajectory.

Varying a parameter needs a fit with `intoverpop = 'laplace'`, the julia
default, and one level of random effects. The dynamics panels are drawn
for time independent predictors only.

[`ctPredictTIP`](https://cdriveraus.github.io/ctsem/reference/ctPredictTIP.md)
is this function for time independent predictors.

## See also

[`ctPredict`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md)
for the predictions of persons with observations, those in the data or
in new data.

## Examples

``` r
# \donttest{
if (isTRUE(ctJuliaStatus()$available)) {
# Persons one standard deviation either side of the population mean in each
# random effect, and at each quantile of the predictors.
p <- ctPredictVarying(ctsemtestfit, doDynamics = FALSE)
print(names(p$Process$Observed))
ctJuliaKill("session")
}
# }
```
