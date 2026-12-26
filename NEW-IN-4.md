# New in ctsem 4

Version 4 adds an estimation engine written in Julia, now the default,
and most new features build on it. Most code written for version 3 still
runs. The tables at the end list the changed defaults and the renamed
and removed functions.
[NEWS.md](https://cdriveraus.github.io/ctsem/NEWS.md) is the change log.

## Julia engine

``` r

ctJuliaInstall()   # once
fit <- ctFit(data, model)
```

[`ctJuliaInstall()`](https://cdriveraus.github.io/ctsem/reference/ctJuliaInstall.md)
sets up Julia and the engine, asking before each download. The first fit
after installing or updating ctsem takes 5 to 20 minutes longer while
the engine compiles.

- Fits are two to three times faster than with Stan, and use multiple
  cores (`cores`).
- New models need no compilation, so a nonlinear model starts fitting at
  once. With Stan, each new nonlinear model took minutes to compile.
- A saved fit can be summarised without Julia:
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`ctSummaryMatrices()`](https://cdriveraus.github.io/ctsem/reference/ctSummaryMatrices.md),
  [`ctDiscretePars()`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md),
  [`ctExtract()`](https://cdriveraus.github.io/ctsem/reference/ctExtract.md),
  [`ctModelLatex()`](https://cdriveraus.github.io/ctsem/reference/ctModelLatex.md)
  and
  [`ctNetwork()`](https://cdriveraus.github.io/ctsem/reference/ctNetwork.md)
  work on it. `ctsemtestfit` is an example fit.
- `backend = 'stan'` fits as ctsem 3 did. Where Julia is not available,
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  fits with Stan and
  [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  uses the generator of ctsem 3, each with a warning.

## Random effects

- Random effects are integrated with a Laplace approximation. Version 3
  carried them as extra states of the Kalman filter, which
  underestimates individual differences in the dynamics. In linear
  models, random intercepts are integrated exactly, and in a latent
  interaction all but one of the interacting effects are too.
  `intoverpop = 'augmented'` gives the old method, and
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  warns when that method meets nonlinear dynamics.
- Each fit checks the approximation and says if it affects the
  estimates, with a warning when they would move by a standard error or
  more. `ctFitUpdate(fit, refit = TRUE, intoverpop = 'variational')`
  then fits a more accurate approximation, `intoverpop = 'quadrature'`
  refines the fit further, and `ctFitUncertainty(fit, 'sample')` samples
  the full posterior instead.
- `intoverpop = 'variational'` (experimental) integrates the random
  effects with an approximation to each subject’s posterior that is
  fitted during the optimisation. Like a Laplace fit, it is checked
  afterwards, and `ctFitUncertainty(fit, intoverpop = 'quadrature')`
  refines it. It suits subjects with a few random effects each, and its
  cost grows quickly with more.
- Random effects can be at multiple nested levels, such as people within
  couples: `id = c('person', 'couple')`, with each parameter’s
  `indvarying` naming the levels it varies at. See the [multilevel
  vignette](https://cdriveraus.github.io/ctsem/articles/laplace-multilevel.html).
- `poprank`, `popunique` and `popblocks` give the random effects
  covariance fewer parameters when many parameters vary.

## Measurement models

Observed variables can be continuous, binary, ordinal, counts, censored
or a choice with its response time, in any mix, set for each variable
with `manifesttype`.

| `manifesttype` | type | also needed |
|----|----|----|
| 0 | continuous |  |
| 1 | binary | optional `ASYMPTOTES` for guessing and ceiling |
| 2 | ordinal | `ncategories`, optional `THRESHOLDS` to fix thresholds or share them across variables |
| 3 | count |  |
| 4 | censored | `censormin`, `censormax`, and optional `RESPONSE` for the width a recorded value stands for and the transform to the latent scale, a power or an estimated monotone shape |
| 5 | choice and response time (drift diffusion model) | optional `WIENER` for boundary, nondecision time, bias and the trial to trial ranges of the last two |

`TDrandom` (experimental) adds values that are drawn at each occasion
and not observed. A value is binary, with an estimated proportion, or
standard normal. A cell of the measurement model can read a value by its
name, so `MANIFESTVAR = 'sd + extra * outlier'` with
`TDrandom = list(name = 'outlier')` gives a proportion of occasions a
larger measurement error. A value can act on the processes as a time
dependent predictor does, so
`TDrandom = list(name = 'shock', TDPREDEFFECT = c(eta1 = 'jump'))` makes
the process jump at a proportion of occasions. A binary value can also
name variables of types 1 to 5 and what they are when it is 1: a uniform
density, for careless or contaminant responses, a single value, such as
the structural zeros of a zero inflated count, or the variable itself
with a shifted intercept or replaced cells. For example
`TDrandom = list(name = 'zero', manifest = 'y', density = 'point', at = 0)`,
or one draw for several items,
`TDrandom = list(name = 'careless', manifest = c('i1', 'i2', 'i3'), density = 'uniform')`.

Nonlinear measurement and dynamics are filtered more accurately than in
version 3. Dynamics that depend on the state are integrated with extra
steps between observations, added until more steps no longer change the
estimates. `nlcontrol = list(maxtimestep = Inf)` takes one step per
interval, and a number sets the longest step, as in version 3. A
measurement variance, threshold, asymptote or `WIENER` cell that depends
on the state is averaged over the state’s uncertainty at each
observation, with quadrature nodes added until more no longer change the
estimates. `nlcontrol = list(measurementnodes = 1)` evaluates it at the
predicted state, as in version 3. See the vignettes on [measurement
models](https://cdriveraus.github.io/ctsem/articles/measurement-models.html),
[item response
models](https://cdriveraus.github.io/ctsem/articles/irt-items.html) and
[ordinal or continuous
data](https://cdriveraus.github.io/ctsem/articles/ordinal-or-continuous.html).

[`ctPredict()`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md)
reports these variables on the scale of the observations, as the
probability of a 1, the expected category or the expected count. With
`linearPredictor = TRUE` it also gives each one’s linear predictor, and
the probability of each category of a binary or ordinal variable.

[`ctModelDDM()`](https://cdriveraus.github.io/ctsem/reference/ctModelDDM.md)
builds a drift diffusion model of choices and response times with the
drift as a latent process, constant or changing over the session, and
optionally variable nondecision times and starting points and
contaminant trials.
[`ctResiduals()`](https://cdriveraus.github.io/ctsem/reference/ctResiduals.md)
and
[`ctFitAdequacy()`](https://cdriveraus.github.io/ctsem/reference/ctFitAdequacy.md)
give each trial two residuals, one for the choice and one for the
response time given the choice.

## Covariates and weights

- Smooth effects of time independent covariates:
  `TIpredNames = ~ s(age) + sex`.
- A missing value of a time independent covariate is integrated with the
  subject’s random effects, which allows whether it is missing to depend
  on the subject’s data. Version 3 set it to an imputed value when
  optimizing: `optimcontrol = list(tipredMissing = 'impute')` does that.
- Subject weights, for population estimates from a sample that does not
  represent the population: `ctFit(..., weights = w)`. See the [sampling
  weights
  vignette](https://cdriveraus.github.io/ctsem/articles/sampling-weights.html).

## Uncertainty and sampling

- Standard errors come from the Hessian, as before, and each fit checks
  whether that approximation holds.
- [`ctFitUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md),
  which replaces
  [`ctOptimUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md),
  computes the uncertainty by other methods, such as a sandwich
  estimator, the bootstrap or importance sampling.
- `ctFit(sample = TRUE)`, or `ctFitUncertainty(fit, 'sample')` after a
  fit, samples the posterior until the effective sample size reaches its
  target. See the [uncertainty
  vignette](https://cdriveraus.github.io/ctsem/articles/uncertainty.html).
- `sample = TRUE` fits the model first and starts the chains there. This
  is recommended. `optimize = FALSE`, as in scripts from version 3,
  samples from the starting values with Stan’s warmup schedule.
- When sampling, ctsem checks whether the first draws are centred away
  from the estimate, which can mean the optimiser stopped at a local
  maximum. If optimising from there reaches a higher log posterior,
  `ctFit(sample = TRUE)` fits again from that point and
  `ctFitUncertainty(fit, 'sample')` gives a warning.
- If the approximation for the random effects would move an estimate by
  a standard error or more, sampling first fits the model again with
  `intoverpop = 'variational'` and starts there.
- The sampler is NUTS, run through a transformation of the parameters
  that it learns from its own draws. Random effects that the Kalman
  filter integrates exactly, such as random intercepts in a linear
  model, are integrated, and the others are sampled with the parameters.
- The sampler shortens its steps itself where they would lose accuracy,
  splitting a step into shorter ones inside a trajectory where needed
  (the WALNUTS algorithm), so divergent transitions are rare.
  [`summary()`](https://rdrr.io/r/base/summary.html) gives their share.
- `sampleControl = list(sampler = 'smc')` samples by sequential Monte
  Carlo, and `sampleControl = list(map = FALSE)` by NUTS without the
  learnt transformation.
- Where no random effects are sampled, most steps use a weighted subset
  of the subjects, which is faster with many subjects. The draws are
  exact.
- `ctFit(sample = TRUE, intoverstates = FALSE)` samples the latent
  states as well as the parameters, and the fit reports the posterior
  mean and standard deviation of each state.
- The median of the draws (the `50%` column) is the point value. For a
  single parameter of an optimised fit it is the estimate, without
  simulation noise. `ctSummaryMatrices(fit)$estimate` gives the matrices
  at the estimate.
- [`summary()`](https://rdrr.io/r/base/summary.html) prints the
  population values (`$popmeans`) as population-level parameters. For a
  parameter that varies between subjects, this is the value of a subject
  whose random effects are zero.
- [`ctCalcPerDraw()`](https://cdriveraus.github.io/ctsem/reference/ctCalcPerDraw.md)
  computes a quantity from the model’s matrices for each draw, such as
  an explained variance or an indirect effect, and gives its median and
  interval.

## Checking and improving models

| function | use |
|----|----|
| `ctReport(fit)` | run the main summaries, plots and checks, and save them to a folder |
| `ctIdentify(data, model)` | see which parameters the data can inform, before fitting |
| `ctScoreTest(fit)` | test whether the model is missing random effects, covariate effects or nonlinearity, without refitting ([vignette](https://cdriveraus.github.io/ctsem/articles/score-tests.html)) |
| `ctFitAdequacy(fit)` | test the model’s one-step-ahead predictions |
| `ctPostPredPlots(fit, by = ~ condition)` | compare data generated from the fit with the observed data, in each group of rows. For a drift diffusion model, `panels = 'QuantileProbability'` gives the quantile probability plot by condition |
| `ctModelImprove(fit)` | search for a better model step by step, guided by score tests |
| `ctModelImprove(fit, reduceOnly = TRUE)` | simplify the parts of a model the data do not identify: parameters the data do not determine, or a random effects covariance of too high a rank |
| `ctLOO(fit, method = 'psis')` | cross validation without refitting |
| `ctFitProfile(fit)` | profile likelihood |
| `ctFitFlatRetry(fit)` | fit again from the other end of the range of a parameter the fit left where the data say little about it, and keep the better fit |
| [`anova()`](https://rdrr.io/r/stats/anova.html), [`coef()`](https://rdrr.io/r/stats/coef.html), [`vcov()`](https://rdrr.io/r/stats/vcov.html), [`logLik()`](https://rdrr.io/r/stats/logLik.html), [`residuals()`](https://rdrr.io/r/stats/residuals.html) | the standard R generics |

[`ctModelHigherOrder()`](https://cdriveraus.github.io/ctsem/reference/ctModelHigherOrder.md),
[`ctModelSlowComponent()`](https://cdriveraus.github.io/ctsem/reference/ctModelSlowComponent.md),
[`ctModelPeriodicComponent()`](https://cdriveraus.github.io/ctsem/reference/ctModelPeriodicComponent.md)
and
[`ctModelUniqueProcess()`](https://cdriveraus.github.io/ctsem/reference/ctModelUniqueProcess.md)
extend a model with second order dynamics, a slow process, a cycle, or a
process specific to one indicator.
[`ctModelLatentLevel()`](https://cdriveraus.github.io/ctsem/reference/ctModelLatentLevel.md)
moves subjects’ levels from the indicators to the latent processes, and
[`ctModelImproveProposals()`](https://cdriveraus.github.io/ctsem/reference/ctModelImproveProposals.md)
lists the changes
[`ctModelImprove()`](https://cdriveraus.github.io/ctsem/reference/ctModelImprove.md)
would try.
[`ctFitObjective()`](https://cdriveraus.github.io/ctsem/reference/ctFitObjective.md)
gives a fit’s objective and gradient at any parameter values.

## Plots

[`ctNetwork()`](https://cdriveraus.github.io/ctsem/reference/ctNetwork.md)
computes temporal and contemporaneous networks, with a 95% interval for
each edge, and draws them with `plot = TRUE`,
[`ctPhasePortrait()`](https://cdriveraus.github.io/ctsem/reference/ctPhasePortrait.md)
a phase portrait, and
[`ctStateDependencePlot()`](https://cdriveraus.github.io/ctsem/reference/ctStateDependencePlot.md)
how a nonlinear model’s parameters change with the state.
[`ctVarianceDecomposition()`](https://cdriveraus.github.io/ctsem/reference/ctVarianceDecomposition.md)
splits variance into between subject, process and measurement parts and
gives intraclass correlations, each with a 95% interval from the fit’s
parameter draws, and `plot(fit, types = 'trace')` shows the path of the
optimiser or sampler.
[`ctPredictVarying()`](https://cdriveraus.github.io/ctsem/reference/ctPredictVarying.md)
plots the expected trajectories of persons whose random effects are one
standard deviation either side of the mean, or at other chosen values,
and of persons with chosen values of a time independent predictor, as
[`ctPredictTIP()`](https://cdriveraus.github.io/ctsem/reference/ctPredictTIP.md)
does.

## Model specification

- A model can be written in lavaan, Mplus or brms style syntax with
  `ctModel(syntax = )`, and
  [`ctModelSyntax()`](https://cdriveraus.github.io/ctsem/reference/ctModelSyntax.md)
  translates between them
  ([vignette](https://cdriveraus.github.io/ctsem/articles/model-syntax.html)).
- Parameter options can be named, as in
  `'cint, indvarying=TRUE, tipreds=c(age)'`.
  [`ctPar()`](https://cdriveraus.github.io/ctsem/reference/ctPar.md)
  writes these, and
  [`ctCov()`](https://cdriveraus.github.io/ctsem/reference/ctCov.md)
  writes covariance matrices.
- Covariance matrices use a new parameterisation (a matrix logarithm),
  so their off-diagonal parameters are not correlations.
  [`summary()`](https://rdrr.io/r/base/summary.html) reports the
  correlation matrices (`DIFFUSIONcor`, `T0cor`, `MANIFESTcor`). An
  off-diagonal parameter fixed to zero gives a covariance of zero, but
  an estimate near zero does not show a covariance near zero with three
  or more variables. Read covariances and correlations from the reported
  matrices, not from the parameters.
- `s()` in a cell is a smooth function of a latent state or time
  dependent predictor, with its smoothness estimated from the data. For
  example `CINT = 's(eta1)'` beside a linear drift lets a process change
  at a rate that depends on its level in any smooth way.
  `s(x, name = 'f')` in several cells is one function,
  `ds(x, name = 'f')` its slope, and `s(x, monotone = TRUE)` a function
  that only rises or only falls.
- [`ctModelLatex()`](https://cdriveraus.github.io/ctsem/reference/ctModelLatex.md)
  writes the equations of any model, including the distribution and
  transforms of the parameters that vary between subjects, and the
  observation model of each kind of indicator. Given a fit, it shows the
  diffusion, initial and measurement error covariance matrices. Use
  `covariances = FALSE` for the standard deviations and correlation
  parameters instead.
- [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  simulates data from any model, including random effects and
  non-Gaussian indicators. Set the random effects with
  `values = list(popmeans = c(mm = 2), popsd = c(mm = 0.5, cint = 1), rawpopcorr = c(mm__cint = 0.3))`.
- [`ctPower()`](https://cdriveraus.github.io/ctsem/reference/ctPower.md)
  compares study designs by simulation: bias, interval coverage and
  power for chosen parameters or quantities computed from them. Given a
  fit, `ctPower(fit)` runs it on the design of the fit’s data, at the
  fitted values.

## Changed defaults

|  | ctsem 3.11 | ctsem 4 | for the old behaviour |
|----|----|----|----|
| backend | Stan | Julia | `backend = 'stan'` |
| random effects when optimising | Kalman filter states | Laplace approximation | `intoverpop = 'augmented'` |
| covariance parameterisation | `'rawcorr'` | matrix logarithm | `model$covmattransform <- 'rawcorr'` |
| `cores` in [`ctFitUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md), [`ctFitCheckCov()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md), [`ctKalmanArray()`](https://cdriveraus.github.io/ctsem/reference/ctKalmanArray.md) | 1 | `getOption('mc.cores', 2)` | `cores = 1` |
| `cores` when sampling | one per chain | `getOption('mc.cores', 2)` | `cores = 'maxneeded'` |
| priors when sampling | none | normal(0,1) on every raw parameter | `priors = FALSE` |
| time independent predictor effects | on every free parameter | on the parameters whose cells name them | `tipredDefault = TRUE` |
| integration steps for nonlinear dynamics | one per observation interval | chosen per interval | `nlcontrol = list(maxtimestep = Inf)` |
| measurement variance or thresholds that depend on the state | evaluated at the predicted state | averaged over the state | `nlcontrol = list(measurementnodes = 1)` |
| [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md) | every subject at the stated values | random and covariate effects included, from the model as [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) reads it | `backend = 'r'` |
| ACF plots | quantile regression | weighted spline | `method = 'quantile'` |
| subjects in [`ctDiscretePars()`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md), [`ctPredictTIP()`](https://cdriveraus.github.io/ctsem/reference/ctPredictTIP.md), [`ctExtract()`](https://cdriveraus.github.io/ctsem/reference/ctExtract.md), [`ctKalmanArray()`](https://cdriveraus.github.io/ctsem/reference/ctKalmanArray.md) | by position | by id | `realid = FALSE` |
| [`summary()`](https://rdrr.io/r/base/summary.html) values | rounded to 3 decimal places | unrounded, printed to 4 significant digits | `round(summary(fit)$popmeans, 3)` |
| Residual covariance in [`summary()`](https://rdrr.io/r/base/summary.html) | always reported | left out where it is slow to compute | `summary(fit, residualcov = TRUE)` |
| one subject, initial sd of a latent measured without measurement error | 0.001 | a hundredth of the variable’s sd | `T0VAR` set in the model |

Fits saved with ctsem 3 work with the functions of version 4. A fit
saved with ctsem 3 and passed to
[`ctFitUpdate()`](https://cdriveraus.github.io/ctsem/reference/ctFitUpdate.md)
is refitted with Stan.

## Renamed and removed

| old | new |
|----|----|
| [`ctOptimUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md) | [`ctFitUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md) (old name still works) |
| [`ctFitCovCheck()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md) | [`ctFitCheckCov()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md) (old name still works) |
| `ctstantestdat` | `ctsemtestdat` (old name still works) |
| [`ctGenerateFromPriors()`](https://cdriveraus.github.io/ctsem/reference/ctGenerateFromPriors.md) | `ctGenerate(fromPriors = TRUE)` |
| [`ctModelCoverage_check()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md) | `ctPower(fit)` |
| [`ctCheckFit()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md) | [`ctPostPredPlots()`](https://cdriveraus.github.io/ctsem/reference/ctPostPredPlots.md) and [`ctFitCheckCov()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md) |
| [`ctFitUpdateModel()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md), [`ctStanUpdModel()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md) | [`ctFitUpdate()`](https://cdriveraus.github.io/ctsem/reference/ctFitUpdate.md) |
| `ctGenerate(n.subjects = )` | `ctGenerate(n = )` |
| `ctDiscretePars(observational = )` | `impulseType = 'observed'` or `'unit'` |
| `ctFit(iter = , chains = , control = )` | `sampleControl` |
| `uncertainty = 'surrogate'` | `'checked'` |
| `ctFit(vb = TRUE)` | removed |
| [`ctEmpiricalBayesFit()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md) | [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) with random effects, and [`ctSubjectPars()`](https://cdriveraus.github.io/ctsem/reference/ctSubjectPars.md) for each subject’s estimates |
| [`ctFitAddSamples()`](https://cdriveraus.github.io/ctsem/reference/ctFitAddSamples.md), [`ctAddSamples()`](https://cdriveraus.github.io/ctsem/reference/ctFitAddSamples.md) | `ctFitUncertainty(fit, 'redraw', finishsamples = n)` (deprecated) |
| [`ctPlotArray()`](https://cdriveraus.github.io/ctsem/reference/ctPlotArray.md) | `ctTIpredEffects(plot = TRUE)` (deprecated) |
| [`ctPoly()`](https://cdriveraus.github.io/ctsem/reference/ctPoly.md), [`sdpcor2cov()`](https://cdriveraus.github.io/ctsem/reference/sdpcor2cov.md), [`stanWplot()`](https://cdriveraus.github.io/ctsem/reference/stanWplot.md), [`test_isclose()`](https://cdriveraus.github.io/ctsem/reference/test_isclose.md) | deprecated |
| `ctDocs()` | removed. The manual is linked from <https://github.com/cdriveraus/ctsem> |
| `ctRawParnames()`, `ctStanParnames()`, `ctWideNames()`, `stan_reinitsf()`, `stan_unconstrainsamples()`, `standatact_specificsubjects()` | no longer exported |

## Later 4.x releases

Nothing yet.
