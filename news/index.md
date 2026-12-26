# Changelog

## ctsem 4.0.0

*21/12/2026*

A major release.
[`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) now
uses an estimation engine written in Julia, which most of the new
features need.
[`ctJuliaInstall()`](https://cdriveraus.github.io/ctsem/reference/ctJuliaInstall.md)
installs it. Use `backend='stan'` for the previous engine, which
[`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) also
uses, with a warning, where Julia is not available. Most code written
for version 3 still runs, and fits saved by 3.11 work with the functions
of this version. For examples see [New in ctsem
4](https://github.com/cdriveraus/ctsem/blob/master/NEW-IN-4.md).

### New features

- Faster fits that use multiple cores. Nonlinear models no longer need
  compiling.
- Nested grouping levels, such as `id=c('person','couple')`. Each
  parameter’s `indvarying` names the levels it varies at.
- More accurate integration of random effects, for models where the
  default approximation is not accurate enough:
  `ctFitUncertainty(fit, intoverpop='quadrature')`, or
  `intoverpop='variational'` in
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  (experimental).
- `poprank`, `popunique` and `popblocks` in
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  give the random effects covariance fewer parameters when many
  parameters vary.
- Ordinal, count and censored indicators, and lower and upper asymptotes
  for binary indicators.
- Drift diffusion models of choices and response times, with
  [`ctModelDDM()`](https://cdriveraus.github.io/ctsem/reference/ctModelDDM.md).
- `TDrandom` in
  [`ctModel()`](https://cdriveraus.github.io/ctsem/reference/ctModel.md)
  (experimental), for outlying measurements, careless responses, zero
  inflation or jumps in the processes.
- `ctFit(sample=TRUE)`, or `ctFitUncertainty(fit, 'sample')` after a
  fit, samples the posterior until the target effective sample size is
  reached.
- `ctFitUncertainty(fit, 'checked')` checks the normal approximation
  behind the standard errors, and uses importance sampling where it does
  not hold.
- Smooth effects of time independent predictors, such as
  `TIpredNames = ~ s(age) + sex`, and smooth functions of latent states
  and time dependent predictors, such as `CINT='s(eta1)'`.
- Sampling weights for subjects, with `ctFit(weights=)`.
- `ctFit(stationary=TRUE)` works again.
- `ctModel(syntax=)` creates a model from lavaan, Mplus or brms style
  syntax, and
  [`ctModelSyntax()`](https://cdriveraus.github.io/ctsem/reference/ctModelSyntax.md)
  translates between them.
- Parameter options can be named, as in
  `'mm, indvarying=TRUE, sdscale=0.5'`.
  [`ctPar()`](https://cdriveraus.github.io/ctsem/reference/ctPar.md)
  writes these, and
  [`ctCov()`](https://cdriveraus.github.io/ctsem/reference/ctCov.md)
  writes covariance matrices.
- [`ctModelSlowComponent()`](https://cdriveraus.github.io/ctsem/reference/ctModelSlowComponent.md),
  [`ctModelPeriodicComponent()`](https://cdriveraus.github.io/ctsem/reference/ctModelPeriodicComponent.md),
  [`ctModelUniqueProcess()`](https://cdriveraus.github.io/ctsem/reference/ctModelUniqueProcess.md)
  and
  [`ctModelLatentLevel()`](https://cdriveraus.github.io/ctsem/reference/ctModelLatentLevel.md)
  extend a model with slow processes, cycles, processes specific to one
  indicator, and subject levels on the latent processes.
- [`ctReport()`](https://cdriveraus.github.io/ctsem/reference/ctReport.md)
  saves the main summaries, plots and checks of a fit to a folder.
- [`ctIdentify()`](https://cdriveraus.github.io/ctsem/reference/ctIdentify.md)
  and
  [`ctFitProfile()`](https://cdriveraus.github.io/ctsem/reference/ctFitProfile.md)
  check which parameters the data can inform.
- [`ctFitAdequacy()`](https://cdriveraus.github.io/ctsem/reference/ctFitAdequacy.md)
  tests a model’s predictions,
  [`ctScoreTest()`](https://cdriveraus.github.io/ctsem/reference/ctScoreTest.md)
  tests for missing random effects, covariate effects and nonlinearity
  without refitting, and
  [`ctModelImprove()`](https://cdriveraus.github.io/ctsem/reference/ctModelImprove.md)
  searches for a better model.
- [`ctPower()`](https://cdriveraus.github.io/ctsem/reference/ctPower.md)
  compares study designs by simulation.
- [`ctCalcPerDraw()`](https://cdriveraus.github.io/ctsem/reference/ctCalcPerDraw.md)
  computes a quantity from a fit’s matrices, such as an indirect effect,
  with an interval.
- New summaries and plots:
  [`ctNetwork()`](https://cdriveraus.github.io/ctsem/reference/ctNetwork.md),
  [`ctPhasePortrait()`](https://cdriveraus.github.io/ctsem/reference/ctPhasePortrait.md),
  [`ctStateDependencePlot()`](https://cdriveraus.github.io/ctsem/reference/ctStateDependencePlot.md),
  [`ctVarianceDecomposition()`](https://cdriveraus.github.io/ctsem/reference/ctVarianceDecomposition.md)
  and
  [`ctPredictVarying()`](https://cdriveraus.github.io/ctsem/reference/ctPredictVarying.md).
- [`ctPostPredPlots()`](https://cdriveraus.github.io/ctsem/reference/ctPostPredPlots.md)
  has new panels for the mean trajectory and the lagged covariance, and
  it and
  [`ctFitCheckCov()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
  can split by group.
- `ctLOO(method='psis')` cross-validates without refitting.
- [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  generates data with random effects, nonlinear dynamics and
  non-Gaussian indicators, at parameter values given with `values=`.
  Random effect sds and correlations are set as in
  `values=list(popsd=c(mm=0.5, cint=1), rawpopcorr=c(mm__cint=0.3))`.
- [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) work on fits.

### Changed defaults

- Random effects are integrated with a Laplace approximation when
  optimising, and each fit checks the approximation. Use
  `intoverpop='augmented'` for the previous method.
- Covariance matrices are parameterised by a matrix logarithm, so
  off-diagonal parameters are not correlations.
  [`summary()`](https://rdrr.io/r/base/summary.html) reports the
  correlation matrices. Use `model$covmattransform='rawcorr'` for the
  previous parameterisation, with off-diagonal parameters now reported
  before their transform to (-1, 1).
- Time independent predictors affect only the parameters whose cells
  name them. Use `tipredDefault=TRUE` in
  [`ctModel()`](https://cdriveraus.github.io/ctsem/reference/ctModel.md)
  for effects on every free parameter, as before.
- Missing values of time independent predictors are integrated with the
  random effects when optimising. Use
  `optimcontrol=list(tipredMissing='impute')` to impute them, as before.
- Nonlinear dynamics use as many integration steps between observations
  as they need. Use `nlcontrol=list(maxtimestep=Inf)` for one step, as
  before.
- A measurement variance or threshold that depends on a latent state is
  averaged over the state’s uncertainty. Use
  `nlcontrol=list(measurementnodes=1)` to evaluate it at the predicted
  state, as before.
- Sampling uses a normal(0,1) prior on every raw parameter. Use
  `priors=FALSE` for the previous behaviour.
- Functions use `getOption('mc.cores', 2)` cores by default. Sampling
  used one core per chain before (`cores='maxneeded'`), and
  [`ctOptimUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md),
  [`ctFitCovCheck()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
  and
  [`ctKalmanArray()`](https://cdriveraus.github.io/ctsem/reference/ctKalmanArray.md)
  used one (`cores=1`).
- [`summary()`](https://rdrr.io/r/base/summary.html) returns unrounded
  values and prints them to 4 significant digits. Use
  `round(summary(fit)$popmeans, 3)` for the previous values.
- [`summary()`](https://rdrr.io/r/base/summary.html) leaves out the
  residual covariance where it is slow to compute. Use
  `summary(fit, residualcov=TRUE)` to include it.
- [`ctDiscretePars()`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md),
  [`ctPredictTIP()`](https://cdriveraus.github.io/ctsem/reference/ctPredictTIP.md),
  [`ctExtract()`](https://cdriveraus.github.io/ctsem/reference/ctExtract.md)
  and
  [`ctKalmanArray()`](https://cdriveraus.github.io/ctsem/reference/ctKalmanArray.md)
  select subjects by their ids in the data. Use `realid=FALSE` to select
  by position, as before.
- [`ctDiscretePars()`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md)
  linearises state dependent dynamics with the Jacobian of the drift,
  which can differ from the DRIFT matrix.
- With one subject, free initial sds of latents measured without error
  are fixed to a hundredth of the variable’s sd. They were fixed to
  0.001, which made standard errors unreliable. Set `T0VAR` in the model
  to change this.
- A parameter used in cells with different default transforms, such as a
  DRIFT diagonal and an off-diagonal, gives an error. Each cell
  transformed it differently before.
- [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  uses a new generator, `backend='julia'`. It generates from the model
  as [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  reads it, with random effects and covariate effects, and free
  parameters at the centre of their priors. Use `backend='r'` for the
  previous generator.
- ACF plots use a weighted spline. Use `method='quantile'` for the
  previous plot.
- [`ctModelLatex()`](https://cdriveraus.github.io/ctsem/reference/ctModelLatex.md)
  shows a fit’s covariance matrices. Use `covariances=FALSE` for
  standard deviations and correlation parameters, as before.

### Renamed and removed

- [`ctOptimUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md)
  is now
  [`ctFitUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md),
  [`ctFitCovCheck()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
  is
  [`ctFitCheckCov()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md),
  and the data set `ctstantestdat` is `ctsemtestdat`. The old names
  still work.
- Deprecated arguments: `iter`, `chains` and `control` of
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  (use `sampleControl`), `n.subjects` of
  [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  (use `n`) and `observational` of
  [`ctDiscretePars()`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md)
  (use `impulseType`).
- Deprecated functions:
  [`ctGenerateFromPriors()`](https://cdriveraus.github.io/ctsem/reference/ctGenerateFromPriors.md)
  (use `ctGenerate(fromPriors=TRUE)`),
  [`ctFitAddSamples()`](https://cdriveraus.github.io/ctsem/reference/ctFitAddSamples.md)
  (use `ctFitUncertainty(fit, 'redraw')`),
  [`ctPlotArray()`](https://cdriveraus.github.io/ctsem/reference/ctPlotArray.md)
  (use `ctTIpredEffects(plot=TRUE)`),
  [`ctPoly()`](https://cdriveraus.github.io/ctsem/reference/ctPoly.md),
  [`sdpcor2cov()`](https://cdriveraus.github.io/ctsem/reference/sdpcor2cov.md),
  [`stanWplot()`](https://cdriveraus.github.io/ctsem/reference/stanWplot.md)
  and
  [`test_isclose()`](https://cdriveraus.github.io/ctsem/reference/test_isclose.md).
- Removed functions:
  [`ctCheckFit()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md)
  (use
  [`ctPostPredPlots()`](https://cdriveraus.github.io/ctsem/reference/ctPostPredPlots.md)
  and
  [`ctFitCheckCov()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)),
  [`ctModelCoverage_check()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md)
  (use `ctPower(fit)`),
  [`ctFitUpdateModel()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md)
  and
  [`ctStanUpdModel()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md)
  (use
  [`ctFitUpdate()`](https://cdriveraus.github.io/ctsem/reference/ctFitUpdate.md)),
  [`ctEmpiricalBayesFit()`](https://cdriveraus.github.io/ctsem/reference/ctsem-defunct.md)
  (use
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  with random effects) and `ctDocs()`.
- Removed options: `ctFit(vb=TRUE)` and `uncertainty='surrogate'` (use
  `'checked'`).
- No longer exported: `ctRawParnames()`, `ctStanParnames()`,
  `ctWideNames()`, `stan_reinitsf()`, `stan_unconstrainsamples()` and
  `standatact_specificsubjects()`.

### Bug fixes

- Models where DIFFUSION differed between subjects and DRIFT did not
  could use the previous subject’s diffusion.
- In nonlinear models, a cell using
  [`min()`](https://rdrr.io/r/base/Extremes.html) or
  [`max()`](https://rdrr.io/r/base/Extremes.html) of a state was
  linearised as if it did not depend on that state.
- A time independent predictor effect fixed to a value, such as
  `age=0.5`, was ignored. It is now used, or gives an error with
  `backend='stan'`.
- Data values that do not read as numbers were treated as missing.
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) now
  stops and names them.
- Standard errors of parameters the data do not identify came from
  rounding error, and could inflate those of other parameters. Such
  parameters are now reported as unidentified.
- With `cores > 1`,
  [`ctPredict()`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`ctGenerateFromPriors()`](https://cdriveraus.github.io/ctsem/reference/ctGenerateFromPriors.md)
  could stop with an error or return draws out of order.
- An integer `removeObs` in
  [`ctPredict()`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md)
  counted rows without observations, and counted across subjects. It now
  counts each subject’s observed occasions.
- [`ctChisqTest()`](https://cdriveraus.github.io/ctsem/reference/ctChisqTest.md)
  compared log posteriors for fits with priors. It now compares log
  likelihoods.
- [`ctLOO()`](https://cdriveraus.github.io/ctsem/reference/ctLOO.md)
  failed with version 0.3.0 of the mize package, and for models with
  time independent predictors.
- [`ctACF()`](https://cdriveraus.github.io/ctsem/reference/ctACF.md) and
  [`ctACFresiduals()`](https://cdriveraus.github.io/ctsem/reference/ctACFresiduals.md)
  dropped lag 0 from cross correlations, and could show large spurious
  correlations when observation times were not multiples of the time
  step.
- [`ctDiscretePars()`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md)
  mislabelled subjects given out of ascending order.
- [`ctPredictTIP()`](https://cdriveraus.github.io/ctsem/reference/ctPredictTIP.md)
  mislabelled curves in its dynamics panels when moderator values were
  negative, or with several predictors.
- [`ctIntervalise()`](https://cdriveraus.github.io/ctsem/reference/ctIntervalise.md)
  moved values to the wrong variable and occasion when columns were not
  in ctsem’s order.
- [`ctGenerate()`](https://cdriveraus.github.io/ctsem/reference/ctGenerate.md)
  failed for models with a DRIFT diagonal of 0, such as a linear trend,
  and for models with predictors. For discrete time models it treated
  DRIFT as continuous time.
- Installing from source failed with RcppEigen 0.5 and AVX instructions.

## ctsem 3.11.1

CRAN release: 2026-07-13

*13/7/2026*

- [`ctKalman()`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md)
  is renamed
  [`ctPredict()`](https://cdriveraus.github.io/ctsem/reference/ctPredict.md)
  and
  [`ctAddSamples()`](https://cdriveraus.github.io/ctsem/reference/ctFitAddSamples.md)
  is renamed
  [`ctFitAddSamples()`](https://cdriveraus.github.io/ctsem/reference/ctFitAddSamples.md).
  The old names still work.
- [`ctModelLatex()`](https://cdriveraus.github.io/ctsem/reference/ctModelLatex.md)
  writes the observation model of binary indicators.
- Fixed: an error in the Hessian of optimized fits, introduced in
  3.11.0.
- Fixed:
  [`ctFitCovCheck()`](https://cdriveraus.github.io/ctsem/reference/ctFitCheckCov.md)
  computed lagged correlations over all occasions together. They are now
  computed across subjects at each occasion and averaged.

## ctsem 3.11.0

CRAN release: 2026-06-30

*29/6/2026*

- Function names have been simplified to remove Stan-specific wording
  from the main user-facing API. Use
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
  rather than
  [`ctStanFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md),
  and the new non-`Stan` helper names such as
  [`ctGenerateFromPriors()`](https://cdriveraus.github.io/ctsem/reference/ctGenerateFromPriors.md),
  [`ctGenerateFromFit()`](https://cdriveraus.github.io/ctsem/reference/ctGenerateFromFit.md),
  [`ctPlotPosterior()`](https://cdriveraus.github.io/ctsem/reference/ctPlotPosterior.md),
  [`ctPostPredict()`](https://cdriveraus.github.io/ctsem/reference/ctPostPredict.md),
  [`ctSubjectPars()`](https://cdriveraus.github.io/ctsem/reference/ctSubjectPars.md),
  [`ctTIpredEffects()`](https://cdriveraus.github.io/ctsem/reference/ctTIpredEffects.md),
  and
  [`ctSummaryMatrices()`](https://cdriveraus.github.io/ctsem/reference/ctSummaryMatrices.md).
  The old names remain as compatibility aliases for existing code. See
  the ctsem GitHub repository for further details:
  <https://github.com/cdriveraus/ctsem>.
- [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) now
  uses `model` as the model argument name. The old `ctstanmodel`
  argument is deprecated but still accepted for existing scripts.
- Modern fitting workflows should generally use `ctModel(type='ct')` or
  `ctModel(type='dt')` followed by
  [`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md).
  `ctModel(type='omx')` objects are retained primarily for data
  generation and legacy workflows; convert them with
  [`ctModelConvertOMX()`](https://cdriveraus.github.io/ctsem/reference/ctModelConvertOMX.md)
  before fitting in the modern ctsem format.
- System matrices can be directly edited in the model object `$matrices`
  subobject, this will automatically update the data.frame containing
  full specification under `$pars` and vice-versa.
- `ctEmpiricalBayesFit` is a new function that fits single subjects
  under the specified model, computes an empirical prior from those
  fits, then re-fits the subjects with that prior.
- Optimized-fit uncertainty can be refreshed with
  [`ctOptimUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md),
  including Hessian, local surrogate, one-step bootstrap, full refit
  bootstrap, sandwich, and outer product of gradient approximations.

## ctsem 3.10.4

CRAN release: 2025-06-30

*27/6/2025*

- Fixed bug in initial optimizer stages for nonlinear models requiring
  compilation.

## ctsem 3.10.3

CRAN release: 2025-06-21

*18/6/2025* - Major improvements to importance sampling. - Include
ctFitCovCheck function for checking empirical vs model implied
covariance over time. - Reduce parallel compute init overhead - Minor
bug fixes to ctKalman - refactor stanoptimis, changes to carefulfit
logic, remove DEoptim option.

## ctsem 3.10.2

CRAN release: 2025-01-13

*9/1/2025* - Stochastic optimizer improvements - Bootstrap uncertainty
improvements – when fitting, use argument
optimcontrol=list(uncertainty=‘bootstrap’)

## ctsem 3.10.1

CRAN release: 2024-08-19

*12/8/2024* - Fix bug introduced in 3.10.0 where certain combinations of
Gaussian and binary variables cause convergence difficulties and invalid
results. - Revert unconstrained correlation change introduced in 3.10.0,
it was more difficult to fit in some cases. - Detect duplicated T0MEANS
parameters and propose alternative approach. - Add ctPredictTIP function
for examining and plotting differences due to time independent
predictors.

## ctsem 3.10.0

CRAN release: 2024-05-09

*10/05/2024* - Fix bug when computing Jacobian of certain nonlinear
models. - Modify unconstrained correlation approach for better
optimization / uncertainty quantification and clearer interpretation. -
Add ctACF function for plotting approximate continuous time auto and
cross correlations. - Bug fixes to ctKalman plots, were occasionally
confused re subject ID. - Include experimental / imperfect approach to
ordinal data.

## ctsem 3.9.1

CRAN release: 2023-10-30

*30/10/2023* - Fix bug in ctKalman - was dropping certain subjects
resulting in no plots / output. - Fix fatal (i.e, erroring out) bug in
certain nonlinear parameter specifications. - Allow direct references to
time dependent predictors in nonlinear specifications - now measurement
model can easily depend on time varying covariates. - Update array
syntax internally to rstan 2.26+ approach – completely this time…

## ctsem 3.9.0

CRAN release: 2023-09-14

*14/9/2023* - Add progress reports for stochastic optimizer and
Hessian. - Add small noise to improve sampling performance when
`inits='optimize'`. - Include ctACF and ctACFresiduafunction for
approximate continuous time auto-correlations. - Update array syntax
internally to rstan 2.26+ approach. - Improved stochastic optimizer.

## ctsem 3.8.1

CRAN release: 2023-09-05

*20/8/2023* - Correct bug in nonlinear formulations when the same state
is referenced for multiple nonlinearities. - Correct unnecessary memory
usage when computing Hessian with multiple cores. - Improve stochastic
subsampling first pass optimizer. - Simplify discrete time model
computations internally. - Performance gains and reduced memory usage
via usage of matrix exponential subsets and automatic computation of
dynamic error indices.

## ctsem 3.7.6

CRAN release: 2023-03-26

*20/6/2023* - Deprecate `nopriors` argument to `ctStanFit`, allow
`priors` argument - Allow `inits='optimize'` argument to `ctStanFit`, to
speed up sampling approach - Allow integer values for `removeObs`
argument to `ctKalman`, for N step ahead predictions - Allow
`sameInitialTimes` argument to `ctStanFit`, to generate empty
observations at earliest observation time, ensuring comparability of
times at T0MEANS

## ctsem 3.7.6

CRAN release: 2023-03-26

*24/3/2023* - Fix compile error for some higher dimensional non-linear
models - Fix NaN gradient error for certain non-linear measurement error
models - Use Rstantools for compile specification to ensure future
compatibility - Allow standardized error output from `ctKalman`

## ctsem 3.7.0

*1/7/2022* - Fix some plotting features, speed up random effects a
little

## ctsem 3.6.0

CRAN release: 2022-03-10

*9/3/2022* - Fix: Random effects standard deviations were mis-estimated
for time-dependent predictor effects and diffusion parameters when
fitting with optimization

## ctsem 3.5.5

CRAN release: 2022-02-16

*6/12/2021* - Some edge case optimizer problems resolved - Bug fix in
discrete time plots when `observational=TRUE`. Correlations were
unnecessarily squared previously

## ctsem 3.5.4

CRAN release: 2021-07-23

*22/7/2021* - Improved automatic imputation of time-independent
predictors, fixed bug where too many imputed values were set to zero.
Care still recommended if relying on automatic imputation though!

## ctsem 3.5.3

CRAN release: 2021-06-17

*16/6/2021* - Fixed bug in output of `$rawpopcorr` introduced in 3.4.3.
Correlations displayed incorrectly, other parameters unaffected -
Modified correlation approach to ensure monotonicity in high dims

## ctsem 3.5.0

CRAN release: 2021-06-01

*31/5/2021* - Added `ctFitMultiModel` function to simplify processing of
multiple models - Added `ctChisqTest` function for simplified likelihood
ratio tests between models - Added subsampling optimization for first
pass, faster for larger models/data

## ctsem 3.4.3

CRAN release: 2021-04-27

*21/4/2021* - Changed optimization scheme, first BFGS, then stochastic
gradient descent - Fixed `ctStanTIpredEffects` function, much faster -
Altered correlation matrix approach - better optimization/sampling
behavior, priors can differ by index though

## ctsem 3.4.2

CRAN release: 2021-02-24

*10/2/2021* - `ctStanDiscretePars` temporal dependence plots work for
discrete time also - Fix: In certain circumstances with covariate
effects on duplicated parameters, the effects may not have been
completely applied in the last few releases - Other small bug fixes and
efficiency improvements

## ctsem 3.4

*4/12/2020* - `ctLOO` function for leave one out/k-fold
cross-validation - `ctCheckFit` function dramatically improved for
visual model diagnostics - Fixes to a range of edge cases when
specifying more complex nonlinearities - `ctStanDiscretePars` has
improved plotting options - `ctStanFitUpdate` function can be used to
attempt to update a saved `ctStanFit` object to the current version of
ctsem - `ctSaturatedCov` function for estimating a form of saturated
model as a reference. Still a bit developmental. - General robustness /
efficiency improvements.

## ctsem 3.3.8

CRAN release: 2020-07-16

*10/7/2020* - Stationarity,subject specific parameter output, and linear
system estimation removed (uses nonlinear in all cases, a bit slower) to
try satisfy CRAN compile time checks.

## ctsem 3.3.2

*20/6/2020* - ctLOO function to compute leave k out entropy estimates
for model comparison / validation. - Optimizer parallelisation for
single subject models - ctStanFitUpdate function to use saved fit
objects created in earlier versions of ctsem. - Multiple core memory
usage reductions.

## ctsem 3.2.1

CRAN release: 2020-04-26

*26/4/2020* - Minor updates to suit rstan 2.2.3 - Higher dim Hessian
really really fixed…

## ctsem 3.2.0

CRAN release: 2020-04-21

*18/4/2020* - Change to defaults of ctStanFit – optimization without
priors is new default. - Optimization with binary variables much
improved – specify using: `mymodel$manifesttype <- c(1,0,1)` for 3
manifest variables, 1st and last binary and second continuous. -
Improved latex output for models and fits using ctModelLatex. - Hessian
estimation in higher dimensions fixed, again. - Experimental automatic
covariate (tipred) detection – set `mymodel$TIpredAuto <- 1L` to try
it. - Minor plotting / other fixes

## ctsem 3.1.1

CRAN release: 2020-02-10

*10/2/2020* - Reverted to non sequential measurement update introduced
in 3.1.0 - Further hessian estimation fixes - Stochastic optimizer
further improved

## ctsem 3.1.0

CRAN release: 2020-01-27

*21/01/2020* - Fixed Hessian estimation sensitivity introduced last
release. - ctStanKalman has option to return subject specific
estimates. - Various performance improvements – stochastic optimizer
very effective with many parameters. - Fix rounding, off by one issue
when using timestep argument for nonlinear dynamics.

## ctsem 3.0.9

CRAN release: 2019-12-18

*10/12/2019* - ctStanGenerate function – generate from a ctstanmodel and
prior distribution. - Parallel optimization improvements – memory usage
halved, more cores nearly always useful. - Missing time independent
predictors single imputed when optimizing. - ctModelHigherOrder function
to easily add higher order structure to specified model. E.g. slow
changing trends / oscillations. - various minor output / efficiency /
estimation robustness improvements.

## ctsem 3.0.8

CRAN release: 2019-11-07

*30/10/2019* - ctStanFit bug fix: MANIFESTVAR wrongly reported as the
sqrt - ctFit bug fix: Std errors of covariances were too wide when
transformedParams=TRUE - TI predictor effects can be specified as the
5th element of parameter string in ctModel – “drift11 \| -exp(param) \|
FALSE \| 1 \| age, gender” - Nonlinear models: Parameter names in the
additional PARS matrix, and latent variables, can be referenced directly
in parameters – “-exp(cognition \* drift11)” instead of “-exp(state\[2\]
\* PARS\[1,1\]”. PARS matrix must still be specified. - Switched
plotting to ggplot2, many changes / improvements.

## ctsem 3.0.4

CRAN release: 2019-09-12

*11/9/2019* - Removed some spurious warnings generated by last
release. - Improved ctKalman function for ctStanFit results (timestep
now works). - Parallelise optimization over subjects with ctStanFit
(cores=xx). - Bug fix: time varying diffusion generated errors. - Use
stochastic optimizer to check for improvements by default - Simplify
ctModel specification – vectors interpreted as rowwise matrices,
automatic dimension detection.

## ctsem 3.0.1

CRAN release: 2019-08-23

*20/8/2019* - fixed a few minor / error generating bugs introduced in
previous release related to random effects optimization.

## ctsem 3.0.0

CRAN release: 2019-07-31

*28/7/2019* - parameter transformations can be specified naturally
without recompilation - analytic Jacobian’s used for extended Kalman
filter where possible - improved optimizer performance - generally
improved performance, particularly for nonlinear systems.

## ctsem 2.9.5

*14/5/2019* - corrected optimization of random effects using ctStanFit -
ctModelLatex function to display within subject model equation - custom
calculations allowed in ctModel for linear and nonlinear approaches -
Nonlinearity possible for discrete time now also - Use stochastic
optimizer by default for ctStanFit – more robust

## ctsem 2.9.0

CRAN release: 2019-04-13

*12/4/2019* - Improved optimizer using stochastic gradient descent. -
fixed bug introduced re finding start values when binary variables are
used. - custom calculations can be specified and estimated using both
linear and nonlinear dynamics approach. - ctStanFit is no longer
available for win32 systems. - ctStanKalman function extracts system
state over time.

## ctsem 2.7.3

*6/11/2018* - Updated for rstan 2.18.1 compatibility - Non-linear
dynamics now handled using mixture of extended and unscented filters for
improved speed. - Priors for hierarchical variance modified so prior for
total variance has consistent shape regardless of dimension. -
Optimization / importance sampling works well for many cases, see
arguments using ?ctStanFit. - ctStanPostPredict produces a range of
posterior predictive plots. - Various small non-critical bug fixes /
updates. (see github for details)

## ctsem 2.6.5

CRAN release: 2018-06-25

*25/6/2018* - Fixed bug in ctStanFit introduced in previous release
leading to errors in handling of missing data. - ctStanTIpredMarginal
function for plotting marginal relationships between predictors and
parameters.

## ctsem 2.6.0

*1/6/2018* - Removed need for compilation of standard models. -
Unscented Kalman filter for ctStanFit: - Non-linear / time-varying /
state dependent specifications now possible. - Optimization followed by
importance sampling can be used instead of sampling via Stan. - Most
plotting functions still not working correctly for such models. -
ctCheckFit function for plotting covariance of data generated from
posterior against original. - Time independent predictors can now be
used independent of random effects. - Fix bug in summary preventing
display when binary variables were used in fit. - Allow data sets to
contain both binary and continuous variables. - More robust data import,
character string id’s and jumbled order of rows now manageable. -
stanWplot no longer requires shiny to be explicitly loaded. - Fix bug in
ctKalman plotting function preventing interpolation. - Fix bug in
additional summary matrices introduced in 2.5.0 – some were
transposed. - Summary no longer returns errors when partial stationarity
is set.

## ctsem 2.5.0

CRAN release: 2017-10-18

*27/9/2017* Fixes: - stanWplot function for trace plots while sampling
with stan was not working on non windows platforms. - ctStan summary
reports population standard deviations more accurately – improved delta
approach. - various minor plotting improvements

Additions / Changes: - ctStanFit now handles correlation matrices
differently – little substantive impact. - ctKalman can now be used to
plot individual trajectories from ctFit objects and ctStanFit objects
(ctStanKalman function no longer exists). - ctStanFit now handles
missing data on covariate effects – time dependent predictors are set to
zero, time independent predictors are imputed with a normal(0,10) prior
(can adjust via the \$tipredsimputedprior subobject of the
ctStanModel). - ctStanFit default population standard deviation prior
now changed to a regularised independence Jeffreys – previous truncated
normal approach still possible because… - ctStanFit now accepts custom
specifications for the population standard deviation – see the
\$rawhypersd , \$rawhypersdlowerbound, and \$hypersdtransform subobjects
of the ctStanModel object. - ctStan: Plotting covariate effects via
ctStanTIpredeffects function now easier to use and more versatile – can
plot effects on discrete time matrices, for instance. - ctFit and
ctMultigroupFit data argument changed to ‘dat’ instead of ‘datawide’,
and now dataform=“long” argument can be used to use long format data (as
per ctStan) directly. - additional parameter matrices shown for summary
of ctStanFit objects. - ctStanParMatrices function to compute continuous
time matrices for a given model and vector of free population means.

## ctsem 2.4.0

CRAN release: 2017-05-17

*16/5/2017* Fixes: - Time dependent predictors generated errors with the
frequentist Kalman filter form since 2.2.0 - With stationary set to NULL
(not the default but offered in help file) for ctFit, t0 matrices were
mistakenly set to stationary. - Duplicated parameter names now allowed
in a ctStanFit model.

Features: - ctGenerateFromFit generates data based on a model fitted
with ctFit. - ctPostPredict generates distributions from data based on a
model fitted with ctFit and plots this against the original data.

## ctsem 2.3.1

CRAN release: 2017-04-06

*6/4/2017* Fixes: - summary: Standard errors were not reported in some
cases - ctStanFit: 2.3.0 hierarchical correlation changes were applied
too broadly - ctFit: discreteTime switch no longer gives errors when
traits included - ctFit: transformedParams=FALSE argument no longer
throwing errors. - ctStanKalman: correct handling of missing data for
plotting.

## ctsem 2.3.0

CRAN release: 2017-03-07

*3/3/2017* Fixes: - TRAITVAR in frequentist ctsem was incorrectly
accounting for differing time intervals since v2.0.0. TRAITVAR is now
(again) reported as total between subjects variance. - Default quantiles
on ctStanDiscretePars adjusted to 95%. - Hierarchical correlation
probabilities adjusted in ctStanFit for more consistent behaviour with
high dimensional processes.

Changes: - Default to unstandardised cross effects plots.

## ctsem 2.2.0

CRAN release: 2017-01-23

*1/2/2017* Changes: - Time dependent predictors now have instantaneous
effect in both frequentist and Bayesian approaches, and the
documentation is updated to reflect this. Previously, no TDpreds
affecting first time point in frequentist. Accordingly, wide data
structure is changed, with an extra column per predictor and predictors
now sorted by time point as for indicators. See vignette for example. -
Default to 0 covariance between time dependent predictors and initial
(T0) latents / traits / time independent predictors. Specify matrix as
‘free’ in ctModel to estimate instead. - Default carefulFit = TRUE for
multiple groups frequentist models (ctMultigroupFit) - Improve
optimization approach for ctStanFit - but still not reliable for random
effects.

Fixes: - Multiple time dependent predictors with multiple processes
resulted in inaccurate estimates for TDPREDEFFECT in frequentist
approach of previous versions. - Prevent ctGenerate from auto-filling
matrices to 0 variance. - Correct oscillating example for change in
tolerance in OpenMx.

## ctsem 2.1.1

CRAN release: 2017-01-07

*6/1/2017* Improvements: - improved fitting of frequentist models with
ctFit and ctRefineTo, due to changes to carefulFit penalisation and
refining approach.

Changes: - Removed package ‘PSM’ from suggests field and vignette as
requested by CRAN

Fixes: - rstan 2.14 caused problems with data import for ctStanFit -
eliminated spurious warnings for ctStanFit

## ctsem 2.1.0

CRAN release: 2016-12-22

*20/12/2016* Features: - Empirical Bayes, experimental but can now
optimize with hierarchical model (when using the Kalman filter, as per
defaults) - Easy extraction and plotting of time independent predictor
(covariate) effects, see ctStanTIpredEffects for example. - Added
stationary argument to ctStanFit - much more efficient than setting
priors on stationarity.

Bugs fixed: - incorrect number of cores spawned for parallel sessions. -
optimize and variational bayes switches for ctStanFit did not work. -
ctKalman would break if only 1 row of data passed in.

## ctsem 2.0.0

CRAN release: 2016-11-19

*18/11/2016* Features: - Hierarchical Bayesian modeling using Stan, see
ctStanFit function and the vignette at
<https://cran.r-project.org/package=ctsem/vignettes/hierarchical.pdf>

Changes: - Defaults change: Fix CINT to 0 and free MANIFESTMEANS -
Reintroduce variable effect of TRAITVAR at T0 (more flexible but more
fitting problems - try MANIFESTTRAITVAR instead if problematic, or use
step-wise fitting approach, automated with ctRefineTo)

## ctsem 1.1.6

CRAN release: 2016-06-15

Features added: - now with a change log! - ctCompareExpectation plots
expected means and covariances against model implied. - remove log
transform of drift matrix diagonal, positive drift diagonals again
possible. - ctRefineTo allows easy step wise fitting from simple to
complex - faster and more robust fitting in many cases. - ctPlot is a
new function that allows more customization of plots. - ctModel now
allows time varying means to be specified.

Bugs fixed: - corrected handling of Cholesky inputs for ctGenerate
