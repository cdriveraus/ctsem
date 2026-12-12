# Uncertainty in a Fitted ctsem Model

``` r

library(ctsem)
library(ggplot2)
set.seed(12)
```

A fitted ctsem model reports estimates and their uncertainty. How the
uncertainty is computed depends on three settings:

- `optimize`: sample the posterior (or likelihood) by MCMC, or find its
  mode and approximate the posterior around it.
- `priors`: include ctsem’s weakly informative priors on the raw
  parameters, or leave them out.
- `uncertainty`: for an optimized fit, which approximation to use around
  the mode.

This vignette fits one small model in each of these ways, with both
backends (`backend = 'stan'` and `backend = 'julia'`), and compares the
intervals.

## Sampling and optimizing

**Sampling** (`optimize = FALSE`) draws from the posterior by MCMC, with
Stan’s sampler for `backend = 'stan'` and the Julia engine’s own
samplers for `backend = 'julia'`. The uncertainty is the spread of the
draws, and no normal approximation is involved. This is the most
reliable approach and the slowest.

**Optimizing** (`optimize = TRUE`, the default) finds the mode and
approximates the uncertainty from the curvature there. This takes a
single fit, but the approximation is a normal distribution, which
describes a skewed, bounded or multimodal posterior poorly. Variance
parameters estimated from few subjects often have such posteriors.

For a given `priors` setting both approaches target the same density.
The sections below compare them, show the options between a single
Hessian and full sampling, and then show what changes without priors.

## A small model, fit several ways

The model is a single latent process measured by one indicator with a
fixed intercept, and estimates a continuous time intercept, drift and
diffusion. Eight subjects with eight time points each keep the fits
fast, and the sample is small enough that the uncertainty methods give
visibly different answers.

``` r

n_subjects <- 8
tpoints <- 8

gen_model <- ctModel(
  type = "omx",
  Tpoints = tpoints,
  n.latent = 1,
  n.manifest = 1,
  LAMBDA = matrix(1),
  T0MEANS = matrix(0),
  T0VAR = matrix(0.6),
  DRIFT = matrix(-0.35),
  DIFFUSION = matrix(0.5),
  CINT = matrix(0.15),
  MANIFESTMEANS = matrix(0),
  MANIFESTVAR = matrix(0.25)
)

dat <- data.frame(ctGenerate(gen_model, n = n_subjects, dtmean = 0.4,
  logdtsd = 0.1))

fit_model <- ctModel(
  type = "ct",
  Tpoints = tpoints,
  n.latent = 1,
  n.manifest = 1,
  LAMBDA = matrix(1),
  MANIFESTMEANS = matrix(0),
  CINT = matrix("cint"),
  DRIFT = matrix("drift"),
  DIFFUSION = matrix("diffusion")
)
# No individual differences. By default ctModel() lets T0MEANS and CINT vary
# over subjects, which would add population parameters that eight subjects
# can barely estimate.
fit_model$pars$indvarying <- FALSE
```

The two backends store the estimate and the draws in different places
(`fit$stanfit$rawest` and `fit$stanfit$rawposterior` for stan,
`fit$estimate$raw` and `fit$estimate$rawposterior` for julia).
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`ctExtract()`](https://cdriveraus.github.io/ctsem/reference/ctExtract.md)
work with either and report parameters on their natural scale, so the
comparisons below use
[`ctExtract()`](https://cdriveraus.github.io/ctsem/reference/ctExtract.md).

``` r

drift_interval <- function(fit) {
  draws <- ctExtract(fit)$pop_DRIFT[, 1, 1]
  c(mean = mean(draws), quantile(draws, c(.025, .975)))
}
```

### Sampling

``` r

stan_sample <- ctFit(
  datalong = dat, model = fit_model, backend = "stan",
  cores = 1, priors = TRUE, optimize = FALSE,
  sampleControl = list(chains = 1, iter = 400), verbose = 0
)
#> 
#> SAMPLING FOR MODEL 'ctsm' NOW (CHAIN 1).
#> Chain 1: 
#> Chain 1: Gradient evaluation took 0.00101 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 10.1 seconds.
#> Chain 1: Adjust your expectations accordingly!
#> Chain 1: 
#> Chain 1: 
#> Chain 1: Iteration:   1 / 400 [  0%]  (Warmup)
#> Chain 1: Iteration:  20 / 400 [  5%]  (Warmup)
#> Chain 1: Iteration:  40 / 400 [ 10%]  (Warmup)
#> Chain 1: Iteration:  60 / 400 [ 15%]  (Warmup)
#> Chain 1: Iteration:  80 / 400 [ 20%]  (Warmup)
#> Chain 1: Iteration: 100 / 400 [ 25%]  (Warmup)
#> Chain 1: Iteration: 120 / 400 [ 30%]  (Warmup)
#> Chain 1: Iteration: 140 / 400 [ 35%]  (Warmup)
#> Chain 1: Iteration: 160 / 400 [ 40%]  (Warmup)
#> Chain 1: Iteration: 180 / 400 [ 45%]  (Warmup)
#> Chain 1: Iteration: 200 / 400 [ 50%]  (Warmup)
#> Chain 1: Iteration: 201 / 400 [ 50%]  (Sampling)
#> Chain 1: Iteration: 220 / 400 [ 55%]  (Sampling)
#> Chain 1: Iteration: 240 / 400 [ 60%]  (Sampling)
#> Chain 1: Iteration: 260 / 400 [ 65%]  (Sampling)
#> Chain 1: Iteration: 280 / 400 [ 70%]  (Sampling)
#> Chain 1: Iteration: 300 / 400 [ 75%]  (Sampling)
#> Chain 1: Iteration: 320 / 400 [ 80%]  (Sampling)
#> Chain 1: Iteration: 340 / 400 [ 85%]  (Sampling)
#> Chain 1: Iteration: 360 / 400 [ 90%]  (Sampling)
#> Chain 1: Iteration: 380 / 400 [ 95%]  (Sampling)
#> Chain 1: Iteration: 400 / 400 [100%]  (Sampling)
#> Chain 1: 
#> Chain 1:  Elapsed Time: 2.194 seconds (Warm-up)
#> Chain 1:                1.646 seconds (Sampling)
#> Chain 1:                3.84 seconds (Total)
#> Chain 1:
```

``` r

julia_sample <- ctFit(
  datalong = dat, model = fit_model, backend = "julia",
  cores = 1, priors = TRUE, optimize = FALSE,
  sampleControl = list(chains = 1, iter = 250), verbose = 0
)
```

Each fit uses one short chain, which is enough for a demonstration. For
real work, use more `chains` and `iter` in `sampleControl`. The drift
interval from each:

``` r

rbind(stan = drift_interval(stan_sample), julia = drift_interval(julia_sample))
#>             mean      2.5%       97.5%
#> stan  -0.7430576 -2.139544 -0.08117748
#> julia -0.7228611 -1.907171 -0.06153053
```

### Optimizing

``` r

stan_map <- ctFit(
  datalong = dat, model = fit_model, backend = "stan",
  cores = 1, priors = TRUE, optimize = TRUE,
  optimcontrol = list(stochastic = FALSE, carefulfit = FALSE, finishsamples = 200)
)
```

``` r

julia_map <- ctFit(
  datalong = dat, model = fit_model, backend = "julia",
  cores = 1, priors = TRUE, optimize = TRUE,
  optimcontrol = list(finishsamples = 200), verbose = 0
)
```

``` r

rbind(stan = drift_interval(stan_map), julia = drift_interval(julia_map))
#>             mean      2.5%      97.5%
#> stan  -0.7051033 -1.945421 -0.1221965
#> julia -0.6306275 -1.889978 -0.1304074
```

By default an optimized fit draws its `rawposterior` from a normal
approximation based on the Hessian (`uncertainty = "hessian"`). The next
section shows the alternatives.

## Alternatives to the Hessian

For an optimized fit, `uncertainty` in `optimcontrol` (when fitting) or
`method` in
[`ctFitUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md)
(after fitting, from the same estimate) chooses how the uncertainty is
computed.
[`ctFitUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md)
was called
[`ctOptimUncertainty()`](https://cdriveraus.github.io/ctsem/reference/ctFitUncertainty.md)
in earlier versions, and the old name still works.

- `hessian`: the curvature at the optimum, by finite differences on stan
  and exactly on julia, with draws from the matching normal
  distribution. This is the default and the cheapest. On julia the fit
  also checks the normal approximation, as `checked` does, and says if
  the posterior departs from it. It suits model building, and sampling
  is better for intervals you report.
- `checked`: the `hessian` normal, checked against the gradient of the
  log posterior at 16 to 256 draws, and corrected by importance sampling
  in the directions where it is wrong, such as a skewed parameter or a
  variance that changes the width of other parameters. If the correction
  would cost more than the fit, for instance along a curved ridge, the
  `hessian` normal is kept and a warning names the parameters. When
  nothing is wrong the result is the `hessian` result. The corrected
  directions are sampled with the other parameters held near the
  estimate, so intervals can stay too narrow where a population standard
  deviation widens the effects it scales.
- `opg`: the outer product of per-subject scores, with no Hessian. It is
  mainly a diagnostic.
- `sandwich`: the robust covariance, with the Hessian as bread and the
  covariance of per-subject scores as meat. Useful as a check for
  misspecification.
- `bootstrap`: a one-step bootstrap of the per-subject scores, using the
  Hessian. Much cheaper than refitting, but it needs enough subjects to
  be stable. With few subjects, expect a warning and a wider, noisier
  interval.
- `fullbootstrap`: resample subjects and refit each sample. The most
  expensive method, and only available with `backend = 'stan'`.
- `is`: importance sampling, with the Hessian’s normal as the proposal.
  It reweights the draws towards the objective the fit maximised. Here
  that is the exact posterior. With random effects it includes the
  approximation used to integrate them (see below).

``` r

methods <- c("hessian", "checked", "opg", "sandwich", "bootstrap", "is")

gallery <- function(base_fit, backend_label) {
  do.call(rbind, lapply(methods, function(m) {
    updated <- ctFitUncertainty(base_fit, method = m, finishsamples = 200, cores = 1)
    data.frame(backend = backend_label, method = m, t(drift_interval(updated)))
  }))
}

uncertainty_table <- rbind(gallery(stan_map, "stan"), gallery(julia_map, "julia"))
uncertainty_table
#>    backend    method       mean     X2.5.      X97.5.
#> 1     stan   hessian -0.7137669 -1.939412 -0.15688843
#> 2     stan   checked -0.7088383 -2.148909 -0.11671673
#> 3     stan       opg -0.7660505 -2.748983 -0.12723146
#> 4     stan  sandwich -0.6414727 -1.697333 -0.19003571
#> 5     stan bootstrap -0.6341871 -1.663304 -0.19032650
#> 6     stan        is -0.7223915 -1.842045 -0.07990761
#> 7    julia   hessian -0.6178610 -1.672343 -0.10150065
#> 8    julia   checked -0.7409999 -1.665899 -0.12894758
#> 9    julia       opg -0.7104829 -2.495680 -0.06714309
#> 10   julia  sandwich -0.6623233 -1.897740 -0.19433148
#> 11   julia bootstrap -0.6401261 -1.694886 -0.19750517
#> 12   julia        is -0.7070931 -1.749384 -0.03848279
```

``` r

ggplot(uncertainty_table, aes(x = method, y = mean, ymin = X2.5., ymax = X97.5.,
                               colour = backend)) +
  geom_pointrange(position = position_dodge(width = 0.4)) +
  theme_bw() +
  labs(x = NULL, y = "drift, 95% interval")
```

![](data:image/png;base64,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oFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8loFkIaIKAGlgrU/RYApqFgCYIqIG1MkWPJaBZCGiCgBpYK1P0WAKahYAmCKiBtTJFjyWgWQhogoAaWCtT9FgCmoWAJgiogbUyRY8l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)

With eight subjects, the score based methods (`opg`, `sandwich`,
`bootstrap`) warn that there are too few subjects for them to be
reliable, and `opg` gives much wider intervals than the others.
`fullbootstrap` runs only with stan and is slower, so it is shown
separately:

``` r

stan_fullboot <- ctFitUncertainty(
  stan_map, method = "fullbootstrap", finishsamples = 8, cores = 1,
  control = list(bootstrapTol = 1e-3)
)
drift_interval(stan_fullboot)
#>       mean       2.5%      97.5% 
#> -0.4837499 -0.8042902 -0.1427121
```

### Estimating the states

Everything above uses `intoverstates = TRUE`, the default. A Kalman
filter integrates over the latent states, and the fit’s objective is the
marginal likelihood (or posterior) of the parameters. With
`intoverstates = FALSE` the states are estimated along with the
parameters. This can help with non-Gaussian indicators, because
`backend = 'julia'` then uses the exact observation density, where the
filter uses an approximation.

Optimizing such a model would find the joint mode of parameters and
states, which is not a useful estimate. With an innovation for every
observation, the states can absorb almost any change in the parameters,
and variance parameters are biased downwards, as they are when random
effects are maximised as if they were parameters.
[`ctFit()`](https://cdriveraus.github.io/ctsem/reference/ctFit.md)
therefore refuses `optimize = TRUE` with `intoverstates = FALSE`, and
`optimcontrol$estonly = TRUE` returns the mode anyway. For such a fit
only `uncertainty = 'hessian'` is available, because the other methods
use the marginal likelihood, which the fit did not maximise. The Hessian
is taken with the states profiled out, and on a model this small it is
nearly flat:

``` r

count_gen <- ctModel(
  type = "ct", n.latent = 1, n.manifest = 1,
  manifestNames = "c1", latentNames = "eta1", manifesttype = 3L,
  LAMBDA = matrix(1), DRIFT = matrix(-0.5), DIFFUSION = matrix(0.7),
  MANIFESTVAR = matrix(0), T0VAR = matrix(1), T0MEANS = matrix(0),
  CINT = matrix(0), MANIFESTMEANS = matrix(1), Tpoints = 6
)
count_dat <- data.frame(ctGenerate(count_gen, n = 8, Tpoints = 6, backend = "julia"))

count_fit_model <- ctModel(
  type = "ct", n.latent = 1, n.manifest = 1,
  manifestNames = "c1", latentNames = "eta1", manifesttype = 3L,
  LAMBDA = matrix(1), MANIFESTVAR = matrix(0), T0MEANS = matrix(0), CINT = matrix(0),
  MANIFESTMEANS = matrix("cmean"), Tpoints = 6
)
count_fit_model$pars$indvarying <- FALSE

state_explicit_opt <- ctFit(
  count_dat, count_fit_model, backend = "julia",
  intoverstates = FALSE, optimize = TRUE, priors = TRUE, verbose = 0,
  optimcontrol = list(estonly = TRUE)
)
is.null(state_explicit_opt$estimate$se)
#> [1] TRUE
```

`manifesttype = 3` is a count indicator with a Poisson distribution.
With eight subjects and six time points, the profiled Hessian gives no
standard errors at all. Sampling with `optimize = FALSE` draws the
states along with the parameters and makes no Gaussian assumption about
them:

``` r

state_explicit_samp <- ctFit(
  count_dat, count_fit_model, backend = "julia",
  intoverstates = FALSE, optimize = FALSE, priors = TRUE,
  sampleControl = list(chains = 1, iter = 120), verbose = 0
)
state_explicit_samp$estimate$se
#> drift_eta1  diff_eta1      cmean T0var_eta1 
#> 0.49258678 0.20598050 0.01932678 0.17782216
dim(state_explicit_samp$estimate$states)
#> [1] 48  1
```

The sampled fit reports standard errors from the draws, and
`estimate$states` holds the sampled state trajectories.

## With random effects

The model so far has no individual differences. When parameters vary
over subjects, the random effects can be integrated out or sampled, and
this decides what an interval describes.

- **Integrated out**: an optimized fit, with `intoverpop = TRUE` or the
  default `'auto'`. Random effects that shift a mean in a model with
  Gaussian indicators are integrated exactly, and others with a Laplace
  approximation. Every `uncertainty` method above, `is` included, then
  describes this integrated objective and its approximation. Each fit
  checks the Laplace approximation and says if it affects the estimates,
  and `intoverpop = 'variational'` or `'quadrature'` integrates the
  random effects more exactly. The interval is still a normal
  approximation at a mode, and a population standard deviation estimated
  from few subjects usually has a skewed posterior.
- **Sampled**: `optimize = FALSE`, or `ctFitUncertainty(fit, 'sample')`
  after an optimized fit. The parameters and each subject’s random
  effects are drawn together from their joint posterior.

Sampling can be quick. It stops when targets for the effective sample
size and R-hat are met, and lower targets give a rougher posterior with
a known precision. A reported 5% or 95% quantile has a Monte Carlo error
of about `1.96 * 2.1 / sqrt(ESS)` posterior standard deviations, and the
median `1.96 * 1.25 / sqrt(ESS)`. Chains whose means differ by `d`
standard deviations show an R-hat of about `sqrt(1 + d^2)`.
`minESS = 50` with `rhatTarget = 1.07` aims at about half a posterior
standard deviation at the centre. On the models we compared, four chains
of 100 to 200 draws were already more accurate than the Laplace normal
approximation, at two to three times the cost of the fit. For runs of
less than about a minute, keep the chains in the R session
(`processes = FALSE`), because starting Julia in a separate process for
each chain takes tens of seconds.

Here a drift that varies over 30 subjects is summarised three ways. It
is a random effect on the dynamics, so `'auto'` integrates it with the
Laplace approximation:

``` r

set.seed(3)
# The same process, with each subject's drift generated as -exp(raw), where
# raw is normal with mean log(0.35) and sd 0.5 (the sdscale field).
re_gen <- ctModel(type = "ct", Tpoints = tpoints, n.latent = 1, n.manifest = 1,
  LAMBDA = matrix(1), T0MEANS = matrix(0), T0VAR = matrix(0.6),
  DRIFT = matrix("drift|-exp(param)|TRUE|0.5"), DIFFUSION = matrix(0.5),
  CINT = matrix(0.15), MANIFESTMEANS = matrix(0), MANIFESTVAR = matrix(0.25))
re_dat <- data.frame(ctGenerate(re_gen, n = 30, dtmean = 0.4, logdtsd = 0.1,
  backend = "julia", values = c(drift = -0.35)))
re_model <- fit_model
re_model$pars$indvarying[re_model$pars$param %in% "drift"] <- TRUE
```

``` r

fit_time <- system.time(re_fit <- ctFit(re_dat, re_model, backend = "julia",
  priors = TRUE, cores = 1, verbose = 0))[["elapsed"]]
re_fit$args$resolved$intoverpop
#> [1] "laplace"
```

``` r

quick_time <- system.time(re_quick <- ctFitUncertainty(re_fit, "sample",
  cores = 1, control = list(chains = 4, draws = 100, minESS = 50,
    rhatTarget = 1.07, processes = FALSE)))[["elapsed"]]
full_time <- system.time(re_full <- ctFitUncertainty(re_fit, "sample",
  cores = 1, control = list(processes = FALSE)))[["elapsed"]]
```

``` r

drift_rows <- function(fit, label, secs) {
  s <- summary(fit)
  cols <- c("mean", "2.5%", "97.5%")
  data.frame(route = label, seconds = round(secs),
    quantity = c("population mean", "population sd"),
    rbind(s$popmeans["drift", cols], s$popsd["drift", cols]),
    check.names = FALSE, row.names = NULL)
}
rbind(drift_rows(re_fit, "Laplace + Hessian", fit_time),
  drift_rows(re_quick, "short sample", fit_time + quick_time),
  drift_rows(re_full, "default sample", fit_time + full_time))
#>               route seconds        quantity       mean         2.5%      97.5%
#> 1 Laplace + Hessian       5 population mean -0.3846532 -0.951272048 -0.1067145
#> 2 Laplace + Hessian       5   population sd  0.4444612           NA         NA
#> 3      short sample      32 population mean -0.3673745 -0.690852466 -0.1290340
#> 4      short sample      32   population sd  0.1734694  0.002615898  0.7166424
#> 5    default sample      47 population mean -0.3703963 -0.742203682 -0.1113045
#> 6    default sample      47   population sd  0.2059100  0.002890894  0.9470751
```

Each subject’s data say little about its own drift here. The Laplace
fit’s interval comes from the curvature at its mode, and for the
population standard deviation it can give no interval at all, in which
case [`summary()`](https://rdrr.io/r/base/summary.html) reports `NA` and
the fit warns why. Both samples show a wide, skewed posterior that
reaches down to near zero. The default sample is the reference, and the
short one is a rougher version of it. Its diagnostics show how rough:

``` r

rbind(short = c(max_rhat = max(re_quick$sample$rhat), min_ess = min(re_quick$sample$ess)),
  default = c(max_rhat = max(re_full$sample$rhat), min_ess = min(re_full$sample$ess)))
#>         max_rhat  min_ess
#> short   1.029036 202.9924
#> default 1.006702 710.4562
```

## With and without priors

`priors = TRUE` adds ctsem’s priors on the raw parameters to the
objective, and `priors = FALSE` leaves them out. The default,
`priors = 'auto'`, is `FALSE` when optimising and `TRUE` when sampling.
(`'randomCorr'` puts a prior on random effect correlations only, so for
a model with no random effects, like this one, it is the same as
`FALSE`.) Together with `optimize` that gives four combinations:

|  | `priors = TRUE` | `priors = FALSE` |
|----|:---|:---|
| `optimize = TRUE` | MAP: posterior mode, curvature around it | MLE: likelihood maximum, curvature around it |
| `optimize = FALSE` | posterior draws | likelihood draws (see below) |

The first three are shown above. `stan_map` and `julia_map` are MAP
fits, an MLE fit is the same call with `priors = FALSE`, and
`stan_sample` and `julia_sample` are posterior draws. The fourth,
`priors = FALSE` with `optimize = FALSE`, has to be asked for, and both
backends warn about it:

``` r

stan_lik_sample <- ctFit(
  datalong = dat, model = fit_model, backend = "stan",
  cores = 1, priors = FALSE, optimize = FALSE,
  sampleControl = list(chains = 1, iter = 200), verbose = 0
)
#> 
#> SAMPLING FOR MODEL 'ctsm' NOW (CHAIN 1).
#> Chain 1: 
#> Chain 1: Gradient evaluation took 0.000651 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 6.51 seconds.
#> Chain 1: Adjust your expectations accordingly!
#> Chain 1: 
#> Chain 1: 
#> Chain 1: Iteration:   1 / 200 [  0%]  (Warmup)
#> Chain 1: Iteration:  20 / 200 [ 10%]  (Warmup)
#> Chain 1: Iteration:  40 / 200 [ 20%]  (Warmup)
#> Chain 1: Iteration:  60 / 200 [ 30%]  (Warmup)
#> Chain 1: Iteration:  80 / 200 [ 40%]  (Warmup)
#> Chain 1: Iteration: 100 / 200 [ 50%]  (Warmup)
#> Chain 1: Iteration: 101 / 200 [ 50%]  (Sampling)
#> Chain 1: Iteration: 120 / 200 [ 60%]  (Sampling)
#> Chain 1: Iteration: 140 / 200 [ 70%]  (Sampling)
#> Chain 1: Iteration: 160 / 200 [ 80%]  (Sampling)
#> Chain 1: Iteration: 180 / 200 [ 90%]  (Sampling)
#> Chain 1: Iteration: 200 / 200 [100%]  (Sampling)
#> Chain 1: 
#> Chain 1:  Elapsed Time: 8.296 seconds (Warm-up)
#> Chain 1:                28.266 seconds (Sampling)
#> Chain 1:                36.562 seconds (Total)
#> Chain 1:
range(stan_lik_sample$stanfit$rawposterior)
#> [1]  -150.8883 68001.9921
```

``` r

julia_lik_sample <- ctFit(
  datalong = dat, model = fit_model, backend = "julia",
  cores = 1, priors = FALSE, optimize = FALSE,
  sampleControl = list(chains = 1, iter = 150), verbose = 0
)
range(julia_lik_sample$estimate$rawposterior)
#> [1] -273.7903   70.3089
```

The posterior draws earlier stayed within a couple of units of zero on
the raw scale. Without a prior, the raw parameters are limited only by
what the likelihood identifies, and for a model and sample this small
that is not much. At these settings the julia backend often warns that
some sampled parameters “reached the region where their transform is
flat to machine precision”, where the posterior is improper and the
chains wander. Warnings are hidden in this rendering, but that one is
worth reading in an interactive session. With stan the same problem
shows as a slow warm-up, and the draws are not reliable either.

For a well identified model with enough data, sampling the likelihood
with `priors = FALSE` is a reasonable choice. For a small or weakly
identified model the raw parameters can wander, as they do here, so
`priors = TRUE` is the safer choice for sampling, whatever the default
for optimizing.

## Summary

- For a given `priors` setting, sampling and optimizing target the same
  density. Sampling returns draws, and optimizing returns a point
  estimate with an approximation around it.
- For an optimized fit, `uncertainty` chooses the approximation.
  `hessian` is the cheapest and the default, and `checked` corrects it
  where it is wrong. `opg`, `sandwich` and `bootstrap` use per-subject
  scores and need enough subjects. `fullbootstrap` (stan only) refits
  resampled data and is the most expensive, and `is` uses the Hessian’s
  normal as an importance sampling proposal.
- With random effects, the uncertainty of an optimized fit describes the
  integrated objective, including its approximation, whichever method is
  used. `ctFitUncertainty(fit, 'sample')` samples the joint posterior,
  and a lower `minESS` and higher `rhatTarget` make that quicker, with a
  known precision.
- `intoverstates = FALSE` is for sampling, which draws the states along
  with the parameters. Optimizing is refused unless
  `optimcontrol$estonly = TRUE` asks for the joint mode, and then only
  `hessian` is available.
- Priors change the objective: MAP or MLE when optimizing, the posterior
  or the likelihood when sampling. Sampling the likelihood of a small or
  weakly identified model needs care, because the chains can wander.
