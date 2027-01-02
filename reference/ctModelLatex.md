# Generate and optionally compile latex equation of subject level ctsem model.

Generate and optionally compile latex equation of subject level ctsem
model.

## Usage

``` r
ctModelLatex(
  x,
  matrixnames = TRUE,
  digits = 3,
  linearise = inherits(x, "ctStanFit"),
  textsize = "normalsize",
  folder = tempdir(),
  filename = paste0("ctsemTex", as.numeric(Sys.time())),
  tex = TRUE,
  equationonly = FALSE,
  compile = TRUE,
  open = TRUE,
  includeNote = TRUE,
  minimal = FALSE,
  splitDynamics = TRUE,
  splitMeasurement = TRUE,
  savepng = FALSE,
  covariances = TRUE,
  transforms = c("inline", "below", "none")
)
```

## Arguments

- x:

  A model from
  [`ctModel`](https://cdriveraus.github.io/ctsem/reference/ctModel.md),
  or a fit from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) on
  either backend (`ctStanFit` or `ctJuliaFit`). Given a fit, the
  estimates are substituted for the parameter labels.

- matrixnames:

  Logical. If TRUE, includes ctsem matrix names such as DRIFT and
  DIFFUSION under the matrices.

- digits:

  Number of decimals for estimates. Estimates between -1 and 1 have this
  number of significant digits.

- linearise:

  Logical. Show the linearised normal approximation for subject
  parameters and covariate effects, or the raw parameters? Only relevant
  where a subject parameter distribution is shown, and not available for
  a `ctJuliaFit`, which holds that distribution on the raw scale.

- textsize:

  Standard latex text sizes – tiny scriptsize footnotesize small
  normalsize large Large LARGE huge Huge. Useful if output overflows
  page.

- folder:

  Character string specifying folder to save to, defaults to temporary
  directory, use "./" for working directory.

- filename:

  filename, without suffix, to output .tex and .pdf files too.

- tex:

  Save .tex file? Otherwise latex is simply returned within R as a
  string.

- equationonly:

  Logical. If TRUE, output is only the latex relevant to the equation,
  not a compileable document.

- compile:

  Compile to .pdf? (Depends on `tex = TRUE`)

- open:

  Open after compiling? (Depends on `compile = TRUE`)

- includeNote:

  Include text describing matrix transformations and subject notation?

- minimal:

  if TRUE, outputs reduced form version displaying matrix dimensions and
  equation structure only. Parameters and estimates are not shown.

- splitDynamics:

  Logical. If TRUE, split latent process dynamics across deterministic
  and random change lines. If FALSE, show the full dynamics equation on
  one line.

- splitMeasurement:

  Logical. If TRUE, split measurement equations across observation and
  observation noise lines. If FALSE, show the full measurement equation
  on one line.

- savepng:

  Logical. If TRUE, renders the equation as a png file instead of a pdf,
  viewing the png in RStudio viewer when available. Saves the .tex file
  as well.

- covariances:

  Logical. If TRUE, `DIFFUSION`, `T0VAR` and the `MANIFESTVAR` of
  Gaussian indicators are shown as the covariance matrices they give,
  wherever all their cells are numbers, as in a fit. If FALSE, they are
  shown as specified, with standard deviations on the diagonal.

- transforms:

  Where the transform of each parameter in the parameter distribution is
  shown. `'inline'` writes each parameter as its transform of its raw
  value, in the distribution itself, with a tilde marking the raw
  values. `'below'` lists the transforms below the distribution, with
  parameters that share a transform on one line, for transforms too long
  to fit inline. `'none'` leaves them out.

## Value

character string of latex code. Side effects include saving a .tex,
.pdf, and displaying the pdf.

## Details

The first equations give the distribution of the parameters that vary
between subjects. With `linearise = FALSE` it is on the raw scale, and
each parameter is written as its transform of its raw value. A parameter
with the transform `exp(r)` is lognormal. The initial state of a process
that does not vary between subjects is in the same distribution. If the
mean of an initial state has a covariate effect but no random effect
over subjects, the initial states have an equation of their own.
Parameters with covariate effects and no random effects are given below
the distribution, as functions of the covariates.

A time dependent predictor is shown with the dynamics if it has an
effect there, and otherwise in the cells that read it. In continuous
time it acts as an impulse at each observation time.

A cell written as an expression is shown as math, with the latent
processes as \\\eta_1, \eta_2, \ldots\\ and references to `PARS`
replaced by the cells they refer to. Given a fit, a cell that depends on
a state, a predictor or a parameter that differs between subjects keeps
its expression, with the estimates in place of the parameters. The other
cells show their value. These values are the population-level
parameters, those of a subject whose random effects are zero and whose
covariates are zero. A smooth of a state is shown as `s()`.

The indicators that are not Gaussian have their own observation
equations, with the matrices that belong to them: `ASYMPTOTES` for
binary, `THRESHOLDS` for ordinal, `RESPONSE` for censored and `WIENER`
for choice and response time indicators.

Values of `TDrandom` (see
[`ctModel`](https://cdriveraus.github.io/ctsem/reference/ctModel.md))
are shown in the cells that read them and, where they have an effect on
the processes, beside the time dependent predictors. A value that names
manifest variables is in the cells of their measurement equations. A
separate block gives the distribution of each value.

## Examples

``` r
ctmodel <- ctModel(type='ct', 
n.latent=2, n.manifest=1, 
manifestNames='sunspots', 
latentNames=c('ss_level', 'ss_velocity'),
LAMBDA=matrix(c( 1, 'ma1' ), nrow=1, ncol=2),
DRIFT=matrix(c(0, 1,   'a21', 'a22'), nrow=2, ncol=2, byrow=TRUE),
MANIFESTMEANS=matrix(c('m1'), nrow=1, ncol=1),
CINT=matrix(c(0, 0), nrow=2, ncol=1),
DIFFUSION=matrix(c(
  0, 0,
  0, "diffusion"), ncol=2, nrow=2, byrow=TRUE))
  
l=ctModelLatex(ctmodel,compile=FALSE, open=FALSE)
cat(l)
```
