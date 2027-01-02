# Temporal and contemporaneous networks of a continuous time model

Computes the directed temporal network and the undirected
contemporaneous network used in network psychometrics, from a ctsem
model specification or from a fit on either backend.

In a continuous time model both networks depend on the time interval,
and their shape as well as their scale changes with `dt`.

## Usage

``` r
ctNetwork(
  x,
  dt = 1,
  state = NULL,
  standardise = TRUE,
  impulseType = "unit",
  threshold = 0,
  networks = c("temporal", "contemporaneous"),
  plot = FALSE,
  quiet = FALSE,
  ...
)

# S3 method for class 'ctNetwork'
plot(x, ...)
```

## Arguments

- x:

  A `ctStanModel` from
  [`ctModel`](https://cdriveraus.github.io/ctsem/reference/ctModel.md),
  or a fit from
  [`ctFit`](https://cdriveraus.github.io/ctsem/reference/ctFit.md) on
  either backend. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a
  `ctNetwork`.

- dt:

  Time interval for the temporal and contemporaneous networks, a whole
  number of steps for a discrete time model. A single value, or with
  `plot = TRUE` several, drawn side by side.

- state:

  Where state dependent cells are evaluated, when `x` is a fit:
  `'T0MEANS'` (the default, as in
  [`ctSummaryMatrices`](https://cdriveraus.github.io/ctsem/reference/ctSummaryMatrices.md)),
  `'mean'` for the mean smoothed latent state, `'asymptotic'` for the
  system's fixed point, or a numeric state vector. Values other than the
  default need `backend='julia'` and are an error for a stan fit. No
  effect for a linear model or an unfitted specification.

- standardise:

  If TRUE (the default), temporal edges are in standard deviation units
  of the processes, using `asymDIFFUSIONcov`, so edges between processes
  on different scales are comparable. Set to FALSE, with a message, when
  the system has no stationary variance.

- impulseType:

  What a one unit change in a process brings with it; see
  [`ctDiscretePars`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md).
  `'unit'` (the default) changes that process alone, giving the partial
  regression.

- threshold:

  Edges with `abs(weight)` at or below this are dropped from `$edges`
  and from any plot. The matrices are not thresholded.

- networks:

  Which networks appear in `$edges` and in the plot. Any of
  `'temporal'`, `'contemporaneous'`, `'asymptotic'`, `'measurement'`.
  All four matrices are always computed.

- plot:

  If TRUE, draws the networks instead of returning them, with a panel
  for each network and each `dt`.

- quiet:

  Suppress the messages about how the numbers were computed.

- ...:

  Plot settings, for `plot = TRUE` and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html):

  `engine`

  :   `'ggplot'` (the default) or `'qgraph'`, which draws one network
      with `qgraph::qgraph()` if that package is installed. Other
      arguments are then passed to `qgraph()`.

  `maxwidth`

  :   Line width of the largest edge drawn, default 3.

  `arrowsize`

  :   Arrowhead length in mm, default 2.6.

  `nodesize`, `labelsize`

  :   Node and label size, default 10 and 3.2.

  `poscolour`, `negcolour`

  :   Colours for positive and negative edges. The defaults are a
      colour-blind safe blue and red. For the common green and red, use
      `'darkgreen'` and `'red'`.

  `title`

  :   Panel title, or NULL for none. `'auto'`, the default, names the
      source and the interval.

## Value

A list of class `ctNetwork`:

- `temporal`, `contemporaneous`, `asymptotic`, `measurement`:

  Weight matrices with the model's names, in the form `qgraph::qgraph()`
  takes. `asymptotic` may be `NULL`.

- `edges`:

  Data frame with columns `network`, `from`, `to`, `weight`, `lower`,
  `upper`, `directed` and `self`, thresholded and restricted to
  `networks`. `lower` and `upper` are the 2.5% and 97.5% quantiles over
  a fit's draws. They are `NA` for a specification, and for an edge that
  depends on parameters the data do not identify.

- `nodes`:

  Data frame of `name` and `type` (`'latent'` or `'manifest'`).

- `DRIFT`, `DIFFUSIONcov`, `asymDIFFUSIONcov`, `innovation`:

  The matrices the networks were computed from, for a fit their medians
  over draws. On a julia fit `DRIFT` is the drift's Jacobian at the
  evaluation point, which equals DRIFT when no cell depends on the
  state.

With attributes `dt`, `standardise`, `impulseType`, `threshold`,
`networks`, `continuoustime`, `source`, `stateLabel` (the evaluation
point, for a fit), `stateDependent` (the state dependent cells, or
`NULL`) and `ndraws` (the number of draws, for a fit).

With `plot = TRUE`, a ggplot2 object, which can be modified further or
printed. With `engine = 'qgraph'`, the qgraph object, invisibly, after
drawing it. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
a `ctNetwork` draws it the same way.

## Details

Three networks over the latent processes, plus the measurement model:

- `temporal`:

  `expm(DRIFT * dt)`, the discrete time autoregressive and cross-lagged
  matrix at interval `dt`. Directed, with the autoregressions as
  self-loops on the diagonal. Cell `[i,j]` is the effect of process `j`
  now on process `i` one interval later, so an edge runs from the column
  to the row. This is
  [`ctDiscretePars`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md)
  at a single interval, with the same `impulseType` and `standardise`
  arguments.

- `contemporaneous`:

  Partial correlations of the innovation covariance accumulated over
  `dt`,
  `Q(dt) = int_0^dt expm(DRIFT s) DIFFUSIONcov t(expm(DRIFT s)) ds`.
  This is the continuous time counterpart of the graphicalVAR
  contemporaneous network. As `dt` shrinks it tends to the partial
  correlations of `DIFFUSIONcov`, and as `dt` grows to those of the
  asymptotic covariance.

- `asymptotic`:

  Partial correlations of `asymDIFFUSIONcov`, the long run
  within-subject covariance. This is the network a cross-sectional study
  of a stationary system would find if subjects did not differ in their
  parameters. Differences between subjects add to the covariance a
  cross-sectional study sees. `NULL` if the system is not stationary.

- `measurement`:

  `LAMBDA`, as a bipartite manifest by latent graph, directed from
  latent to manifest.

From a fit, each network is computed at each of the fit's draws, as
[`ctCalcPerDraw`](https://cdriveraus.github.io/ctsem/reference/ctCalcPerDraw.md)
does, and the matrices hold the medians over draws. `$edges` also gives
the 2.5% and 97.5% quantiles of each edge. The asymptotic network and
standardised temporal edges are reported only when every draw has a
stationary variance. From an unfitted specification, a fixed cell takes
its value, and a free cell takes the value its transform gives at a raw
parameter of zero. The number of DRIFT, DIFFUSION and LAMBDA cells set
this way is reported.

## State dependent and nonlinear models

When a DRIFT, DIFFUSION or LAMBDA cell is an expression of a latent
process, the network differs across the state space. The networks
reported for a fit are those of the system linearised at one point, and
elsewhere the edge weights differ, as can which edges are present. The
temporal and contemporaneous networks then use the drift's Jacobian at
that point (`JAx`), and the measurement network uses the measurement
Jacobian (`Jy`). These differ from DRIFT and LAMBDA where a cell is
nonlinear in the state: a cell `a + b*Y` in the column of process `Y`
has slope `a + 2*b*Y`. A stan fit has no Jacobians, so its edges are the
cells' values at `T0MEANS`, with a message saying so.

When such cells are present, `ctNetwork` gives a message naming the
evaluation point, and records the cells in `attr(x, 'stateDependent')`.
A plot puts the point in its subtitle. Use `state` to change the point,
and
[`ctPhasePortrait`](https://cdriveraus.github.io/ctsem/reference/ctPhasePortrait.md)
or
[`ctStateDependencePlot`](https://cdriveraus.github.io/ctsem/reference/ctStateDependencePlot.md)
to see how the system varies over the state space. For a linear model
there is no message.

From an unfitted specification such cells are reported and left out.

## Plotting

The plot follows the usual style of network psychometrics: signed edges
with width by magnitude, arrowheads and self-loops on the directed
temporal network, and no arrowheads on the undirected contemporaneous
network. For a state dependent system the evaluation point appears in
the subtitle. Given more than one `dt`, the networks are drawn side by
side at each interval, showing how the network a study finds depends on
how often it measures. The matrices can also be passed to qgraph
directly, as in
`qgraph::qgraph(ctNetwork(fit)$temporal, directed = TRUE)`.

## See also

[`ctDiscretePars`](https://cdriveraus.github.io/ctsem/reference/ctDiscretePars.md)
for the temporal network over a range of intervals,
[`ctPhasePortrait`](https://cdriveraus.github.io/ctsem/reference/ctPhasePortrait.md)
and
[`ctStateDependencePlot`](https://cdriveraus.github.io/ctsem/reference/ctStateDependencePlot.md)
for how a state dependent system varies away from the evaluation point.

## Examples

``` r
# Two processes, b driven by a, drawn at one interval.
m <- ctModel(type='ct', n.latent=2, n.manifest=2,
  manifestNames=c('y1','y2'), latentNames=c('a','b'),
  LAMBDA=diag(2),
  DRIFT=matrix(c(-1, 0, .5, -2), 2, 2, byrow=TRUE),
  DIFFUSION=matrix(c(1, 0, .3, 1), 2, 2, byrow=TRUE))

net <- ctNetwork(m, dt=1, standardise=FALSE)
round(net$temporal, 4)          # exp(-1) and exp(-2) on the diagonal
round(net$contemporaneous, 4)
net$edges

# Three processes in a chain. The indirect path a -> b -> c is invisible
# at a short interval and present at a long one.
m3 <- ctModel(type='ct', n.latent=3, n.manifest=3,
  manifestNames=c('y1','y2','y3'), latentNames=c('a','b','c'),
  LAMBDA=diag(3),
  DRIFT=matrix(c(-.4,0,0, .3,-.5,0, 0,.4,-.6), 3, 3, byrow=TRUE),
  DIFFUSION=matrix(c(1,0,0, .3,1,0, 0,-.4,1), 3, 3, byrow=TRUE))
ctNetwork(m3, dt=c(.2, 2), networks='temporal', plot=TRUE)
```
