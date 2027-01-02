# The optimiser settings, as a help page of their own.
#
# ?ctFit carried all of this in its `optimcontrol` entry, about 380 lines with
# the measurements behind each default, which made one setting hard to find.
# The page below says what each name does, on which backend, and its default.
# Why each default is what it is lives beside the code that reads it: the
# carefulfit studies at `.ctFitWarmup()`, the datastart measurements in
# R/ctDataStart.R, the Laplace correction at
# `.ctLaplaceContinue()`, the soft-direction rule at `.ctJuliaSoftDirectionsDefault`, SAEM in
# `saem.jl` and review/SAEM-*.md. The vocabulary itself -- which names are
# shared and which belong to one backend -- is `.ctOptimcontrolShared` and
# `.ctOptimcontrolSplit()` in ctFit.R, which this page must agree with.

#' Optimiser settings for ctFit
#'
#' The settings \code{\link{ctFit}} reads from \code{optimcontrol}. Each has
#' the same meaning on both backends. A setting the backend does not have is
#' an error, unless its value asks for what that backend does anyway
#' (\code{gradient = 'adjoint'} on stan, \code{nsubsets = 1} on julia), and so
#' is a misspelled name. Settings left unset take the backend's default.
#'
#' @section Stopping:
#' \describe{
#'  \item{\code{tol}}{Both. Stop when the objective changes by less than this.
#'  Default \code{1e-8} on stan, off on julia.}
#'  \item{\code{g_tol}}{Both. Stop when the l2 norm of the gradient falls below
#'  this. Default \code{1e-8} on julia, off on stan.}
#'  \item{\code{x_tol}}{Both. Stop when the parameter step falls below this. Off
#'  by default.}
#'  \item{\code{maxiter}}{Both. Iteration cap. Default 1000 on julia, mize's on
#'  stan.}
#'  \item{\code{lbfgs_scores}}{Julia. Default TRUE. Keeps a second model of the
#'  curvature beside L-BFGS, built from the outer product of the subjects'
#'  scores, and takes each step with whichever model predicted the last step
#'  better.}
#'  \item{\code{lbfgs_local}}{Julia. Default TRUE. With
#'  \code{intoverpop = 'laplace'}, parameters that only a few subjects or
#'  groups inform (a study's, a group's, or an item few answered) start
#'  L-BFGS from their exact curvature, computed from those subjects alone.}
#'  \item{\code{lbfgs_memory}}{Both. How many curvature pairs L-BFGS keeps.
#'  Default on julia one per free parameter, between 20 and 1000, and mize's
#'  default on stan.}
#'  \item{\code{stallretries}}{Both. Default 2. How many times a fit that
#'  stopped short of a maximum is continued. Stan restarts from new random
#'  values when the gradient exceeds \code{stalltol} per data point. Julia
#'  resumes from a better point found by its end-of-fit checks, or from where
#'  it stopped, and keeps the resumed run only if it improves the objective. 0
#'  turns it off. A julia fit with \code{maxiter = 0} is not resumed.}
#' }
#'
#' @section Starting values:
#' \describe{
#'  \item{\code{initsd}}{Both. Default 0.01. The sd of the random start, on the
#'  raw scale.}
#'  \item{\code{datastart}}{Julia. Default TRUE. Starting values for the
#'  diagonals of DRIFT, DIFFUSION, T0VAR and MANIFESTVAR are set from the scale
#'  of the data, using \code{log(1 + y)} for counts, and without using binary or
#'  ordinal indicators. If the log likelihood cannot be evaluated at the
#'  starting values, those of state dependent terms and random effect standard
#'  deviations are changed until it can, and a message says so. Supplied
#'  \code{inits} are always used as given.}
#'  \item{\code{flatretry}}{Julia. Default FALSE. When the optimiser leaves a
#'  parameter far out where the likelihood hardly changes with it, such as an
#'  auto-effect so fast or so slow that its value no longer matters, or a
#'  variance or random effect standard deviation at zero, TRUE optimises again
#'  from the starting values with that parameter held at the other side of its
#'  range, then lets it go. The better of the two
#'  results is kept. This happens before the standard errors are computed, and
#'  costs up to two more optimisations for each such parameter. With FALSE the
#'  fit names such parameters in a message, and \code{\link{ctFitFlatRetry}}
#'  does the same for a fit afterwards.}
#'  \item{\code{carefulfit}}{Both. Default TRUE. A first pass with ctsem's
#'  \code{normal(0,1)} priors on every raw parameter, to find starting values,
#'  after which the fit's own objective is maximised. Skipped with
#'  \code{priors = TRUE}, which has those priors already, and when
#'  \code{inits} are supplied. On julia it runs until it converges, for at
#'  most 200 iterations, and a number sets that limit. It keeps a fit from
#'  starting at a boundary, such as a correlation of one or a variance of
#'  zero. \code{fit$optim$carefulfit} records whether it ran.}
#' }
#'
#' @section The optimiser:
#' \describe{
#'  \item{\code{stochastic}}{Both. Start with ctsem's stochastic-gradient
#'  optimiser and finish with L-BFGS. \code{'auto'} does so above 50
#'  parameters. Default TRUE on stan, FALSE on julia. It can be much faster
#'  than L-BFGS alone on large, poorly conditioned models, and can also take a
#'  fit further toward a degenerate limit, such as a variance going to zero.
#'  \code{fit$optim$sgd_iterations} records it.}
#'  \item{\code{gradient}}{Julia. \code{'adjoint'} (reverse mode, the default)
#'  or \code{'forward'}. Both give the same gradient, and the cost of the
#'  adjoint does not grow with the number of parameters.}
#'  \item{\code{batch}}{Julia. Default FALSE. TRUE starts the optimiser on a
#'  random subset of the subjects and adds more as the fit needs them. Needs at
#'  least 80 subjects or top-level groups.}
#'  \item{\code{coreset}}{Julia. Default \code{'auto'}. Run parts of the
#'  optimisation on a weighted subset of the subjects (or of the top-level
#'  groups, with \code{intoverpop = 'laplace'}), chosen to reproduce the full
#'  gradient, and check each part against the full gradient. The fit finishes
#'  on all the data, so the estimates and standard errors use every subject.
#'  \code{'auto'} uses subsets for data with at least 200 subjects or top-level
#'  groups and 10,000 data cells (rows times manifest variables). On smaller
#'  data they save no time, and can change which of several maxima a fit
#'  reaches. \code{TRUE} uses them whenever they are expected to save
#'  gradients, \code{FALSE} never. \code{fit$optim$coreset_sizes} records
#'  them.}
#'  \item{\code{explosive_forward}}{Julia. Default FALSE. For a subject whose
#'  predictions grow more than 100-fold between observations (explosive
#'  dynamics over a long gap), compute its gradient in forward mode as a
#'  cross-check. The default reverse mode is accurate there too. The first
#'  such subject in a session compiles the filter again, which takes minutes
#'  for a large model. \code{fit$optim$explosive_passes} counts such subjects,
#'  and the fit warns when any is explosive at the estimate.}
#'  \item{\code{lbfgs_diagonal}}{Julia. Default TRUE. L-BFGS learns a separate
#'  scale for each parameter from the curvature (Gilbert and Lemarechal).
#'  FALSE uses one scale for all, which can be much slower on large models.
#'  Like \code{stochastic}, it can take a fit further toward a degenerate
#'  limit.}
#'  \item{\code{lbfgs_gll}}{Julia. Default 0. A window \code{W}: a step is
#'  accepted if it improves on the worst of the last \code{W} objective values
#'  (Grippo, Lampariello and Lucidi), which lets the fit cross a curved
#'  valley.}
#'  \item{\code{lbfgs_nonmonotone}}{Julia. Between 0 (the default) and 1. A step
#'  is accepted against a running average of recent objective values (Zhang
#'  and Hager).}
#'  \item{\code{initial_alpha}}{Julia. Default 0.1. The length of the first
#'  trial step, in raw units.}
#'  \item{\code{lbfgs_growth}}{Julia. Default 2. In each optimisation that
#'  starts without curvature information, or whose starting curvature (from
#'  \code{inits = fit}) gave a first step that had to be shortened, no step
#'  after the first moves a parameter more than
#'  this many times the largest move that parameter has made so far (or a
#'  tenth of the largest move of any parameter, if that is larger). This keeps
#'  the first steps short while the rest of the model settles, which can stop
#'  factor loadings from changing sign early on. 0 removes the limit.}
#'  \item{\code{precondition}}{Julia. Default FALSE. TRUE sets L-BFGS's initial
#'  scaling of each parameter from the model's transforms, instead of learning
#'  it from the curvature. This can make fits whose intercepts start far from
#'  the data end in worse optima.}
#'  \item{\code{saem}}{Julia, \code{intoverpop = 'laplace'}. Default FALSE.
#'  Start with SAEM, which samples the random effects from their conditional
#'  distribution instead of integrating them with the Laplace approximation.
#'  The usual optimiser then finishes on the Laplace objective, so the
#'  estimate is usually the same as without SAEM, but SAEM can lead to a
#'  different maximum when the objective has more than one. Because SAEM's
#'  result has Monte Carlo error, the fit also runs once from its usual start
#'  without SAEM, and keeps the maximum with the higher log posterior after
#'  the Laplace approximation is corrected by quadrature.
#'  \code{fit$optim$saem_guard} records both. For a more accurate estimate
#'  than the Laplace approximation gives, sample with \code{sample = TRUE}.
#'  A number sets the maximum number of SAEM iterations (TRUE is 10000).
#'  \code{fit$optim$saem_iterations}, \code{saem_settled}, \code{saem_trend},
#'  \code{saem_chains}, \code{saem_acceptance} and \code{saem_trace} record
#'  the SAEM run.}
#'  \item{\code{saem_proposal}}{Julia. SAEM's proposal, \code{'rw'} or
#'  \code{'laplace'}.}
#'  \item{\code{restarts}}{Julia. Default 0. The number of random restarts for
#'  a fit that has not converged after its other corrections, typically
#'  because the likelihood has more than one maximum. Each starts from the
#'  fit's own start plus normal noise with sd \code{restartsd} (default 1) on
#'  the raw scale, and the best result is kept. Restarts run in worker
#'  processes when \code{cores > 1} and the fit took more than 30 seconds. Not
#'  used when \code{inits} or \code{maxiter} were supplied.
#'  \code{fit$optim$restarts} records each start.}
#' }
#'
#' @section Newton steps and convergence checks (julia):
#' \describe{
#'  \item{\code{newton}}{Default TRUE. Take Newton steps near the maximum,
#'  with the exact Hessian, updated after each step and computed again when
#'  progress slows. The Hessian at the end is used for the convergence check
#'  and the standard errors. The steps also move away from a saddle point
#'  along the direction of negative curvature, and test directions with no
#'  curvature. With \code{intoverpop = 'laplace'} they run only when the fit
#'  is certified (\code{certify}). The value may name the curvature the steps
#'  use: \code{'chord'} (the default except as below), \code{'exact'} (a new
#'  Hessian whenever a step makes slow progress), \code{'subset'}, or
#'  \code{'krylov'} (the outer product of the subjects' scores, corrected by
#'  Hessian-vector products at each step, with the exact Hessian computed at
#'  the end). \code{'krylov'} is the default with
#'  \code{intoverpop = 'laplace'} when the exact Hessian would cost at least
#'  200 gradients. \code{fit$optim$newton_steps} records the steps, and
#'  \code{newton_krylov_products} the gradients the Krylov steps used.}
#'  \item{\code{certify}}{Default TRUE. Check from the curvature that the fit
#'  has converged. \code{estonly} also skips it.}
#'  \item{\code{gaptol}}{Default \code{5e-5}. The fit continues while the
#'  curvature at the estimate predicts more than this gain in the objective.
#'  The default corresponds to 0.01 standard errors from the maximum, close
#'  enough that the Hessian at the estimate is the Hessian at the maximum. A
#'  smaller value, such as \code{1e-6}, holds the estimate closer still.}
#'  \item{\code{hessianreuse}}{Default 0.3. How far, in standard errors, the
#'  estimate may be from where a Hessian was computed for that Hessian still
#'  to give the standard errors. A Hessian from this far away adds roughly
#'  this fraction to the error of the standard errors. It is computed again
#'  at the estimate if the curvature there, along the direction with the
#'  largest standard error, differs from it by more than this fraction.
#'  Computing a new one costs a gradient per parameter, or two with
#'  \code{intoverpop = 'laplace'}. 0 always computes it at the estimate.}
#'  \item{\code{innergaptol}}{The gain that a less reliable prediction (from
#'  L-BFGS, or from a Newton step on a Hessian computed elsewhere) must fall
#'  below for the fit to stop. By default a hundredth of \code{gaptol}. A gain
#'  predicted by the exact Hessian at the estimate is compared with
#'  \code{gaptol} itself.}
#'  \item{\code{overshoot}}{\code{'magnitude'} (the default),
#'  \code{'saturation'} or \code{'off'}. Which directions are pulled back
#'  after a fit, to test whether it stopped at a maximum.}
#'  \item{\code{stallwindow}, \code{stallratio}, \code{stallcooldown}}{The
#'  stall check (defaults 80, 0.001 and 30). The number of iterations over
#'  which a fit's gain is measured (a gain of half a unit of log likelihood or
#'  less starts a search for a transform that has gone flat), how much of its
#'  responsiveness a transform must have lost to count as the reason the fit
#'  stopped, and how many iterations the check waits after finding a fit slow
#'  but not stuck.}
#'  \item{\code{escapepin}}{Default FALSE. When the optimiser restarts from a
#'  point where it pulled some parameters back, hold those parameters fixed
#'  while the others are optimised, then free them. The \code{flatretry}
#'  restart always does this.}
#' }
#'
#' @section Laplace approximation (julia, \code{intoverpop = 'laplace'}):
#' \describe{
#'  \item{\code{laplace_inner_maxiter}, \code{laplace_inner_tol}}{Defaults 200
#'  and \code{1e-10}. Iteration limit and tolerance for finding each subject's
#'  (or group's) random-effect mode. Raise the first when the fit reports
#'  modes that did not converge. The tolerance applies to the gradient, and is
#'  at least \code{1e-10 * (1 + abs(value))}.}
#'  \item{\code{laplace_onestep}}{\code{FALSE} (the default) or \code{TRUE}.
#'  Where the Kalman filter can integrate a subject's random effects on
#'  initial means, intercepts or predictor effects exactly, given the
#'  subject's other random effects, it does, and the Laplace approximation
#'  covers only the others. \code{TRUE} uses one Laplace approximation over
#'  all of them instead. With random dynamics (a random drift or diffusion)
#'  the default is more accurate. Models whose dynamics depend on the state
#'  always use the single approximation, and \code{ctModelImprove()} and
#'  \code{ctScoreTest()} use it too when comparing such a model with one that
#'  does not.}
#'  \item{\code{laplace_soft_directions}}{\code{'quadrature'} (the default) or
#'  \code{'logdet_floor'}. How to integrate a subject's random effects in a
#'  direction where their posterior is flatter than the prior, where the plain
#'  Laplace approximation overstates the likelihood. \code{'quadrature'}
#'  integrates the flattest direction with a three-point quadrature when the
#'  curvature has an eigenvalue below 0.7, blending into plain Laplace between
#'  0.2 and 0.7. \code{'logdet_floor'} floors the log determinant at zero.
#'  Recorded in \code{fit$laplace$soft_directions} and used by every function
#'  that rebuilds the objective, and \code{fit$laplace$conditioning} counts
#'  such subjects. Also applies to the optimisation that a sampled fit
#'  (\code{sample = TRUE}) starts its chains from.}
#' }
#'
#' @section Uncertainty:
#' \describe{
#'  \item{\code{uncertainty}}{Both. Default \code{'hessian'}
#'  (\code{'sandwich'} with subject weights on julia). The uncertainty method
#'  computed when the optimiser ends, as in \code{\link{ctFitUncertainty}}.
#'  The default is meant for building a model, with the checks below. For
#'  intervals to report, sample with \code{ctFitUncertainty(fit, 'sample')}.
#'  \code{'sample'} is not accepted here. Use \code{sample = TRUE}, or
#'  \code{ctFitUncertainty(fit, 'sample')} after the fit.}
#'  \item{\code{checks}}{Julia. Default \code{TRUE}, which runs the checks
#'  below, as the \code{checks} argument of \code{\link{ctFitUncertainty}}
#'  does. \code{FALSE} runs none, and any of \code{'randomeffects'},
#'  \code{'categorical'}, \code{'intervals'} and \code{'maximum'} runs those
#'  named. The first three do not run with \code{estonly}. The
#'  random-effects check (with \code{intoverpop = 'laplace'}) scores the
#'  Laplace approximation for every subject at draws of its random effects,
#'  and warns if integrating them exactly would move an estimate by 0.1
#'  standard errors or more. The warning gives the size of the move when it
#'  is below one standard error, and how far the Laplace log likelihood is
#'  from the integrated one, and points to
#'  \code{ctFitUncertainty(fit, intoverpop = 'quadrature')} and to sampling.
#'  When the check runs, \code{fit$estimate$loglik} is the Laplace log
#'  likelihood corrected by the check, with \code{loglik_se} its standard
#'  error, \code{loglik_laplace} the uncorrected value, and
#'  \code{loglik_method} \code{'checked'}. Models whose random effects enter
#'  linearly pass at once. If the optimiser stopped where the Laplace
#'  approximation for some subjects jumps, the fit warns instead and names
#'  them. \code{fit$laplace$correction} records the check, and
#'  \code{fit$laplace$correction$check$shift} the move of each parameter in
#'  standard errors. The categorical check is described in
#'  \code{\link{ctFitUncertainty}}. With
#'  \code{sample = TRUE}, sampling the joint posterior, the check is made
#'  on the fit that places the chains, and where it finds a move of a
#'  standard error or more the model is fitted again with
#'  \code{intoverpop = 'variational'} and the chains start there. The interval check
#'  (with \code{uncertainty = 'hessian'}) tests whether the normal
#'  approximation from the Hessian matches the posterior, and says so in a
#'  message and in \code{summary()} where it does not. With
#'  \code{intoverpop = 'quadrature'} it uses the refined fit, and can then
#'  take longer than the refinement. \code{checks = 'randomeffects'} leaves it
#'  out. The maximum check (with \code{sample = TRUE}, sampling the joint
#'  posterior) looks at where the sampler's first draws are centred. If that
#'  is far from the estimate it optimises from there, and if this reaches a
#'  higher log posterior the model is fitted again from that point before
#'  sampling. \code{fit$sample$maximumcheck} records the check, and
#'  \code{fit$sample$nomaximumcheck} the reason if it was not made. With
#'  \code{optimize = FALSE} there is no fit to check and none of these run.}
#'  \item{\code{uncertaintyDraws}, \code{finishsamples},
#'  \code{uncertaintyControl}}{Both. The \code{draws} argument of
#'  \code{ctOptimUncertainty} (default \code{'auto'}), and the
#'  \code{finishsamples} (1000) and \code{control} arguments of
#'  \code{ctFitUncertainty}.}
#'  \item{\code{accuracy}, \code{sampleControl}}{Julia. A target accuracy in
#'  posterior standard deviations, off by default. After the uncertainty
#'  method has run, its estimate of its own error is compared with this, and
#'  if it falls short, or gives none, the fit is sampled to that accuracy
#'  (\code{control$accuracy} in \code{ctFitUncertainty}).
#'  \code{sampleControl} holds the other sampler settings for that run.}
#'  \item{\code{estonly}}{Both. Default FALSE. Point estimates only, without a
#'  Hessian, so there are no standard errors and no convergence check. With
#'  \code{intoverpop = 'laplace'} there are also no Newton steps and no
#'  random-effects check.}
#' }
#'
#' @section Progress and output (julia):
#' \describe{
#'  \item{\code{callback}}{A function called while the fit runs, with
#'  arguments \code{(iteration, total, objective, gradient_norm, parameters)},
#'  where \code{parameters} is the raw parameter vector. A function with only
#'  the first four arguments is called with four. It is called at regular time
#'  intervals and once at the end, for example to show progress in a front
#'  end. An error inside it disables it, with a warning.
#'  \code{fit$optim$stages} has a row for each optimiser run of the fit.
#'  \code{fit$optim$trace} holds every iteration of the last one, and
#'  \code{plot(fit, types = 'trace')} plots it. To save a checkpoint to resume from,
#'  use \code{checkpoint}.}
#'  \item{\code{checkpoint}}{A file path. While the fit optimises, its current
#'  point is saved there every \code{checkpoint_every} seconds (default 60)
#'  and at the end of each stage, together with the random-effect modes (with
#'  \code{intoverpop = 'laplace'}) and the smoothing parameters of any smooth
#'  terms. Each exact Hessian the fit computes is saved beside it
#'  (\code{<checkpoint>.hessian}). If the file already exists, the fit starts
#'  from it, so running the same call again resumes an interrupted fit,
#'  including its modes, smoothing parameters and Hessian. A file written for
#'  a different model stops the fit instead of being overwritten.}
#'  \item{\code{progress}}{Force the progress line on or off.}
#'  \item{\code{tipredMissing}}{How missing values of time independent
#'  predictors are handled. Each missing value gets a normal distribution from
#'  a regression on the other TI predictors, the means of any time dependent
#'  predictors, and the group above the subject. \code{'integrate'}, the
#'  default, integrates over that distribution together with the subject's
#'  random effects, and samples the value when sampling. \code{'impute'} sets
#'  the value to the mean of the distribution, which is faster but biased when
#'  whether a value is missing depends on the subject's data. With
#'  \code{intoverpop = 'augmented'} or SAEM, missing values are set to the mean
#'  when optimizing. \code{ctFitUncertainty(fit, 'sample')} uses the fit's
#'  setting, and its \code{control$tipredMissing} overrides it.}
#'  \item{\code{tipredMissingIncludeOutcome}}{Default FALSE. TRUE adds each
#'  subject's means and standard deviations of the manifest variables to that
#'  regression. The data are then used twice, which makes the predictors'
#'  effects too large and their intervals too narrow.}
#'  \item{\code{saveEffects}}{A sampling setting, read here for older scripts.
#'  Use \code{sampleControl$saveEffects}.}
#' }
#'
#' @section Stan only:
#' \describe{
#'  \item{\code{nsubsets}, \code{subsamplesize}, \code{lproughnesstarget},
#'  \code{stochasticTolAdjust}, \code{parsteps}}{Tuning of stan's
#'  stochastic-gradient optimiser and its stepwise phase.}
#'  \item{\code{stalltol}}{Default 0.01. The gradient per data point above which
#'  stan calls a fit stalled and restarts it (see \code{stallretries}).}
#' }
#'
#' @seealso \code{\link{ctFit}}, \code{\link{ctFitUncertainty}},
#' \code{\link{plot.ctJuliaFit}}.
#' @name ctOptimControl
NULL
