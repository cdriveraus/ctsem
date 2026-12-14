suppressWarnings(suppressPackageStartupMessages(library(ctsem)))

# `T0VARredundancies()` (R/ctFit.R) fixes the free T0VAR cells that indvarying
# T0MEANS makes redundant. It has to clear the `<TIpred>_effect` columns along
# with `param`, `transform` and `indvarying`, because `ctStanData()` reads those
# columns for every row of a matrix with no free-parameter filter: a stale
# effect puts T0VAR into `standata$subindices`, and stan then builds a
# per-subject T0VAR whose value cannot vary by subject -- the same answer,
# computed once per subject. The julia path reused the same cells for its
# population parameters and the stale flag was worse there; see
# test-backend-priors-scores.R.
#
# The column holds a character spec rather than a logical (R/ctTipredEffect.R),
# so ask `.ctTipredEffectActive()` instead of testing it directly: a cell
# written `TI1=4.3` is an active effect, and `any()` on that string is NA.
#
# The T0VAR slot of `subindices` is indexed by the matrix code from
# `.ctMatricesList()$base` (R/ctModelWriter.R), which is 8. T0MEANS is 1.
.t0varred_T0VAR_slot <- 8L
.t0varred_T0MEANS_slot <- 1L

# tipredDefault = TRUE gives every free cell an effect, T0VAR's among them,
# which is what T0VARredundancies() has to clear.
.t0varred_model <- function(...) {
  suppressMessages(ctModel(type = "ct", n.latent = 2, n.manifest = 2,
    manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), MANIFESTVAR = diag(.2, 2), MANIFESTMEANS = matrix(0, 2, 1),
    n.TIpred = 1, TIpredNames = "TI1", tipredDefault = TRUE, ...))
}

.t0varred_data <- function() {
  set.seed(3)
  do.call(rbind, lapply(1:10, function(i) data.frame(id = i, time = 0:4,
    Y1 = rnorm(5), Y2 = rnorm(5), TI1 = rep(rnorm(1), 5))))
}

.t0varred_standata <- function(model) {
  suppressMessages(ctFit(.t0varred_data(), model, backend = "stan",
    fit = FALSE, priors = FALSE, verbose = 0))$standata
}

# The free T0VAR cells, and whether each still carries an active TI effect.
.t0varred_free <- function(model) {
  which(model$pars$matrix == "T0VAR" & is.na(model$pars$value))
}
.t0varred_active <- function(pars, rows) {
  ctsem:::.ctTipredEffectActive(pars[rows, "TI1_effect"])
}

test_that("T0VARredundancies clears the TI effect flags on the cells it fixes", {
  m <- .t0varred_model()
  free <- .t0varred_free(m)
  expect_gt(length(free), 0)
  expect_true(all(.t0varred_active(m$pars, free)))  # candidates before fixing

  red <- ctsem:::T0VARredundancies(m)
  expect_true(all(is.na(red$pars$param[free])))
  expect_true(all(is.na(red$pars$transform[free])))
  expect_false(any(red$pars$indvarying[free]))
  expect_false(any(.t0varred_active(red$pars, free)))
})

# A cell can carry a fixed effect size or an effect name, not just TRUE
# (R/ctTipredEffect.R). Those are the specs a user writes to generate data or to
# constrain two parameters to one effect, and they have to be cleared too -- a
# T0VAR cell that is no longer a parameter cannot carry either.
test_that("T0VARredundancies clears a fixed-value and a named TI effect spec", {
  m <- .t0varred_model(T0VAR = matrix(c("t0var11||||TI1=4.3", 0,
    "t0var21||||TI1=sharedeffect", "t0var22"), 2, 2, byrow = TRUE))
  free <- .t0varred_free(m)
  expect_setequal(m$pars$TI1_effect[free], c("4.3", "sharedeffect", "TRUE"))

  red <- ctsem:::T0VARredundancies(m)
  expect_false(any(.t0varred_active(red$pars, free)))
})

test_that("fixed T0VAR cells do not ask stan for a per-subject T0VAR", {
  skip_on_cran()
  sd <- .t0varred_standata(.t0varred_model())
  expect_equal(sd$subindices[.t0varred_T0VAR_slot], 0L)
  # not a blanket zero -- T0MEANS does still vary by subject in this model
  expect_equal(sd$subindices[.t0varred_T0MEANS_slot], 1L)
})

test_that("a T0VAR that stayed free still gets a per-subject T0VAR", {
  skip_on_cran()
  m <- .t0varred_model()
  m$pars$indvarying <- FALSE  # nothing left for T0VARredundancies to fix
  sd <- .t0varred_standata(m)
  expect_equal(sd$subindices[.t0varred_T0VAR_slot], 1L)
})

# T0cov is two covariances in one matrix, and the indices interleave.
#
# The population block is indexed by `intoverpopindvaryingindex`, and for an
# individually varying T0MEANS that index is the *main latent state* -- no
# carrier state is appended for it. So with eta1 varying and eta2 not, row 1 of
# T0cov comes from RAWPOPVAR and row 2 from T0VAR, and a random effect on a
# non-T0MEANS cell adds a third row from RAWPOPVAR after the latents. Getting
# that mapping wrong reads a plausible covariance out of the wrong matrix, so
# it is checked directly, at a fixed raw vector, with no optimiser involved.
# One varying T0MEANS, whose state carries natural units, and one varying CINT,
# which gets an appended carrier in raw units. That pair is what makes the
# state-unit conversion visible: the two scales are 10 and 1, so a conversion
# applied, omitted or doubled shows up differently in every cell of the block.
#
# A function rather than inline, because the julia test below has to run the
# same fixture. Two copies of a model this specific would drift, and a
# conversion test comparing two backends on two models is not one.
.t0varred_popmodel <- function() {
  suppressMessages(ctModel(type = "ct", n.latent = 2, n.manifest = 2,
    manifestNames = c("Y1", "Y2"), latentNames = c("eta1", "eta2"),
    LAMBDA = diag(2), MANIFESTVAR = diag(.2, 2),
    MANIFESTMEANS = matrix(0, 2, 1),
    # eta1 varies, eta2 does not; and a non-T0MEANS effect that does get its
    # own appended state.
    T0MEANS = matrix(c("t0a||TRUE", 0), 2, 1),
    CINT = matrix(c("b1||TRUE", 0), 2, 1),
    T0VAR = matrix(c("t0v11", 0, "t0v21", "t0v22"), 2, 2, byrow = TRUE),
    DRIFT = matrix(c("dr1", 0, 0, "dr2"), 2, 2)))
}

.t0varred_popdata <- function() {
  set.seed(4)
  data.frame(id = rep(1:8, each = 4), time = rep(0:3, 8),
    Y1 = stats::rnorm(32), Y2 = stats::rnorm(32))
}

test_that("T0cov takes the main latents from T0VAR and the population block from RAWPOPVAR", {
  skip_on_cran()
  skip_if_not_installed("rstan")

  model <- .t0varred_popmodel()
  data <- .t0varred_popdata()

  prep <- suppressMessages(suppressWarnings(
    ctFit(data, model, fit = FALSE, cores = 1L, verbose = 0L, backend = 'stan')))
  sdat <- prep$standata
  popidx <- as.integer(sdat$intoverpopindvaryingindex)
  # eta1 is a varying T0MEANS, so the population block starts at state 1
  # rather than after the latents. That is the overlap this test exists for.
  expect_true(1L %in% popidx)
  expect_false(2L %in% popidx)
  expect_equal(length(popidx), 2L)

  sf <- ctsem:::stan_reinitsf(ctsem:::stanmodels$ctsm, sdat)
  npar <- rstan::get_num_upars(sf)
  set.seed(9)
  cp <- rstan::constrain_pars(sf, stats::rnorm(npar, 0, .4))
  grab <- function(x) if (length(dim(x)) == 3) x[1, , ] else drop(x)
  T0cov <- grab(cp$pop_T0cov)
  popcov <- grab(cp$rawpopcov)

  # The population block is the constructed RAWPOPVAR with the state-unit
  # conversion applied, once, at the line that places it.
  #
  # Each state has a scale: 10 for a varying T0MEANS, whose state carries
  # natural units, and 1 for an appended carrier, which keeps raw units
  # because the augmentation writes its T0MEANS with the identity transform
  # and the cell reading the state does the scaling.
  #
  # `rawpopcov`, `rawpopcorr` and `rawpopcovchol` are all on the raw parameter
  # scale -- a vector called raw holds raw units for every entry -- and
  # `ctsm.stan` converts where it writes the block:
  #
  #     T0cov[idx, idx] = quad_form_diag(rawpopcov, popstatescale)
  #
  # with `_place_population_block!` doing the same in the engine, so the two
  # backends are one statement. That is `a38202fd`, and this is the stan-side
  # assertion of it.
  #
  # It used to be the other way: the factor folded into `rawpopsd`, which buys
  # the row and column scaling free through sd_i sd_j corr_ij and costs the
  # meaning of the parameter -- generated quantities then divided it back out
  # to report popsd, and a test needed a scale vector to divide by. Two
  # compensations for one convenience. This test was written against that
  # convention and kept asserting it afterwards, so it read `T0cov`'s block as
  # equal to `rawpopcov` outright and failed by exactly the conversion: 100 on
  # the varying T0MEANS' variance, 10 on its covariance with the carrier, 1 on
  # the carrier's own. The comment that stood here explained the old design as
  # though it were current, which is the more expensive half of being stale.
  ms <- sdat$matsetup
  mv <- sdat$matvalues
  t0meansrows <- which(ms[, 7] == .t0varred_T0MEANS_slot & ms[, 2] == 1L)
  scale <- vapply(popidx, function(state) {
    ri <- t0meansrows[ms[t0meansrows, 1] == state][1L]
    if (is.na(ri)) 1 else mv[ri, 2] * mv[ri, 3]
  }, numeric(1))
  expect_equal(scale[1], 10, tolerance = 1e-8)   # eta1's T0MEANS
  expect_equal(scale[2], 1, tolerance = 1e-8)    # b1's carrier
  block <- popcov[seq_along(popidx), seq_along(popidx), drop = FALSE]
  # `outer`, not `diag(scale) %*% block %*% diag(scale)`: the two agree here
  # and `diag()` of a length-one scale would build an identity matrix instead
  # of a 1x1 one, so the elementwise form is right whatever `popidx` holds.
  expect_equal(T0cov[popidx, popidx], block * outer(scale, scale),
    tolerance = 1e-12)
  # And the conversion is applied once, not twice: scaling the block a second
  # time cannot also match. Without this the assertion above is satisfied by
  # any number of conversions as long as the test applies the same number.
  expect_false(isTRUE(all.equal(T0cov[popidx, popidx],
    block * outer(scale, scale)^2, tolerance = 1e-12)))
  # The correlation is what a user reads and is scale free, so it must match
  # regardless of the units above.
  expect_equal(cov2cor(T0cov[popidx, popidx]), cov2cor(block),
    tolerance = 1e-10)
  # eta2 keeps its own T0VAR variance, which RAWPOPVAR knows nothing about
  expect_gt(T0cov[2, 2], 0)
  # and the pair spanning both matrices is the disabled off-diagonal: zero,
  # because RAWPOPVAR does not span it and T0VAR was told not to state it
  expect_equal(T0cov[1, 2], 0, tolerance = 1e-12)
  expect_equal(T0cov[2, 1], 0, tolerance = 1e-12)
  # T0cov stays a covariance matrix across the join
  expect_true(all(is.finite(T0cov)))
  expect_gt(min(eigen(T0cov, symmetric = TRUE, only.values = TRUE)$values), 0)
})

# The rule is level-specific and that is load-bearing.
#
# A T0MEANS that varies over studies but not over subjects must KEEP its
# T0VAR: within a study every subject shares that T0MEANS, so T0VAR is still
# what disperses their initial states, and the study effect moves the whole
# study rather than widening any individual. Disabling on "varies at any
# level" would delete a parameter the data can identify, and nothing else in
# the suite would notice.
#
# Note that T0MEANS is indvarying by default, at every level, so each case
# states its levels explicitly -- leaving one alone tests the both-levels case
# twice, which is how this test first came out green for the wrong reason.
test_that("only a subject level T0MEANS random effect disables T0VAR", {
  skip_on_cran()
  mk <- function() suppressMessages(ctModel(type = "ct", n.latent = 2,
    n.manifest = 2, manifestNames = c("Y1", "Y2"),
    latentNames = c("eta1", "eta2"), LAMBDA = diag(2),
    MANIFESTVAR = diag(.2, 2), MANIFESTMEANS = matrix(0, 2, 1),
    DRIFT = matrix(c("dr1", 0, 0, "dr2"), 2, 2),
    T0MEANS = matrix(c("t0a", 0), 2, 1),
    T0VAR = matrix(c("t0v11", 0, "t0v21", "t0v22"), 2, 2, byrow = TRUE),
    id = c("id", "study")))

  m <- mk()
  # the higher level is expressible at all, which the rest of this depends on
  expect_true("indvarying_study" %in% names(ctsem:::.ctResolveLevels(m)$pars))
  expect_identical(m$groupIDnames, "study")

  nfree <- function(mm) sum(mm$pars$matrix %in% "T0VAR" & is.na(mm$pars$value))

  none <- mk(); none$pars$indvarying[none$pars$param %in% "t0a"] <- FALSE
  subj <- mk(); subj$pars$indvarying[subj$pars$param %in% "t0a"] <- "id"
  study <- mk(); study$pars$indvarying[study$pars$param %in% "t0a"] <- "study"

  expect_equal(nfree(suppressMessages(ctsem:::T0VARredundancies(none))),
    nfree(none))
  expect_lt(nfree(suppressMessages(ctsem:::T0VARredundancies(subj))),
    nfree(subj))
  expect_equal(nfree(suppressMessages(ctsem:::T0VARredundancies(study))),
    nfree(study))

  # and precisely: the subject level case drops eta1 row and column, keeping
  # eta2 own variance, which RAWPOPVAR knows nothing about
  out <- suppressMessages(ctsem:::T0VARredundancies(subj))
  kept <- out$pars[out$pars$matrix %in% "T0VAR" & is.na(out$pars$value), ]
  expect_identical(as.character(kept$param), "t0v22")

  # An effect at *both* levels behaves exactly like the subject-only case, and
  # that is the answer to the question a reader is most likely to get wrong.
  # The marginal initial covariance over all individuals is indeed T0VAR plus
  # the subject effects plus the study effects, but T0cov is not the marginal:
  # it is conditional on the levels above it. A study effect reaches an
  # individual by moving that individual's T0MEANS, so counting it in T0cov
  # too would count it twice. Adding a study level on top therefore changes
  # nothing about which T0VAR cells survive.
  both <- mk()
  both$pars$indvarying[both$pars$param %in% "t0a"] <- TRUE
  bothout <- suppressMessages(ctsem:::T0VARredundancies(both))
  bothkept <- bothout$pars[bothout$pars$matrix %in% "T0VAR" &
    is.na(bothout$pars$value), ]
  expect_identical(as.character(bothkept$param), "t0v22")
  expect_equal(bothout$pars$value[bothout$pars$matrix %in% "T0VAR"],
    out$pars$value[out$pars$matrix %in% "T0VAR"])
})

test_that("the julia engine places the population block with the same conversion", {
  skip_without_julia()
  skip_if_not_installed("rstan")

  # The gap this closes. `a38202fd` moved the state-unit conversion to the line
  # that writes the block and says "the two backends are now the same
  # statement", with `_place_population_block!` doing on the engine side what
  # `quad_form_diag(rawpopcov, popstatescale)` does in `ctsm.stan`. Until this,
  # the test above was the only thing in the repo asserting that conversion at
  # all, on either backend -- nothing else matches `popstatescale`,
  # `population_scale` or `_place_population_block!`.
  #
  # `test-stan-julia-parity.R` already agrees the two backends' *likelihoods*
  # for a T0MEANS-indvarying parameter with non-unit meanscale, and that is a
  # different claim. The filter builds its own population block; the matrix a
  # user reads is built again in `_ctsem_pack_matrices!`. An error there leaves
  # the likelihood, the estimates and the gradients all correct and only what
  # is reported wrong, which is the shape of the matsetup defect CLAUDE.md
  # records and the reason a green likelihood parity run says nothing here.
  model <- .t0varred_popmodel()
  data <- .t0varred_popdata()

  stan_spec <- suppressMessages(suppressWarnings(ctFit(data, model,
    backend = "stan", fit = FALSE, priors = FALSE, cores = 1L, verbose = 0L)))
  # The augmented route by name: it is the one whose engine places the block.
  julia_spec <- suppressMessages(suppressWarnings(ctFit(data, model,
    backend = "julia", fit = FALSE, priors = FALSE, cores = 1L, verbose = 0L,
    intoverpop = "augmented")))

  sf <- ctsem:::stan_reinitsf(ctsem:::stanmodels$ctsm, stan_spec$standata)
  npar <- rstan::get_num_upars(sf)
  # The two unconstrained vectors are the same vector, which is what lets one
  # raw draw be pushed through both reporting paths. Asserted rather than
  # assumed: if the parameter counts ever diverge, everything below compares
  # two different points and would still mostly agree.
  expect_equal(max(c(julia_spec$parameter_table$parnumber,
    julia_spec$ti_effects$coefficient), na.rm = TRUE), npar)

  set.seed(9)
  raw <- stats::rnorm(npar, 0, .4)
  grab <- function(x) if (length(dim(x)) == 3) x[1, , ] else drop(x)
  stan_T0cov <- grab(rstan::constrain_pars(sf, raw)$pop_T0cov)

  # `trim = FALSE`: trimming drops the appended carrier rows, which is exactly
  # the half of the matrix this is about.
  julia_T0cov <- suppressMessages(suppressWarnings(
    ctsem:::ctBackendParMatrices(julia_spec, raw = raw, trim = FALSE)$T0cov))

  expect_equal(dim(julia_T0cov), dim(stan_T0cov))
  expect_equal(as.numeric(julia_T0cov), as.numeric(stan_T0cov), tolerance = 1e-8)

  # And the population block specifically, so a failure says whether the
  # disagreement is there or in the main latents' T0VAR.
  popidx <- as.integer(stan_spec$standata$intoverpopindvaryingindex)
  expect_equal(length(popidx), 2L)
  expect_equal(julia_T0cov[popidx, popidx], stan_T0cov[popidx, popidx],
    tolerance = 1e-8)
  # Not by accident of both being zero, or of the scales both being 1: the
  # block has to carry the 10 and the 1, so its two diagonal entries differ by
  # about two orders of magnitude.
  diagonal <- diag(julia_T0cov[popidx, popidx])
  expect_true(all(diagonal > 0))
  expect_gt(max(diagonal) / min(diagonal), 10)
})

test_that("a Laplace fit with MANIFESTVAR fixed at zero evaluates with random T0MEANS", {
  skip_without_julia()
  # Given a subject's effects the Laplace route knows its initial state, so the
  # disabled T0VAR diagonal is all that is left of that state's variance. With
  # no measurement error it is also all the first observation's innovation
  # variance. At sd 1e-6 (variance 1e-12) every subject's inner mode failed to
  # converge and the fit stopped at its starting values. At the floor's sd
  # 1e-3 two units did, from this fit's start: a curvature of 1e7 held their
  # gradient's roundoff above the tolerance, with a step of 3e-17, until the
  # inner solve stopped on its step as well.
  set.seed(4)
  data <- do.call(rbind, lapply(1:12, function(i) {
    y <- stats::filter(stats::rnorm(8), 0.6, method = "recursive") + stats::rnorm(1)
    data.frame(id = i, time = 0:7, Y1 = as.numeric(y))
  }))
  model <- suppressMessages(ctModel(type = "ct", manifestNames = "Y1",
    latentNames = "eta1", LAMBDA = matrix(1), MANIFESTVAR = matrix(0),
    MANIFESTMEANS = matrix(0), T0MEANS = matrix("t0m"),
    DRIFT = matrix("drift||TRUE"), DIFFUSION = matrix("diff")))
  model$pars$indvarying <- model$pars$param %in% c("t0m", "drift")
  fit <- suppressMessages(suppressWarnings(ctFit(data, model, backend = "julia",
    priors = TRUE, cores = 1L, optimcontrol = list(estonly = TRUE))))
  expect_identical(fit$args$resolved$intoverpop, "laplace")
  expect_true(is.finite(fit$estimate$loglik))
})

# One subject: free T0VAR cells are fixed, at a hundredth of the variable's sd
# on the latents a continuous or censored variable without measurement error
# loads on, and 0.001 elsewhere. At 0.001 such a variable's first observation
# held one combination of the parameters with a curvature near 1e8 (the
# manual's sunspots model), and the interval check misread the weakest
# directions.
.t0var_single <- function(..., manifestsd = c(Y1 = 20, Y2 = 1, Y3 = 1)) {
  m <- suppressMessages(ctModel(type = "ct", n.latent = 3, n.manifest = 3,
    manifestNames = c("Y1", "Y2", "Y3"), latentNames = c("eta1", "eta2", "eta3"),
    LAMBDA = matrix(c(1, "l12", 0, 0, 1, 0, 0, 0, 1), 3, 3, byrow = TRUE), ...))
  msg <- character()
  ctm <- withCallingHandlers(ctsem:::.ctFitModelSetup(m, nsubjects = 1L,
    manifestsd = manifestsd, checks = FALSE, fit = FALSE)$ctm,
    message = function(e) { msg <<- c(msg, conditionMessage(e)); invokeRestart("muffleMessage") })
  p <- ctm$pars[ctm$pars$matrix %in% "T0VAR", ]
  list(sd = setNames(as.numeric(p$value[p$row == p$col]), ctm$latentNames[p$row[p$row == p$col]]),
    offdiag = as.numeric(p$value[p$row != p$col]),
    msg = grep("T0VAR", msg, value = TRUE))
}

test_that("one subject widens the initial sd only where a variable has no measurement error", {
  # Y1 has no measurement error and loads on eta1 and eta2.
  r <- .t0var_single(MANIFESTVAR = diag(c(0, 0.5, 0.5)))
  expect_equal(r$sd, c(eta1 = 0.2, eta2 = 0.2, eta3 = 0.001))
  expect_true(all(r$offdiag == 0))
  expect_match(r$msg, "initial sds of eta1 0.2, eta2 0.2, eta3 0.001", fixed = TRUE)
  expect_match(r$msg, "Latents measured by Y1, which has no measurement error, get a hundredth of its sd",
    fixed = TRUE)

  # Two such variables: a latent both load on takes the larger scale.
  r <- .t0var_single(MANIFESTVAR = diag(c(0, 0, 0.5)))
  expect_equal(r$sd, c(eta1 = 0.2, eta2 = 0.2, eta3 = 0.001))
  r <- .t0var_single(MANIFESTVAR = diag(c(0, 0, 0.5)),
    manifestsd = c(Y1 = 20, Y2 = 50, Y3 = 1))
  expect_equal(r$sd, c(eta1 = 0.2, eta2 = 0.5, eta3 = 0.001))

  # Every variable with measurement error.
  r <- .t0var_single(MANIFESTVAR = diag(0.5, 3))
  expect_equal(r$sd, c(eta1 = 0.001, eta2 = 0.001, eta3 = 0.001))
  expect_match(r$msg, "initial sd 0.001. Set T0VAR", fixed = TRUE)

  # A binary item brings its own noise to the first observation.
  r <- .t0var_single(MANIFESTVAR = diag(c(0, 0.5, 0.5)), manifesttype = c(1, 0, 0))
  expect_equal(r$sd, c(eta1 = 0.001, eta2 = 0.001, eta3 = 0.001))

  # A T0VAR the user fixed is left as it is.
  r <- .t0var_single(MANIFESTVAR = diag(c(0, 0.5, 0.5)), T0VAR = diag(c(2, 1, 1)))
  expect_equal(r$sd, c(eta1 = 2, eta2 = 1, eta3 = 1))
  expect_length(r$msg, 0)
})
