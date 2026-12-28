using LinearAlgebra
using ComponentArrays

################################################################################
# Reverse-mode EKF
################################################################################
#
# The forward filter (`_extended_kalman_filter_continuous!`) optionally records
# a *tape* while it runs; this file replays that tape backwards.
#
# The tape is deliberately an ordered program of small typed records rather
# than a fixed-shape array-of-checkpoints. The forward pass is not a fixed
# sequence: the number of prediction substeps depends on `max_timestep` and the
# gap between observations, TD impulses only happen when there are TD
# predictors, state-dependent transform groups only exist for nonlinear models,
# and a fully missing row skips the measurement update entirely. Recording the
# order the forward pass actually took, rather than assuming a canonical one,
# is what lets one reverse pass cover every case the tests check --
# linear, state/PARS-expression, partially missing, fully missing, and
# unequal-length multi-subject models -- without special-casing any of them.
#
# Conventions used throughout the reverse pass:
#
#   * `x̄` and `P̄` are the running cotangents of "the state and covariance at
#     this point in the forward pass". Every reverse step consumes them as the
#     cotangent of its outputs and leaves them as the cotangent of its inputs.
#     Identity copies in the primal (`P_update .= P_predict` between substeps,
#     and on a fully missing row) therefore need no reverse code at all.
#   * `θ̄` is the cotangent of `all_params`, in exactly the layout `ws.pars`
#     views. Matrix cotangents are accumulated into it through a
#     `ComponentVector` view, so `θ̄ca.DRIFT` and friends name the right cells.
#   * `Θ̄` is the running cotangent of the *manifest covariance* Θ, which is
#     accumulated by measurement updates and consumed by the `:theta` tape
#     entry at the point where the forward pass built Θ from MANIFESTVAR. It is
#     kept separate from `θ̄` precisely because that build happens at a
#     different point in the row for the first row than for later rows.
#   * Covariance cotangents are symmetrised before use. The primal maintains
#     symmetry explicitly (`_copy_lower_to_upper!`, `_symmetrize_and_ridge!`),
#     and those operations are the identity on symmetric perturbations, so
#     keeping the cotangents symmetric is what makes it valid to treat them as
#     such.
#   * The `+1e-10` ridges Stan applies (and this port matches) are affine, so
#     they are invisible to the reverse pass except through the *value* at
#     which downstream derivatives are evaluated -- which is why the reverse
#     recomputes `Pr = P + 1e-10 I` rather than reusing the unridged `P`.

# Distinct `JAx * dt` keys the reverse pass holds Fréchet directions for at
# once. A shared wave schedule with nineteen distinct intervals batched to one
# Fréchet evaluation per substep under a last-value rule -- 3800 per gradient
# on 200 subjects of 20 rows -- and batches to nineteen with a table. Fully
# irregular times fill the table every 32 substeps and flush it, which costs
# what the last-value rule did plus a scan of 32 scalars per substep.
const _CTSEM_FRECHET_TABLE = 32

# Parameter layers a chunk holds deferred pullbacks for at once (`groups`,
# `CTSEMDeferredGroup`): the distinct TI predictor rows among its subjects,
# where a TI effect reaches a deferred cell. A full table is released, one pass
# through the layer per group, so predictors with many distinct values cost
# what a release per subject did.
const _CTSEM_FRECHET_GROUPS = 8

################################################################################
# Tape records
################################################################################

"""One prediction substep: everything the reverse pass needs to undo it."""
mutable struct CTSEMPredictRecord{T}
    state_in::Vector{T}      # state entering the substep
    P_in::Matrix{T}          # posterior covariance entering the substep (unridged)
    A::Matrix{T}             # eJAx = exp(JAx * dt), also the discrete drift
    JAx::Matrix{T}
    DRIFT::Matrix{T}
    DIFFUSION::Matrix{T}     # raw SD/correlation-sqrt parameters
    Xlyap::Matrix{T}         # Lyapunov solution on the dynamic block
    affine::Vector{T}        # `r` in the derivation: the local affine correction
    dINT_dynamic::Vector{T}  # solved discrete intercept on the dynamic block
    dt::T
    # Which pieces took the series route (`series_discretization.jl`), and the
    # diffusion block the noise series integrated, which its pullback needs
    # where the closed form needed only `Xlyap`, and each series kernel's
    # doubling chain, which its pullback reads (`CTSEMSeriesChain`). Empty
    # until a substep uses them, so a model that never takes the series
    # carries no extra storage.
    series_intercept::Bool
    series_noise::Bool
    Qd::Matrix{T}
    noise_chain::CTSEMSeriesChain{T}
    icpt_chain::CTSEMSeriesChain{T}
    # `X` entering the substep (`CTSEMHybrid`), `n x q`, and what the substep
    # added to a continuous intercept's column; `0 x 0` without.
    Xh::Matrix{T}
    Xinc::Matrix{T}
    # Whether the substep was moment-matched (`_ekf_moment_cells!`): its JAx,
    # DRIFT and CINT are the cubature's averages and `affine` carries the
    # mean's correction, whose cotangent the reverse leaves for
    # `_reverse_moment!` (`_moment_cbar!`).
    moment::Bool
    # A midpoint step's second stage (`_ekf_midpoint_substep!`): its local
    # affine model was taken about `lin`, the midpoint mean, not about the
    # state it propagated; empty otherwise.
    mid::Bool
    lin::Vector{T}
end

"""
One moment-matched prediction substep's cubature (`_ekf_moment_cells!`): the
tape index of its first point's group record (the points' records follow it,
off the program, since this record's reverse walks them), how many points,
the classes' factor columns side by side (`_moment_class_factor!`), the
points' offsets from the mean (a column each), and each point's DRIFT cell
values.
"""
mutable struct CTSEMMomentRecord{T}
    first::Int
    npoints::Int
    B::Matrix{T}
    D::Matrix{T}
    dvals::Vector{T}
end

"""
Scratch for `_reverse_moment!`, sized to the state where the model's dynamics
are moment-matched and empty elsewhere, except `cbar`, the mean correction's
cotangent, which the prediction reverse writes on every moment-matched
substep: the factor columns' cotangent, a class's factor pullback's scratch
(`_moment_class_factor_pullback!`), which averaged cells some class integrates,
and each class's transforms' supports, as `_reverse_group!` takes them.
"""
struct CTSEMMomentScratch{T}
    cbar::Vector{T}
    cellbar::Vector{T}
    savedoth::Vector{T}
    xs::Vector{T}
    dbar::Vector{T}
    mbar::Vector{T}
    Bbar::Matrix{T}
    G::Matrix{T}
    U::Matrix{T}
    Ubar::Matrix{T}
    cholB::Matrix{T}
    cholZ::Matrix{T}
    Pp::Matrix{T}
    inclass::Vector{Bool}
    supports::Vector{Vector{Vector{Int}}}
    tipred::Vector{Vector{Vector{Int}}}
    # A midpoint step's start cotangents, set aside by its second stage's
    # reverse until its `:midpoint` entry (`_reverse_predict!`), and the
    # midpoint mean's; empty where no Jacobian reads the state.
    midx::Vector{T}
    midP::Matrix{T}
    linbar::Vector{T}
end

function CTSEMMomentScratch(::Type{T}, sp, ws, supports::Vector{Vector{Int}},
    tipred_supports::Vector{Vector{Int}}) where {T}
    n = ws.state_dim
    nm = ws.moment ? n : 0
    nmid = ws.midpoint ? n : 0
    classes = ws.moment_classes
    _, ncols, _ = _ctsem_moment_sizes(classes)
    rmax = maximum((length(cl.states) for cl in classes); init=0)
    inclass = fill(false, length(ws.moment_avg))
    for cl in classes, q in cl.cells
        inclass[q] = true
    end
    return CTSEMMomentScratch{T}(zeros(T, n), zeros(T, length(ws.moment_avg)),
        zeros(T, length(ws.moment_oth)), zeros(T, nm), zeros(T, nm), zeros(T, nm),
        zeros(T, nm, ncols), zeros(T, nm, rmax), zeros(T, rmax, rmax),
        zeros(T, rmax, rmax), zeros(T, rmax, rmax), zeros(T, rmax, rmax),
        zeros(T, rmax, rmax), inclass,
        [supports[cl.sub] for cl in classes], [tipred_supports[cl.sub] for cl in classes],
        zeros(T, nmid), zeros(T, nmid, nmid), zeros(T, nmid))
end

"""One TD-predictor impulse."""
mutable struct CTSEMTDRecord{T}
    P_in::Matrix{T}
    Jtd::Matrix{T}
    tdpreds::Vector{T}
end

"""
One measurement update: the row's steps, which the forward writes here as it
takes them (`_update_steps`), and what they were given that the reverse needs
besides.
"""
mutable struct CTSEMUpdateRecord{T}
    observed::Vector{Int}
    state_in::Vector{T}
    Lambda::Matrix{T}        # LAMBDA[observed, :]
    steps::CTSEMUpdateSteps{T}
    # `X` entering the update (`CTSEMHybrid`), `n x q`; `0 x 0` without.
    Xh::Matrix{T}
    # A relinearised update (`_ekf_iterated_rows!`): 0 for the EKF's, 1 when
    # linearised at the prior mean `state_in` itself, 2 at a later iterate.
    # `Lambda` is then the loading it used, Jy, and `Lambda_lin` is LAMBDA at
    # the linearisation point `x_lin`.
    relin::Int
    x_lin::Vector{T}
    Lambda_lin::Matrix{T}
end

"""
One step of an iterated update (`_ekf_relin_mean!`): the steps of the update
linearised at `x_lin`, from the row's prior `state_in`, over the observed rows
-- `H` the Jacobian there, `Lambda` LAMBDA there -- and the step
`x_lin + alpha (mean - x_lin)` taken towards its mean. `first` when `x_lin` is
the prior mean itself.
"""
mutable struct CTSEMRelinRecord{T}
    observed::Vector{Int}
    state_in::Vector{T}
    steps::CTSEMUpdateSteps{T}
    H::Matrix{T}
    Lambda::Matrix{T}
    x_lin::Vector{T}
    first::Bool
    alpha::Float64
end

"""
    CTSEMHybridTape{T}

The deviations the filter integrated (`CTSEMHybrid`), for the reverse pass:
what the pass ended with -- `q`, the columns' items and manifests (`item`,
`col`), the accumulated `S` and `s`, the factor `G` (`q x rd`), for own
variances its diagonal `g` and `dg/draw`, for a block the level's free raw
values `lvals` -- and the reverse state: the cotangents of `S` and `s` from
the closing term, the cotangent of `X` carried backwards through the rows,
`Gbar`, and from it each item's own-sd cotangent (`psibar`) or the level's
(`lpbar`, over `CTSEMHybrid`'s `lparams`), which the caller adds to the raw
gradient; and a block factor's derivatives in the level parameters, kept with
the values they were taken at (`dkey`, `dLb`, `dok`, `dversion`;
`_hybrid_block_derivatives!`). Where the slopes vary (`CTSEMHybrid`'s
`varying`), the columns' slopes `J` (`q x ne`, by column) and the effects'
factor `F`, `G = J F`, and the slopes' cotangent `Jbar = Gbar F'`, which
`_hybrid_slope_pullback!` takes back through the items' cells (`apbar`,
`svbar`, `svs` its scratch); `g`, `dg` and `psibar` are then by effect. Scratch for
the per-row work beside it. Every array is sized by capacity -- the model's
hybrid item count, the manifest count, the state count -- and grows only, so a
pass after the first allocates nothing; loops read the leading block they need.

`fold` marks a pass that folded initial means into the first state
(`_hybrid_fold!`): no columns, no closing term and no `:hybrid` entry in the
program, and `Gbar` comes from the first state's cotangents at `:init`
(`_reverse_hybrid_fold!`).
"""
mutable struct CTSEMHybridTape{T}
    active::Bool
    fold::Bool
    mode::Int
    dfix::Vector{T}
    G::Matrix{T}
    rd::Int
    block::Bool
    lvals::Vector{T}
    Gbar::Matrix{T}
    lpbar::Vector{T}
    dkey::Vector{T}
    dLb::Array{T,3}
    dok::Vector{Bool}
    dversion::Int
    q::Int
    item::Vector{Int}
    col::Vector{Int}
    S::Matrix{T}
    s::Vector{T}
    g::Vector{T}
    dg::Vector{T}
    Sbar::Matrix{T}
    sbar::Vector{T}
    Xbar::Matrix{T}
    psibar::Vector{T}
    wbar::Matrix{T}
    dX::Matrix{T}
    Xt::Matrix{T}
    Mw::Matrix{T}
    C::Matrix{T}
    wv::Vector{T}
    uv::Vector{T}
    beta::Vector{T}
    J::Matrix{T}
    F::Matrix{T}
    Jbar::Matrix{T}
    Fbar::Matrix{T}
    apbar::Vector{T}
    svbar::Vector{T}
    svs::Vector{T}
end
CTSEMHybridTape{T}() where {T} = CTSEMHybridTape{T}(false, false, 0, T[],
    zeros(T, 0, 0), 0,
    false, T[], zeros(T, 0, 0), T[], T[], zeros(T, 0, 0, 0), Bool[], -1, 0, Int[], Int[],
    zeros(T, 0, 0), T[], T[], T[], zeros(T, 0, 0), T[], zeros(T, 0, 0), T[],
    zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
    zeros(T, 0, 0), T[], T[], T[], zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
    zeros(T, 0, 0), T[], T[], T[])

"""
One application of a group of state-dependent transforms.

`params_before` holds the parameter values from *before* the group ran, and
both halves of that matter.

**Before, not after.** Within a group the transforms are applied in ascending
flattened-index order into the same buffer they read from, so a transform can
read a cell that a later transform in the same group is about to overwrite --
and when it does, it sees the value from the *previous* row, not this one.
(`PARS` sorts last in the parameter axis, so a state-dependent `DRIFT`
expression referencing a state-dependent `PARS` cell is exactly this case.)
Recording the pre-group state lets the reverse pass reconstruct, for each
transform, the values that transform actually saw; recording the post-group
state would silently evaluate some derivatives at the wrong point.

**Only the relevant cells, not the whole vector.** A group's transforms read
only the indices in their recorded read sets and write only their own
`indices`; every other entry of `all_params` is dead as far as this group is
concerned. Storing the lot cost ~23 KB per group per row on a 20-latent model
and made state-dependent models allocate ~50 MB per gradient. `params_before`
therefore holds just the values at `tape.group_relevant[group]`, in that
order.
"""
mutable struct CTSEMGroupRecord{T}
    group::Int               # 1 = predict, 2 = td, 3 = update, 4 = a mixture node's
    params_before::Vector{T} # values at `group_relevant[group]`, pre-group
    state::Vector{T}
    tdpreds::Vector{T}
    time::T
    dt::T
    row::Int
end

"""Construction of Θ from MANIFESTVAR."""
mutable struct CTSEMThetaRecord{T}
    MANIFESTVAR::Matrix{T}
end

"""The `t = 1` prior: state from T0MEANS, covariance from T0VAR."""
mutable struct CTSEMInitRecord{T}
    T0VAR::Matrix{T}
    # The raw population covariance matrix, at the point the forward pass
    # constructed it. `0` by `0` for a model whose population covariance is not
    # a matrix of its own, which is every model that does not use intoverpop.
    POPRAW::Matrix{T}
end

"""
The stationary initial moments, `_ctsem_stationary!`: the drift over the
leading block of genuine dynamics, the mean it gave, the covariance over the
diffusion states, and the raw DIFFUSION, which keys the deferred diffusion
pullback exactly as a prediction's does. For single stationary elements
(`_ctsem_stationary_elements_cov!`) also the initial covariance before them,
and the packed factors and congruence they used; `0` by `0` otherwise.
"""
mutable struct CTSEMStationaryRecord{T}
    DRIFT::Matrix{T}
    mean::Vector{T}
    X::Matrix{T}
    DIFFUSION::Matrix{T}
    Pold::Matrix{T}
    LX::Matrix{T}
    LP::Matrix{T}
    M::Matrix{T}
    # Beside drivers that never settle (`_ctsem_stationary_drive!`): how the
    # closure settles onto their path, the initial covariance before their
    # part, and their initial means and CINT. Empty without them.
    D::Matrix{T}
    P1::Matrix{T}
    zbar::Vector{T}
    cz::Vector{T}
    # Beside latents the marked ones are conditioned on
    # (`CTSEMStationaryDrive`): the means' and the blocks' regressions on them
    # and their factors, the means' residuals, and the blocks' loadings `E`.
    # Empty without them.
    Rm::Matrix{T}
    Lm::Matrix{T}
    em::Vector{T}
    Rc::Matrix{T}
    Lc::Matrix{T}
    E::Matrix{T}
    # The means alone (`_ctsem_stationary_start_mean!`), the first step of a
    # start whose noise reads a solved mean: the covariance was left as it
    # was, and its cotangent passes the reverse untouched.
    meanonly::Bool
    # The model's horizon (`CTSEMStationaryElements`), from which and the
    # drift the reverse recomputes the one the moments were integrated to
    # (`_ctsem_stationary_horizon!`), the intercept the mean integrated
    # (`_ctsem_stationary_solve!`'s `r`) and the noise the covariance
    # integrated over the diffusion states (`_ctsem_stationary_noise!`'s `Q`).
    # The series kernels' pullbacks recompute their forward sweeps from these;
    # at an infinite horizon `Q` is not read.
    horizon::Float64
    r::Vector{T}
    Q::Matrix{T}
end

"""
    CTSEMAdjointTape

Ordered record of one subject's forward pass.

`program` lists `(kind, index)` pairs in forward order; the reverse pass walks
it backwards and dispatches on `kind` into the matching record vector.
"""
mutable struct CTSEMAdjointTape{T}
    program::Vector{Tuple{Symbol,Int}}
    predicts::Vector{CTSEMPredictRecord{T}}
    tds::Vector{CTSEMTDRecord{T}}
    updates::Vector{CTSEMUpdateRecord{T}}
    groups::Vector{CTSEMGroupRecord{T}}
    thetas::Vector{CTSEMThetaRecord{T}}
    inits::Vector{CTSEMInitRecord{T}}
    binaries::Vector{CTSEMBinaryRecord{T}}
    stationaries::Vector{CTSEMStationaryRecord{T}}
    # How many of each vector the *current* pass has written. The vectors are
    # never emptied, so a subject after the first writes into records that
    # already exist and already have arrays of the right shape -- see
    # `_tape_reset!`. `program` is the exception: `empty!` keeps a Vector's
    # capacity, so pushing into it again allocates nothing.
    npredicts::Int
    ntds::Int
    nupdates::Int
    ngroups::Int
    nthetas::Int
    ninits::Int
    nbinaries::Int
    nstationaries::Int
    subject_values::Vector{T}
    # The integrated deviations' record and reverse state; see `CTSEMHybridTape`.
    hyb::CTSEMHybridTape{T}
    # For each transform group (1 = predict, 2 = td, 3 = update), the
    # `all_params` indices that group can read or write: the union of its
    # transforms' recorded read sets and their written indices. This is what
    # a group record snapshots instead of the whole parameter vector.
    group_relevant::Vector{Vector{Int}}
    # An iterated update's steps (`CTSEMRelinRecord`), and the row's prior
    # mean's cotangent, which its steps' reverses add to until the first of
    # them hands it on (`_relin_route!`).
    relins::Vector{CTSEMRelinRecord{T}}
    nrelins::Int
    xp_bar::Vector{T}
    # A moment-matched prediction's cubature (`CTSEMMomentRecord`).
    moments::Vector{CTSEMMomentRecord{T}}
    nmoments::Int
    # A row's mixture update (`CTSEMMixtureRecord`, mixture_update.jl).
    mixtures::Vector{CTSEMMixtureRecord{T}}
    nmixtures::Int
    mixscratch::CTSEMMixtureScratch{T}
    # What a mixture update keeps in place of its components' records
    # (`CTSEMMixtureCheck`), and the parameter values a run of it again sets
    # aside.
    mixchecks::Vector{CTSEMMixtureCheck{T}}
    nmixchecks::Int
    mixkeep::Vector{T}
    # A row's runs over drawn values (`CTSEMDrawnRecord`, drawn_update.jl),
    # with a scratch and a set-aside of their own: a mixture over states runs
    # inside a run.
    drawns::Vector{CTSEMDrawnRecord{T}}
    ndrawns::Int
    drawnscratch::CTSEMMixtureScratch{T}
    drawnkeep::Vector{T}
    # A run's values acting on the states (`CTSEMDrawnShiftRecord`).
    dshifts::Vector{CTSEMDrawnShiftRecord{T}}
    ndshifts::Int
end

CTSEMAdjointTape(::Type{T}, group_relevant=[Int[], Int[], Int[], Int[]]) where {T} =
    CTSEMAdjointTape{T}(
        Tuple{Symbol,Int}[], CTSEMPredictRecord{T}[], CTSEMTDRecord{T}[],
        CTSEMUpdateRecord{T}[], CTSEMGroupRecord{T}[], CTSEMThetaRecord{T}[],
        CTSEMInitRecord{T}[], CTSEMBinaryRecord{T}[],
        CTSEMStationaryRecord{T}[], 0, 0, 0, 0, 0, 0, 0, 0,
        T[], CTSEMHybridTape{T}(), group_relevant, CTSEMRelinRecord{T}[], 0, T[],
        CTSEMMomentRecord{T}[], 0, CTSEMMixtureRecord{T}[], 0, CTSEMMixtureScratch{T}(),
        CTSEMMixtureCheck{T}[], 0, T[], CTSEMDrawnRecord{T}[], 0,
        CTSEMMixtureScratch{T}(), T[], CTSEMDrawnShiftRecord{T}[], 0)

"""
Transition growth above which a subject's gradient is taken by forward mode
rather than by the reverse pass. The growth is that of the product of every
transition since the last observed row (`CTSEMGrowth`).

Not needed for accuracy since juliaFit 21b7a1a2. The reverse pass used to be
unstable in double precision once a prediction's covariance was very large in
some direction: the update's covariance cotangent came from an explicit `S^-1`
whose rounding (about 1e-6 on an innovation covariance of 1e10) was far larger
than its true value (about 1e-10), and the reverse through `e^{JAx dt}`
multiplied that direction by up to the square of the growth. Found on the SNSF
pilot: a person's drift with eigenvalues -1.05 and +0.28 over a 43-day gap,
growth 2e5, the adjoint gradient off by up to 1.7e4 (relative) against
BigFloat. The update's reverse is now stable (`_reverse_update!`), and on the
regression fixture the adjoint is closer to BigFloat than Float64 forward mode
is. This stays as an opt-in cross-check.

`Inf`, the reverse pass always, by default: forward mode needs a dual type the
fit has not otherwise used, so the first subject that takes it compiles the
filter again -- inside the Laplace route's seeded sweeps at a nested type. On a
one-latent model, 55 s on the plain route and 140 s on the Laplace one, once
per session (dev2); on the SNSF pilot's 32-effect model a single iteration
then ran 35 minutes on one core with the memory climbing past 25 GB. Opted
into per fit by optimcontrol's `explosive_forward`, at
`_CTSEM_EXPLOSIVE_GROWTH`. `ctsem_set_adjoint_growth!` moves it.
"""
const _CTSEM_ADJOINT_GROWTH = Ref(Inf)

"""
Transition growth past which a subject's filter pass counts as explosive: what
the progress line counts, what the fit's warning at the estimate and the
sampler's check of its draws report. Measured and reported whatever
`_CTSEM_ADJOINT_GROWTH` says, since the measurement costs nothing.
"""
const _CTSEM_EXPLOSIVE_GROWTH = Ref(100.0)

# Filter passes that crossed `_CTSEM_EXPLOSIVE_GROWTH`, since the session
# started; read as differences (`ctsem_explosive_passes`).
const _CTSEM_EXPLOSIVE_PASSES = Threads.Atomic{Int}(0)

"""Filter passes so far that crossed `_CTSEM_EXPLOSIVE_GROWTH`."""
ctsem_explosive_passes() = _CTSEM_EXPLOSIVE_PASSES[]

"""Set the transition growth above which subjects take the forward-mode gradient."""
function ctsem_set_adjoint_growth!(x::Real)
    x > 0 || throw(ArgumentError("threshold must be positive"))
    _CTSEM_ADJOINT_GROWTH[] = Float64(x)
    return _CTSEM_ADJOINT_GROWTH[]
end

"""
    _track_growth!(growth, E, n, subject)

Fold the transition `E[1:n, 1:n]` just applied into `growth` (`CTSEMGrowth`),
count the pass when it first exceeds `_CTSEM_EXPLOSIVE_GROWTH`, and note
`subject` then while `ctsem_explosive_subjects` is recording. A hand loop rather than
`_ctsem_mul!`: `E` may hold duals and only its primal values are wanted.
"""
function _track_growth!(growth::CTSEMGrowth, E::AbstractMatrix, n::Int, subject)
    phi, tmp = growth.phi, growth.tmp
    @inbounds if growth.steps == 0
        for j in 1:n, i in 1:n
            phi[i, j] = Float64(_primal(E[i, j]))
        end
    else
        for j in 1:n, i in 1:n
            acc = 0.0
            for k in 1:n
                acc += Float64(_primal(E[i, k])) * phi[k, j]
            end
            tmp[i, j] = acc
        end
        growth.phi, growth.tmp = tmp, phi
        phi = tmp
    end
    largest = 0.0
    @inbounds for j in 1:n
        column = 0.0
        for i in 1:n
            column += abs(phi[i, j])
        end
        largest = max(largest, column)
    end
    growth.steps += 1
    if largest > growth.max
        threshold = _CTSEM_EXPLOSIVE_GROWTH[]
        if growth.max <= threshold < largest
            Threads.atomic_add!(_CTSEM_EXPLOSIVE_PASSES, 1)
            _CTSEM_EXPLOSIVE_RECORDING[] && _note_explosive(subject)
        end
        growth.max = largest
    end
    return nothing
end

"""Whether the subject just filtered on `ws` needs the forward-mode gradient."""
@inline _growth_unstable(ws) = ws.growth.max > _CTSEM_ADJOINT_GROWTH[]

# Forward-mode subject gradients taken since the last reset, for the progress
# line (`_ctsem_forward_progress`) and the fit's result.
const _CTSEM_FORWARD_GRADIENTS = Threads.Atomic{Int}(0)

"""Forward-mode subject gradients taken since the last reset; `reset` zeroes the count."""
function ctsem_forward_gradients(; reset::Bool=false)
    return reset ? Threads.atomic_xchg!(_CTSEM_FORWARD_GRADIENTS, 0) :
        _CTSEM_FORWARD_GRADIENTS[]
end

const _CTSEM_EXPLOSIVE_RECORDING = Ref(false)
const _CTSEM_EXPLOSIVE_SUBJECTS = Set{Int}()
const _CTSEM_EXPLOSIVE_LOCK = ReentrantLock()

_note_explosive(subject) =
    lock(() -> push!(_CTSEM_EXPLOSIVE_SUBJECTS, Int(subject)), _CTSEM_EXPLOSIVE_LOCK)

"""
    ctsem_explosive_subjects(f)

Run `f()` and return its value with the sorted subject indices whose filter,
during it, exceeded `_CTSEM_EXPLOSIVE_GROWTH` -- the subjects whose predictions
grow that much between observations at the points `f` evaluates. Not
reentrant.
"""
function ctsem_explosive_subjects(f)
    lock(() -> empty!(_CTSEM_EXPLOSIVE_SUBJECTS), _CTSEM_EXPLOSIVE_LOCK)
    _CTSEM_EXPLOSIVE_RECORDING[] = true
    value = try
        f()
    finally
        _CTSEM_EXPLOSIVE_RECORDING[] = false
    end
    return value, lock(() -> sort!(collect(_CTSEM_EXPLOSIVE_SUBJECTS)),
        _CTSEM_EXPLOSIVE_LOCK)
end

"""
    ctsem_explosive_draws(objective, draws)

Evaluate `objective` at each column of `draws` and report how many columns had
a subject whose filter exceeded `_CTSEM_EXPLOSIVE_GROWTH`, and which subjects
(`[0]` for none). A Laplace objective filters each subject at its effects' mode
given the column.
"""
function ctsem_explosive_draws(objective, draws::AbstractMatrix)
    hits = 0
    subjects = Set{Int}()
    for j in axes(draws, 2)
        _, s = ctsem_explosive_subjects(() ->
            ctsem_evaluate(objective, collect(Float64, view(draws, :, j)); gradient=false))
        isempty(s) && continue
        hits += 1
        union!(subjects, s)
    end
    return (checked=size(draws, 2), explosive=hits,
        subjects=isempty(subjects) ? [0] : sort!(collect(subjects)))
end

export ctsem_explosive_draws

"""
The progress line's counts since `forward0` and `explosive0`, each when any:
filter passes past `_CTSEM_EXPLOSIVE_GROWTH`, and forward-mode subject
gradients (optimcontrol's `explosive_forward`).
"""
function _ctsem_forward_progress(forward0::Int, explosive0::Int)
    e = ctsem_explosive_passes() - explosive0
    n = ctsem_forward_gradients() - forward0
    e > 0 || n > 0 || return ()
    n > 0 || return (@sprintf("explosive %d", e),)
    return (@sprintf("explosive %d", e), @sprintf("fwd-grad %d", n))
end

"""
    _ctsem_forward_subject_gradient!(g, subject_objective, values)

`g` set to the gradient of one subject's log likelihood at `values`, by forward
mode, on a workspace of its own (the subject's cached one can be shared by
sampler chains filtering the same subject). Behind a barrier, so the filter is
compiled for the new dual type only when a subject actually needs this. Works
at any element type, the nested duals of the Hessian and the Laplace sweeps
included: ForwardDiff's tag for this call is created after theirs.
"""
function _ctsem_forward_subject_gradient!(g::AbstractVector, so, values::AbstractVector,
    mode::Int=0, dfix::AbstractVector=Float64[])
    Threads.atomic_add!(_CTSEM_FORWARD_GRADIENTS, 1)
    _ctsem_barrier(_ctsem_forward_subject_gradient_impl!, g, so, values, mode, dfix)
    return g
end

# `mode` and `dfix`: what the pass returns for deviations the filter
# integrates, and the fixed ones it is handed; see `CTSEMHybridBuffers`.
function _ctsem_forward_subject_gradient_impl!(g, so, values, mode::Int=0,
    dfix::AbstractVector=Float64[])
    f = function (x)
        ws = _init_continuous_ekf_workspace(eltype(x), so.params)
        ws.hyb.mode = mode
        ws.hyb.dfix = convert(Vector{eltype(x)}, collect(dfix))
        return _ekf_run(ws, so, x, _ctsem_tipred_vector(so.tipreds, x), nothing)
    end
    # At a bucketed width (`_ctsem_gradient`), not ForwardDiff's own, which
    # compiled the filter again for each parameter count.
    copyto!(g, _ctsem_gradient(f, values))
    return nothing
end

"""
    _tape_reset!(tape)

Begin a new pass, keeping the records the last one built.

Emptying the record vectors is correct and was what this did; it is also why a
24-row subject of a one-latent model allocated 1,263 arrays in its forward
sweep alone, every one of them a 1x1 `Matrix{Float64}` that the previous
subject had already allocated at exactly that shape. The tape is per chunk and
a chunk's subjects share a model, so after the first subject every shape is
already there.

Resetting counts instead means the records are *reused*: `_record_predict!` and
friends copy into `tape.predicts[i]` when `i` is within reach and only build
when the tape has to grow. Nothing outside the recording hooks reads past the
count, and the reverse pass reads records by the index `program` recorded, so a
stale record beyond the count is unreachable rather than merely unread.
"""
function _tape_reset!(tape::CTSEMAdjointTape)
    empty!(tape.program)
    tape.npredicts = 0; tape.ntds = 0; tape.nupdates = 0
    tape.ngroups = 0; tape.nthetas = 0; tape.ninits = 0
    tape.nbinaries = 0; tape.nstationaries = 0; tape.nrelins = 0
    tape.nmoments = 0
    tape.nmixtures = 0
    tape.nmixchecks = 0
    tape.ndrawns = 0
    tape.ndshifts = 0
    tape.hyb.active = false
    tape.hyb.fold = false
    return tape
end

@inline _tape_push!(tape::CTSEMAdjointTape, kind::Symbol, index::Int) =
    push!(tape.program, (kind, index))

"""The tape's length and its records' counts, for `_tape_truncate!`."""
@inline _tape_mark(tape::CTSEMAdjointTape) = (length(tape.program), tape.npredicts,
    tape.ntds, tape.nupdates, tape.ngroups, tape.nthetas, tape.ninits, tape.nbinaries,
    tape.nstationaries, tape.nrelins, tape.nmoments, tape.nmixtures, tape.ndrawns,
    tape.ndshifts)

"""Drop what was recorded since `mark` (`_tape_mark`); the records stay
allocated for the next to write."""
function _tape_truncate!(tape::CTSEMAdjointTape, mark)
    resize!(tape.program, mark[1])
    tape.npredicts = mark[2]; tape.ntds = mark[3]; tape.nupdates = mark[4]
    tape.ngroups = mark[5]; tape.nthetas = mark[6]; tape.ninits = mark[7]
    tape.nbinaries = mark[8]; tape.nstationaries = mark[9]; tape.nrelins = mark[10]
    tape.nmoments = mark[11]; tape.nmixtures = mark[12]; tape.ndrawns = mark[13]
    tape.ndshifts = mark[14]
    return tape
end

"""
    _tape_fill!(destination, source)

Overwrite a pooled record field, reallocating only when the shape changed.

A vector is `resize!`d, which keeps its capacity across resets and so is free
after the first pass. A matrix cannot be reshaped in place, so a genuine shape
change -- which for these records means a row with a different set of observed
manifests -- builds a new one and the caller stores it back. That is why the
records are mutable.
"""
@inline function _tape_fill!(destination::Vector{T}, source) where {T}
    resize!(destination, length(source))
    copyto!(destination, source)
    return destination
end

@inline function _tape_fill!(destination::Matrix{T}, source::AbstractMatrix) where {T}
    size(destination) == size(source) || return Matrix{T}(source)
    copyto!(destination, source)
    return destination
end

# Gathering copies, for the rows a record keeps.
#
# `view(pars.LAMBDA, o, 1:n)` with `o` a *vector* of indices builds a SubArray
# that is not strided, and unlike a range-indexed view it does not stay on the
# stack: line-level tracking put 96 KB per 300 subject evaluations on one of
# these, and there are four per row. The view existed only to avoid
# materialising `pars.LAMBDA[o, 1:n]`, which is the right instinct -- copying
# straight out of the parent with the index achieves it without the view.
@inline function _tape_gather!(destination::Vector{T}, source, rows) where {T}
    resize!(destination, length(rows))
    @inbounds for k in eachindex(rows)
        destination[k] = source[rows[k]]
    end
    return destination
end

@inline function _tape_gather!(destination::Matrix{T}, source, rows, ncol::Int) where {T}
    size(destination) == (length(rows), ncol) ||
        return T[source[rows[k], j] for k in eachindex(rows), j in 1:ncol]
    @inbounds for j in 1:ncol, k in eachindex(rows)
        destination[k, j] = source[rows[k], j]
    end
    return destination
end

@inline function _tape_gather_square!(destination::Matrix{T}, source, rows) where {T}
    m = length(rows)
    size(destination) == (m, m) ||
        return T[source[rows[i], rows[j]] for i in 1:m, j in 1:m]
    @inbounds for j in 1:m, i in 1:m
        destination[i, j] = source[rows[i], rows[j]]
    end
    return destination
end

################################################################################
# Recording hooks
################################################################################
#
# Every hook has a `::Nothing` method so the untraced primal pays nothing: with
# `trace === nothing` the calls have no arguments the compiler cannot see
# through and disappear entirely. This is why the forward filter has exactly
# one loop rather than a primal loop and a parallel traced copy -- the reverse
# pass cannot drift out of step with a forward pass it is literally recorded
# from.

@inline _record_subject_values!(::Nothing, args...) = nothing
@inline _record_init!(::Nothing, args...) = nothing
@inline _record_theta!(::Nothing, args...) = nothing
@inline _record_group!(::Nothing, args...) = nothing
@inline _record_td!(::Nothing, args...) = nothing
@inline _record_update!(::Nothing, args...) = nothing
# Only the adjoint tape keeps where a row's categorical items are linearised.
@inline _record_catprior!(trace, ws) = nothing
# Every trace but the adjoint's ignores an iterated update's steps: what they
# record of a row is its final update.
@inline _record_relin!(trace, args...) = nothing
@inline _begin_predict!(::Nothing, args...) = nothing
@inline _record_predict!(::Nothing, args...) = nothing
@inline _record_stationary!(::Nothing, args...) = nothing
@inline _record_stationary_elements!(::Nothing, args...) = nothing

function _record_subject_values!(tape::CTSEMAdjointTape, subject_values)
    resize!(tape.subject_values, length(subject_values))
    copyto!(tape.subject_values, subject_values)
    return nothing
end

function _record_init!(tape::CTSEMAdjointTape{T}, pars, n::Int,
        popraw=nothing) where {T}
    index = (tape.ninits += 1)
    source = view(pars.T0VAR, 1:n, 1:n)
    if index <= length(tape.inits)
        record = tape.inits[index]
        record.T0VAR = _tape_fill!(record.T0VAR, source)
        record.POPRAW = _tape_fill_raw!(record.POPRAW, popraw)
    else
        push!(tape.inits, CTSEMInitRecord{T}(Matrix{T}(source),
            _tape_fill_raw!(zeros(T, 0, 0), popraw)))
    end
    _tape_push!(tape, :init, index)
    return nothing
end

# The raw population matrix, or `0 x 0` for a model without one. By method
# rather than by a local holding either, which would be a union of two views
# and boxed.
@inline _tape_fill_raw!(destination::Matrix{T}, ::Nothing) where {T} =
    size(destination) == (0, 0) ? destination : zeros(T, 0, 0)
@inline _tape_fill_raw!(destination::Matrix, popraw::AbstractMatrix) =
    _tape_fill!(destination, popraw)

"""
    _record_stationary!(tape, ws, pars, meanonly=false)

Record `_ctsem_stationary!` just after it ran: the mean is in `ws.state` and the
covariance still in `ws.diffusion_buffer.out`, where it left them. With
`meanonly` the mean alone was solved, and the covariance recorded is never read.
"""
function _record_stationary!(tape::CTSEMAdjointTape{T}, ws, pars,
        meanonly::Bool=false) where {T}
    index = (tape.nstationaries += 1)
    n = ws.state_dim
    naff = ws.affine_buffer.dim
    k = length(ws.diffusion_state_indices)
    drift = view(pars.DRIFT, 1:naff, 1:naff)
    mean = view(ws.state, 1:naff)
    X = view(ws.diffusion_buffer.out, 1:k, 1:k)
    diffusion = view(pars.DIFFUSION, 1:n, 1:n)
    r = view(ws.affine_buffer.r, 1:naff)
    Q = view(ws.discretization_buffer.series.Q, 1:k, 1:k)
    horizon = ws.sp.stationary_elements.horizon
    if index <= length(tape.stationaries)
        record = tape.stationaries[index]
        record.DRIFT = _tape_fill!(record.DRIFT, drift)
        record.mean = _tape_fill!(record.mean, mean)
        record.X = _tape_fill!(record.X, X)
        record.DIFFUSION = _tape_fill!(record.DIFFUSION, diffusion)
        record.meanonly = meanonly
        record.horizon = horizon
        record.r = _tape_fill!(record.r, r)
        record.Q = _tape_fill!(record.Q, Q)
    else
        push!(tape.stationaries, CTSEMStationaryRecord{T}(Matrix{T}(drift),
            Vector{T}(mean), Matrix{T}(X), Matrix{T}(diffusion), zeros(T, 0, 0),
            zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
            zeros(T, 0, 0), T[], T[], zeros(T, 0, 0), zeros(T, 0, 0), T[],
            zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), meanonly, horizon,
            Vector{T}(r), Matrix{T}(Q)))
    end
    _tape_push!(tape, :stationary, index)
    return nothing
end

"""
    _record_stationary_elements!(tape, ws, pars, meanonly=false)

Record the single stationary elements just after they were placed: the mean
in `ws.affine_buffer.s`, the covariance in `ws.diffusion_buffer.out`, and the
initial covariance before them, the factors and the congruence in
`ws.discretization_buffer`, where `_ctsem_stationary_elements_cov!` left them.
What a model without means or blocks never computed is recorded and never read,
as is the covariance's part with `meanonly`, where the means alone were solved.
"""
function _record_stationary_elements!(tape::CTSEMAdjointTape{T}, ws, pars,
        meanonly::Bool=false) where {T}
    index = (tape.nstationaries += 1)
    n = ws.state_dim
    naff = ws.affine_buffer.dim
    k = length(ws.diffusion_state_indices)
    buf = ws.discretization_buffer
    drift = view(pars.DRIFT, 1:naff, 1:naff)
    mean = view(ws.affine_buffer.s, 1:naff)
    X = view(ws.diffusion_buffer.out, 1:k, 1:k)
    diffusion = view(pars.DIFFUSION, 1:n, 1:n)
    pold = view(buf.input, 1:n, (n + 1):(2n))
    lx = view(buf.output, 1:n, 1:n)
    lp = view(buf.output, 1:n, (n + 1):(2n))
    m = view(buf.scratch, 1:n, 1:n)
    sd = ws.stationary_drive
    r = view(ws.affine_buffer.r, 1:naff)
    Q = view(buf.series.Q, 1:k, 1:k)
    horizon = ws.sp.stationary_elements.horizon
    if index <= length(tape.stationaries)
        record = tape.stationaries[index]
        record.DRIFT = _tape_fill!(record.DRIFT, drift)
        record.mean = _tape_fill!(record.mean, mean)
        record.X = _tape_fill!(record.X, X)
        record.DIFFUSION = _tape_fill!(record.DIFFUSION, diffusion)
        record.Pold = _tape_fill!(record.Pold, pold)
        record.LX = _tape_fill!(record.LX, lx)
        record.LP = _tape_fill!(record.LP, lp)
        record.M = _tape_fill!(record.M, m)
        record.D = _tape_fill!(record.D, sd.D)
        record.P1 = _tape_fill!(record.P1, sd.P1)
        record.Rm = _tape_fill!(record.Rm, sd.Rm)
        record.Lm = _tape_fill!(record.Lm, sd.Lm)
        record.em = _tape_fill!(record.em, sd.em)
        record.Rc = _tape_fill!(record.Rc, sd.Rc)
        record.Lc = _tape_fill!(record.Lc, sd.Lc)
        record.E = _tape_fill!(record.E, sd.E)
        record.meanonly = meanonly
        record.horizon = horizon
        record.r = _tape_fill!(record.r, r)
        record.Q = _tape_fill!(record.Q, Q)
    else
        push!(tape.stationaries, CTSEMStationaryRecord{T}(Matrix{T}(drift),
            Vector{T}(mean), Matrix{T}(X), Matrix{T}(diffusion), Matrix{T}(pold),
            Matrix{T}(lx), Matrix{T}(lp), Matrix{T}(m), Matrix{T}(sd.D),
            Matrix{T}(sd.P1), T[], T[], Matrix{T}(sd.Rm), Matrix{T}(sd.Lm),
            Vector{T}(sd.em), Matrix{T}(sd.Rc), Matrix{T}(sd.Lc), Matrix{T}(sd.E),
            meanonly, horizon, Vector{T}(r), Matrix{T}(Q)))
        record = tape.stationaries[index]
    end
    # The drivers' initial means and CINT, gathered by hand: a view by an index
    # vector is not strided and would allocate.
    Z = ws.sp.stationary_elements.drivers
    resize!(record.zbar, length(Z))
    resize!(record.cz, length(Z))
    @inbounds for j in eachindex(Z)
        record.zbar[j] = ws.state[Z[j]]
        record.cz[j] = pars.CINT[Z[j]]
    end
    _tape_push!(tape, :stationary_elements, index)
    return nothing
end

function _record_theta!(tape::CTSEMAdjointTape{T}, pars, m::Int) where {T}
    index = (tape.nthetas += 1)
    source = view(pars.MANIFESTVAR, 1:m, 1:m)
    if index <= length(tape.thetas)
        record = tape.thetas[index]
        record.MANIFESTVAR = _tape_fill!(record.MANIFESTVAR, source)
    else
        push!(tape.thetas, CTSEMThetaRecord{T}(Matrix{T}(source)))
    end
    _tape_push!(tape, :theta, index)
    return nothing
end

"""
Record a transform group. **Must be called before the group is applied** --
see `CTSEMGroupRecord` for why the pre-group parameter values are the ones
the reverse pass needs.
"""
function _record_group!(tape::CTSEMAdjointTape{T}, group::Int,
    indices::AbstractVector{Int}, all_params, ctx::CTSEMRowContext) where {T}
    index = _record_group_slot!(tape, group, indices, all_params, ctx)
    index == 0 || _tape_push!(tape, :group, index)
    return nothing
end

"""
Record a transform group into the tape's next group slot without a program
entry, and return the slot (0 for an empty group): `_record_group!`'s record,
and a cubature point's (`_record_moment_group!`), which its moment record's
reverse walks instead.
"""
function _record_group_slot!(tape::CTSEMAdjointTape{T}, group::Int,
    indices::AbstractVector{Int}, all_params, ctx::CTSEMRowContext) where {T}
    # Linear models have no state-dependent cells at all; skipping the
    # snapshot there keeps the tape out of the common case entirely.
    isempty(indices) && return 0
    relevant = tape.group_relevant[group]
    index = (tape.ngroups += 1)
    # Explicit `{T}` for the same reason as in `_record_update!`: the TD
    # predictors and the time/interval are data, so they arrive as Float64
    # whatever the tape's element type is, and the record requires every field
    # to share it.
    if index <= length(tape.groups)
        record = tape.groups[index]
        record.group = group
        # `params_before` is as long as the group's relevant set, and the three
        # groups have different sets -- so this is the one pooled field whose
        # length genuinely varies between neighbouring records. `resize!` keeps
        # the capacity, so it still costs nothing after the first pass.
        resize!(record.params_before, length(relevant))
        @inbounds for j in eachindex(relevant)
            record.params_before[j] = all_params[relevant[j]]
        end
        _tape_fill!(record.state, vec(ctx.state))
        _tape_fill!(record.tdpreds, ctx.tdpreds)
        record.time = T(ctx.time)
        record.dt = T(ctx.dt)
        record.row = ctx.row
    else
        compact = Vector{T}(undef, length(relevant))
        @inbounds for j in eachindex(relevant)
            compact[j] = all_params[relevant[j]]
        end
        push!(tape.groups, CTSEMGroupRecord{T}(group, compact, collect(vec(ctx.state)),
            T[x for x in ctx.tdpreds], T(ctx.time), T(ctx.dt), ctx.row))
    end
    return index
end

# A cubature point's group evaluation (`_ekf_moment_cells!`): on the tape, a
# slot its moment record's reverse walks; nothing on any other trace.
@inline _record_moment_group!(::Any, args...) = 0
@inline _record_moment_group!(tape::CTSEMAdjointTape, group::Int,
    indices::AbstractVector{Int}, all_params, ctx::CTSEMRowContext) =
    _record_group_slot!(tape, group, indices, all_params, ctx)

@inline _record_moment!(::Any, args...) = nothing

"""Record a moment-matched substep's cubature (`CTSEMMomentRecord`)."""
function _record_moment!(tape::CTSEMAdjointTape{T}, ws, first::Int) where {T}
    index = (tape.nmoments += 1)
    if index > length(tape.moments)
        push!(tape.moments, CTSEMMomentRecord{T}(0, 0, zeros(T, 0, 0), zeros(T, 0, 0),
            T[]))
    end
    record = tape.moments[index]
    record.first = first
    record.npoints = size(ws.moment_d, 2)
    record.B = _tape_fill!(record.B, ws.moment_B)
    record.D = _tape_fill!(record.D, ws.moment_d)
    record.dvals = _tape_fill!(record.dvals, ws.moment_dvals)
    _tape_push!(tape, :moment, index)
    return nothing
end

function _record_td!(tape::CTSEMAdjointTape{T}, ws, pars, tdpreds, n::Int) where {T}
    # Mirrors `_apply_td_impulse!`'s own early return: with no TD predictors
    # the impulse is a no-op and contributes nothing to reverse.
    isempty(tdpreds) && return nothing
    index = (tape.ntds += 1)
    # Under an identity Jtd the reverse reads neither (`_reverse_td!`).
    eye = ws.td_identity
    P_in = view(ws.P_predict.data, 1:n, 1:n)
    Jtd = view(pars.Jtd, 1:n, 1:n)
    if index <= length(tape.tds)
        record = tape.tds[index]
        if !eye
            record.P_in = _tape_fill!(record.P_in, P_in)
            record.Jtd = _tape_fill!(record.Jtd, Jtd)
        end
        _tape_fill!(record.tdpreds, tdpreds)
    else
        push!(tape.tds, eye ?
            CTSEMTDRecord{T}(zeros(T, 0, 0), zeros(T, 0, 0), T[x for x in tdpreds]) :
            CTSEMTDRecord{T}(Matrix{T}(P_in), Matrix{T}(Jtd), T[x for x in tdpreds]))
    end
    _tape_push!(tape, :td, index)
    return nothing
end

function _record_update!(tape::CTSEMAdjointTape{T}, ws, pars, data, obs_col::Int,
    observed::AbstractVector{Int}, state_in, P_in, n::Int, relin::Int=0) where {T}
    index = (tape.nupdates += 1)
    index > length(tape.updates) && push!(tape.updates, CTSEMUpdateRecord{T}(Int[], T[],
        zeros(T, 0, 0), CTSEMUpdateSteps(T, n, ws.manifest_dim), zeros(T, 0, 0), 0, T[],
        zeros(T, 0, 0)))
    record = tape.updates[index]
    o = _tape_fill!(record.observed, observed)
    _tape_fill!(record.state_in, state_in)
    # A view rather than a slice: `pars.LAMBDA[o, 1:n]` materialises a matrix
    # only to copy it, and this runs once per row.
    record.Lambda = _tape_gather!(record.Lambda, relin == 0 ? pars.LAMBDA : pars.Jy, o, n)
    record.relin = relin
    if relin > 0
        # Loads on Jy with the intercept at its linearisation point, `ws.state`
        # when it is recorded: LAMBDA there and the point, for the reverse.
        record.Lambda_lin = _tape_gather!(record.Lambda_lin, pars.LAMBDA, o, n)
        _tape_fill!(record.x_lin, vec(ws.state))
    end
    _ekf_gaussian_call(ws, _hybrid_record_X!, _ctsem_noop, record, ws.hyb, n)
    _tape_push!(tape, :update, index)
    return nothing
end

"""
    _record_catprior!(tape, ws)

Where a row's categorical items linearise their intercepts (`ws.catprior`),
taped just before the row's Gaussian update: its entry names the binary record
the row makes next, after that update, and its reverse adds the record's
`priorbar` to the state's cotangent once the update is undone, where that is
the cotangent of the point the update group was evaluated at.
"""
function _record_catprior!(tape::CTSEMAdjointTape, ws)
    _ekf_has_categorical(ws) || return nothing
    _tape_push!(tape, :catprior, tape.nbinaries + 1)
    return nothing
end

@inline _update_steps(tape::CTSEMAdjointTape, ws) = tape.updates[tape.nupdates].steps

# The step's record is opened before it is known to be kept: the last, which
# finds the mode, is not (`_record_relin!`).
function _relin_steps(tape::CTSEMAdjointTape{T}, ws) where {T}
    index = tape.nrelins + 1
    index > length(tape.relins) && push!(tape.relins, CTSEMRelinRecord{T}(Int[], T[],
        CTSEMUpdateSteps(T, ws.state_dim, ws.manifest_dim), zeros(T, 0, 0), zeros(T, 0, 0),
        T[], false, 1.0))
    return tape.relins[index].steps
end

function _record_relin!(tape::CTSEMAdjointTape{T}, ws, pars, data, obs_col::Int,
    observed::AbstractVector{Int}, first::Bool, alpha::Float64) where {T}
    n = ws.state_dim
    index = (tape.nrelins += 1)
    record = tape.relins[index]
    o = _tape_fill!(record.observed, observed)
    _tape_fill!(record.state_in, ws.xprior)
    record.H = _tape_gather!(record.H, pars.Jy, o, n)
    record.Lambda = _tape_gather!(record.Lambda, pars.LAMBDA, o, n)
    _tape_fill!(record.x_lin, vec(ws.state))
    record.first = first
    record.alpha = alpha
    _tape_push!(tape, :relin, index)
    return nothing
end

"""An all-zero predict record shaped for `n` states and `k` dynamic states."""
# `k` sizes the Lyapunov block (the diffusing states), `naff` the affine one
# (the leading genuine dynamics). They are different sets; see `affine_dim`.
_empty_predict_record(::Type{T}, n::Int, k::Int, naff::Int=k) where {T} =
    CTSEMPredictRecord{T}(zeros(T, n), zeros(T, n, n), zeros(T, n, n),
        zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, k, k),
        zeros(T, naff), zeros(T, naff), zero(T), false, false, zeros(T, 0, 0),
        CTSEMSeriesChain(T), CTSEMSeriesChain(T), zeros(T, 0, 0), zeros(T, 0, 0),
        false, false, T[])

"""
Snapshot the substep inputs, which `_ekf_predict_step!` overwrites.

Returns the pooled record the matching `_record_predict!` will finish, rather
than a fresh tuple -- the two are called in lockstep around one
`_ekf_predict_step!`, so the slot is known here and the snapshot can go straight
into it. Growing the tape here rather than there keeps the return type a plain
`CTSEMPredictRecord`, so the filter's local stays concrete.
"""
function _begin_predict!(tape::CTSEMAdjointTape{T}, ws, n::Int) where {T}
    index = tape.npredicts + 1
    if index > length(tape.predicts)
        push!(tape.predicts,
            _empty_predict_record(T, n, length(ws.diffusion_state_indices),
                ws.affine_buffer.dim))
    end
    record = tape.predicts[index]
    _tape_fill!(record.state_in, ws.state)
    record.P_in = _tape_fill!(record.P_in, view(ws.P_update.data, 1:n, 1:n))
    _ekf_gaussian_call(ws, _hybrid_record_X!, _ctsem_noop, record, ws.hyb, n)
    return record
end

"""
A midpoint step's start (`_ekf_midpoint_substep!`): where the reverse adds back
the start's cotangents its second stage set aside (`_reverse_predict!`).
"""
@inline _record_midpoint!(::Any) = nothing
@inline _record_midpoint!(tape::CTSEMAdjointTape) = _tape_push!(tape, :midpoint, 0)

function _record_predict!(tape::CTSEMAdjointTape{T}, ws, pars,
    record::CTSEMPredictRecord{T}, Δt, n::Int, lin=nothing) where {T}
    dyn = ws.diffusion_state_indices
    k = length(dyn)
    index = (tape.npredicts += 1)
    record.A = _tape_fill!(record.A, view(ws.discrete_ca.eJAx, 1:n, 1:n))
    record.JAx = _tape_fill!(record.JAx, view(pars.JAx, 1:n, 1:n))
    record.DRIFT = _tape_fill!(record.DRIFT, view(pars.DRIFT, 1:n, 1:n))
    record.DIFFUSION = _tape_fill!(record.DIFFUSION, view(pars.DIFFUSION, 1:n, 1:n))
    record.Xlyap = _tape_fill!(record.Xlyap, view(ws.diffusion_buffer.out, 1:k, 1:k))
    # The affine offset and the solved intercept live on the affine block, not
    # the diffusion one, so they come from `affine_buffer` and from the leading
    # entries of `dINT`. (Unused by the discrete-time reverse pass, which has
    # neither a solve nor a Lyapunov term.)
    naff = ws.affine_buffer.dim
    _tape_fill!(record.affine, view(ws.affine_buffer.r, 1:naff))
    _tape_fill!(record.dINT_dynamic, view(ws.discrete_ca.dINT, 1:naff))
    record.dt = T(Δt)
    series = ws.discretization_buffer.series
    icpt = ws.discretization_buffer.series_icpt
    record.series_intercept = icpt.intercept
    record.series_noise = series.noise
    if series.noise
        record.Qd = _tape_fill!(record.Qd, view(series.Q, 1:k, 1:k))
        _series_chain_store!(record.noise_chain, series, k)
    end
    icpt.intercept && _series_chain_store!(record.icpt_chain, icpt, naff)
    _ekf_gaussian_call(ws, _hybrid_record_Xinc!, _ctsem_noop, record, ws.hyb, n)
    record.moment = ws.moment_now[]
    record.mid = lin !== nothing
    lin === nothing || _tape_fill!(record.lin, lin)
    _tape_push!(tape, :predict, index)
    return nothing
end

################################################################################
# Reverse pass
################################################################################

"""
    _flush_frechet!(aws)

Push any deferred matrix-exponential Fréchet derivative into the JAx cotangent.

`A = exp(JAx * dt)` is the single most expensive step in the reverse pass: its
adjoint is a matrix exponential of *twice* the state dimension. Profiling the
equivalent C++ port put it at ~66% of the whole reverse pass on a 20-latent
model -- ~540 µs per prediction substep against ~30 µs for everything else in
that substep combined.

But the Fréchet derivative is **linear in its direction argument**, and a
balanced panel design hands it the same `JAx * dt` at every substep of every
subject. So instead of `Σ_steps dt * L(A', Ā_step)`, accumulate the directions
and evaluate `dt * L(A', Σ_steps Ā_step)` once. That is exact, not an
approximation, and it turns an O(rows) count of block exponentials into
O(distinct `(JAx, dt)` pairs) -- one, for a linear model on an equally spaced
panel.

Where the queue holds several intervals of one drift, as irregular times leave
it, they share more than that: `exp(JAx * dt)` is a weighted sum of the drift's
powers and then squarings, so each interval's direction goes back through its
squarings onto the powers, and the powers' chain is pulled back once for all of
them (`_flush_frechet_powers!`).

The key, in `_frechet_enqueue!`, is an exact comparison against the actual
drift and interval that produced each pending direction, so nothing here assumes
linearity: a state-dependent model changes `JAx` per row, matches nothing and
pays only the comparison, while a schedule with few distinct intervals
batches to one evaluation per distinct interval however its rows are ordered.

Correctness depends on nothing consuming the JAx cotangent while a flush is
outstanding. Two things can: a state-dependent transform group that *writes* a
JAx cell (whose reverse zeroes that cell's cotangent), and the parameter layer.
Both flush first.
"""
function _flush_frechet!(aws)
    count = aws.frechet_count
    count == 0 && return nothing
    aws.frechet_count = 0
    n = aws.n
    L = aws.frechet_L
    @inbounds for e in 1:count
        # The parameter layer the direction belongs to (`frechet_tags`): the
        # walking subject's cotangent, or a group's deferred matrix; -1 once an
        # earlier entry's drift has taken it along.
        tag = aws.frechet_tags[e]
        tag < 0 && continue
        if _flush_frechet_powers!(L, aws, e, count)
            dt = one(eltype(L))
        else
            # `L(A', Ā)` by the Al-Mohy-Higham recurrence, into the workspace's
            # own buffers; the `_ctsem_exp_frechet_adjoint` wrapper does the same
            # computation but allocates, which at one flush per substep is what
            # the GC share of the reverse pass was made of.
            _CTSEM_OPCOUNT.frechet[] += 1
            dt = aws.frechet_dts[e]
            scaled = aws.frechet_Js[e]
            scaled .*= dt
            my_exp_frechet!(aws.frechet_Y, L, transpose(scaled),
                aws.frechet_accums[e], aws.frechet_buffer)
        end
        if tag == 0
            _frechet_add!(CTSEMPars(aws.theta_bar, aws.sp.parameter_axis).JAx, L, dt, n)
        else
            _frechet_add!(aws.groups[tag].jax, L, dt, n)
        end
    end
    return nothing
end

"""
    _flush_frechet_powers!(L, aws, e, count)

The directions of queue entry `e` and of every later one of its drift and
parameter layer, pulled back together through the drift's powers
(`_exp_chain_pullback!`) into `L`, the later entries marked as taken. `false`,
with nothing done, where they are too few intervals to be worth the powers, or
where the drift is not finite.
"""
function _flush_frechet_powers!(L::Matrix{T}, aws, e::Int, count::Int) where {T}
    count - e + 1 >= _CTSEM_EXP_SHARED || return false
    J, tag = aws.frechet_Js[e], aws.frechet_tags[e]
    dts, tags, Js = aws.frechet_dts, aws.frechet_tags, aws.frechet_Js
    n = aws.n
    shared = 0
    longest = 0.0
    @inbounds for q in e:count
        tags[q] == tag && (q == e || Js[q] == J) || continue
        shared += 1
        longest = max(longest, Float64(_primal(dts[q])))
    end
    nrm = _series_norm1(J, n)
    shared >= _CTSEM_EXP_SHARED && isfinite(nrm * longest) || return false
    table = aws.ekf_ws.discretization_cache.exp_table
    tab, bar, Es = table.powers, table.bar, table.Es
    _series_table_key!(tab, J, nothing, n)
    bar.pending = false
    @inbounds for q in e:count
        tags[q] == tag && (q == e || Js[q] == J) || continue
        _CTSEM_OPCOUNT.frechet[] += 1
        h = Float64(_primal(dts[q]))
        s, m, h0 = _exp_plan(nrm * h, h)
        _exp_chain!(Es, tab, s, m, h0)
        _exp_chain_pullback!(bar, Es, tab, s, m, h0, aws.frechet_accums[q], aws.frechet_Y)
        tags[q] = -1
    end
    fill!(L, zero(T))
    _series_table_pullback!(L, nothing, tab, bar)
    return true
end

"""`target .+= dt .* L` over the leading `n × n` block, without a temporary."""
@inline function _frechet_add!(target, L, dt, n::Int)
    @inbounds for j in 1:n, i in 1:n
        target[i, j] += dt * L[i, j]
    end
    return nothing
end

"""
Queue the direction `Ā` for the exponential of `JAx * dt`.

A direction whose key -- the interval, the matrix and the parameter layer it
belongs to (`frechet_group`) -- is already in the table is added to that
entry; a new key takes the next free slot, and a full table is flushed first.
`dt` is compared before the matrix, so a schedule of irregular intervals pays
one scalar comparison per live entry and no matrix comparison at all.
"""
function _frechet_enqueue!(aws, dt, JAx::AbstractMatrix, Ā::AbstractMatrix)
    group = aws.frechet_group
    @inbounds for e in 1:aws.frechet_count
        if aws.frechet_dts[e] == dt && aws.frechet_tags[e] == group &&
                aws.frechet_Js[e] == JAx
            aws.frechet_accums[e] .+= Ā
            return nothing
        end
    end
    aws.frechet_count == length(aws.frechet_dts) && _flush_frechet!(aws)
    e = aws.frechet_count + 1
    aws.frechet_tags[e] = group
    aws.frechet_dts[e] = dt
    copyto!(aws.frechet_Js[e], JAx)
    copyto!(aws.frechet_accums[e], Ā)
    aws.frechet_count = e
    return nothing
end

"""
    _reverse_predict!(x̄, P̄, θ̄ca, record, dyn, n, aws)

Undo one prediction substep.

Forward, on the dynamic index subset `D = dyn` of size `k`:

    A            = exp(JAx * dt)
    affine[i]    = CINT[i] + Σⱼ (DRIFT[i,j] - JAx[i,j]) x[j]      (i ≤ naff)
    s[i]         = -affine[i] + Σ_q A[i,q] affine[q]              (q ≤ naff)
    dINT[1:naff] = JAx[1:naff,1:naff] \\ s
    X            = lyap(JAx[D,D], Qc[D,D]), zero outside D
    x⁺           = A x + dINT
    P⁺           = X + A (P + εI - X) A'

Note `A` is the matrix exponential itself: this port sets `dDRIFT = eJAx`, so
the discrete drift and the exponential are the same object and share one
cotangent.

Where a pivot was small against the interval the forward pass took either the
intercept or the noise as the integral it is instead -- `dINT[1:naff] = Φ affine`
with `Φ = ∫₀^dt e^{JAx s} ds`, and `P⁺ = A (P + εI) A' + V` with
`V[D,D] = ∫₀^dt e^{JAx s} Qc e^{JAx' s} ds` -- and the record says which
(`series_intercept`, `series_noise`). Neither integral reads `A`; see
`series_discretization.jl`.

`X` is one matrix for every interval under a drift and a diffusion, so its
cotangent waits for the others' (`_defer_stationary!`), as the exponential's
direction does for those of its interval (`_frechet_enqueue!`).

Two different sub-blocks appear, and conflating them was a bug. `D = dyn` is
`diffusion_state_indices`, the states with their own diffusion; the Lyapunov
solve and the `dDIFF` term live there. `1:naff` is the leading block of genuine
dynamics -- everything that is not a static random-effect carrier -- and the
intercept solve and the affine offset live there. `dyn` is a subset of
`1:naff`, equal to it for any model with a full DIFFUSION, and strictly smaller
when a latent has no diffusion of its own and no coupling to one that has some.
Running the affine offset over `dyn` dropped such a state's CINT from the
likelihood entirely. `A` spans the whole augmented state throughout.
"""
function _reverse_predict!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    record::CTSEMPredictRecord{T}, dyn::AbstractVector{Int}, n::Int,
    aws, hyb::Union{Nothing,CTSEMHybridTape{T}}=nothing) where {T}
    A = record.A
    JAx = record.JAx
    x = record.state_in
    k = length(dyn)
    # Where no parameter, predictor or state reaches JAx, nothing reads its
    # cotangent or the exponential's, `Ā`. The products that form only those
    # are left out: the exponential's Frechet derivative, the covariance's and
    # the mean's terms of `Ā`, and the intercept series' table pullback. What
    # does reach JAx's cotangent then is incomplete, and nothing reads it.
    jaxfree = !aws.ekf_ws.jax_fixed

    # The discrete-time reverse pass is the continuous one with its three hard
    # pieces removed rather than a second implementation of it: A is JAx (no
    # Frechet derivative of an exponential), dDIFFUSION is the diffusion
    # covariance itself (no Lyapunov pullback), and dINT is the affine offset
    # (no linear solve). Written out separately rather than branched inside the
    # shared recursion, which would put a test in every step of it.
    if !aws.sp.continuous_time
        return _reverse_predict_discrete!(x̄, P̄, θ̄ca, record, dyn, n, aws, hyb)
    end

    # Every temporary is a view of a scratch buffer; see `CTSEMReverseScratch`.
    # The derivation below is unchanged -- what changed is only where the memory
    # comes from. Buffers are shared with `_reverse_update!`, which is safe
    # because the two are called at different points of the tape walk and
    # neither is ever live while the other runs.
    sc = aws.reverse_scratch
    Ā          = _rs(sc.Abar, n, n)
    JAx_bar    = _rs(sc.nn3, n, n)
    P̄_new      = _rs(sc.Pbar_new, n, n)
    Ps         = _rs(sc.Ps, n, n)
    Ptilde     = _rs(sc.Pr, n, n)
    nn1        = _rs(sc.nn1, n, n)
    x̄_new      = _rs(sc.xbar_new, n)
    dINT_bar   = _rs(sc.nv1, n)
    # The intercept solve and the affine offset run over the leading `naff`
    # states, a different and larger block than `dyn`; both are live at once,
    # so these cannot share the `kk`/`kv` slots.
    naff       = aws.affine_dim
    s̄          = _rs(sc.av1, naff)
    affine_bar = _rs(sc.av2, naff)
    aa1        = _rs(sc.aa1, naff, naff)
    # The drift's factors, which the forward pass left for its last interval's
    # drift: a linear model's only one.
    factors = aws.ekf_ws.discretization_cache.factors
    record.series_intercept || _drift_factors!(factors, JAx, naff)

    fill!(Ā, zero(T))
    fill!(JAx_bar, zero(T))

    # --- mean: x⁺ = A x + dINT
    jaxfree && _ctsem_outer!(Ā, x̄, x, one(T), one(T))
    # and the integrated deviations' X⁺ = A X + Xinc (`CTSEMHybrid`), a
    # continuous intercept's increment reversed through `JAx_bar` and `Ā` as
    # the intercept's own is below.
    hyb === nothing || _hybrid_reverse_predict!(Ā, JAx_bar, A, JAx, factors, hyb,
        aws.sp.hybrid, record, n, aws.affine_dim, sc, record.dt)
    copyto!(dINT_bar, x̄)
    _ctsem_mulTvec!(x̄_new, A, x̄)

    # --- covariance: P⁺ = X + A (P + εI - X) A', or A (P + εI) A' + V
    _symmetrize_into!(Ps, P̄)
    _ctsem_mul!(nn1, Ps, A)
    _ctsem_mulTN!(P̄_new, A, nn1)
    if jaxfree
        copyto!(Ptilde, record.P_in)
        _ridge_diagonal!(Ptilde, n, _CTSEM_RIDGE)
        record.series_noise || _add_block!(Ptilde, -1, record.Xlyap, dyn)
        # d(A P̃ A')/dA contracted with P̄ is P̄ A P̃' + P̄' A P̃; both P̄
        # (symmetrised just above) and P̃ are symmetric, so that collapses to
        # twice one term.
        _ctsem_mul!(Ā, nn1, Ptilde, T(2), one(T))
    end

    if record.series_noise
        # --- V(JAx[D,D], Qc[D,D], dt), whose cotangent is Ps over D, waits on
        # its table's powers until `_flush_intervals!`.
        JAxd = _rs(sc.kk2, k, k)
        Qb = _rs(sc.kk3, k, k)
        @inbounds for j in 1:k, i in 1:k
            JAxd[i, j] = JAx[dyn[i], dyn[j]]
            Qb[i, j] = Ps[dyn[i], dyn[j]]
        end
        sr = aws.series_reverse
        if !(_series_table_matches(sr.noise, JAxd, record.Qd, k) &&
                _ctsem_same_matrix(sr.diffusion, record.DIFFUSION, n))
            _flush_series_noise!(aws, θ̄ca, n)
            _series_table_reset!(sr.noise, JAxd, record.Qd, k)
            _copy_block!(sr.diffusion, record.DIFFUSION, n, n)
        end
        # The chain the forward pass computed, and the powers its pullback
        # adds onto, which the flush pulls through.
        _series_chain_load!(sc.series, record.noise_chain, k)
        _series_table_extend!(sr.noise, sc.series.m)
        _series_noise_table_pullback!(sr.noise_bar, sc.series, sr.noise, k, Qb)
    else
        _defer_stationary!(aws, record, Ps, P̄_new, θ̄ca, dyn, n)
    end

    if record.series_intercept
        # --- dINT[1:naff] = Phi affine, Phi = int_0^dt e^{JAx s} ds over the
        # leading block, taken as a series; see `series_discretization.jl`.
        # Like the noise series it reads no exponential, so nothing reaches Ā,
        # and its cotangent waits on the table's powers (`_flush_intervals!`).
        sr = aws.series_reverse
        if jaxfree && !_series_table_matches(sr.intercept, JAx, nothing, naff)
            _flush_series_intercept!(aws, θ̄ca)
            _series_table_reset!(sr.intercept, JAx, nothing, naff)
        end
        _series_chain_load!(sc.series, record.icpt_chain, naff)
        jaxfree && _series_table_extend!(sr.intercept,
            sc.series.s > 0 ? sc.series.m + 1 : sc.series.m)
        Phi = _series_block(sc.series.out, naff)
        @inbounds for i in 1:naff
            acc = zero(T)
            for q in 1:naff
                acc += Phi[q, i] * dINT_bar[q]
            end
            affine_bar[i] = acc
        end
        if jaxfree
            @inbounds for j in 1:naff, i in 1:naff
                aa1[i, j] = dINT_bar[i] * record.affine[j]
            end
            _series_intercept_table_pullback!(sr.intercept_bar, sc.series,
                sr.intercept, naff, aa1)
        end
    else
        # --- dINT[1:naff] = JAx[1:naff,1:naff] \ s   (s̄ = JAx⁻ᵀ dINT_bar, M̄ = -s̄ dINT')
        # The affine block is a leading one, so everything below indexes directly
        # with no gather, and its two outer products go straight into the full
        # cotangents rather than through a sub-block that then has to be scattered.
        @inbounds for i in 1:naff; s̄[i] = dINT_bar[i]; end
        _lu_solve_right!(factors.LU, factors.piv, s̄, 1, naff)
        @inbounds for j in 1:naff, i in 1:naff
            JAx_bar[i, j] -= s̄[i] * record.dINT_dynamic[j]
        end

        # --- s = -affine + A affine, on the same leading block
        @inbounds for i in 1:naff
            acc = zero(T)
            for q in 1:naff
                acc += A[q, i] * s̄[q]
            end
            affine_bar[i] = acc - s̄[i]
        end
        @inbounds for j in 1:naff, i in 1:naff
            Ā[i, j] += s̄[i] * record.affine[j]
        end
    end

    # --- affine[i] = CINT[i] + Σⱼ (DRIFT[i,j] - JAx[i,j]) x[j], `x` the
    # state the model was taken about: the state in, or a midpoint step's
    # midpoint mean (`record.mid`), whose cotangent is kept apart.
    # The cotangent's views bound once, outside the loops that index them.
    θ̄CINT = θ̄ca.CINT
    θ̄DRIFT = θ̄ca.DRIFT
    θ̄JAx = θ̄ca.JAx
    @inbounds for i in 1:naff
        θ̄CINT[i] += affine_bar[i]
    end
    if record.mid
        _affine_offset_pullback!(θ̄DRIFT, JAx_bar, fill!(aws.moment.linbar, zero(T)),
            affine_bar, record.lin, record.DRIFT, JAx, n, naff)
    else
        _affine_offset_pullback!(θ̄DRIFT, JAx_bar, x̄_new, affine_bar, x, record.DRIFT,
            JAx, n, naff)
    end
    # The affine offset also carried a moment-matched substep's mean
    # correction, whose cotangent is the offset's (`_reverse_moment!`).
    record.moment && _moment_cbar!(aws, affine_bar, naff)

    @inbounds for j in 1:n, i in 1:n
        θ̄JAx[i, j] += JAx_bar[i, j]
    end

    # --- A = exp(JAx * dt). The direction is *queued* rather than pushed
    # through immediately, so substeps sharing a `JAx * dt` cost one block
    # exponential between them instead of one each -- see `_flush_frechet!`.
    # The exponential itself still goes through `Base.exp` rather than the
    # package's `my_exp!`, deliberately: buffering it and routing through
    # `my_exp!` was tried and made the adjoint *slower*, up to 2x on small
    # models, because `my_exp!` always runs the degree-13 Padé approximant
    # while `Base.exp` picks a lower degree adaptively from the matrix norm,
    # and `JAx * dt` is typically small-norm.
    if jaxfree
        # `==` on two matrices is an elementwise comparison and allocates
        # nothing; a `Val(n)`-dispatched helper would, because `n` is a runtime
        # value here and constructing the `Val` costs a dynamic dispatch per row.
        _frechet_enqueue!(aws, record.dt, JAx, Ā)
    end

    if record.mid
        # A midpoint step's second stage (`_ekf_midpoint_substep!`): what
        # reached the start moments directly waits for the step's `:midpoint`
        # entry, and the walk goes on with the midpoint moments' cotangents,
        # the mean's from the affine model and the covariance's none yet --
        # the second stage's cubature and group add theirs, and the first
        # stage's prediction carries them to the start.
        copyto!(aws.moment.midx, x̄_new)
        copyto!(aws.moment.midP, P̄_new)
        copyto!(x̄, aws.moment.linbar)
        fill!(P̄, zero(T))
        return nothing
    end
    copyto!(x̄, x̄_new)
    copyto!(P̄, P̄_new)
    return nothing
end

"""
`affine[i] = CINT[i] + sum_j (DRIFT[i,j] - JAx[i,j]) x[j]` reversed into the
DRIFT and JAx cotangents and `x`'s, `xbar`, given the offset's, `abar`.
"""
@inline function _affine_offset_pullback!(θ̄DRIFT, JAx_bar, xbar, abar, x, DRIFT, JAx,
    n::Int, naff::Int)
    @inbounds for j in 1:n, i in 1:naff
        contribution = abar[i] * x[j]
        θ̄DRIFT[i, j] += contribution
        JAx_bar[i, j] -= contribution
        xbar[j] += (DRIFT[i, j] - JAx[i, j]) * abar[i]
    end
    return nothing
end

"""The start of a midpoint step: add back what its second stage set aside."""
function _reverse_midpoint!(x̄::Vector{T}, P̄::Matrix{T}, aws) where {T}
    ms = aws.moment
    @inbounds for i in eachindex(x̄)
        x̄[i] += ms.midx[i]
    end
    @inbounds for j in axes(P̄, 2), i in axes(P̄, 1)
        P̄[i, j] += ms.midP[i, j]
    end
    return nothing
end

"""
    _reverse_stationary!(x̄, P̄, θ̄ca, record, dyn, n, aws)

Undo `_ctsem_stationary!`. The forward pass overwrote the mean over the leading
`naff` states and every entry of those rows and columns of the covariance, so
their cotangents end here; the `:init` entry before it sees only what the
overwrite left, which in those rows is nothing.

  * the horizon `h`, recomputed from the recorded drift
    (`_ctsem_stationary_horizon!`), its time scale's solution left in the
    reverse scratch.
  * mean, `m = Φ(h) c` with `A = DRIFT[1:naff, 1:naff]`
    (`_ctsem_stationary_solve_pullback!`): `c̄ += Φ' m̄`, `Ā` from
    `Φ̄ = m̄ c'` and `h̄`; at `h = Inf`, `m = -A \\ c`, `w = A' \\ m̄`,
    `Ā -= w m'` and `c̄ -= w`.
  * covariance, `V(h)` over the diffusion states, or at `h = Inf`
    `A_D X + X A_D' + Q_D = 0` (`_ctsem_stationary_noise_pullback!`), and `Q̄`
    deferred through DIFFUSION's construction exactly as a prediction's is,
    keyed on the same raw matrix. Not for a record of the mean alone
    (`meanonly`), which left the covariance as it was.
  * `h̄` through the horizon's time scale to `A_D` (`_ctsem_horizon_pullback!`).
"""
function _reverse_stationary!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    record::CTSEMStationaryRecord{T}, dyn::AbstractVector{Int}, n::Int,
    aws) where {T}
    sc = aws.reverse_scratch
    naff = aws.affine_dim
    k = length(dyn)

    # The drift over the diffusion states, which the covariance's pullback
    # reads, and the horizon.
    Ad = _rs(sc.kk1, k, k)
    h, g, tc = _ctsem_stationary_horizon!(Ad, _rs(sc.kk5, k, k), _rs(sc.kk3, k, k),
        record.DRIFT, dyn, nothing, aws.lyap_buffer, record.horizon)
    w = _rs(sc.av1, naff)
    A = _rs(sc.aa1, naff, naff)
    @inbounds for i in 1:naff
        w[i] = x̄[i]
    end
    @inbounds for j in 1:naff, i in 1:naff
        A[i, j] = record.DRIFT[i, j]
    end
    Ā, h̄ = _ctsem_stationary_solve_pullback!(w, A, record, aws, naff, h)
    θ̄CINT = θ̄ca.CINT
    θ̄DRIFT = θ̄ca.DRIFT
    @inbounds for i in 1:naff
        θ̄CINT[i] -= w[i]
    end
    @inbounds for j in 1:naff, i in 1:naff
        θ̄DRIFT[i, j] += Ā[i, j]
    end
    if record.meanonly
        @inbounds for i in 1:naff
            x̄[i] = zero(T)
        end
        _ctsem_horizon_pullback!(θ̄DRIFT, h̄ * g, tc, record.DRIFT, dyn, nothing, aws)
        return nothing
    end

    X̄ = _rs(sc.kk4, k, k)
    @inbounds for j in 1:k, i in 1:k
        X̄[i, j] = P̄[dyn[i], dyn[j]]
    end
    Ād, Q̄d, h̄X = _ctsem_stationary_noise_pullback!(Ad, record, X̄, aws, k, h)
    @inbounds for j in 1:k, i in 1:k
        θ̄DRIFT[dyn[i], dyn[j]] += Ād[i, j]
    end
    Qc_bar = _rs(sc.nn5, n, n)
    fill!(Qc_bar, zero(T))
    @inbounds for j in 1:k, i in 1:k
        Qc_bar[dyn[i], dyn[j]] = Q̄d[i, j]
    end
    _defer_diffusion!(aws, record.DIFFUSION, Qc_bar, θ̄ca, n)
    _ctsem_horizon_pullback!(θ̄DRIFT, (h̄ + h̄X) * g, tc, record.DRIFT, dyn, nothing, aws)

    @inbounds for i in 1:naff
        x̄[i] = zero(T)
    end
    @inbounds for j in 1:n, i in 1:naff
        P̄[i, j] = zero(T)
        P̄[j, i] = zero(T)
    end
    return nothing
end

"""
    _ctsem_horizon_pullback!(θ̄DRIFT, hg, tc, DRIFT, dyn, inclosure, aws)

Undo the horizon's dependence on the drift (`_ctsem_stationary_horizon!`)
for `hg`, the horizon's cotangent times its derivative in the time scale
`tc = 2 ||P||_F`, `A P + P A' + N = 0` (`_ctsem_stationary_timescale!`):
`P̄ = 4 hg P / tc`, then the Lyapunov pullback into `A`, which is DRIFT over
the diffusion states (`inclosure` `nothing`) or within the closure
(`_ctsem_closure_drift`, whose other entries are constants). `P` is solved
again on `A`'s factors. Nothing where `hg` is zero: the horizon is constant
outside the stretch where it falls (`_ctsem_horizon_of_timescale`). Scratch:
the reverse scratch's `kk1`, `kk3`, `kk5`, `kk6` and `kk9`.
"""
function _ctsem_horizon_pullback!(θ̄DRIFT, hg::T, tc::T, DRIFT, dyn, inclosure,
        aws) where {T}
    iszero(hg) && return nothing
    sc = aws.reverse_scratch
    k = length(dyn)
    A = _rs(sc.kk1, k, k)
    P = _rs(sc.kk3, k, k)
    W = _rs(sc.kk5, k, k)
    @inbounds for j in 1:k, i in 1:k
        A[i, j] = _ctsem_horizon_drift(DRIFT, inclosure, dyn[i], dyn[j])
    end
    _ctsem_stationary_timescale!(P, A, W, dyn, inclosure, aws.lyap_buffer)
    Ā = _rs(sc.kk6, k, k)
    # Linear in the cotangent, so on `P` itself and scaled after.
    _ctsem_lyap_pullback!(Ā, W, _rs(sc.kk9, k, k), A, P, P, aws.lyap_buffer)
    c = 4 * hg / tc
    @inbounds for j in 1:k, i in 1:k
        _ctsem_horizon_free(inclosure, dyn[i], dyn[j]) || continue
        θ̄DRIFT[dyn[i], dyn[j]] += c * Ā[i, j]
    end
    return nothing
end

"""
    _ctsem_stationary_solve_pullback!(w, A, record, aws, naff, h)

Undo `_ctsem_stationary_solve!`, `m = Φ(h) r` with `Φ(h) = int_0^h e^{A s} ds`,
for the mean's cotangent `m̄`, which `w` holds on entry. On return `w` holds
the cotangent of `-r`, as the solve `A m = -r` gives it, and the result is
`(Ā, h̄)`: the cotangent of `A` (a view of reverse scratch, `naff` square) and
of `h`. At `h = Inf`, `w = A' \\ m̄`, `Ā = -w m'` and `h̄ = 0`, and `A` (the
reverse scratch's `aa1`) is overwritten. Otherwise, as the forward pass
computes it, `m = h Φ₁ r` with `Φ₁` the integral to one on `h A`, `nn5`:
`w = -h Φ₁' m̄`, `h̄ = m̄' Φ₁ r + <Ā₁, A>` and `Ā = h Ā₁`, `Ā₁` the series
kernel's pullback for `Φ̄₁ = h m̄ r'`, its forward sweep recomputed
(`_series_intercept!`).
"""
function _ctsem_stationary_solve_pullback!(w, A, record::CTSEMStationaryRecord{T},
        aws, naff::Int, h) where {T}
    sc = aws.reverse_scratch
    Ā = _rs(sc.nn3, naff, naff)
    if isinf(h)
        # A' in place, then the solve over it.
        @inbounds for j in 1:naff, i in 1:(j - 1)
            A[i, j], A[j, i] = A[j, i], A[i, j]
        end
        _solve_square_system_generic!(A, w, sc.piv, naff)
        @inbounds for j in 1:naff, i in 1:naff
            Ā[i, j] = -w[i] * record.mean[j]
        end
        return Ā, zero(T)
    end
    buf = sc.series
    Ah = _rs(sc.nn5, naff, naff)
    @inbounds for j in 1:naff, i in 1:naff
        Ah[i, j] = h * A[i, j]
    end
    Φ = _series_intercept!(buf, Ah, 1.0, naff)
    Φ̄ = _rs(sc.nn4, naff, naff)
    v = _rs(sc.av2, naff)
    h̄ = zero(T)
    @inbounds for j in 1:naff
        rj = record.r[j]
        acc = zero(T)
        for i in 1:naff
            Φ̄[i, j] = h * w[i] * rj
            acc += Φ[i, j] * w[i]
        end
        v[j] = acc
        h̄ += acc * rj
    end
    @inbounds for i in 1:naff
        w[i] = -h * v[i]
    end
    fill!(Ā, zero(T))
    _series_intercept_pullback!(Ā, buf, naff, Φ̄)
    @inbounds for j in 1:naff, i in 1:naff
        h̄ += Ā[i, j] * A[i, j]
        Ā[i, j] *= h
    end
    return Ā, h̄
end

"""
    _ctsem_stationary_noise_pullback!(A, record, X̄, aws, k, h)

Undo `_ctsem_stationary_noise!` for the covariance's cotangent `X̄`, over the
diffusion states' drift `A`: `(Ā, Q̄, h̄)`, the cotangents of `A` and of the
noise `Q`, in the reverse scratch's `kk7` and `kk8`, and of the horizon `h`.
At `h = Inf` the prediction's own Lyapunov pullback at the recorded solution,
and `h̄ = 0`. Otherwise, as the forward pass computes it, `X = h V₁` with
`V₁` the integral to one on `h A` (`kk2`): `h̄ = <X̄, V₁> + <Ā₁, A>` and
`Ā = h Ā₁`, `Ā₁` and `Q̄` the series kernel's pullback for `V̄₁ = h X̄`
(`kk6`), its forward sweep recomputed from `h A` and the recorded `Q`
(`_series_noise!`).
"""
function _ctsem_stationary_noise_pullback!(A, record::CTSEMStationaryRecord{T}, X̄,
        aws, k::Int, h) where {T}
    sc = aws.reverse_scratch
    Ā = sc.kk7
    Q̄ = sc.kk8
    if isinf(h)
        _ctsem_lyap_pullback!(Ā, Q̄, sc.kk9, A, record.X, X̄, aws.lyap_buffer)
        return Ā, Q̄, zero(T)
    end
    buf = sc.series
    Ah = _rs(sc.kk2, k, k)
    @inbounds for j in 1:k, i in 1:k
        Ah[i, j] = h * A[i, j]
    end
    V = _series_noise!(buf, Ah, record.Q, 1.0, k)
    V̄ = _rs(sc.kk6, k, k)
    h̄ = zero(T)
    @inbounds for j in 1:k, i in 1:k
        h̄ += X̄[i, j] * V[i, j]
        V̄[i, j] = h * X̄[i, j]
    end
    fill!(Ā, zero(T))
    fill!(Q̄, zero(T))
    _series_noise_pullback!(Ā, Q̄, buf, k, V̄)
    @inbounds for j in 1:k, i in 1:k
        h̄ += Ā[i, j] * A[i, j]
        Ā[i, j] *= h
    end
    return Ā, Q̄, h̄
end

"""
    _reverse_stationary_elements!(x̄, P̄, θ̄ca, record, dyn, n, aws, se)

Undo `_ctsem_stationary_elements_mean!` and `_ctsem_stationary_elements_cov!`.

  * the horizon, recomputed from the recorded drift on the closure's system
    (`_ctsem_stationary_horizon!`), and at the end `h̄` through its time scale
    (`_ctsem_horizon_pullback!`).
  * the mean, `m = -A \\ c` over the closure system (`_ctsem_closure_drift`),
    or its integral to the horizon (`_ctsem_stationary_solve_pullback!`): `w`
    the cotangent of `-c` from `m̄`, the marked latents' cotangents, which end
    here; then `c̄ -= w` and `Ā` within the closure. The decoupled entries are
    constants.
  * the covariance, `P = M P₀ M'`, `M` block diagonal with `M_B = Lx Lp⁻¹`:
    `P̄₀ = M' P̄ M`, `M̄ = (P̄ + P̄') M P₀` on each block, `L̄x = M̄ Lp⁻ᵀ` and
    `L̄p = -M' L̄x`, then the two Cholesky pullbacks (`_ctsem_chol_pullback!`):
    `Lp`'s into `P̄₀`, `Lx`'s into the stationary covariance's cotangent,
    which goes through the Lyapunov pullback as in `_reverse_stationary!`,
    within the closure. Not for a record of the means alone (`meanonly`),
    which left the covariance as it was.
  * beside drivers and latents the marks are conditioned on, the blocks'
    part `P = H P1 H'`, `H = I + E` (`_ctsem_stationary_drive_cov!`):
    `Ē = (P̄ + P̄') H P1` on the blocks' rows and those latents' columns, then
    `P̄1 = H' P̄ H`; `E` goes back to `D` and the blocks' regression `R`.
  * the regressions, `R = X_rG W⁻¹`, `W = X_GG`
    (`_ctsem_regression_pullback_row!`), and the conditioned block,
    `X_BB - R X_GB`, whose cotangent `C̄` adds `-(C̄ + C̄') R` to `X̄_BG` and
    `R' C̄ R` to `X̄_GG`: all into the stationary covariance's cotangent, the
    mean's and the blocks' together, for one Lyapunov pullback.
"""
function _reverse_stationary_elements!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    record::CTSEMStationaryRecord{T}, dyn::AbstractVector{Int}, n::Int, aws,
    se::CTSEMStationaryElements) where {T}
    sc = aws.reverse_scratch
    naff = aws.affine_dim
    k = length(dyn)
    inclosure = se.inclosure
    θ̄CINT = θ̄ca.CINT
    θ̄DRIFT = θ̄ca.DRIFT

    Z = se.drivers
    nz = length(Z)
    sd = aws.ekf_ws.stationary_drive
    D = record.D
    Dbar = sd.Y
    @inbounds for j in 1:nz, i in 1:naff
        Dbar[i, j] = zero(T)
    end
    h, g, tc = _ctsem_stationary_horizon!(_rs(sc.kk1, k, k), _rs(sc.kk5, k, k),
        _rs(sc.kk3, k, k), record.DRIFT, dyn, inclosure, aws.lyap_buffer, record.horizon)
    h̄ = zero(T)
    # The stationary covariance's cotangent over the diffusion states, which
    # the means' regression and the blocks add to.
    X̄ = _rs(sc.kk4, k, k)
    fill!(X̄, zero(T))
    Gm = se.given_mean
    ngm = length(Gm)
    if !isempty(se.means)
        w = _rs(sc.av1, naff)
        At = _rs(sc.aa1, naff, naff)
        fill!(w, zero(T))
        Rmbar = sd.Rmbar
        @inbounds for i in se.means
            w[i] = x̄[i]
            # x_i = k_i + D[i, :] z̄ + R[i, :] e: the drivers' initial means
            # take their share, D and R their cotangents.
            for j in 1:nz
                Dbar[i, j] += x̄[i] * record.zbar[j]
                x̄[Z[j]] += D[i, j] * x̄[i]
            end
            for g in 1:ngm
                Rmbar[i, g] = x̄[i] * record.em[g]
            end
        end
        # e_g = x_g - k_g - D[g, :] z̄, with cotangent R[:, g]' x̄.
        @inbounds for g in 1:ngm
            eg = zero(T)
            for i in se.means
                eg += record.Rm[i, g] * x̄[i]
            end
            x̄[Gm[g]] += eg
            w[Gm[g]] -= eg
            for j in 1:nz
                Dbar[Gm[g], j] -= eg * record.zbar[j]
                x̄[Z[j]] -= D[Gm[g], j] * eg
            end
        end
        if ngm > 0
            for i in se.means
                _ctsem_regression_pullback_row!(X̄, Rmbar, i, record.Rm, record.Lm, dyn, Gm)
            end
        end
        @inbounds for i in se.means
            x̄[i] = zero(T)
        end
        @inbounds for j in 1:naff, i in 1:naff
            At[i, j] = _ctsem_closure_drift(record.DRIFT, inclosure, i, j)
        end
        Ā, h̄m = _ctsem_stationary_solve_pullback!(w, At, record, aws, naff, h)
        h̄ += h̄m
        @inbounds for i in 1:naff
            _ctsem_in_closure(inclosure, i) || continue
            θ̄CINT[i] -= w[i]
            for j in 1:naff
                _ctsem_in_closure(inclosure, j) || continue
                θ̄DRIFT[i, j] += Ā[i, j]
            end
            # A k = D c_z - c: D and the drivers' CINT take their shares.
            for j in 1:nz
                Dbar[i, j] += w[i] * record.cz[j]
                θ̄CINT[Z[j]] += D[i, j] * w[i]
            end
        end
    end
    if isempty(se.blocks) || record.meanonly
        ngm > 0 && (h̄ += _reverse_stationary_closure_cov!(X̄, θ̄ca, record, dyn, n,
            aws, se, h))
        _ctsem_horizon_pullback!(θ̄DRIFT, h̄ * g, tc, record.DRIFT, dyn, inclosure, aws)
        return _reverse_stationary_drive!(θ̄DRIFT, record, aws, se)
    end
    # The part from the drivers and the latents the blocks are conditioned on,
    # P = H P1 H' with H = I + E (`_ctsem_stationary_drive_cov!`):
    # Ē = (P̄ + P̄') H P1 on the blocks' rows and those latents' columns, and
    # P̄1 = H' P̄ H, their rows and then columns.
    Gc = se.given_cov
    ngc = length(Gc)
    nu = nz + ngc
    if nu > 0
        P1 = record.P1
        E = record.E
        Ebar = sd.Ebar
        H = _rs(sc.nn1, n, n)
        GP = _rs(sc.nn2, n, n)
        @inbounds for j in 1:n, i in 1:n
            H[i, j] = P̄[i, j] + P̄[j, i]
            GP[i, j] = P1[i, j]
        end
        @inbounds for B in se.blocks, s in B, c in 1:n
            v = zero(T)
            for u in 1:nu
                v += E[s, u] * P1[_ctsem_drive_latent(se, u, nz), c]
            end
            GP[s, c] += v
        end
        @inbounds for B in se.blocks, s in B, u in 1:nu
            v = zero(T)
            for l in 1:n
                v += H[s, l] * GP[l, _ctsem_drive_latent(se, u, nz)]
            end
            Ebar[s, u] = v
        end
        @inbounds for u in 1:nu, c in 1:n
            v = zero(T)
            for B in se.blocks, s in B
                v += E[s, u] * P̄[s, c]
            end
            P̄[_ctsem_drive_latent(se, u, nz), c] += v
        end
        @inbounds for u in 1:nu, q in 1:n
            v = zero(T)
            for B in se.blocks, s in B
                v += P̄[q, s] * E[s, u]
            end
            P̄[q, _ctsem_drive_latent(se, u, nz)] += v
        end
        # E[s, j] = D[s, j] - R[s, :] D[G, j] on a driver, R[s, g] on a given
        # latent.
        Rcbar = sd.Rcbar
        @inbounds for B in se.blocks, s in B
            for g in 1:ngc
                Rcbar[s, g] = Ebar[s, nz + g]
            end
            for j in 1:nz
                e = Ebar[s, j]
                Dbar[s, j] += e
                for g in 1:ngc
                    Dbar[Gc[g], j] -= record.Rc[s, g] * e
                    Rcbar[s, g] -= e * D[Gc[g], j]
                end
            end
        end
    end

    Pold = record.Pold
    M = record.M
    G = _rs(sc.nn1, n, n)
    @inbounds for j in 1:n, i in 1:n
        G[i, j] = P̄[i, j] + P̄[j, i]
    end
    # Y = M P₀: the blocks' rows transformed, the rest as they were.
    Y = _rs(sc.nn2, n, n)
    @inbounds for j in 1:n, i in 1:n
        Y[i, j] = Pold[i, j]
    end
    o = 0
    for B in se.blocks
        b = length(B)
        r = (o + 1):(o + b)
        mb = view(M, r, r)
        @inbounds for j in 1:n, p in 1:b
            s = zero(T)
            for q in 1:p
                s += mb[p, q] * Pold[B[q], j]
            end
            Y[B[p], j] = s
        end
        o += b
    end
    # M̄ on each block, packed as M is: the block's rows of G times its
    # columns of Y.
    Mbar = _rs(sc.nn3, n, n)
    o = 0
    for B in se.blocks
        b = length(B)
        r = (o + 1):(o + b)
        mbar = view(Mbar, r, r)
        @inbounds for q in 1:b, p in 1:b
            s = zero(T)
            for l in 1:n
                s += G[B[p], l] * Y[l, B[q]]
            end
            mbar[p, q] = s
        end
        o += b
    end
    # P̄₀ = M' P̄ M: the blocks' rows, then their columns.
    tmp = _rs(sc.nn4, n, n)
    o = 0
    for B in se.blocks
        b = length(B)
        r = (o + 1):(o + b)
        mb = view(M, r, r)
        @inbounds for j in 1:n, p in 1:b
            s = zero(T)
            for q in p:b
                s += mb[q, p] * P̄[B[q], j]
            end
            tmp[p, j] = s
        end
        @inbounds for j in 1:n, p in 1:b
            P̄[B[p], j] = tmp[p, j]
        end
        o += b
    end
    o = 0
    for B in se.blocks
        b = length(B)
        r = (o + 1):(o + b)
        mb = view(M, r, r)
        @inbounds for i in 1:n, p in 1:b
            s = zero(T)
            for q in p:b
                s += P̄[i, B[q]] * mb[q, p]
            end
            tmp[p, i] = s
        end
        @inbounds for i in 1:n, p in 1:b
            P̄[i, B[p]] = tmp[p, i]
        end
        o += b
    end
    # The factors' pullbacks: Lp's into P̄₀, Lx's into the stationary
    # covariance's cotangent over the diffusion states.
    o = 0
    for B in se.blocks
        b = length(B)
        r = (o + 1):(o + b)
        lx = view(record.LX, r, r)
        lp = view(record.LP, r, r)
        mb = view(M, r, r)
        mbar = view(Mbar, r, r)
        Lxbar = _rs(sc.Abar, b, b)
        Lpbar = _rs(sc.Pbar_new, b, b)
        W = _rs(sc.Ps, b, b)
        Ab = _rs(sc.nn5, b, b)
        @inbounds for q in 1:b, p in 1:b
            Lxbar[p, q] = mbar[p, q]
        end
        _ctsem_right_solve_lower_t!(Lxbar, lp, b)
        @inbounds for q in 1:b, p in 1:b
            s = zero(T)
            for l in p:b
                s += mb[l, p] * Lxbar[l, q]
            end
            Lpbar[p, q] = -s
        end
        _ctsem_chol_pullback!(Ab, lp, Lpbar, b, W)
        @inbounds for q in 1:b, p in 1:b
            P̄[B[p], B[q]] += Ab[p, q]
        end
        _ctsem_chol_pullback!(Ab, lx, Lxbar, b, W)
        @inbounds for q in 1:b, p in 1:b
            pp = findfirst(==(B[p]), dyn)
            qq = findfirst(==(B[q]), dyn)
            (pp === nothing || qq === nothing) && continue
            X̄[pp, qq] += Ab[p, q]
        end
        # The block conditioned on the given latents, C = X_BB - R X_GB:
        # X̄_BG -= (C̄ + C̄') R and X̄_GG += R' C̄ R.
        @inbounds for g in 1:ngc
            pg = findfirst(==(Gc[g]), dyn)
            pg === nothing && continue
            for p in 1:b
                pp = findfirst(==(B[p]), dyn)
                pp === nothing && continue
                v = zero(T)
                for q in 1:b
                    v += (Ab[p, q] + Ab[q, p]) * record.Rc[B[q], g]
                end
                X̄[pp, pg] -= v
            end
            for h in 1:ngc
                ph = findfirst(==(Gc[h]), dyn)
                ph === nothing && continue
                v = zero(T)
                for p in 1:b, q in 1:b
                    v += record.Rc[B[p], g] * Ab[p, q] * record.Rc[B[q], h]
                end
                X̄[pg, ph] += v
            end
        end
        o += b
    end
    # The blocks' regression on the given latents, from E's cotangent.
    if ngc > 0
        for B in se.blocks, s in B
            _ctsem_regression_pullback_row!(X̄, sd.Rcbar, s, record.Rc, record.Lc, dyn, Gc)
        end
    end
    h̄ += _reverse_stationary_closure_cov!(X̄, θ̄ca, record, dyn, n, aws, se, h)
    _ctsem_horizon_pullback!(θ̄DRIFT, h̄ * g, tc, record.DRIFT, dyn, inclosure, aws)
    return _reverse_stationary_drive!(θ̄DRIFT, record, aws, se)
end

"""
    _reverse_stationary_closure_cov!(X̄, θ̄ca, record, dyn, n, aws, se, h)

Undo `_ctsem_stationary_closure_cov!` from the stationary covariance's
cotangent `X̄` over the diffusion states, at the horizon `h`: the pullback on
the closure's drift (`_ctsem_stationary_noise_pullback!`), its drift's
cotangent within the closure and its noise's deferred as a prediction's is
(`_defer_diffusion!`). The horizon's cotangent is returned.
"""
function _reverse_stationary_closure_cov!(X̄, θ̄ca, record::CTSEMStationaryRecord{T},
        dyn::AbstractVector{Int}, n::Int, aws, se::CTSEMStationaryElements, h) where {T}
    sc = aws.reverse_scratch
    k = length(dyn)
    inclosure = se.inclosure
    θ̄DRIFT = θ̄ca.DRIFT
    Ad = _rs(sc.kk1, k, k)
    @inbounds for j in 1:k, i in 1:k
        Ad[i, j] = _ctsem_closure_drift(record.DRIFT, inclosure, dyn[i], dyn[j])
    end
    Ād, Q̄d, h̄ = _ctsem_stationary_noise_pullback!(Ad, record, X̄, aws, k, h)
    Qc_bar = _rs(sc.nn5, n, n)
    fill!(Qc_bar, zero(T))
    @inbounds for j in 1:k, i in 1:k
        (_ctsem_in_closure(inclosure, dyn[i]) &&
            _ctsem_in_closure(inclosure, dyn[j])) || continue
        θ̄DRIFT[dyn[i], dyn[j]] += Ād[i, j]
        Qc_bar[dyn[i], dyn[j]] = Q̄d[i, j]
    end
    _defer_diffusion!(aws, record.DIFFUSION, Qc_bar, θ̄ca, n)
    return h̄
end

"""
    _ctsem_regression_pullback_row!(X̄, R̄, i, R, L, dyn, G)

Undo row `i` of `_ctsem_stationary_regression_row!`, `R = X_iG W⁻¹` with
`W = X_GG = L L'`: `T̄ = R̄ W⁻¹` (in place of `R̄`'s row), then `X̄_iG += T̄`
and `X̄_GG -= R' T̄`, over the diffusion states `dyn`.
"""
function _ctsem_regression_pullback_row!(X̄, R̄, i::Int, R, L, dyn, G)
    ng = length(G)
    _ctsem_chol_solve_row!(R̄, i, L, ng)
    p = findfirst(==(i), dyn)
    @inbounds for g in 1:ng
        pg = findfirst(==(G[g]), dyn)
        pg === nothing && continue
        p === nothing || (X̄[p, pg] += R̄[i, g])
        for h in 1:ng
            ph = findfirst(==(G[h]), dyn)
            ph === nothing && continue
            X̄[pg, ph] -= R[i, g] * R̄[i, h]
        end
    end
    return nothing
end

"""
    _reverse_stationary_drive!(θ̄DRIFT, record, aws, se)

Undo `_ctsem_stationary_drive!`, `A D - D Ω = -B`, from `D̄` as the mean and
the covariance left it in `aws.ekf_ws.stationary_drive.Y`: `Λ` from the
adjoint system `A' Λ - Λ Ω' = D̄`, then `Ā = -Λ D'` within the closure (its
decoupled entries are constants), `B̄ = -Λ` and `Ω̄ = D' Λ`. Nothing without
drivers.
"""
function _reverse_stationary_drive!(θ̄DRIFT, record::CTSEMStationaryRecord{T}, aws,
        se::CTSEMStationaryElements) where {T}
    Z = se.drivers
    nz = length(Z)
    nz == 0 && return nothing
    sd = aws.ekf_ws.stationary_drive
    Dbar = sd.Y
    D = record.D
    A = record.DRIFT
    inclosure = se.inclosure
    naff = size(D, 1)
    N = naff * nz
    K = sd.K
    r = sd.r
    @inbounds for c in 1:N, q in 1:N
        K[q, c] = zero(T)
    end
    @inbounds for j in 1:nz
        o = (j - 1) * naff
        for m in 1:naff, i in 1:naff
            K[o + i, o + m] = _ctsem_closure_drift(A, inclosure, m, i)
        end
        for l in 1:nz
            ol = (l - 1) * naff
            w = A[Z[j], Z[l]]
            for i in 1:naff
                K[o + i, ol + i] -= w
            end
        end
        for i in 1:naff
            r[o + i] = Dbar[i, j]
        end
    end
    _solve_square_system_generic!(K, r, sd.piv, N)
    @inbounds for i in 1:naff
        _ctsem_in_closure(inclosure, i) || continue
        for m in 1:naff
            _ctsem_in_closure(inclosure, m) || continue
            v = zero(T)
            for j in 1:nz
                v += r[(j - 1) * naff + i] * D[m, j]
            end
            θ̄DRIFT[i, m] -= v
        end
        for j in 1:nz
            θ̄DRIFT[i, Z[j]] -= r[(j - 1) * naff + i]
        end
    end
    @inbounds for j in 1:nz, l in 1:nz
        v = zero(T)
        for i in 1:naff
            v += D[i, l] * r[(j - 1) * naff + i]
        end
        θ̄DRIFT[Z[l], Z[j]] += v
    end
    return nothing
end

"""
Undo one TD-predictor impulse: `x⁺ = x + TDPREDEFFECT td`, `P⁺ = Jtd P Jtd'`.

Temporaries from `sc` and products by the engine's kernels, as in
`_reverse_predict!`: this runs once per row with a TD predictor, and the BLAS
products it used to take lock (`small_linalg.jl`).
"""
function _reverse_td!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    record::CTSEMTDRecord{T}, n::Int, sc::CTSEMReverseScratch{T}, eye::Bool) where {T}
    td = record.tdpreds
    θ̄TD = θ̄ca.TDPREDEFFECT
    @inbounds for j in eachindex(td), i in 1:n
        θ̄TD[i, j] += x̄[i] * td[j]
    end
    Ps = _symmetrize_into!(_rs(sc.Ps, n, n), P̄)
    if eye
        # `Jtd' Ps Jtd` is `Ps`, and a fixed Jtd's cotangent reaches nothing.
        @inbounds for j in 1:n, i in 1:n
            P̄[i, j] = Ps[i, j]
        end
        return nothing
    end
    Jtd = record.Jtd
    # Jtd_bar = Ps Jtd P' + Ps' Jtd P; `Ps` is symmetric, so both terms start
    # from `Ps Jtd`.
    PJ = _ctsem_mul!(_rs(sc.nn1, n, n), Ps, Jtd)
    Jtd_bar = _ctsem_mulNT!(_rs(sc.nn2, n, n), PJ, record.P_in)
    _ctsem_mul!(Jtd_bar, PJ, record.P_in, one(T), one(T))
    θ̄Jtd = θ̄ca.Jtd
    @inbounds for j in 1:n, i in 1:n
        θ̄Jtd[i, j] += Jtd_bar[i, j]
    end
    JP = _ctsem_mulTN!(_rs(sc.nn1, n, n), Jtd, Ps)
    _ctsem_mul!(P̄, JP, Jtd)
    # The mean update is a pure translation, so x̄ passes through unchanged.
    return nothing
end

"""
    _reverse_update!(x̄, P̄, Θ̄, θ̄ca, record, n, sc, hyb, xp̄, llbar)

Undo one measurement update: the cotangents of the posterior mean and covariance
become the prior's, and the measurement's are added to `θ̄ca` and `Θ̄`. The
steps' own reverse is `_sequential_reverse!`; around it, the innovations at the
prior mean `r = y - mu - Lambda x`, the whitening, and the integrated
deviations' share. `llbar` is the cotangent of the log likelihood the row added:
one, or a mixture component's share (`_reverse_mixture!`).
"""
function _reverse_update!(x̄::Vector{T}, P̄::Matrix{T}, Θ̄::Matrix{T}, θ̄ca,
    record::CTSEMUpdateRecord{T}, n::Int, sc::CTSEMReverseScratch{T},
    hyb::Union{Nothing,CTSEMHybridTape{T}}, xp̄::Vector{T}, llbar::T=one(T)) where {T}
    o = record.observed
    m = length(o)
    m == 0 && return nothing
    st, b = record.steps, sc.update
    q = hyb === nothing ? 0 : hyb.q
    q == 0 || _hybrid_reverse_steps!(hyb, b, st, n, m)
    _sequential_reverse!(b, st, x̄, P̄, n, m, llbar, q > 0)
    st.correlated && _unwhiten!(b.R, b.h, b.r, q == 0 ? b.W : hyb.wbar, b.L, b.W, st.L, st.h,
        st.r, st.w0, n, m, q, llbar)
    _reverse_errors!(Θ̄, b, st, o, m)

    # r = y - (Λ x + μ), so μ̄ = -r̄ and Λ̄ = -r̄ x'.
    Λ, x, H̄, r̄, Λ̄ = record.Lambda, record.state_in, b.h, b.r, b.kx
    @inbounds for i in 1:m, j in 1:n
        Λ̄[j, i] = -r̄[i] * x[j]
        x̄[j] -= Λ[i, j] * r̄[i]
    end
    q == 0 || _hybrid_reverse_loading!(hyb, Λ̄, record, n, m)
    θ̄MM, θ̄LAMBDA, θ̄Jy = θ̄ca.MANIFESTMEANS, θ̄ca.LAMBDA, θ̄ca.Jy
    if record.relin == 0
        @inbounds for i in 1:m
            θ̄MM[o[i]] -= r̄[i]
            for j in 1:n
                θ̄LAMBDA[o[i], j] += Λ̄[j, i]
                θ̄Jy[o[i], j] += H̄[j, i]
            end
        end
    else
        # Relinearised (`_ekf_iterated_rows!`): the loading was Jy and the
        # intercept `c = MANIFESTMEANS + (LAMBDA - Jy) x_lin`, whose cotangent
        # is `-r̄`, all three at the linearisation point.
        xl = record.x_lin
        @inbounds for i in 1:m
            c̄ = -r̄[i]
            θ̄MM[o[i]] += c̄
            for j in 1:n
                θ̄LAMBDA[o[i], j] += c̄ * xl[j]
                θ̄Jy[o[i], j] += Λ̄[j, i] + H̄[j, i] - c̄ * xl[j]
            end
        end
        _relin_route!(x̄, xp̄, record.Lambda_lin, Λ, r̄, n, m, record.relin == 1)
    end
    return nothing
end

"""The error variances' cotangents, or the errors' covariance's where they may
covary, into the full-size `Θ̄`."""
@inline function _reverse_errors!(Θ̄::Matrix, b::CTSEMUpdateBars, st::CTSEMUpdateSteps, o,
    m::Int)
    if st.correlated
        @inbounds for j in 1:m, i in 1:m
            Θ̄[o[i], o[j]] += b.R[i, j]
        end
    else
        @inbounds for i in 1:m
            Θ̄[o[i], o[i]] += b.d[i]
        end
    end
    return nothing
end

"""
    _relin_route!(x̄, xp̄, Λ, H, ỹ̄, n, m, first)

The end of a relinearised step's reverse. `x̄` holds the cotangent of the row's
prior mean, which joins `xp̄`, and leaves as that of the linearisation point,
through the intercept `c = MANIFESTMEANS + (Λ - H) x_lin` whose cotangent is
`-ỹ̄`. At the first step the point is the prior mean itself, so the two meet
there and `xp̄` is spent.
"""
function _relin_route!(x̄::Vector{T}, xp̄::Vector{T}, Λ, H, ỹ̄, n::Int, m::Int,
    first::Bool) where {T}
    @inbounds for j in 1:n
        xp̄[j] += x̄[j]
        acc = zero(T)
        for i in 1:m
            acc -= (Λ[i, j] - H[i, j]) * ỹ̄[i]
        end
        x̄[j] = acc
    end
    if first
        @inbounds for j in 1:n
            x̄[j] += xp̄[j]
            xp̄[j] = zero(T)
        end
    end
    return nothing
end

"""
    _reverse_relin!(x̄, xp̄, P̄, Θ̄, θ̄ca, record, n, sc)

Undo one step of an iterated update (`_ekf_relin_mean!`): the mean `x⁺` of the
update of the prior `x_p` with the loading `H` and the innovation

    r = y - H x_p - c,    c = MANIFESTMEANS + (LAMBDA - H) x_lin,

and the step `x_lin + α (x⁺ - x_lin)` taken towards it. `x̄` is the cotangent of
that step: the prior mean's share goes to `xp̄`, the covariance's to `P̄` (the
prior's, the covariance at this point of the row), the errors' to `Θ̄`, the
measurement's to `θ̄ca`, and `x̄` leaves as the linearisation point's
(`_relin_route!`). The steps' posterior covariance and likelihood go nowhere, so
their cotangents are zero.
"""
function _reverse_relin!(x̄::Vector{T}, xp̄::Vector{T}, P̄::Matrix{T}, Θ̄::Matrix{T},
    θ̄ca, record::CTSEMRelinRecord{T}, n::Int, sc::CTSEMReverseScratch{T}) where {T}
    o = record.observed
    m = length(o)
    st, b = record.steps, sc.update
    H, xp, xl = record.H, record.state_in, record.x_lin
    # The step: `α x̄` reaches the mean `x⁺`, the rest the point it left.
    α = T(record.alpha)
    keep, P̄own = b.x, b.Pbar
    @inbounds for j in 1:n
        keep[j] = (one(T) - α) * x̄[j]
        x̄[j] *= α
    end
    fill!(P̄own, zero(T))
    _sequential_reverse!(b, st, x̄, P̄own, n, m, zero(T), false)
    st.correlated && _unwhiten!(b.R, b.h, b.r, b.W, b.L, b.W, st.L, st.h, st.r, st.w0, n, m,
        0, zero(T))
    @inbounds for j in 1:n, i in 1:n
        P̄[i, j] += P̄own[i, j]
    end
    _reverse_errors!(Θ̄, b, st, o, m)
    H̄, r̄ = b.h, b.r
    θ̄MM, θ̄LAMBDA, θ̄Jy = θ̄ca.MANIFESTMEANS, θ̄ca.LAMBDA, θ̄ca.Jy
    @inbounds for i in 1:m
        θ̄MM[o[i]] -= r̄[i]
        for j in 1:n
            θ̄LAMBDA[o[i], j] -= r̄[i] * xl[j]
            θ̄Jy[o[i], j] += H̄[j, i] + r̄[i] * (xl[j] - xp[j])
            x̄[j] -= H[i, j] * r̄[i]
        end
    end
    _relin_route!(x̄, xp̄, record.Lambda, H, r̄, n, m, record.first)
    @inbounds for j in 1:n
        x̄[j] += keep[j]
    end
    return nothing
end

"""
    _ctsem_reverse_tape!(tape, sp, aws, n, m, replay)

Walk one subject's tape backwards, *accumulating* into `aws.theta_bar`, the
cotangent of the materialized parameter matrices. `replay` holds the
subject's inputs to its filter (`CTSEMMixtureReplay`), which a mixture
update's run again reads.

Deliberately stops there rather than going on to the free parameters: whether
`theta_bar` can be shared across subjects (and the parameter layer therefore
unwound once instead of once per subject) is a property of the model, not of
one tape. See `_ctsem_parameter_layer_shareable`.

`theta_bar` is *not* zeroed here. The caller owns that, because sharing is the
whole point.
"""
function _ctsem_reverse_tape!(tape::CTSEMAdjointTape{T},
    sp::EKFParameters, aws, n::Int, m::Int, replay) where {T}
    x̄ = aws.x_bar
    P̄ = aws.P_bar
    Θ̄ = aws.manifest_cov_bar
    θ̄ = aws.theta_bar
    fill!(x̄, zero(T)); fill!(P̄, zero(T)); fill!(Θ̄, zero(T))
    resize!(tape.xp_bar, n)
    fill!(tape.xp_bar, zero(T))
    # A walk starts with nothing deferred. The end of a walk flushes both, but
    # a walk an exception left would hand its pending cotangent to the next
    # subject's, which with `_defer_diffusion!`'s comparison skipped would
    # merge into it unseen. Except a batch that spans the chunk's subjects
    # (`chunk_active`), which the chunk clears when it starts.
    (aws.chunk_active && aws.chunk_mvar) || (aws.mvar_pending = false)
    (aws.chunk_active && aws.chunk_dvar) || (aws.dvar_pending = false)
    aws.series_reverse.noise_bar.pending = false
    aws.series_reverse.intercept_bar.pending = false
    aws.stationary_bar.pending = false
    # Constructed here rather than read from the workspace on purpose: a
    # `ComponentVector` view is a free wrapper around `θ̄`, but a workspace
    # field holding one has to be `Any`-typed (its axis type is model
    # specific), and reading it would make every `θ̄ca.DRIFT[i,j] +=` in the
    # loop below a dynamic dispatch. Measured at 45% of the whole reverse
    # pass when this was done the other way.
    θ̄ca = CTSEMPars(θ̄, sp.parameter_axis)
    dyn = aws.diffusion_state_indices

    entry_index = length(tape.program)
    while entry_index >= 1
        kind, index = tape.program[entry_index]
        if kind === :mixture
            # A row's mixture update: `_reverse_mixture!` walks its components'
            # entries and returns where the row's mixture began.
            entry_index = _reverse_mixture!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape,
                tape.mixtures[index], sp, aws, n, m, dyn)
        elseif kind === :mixcheck
            # The same, run again from what the row kept (`CTSEMMixtureCheck`).
            _reverse_mixture_check!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, tape.mixchecks[index], sp,
                aws, n, m, dyn, replay)
        elseif kind === :drawn
            # A row's runs over drawn values, recorded (`_reverse_drawn!`).
            entry_index = _reverse_drawn!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, tape.drawns[index],
                sp, aws, n, m, dyn, replay, one(T))
        else
            _reverse_entry!(kind, index, x̄, P̄, Θ̄, θ̄, θ̄ca, tape, sp, aws, n, m, dyn,
                one(T))
        end
        entry_index -= 1
    end
    # Before the diffusion's release, which these feed. A batch
    # that spans the chunk's subjects stays pending; the chunk releases it.
    _flush_intervals!(aws, θ̄ca, n)
    (aws.chunk_active && aws.chunk_mvar) || _flush_manifestvar!(aws, θ̄ca, m)
    (aws.chunk_active && aws.chunk_dvar) || _flush_diffusion!(aws, θ̄ca, n)

    return θ̄
end

"""
    _reverse_entry!(kind, index, x̄, P̄, Θ̄, θ̄, θ̄ca, tape, sp, aws, n, m, dyn, llbar)

Reverse one tape entry (`_ctsem_reverse_tape!`). `llbar` is the cotangent of
the log likelihood an update entry adds: one, or inside a mixture component
that component's share (`_reverse_mixture!`).
"""
function _reverse_entry!(kind::Symbol, index::Int, x̄::Vector{T}, P̄::Matrix{T},
    Θ̄::Matrix{T}, θ̄, θ̄ca, tape::CTSEMAdjointTape{T}, sp::EKFParameters, aws,
    n::Int, m::Int, dyn, llbar::T) where {T}
    if kind === :update
        _reverse_update!(x̄, P̄, Θ̄, θ̄ca, tape.updates[index], n, aws.reverse_scratch,
            _ekf_hybrid_tape(aws.ekf_ws, tape), tape.xp_bar, llbar)
    elseif kind === :relin
        # A step of an iterated update, between the row's final update and
        # its update-group evaluations (`_ekf_iterated_rows!`).
        _reverse_relin!(x̄, tape.xp_bar, P̄, Θ̄, θ̄ca, tape.relins[index], n,
            aws.reverse_scratch)
    elseif kind === :hybrid
        # The integrated deviations' closing term; last in the forward, so
        # first here (`CTSEMHybrid`).
        _ekf_gaussian_call(aws.ekf_ws, _reverse_hybrid_marginal!, _ekf_hybrid_refused,
            tape.hyb, n, _hybrid_cap(sp.hybrid), sp.hybrid)
    elseif kind === :binary
        # Before the Gaussian block of the same row, because the forward
        # applied the categorical items after it. By the workspace's type,
        # so a model with no categorical indicator, whose tape never holds
        # one, does not compile the categorical reverse; see
        # `_ekf_categorical_call`.
        _ekf_categorical_call(aws.ekf_ws, _reverse_binary!, x̄, P̄, θ̄ca,
            tape.binaries[index], n, llbar)
    elseif kind === :catprior
        # The row's categorical intercepts, once its Gaussian update is undone
        # (`_record_catprior!`).
        priorbar = tape.binaries[index].priorbar
        @inbounds for i in 1:n
            x̄[i] += priorbar[i]
        end
    elseif kind === :td
        _reverse_td!(x̄, P̄, θ̄ca, tape.tds[index], n, aws.reverse_scratch,
            aws.ekf_ws.td_identity)
    elseif kind === :drawnshift
        # A run's drawn values acting on the states (drawn_update.jl).
        _reverse_drawn_shift!(x̄, P̄, θ̄ca, tape.dshifts[index], n)
    elseif kind === :predict
        _reverse_predict!(x̄, P̄, θ̄ca, tape.predicts[index], dyn, n, aws,
            _ekf_hybrid_tape(aws.ekf_ws, tape))
    elseif kind === :moment
        # Between its substep's prediction and the group at the mean.
        _reverse_moment!(x̄, P̄, θ̄, θ̄ca, tape.moments[index], tape, sp, aws, n, m)
    elseif kind === :midpoint
        _reverse_midpoint!(x̄, P̄, aws)
    elseif kind === :group
        # Only a group that writes a JAx cell can consume a queued Fréchet
        # contribution (its reverse zeroes that cell's cotangent).
        # Flushing before *every* group instead would break the batch on
        # ctsem's default model, whose individually varying MANIFESTMEANS
        # puts a group between every pair of prediction substeps in an
        # otherwise entirely linear model.
        (aws.groups_write_jax || aws.groups_write_diffusion) &&
            _flush_intervals!(aws, θ̄ca, n)
        aws.groups_write_jax && _flush_frechet!(aws)
        aws.groups_write_manifestvar && _flush_manifestvar!(aws, θ̄ca, m)
        aws.groups_write_diffusion && _flush_diffusion!(aws, θ̄ca, n)
        _reverse_group!(θ̄, x̄, tape.groups[index], sp, aws)
    elseif kind === :theta
        # Deferred rather than pushed back here; see `_defer_manifestvar!`.
        _defer_manifestvar!(aws, tape.thetas[index].MANIFESTVAR, Θ̄, θ̄ca, m)
        fill!(Θ̄, zero(T))
    elseif kind === :stationary
        _reverse_stationary!(x̄, P̄, θ̄ca, tape.stationaries[index], dyn, n, aws)
    elseif kind === :stationary_elements
        _reverse_stationary_elements!(x̄, P̄, θ̄ca, tape.stationaries[index], dyn,
            n, aws, sp.stationary_elements)
    elseif kind === :init
        # Initial means folded into the first state (`_hybrid_fold!`): the
        # factor's cotangent from the first state's, before either is
        # handed on below.
        tape.hyb.fold && _reverse_hybrid_fold!(tape.hyb, x̄, P̄, n,
            _hybrid_items(sp.hybrid), sp.hybrid)
        θ̄T0M = θ̄ca.T0MEANS
        @inbounds for i in 1:n
            θ̄T0M[i] += x̄[i]
        end
        fill!(x̄, zero(T))
        # The population block first, while P̄ still holds its
        # cotangent, then mask those rows and columns out so the T0VAR
        # pullback sees only what survived the overwrite. See the note on
        # `_apply_population_block!` in kalman_filters.jl for the forward
        # order this mirrors.
        popidx = aws.sp.population_indices
        if !isempty(popidx)
            k = length(popidx)
            # The forward pass wrote `k_a k_b block[a,b]` into P, so the
            # cotangent picks up the same factors on its way back. Missing
            # them leaves the likelihood right and the gradient wrong.
            popscale = aws.sp.population_scale
            # Scratch rather than three new matrices per subject: nothing
            # else in the walk is live at its start, and `k <= n`.
            sc = aws.reverse_scratch
            popbar = _rs(sc.nn1, k, k)
            @inbounds for b in 1:k, a in 1:k
                popbar[a, b] = popscale[a] * popscale[b] *
                    P̄[popidx[a], popidx[b]]
            end
            popsym = _symmetrize_into!(_rs(sc.nn3, k, k), popbar)
            if aws.chunk_active && aws.chunk_pop
                _defer_population!(aws, tape.inits[index].POPRAW, popsym, θ̄, k)
            else
                _pullback_population!(θ̄, tape.inits[index].POPRAW, popsym, aws, k)
            end
            @inbounds for sidx in popidx
                for j in 1:n
                    P̄[sidx, j] = zero(T)
                end
                for i in 1:n
                    P̄[i, sidx] = zero(T)
                end
            end
        end
        sym = _symmetrize_into!(_rs(aws.reverse_scratch.sym, n, n), P̄)
        if aws.chunk_active && aws.chunk_t0var
            _defer_t0var!(aws, tape.inits[index].T0VAR, sym, θ̄ca, n)
        else
            _pullback_t0var!(θ̄ca, tape.inits[index].T0VAR, sym, aws, n)
        end
        fill!(P̄, zero(T))
    else
        throw(ArgumentError("adjoint: unknown tape entry $(kind)"))
    end
    return nothing
end

"""
    _defer_manifestvar!(aws, mat, cov_bar, theta_bar_ca, m)

Hold this row's measurement-covariance cotangent instead of pushing it back.

`sdcovsqrt2cov`'s reverse is linear in the cotangent, so rows sharing a
MANIFESTVAR can sum their cotangents and pay for one pullback rather than one
each. Whether they share it is asked of the matrix itself rather than assumed
from the model: a state-dependent MANIFESTVAR changes between rows, and the
tape stores each row's own copy, so the comparison is exact and costs O(m^2)
against a pullback's O(m^3) plus a correlation square root.

The batch is released by `_flush_manifestvar!`, which the tape walk calls when
the matrix changes, before a transform group that writes MANIFESTVAR cells
(that group's reverse zeroes those cotangents, so a contribution arriving after
it would be attributed to the raw parameter instead of through the transform),
and at the end of the subject.
"""
function _defer_manifestvar!(aws, mat, cov_bar, θ̄ca, m::Int)
    if aws.mvar_pending && _ctsem_same_matrix(aws.mvar_mat, mat, m)
        @inbounds for j in 1:m, i in 1:m
            aws.mvar_bar[i, j] += cov_bar[i, j]
        end
        return nothing
    end
    _flush_manifestvar!(aws, θ̄ca, m)
    @inbounds for j in 1:m, i in 1:m
        aws.mvar_mat[i, j] = mat[i, j]
        aws.mvar_bar[i, j] = cov_bar[i, j]
    end
    aws.mvar_pending = true
    return nothing
end

"""
    _defer_diffusion!(aws, mat, cov_bar, theta_bar_ca, n)

`_defer_manifestvar!` for DIFFUSION, and the same argument applies with more
force: the prediction reverse runs once per *substep*, so a model with a
substep mesh pushes the same matrix back several times per row.
"""
function _defer_diffusion!(aws, mat, cov_bar, θ̄ca, n::Int)
    # No group writing DIFFUSION means one matrix for the whole walk, so the
    # comparison, per substep, can only succeed: it is skipped then.
    if aws.dvar_pending && (!aws.groups_write_diffusion ||
            _ctsem_same_matrix(aws.dvar_mat, mat, n))
        @inbounds for j in 1:n, i in 1:n
            aws.dvar_bar[i, j] += cov_bar[i, j]
        end
        return nothing
    end
    _flush_diffusion!(aws, θ̄ca, n)
    @inbounds for j in 1:n, i in 1:n
        aws.dvar_mat[i, j] = mat[i, j]
        aws.dvar_bar[i, j] = cov_bar[i, j]
    end
    aws.dvar_pending = true
    return nothing
end

"""
The cotangent of the stationary covariance `X` that the intervals under one
drift and diffusion share (`_reverse_predict!`), held until either changes:
`X`'s pullback, a transposed Lyapunov solve and two products, is linear in it.
`J` and `X` are the blocks over the `k` diffusing states, `DIFFUSION` the raw
matrix the covariance was built from.
"""
mutable struct CTSEMStationaryBar{T}
    pending::Bool
    J::Matrix{T}
    X::Matrix{T}
    DIFFUSION::Matrix{T}
    Xbar::Matrix{T}
    Jbar::Matrix{T}
    Qbar::Matrix{T}
    rhs::Matrix{T}
    Qfull::Matrix{T}
end
CTSEMStationaryBar(::Type{T}, n::Int, k::Int) where {T} = CTSEMStationaryBar{T}(false,
    zeros(T, k, k), zeros(T, k, k), zeros(T, n, n), zeros(T, k, k), zeros(T, k, k),
    zeros(T, k, k), zeros(T, k, k), zeros(T, n, n))

"""
Add `X`'s cotangent from one interval, `Ps - A' Ps A` over the diffusing states
`dyn`, to what is held, releasing that first where it belongs to another drift
or diffusion. A model with no group writing either has one of each for the walk,
and is not compared.
"""
function _defer_stationary!(aws, record, Ps, APA, θ̄ca, dyn, n::Int)
    sb = aws.stationary_bar
    k = length(dyn)
    JAx = record.JAx
    if sb.pending && (aws.groups_write_jax || aws.groups_write_diffusion)
        same = _blocks_identical(sb.X, record.Xlyap, k, k) &&
            _ctsem_same_matrix(sb.DIFFUSION, record.DIFFUSION, n)
        @inbounds for j in 1:k, i in 1:k
            same &= sb.J[i, j] == JAx[dyn[i], dyn[j]]
        end
        same || _flush_stationary!(aws, θ̄ca, n)
    end
    if !sb.pending
        @inbounds for j in 1:k, i in 1:k
            sb.J[i, j] = JAx[dyn[i], dyn[j]]
        end
        _copy_block!(sb.X, record.Xlyap, k, k)
        _copy_block!(sb.DIFFUSION, record.DIFFUSION, n, n)
        fill!(sb.Xbar, zero(eltype(sb.Xbar)))
        sb.pending = true
    end
    @inbounds for j in 1:k, i in 1:k
        sb.Xbar[i, j] += Ps[dyn[i], dyn[j]] - APA[dyn[i], dyn[j]]
    end
    return nothing
end

"""Push back whatever `_defer_stationary!` is holding, if anything: into JAx's
diffusing block, and into the diffusion covariance's cotangent, which goes on
to `_defer_diffusion!`."""
function _flush_stationary!(aws, θ̄ca, n::Int)
    sb = aws.stationary_bar
    sb.pending || return nothing
    sb.pending = false
    dyn = aws.diffusion_state_indices
    _ctsem_lyap_pullback!(sb.Jbar, sb.Qbar, sb.rhs, sb.J, sb.X, sb.Xbar, aws.lyap_buffer)
    _add_block!(θ̄ca.JAx, 1, sb.Jbar, dyn)
    fill!(sb.Qfull, zero(eltype(sb.Qfull)))
    _add_block!(sb.Qfull, 1, sb.Qbar, dyn)
    _defer_diffusion!(aws, sb.DIFFUSION, sb.Qfull, θ̄ca, n)
    return nothing
end

"""
    _flush_intervals!(aws, θ̄ca, n)

Release the cotangents the intervals left on what they share: the stationary
covariance (`_flush_stationary!`), and the series route's powers
(`SeriesTable`), pulled through the power chains once, into JAx's
diffusing and affine blocks and, for the noise, into the diffusion covariance,
which goes on to `_defer_diffusion!` against the raw DIFFUSION the intervals
read. Linear in what was accumulated, so releasing once for a run of intervals
is exact. The tape walk calls it before a transform group that writes JAx or
DIFFUSION cells (whose reverse zeroes those cotangents) and at the end of the
subject; each is also released when an interval arrives with another drift.
"""
function _flush_intervals!(aws, θ̄ca, n::Int)
    _flush_stationary!(aws, θ̄ca, n)
    _flush_series_noise!(aws, θ̄ca, n)
    _flush_series_intercept!(aws, θ̄ca)
    return nothing
end

function _flush_series_noise!(aws, θ̄ca, n::Int)
    sr = aws.series_reverse
    sr.noise_bar.pending || return nothing
    T = eltype(sr.Jbar)
    k = sr.noise.p
    dyn = aws.diffusion_state_indices
    Jb = view(sr.Jbar, 1:k, 1:k)
    Qb = view(sr.Qbar, 1:k, 1:k)
    fill!(Jb, zero(T))
    fill!(Qb, zero(T))
    _series_table_pullback!(sr.Jbar, sr.Qbar, sr.noise, sr.noise_bar)
    θ̄JAx = θ̄ca.JAx
    @inbounds for j in 1:k, i in 1:k
        θ̄JAx[dyn[i], dyn[j]] += Jb[i, j]
    end
    Qc = sr.Qfull
    fill!(Qc, zero(T))
    @inbounds for j in 1:k, i in 1:k
        Qc[dyn[i], dyn[j]] = Qb[i, j]
    end
    _defer_diffusion!(aws, sr.diffusion, Qc, θ̄ca, n)
    return nothing
end

function _flush_series_intercept!(aws, θ̄ca)
    sr = aws.series_reverse
    sr.intercept_bar.pending || return nothing
    T = eltype(sr.Jbar)
    p = sr.intercept.p
    Jb = view(sr.Jbar, 1:p, 1:p)
    fill!(Jb, zero(T))
    _series_table_pullback!(sr.Jbar, nothing, sr.intercept, sr.intercept_bar)
    θ̄JAx = θ̄ca.JAx
    @inbounds for j in 1:p, i in 1:p
        θ̄JAx[i, j] += Jb[i, j]
    end
    return nothing
end

"""Push back whatever `_defer_diffusion!` is holding, if anything."""
function _flush_diffusion!(aws, θ̄ca, n::Int)
    aws.dvar_pending || return nothing
    aws.dvar_pending = false
    _sdcovsqrt2cov_pullback!(θ̄ca.DIFFUSION, aws.dvar_mat, aws.dvar_bar, n;
        scratch=aws.covsqrt_scratch, covmatcode=_ctsem_diffusion_code(aws.sp))
    return nothing
end

"""Push back whatever `_defer_manifestvar!` is holding, if anything."""
function _flush_manifestvar!(aws, θ̄ca, m::Int)
    aws.mvar_pending || return nothing
    aws.mvar_pending = false
    # Straight into the cotangent: the pullback accumulates rather than
    # overwrites, and writes only the lower triangle and the diagonal, which is
    # exactly what the intermediate buffer used to be copied for.
    _sdcovsqrt2cov_pullback!(θ̄ca.MANIFESTVAR, aws.mvar_mat, aws.mvar_bar, m;
        scratch=aws.covsqrt_scratch, covmatcode=_ctsem_manifestvar_code(aws.sp))
    return nothing
end

"""
    _pullback_t0var!(θ̄ca, mat, cov_bar, aws, n)

Pull the initial covariance's (symmetric) cotangent `cov_bar` back through
T0VAR's covariance construction at the raw matrix `mat`, onto the T0VAR cells.
"""
function _pullback_t0var!(θ̄ca, mat, cov_bar, aws, n::Int)
    T = eltype(cov_bar)
    # Its own workspace slot rather than `aws.covsqrt_scratch`, which the
    # pullback consumes.
    t0var_bar = _rs(aws.reverse_scratch.t0var_bar, n, n)
    fill!(t0var_bar, zero(T))
    _sdcovsqrt2cov_pullback!(t0var_bar, mat, cov_bar, n;
        scratch=aws.covsqrt_scratch, covmatcode=_ctsem_t0var_code(aws.sp))
    θ̄T0V = θ̄ca.T0VAR
    @inbounds for j in 1:n, i in 1:n
        θ̄T0V[i, j] += t0var_bar[i, j]
    end
    return nothing
end

"""
    _pullback_population!(θ̄, mat, cov_bar, aws, k)

Pull the population block's (symmetric, already scaled) cotangent `cov_bar`
back through its covariance construction at the raw block `mat`, onto the
population cells of the flat cotangent `θ̄`.
"""
function _pullback_population!(θ̄, mat, cov_bar, aws, k::Int)
    T = eltype(cov_bar)
    popraw_bar = _rs(aws.reverse_scratch.nn2, k, k)
    fill!(popraw_bar, zero(T))
    # The POPULATION code, not the model's: the forward pass built this block
    # with it, and a reverse pass differentiating the other construction gives
    # a gradient for a different model than the likelihood.
    _sdcovsqrt2cov_pullback!(popraw_bar, mat, cov_bar, k;
        scratch=aws.covsqrt_scratch, covmatcode=aws.sp.population_covmatcode)
    # Written through the flat cotangent by range rather than by name:
    # `θ̄ca.RAWPOPVAR` would have to compile for models whose axis has no such
    # block, and cannot.
    popslot = reshape(view(θ̄, aws.sp.population_range), k, k)
    @inbounds for b in 1:k, a in 1:k
        popslot[a, b] += popraw_bar[a, b]
    end
    return nothing
end

"""
    _defer_t0var!(aws, mat, cov_bar, θ̄ca, n)

Hold a subject's initial-covariance cotangent for the chunk's T0VAR batch
(`chunk_active`), as `_defer_manifestvar!` does a row's: summed while the raw
matrix is the one already pending, otherwise that batch released first.
"""
function _defer_t0var!(aws, mat, cov_bar, θ̄ca, n::Int)
    acc = aws.t0var_bar_acc
    if aws.t0var_pending && _ctsem_same_matrix(aws.t0var_mat, mat, n)
        @inbounds for j in 1:n, i in 1:n
            acc[i, j] += cov_bar[i, j]
        end
        return nothing
    end
    _flush_t0var!(aws, θ̄ca, n)
    @inbounds for j in 1:n, i in 1:n
        aws.t0var_mat[i, j] = mat[i, j]
        acc[i, j] = cov_bar[i, j]
    end
    aws.t0var_pending = true
    return nothing
end

"""Push back whatever `_defer_t0var!` is holding, if anything."""
function _flush_t0var!(aws, θ̄ca, n::Int)
    aws.t0var_pending || return nothing
    aws.t0var_pending = false
    _pullback_t0var!(θ̄ca, aws.t0var_mat, aws.t0var_bar_acc, aws, n)
    return nothing
end

"""`_defer_t0var!` for the population block."""
function _defer_population!(aws, mat, cov_bar, θ̄, k::Int)
    acc = aws.pop_bar_acc
    if aws.pop_pending && _ctsem_same_matrix(aws.pop_mat, mat, k)
        @inbounds for j in 1:k, i in 1:k
            acc[i, j] += cov_bar[i, j]
        end
        return nothing
    end
    _flush_population!(aws, θ̄, k)
    @inbounds for j in 1:k, i in 1:k
        aws.pop_mat[i, j] = mat[i, j]
        acc[i, j] = cov_bar[i, j]
    end
    aws.pop_pending = true
    return nothing
end

"""Push back whatever `_defer_population!` is holding, if anything."""
function _flush_population!(aws, θ̄, k::Int)
    aws.pop_pending || return nothing
    aws.pop_pending = false
    _pullback_population!(θ̄, aws.pop_mat, aws.pop_bar_acc, aws, k)
    return nothing
end

"""Elementwise equality over the leading `d` by `d` block."""
@inline function _ctsem_same_matrix(a::AbstractMatrix, b::AbstractMatrix, d::Int)
    @inbounds for j in 1:d, i in 1:d
        a[i, j] == b[i, j] || return false
    end
    return true
end

"""
    _ctsem_parameter_layer!(values_bar, θ̄, subject_values, sp, aws, tipreds, values)

Unwind the parameter layer: whatever cotangent is left on `all_params` was put
there by the regular (non-state-dependent) transforms, so push it through them
and then through the TI-predictor effects into `values_bar`.

`tipreds` is untyped rather than `::AbstractVector` because a subject with a
sampled (missing) TI predictor cell passes its `TIMissingRecipe` here instead
-- see `_ctsem_ti_pullback!`, which dispatches on it. `values` is the raw
trial point the forward pass ran at, needed only by that recipe method (the
plain-vector one ignores it).
"""
function _ctsem_parameter_layer!(values_bar::AbstractVector{T}, θ̄::AbstractVector{T},
    subject_values::AbstractVector, sp::EKFParameters, aws,
    tipreds, values::AbstractVector{T}) where {T}
    aws.defer_frechet || _flush_frechet!(aws)
    subject_values_bar = aws.subject_values_bar
    resize!(subject_values_bar, length(subject_values))
    fill!(subject_values_bar, zero(T))
    _ctsem_regular_pullback!(subject_values_bar, θ̄, subject_values, sp,
        aws.regular_supports, aws.regular_dual_scratch)
    _ctsem_ti_pullback!(values_bar, subject_values_bar, sp, tipreds, values)
    return values_bar
end

"""Keep the affine offset's cotangent for `_reverse_moment!` (`CTSEMMomentScratch`)."""
@inline function _moment_cbar!(aws, bar, k::Int)
    cbar = aws.moment.cbar
    fill!(cbar, zero(eltype(cbar)))
    @inbounds for i in 1:k
        cbar[i] = bar[i]
    end
    return nothing
end

"""
    _reverse_moment!(x̄, P̄, θ̄, θ̄ca, record, tape, sp, aws, n, m)

Undo a moment-matched substep's cubature (`_ekf_moment_cells!`). Forward, for
each class (`CTSEMMomentClass`) of `r` states `R`, with `B = P[:, R] U^-1`
(`_moment_class_factor!`), offsets `d = +-sqrt(r) B e_j`, points `x = m + d`
and weights `w = 1 / 2r`:

    cell_k = sum_points w cell_k(x)          the class's averaged cells
    c     += sum_points w DRIFT_ab(x) d_b    the class's DRIFT cells

and the group's other cells hold their values at the mean, as does an
averaged cell that reads no state. The prediction's reverse has left the
averaged cells' cotangent in `θ̄` and `c`'s in `aws.moment.cbar`. Each point
gets its share in its class's cells, `c`'s in its DRIFT cells and its offset,
and its group record is reversed -- the class's transforms only, where the
group is interpreted -- with a state cotangent of its own, which reaches the
mean and, through the offset, the class's factor and so `P`. The other cells'
cotangent is set aside while the points run -- what they send those cells
flows on to the group at the mean, which wrote the values they read -- and
handed back for that group's own reverse, next on the walk.
"""
function _reverse_moment!(x̄::Vector{T}, P̄::Matrix{T}, θ̄::Vector{T}, θ̄ca,
    record::CTSEMMomentRecord{T}, tape::CTSEMAdjointTape{T}, sp::EKFParameters, aws,
    n::Int, m::Int) where {T}
    # As before any group that writes these cells; see `_ctsem_reverse_tape!`.
    (aws.groups_write_jax || aws.groups_write_diffusion) && _flush_intervals!(aws, θ̄ca, n)
    aws.groups_write_jax && _flush_frechet!(aws)
    aws.groups_write_manifestvar && _flush_manifestvar!(aws, θ̄ca, m)
    aws.groups_write_diffusion && _flush_diffusion!(aws, θ̄ca, n)
    ews = aws.ekf_ws
    avg = ews.moment_avg
    oth = ews.moment_oth
    classes = ews.moment_classes
    ms = aws.moment
    cellbar = ms.cellbar
    savedoth = ms.savedoth
    @inbounds for k in eachindex(avg)
        cellbar[k] = θ̄[avg[k]]
        θ̄[avg[k]] = zero(T)
    end
    @inbounds for k in eachindex(oth)
        savedoth[k] = θ̄[oth[k]]
        θ̄[oth[k]] = zero(T)
    end
    cbar = ms.cbar
    B = record.B
    D = record.D
    dvals = record.dvals
    Bbar = ms.Bbar
    fill!(Bbar, zero(T))
    mbar = ms.mbar
    fill!(mbar, zero(T))
    dbar = ms.dbar
    xs = ms.xs
    @inbounds for ci in length(classes):-1:1
        cl = classes[ci]
        r = length(cl.states)
        w = inv(T(2r))
        rad = sqrt(T(r))
        nd = length(cl.drift)
        for p in (2r):-1:1
            point = cl.point0 + p
            for q in cl.cells
                θ̄[avg[q]] += w * cellbar[q]
            end
            fill!(dbar, zero(T))
            base = cl.dval0 + (p - 1) * nd
            for t in 1:nd
                q, a, b = cl.drift[t]
                θ̄[avg[q]] += w * cbar[a] * D[b, point]
                dbar[b] += w * dvals[base + t] * cbar[a]
            end
            fill!(xs, zero(T))
            group = tape.groups[record.first + point - 1]
            if isempty(cl.exprs)
                _reverse_group!(θ̄, xs, group, sp, aws)
            else
                _reverse_group!(θ̄, xs, group, sp, aws, cl.exprs, cl.indices,
                    ms.supports[ci], ms.tipred[ci])
            end
            for q in 1:n
                mbar[q] += xs[q]
                dbar[q] += xs[q]
            end
            col = cl.col0 + ((p + 1) >> 1)
            scale = isodd(p) ? rad : -rad
            for a in 1:n
                Bbar[a, col] += scale * dbar[a]
            end
        end
    end
    @inbounds for k in eachindex(oth)
        θ̄[oth[k]] += savedoth[k]
    end
    @inbounds for k in eachindex(avg)
        ms.inclass[k] || (θ̄[avg[k]] += cellbar[k])
    end
    @inbounds for q in 1:n
        x̄[q] += mbar[q]
    end
    for cl in classes
        _moment_class_factor_pullback!(P̄, B, Bbar, cl.states, cl.col0, n, ms)
    end
    return nothing
end

"""
    _moment_class_factor_pullback!(P̄, B, B̄, R, col0, n, ms)

Add to `P̄` the cotangent of `P` through a class's factor columns
(`_moment_class_factor!`), given theirs. With `L = U'` and
`B = P[:, R] L^-T` (rows `R` of which are `L`), `B L' = P[:, R]` gives
`G = B̄ L^-1` for `P[:, R]` and `L̄ = -G'B` for the factor of `P` over `R`,
which `_moment_cholesky_pullback!` carries back; both go into `P̄`
symmetrised, as the factor read its lower triangle. O(n r^2).
"""
function _moment_class_factor_pullback!(P̄::AbstractMatrix{T}, B::AbstractMatrix{T},
    B̄::AbstractMatrix{T}, R::Vector{Int}, col0::Int, n::Int, ms) where {T}
    r = length(R)
    G = ms.G
    U = ms.U
    Ū = ms.Ubar
    Pp = ms.Pp
    @inbounds for j in 1:r, i in 1:r
        U[i, j] = i <= j ? B[R[j], col0 + i] : zero(T)
    end
    # G L = B̄, a row at a time; L[q, j] = U[j, q].
    @inbounds for a in 1:n
        for j in r:-1:1
            t = B̄[a, col0 + j]
            for q in (j + 1):r
                t -= G[a, q] * U[j, q]
            end
            G[a, j] = t / U[j, j]
        end
    end
    # Ū = L̄' over its upper triangle: Ū[i, j] = L̄[j, i] = -sum_a G[a, j] B[a, i].
    @inbounds for j in 1:r, i in 1:r
        if i <= j
            t = zero(T)
            for a in 1:n
                t -= G[a, j] * B[a, col0 + i]
            end
            Ū[i, j] = t
        else
            Ū[i, j] = zero(T)
        end
    end
    @inbounds for j in 1:r, i in 1:r
        Pp[i, j] = zero(T)
    end
    _moment_cholesky_pullback!(Pp, U, Ū, ms.cholB, ms.cholZ, r)
    @inbounds for j in 1:r, i in 1:r
        P̄[R[i], R[j]] += Pp[i, j]
    end
    @inbounds for j in 1:r, a in 1:n
        g = G[a, j] / 2
        P̄[a, R[j]] += g
        P̄[R[j], a] += g
    end
    return P̄
end

"""
    _moment_cholesky_pullback!(P̄, U, Ū, B, Z, n)

Add to `P̄` the cotangent of a symmetric `P` through its upper Cholesky factor
`P = U'U`, given the factor's cotangent `Ū` (upper triangles of both read).
With `L = U'`, `P̄ += sym(L^-T Phi(L' L̄) L^-1)` (Murray 2016), `Phi` the lower
triangle with its diagonal halved; here `L' L̄ = U Ū'` and `L^-T = U^-1`.
`B` and `Z` are scratch.
"""
function _moment_cholesky_pullback!(P̄::AbstractMatrix{T}, U::AbstractMatrix{T},
    Ū::AbstractMatrix{T}, B::AbstractMatrix{T}, Z::AbstractMatrix{T}, n::Int) where {T}
    @inbounds for j in 1:n
        for i in 1:(j - 1)
            B[i, j] = zero(T)
        end
        for i in j:n
            acc = zero(T)
            for q in i:n
                acc += U[i, q] * Ū[j, q]
            end
            B[i, j] = i == j ? acc / 2 : acc
        end
    end
    # Z = U^-1 B, by back substitution a column at a time.
    @inbounds for col in 1:n
        for i in n:-1:1
            acc = B[i, col]
            for q in (i + 1):n
                acc -= U[i, q] * Z[q, col]
            end
            Z[i, col] = acc / U[i, i]
        end
    end
    # S' = U^-1 Z', into B, whose Phi is no longer read.
    @inbounds for col in 1:n
        for i in n:-1:1
            acc = Z[col, i]
            for q in (i + 1):n
                acc -= U[i, q] * B[q, col]
            end
            B[i, col] = acc / U[i, i]
        end
    end
    @inbounds for j in 1:n, i in 1:n
        P̄[i, j] += (B[i, j] + B[j, i]) / 2
    end
    return P̄
end

"""Reverse one recorded state-dependent transform group."""
function _reverse_group!(θ̄::Vector{T}, x̄::Vector{T}, record::CTSEMGroupRecord{T},
    sp::EKFParameters, aws) where {T}
    # One call per group rather than a call on whichever triple an `if` picked:
    # the three transform tuples are different types, so the picked one is a
    # union and the call behind it was not static.
    if record.group == 1
        _reverse_group!(θ̄, x̄, record, sp, aws, sp.predict_transforms,
            aws.predict_indices, aws.predict_supports, aws.predict_tipred_supports)
    elseif record.group == 2
        _reverse_group!(θ̄, x̄, record, sp, aws, sp.td_transforms,
            aws.td_indices, aws.td_supports, aws.td_tipred_supports)
    elseif record.group == 4
        # A mixture node's update cells (`_ctsem_mixture_cells!`).
        mix = aws.ekf_ws.mix
        _reverse_group!(θ̄, x̄, record, sp, aws, mix.cell_exprs, mix.cell_indices,
            mix.cell_supports, mix.cell_tipred)
    else
        _reverse_group!(θ̄, x̄, record, sp, aws, sp.update_transforms,
            aws.update_indices, aws.update_supports, aws.update_tipred_supports)
    end
    return nothing
end

function _reverse_group!(θ̄::Vector{T}, x̄::Vector{T}, record::CTSEMGroupRecord{T},
    sp::EKFParameters, aws, transforms, indices, supports, tipred_supports) where {T}
    isempty(indices) && return nothing
    # `group_scratch` is a persistent full-length buffer whose entries outside
    # this group's relevant set are never written and stay `NaN` for the life
    # of the workspace (see `CTSEMAdjointWorkspace`). Scatter the compact
    # record into the relevant positions; anything a transform reads that we
    # failed to record therefore reads `NaN` and poisons the gradient loudly
    # rather than silently using a stale number.
    relevant = aws.tape.group_relevant[record.group]
    working = aws.group_scratch
    @inbounds for j in eachindex(relevant)
        working[relevant[j]] = record.params_before[j]
    end
    pars = CTSEMPars(working, sp.parameter_axis)
    ctx = CTSEMRowContext(record.state, pars, record.tdpreds, aws.tipreds,
        record.time, record.dt, 1, record.row)
    _ctsem_complex_group_pullback!(θ̄, x̄, transforms, indices, supports, ctx,
        relevant, aws.dual_context, (supports=tipred_supports, bar=aws.tipreds_bar,
            sampled=aws.tipred_sampled))
    return nothing
end

"""
    _reverse_predict_discrete!(XBAR, PBAR, THETA, record, dyn, n, aws)

Undo one prediction step of a discrete-time model.

Forward:

    A          = JAx
    dINT[i]    = CINT[i] + sum_j (DRIFT[i,j] - JAx[i,j]) x[j]
    dDIFF[D,D] = Qc[D,D]
    x_next     = A x + dINT
    P_next     = A (P + eps I) A' + dDIFF

which is the continuous form with the exponential, the Lyapunov solve and the
intercept solve all collapsed -- a discrete model's DRIFT, CINT and DIFFUSION
are already the one-step quantities. The affine offset runs over every state,
matching the forward pass; `_compute_one_step_form!`'s docstring says why that
requires DRIFT's augmented diagonal to be 1 rather than 0.

Temporaries from the workspace's reverse scratch and products by the engine's
kernels, as `_reverse_predict!` takes them, and the DIFFUSION cotangent
deferred as its is (`_defer_diffusion!`): written the obvious way this was a
dozen arrays and four BLAS products per row.
"""
function _reverse_predict_discrete!(XBAR::Vector{T}, PBAR::Matrix{T}, THETA,
    record::CTSEMPredictRecord{T}, dyn::AbstractVector{Int}, n::Int, aws,
    hyb::Union{Nothing,CTSEMHybridTape{T}}=nothing) where {T}
    A = record.A
    JAx = record.JAx
    x = record.state_in
    k = length(dyn)
    sc = aws.reverse_scratch
    Abar = _rs(sc.Abar, n, n)
    JAx_bar = _rs(sc.nn3, n, n)
    Pbar_new = _rs(sc.Pbar_new, n, n)
    Ps = _rs(sc.Ps, n, n)
    Ptilde = _rs(sc.Pr, n, n)
    nn1 = _rs(sc.nn1, n, n)
    nn2 = _rs(sc.nn2, n, n)
    Qc_bar = _rs(sc.nn5, n, n)
    xbar_new = _rs(sc.xbar_new, n)
    dINT_bar = _rs(sc.nv1, n)
    fill!(JAx_bar, zero(T))
    fill!(Abar, zero(T))

    # --- mean: x_next = A x + dINT, and the integrated deviations'
    # X_next = A X + Xinc (`CTSEMHybrid`), whose intercept increment reads no
    # parameter here.
    _ctsem_outer!(Abar, XBAR, x, one(T), one(T))
    hyb === nothing || _hybrid_reverse_predict!(Abar, JAx_bar, A, JAx, nothing, hyb,
        aws.sp.hybrid, record, n, aws.affine_dim, sc, record.dt;
        continuous_time=false)
    copyto!(dINT_bar, XBAR)
    _ctsem_mulTvec!(xbar_new, A, XBAR)

    # --- covariance: P_next = A (P + eps I) A' + dDIFF
    _symmetrize_into!(Ps, PBAR)
    copyto!(Ptilde, record.P_in)
    _ridge_diagonal!(Ptilde, n, _CTSEM_RIDGE)
    _ctsem_mul!(nn1, Ps, A)
    _ctsem_mul!(Abar, nn1, Ptilde, T(2), one(T))
    _ctsem_mulTN!(nn2, A, Ps)
    _ctsem_mul!(Pbar_new, nn2, A)

    # --- dINT[i] = CINT[i] + sum_j (DRIFT[i,j] - JAx[i,j]) x[j]
    θ̄CINT = THETA.CINT
    θ̄DRIFT = THETA.DRIFT
    θ̄JAx = THETA.JAx
    @inbounds for i in 1:n
        θ̄CINT[i] += dINT_bar[i]
    end
    @inbounds for j in 1:n, i in 1:n
        contribution = dINT_bar[i] * x[j]
        θ̄DRIFT[i, j] += contribution
        JAx_bar[i, j] -= contribution
        xbar_new[j] += (record.DRIFT[i, j] - JAx[i, j]) * dINT_bar[i]
    end
    record.moment && _moment_cbar!(aws, dINT_bar, n)

    # --- A is JAx itself, so its cotangent simply adds.
    @inbounds for j in 1:n, i in 1:n
        θ̄JAx[i, j] += JAx_bar[i, j] + Abar[i, j]
    end

    # --- dDIFF[D,D] = Qc[D,D]: the cotangent passes straight through, and
    # Qc = sdcovsqrt2cov(DIFFUSION) consumed only the dynamic block. `Ps` is
    # symmetric, so its dynamic block needs no symmetrising of its own.
    fill!(Qc_bar, zero(T))
    @inbounds for j in 1:k, i in 1:k
        Qc_bar[dyn[i], dyn[j]] = Ps[dyn[i], dyn[j]]
    end
    _defer_diffusion!(aws, record.DIFFUSION, Qc_bar, THETA, n)

    copyto!(XBAR, xbar_new)
    copyto!(PBAR, Pbar_new)
    return nothing
end
