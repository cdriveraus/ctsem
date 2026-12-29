using ComponentArrays
using LinearAlgebra

################################################################################
# Workspace struct and initialization functions for continuous-time EKF
################################################################################
struct SquareBuffer{T}
    s::Vector{T}
    ss::Vector{T}
    r::Vector{T}
    row_sq::Vector{T}
    intermediate::Matrix{T}
    out::Matrix{T}
    piv::Vector{Int}
    dim::Int
    SquareBuffer{T}(n::Int) where {T} = new{T}(
        zeros(T, n),
        zeros(T, n),
        zeros(T, n),
        zeros(T, n),
        zeros(T, n, n),
        zeros(T, n, n),
        zeros(Int, n),
        n,
    )
end

"""
    _make_square_buffer(T, n)

Create reusable vector and square-matrix scratch storage with element type `T`.

The returned `SquareBuffer` is used by covariance, correlation, and EKF matrix
operations.
"""
@inline function _make_square_buffer(::Type{T}, n::Int) where {T}
    return SquareBuffer{T}(n)
end

"""
    _make_discrete_ca_buffer(T, n)

Create reusable storage for continuous-to-discrete EKF quantities.

The returned `ComponentVector` contains discrete drift, intercept, asymptotic
diffusion, and discrete diffusion matrices.
"""
struct DiscreteCA{T}
    eJAx::Matrix{T}
    dDRIFT::Matrix{T}
    dINT::Vector{T}
    asym_DIFFUSION::Matrix{T}
    dDIFFUSION::Matrix{T}
end

@inline function _make_discrete_ca_buffer(::Type{T}, n::Int) where {T}
    return DiscreteCA{T}(zeros(T, n, n), zeros(T, n, n), zeros(T, n),
        zeros(T, n, n), zeros(T, n, n))
end

"""Reusable workspace for exact block-exponential discretization."""
struct DiscretizationBuffer{T,EB}
    input::Matrix{T}
    output::Matrix{T}
    scratch::Matrix{T}
    exp_buffer::EB
    dim::Int
    # The series kernels for a pivot small against the interval, and the
    # record of which of them the last discretisation used; see
    # `series_discretization.jl`. The noise kernel's and the intercept's
    # each, so both chains are whole when the adjoint tape copies them and
    # the hybrid reads the intercept's integral (`_hybrid_predict!`).
    series::SeriesKernelBuffer{T}
    series_icpt::SeriesKernelBuffer{T}
end

function _make_discretization_buffer(::Type{T}, n::Int) where {T}
    dim = 2 * n
    return DiscretizationBuffer(zeros(T, dim, dim), zeros(T, dim, dim),
        zeros(T, dim, dim), ExpBuffer{T}(dim), dim, SeriesKernelBuffer(T, n),
        SeriesKernelBuffer(T, n))
end

"""
    CTSEMGrowth

How far the filter's transitions have carried the state since the last row
with an observation: the 1-norm of the product of every transition since then
(substeps and unobserved rows included), and the largest such norm over the
pass. A row's own interval is not the measure, because nothing conditions the
covariance between observations -- three unobserved weekly rows grow it as one
three-week interval does. Primal values only. See `_CTSEM_EXPLOSIVE_GROWTH`
and `_CTSEM_ADJOINT_GROWTH`.
"""
mutable struct CTSEMGrowth
    max::Float64
    steps::Int
    phi::Matrix{Float64}
    tmp::Matrix{Float64}
end

CTSEMGrowth(n::Int) = CTSEMGrowth(0.0, 0, zeros(n, n), zeros(n, n))

# What a pass returns for the deviations its filter integrates; see
# `CTSEMHybridBuffers`.
const _HYBRID_PROFILE = 0
const _HYBRID_FULL = 1
const _HYBRID_FIXED = 2
# Not integrated at all: a plug-in filter at parameters that already carry the
# deviations (`ctsem_kalman`, `ctsem_generate` on a Laplace fit's subjects).
const _HYBRID_OFF = 3

"""
    CTSEMHybridBuffers{T}

One pass's state for the deviations the filter integrates (`CTSEMHybrid`):
`q` columns, one per hybrid item the subject carries -- a manifest intercept's
where the subject observes the item at all, a state mean's always (`col[j]`
the column of manifest `j`, 0 for none; `item[c]` the hybrid item of column
`c`; `ckind[c]`, `clat[c]`, `cslope[c]` and `cpred[c]` its kind, latent,
slope and, for a predictor's effect, predictor); `X`, the state mean's
dependence on them (`n x q`); `Xinc`, what the last prediction substep added to
a continuous intercept's column, which the tape records; the accumulated `S = sum V' S_t^-1 V` and `s = sum V' S_t^-1 y_t`;
row scratch; and `jv` for the intercept Jacobian's solve. Mutable so
the arrays can grow when a model needs more than the empty default -- the
workspace may be built before the Laplace objective fills `CTSEMHybrid`.

`mode` says what the pass returns for them, and is the caller's to set
(`_laplace_subject_value_gradient!`): `_HYBRID_PROFILE`, the default, the
profile -- the log likelihood at the deviations' conditional mode -- which is
what Laplace's mode and curvature are taken of; `_HYBRID_FULL` the profile less
`half_logdet`, their exact integral; `_HYBRID_FIXED` the log likelihood at the
deviations `dfix` (one per column, the caller's), which is how a unit is
evaluated in joint coordinates. Every pass leaves `half_logdet`,
`logdet(M) / 2`; `G`, the `q x rd` factor of the columns' deviations,
`G u` with `u ~ N(0, I)` of dimension `rd` (`gv`, `dgv` its diagonal and
the diagonal's derivative in the raw own sd, for own variances); the
conditional mode `dhat` of `u`; `Mh`, `M` itself; and `r = b - M value(dhat)`,
zero in value, whose partials along a seeded direction are minus that
direction's cross curvature with `u` (`_hybrid_after!` on a
`CTSEMHybridCross`). `dfix`, `dhat`, `r`, `bv` and `M` are over `rd`, which is
`q` for own variances and the level's integrated count for a block; `uitem`
is the hybrid item each coordinate of `u` belongs to, and `_hybrid_ndev` reads
`rd` for a pass that may not have run.
`Lb` is a block's factor, kept with the level parameters it was built at
(`lkey`, `lok`, `lversion`; `_hybrid_block_cached!`).

Where the slopes vary (`CTSEMHybrid`'s `varying`), `J` holds the pass's slopes,
items by effects with a scratch column past them (`_hybrid_pass_slopes!`),
`svj` and `apj` their scratch, and `Fm` the effects' factor, `G = J F`
(`_hybrid_factor_varying!`); `rd` is then the effects' count, and `gv`, `dgv`
are by effect.

`fold` marks a pass that integrated initial means beside a categorical
indicator by widening the first state's covariance, or at fixed deviations
moved its mean (`_hybrid_fold!`). `active`, which says columns were carried,
is false there; `G`, `rd` and the items are the fold's.
"""
mutable struct CTSEMHybridBuffers{T}
    active::Bool
    fold::Bool
    mode::Int
    half_logdet::T
    dfix::Vector{T}
    dhat::Vector{T}
    gv::Vector{T}
    dgv::Vector{T}
    bv::Vector{T}
    r::Vector{T}
    Mh::Matrix{T}
    Mw::Matrix{T}
    G::Matrix{T}
    rd::Int
    uitem::Vector{Int}
    Lb::Matrix{T}
    lkey::Vector{T}
    lok::Bool
    lversion::Int
    q::Int
    col::Vector{Int}
    item::Vector{Int}
    ckind::Vector{Int}
    clat::Vector{Int}
    cslope::Vector{Float64}
    cpred::Vector{Int}
    X::Matrix{T}
    Xt::Matrix{T}
    Xinc::Matrix{T}
    S::Matrix{T}
    s::Vector{T}
    jv::Vector{T}
    J::Matrix{T}
    svj::Vector{T}
    apj::Vector{T}
    Fm::Matrix{T}
end
CTSEMHybridBuffers{T}() where {T} = CTSEMHybridBuffers{T}(false, false, _HYBRID_PROFILE,
    zero(T), T[], T[], T[], T[], T[], T[], zeros(T, 0, 0), zeros(T, 0, 0),
    zeros(T, 0, 0), 0, Int[], zeros(T, 0, 0), T[], false, -1, 0,
    Int[], Int[], Int[], Int[], Float64[], Int[],
    zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), T[],
    T[], zeros(T, 0, 0), T[], T[], zeros(T, 0, 0))

"""
    CTSEMMomentClass

The averaged cells of a moment-matched prediction that read the same states
(`_ctsem_moment_classes`), integrated over those alone (`_ekf_moment_cells!`):
the states; the cells, as positions among `moment_avg`; the group transforms
evaluated at its points -- its cells and the group's cells they read, in
group order -- as positions in the group (`sub`), their parameter positions
and, for an interpreted group, their expressions (empty for compiled
closures, which evaluate the whole group); its DRIFT cells, as (position
among `moment_avg`, row, column); and where its points, factor columns and
points' DRIFT values start among the substep's.
"""
struct CTSEMMomentClass
    states::Vector{Int}
    cells::Vector{Int}
    sub::Vector{Int}
    indices::Vector{Int}
    exprs::Vector{CTSEMExpr}
    drift::Vector{NTuple{3,Int}}
    point0::Int
    col0::Int
    dval0::Int
end

"""
    CTSEMStationaryDrive{T}

Scratch for stationary elements beside drivers that never settle and carry no
noise (`_ctsem_stationary_drive!`): `D`, how the closure settles onto the
drivers' path (affine processes by drivers); `K`, `r` and `piv`, the
Sylvester system that gives it, as one square solve; `Y` and `P1`, the
marked latents' rows in transit and the initial covariance before the drive,
which the record reads.

Beside latents the marked ones are conditioned on (`given_mean`, `given_cov`
of `CTSEMStationaryElements`), each set's regression on them (`Rm`, `Rc`,
affine processes by given latents) and the Cholesky factor of their
stationary covariance (`Lm`, `Lc`, `_ctsem_stationary_regression!`), the
means' residuals `em`, and `E`, the marked latents' loadings on the drivers
and the given latents (`_ctsem_stationary_drive_cov!`); `Rmbar`, `Rcbar` and
`Ebar` are the reverse pass's. Empty for a model with neither.
"""
struct CTSEMStationaryDrive{T}
    D::Matrix{T}
    K::Matrix{T}
    r::Vector{T}
    piv::Vector{Int}
    Y::Matrix{T}
    P1::Matrix{T}
    Rm::Matrix{T}
    Lm::Matrix{T}
    em::Vector{T}
    Rc::Matrix{T}
    Lc::Matrix{T}
    E::Matrix{T}
    Rmbar::Matrix{T}
    Rcbar::Matrix{T}
    Ebar::Matrix{T}
end
function CTSEMStationaryDrive{T}(naff::Int, nz::Int, n::Int, ngm::Int=0,
        ngc::Int=0) where {T}
    (nz == 0 && ngm == 0 && ngc == 0) && return CTSEMStationaryDrive{T}(zeros(T, 0, 0),
        zeros(T, 0, 0), T[], Int[], zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
        zeros(T, 0, 0), T[], zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
        zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0))
    N = naff * nz
    nu = nz + ngc
    return CTSEMStationaryDrive{T}(zeros(T, naff, nz), zeros(T, N, N), zeros(T, N),
        zeros(Int, N), zeros(T, n, n), zeros(T, n, n), zeros(T, naff, ngm),
        zeros(T, ngm, ngm), zeros(T, ngm), zeros(T, naff, ngc), zeros(T, ngc, ngc),
        zeros(T, naff, nu), zeros(T, naff, ngm), zeros(T, naff, ngc), zeros(T, naff, nu))
end

"""
    ContinuousEKFWorkspace

Reusable workspace for continuous-time extended Kalman filter evaluations.

The workspace holds materialized parameters, structured parameter views, matrix
factorizations, covariance buffers, and log-likelihood scratch storage for one
scalar type.
"""
struct ContinuousEKFWorkspace{T, PARS, BQ, BTHETA, DCA, EBUF, LBUF, DIFBUF, DBUF, DSI, ST, DCACHE, BPOP, AFBUF, CAT, SP}
    all_params::Vector{T}
    subject_values::Vector{T}
    pars::PARS
    # The model's specification, which the filter reads its model-level
    # metadata from -- the indicators' kinds, categories, asymptote rows and
    # censoring limits, the covariance constructions, the population block --
    # as the adjoint workspace does (`aws.sp`): `pars` is the evaluated
    # matrices, and has nowhere for them.
    sp::SP
    predict_param_indices::Vector{Int}
    update_param_indices::Vector{Int}
    td_param_indices::Vector{Int}
    state_dim::Int
    manifest_dim::Int
    bufferQ::BQ
    bufferΘ::BTHETA
    discrete_ca::DCA
    exp_buffer::EBUF
    lyap_buffer::LBUF
    diffusion_buffer::DIFBUF
    discretization_buffer::DBUF
    discretization_cache::DCACHE
    diffusion_state_indices::DSI
    continuous_time::Bool
    # The Gaussian update's working storage (`sequential_update.jl`) on a pass
    # that keeps no tape, and whether no two manifests' errors can covary.
    steps::CTSEMUpdateSteps{T}
    errors_independent::Bool
    state::ST
    P_update::Symmetric{T, Matrix{T}}
    P_predict::Symmetric{T, Matrix{T}}
    # Scratch for one categorical row's extras: an ordinal variable's cumulated
    # thresholds, a binary one's asymptotes, a censored one's limits and sd, a
    # count's dispersion. Long enough for the widest of them in the model.
    thresholds::Vector{T}
    # Where a categorical observation's measurement is linearised
    # (`_ekf_categorical_offset`): the point the update group was evaluated at,
    # the row's prior or an iterated Gaussian update's last iterate. The state
    # moves as the row's Gaussian items and then its categorical ones are
    # applied, and each categorical item is linearised there. Empty for a
    # model with no categorical indicator.
    catprior::Vector{T}
    # A row's categorical items conditioned on together, on an untraced
    # pass (categorical_joint_row.jl).
    jointrow::CTSEMJointRowStore{T}
    # Per manifest, the states its measurement Jacobian's row can be nonzero
    # on and whether it carries a dispersion (`_ctsem_measurement_reach`).
    catreach::Vector{Vector{Int}}
    catdispersed::Vector{Bool}
    # Scratch for the population construction, sized to the population block
    # and not to the state dimension. Those are not the same number -- the
    # block is as wide as the number of random effects, and every population
    # row names a distinct state, so it is at most the state dimension and
    # usually less. `sdcovsqrt2cov!` requires its buffer to match the matrix
    # it is given, and the cache in front of it enforces that; sharing
    # `bufferQ` here was a size mismatch.
    population_buffer::BPOP
    # Scratch for the continuous form's intercept solve, sized to the leading
    # block of genuine dynamics (`sp.affine_dim`) rather than to the diffusion
    # subset. Its `dim` field carries that size as a `Val`, so the solve needs
    # nothing else passed alongside it. Separate from `diffusion_buffer`
    # because the two blocks are different sets and the Lyapunov solve wants
    # its own: see `affine_dim` in `EKFParameters`.
    affine_buffer::AFBUF

    # Row scratch for the observed-subset indices: which manifest rows this
    # row has, and the categorical and Gaussian parts of that. One row is
    # live at a time within a subject filter, and a workspace belongs to one
    # task, so one buffer each is enough. Fixed length, used through a view
    # of the part that is filled -- the count varies row to row but the
    # ceiling does not, which is what the old comment here missed when it
    # said a workspace field could not hold this. Half the rows of a real ESM
    # dataset are partially observed (32,468 of 64,784 on the thirteen-study
    # affect model), so this ran on every other row of every evaluation.
    observed_buf::Vector{Int}
    binary_buf::Vector{Int}
    gaussian_buf::Vector{Int}
    # Whether the model has a non-Gaussian indicator (`manifesttype` is not
    # empty), as a type, so that the categorical update, its tape record and
    # its reverse pass are called directly for a model that has one and never
    # compiled for a model that does not; see `_ekf_categorical_call`.
    categorical::Val{CAT}
    # Transition growth since the last observed row; see `CTSEMGrowth`.
    growth::CTSEMGrowth
    # True when no transform group writes a MANIFESTVAR cell, so the manifest
    # covariance is the same on every row of a pass: the filter builds and
    # records it on the first row only (`_extended_kalman_filter_continuous!`),
    # rather than rebuilding a manifest-by-manifest matrix per row and taping
    # it per row for the reverse to compare and accumulate. The reverse's
    # MANIFESTVAR cotangent accumulates over rows until a `:theta` record
    # (`_ctsem_reverse_tape!`), so one record pushes the whole pass back once.
    manifestvar_static::Bool
    # The same for DIFFUSION: when no transform group writes it, the subject
    # filter builds its covariance into `diffusion_cov` once per pass and hands
    # that to every prediction, rather than each prediction rebuilding it.
    diffusion_static::Bool
    diffusion_cov::Matrix{T}
    # True when Jtd is the fixed identity (`_ctsem_td_identity`): a TD impulse
    # then moves the state mean alone, and the filter, its tape and its reverse
    # leave out `P = Jtd P Jtd'`.
    td_identity::Bool
    # True when no parameter, predictor or state reaches JAx
    # (`_ctsem_component_fixed`): the reverse pass then forms no cotangent for
    # it or for the exponential of it (`_reverse_predict!`).
    jax_fixed::Bool
    # The deviations this filter integrates itself, when the model has any
    # (`CTSEMHybrid`, `_hybrid_start!`).
    hyb::CTSEMHybridBuffers{T}
    # The predictor row of a subject with sampled TI predictor cells, built here
    # each evaluation (`_ctsem_tipred_vector(tipreds, p, buffer)`); unused, and
    # empty, for every other subject.
    tipred_row::Vector{T}
    # The last pass's log likelihood, which `_ekf_run` returns through here
    # rather than out of its function barrier; see there.
    loglik::Base.RefValue{T}
    # Whether a Jy cell reads the state, so that the measurement is nonlinear
    # in it and each row's Gaussian update is iterated to the posterior mode
    # (`_ekf_iterated_rows!`). False for a linear measurement, which runs the
    # update it always did; `ctsem_set_relinearise!` is the oracle.
    relinearise::Bool
    # That iteration's prior mean, next iterate and measurement offset at the
    # linearisation point; empty where it does not run.
    xprior::Vector{T}
    xnext::Vector{T}
    mm_eff::Vector{T}
    # The row's iterates, a column each, while a plan is learnt
    # (`_ekf_relin_need`); empty where the update does not iterate.
    relin_hist::Matrix{T}
    # Whether a predict-group transform that writes a JAx cell reads the
    # state, so that the dynamics are nonlinear in it and each prediction
    # substep is moment-matched (`_ekf_moment_cells!`); `ctsem_set_moment_predict!`
    # is the oracle. Whether this substep's prediction was, for its record.
    moment::Bool
    moment_now::Base.RefValue{Bool}
    # The predict group's JAx, DRIFT and CINT cells, averaged over the
    # cubature points, and its other cells, which keep their values at the
    # mean; the averaged cells by the states they read
    # (`_ctsem_moment_classes`); then the mean, each class's factor columns
    # side by side (`_moment_class_factor!`), the points' offsets from the
    # mean (a column each), the drift's mean correction, scratch for the
    # averages and the other cells' values, and each point's DRIFT cell
    # values, which the reverse reads. Empty where the dynamics are linear.
    moment_avg::Vector{Int}
    moment_oth::Vector{Int}
    moment_classes::Vector{CTSEMMomentClass}
    moment_m::Vector{T}
    moment_B::Matrix{T}
    moment_d::Matrix{T}
    moment_c::Vector{T}
    moment_acc::Vector{T}
    moment_saved::Vector{T}
    moment_dvals::Vector{T}
    # Stationary elements beside drivers that never settle; see
    # `CTSEMStationaryDrive`.
    stationary_drive::CTSEMStationaryDrive{T}
    # Whether a JAx cell reads the state, or in continuous time a DIFFUSION
    # cell reads a moving state (`_ctsem_noise_moves`), so that each
    # prediction substep is the midpoint step (`_ekf_midpoint_substep!`; `ctsem_set_midpoint!` the
    # oracle), and that step's start moments and midpoint mean; the means of
    # the state's own type, so that a step taken about the midpoint mean
    # (`_compute_discrete_time_form!`'s `state`) is the same method as one
    # taken about the state.
    midpoint::Bool
    mid_m0::ST
    mid_mh::ST
    mid_P0::Matrix{T}
    # The mixture measurement update's buffers (mixture_types.jl).
    mix::CTSEMMixture{T}
    # The values drawn at each row and a row's runs over them (drawn_types.jl).
    drawn::CTSEMDrawnWork{T}
end

"""
    _ekf_has_categorical(ws)

Whether the workspace's model has a non-Gaussian indicator: a constant
wherever the workspace's type is known.
"""
@inline _ekf_has_categorical(ws::ContinuousEKFWorkspace) = _val_bool(ws.categorical)
@inline _ekf_has_categorical(ws) = !isempty(ws.sp.manifesttype)
@inline _val_bool(::Val{C}) where {C} = C

"""
    _ekf_categorical_call(ws, f, args...)

`f(args...)`, the categorical code a workspace's model needs, called by what
the workspace's type says: directly when it has a non-Gaussian indicator,
not at all when it has none, and through `_ctsem_barrier` when the type is
not known, which is only ever inference looking at a caller that holds the
workspace abstractly.

Generated for that last case. A plain branch on `_ekf_has_categorical` folds
for a concrete workspace, but inference also walks callers whose workspace is
only `ContinuousEKFWorkspace{T}`, and through a branch it cannot fold it
specialised the categorical files for a Gaussian model: 188 method instances
on a Gaussian augmented fit (bench cf_gaussian, local, no package image),
against 22 behind the barrier alone. A generator is not run for a type that is
not concrete, so inference there stops at the call. And the barrier alone, in
front of every categorical row, cost one dynamic dispatch per row on each of
these paths: 7-10% of ord4's Laplace and continuation gradients (local
profile), where this costs nothing.
"""
@generated function _ekf_categorical_call(ws::ContinuousEKFWorkspace, f::F,
    args...) where {F}
    flag = fieldtype(ws, :categorical)
    flag === Val{true} && return :(f(args...))
    flag === Val{false} && return :(nothing)
    return :(_ctsem_barrier(f, args...))
end
_ekf_categorical_call(ws, f::F, args...) where {F} = _ctsem_barrier(f, args...)

"""
    _ekf_gaussian_call(ws, f, g, args...)

`f(args...)` where the workspace's model has only Gaussian indicators, and
`g()` where it has a non-Gaussian one, by the workspace's type as
`_ekf_categorical_call` decides. For the deviations the filter integrates
(`CTSEMHybrid`): a model with a non-Gaussian indicator carries no columns --
its only integrated deviations are initial means, folded into the first
state's covariance (`_hybrid_fold!`), and `_hybrid_inactive!` refuses anything
else -- so the filters compiled for such a model leave out the columns' hooks,
their tape records and their reverse; `g` is what such a model does instead,
`_ctsem_noop` or `_ekf_hybrid_refused`. It takes no arguments: handed the
hook's, it boxed them in every categorical filter, which grew the update step
by half.

On the workspace's existing flag rather than a flag of its own: the hybrid
runs at nearly every number type a Gaussian model's filter does, and a type
flag would compile every filter kernel again for models without it.
"""
@generated function _ekf_gaussian_call(ws::ContinuousEKFWorkspace, f::F, g::G,
    args...) where {F,G}
    flag = fieldtype(ws, :categorical)
    flag === Val{false} && return :(f(args...))
    flag === Val{true} && return :(g())
    return :(_ctsem_barrier(f, args...))
end
_ekf_gaussian_call(ws, f::F, g::G, args...) where {F,G} = _ctsem_barrier(f, args...)

"""Does nothing: the categorical arm of a hybrid hook that has no effect where
nothing is integrated (`_ekf_gaussian_call`)."""
_ctsem_noop() = nothing

"""The categorical arm of a hybrid hook that must not run there
(`_ekf_gaussian_call`): columns are carried only in an all-Gaussian model."""
@noinline _ekf_hybrid_refused() = throw(ArgumentError(string(
    "the filter integrates deviations only in a model whose indicators are all ",
    "Gaussian, or initial means beside a categorical one, whole or at fixed values")))

"""
    _ekf_hybrid_tape(ws, tape)

The tape's hybrid record for a reverse step to read, or `nothing` where it
integrates nothing: `nothing` by type in a categorical model's reverse pass,
so its reverse kernels compile only their `Nothing` instance
(`_ekf_gaussian_call`).
"""
@generated function _ekf_hybrid_tape(ws::ContinuousEKFWorkspace, tape)
    fieldtype(ws, :categorical) === Val{true} && return :(nothing)
    return :(tape.hyb.active && tape.hyb.q > 0 ? tape.hyb : nothing)
end
_ekf_hybrid_tape(ws, tape) = tape.hyb.active && tape.hyb.q > 0 ? tape.hyb : nothing

"""
    _ctsem_affine_dim(sp, diffusion_state_indices, n)

The leading block of genuine dynamics, over which the intercept solve runs.

Every fit from R states it. A caller that does not -- the engine's own direct
`EKFParameters` constructions, and anything predating the argument -- falls
back to the diffusion block, which is what the offset used before this existed.
That matters: such a caller building an `intoverpop`-style model has static
carrier states, and running the solve over them inverts a structurally singular
`JAx` and returns NaN. The fallback only applies when the diffusion block is
itself a leading block, which is exactly the augmented shape; otherwise the
whole state vector is the safe reading.

A function rather than inline in the workspace constructor because the summary
needs the same block for the stationary mean it reports.
"""
function _ctsem_affine_dim(sp::EKFParameters, diffusion_state_indices, n::Int)
    stated = isdefined(sp, :affine_dim) ? sp.affine_dim : 0
    affine_dim = if stated != 0
        stated
    elseif !isempty(diffusion_state_indices) &&
            diffusion_state_indices == 1:length(diffusion_state_indices)
        length(diffusion_state_indices)
    else
        n
    end
    1 <= affine_dim <= n ||
        throw(ArgumentError("affine_dim must be between 1 and the latent-state dimension"))
    return affine_dim
end

"""
    _ctsem_check_stationary(sp, diffusion_state_indices, affine_dim)

Refuse a stationary specification the engine cannot honour, at construction
rather than as a wrong likelihood later. R refuses each of these first and
says what to do instead; this is the backstop for a caller that does not.
"""
function _ctsem_check_stationary(sp::EKFParameters, diffusion_state_indices,
        affine_dim::Int)
    se = sp.stationary_elements
    elements = _stationary_elements_on(se)
    (sp.stationary || elements) || return nothing
    sp.stationary && elements && throw(ArgumentError(
        "stationary = TRUE starts every latent from its stationary moments; " *
        "it takes no single stationary elements as well"))
    sp.continuous_time || throw(ArgumentError(
        "stationary initial conditions are implemented for continuous time only"))
    all(<=(affine_dim), diffusion_state_indices) || throw(ArgumentError(
        "stationary initial conditions need every diffusing state among the " *
        "leading $(affine_dim) latent processes"))
    if elements
        length(se.inclosure) <= affine_dim || throw(ArgumentError(
            "stationary elements are for the leading $(affine_dim) latent processes"))
        # A random initial mean is a population row on its latent; a stationary
        # mean leaves nothing to vary, and a stationary variance is not one the
        # population block adds to.
        marked = vcat(se.means, reduce(vcat, se.blocks; init=Int[]))
        any(in(marked), sp.population_indices) && throw(ArgumentError(
            "a stationary initial condition's latent has a random initial mean"))
        # A latent the marks are conditioned on needs a stationary variance.
        all(in(diffusion_state_indices), vcat(se.given_mean, se.given_cov)) ||
            throw(ArgumentError("a latent a stationary start is conditioned on " *
                "must be one noise reaches"))
        # The means' conditioning reads the stationary covariance, which the
        # noise builds, so noise read at the solved mean has no first value.
        (se.reevaluate && !isempty(se.given_mean)) && throw(ArgumentError(
            "stationary means conditioned on a latent's start cannot be read by " *
            "the noise they are solved with"))
        return nothing
    end
    # An individually varying T0MEANS is a population row on a latent itself.
    # Stationarity leaves no T0MEANS to vary, and the placement would write
    # over the block that row describes.
    any(<=(affine_dim), sp.population_indices) && throw(ArgumentError(
        "stationary initial conditions leave no T0MEANS to vary; a population " *
        "row refers to a latent process"))
    return nothing
end

"""
    _init_continuous_ekf_workspace(T, sp)

Allocate a `ContinuousEKFWorkspace` for scalar type `T` and parameter metadata
`sp`.
"""
function _init_continuous_ekf_workspace(::Type{T}, sp::EKFParameters) where {T}
    # Storage for the fully materialized parameter vector (mutable + fixed entries).
    # UNSET_PARAMETER, not undef and not zero: this buffer is filled at mutable
    # and at fixed positions only, so a cell owned solely by a transform is
    # covered by neither. undef makes a read before that transform runs differ
    # between runs and between machines; zero makes it invisible. The sentinel
    # makes it deterministic *and* loud. See `UNSET_PARAMETER` for why 99999.
    all_params = fill(T(UNSET_PARAMETER), length(sp.mutables))
    subject_values = Vector{T}(undef, maximum(vcat(sp.parnumber, sp.ti_coefficient_indices, [0])))

    # Structured parameter view used throughout the EKF loop. Every evaluation
    # overwrites this wholesale from `all_params`, so the fill is only ever
    # read if some path forgets to -- which is the reason it is a sentinel.
    pars = CTSEMPars(fill(T(UNSET_PARAMETER), length(sp.mutables)), sp.parameter_axis)

    # Indices of transforms applied in predict/update phases.
    predict_param_indices = findall(sp.predict_transforms_indices)
    update_param_indices = findall(sp.update_transforms_indices)
    td_param_indices = findall(sp.td_transforms_indices)

    # Latent-state and manifest dimensions.
    n = size(pars.DRIFT, 1)
    m = size(pars.LAMBDA, 1)
    diffusion_state_indices = isempty(sp.diffusion_state_indices) ?
        collect(1:n) : sp.diffusion_state_indices
    all((1 .<= diffusion_state_indices) .& (diffusion_state_indices .<= n)) ||
        throw(ArgumentError("diffusion-state indices are outside the latent-state range"))
    length(unique(diffusion_state_indices)) == length(diffusion_state_indices) ||
        throw(ArgumentError("diffusion-state indices must be unique"))
    affine_dim = _ctsem_affine_dim(sp, diffusion_state_indices, n)
    _ctsem_check_stationary(sp, diffusion_state_indices, affine_dim)

    # Reusable matrix/vector work buffers.
    bufferQ = _make_square_buffer(T, n)
    population_buffer = _make_square_buffer(T, length(sp.population_indices))
    bufferΘ = _make_square_buffer(T, m)
    discrete_ca = _make_discrete_ca_buffer(T, n)
    exp_buffer = ExpBuffer(pars.DIFFUSION)
    lyap_buffer = LyapBuffer(T, length(diffusion_state_indices))
    diffusion_buffer = _make_square_buffer(T, length(diffusion_state_indices))
    discretization_buffer = _make_discretization_buffer(T, n)
    discretization_cache = DiscretizationCache(T, n, length(diffusion_state_indices))
    affine_buffer = _make_square_buffer(T, affine_dim)

    # The filter's state and covariances.
    state = similar(pars.T0MEANS)
    fill!(state, zero(T))
    P_update = Symmetric(zeros(T, n, n), :L)
    P_predict = Symmetric(zeros(T, n, n), :L)

    manifesttype = sp.manifesttype
    # At least three, because a censored row borrows this same scratch to carry
    # its lower limit, upper limit and standard deviation (five with a response
    # scale: its half-width and power too) -- one row at a time,
    # exactly as an ordinal row borrows it for its cumulated thresholds. At
    # least one for a count, which borrows it for its dispersion.
    nextras = max(hasproperty(pars, :THRESHOLDS) ?
        size(pars.THRESHOLDS, 2) : 0,
        any(==(4), manifesttype) ? (hasproperty(pars, :RESPONSE) ?
            _response_extras(sp) : 3) : 0,
        any(==(3), manifesttype) ? 1 : 0, any(>(0), sp.asymptoterow) ? 2 : 0,
        any(==(5), manifesttype) ? (any(sp.measurement.wienerhidden) ? _WIENER_HIDDEN_EXTRAS : 4) : 0)
    # A manifest with mixture components carries theirs after its own, sized
    # as if its own were the most any manifest has.
    thresholds = zeros(T, max(nextras, _mixture_extras_max(sp, nextras)))
    relinearise = _ctsem_measurement_nonlinear(sp, update_param_indices, n)
    midpoint, moment = _ctsem_dynamics_jacobian(sp, predict_param_indices, n)
    midpoint = midpoint ||
        (sp.continuous_time && _ctsem_noise_moves(sp, predict_param_indices, n))
    nmid = midpoint ? n : 0
    moment_avg, moment_oth = moment ? _ctsem_moment_cells(sp, predict_param_indices) :
        (Int[], Int[])
    moment_classes = moment ?
        _ctsem_moment_classes(sp, predict_param_indices, moment_avg, n) :
        CTSEMMomentClass[]
    npoints, ncols, ndvals = _ctsem_moment_sizes(moment_classes)
    mixS, mixitems, mixgroups, mixmembers = _ctsem_mixture_states(sp, update_param_indices, n, m)
    catreach, catdispersed = isempty(manifesttype) ? (Vector{Int}[], Bool[]) :
        _ctsem_measurement_reach(sp, n)
    nm = moment ? n : 0

    return ContinuousEKFWorkspace(
        all_params,
        subject_values,
        pars,
        sp,
        predict_param_indices,
        update_param_indices,
        td_param_indices,
        n,
        m,
        bufferQ,
        bufferΘ,
        discrete_ca,
        exp_buffer,
        lyap_buffer,
        diffusion_buffer,
        discretization_buffer,
        discretization_cache,
        diffusion_state_indices,
        sp.continuous_time,
        CTSEMUpdateSteps(T, n, m),
        _ctsem_errors_independent(sp, m),
        state,
        P_update,
        P_predict,
        thresholds,
        zeros(T, isempty(manifesttype) ? 0 : n),
        CTSEMJointRowStore{T}(),
        catreach,
        catdispersed,
        population_buffer,
        affine_buffer,
        Vector{Int}(undef, m),
        Vector{Int}(undef, m),
        Vector{Int}(undef, m),
        Val(!isempty(manifesttype)),
        CTSEMGrowth(n),
        _ctsem_static_component(sp, :MANIFESTVAR, predict_param_indices,
            update_param_indices, td_param_indices),
        _ctsem_static_component(sp, :DIFFUSION, predict_param_indices,
            update_param_indices, td_param_indices),
        zeros(T, n, n),
        _ctsem_td_identity(sp, n),
        _ctsem_component_fixed(sp, :JAx),
        CTSEMHybridBuffers{T}(),
        T[],
        Ref(zero(T)),
        relinearise,
        zeros(T, relinearise ? n : 0),
        zeros(T, relinearise ? n : 0),
        zeros(T, relinearise ? m : 0),
        zeros(T, relinearise ? n : 0, relinearise ? _CTSEM_RELIN_MAXIT + 1 : 0),
        moment,
        Ref(false),
        moment_avg,
        moment_oth,
        moment_classes,
        zeros(T, nm),
        zeros(T, nm, ncols),
        zeros(T, nm, npoints),
        zeros(T, nm),
        zeros(T, length(moment_avg)),
        zeros(T, length(moment_oth)),
        zeros(T, ndvals),
        CTSEMStationaryDrive{T}(affine_dim, length(sp.stationary_elements.drivers), n,
            length(sp.stationary_elements.given_mean),
            length(sp.stationary_elements.given_cov)),
        midpoint,
        zero(state),
        zero(state),
        zeros(T, nmid, nmid),
        _ctsem_mixture_cells!(CTSEMMixture{T}(mixS, mixitems, n, mixgroups, mixmembers),
            sp, update_param_indices, n),
        CTSEMDrawnWork{T}(sp, update_param_indices, td_param_indices, n, m,
            hasproperty(pars, :TDPREDEFFECT) ? size(pars.TDPREDEFFECT, 2) : 0),
    )
end

"""
    _ctsem_static_component(sp, name, predict, update, td)

Whether no transform group -- the per-row predict, update and TD-predictor
groups -- writes a cell of matrix `name`, so that matrix is the same on every
row of a pass; see `ContinuousEKFWorkspace`'s `manifestvar_static` and
`diffusion_static`. The test `CTSEMAdjointWorkspace` makes for
`groups_write_manifestvar` and `groups_write_diffusion`, negated.
"""
function _ctsem_static_component(sp::EKFParameters, name::Symbol, predict, update, td)
    isempty(predict) && isempty(update) && isempty(td) && return true
    positions = Set(_ctsem_component_positions(sp, name))
    return !any(i -> i in positions, Iterators.flatten((predict, update, td)))
end

"""
    _ctsem_component_fixed(sp, name)

Whether the model has matrix `name` and every cell of it is a fixed value that
no transform writes, so that no parameter, TI predictor or state reaches it.
"""
function _ctsem_component_fixed(sp::EKFParameters, name::Symbol)
    hasproperty(CTSEMPars(zeros(length(sp.mutables)), sp.parameter_axis), name) ||
        return false
    for i in _ctsem_component_positions(sp, name)
        (sp.fixed_indices[i] && !sp.transform_indices[i] &&
            !sp.predict_transforms_indices[i] && !sp.update_transforms_indices[i] &&
            !sp.td_transforms_indices[i]) || return false
    end
    return true
end

"""
    _ctsem_td_identity(sp, n)

Whether `Jtd` is the identity on every row of every subject: each of its cells
fixed, written by no transform, and the leading `n` by `n` block at the
identity's values. A TDPREDEFFECT that reads no state gives it (`ctJacobian`),
and so does every model whose TD predictors only feed cells or mark rows.
"""
function _ctsem_td_identity(sp::EKFParameters, n::Int)
    _ctsem_component_fixed(sp, :Jtd) || return false
    probe = fill(NaN, length(sp.mutables))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    J = CTSEMPars(probe, sp.parameter_axis).Jtd
    (size(J, 1) >= n && size(J, 2) >= n) || return false
    return all(ij -> J[ij[1], ij[2]] == (ij[1] == ij[2] ? 1.0 : 0.0),
        Iterators.product(1:n, 1:n))
end
