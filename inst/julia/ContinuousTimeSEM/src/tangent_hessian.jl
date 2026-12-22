# The marginal route's Hessian by the hand-coded second order: each subject's
# filter sweep carries W = 12 directions as Float64 tangents
# (`tangent_sweep.jl`, `_tan_sweep!` in `tangent_rows.jl`), where `ctsem_hessian`'s other route runs the adjoint
# gradient at a 12-wide dual. The parameter layer -- subject values, the
# regular transforms, the covariance constructions, their pullbacks and the
# prior -- is the engine's own code, run once a chunk of columns at the
# Hessian's own dual, each column a lane: forward for the parameter matrices'
# tangents, and back with their cotangents carrying the tangents, so the
# result's partials are the columns. Without TI predictors that layer is every
# subject's, run once a chunk; with them each subject's. The filter, which is
# where the dual's compile and memory went, never runs at it; the dual route it
# replaced, forward mode over the adjoint gradient, is the tests' oracle
# (test/dual_oracles.jl). Deviations the filter integrates
# (`tangent_hybrid.jl`) are part of the sweep; their factor `G` is the layer's,
# own sds in closed form, a block's factor through `_hybrid_block_factor!` at
# the width-1 dual.

const _TAN_WIDTH = 12

"""
Why the hand-coded second order does not serve `objective` in `hybrid_mode`,
or `nothing`. Its sweep covers continuous and discrete time, states that do
not diffuse or sit outside the dynamics and a population block (the augmented
route's carriers), TI predictors observed or sampled, TD predictors entering
as impulses, initial moments stated, stationary or stationary by element,
categorical indicators (`tangent_categorical.jl`), cells evaluated by row with
the iterated update and the moment-matched prediction (`tangent_rows.jl`), and
deviations the filter integrates, whole or profiled, and initial means folded
into the first state beside categorical indicators, whole (`_hybrid_fold!`).
What it refuses the filter does not take either: other deviations beside
categorical indicators, deviations beside an iterated update or a
moment-matched prediction (R builds them for linear Gaussian models alone);
stationary moments in discrete time; and, for a Hessian, deviations at fixed
values, which the Laplace route's joint curvature serves itself. The folds'
fixed values the filter takes, and the joint curvature does not ask for them.
"""
function _tan_refusal(objective::CTSEMObjective, hybrid_mode::Integer=_HYBRID_PROFILE)
    sp = objective.params
    if _hybrid_on(sp.hybrid) && hybrid_mode != _HYBRID_OFF
        any(t -> t != 0, sp.manifesttype) &&
            !(hybrid_mode == _HYBRID_FULL && all(==(2), sp.hybrid.kind)) &&
            return "integrated deviations beside categorical indicators, other than initial means whole"
        ws = _init_continuous_ekf_workspace(Float64, sp)
        (ws.relinearise || ws.moment) &&
            return "integrated deviations beside a measurement or drift that bends"
    end
    # The engine itself refuses stationary moments in discrete time.
    sp.stationary && !sp.continuous_time && return "stationary moments in discrete time"
    _hybrid_on(sp.hybrid) && hybrid_mode == _HYBRID_FIXED &&
        return "deviations at fixed values"
    return nothing
end

"""`_tan_refusal`'s reason, where there is one, as an error."""
function _tan_check(objective::CTSEMObjective, hybrid_mode::Integer=_HYBRID_PROFILE)
    why = _tan_refusal(objective, hybrid_mode)
    why === nothing || throw(ArgumentError(string(
        "the hand-coded second order does not take ", why)))
    return nothing
end

"""Where no cell changes by row the sweep reads DRIFT as its own Jacobian, and
LAMBDA as Jy (`_tan_layer_fill!`); a model whose cells say otherwise has
Jacobians that are not its matrices'."""
const _TAN_NOT_JACOBIAN = "a drift or loading that is not its Jacobian, though no cell " *
    "reads the state"

"""
Whether the model has cells the filter evaluates by row (`TanModel.rows`):
then DRIFT need not be JAx, nor LAMBDA Jy, a subject's cells change along its
record, and its walk runs unweighted on a layer of its own. A model whose rows
are run once per drawn value (`_drawn_shared`) is taken the same way, since
those rows are the engine's own (program kind 12).
"""
_tan_rows_cells(sp) = any(sp.predict_transforms_indices) ||
    any(sp.update_transforms_indices) || any(sp.td_transforms_indices) ||
    _drawn_shared(sp)

"""
The subject values and cells at `xv` into `aws`'s filter workspace; the cells.
A subject's sampled TI predictor values (`TIMissingRecipe`) are `xv`'s.
"""
function _tan_layer_values!(aws, sp, xv::AbstractVector, tipreds)
    ws = aws.ekf_ws
    _materialize_subject_values!(ws.subject_values, xv, sp,
        _ctsem_tipred_vector(tipreds, xv))
    _materialize_all_params!(ws.all_params, ws.subject_values, sp)
    return ws.all_params
end

"""The parameter matrices at `xv` (any element type), through the filter's layer."""
_tan_layer_mats(aws, sp, xv::AbstractVector, tipreds) =
    _tan_mats_of(aws, sp, _tan_layer_values!(aws, sp, xv, tipreds))

"""Matrices of element type `S` shaped as the layer's (`_TAN_LAYER_NAMES`), with
`nxc` categorical extras' cells (`_tan_cat_each`)."""
_tan_mats_alloc(::Type{S}, n::Int, m::Int, ntd::Int, nxc::Int=0) where {S} =
    NamedTuple{_TAN_LAYER_NAMES}((zeros(S, n, n), zeros(S, n, n), zeros(S, n),
        zeros(S, n, n), zeros(S, m, n), zeros(S, m, n), zeros(S, m), zeros(S, m, m),
        zeros(S, n), zeros(S, n, n), zeros(S, n, ntd), zeros(S, n, n), zeros(S, nxc)))

# The layer's matrices as bits: what a group of cells evaluated by row writes
# (`_tan_layer_mask`), so that its refresh, its flush and the drift's factors
# touch only what it changed.
const _TAN_M_JAX = 0x0001
const _TAN_M_DRIFT = 0x0002
const _TAN_M_CINT = 0x0004
const _TAN_M_QC = 0x0008
const _TAN_M_LAM = 0x0010
const _TAN_M_JY = 0x0020
const _TAN_M_MM = 0x0040
const _TAN_M_R = 0x0080
const _TAN_M_T0M = 0x0100
const _TAN_M_T0V = 0x0200
const _TAN_M_TDE = 0x0400
const _TAN_M_JTD = 0x0800
const _TAN_M_XC = 0x1000
const _TAN_M_ALL = 0xffff

"""
Whether the drift, its Jacobian or the diffusion can change from row to row:
a group evaluated by row writes a JAx, DRIFT or DIFFUSION cell (a
moment-matched prediction's cells are among them). Only then must the series
kernels go by Horner's rule and each prediction take its own exponential
(`TanModel.drows`); a model by row for other reasons -- a measurement that
reads the state, a stationary start -- keeps the series tables, their
patterns and the exponential off the intercept chain, which on the affect
pilot with a stationary start were most of a value and gradient's cost (372 s
against 113 s with them, dev1, 5 cores).
"""
function _tan_drift_by_row(sp)
    mask = 0x0000
    for flags in (sp.predict_transforms_indices, sp.td_transforms_indices,
        sp.update_transforms_indices)
        mask |= _tan_layer_mask(sp, findall(flags))
    end
    return (mask & (_TAN_M_JAX | _TAN_M_DRIFT | _TAN_M_QC)) != 0x0000
end

"""The layer's matrices (`_TAN_M_*`) that the cells `indices` belong to."""
function _tan_layer_mask(sp, indices)
    l = sp.parameter_axis
    owners = ((:JAx, _TAN_M_JAX), (:DRIFT, _TAN_M_DRIFT), (:CINT, _TAN_M_CINT),
        (:DIFFUSION, _TAN_M_QC), (:LAMBDA, _TAN_M_LAM), (:Jy, _TAN_M_JY),
        (:MANIFESTMEANS, _TAN_M_MM), (:MANIFESTVAR, _TAN_M_R), (:T0MEANS, _TAN_M_T0M),
        (:T0VAR, _TAN_M_T0V), (:TDPREDEFFECT, _TAN_M_TDE), (:Jtd, _TAN_M_JTD),
        (:THRESHOLDS, _TAN_M_XC), (:ASYMPTOTES, _TAN_M_XC), (:RESPONSE, _TAN_M_XC),
        (:WIENER, _TAN_M_XC), (:MIXTURE, _TAN_M_XC))
    mask = 0x0000
    for k in indices
        for (name, bit) in owners
            s = _layout_index(l, name)
            s == 0 && continue
            f = l.first[s]
            f <= k < f + l.nrows[s] * l.ncols[s] && (mask |= bit)
        end
        # The population block's cells, which T0VAR's covariance takes.
        k in sp.population_range && (mask |= _TAN_M_T0V)
    end
    # A count's or censored row's sd is MANIFESTVAR's cell and an extra too.
    xc = Ref(false)
    _tan_cat_each((j, cell, i) -> (cell in indices && (xc[] = true)), sp)
    xc[] && (mask |= _TAN_M_XC)
    return mask
end

"""The parameter matrices of the cells `all_params`, as the filter builds them."""
function _tan_mats_of(aws, sp, all_params::AbstractVector)
    pars = CTSEMPars(all_params, sp.parameter_axis)
    ws = aws.ekf_ws
    ntd = hasproperty(pars, :TDPREDEFFECT) ? size(pars.TDPREDEFFECT, 2) : 0
    return _tan_mats_of!(_tan_mats_alloc(eltype(all_params), ws.state_dim,
        ws.manifest_dim, ntd, _tan_cat_ncells(sp)), aws, sp, all_params)
end

"""`_tan_mats_of` into the matrices `dst` (`_tan_mats_alloc`): those in `mask`
(`_TAN_M_*`), the others left as they are."""
function _tan_mats_of!(dst, aws, sp, all_params::AbstractVector, mask::UInt16=_TAN_M_ALL)
    ws = aws.ekf_ws
    pars = CTSEMPars(all_params, sp.parameter_axis)
    n, m = ws.state_dim, ws.manifest_dim
    on(bit) = (mask & bit) != 0
    # As the filter builds them: MANIFESTVAR's and DIFFUSION's covariances as
    # the construction leaves them, T0VAR's with its lower triangle copied up.
    cov!(out, mat, d, buf, code) = (sdcovsqrt2cov!(buf, mat, code, d);
        copyto!(out, view(buf.out, 1:d, 1:d)))
    T0V = dst.T0V
    on(_TAN_M_T0V) && cov!(T0V, pars.T0VAR, n, ws.bufferQ, _ctsem_t0var_code(sp))
    on(_TAN_M_T0V) && _copy_lower_to_upper!(T0V, n)
    # The population block, added (`_place_population_block!`).
    pidx = sp.population_indices
    if on(_TAN_M_T0V) && !isempty(pidx)
        k = length(pidx)
        raw = reshape(view(all_params, sp.population_range), k, k)
        sdcovsqrt2cov!(ws.population_buffer, raw, sp.population_covmatcode,
            _square_dim(ws.population_buffer, k))
        @inbounds for b in 1:k, a in 1:k
            T0V[pidx[a], pidx[b]] += sp.population_scale[a] * sp.population_scale[b] *
                ws.population_buffer.out[a, b]
        end
    end
    # The TD predictors' effects and the impulse's Jacobian, where the model
    # has them.
    S = eltype(all_params)
    on(_TAN_M_TDE) && hasproperty(pars, :TDPREDEFFECT) && copyto!(dst.TDE, pars.TDPREDEFFECT)
    if !on(_TAN_M_JTD)
    elseif hasproperty(pars, :Jtd)
        copyto!(dst.Jtd, view(pars.Jtd, 1:n, 1:n))
    else
        @inbounds for j in 1:n, i in 1:n
            dst.Jtd[i, j] = i == j ? one(S) : zero(S)
        end
    end
    on(_TAN_M_JAX) && copyto!(dst.JAx, view(pars.JAx, 1:n, 1:n))
    on(_TAN_M_DRIFT) && copyto!(dst.DRIFT, view(pars.DRIFT, 1:n, 1:n))
    on(_TAN_M_CINT) && copyto!(dst.CINT, view(pars.CINT, 1:n))
    on(_TAN_M_QC) && cov!(dst.Qc, pars.DIFFUSION, n, ws.bufferQ, _ctsem_diffusion_code(sp))
    on(_TAN_M_LAM) && copyto!(dst.LAM, view(pars.LAMBDA, 1:m, 1:n))
    on(_TAN_M_JY) && copyto!(dst.Jy, view(pars.Jy, 1:m, 1:n))
    on(_TAN_M_MM) && copyto!(dst.MM, view(pars.MANIFESTMEANS, 1:m))
    on(_TAN_M_R) && cov!(dst.R, pars.MANIFESTVAR, m, ws.bufferΘ, _ctsem_manifestvar_code(sp))
    on(_TAN_M_T0M) && copyto!(dst.T0M, view(pars.T0MEANS, 1:n))
    # The categorical extras' cells as they are.
    XC = dst.XC
    on(_TAN_M_XC) && _tan_cat_each((k, cell, i) -> (@inbounds XC[k] = all_params[cell]), sp)
    return dst
end

"""
A member layer's buffers at element type `S` (`_tan_layer_fill!`,
`_tan_layer_reverse`): the matrices, their cotangents, and the cells', subject
values' and raw values' cotangents. Handed in, the reverse also reads the cells
and subject values the fill materialised on the same workspace, which nothing
between the two touches, rather than materialising them twice more.
"""
function _tan_layer_buffers(::Type{S}, aws, sp, nv::Int, ntd::Int) where {S}
    ws = aws.ekf_ws
    n, m = ws.state_dim, ws.manifest_dim
    nxc = _tan_cat_ncells(sp)
    return (mats=_tan_mats_alloc(S, n, m, ntd, nxc), C=_tan_mats_alloc(S, n, m, ntd, nxc),
        tb=zeros(S, length(sp.mutables)), svb=zeros(S, length(ws.subject_values)),
        vb=zeros(S, nv), t0=zeros(S, n, n))
end

"""
The matrices' cotangents `C` added into `tb`, the cells' (`all_params`'), the
covariances pulled back through their constructions at the cells `rawD`,
`rawR` and `rawT0` (DIFFUSION's, MANIFESTVAR's and T0VAR's).
"""
function _tan_bar_of!(tb::AbstractVector{S}, aws, sp, C, rawD, rawR, cells,
    t0=nothing, mask::UInt16=_TAN_M_ALL) where {S}
    ws = aws.ekf_ws
    n, m = ws.state_dim, ws.manifest_dim
    tc = CTSEMPars(tb, sp.parameter_axis)
    # Only the matrices in `mask` (`_TAN_M_*`): a group's flush moves those it
    # wrote and leaves the others' cotangents to gather until the cells that
    # made them are reached (`_tan_rows_flush!`).
    on(bit) = (mask & bit) != 0
    on(_TAN_M_JAX) && (view(tc.JAx, 1:n, 1:n) .+= C.JAx)
    on(_TAN_M_DRIFT) && (view(tc.DRIFT, 1:n, 1:n) .+= C.DRIFT)
    on(_TAN_M_CINT) && (view(tc.CINT, 1:n) .+= C.CINT)
    on(_TAN_M_LAM) && (view(tc.LAMBDA, 1:m, 1:n) .+= C.LAM)
    on(_TAN_M_JY) && (view(tc.Jy, 1:m, 1:n) .+= C.Jy)
    on(_TAN_M_MM) && (view(tc.MANIFESTMEANS, 1:m) .+= C.MM)
    on(_TAN_M_T0M) && (view(tc.T0MEANS, 1:n) .+= C.T0M)
    on(_TAN_M_TDE) && hasproperty(tc, :TDPREDEFFECT) && (tc.TDPREDEFFECT .+= C.TDE)
    on(_TAN_M_JTD) && hasproperty(tc, :Jtd) && (view(tc.Jtd, 1:n, 1:n) .+= C.Jtd)
    pullback!(target, mat, cbar, d, code) = _sdcovsqrt2cov_pullback!(target, mat, cbar, d;
        scratch=aws.covsqrt_scratch, covmatcode=code)
    # A covariance with no cotangent has none to pull back.
    on(_TAN_M_QC) && any(!iszero, C.Qc) && pullback!(tc.DIFFUSION, rawD, C.Qc, n, _ctsem_diffusion_code(sp))
    on(_TAN_M_R) && any(!iszero, C.R) && pullback!(tc.MANIFESTVAR, rawR, C.R, m, _ctsem_manifestvar_code(sp))
    # The categorical extras' cells, straight onto them (`_extras_cotangent!`).
    XCbar = C.XC
    on(_TAN_M_XC) && _tan_cat_each((k, cell, i) -> (@inbounds tb[cell] += XCbar[k]), sp)
    on(_TAN_M_T0V) || return tb
    # The comprehension below reads `T0V`, assigned once: reading `T0Vbar`,
    # which the masking assigns again, it captured a `Core.Box`.
    T0V = C.T0V
    T0Vbar = T0V
    pidx = sp.population_indices
    if !isempty(pidx) && any(!iszero, T0V)
        # The population block's cotangent, scaled as it was placed, through its
        # own construction (`_pullback_population!`); then its rows and columns
        # masked out of T0VAR's, as the adjoint does.
        k = length(pidx)
        sc = sp.population_scale
        popsym = [(sc[a] * sc[b] * T0V[pidx[a], pidx[b]] +
            sc[b] * sc[a] * T0V[pidx[b], pidx[a]]) / 2 for a in 1:k, b in 1:k]
        popbar = zeros(S, k, k)
        _sdcovsqrt2cov_pullback!(popbar, reshape(view(cells, sp.population_range), k, k),
            popsym, k; scratch=aws.covsqrt_scratch, covmatcode=sp.population_covmatcode)
        reshape(view(tb, sp.population_range), k, k) .+= popbar
        T0Vbar = copy(T0V)
        T0Vbar[pidx, :] .= zero(S)
        T0Vbar[:, pidx] .= zero(S)
    end
    any(!iszero, T0Vbar) || return tb
    t0 = t0 === nothing ? zeros(S, n, n) : fill!(t0, zero(S))
    pullback!(t0, view(CTSEMPars(cells, sp.parameter_axis).T0VAR, 1:n, 1:n), T0Vbar, n,
        _ctsem_t0var_code(sp))
    view(tc.T0VAR, 1:n, 1:n) .+= t0
    return tb
end

"""
The raw gradient from the cells' cotangent `tb`: the regular transforms' and
TI effects' pullbacks (`_ctsem_regular_pullback!`, `_ctsem_ti_pullback!`) at
`xv`'s element type; with `buf` (`_tan_layer_buffers`), on the subject values
the fill left and into its buffers.
"""
function _tan_values_reverse(aws, sp, xv::AbstractVector{S}, tb, tipreds,
    buf=nothing) where {S}
    ws = aws.ekf_ws
    buf === nothing && _materialize_subject_values!(ws.subject_values, xv, sp,
        _ctsem_tipred_vector(tipreds, xv))
    # Sized here: a workspace's subject values have their length once first
    # materialised, which a buffer built beside it may precede.
    svb = buf === nothing ? zeros(S, length(ws.subject_values)) :
        fill!(resize!(buf.svb, length(ws.subject_values)), zero(S))
    _ctsem_regular_pullback!(svb, tb, ws.subject_values, sp, aws.regular_supports,
        aws.regular_dual_scratch)
    vb = buf === nothing ? zeros(S, length(xv)) : fill!(buf.vb, zero(S))
    _ctsem_ti_pullback!(vb, svb, sp, tipreds, xv)
    return vb
end

"""
The raw gradient of `<C, matrices(xv)>`, the matrices' cotangents `C` pushed
back through the layer: the adjoint's own pullbacks (`_sdcovsqrt2cov_pullback!`,
`_ctsem_regular_pullback!`, `_ctsem_ti_pullback!`), at `xv`'s element type;
with `buf`, at the cells the fill left (`_tan_layer_buffers`); `tb0` the
cells' cotangents to add.
"""
function _tan_layer_reverse(aws, sp, xv::AbstractVector{S}, C, tipreds,
    buf=nothing; tb0=nothing) where {S}
    cells = buf === nothing ? _tan_layer_values!(aws, sp, xv, tipreds) : aws.ekf_ws.all_params
    pars = CTSEMPars(cells, sp.parameter_axis)
    tb = buf === nothing ? zeros(S, length(sp.mutables)) : fill!(buf.tb, zero(S))
    # The cells' own cotangents, where a step wrote them there (the stationary
    # moments, `_tan_block!`).
    tb0 === nothing || (tb .+= tb0)
    _tan_bar_of!(tb, aws, sp, C, pars.DIFFUSION, pars.MANIFESTVAR, cells,
        buf === nothing ? nothing : buf.t0)
    return _tan_values_reverse(aws, sp, xv, tb, tipreds, buf)
end

const _TAN_LAYER_NAMES = (:JAx, :DRIFT, :CINT, :Qc, :LAM, :Jy, :MM, :R, :T0M, :T0V, :TDE,
    :Jtd, :XC)
_tan_tag(::Type{<:ForwardDiff.Dual{T}}) where {T} = T

"""
`f(X's field, N's field)` for each of the layer's matrices (`_TAN_LAYER_NAMES`),
`X` a model or accumulator, `N` the matrices by name: each field written out. A
loop over the names reads each at a run-time symbol, and an `ntuple` over them
did not fold the names either: a dynamic call each, and on two latents a
fifth of a member sweep's bytes and a twentieth of its time.
"""
@inline function _tan_each_layer(f::F, X, N) where {F}
    f(X.JAx, N.JAx); f(X.DRIFT, N.DRIFT); f(X.CINT, N.CINT); f(X.Qc, N.Qc)
    f(X.LAMBDA, N.LAM); f(X.Jy, N.Jy); f(X.MM, N.MM); f(X.R, N.R)
    f(X.T0M, N.T0M); f(X.T0V, N.T0V); f(X.TDE, N.TDE); f(X.Jtd, N.Jtd)
    f(X.XC, N.XC)
    return nothing
end
"""`_tan_each_layer` over the matrices in `mask` (`_TAN_M_*`) alone."""
@inline function _tan_each_layer(f::F, X, N, mask::UInt16) where {F}
    (mask & _TAN_M_JAX) != 0 && f(X.JAx, N.JAx)
    (mask & _TAN_M_DRIFT) != 0 && f(X.DRIFT, N.DRIFT)
    (mask & _TAN_M_CINT) != 0 && f(X.CINT, N.CINT)
    (mask & _TAN_M_QC) != 0 && f(X.Qc, N.Qc)
    (mask & _TAN_M_LAM) != 0 && f(X.LAMBDA, N.LAM)
    (mask & _TAN_M_JY) != 0 && f(X.Jy, N.Jy)
    (mask & _TAN_M_MM) != 0 && f(X.MM, N.MM)
    (mask & _TAN_M_R) != 0 && f(X.R, N.R)
    (mask & _TAN_M_T0M) != 0 && f(X.T0M, N.T0M)
    (mask & _TAN_M_T0V) != 0 && f(X.T0V, N.T0V)
    (mask & _TAN_M_TDE) != 0 && f(X.TDE, N.TDE)
    (mask & _TAN_M_JTD) != 0 && f(X.Jtd, N.Jtd)
    (mask & _TAN_M_XC) != 0 && f(X.XC, N.XC)
    return nothing
end

"""The accumulator's cotangents as duals of type `DW`, by name."""
_tan_layer_duals(acc::TanAcc, ::Type{DW}) where {DW} = (JAx=_tan_duals(acc.JAx, DW),
    DRIFT=_tan_duals(acc.DRIFT, DW), CINT=_tan_duals(acc.CINT, DW),
    Qc=_tan_duals(acc.Qc, DW), LAM=_tan_duals(acc.LAMBDA, DW), Jy=_tan_duals(acc.Jy, DW),
    MM=_tan_duals(acc.MM, DW), R=_tan_duals(acc.R, DW), T0M=_tan_duals(acc.T0M, DW),
    T0V=_tan_duals(acc.T0V, DW), TDE=_tan_duals(acc.TDE, DW), Jtd=_tan_duals(acc.Jtd, DW),
    XC=_tan_duals(acc.XC, DW))

"""A worker's sweep, kept in its scratch store between calls."""
function _tan_sweep_scratch(n::Int, m::Int, ntd::Int, nh::Int, ::Val{W}, na::Int=n,
    k::Int=n) where {W}
    store = _ctsem_scratch()
    key = (:tangent_sweep, W, n, m, ntd, nh, na, k)
    sw = get(store, key, nothing)
    if sw === nothing
        sw = TanSweep(n, m, ntd, nh, W, na, k)
        store[key] = sw
    end
    return sw::TanSweep{W}
end

"""
The Hessian's columns `cols` into `H` (`length(x)` by `length(cols)`) by the
hand-coded second order; `true`. An error for what it does not take
(`_tan_check`, `_TAN_NOT_JACOBIAN`).
"""
function _tan_hessian_columns!(H::Matrix{Float64}, objective::CTSEMObjective,
    x::Vector{Float64}, cols::Vector{Int}, progress,
    hybrid_mode::Integer=_HYBRID_PROFILE)::Bool
    _tan_check(objective, hybrid_mode)
    _tan_hessian_columns!(H, objective, x, cols, progress, Int(hybrid_mode),
        Val(_TAN_WIDTH)) || throw(ArgumentError(_TAN_NOT_JACOBIAN))
    return true
end

"""
The hybrid's own sds: each item's `g = slope (log1p_exp(2 r - 1) sd + 1e-10)`
at its raw `r` (`_hybrid_factor!`), and the first two derivatives in `r`; by
effect, slope 1, where the slopes vary (`_hybrid_eslope`).
"""
function _tan_hybrid_own(h::CTSEMHybrid, x::AbstractVector{Float64}, k::Int)
    r = x[h.psi_index[k]]
    z = 2 * r - 1
    sig = 1 / (1 + exp(-z))
    sl, sd = _hybrid_eslope(h, k), h.sd_scale[k]
    return (sl * (log1p_exp(z) * sd + 1e-10), sl * sd * 2 * sig, sl * sd * 4 * sig * (1 - sig))
end

"""
A block's factor, the rows of the trailing block of the level's covariance
factor the hybrid reads (`_hybrid_factor!`): `G[c, f] = slope_c Lb[nL+f, nL+c]`
for `f <= c`, from `Lb` at any element type.
"""
function _tan_hybrid_block_G(h::CTSEMHybrid, Lb::AbstractMatrix, c::Int, f::Int)
    nL = length(h.perm) - _hybrid_neff(h)
    return f <= c ? _hybrid_eslope(h, c) * Lb[nL + f, nL + c] : zero(eltype(Lb))
end

"""`X`'s values and tangents from the duals `M`, lane `w` its `w`-th tangent,
those past `nl` zero."""
function _tan_lanes!(X::Union{TanMat{W},TanVec{W}}, M::AbstractArray, nl::Int) where {W}
    @inbounds for idx in eachindex(M)
        X.v[idx] = ForwardDiff.value(M[idx])
        p = ForwardDiff.partials(M[idx])
        for w in 1:W
            X.d[w + W * (idx - 1)] = w <= nl ? p[w] : 0.0
        end
    end
    _tan_setnz_from!(X)
    return X
end

"""
`X`'s values, tangents and second parts from the jets `M` (a jet `X`): lane
`w` the jets' `lane0 + w`-th first part, those past `nl` zero, and their second
parts where `withs`, zero otherwise -- a jet sweep's first chunk of directions
carries the layer's second parts, and the others only their own lanes'.
"""
function _tan_jet_lanes!(X::Union{TanMat{W},TanVec{W}}, M::AbstractArray{CTSEMTraceJet{JW}},
    lane0::Int, nl::Int, withs::Bool) where {W,JW}
    @inbounds for idx in eachindex(M)
        m = M[idx]
        X.v[idx] = m.v
        for w in 1:W
            X.d[w + W * (idx - 1)] = w <= nl ? m.d[lane0 + w] : 0.0
        end
        withs && (X.s[idx] = m.s)
    end
    _tan_setnz_from!(X)
    withs ? _tan_setsnz_from!(X) : _tan_setsnz!(X, false)
    return X
end

"""
The jets `out` from `X`'s values, its `nl` tangents as their first parts
`lane0 + 1` on and its second parts: the first chunk of a jet sweep's
directions sets them, a later one adds its lanes and its second parts, which
sum over the directions.
"""
function _tan_into_jets!(out::AbstractArray{CTSEMTraceJet{JW}},
    X::Union{TanMat{W},TanVec{W}}, lane0::Int, nl::Int, first::Bool) where {W,JW}
    son = _tan_snz(X)
    @inbounds for idx in eachindex(X.v)
        o = W * (idx - 1)
        prev = out[idx]
        d = ntuple(j -> lane0 < j <= lane0 + nl ? X.d[o + j - lane0] :
            (first ? 0.0 : prev.d[j]), Val(JW))
        s = (son ? X.s[idx] : 0.0) + (first ? 0.0 : prev.s)
        out[idx] = CTSEMTraceJet{JW}(X.v[idx], d, s)
    end
    return out
end

"""`X` as duals of type `DW`: its values, its tangents their partials."""
function _tan_duals(X::Union{TanMat{W},TanVec{W}}, ::Type{DW}) where {W,DW}
    out = similar(X.v, DW)
    @inbounds for idx in eachindex(X.v)
        o = W * (idx - 1)
        out[idx] = DW(X.v[idx], ForwardDiff.Partials(ntuple(w -> X.d[o + w], Val(W))))
    end
    return out
end

"""Whether the duals `a` and `b` are the same, partials included: `==` on a
dual reads its value alone. A NaN in the same place in both is the same: a
NaN seeded into a sweep is an invalid point, which its results show, not a
matrix that differs from its Jacobian. Compared by `==`, the soft-direction quadrature's
closing pass seeded with NaN threw `_TAN_NOT_JACOBIAN` on a model whose
drift is its own Jacobian (bench gD1)."""
_tan_same(a::AbstractArray, b::AbstractArray) = size(a) == size(b) &&
    all(i -> _tan_eq(ForwardDiff.value(a[i]), ForwardDiff.value(b[i])) &&
        _tan_eq(ForwardDiff.partials(a[i]), ForwardDiff.partials(b[i])), eachindex(a))
_tan_same(a::AbstractArray{<:CTSEMTraceJet}, b::AbstractArray{<:CTSEMTraceJet}) =
    size(a) == size(b) && all(i -> _tan_eq(a[i].v, b[i].v) && _tan_eq(a[i].d, b[i].d) &&
        _tan_eq(a[i].s, b[i].s), eachindex(a))
_tan_eq(x::Real, y::Real) = x == y || (isnan(x) && isnan(y))
_tan_eq(x, y) = length(x) == length(y) && all(k -> _tan_eq(x[k], y[k]), 1:length(x))

"""
The matrices of the layer into `mod`, values and tangents, for the subject
whose TI predictors are `tipreds`: one pass at `xw`, the raw values seeded
with the chunk's `nl` columns as lanes. `false` where the drift is not its own
Jacobian. `buf` (`_tan_layer_buffers`) holds the matrices where given.
"""
function _tan_layer_fill!(mod::TanModel{W}, awsW, sp, xw::Vector, nl::Int,
    tipreds, buf=nothing) where {W}
    mw = buf === nothing ? _tan_layer_mats(awsW, sp, xw, tipreds) :
        _tan_mats_of!(buf.mats, awsW, sp, _tan_layer_values!(awsW, sp, xw, tipreds))
    # Where no cell changes by row, the drift and the measurement must be
    # their own Jacobians; otherwise the offset and the gain read each.
    mod.rows || (_tan_same(mw.JAx, mw.DRIFT) && _tan_same(mw.Jy, mw.LAM)) || return false
    _tan_each_layer((X, M) -> _tan_lanes!(X, M, nl), mod, mw)
    mod.rows && _tan_comb!(mod.DmJ, ((1.0, mod.DRIFT), (-1.0, mod.JAx)))
    _tan_aug_refresh!(mod)
    return true
end

"""
The layer's reverse at `xw`, from the matrices' cotangents in `acc` with their
tangents as partials, and the cells' in `tb0` where given: lane `w`'s result
into `Hc[:, w]`, added, for the chunk's `nl` columns.
"""
function _tan_layer_columns!(Hc::AbstractMatrix{Float64}, acc::TanAcc{W}, awsW, sp,
    xw::Vector{DW}, nl::Int, tipreds; tb0=nothing) where {W,DW}
    g = _tan_layer_reverse(awsW, sp, xw, _tan_layer_duals(acc, DW), tipreds; tb0=tb0)
    @inbounds for w in 1:nl, i in eachindex(g)
        Hc[i, w] += ForwardDiff.partials(g[i], w)
    end
    return Hc
end

"""A model with `mod`'s shape and its hybrid's factor, for a subject's own layer."""
_tan_model_like(mod::TanModel{W}) where {W} = TanModel{W}(mod.n, mod.m,
    mod.ct, mod.rows, mod.drows, TanMat{W}(mod.n, mod.n), TanMat{W}(mod.n, mod.n),
    TanMat{W}(mod.n, mod.n), TanVec{W}(mod.n), TanMat{W}(mod.n, mod.n),
    TanMat{W}(mod.m, mod.n), TanMat{W}(mod.m, mod.n), TanVec{W}(mod.m),
    TanMat{W}(mod.m, mod.m), TanVec{W}(mod.n), TanMat{W}(mod.n, mod.n), TanVec{W}(mod.n),
    Ref(false), mod.gmask, mod.na, mod.dyn, mod.aug, TanMat{W}(mod.na, mod.na),
    TanMat{W}(length(mod.dyn), length(mod.dyn)), TanMat{W}(length(mod.dyn), length(mod.dyn)),
    mod.ntd, mod.tdeye, TanMat{W}(mod.n, mod.ntd), TanMat{W}(mod.n, mod.n),
    mod.nh, mod.hyb, _tan_hvarying(mod) ? TanMat{W}(mod.nh, mod.nh) : mod.G, mod.wlog,
    mod.fixed, mod.dfix, TanVec{W}(mod.cat.nxc), mod.cat, mod.fold, mod.F,
    TanMat{W}(mod.nh, mod.nh), TanMat{W}(mod.nh, mod.nh), TanMat{W}(mod.nh, mod.nh), mod.indep)

"""
One block's subjects swept on the worker's state `L`. Where they share the
layer (`shared`), the worker's cells are filled once, the drift's factors and
any stationary moments are taken once (`_tan_block_start!`), every subject's
cotangents gather weighted in `acc` and the cells' in `bar`, and the
exponential's directions are flushed and the stationary moments reversed once
for all of them, for the caller's one reverse; otherwise each subject's layer is built into
`L.mod` and pulled back through its own layer into `Hb`, the block's columns,
and the hybrid's factor's cotangent summed in `acc`. A status code.
"""
function _tan_block!(acc::TanAcc{W}, bar::Vector, Hb::Matrix{Float64}, sw::TanSweep{W},
    mod::TanModel{W}, L, objective::CTSEMObjective, range, xw::Vector,
    nl::Int, shared::Bool, weighted::Bool=true) where {W}
    subjects, sp = objective.subject_objectives, objective.params
    weights = weighted ? objective.subject_weights : Float64[]
    R = L.rows
    _tan_acc_zero!(acc)
    if shared
        _tan_layer_values!(L.awsW, sp, xw, subjects[first(range)].tipreds)
        copyto!(R.allW, L.awsW.ekf_ws.all_params)
        fill!(R.allbar, zero(eltype(R.allbar)))
        _tan_sweep_begin!(sw, mod)
        _tan_block_start!(R, sw, mod, sp, nl) || return _TAN_INVALID
        for i in range
            wt = isempty(weights) ? 1.0 : weights[i]
            wt == 0 && continue
            st = _tan_sweep!(acc, Hb, sw, mod, R, objective, i, wt, xw, nl; shared=true)
            st == _TAN_OK || return st
        end
        _tan_flush_frechet!(acc, sw.fw, mod, sw.sT)
        _tan_block_stationary_reverse!(acc, R, sw, sp, nl)
        copyto!(bar, R.allbar)
        return _TAN_OK
    end
    fill!(Hb, 0.0)
    for i in range
        so = subjects[i]
        wt = isempty(weights) ? 1.0 : weights[i]
        wt == 0 && continue
        _tan_layer_fill!(L.mod, L.awsW, sp, xw, nl, so.tipreds, L.buf) || return _TAN_REFUSED
        st = _tan_sweep!(L.acc, Hb, sw, L.mod, R, objective, i, wt, xw, nl; buf=L.buf)
        st == _TAN_OK || return st
        L.mod.nh > 0 && _tan_comb!(acc.Gbar, ((1.0, L.acc.Gbar),), true)
    end
    return _TAN_OK
end

function _tan_hessian_columns!(H::Matrix{Float64}, objective::CTSEMObjective,
    x::Vector{Float64}, cols::Vector{Int}, progress, hybrid_mode::Int,
    ::Val{W})::Bool where {W}
    sp = objective.params
    npar = length(x)
    # The layer at the Hessian's own dual, its lanes the chunk's columns; a
    # block's factor at width 1 of the same tag, nested.
    DW = _ctsem_hessian_dual(objective)
    ForwardDiff.npartials(DW) == W || return false
    D1 = ForwardDiff.Dual{_tan_tag(DW),Float64,1}
    subjects = objective.subject_objectives
    # No subjects, no likelihood: the prior's columns.
    isempty(subjects) && return _tan_prior_columns!(H, objective, x, cols, DW)
    # Without TI predictors every subject's layer is the same, and any
    # subject's predictor row gives it; with them each subject has its own,
    # and where cells change by row each subject's cells are its own too, as
    # are the hybrid's slopes where they vary by subject.
    rows = _tan_rows_cells(sp)
    shared = !rows && isempty(sp.ti_parameter_indices) && isempty(sp.ti_tail) &&
        !sp.hybrid.varying
    nsub = length(subjects)
    nworkers = _ctsem_nchunks(nsub)
    nblocks = _ctsem_nblocks(nsub, nworkers)
    ranges = _ctsem_chunk_ranges(nsub, nblocks)
    aws0 = CTSEMAdjointWorkspace(Float64, sp, npar, 0)
    awsW = CTSEMAdjointWorkspace(DW, sp, npar, 0)
    m0 = _tan_layer_mats(aws0, sp, x, subjects[first(ranges[1])].tipreds)
    n, m, ntd = size(m0.JAx, 1), size(m0.LAM, 1), size(m0.TDE, 2)
    # The leading block of genuine dynamics and the diffusing states.
    na, dyn = aws0.affine_dim, collect(aws0.diffusion_state_indices)
    lanes(chunk) = [DW(x[i], ForwardDiff.Partials(ntuple(w -> w <= length(chunk) &&
        cols[chunk[w]] == i ? 1.0 : 0.0, Val(W)))) for i in 1:npar]
    # The deviations the filter integrates, whole (`_HYBRID_FULL`) or profiled.
    h = sp.hybrid
    nh = _hybrid_on(h) && hybrid_mode != _HYBRID_OFF ? _hybrid_cap(h) : 0
    ne = _hybrid_neff(h)
    gmask, cat = _tan_cat_masks(sp, m)
    mod = TanModel(n, m, W; ct=sp.continuous_time, rows=rows,
        drows=rows && _tan_drift_by_row(sp), gmask=gmask, na=na, dyn=dyn, ntd=ntd, hyb=h,
        nh=nh, wlog=hybrid_mode == _HYBRID_FULL ? 1.0 : 0.0, cat=cat,
        tdeye=aws0.ekf_ws.td_identity,
        indep=aws0.ekf_ws.errors_independent)
    Lb = h.block && nh > 0 ? zeros(length(h.perm), length(h.perm)) : zeros(0, 0)
    if nh > 0 && h.block
        if !_hybrid_block_factor!(Lb, h, x)
            fill!(H, NaN)
            return true
        end
    end
    # A block's factor's derivatives in its level's parameters, once: the
    # columns read them by arithmetic.
    hd = nh > 0 && h.block ? _tan_hybrid_block_derivs(h, x, D1) : nothing
    accs = [TanAcc(n, m, ntd, nh, W, cat.nxc) for _ in 1:nblocks]
    # Each block's cells' cotangents, where the layer is shared.
    bars = [zeros(DW, shared ? length(sp.mutables) : 0) for _ in 1:nblocks]
    # Each worker's own workspace and cells, and where the layer is the
    # subject's its matrices, the cotangents of one subject, and each block's
    # columns.
    layers = map(1:nworkers) do _
        awsWk = CTSEMAdjointWorkspace(DW, sp, npar, ntd)
        (awsW=awsWk, mod=shared ? mod : _tan_model_like(mod),
            acc=TanAcc(n, m, ntd, nh, W, cat.nxc), rows=TanRows(awsWk, sp, n, m, ntd, Val(W), DW),
            buf=_tan_layer_buffers(DW, awsWk, sp, npar, ntd))
    end
    Hbs = [zeros(shared ? 0 : npar, shared ? 0 : W) for _ in 1:nblocks]
    status = zeros(Int, nblocks)
    for start in 1:W:length(cols)
        chunk = start:min(start + W - 1, length(cols))
        nl = length(chunk)
        xw = lanes(chunk)
        # The matrices' tangents along the chunk's columns.
        shared && (_tan_layer_fill!(mod, awsW, sp, xw, nl, subjects[1].tipreds) ||
            return false)
        # The hybrid's factor, and its tangents along the chunk's columns.
        if nh > 0
            # Where the slopes vary, the effects' factor, each subject's `G`
            # built from it in its sweep.
            G = h.varying ? mod.F : mod.G
            fill!(G.v, 0.0)
            fill!(G.d, 0.0)
            if !h.block
                for k in 1:ne
                    g, g1, _ = _tan_hybrid_own(h, x, k)
                    G.v[k, k] = g
                    for (w, p) in enumerate(chunk)
                        cols[p] == h.psi_index[k] && (G.d[w, k, k] = g1)
                    end
                end
            else
                for c in 1:ne, f in 1:c
                    G.v[c, f] = _tan_hybrid_block_G(h, Lb, c, f)
                end
                for (w, p) in enumerate(chunk)
                    t = hd.pos[cols[p]]
                    t == 0 && continue
                    for c in 1:ne, f in 1:c
                        G.d[w, c, f] = hd.dG[c, f, t]
                    end
                end
            end
            _tan_setnz_from!(G)
        end
        # The subjects, in the gradient's blocks on its workers; each block's
        # exponential directions flushed once for all its subjects where the
        # layer is shared, once a subject where it is not.
        fill!(status, _TAN_OK)
        _ctsem_pull_blocks(nblocks, nworkers) do b, wk
            sw = _tan_sweep_scratch(n, m, ntd, nh, Val(W), na, length(dyn))
            status[b] = _tan_block!(accs[b], bars[b], Hbs[b], sw, mod, layers[wk], objective,
                ranges[b], xw, nl, shared, true)
            return nothing
        end
        any(==(_TAN_REFUSED), status) && return false
        if any(==(_TAN_INVALID), status)
            # The gradient there is an invalid point's, NaN; so is its Hessian.
            fill!(H, NaN)
            return true
        end
        tot = accs[1]
        for b in 2:nblocks
            _tan_acc_add!(tot, accs[b])
        end
        # The columns: the layer's reverse, the cotangents carrying their
        # tangents, or the subjects' own, summed; the prior; and the hybrid's
        # factor.
        Hc = view(H, :, chunk)
        fill!(Hc, 0.0)
        if shared
            for b in 2:nblocks
                bars[1] .+= bars[b]
            end
            _tan_layer_columns!(Hc, tot, awsW, sp, xw, nl, subjects[1].tipreds; tb0=bars[1])
        else
            for b in 1:nblocks
                Hc .+= view(Hbs[b], :, 1:nl)
            end
        end
        gp = zeros(DW, npar)
        _ctsem_log_prior_gradient!(gp, objective, xw)
        @inbounds for w in 1:nl, i in 1:npar
            Hc[i, w] += ForwardDiff.partials(gp[i], w)
        end
        for (w, p) in enumerate(chunk)
            # The hybrid's factor's cotangent, straight onto its raw positions
            # (`_hybrid_scatter!`): `Gbar` with its tangent along the column,
            # times G's first derivative, and `Gbar` times its second.
            nh > 0 && _tan_hybrid_layer!(H, p, w, cols[p], tot.Gbar, h, x, hd)
        end
        progress === nothing || progress(last(chunk), length(cols), "parameters")
    end
    return true
end

"""The prior's Hessian columns `cols` into `H`, its gradient at the layer's dual
`DW` a chunk of columns at a time."""
function _tan_prior_columns!(H::Matrix{Float64}, objective::CTSEMObjective,
    x::Vector{Float64}, cols::Vector{Int}, ::Type{DW}) where {DW}
    W = ForwardDiff.npartials(DW)
    npar = length(x)
    gp = zeros(DW, npar)
    for start in 1:W:length(cols)
        chunk = start:min(start + W - 1, length(cols))
        xw = [DW(x[i], ForwardDiff.Partials(ntuple(w -> w <= length(chunk) &&
            cols[chunk[w]] == i ? 1.0 : 0.0, Val(W)))) for i in 1:npar]
        fill!(gp, zero(DW))
        _ctsem_log_prior_gradient!(gp, objective, xw)
        @inbounds for (w, c) in enumerate(chunk), i in 1:npar
            H[i, c] = ForwardDiff.partials(gp[i], w)
        end
    end
    return true
end

"""
A block's factor's derivatives in its level's parameters at `x`: `dG[:, :, j]`
along `h.lparams[j]` and `d2G[:, :, j, t]` along it and `h.lparams[t]`, from
`_hybrid_block_factor!` at a dual of its own tag nested in the width-1 one
(`D1`), one pass a pair; and `pos`, each raw parameter's place in `h.lparams`,
0 for none.
"""
function _tan_hybrid_block_derivs(h::CTSEMHybrid, x::Vector{Float64},
    ::Type{D1}) where {D1}
    nh = _hybrid_neff(h)
    nl = length(h.lparams)
    k = length(h.perm)
    D2 = ForwardDiff.Dual{_HybridFactorTag,D1,1}
    pos = zeros(Int, length(x))
    for (j, i) in enumerate(h.lparams)
        pos[i] = j
    end
    dG = zeros(nh, nh, nl)
    d2G = zeros(nh, nh, nl, nl)
    vd = Vector{D2}(undef, length(x))
    Lb = zeros(D2, k, k)
    for t in 1:nl, j in t:nl
        @inbounds for i in eachindex(x)
            vd[i] = D2(D1(x[i], ForwardDiff.Partials((i == h.lparams[t] ? 1.0 : 0.0,))),
                ForwardDiff.Partials((i == h.lparams[j] ? one(D1) : zero(D1),)))
        end
        _hybrid_block_factor!(Lb, h, vd) || continue
        for c in 1:nh, f in 1:c
            dj = ForwardDiff.partials(_tan_hybrid_block_G(h, Lb, c, f), 1)
            t == 1 && (dG[c, f, j] = ForwardDiff.value(dj))
            d2 = ForwardDiff.partials(dj, 1)
            d2G[c, f, j, t] = d2
            d2G[c, f, t, j] = d2
        end
    end
    return (pos=pos, dG=dG, d2G=d2G)
end

"""
The hybrid factor's cotangent `Gbar` (summed over the subjects, with its
tangents) pushed onto its raw positions, column `p` of `H` along raw direction
`c` (its `w`-th tangent): `Gbar`'s tangent times G's first derivative, and
`Gbar` times its second along `c`; own sds in closed form, a block's from
`hd` (`_tan_hybrid_block_derivs`).
"""
function _tan_hybrid_layer!(H::Matrix{Float64}, p::Int, w::Int, c::Int,
    Gbar::TanMat, h::CTSEMHybrid, x::Vector{Float64}, hd)
    nh = _hybrid_neff(h)
    if !h.block
        @inbounds for k in 1:nh
            idx = h.psi_index[k]
            _, g1, g2 = _tan_hybrid_own(h, x, k)
            H[idx, p] += Gbar.d[w, k, k] * g1 + (c == idx ? Gbar.v[k, k] * g2 : 0.0)
        end
        return H
    end
    t = hd.pos[c]
    @inbounds for j in eachindex(h.lparams)
        acc = 0.0
        for cc in 1:nh, f in 1:cc
            acc += Gbar.d[w, cc, f] * hd.dG[cc, f, j]
            t == 0 || (acc += Gbar.v[cc, f] * hd.d2G[cc, f, j, t])
        end
        H[h.lparams[j], p] += acc
    end
    return H
end
