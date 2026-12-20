# The sweep, for every model (`_tan_sweep!`): the matrices' algebra by hand,
# with tangents, and whatever the model evaluates as cells on the way the
# engine's own code at the Hessian's dual, each lane a column. Cells that read
# the state, a TD predictor or the time the filter evaluates by row in three
# groups -- before each prediction substep, before a row's TD impulse, before
# its update (`_record_group!`): forward by
# `apply_complex_transforms_at_indices!` on the subject's cells, back by
# `_reverse_group!` on their cotangents. A group's evaluation refreshes the
# model's matrices from the cells and keeps a copy, which each reverse step that
# read them restores; a group's reverse first moves the matrices' cotangents
# onto the cells, through the covariance constructions at the cells of the
# stretch it began, then pulls them through its transforms. Stationary initial
# conditions, of every kind, run so too.

"""
The model's matrices as a group left them, and its covariances' cells; which
matrices the group wrote (`mask`, `_TAN_M_*`), and the drift's version
(`dv`): one count a sweep, raised where a step wrote JAx or the diffusion, so
that steps of one version share the drift's factors and the exponential's
directions.
"""
struct TanSnap{W,DW}
    JAx::TanMat{W}; DRIFT::TanMat{W}; DmJ::TanMat{W}; CINT::TanVec{W}; Qc::TanMat{W}
    LAMBDA::TanMat{W}; Jy::TanMat{W}; MM::TanVec{W}; R::TanMat{W}
    TDE::TanMat{W}; Jtd::TanMat{W}
    mc::TanVec{W}; momon::Base.RefValue{Bool}
    rawD::Matrix{DW}; rawR::Matrix{DW}
    XC::TanVec{W}
    mask::Base.RefValue{UInt16}
    dv::Base.RefValue{Int}
end
TanSnap{W,DW}(n::Int, m::Int, ntd::Int, nxc::Int) where {W,DW} = TanSnap{W,DW}(TanMat{W}(n, n),
    TanMat{W}(n, n), TanMat{W}(n, n), TanVec{W}(n), TanMat{W}(n, n), TanMat{W}(m, n),
    TanMat{W}(m, n), TanVec{W}(m), TanMat{W}(m, m), TanMat{W}(n, ntd), TanMat{W}(n, n),
    TanVec{W}(n), Ref(false), zeros(DW, n, n), zeros(DW, m, m), TanVec{W}(nxc),
    Ref(_TAN_M_ALL), Ref(0))

function _tan_snap_save!(s::TanSnap, mod::TanModel, allW::AbstractVector, sp)
    _tan_copy!(s.JAx, mod.JAx); _tan_copy!(s.DRIFT, mod.DRIFT); _tan_copy!(s.DmJ, mod.DmJ)
    _tan_copy!(s.CINT, mod.CINT); _tan_copy!(s.Qc, mod.Qc)
    _tan_copy!(s.LAMBDA, mod.LAMBDA); _tan_copy!(s.Jy, mod.Jy); _tan_copy!(s.MM, mod.MM)
    _tan_copy!(s.R, mod.R); _tan_copy!(s.TDE, mod.TDE); _tan_copy!(s.Jtd, mod.Jtd)
    _tan_copy!(s.mc, mod.mc); s.momon[] = mod.momon[]; _tan_copy!(s.XC, mod.XC)
    return _tan_snap_cells!(s, allW, sp)
end

"""The covariances' cells of `allW` into the snapshot, which its flush pulls
the covariances' cotangents back at; all a model with no cell by row keeps."""
function _tan_snap_cells!(s::TanSnap, allW::AbstractVector, sp)
    pars = CTSEMPars(allW, sp.parameter_axis)
    n, m = size(s.rawD, 1), size(s.rawR, 1)
    s.rawD .= view(pars.DIFFUSION, 1:n, 1:n)
    s.rawR .= view(pars.MANIFESTVAR, 1:m, 1:m)
    return s
end

function _tan_snap_load!(mod::TanModel, s::TanSnap)
    _tan_copy!(mod.JAx, s.JAx); _tan_copy!(mod.DRIFT, s.DRIFT); _tan_copy!(mod.DmJ, s.DmJ)
    _tan_copy!(mod.CINT, s.CINT); _tan_copy!(mod.Qc, s.Qc)
    _tan_copy!(mod.LAMBDA, s.LAMBDA); _tan_copy!(mod.Jy, s.Jy); _tan_copy!(mod.MM, s.MM)
    _tan_copy!(mod.R, s.R); _tan_copy!(mod.TDE, s.TDE); _tan_copy!(mod.Jtd, s.Jtd)
    _tan_copy!(mod.mc, s.mc); mod.momon[] = s.momon[]; _tan_copy!(mod.XC, s.XC)
    _tan_aug_refresh!(mod)
    return mod
end

"""
One step of an iterated update (`_ekf_iterated_rows!`), with tangents: from
the prior mean `xp` and covariance `P`, the measurement linearised at the
iterate `xl` -- loading `H` (Jy's observed rows), intercept `c`, `R` the
observed block of the covariance the prior evaluated -- and its update's mean.
"""
mutable struct TanRelinRec{W}
    o::Vector{Int}
    xp::TanVec{W}; P::TanMat{W}
    H::TanMat{W}; Lam::TanMat{W}; c::TanVec{W}; xl::TanVec{W}; R::TanMat{W}
    y::TanVec{W}
    first::Bool
    alpha::Float64
end
TanRelinRec(n::Int, mo::Int, ::Val{W}) where {W} = TanRelinRec{W}(Int[], TanVec{W}(n),
    TanMat{W}(n, n), TanMat{W}(mo, n), TanMat{W}(mo, n), TanVec{W}(mo), TanVec{W}(n),
    TanMat{W}(mo, mo), TanVec{W}(mo), true, 1.0)

"""
A worker's state for the sweep's cells: its workspace at the Hessian's dual
(whose tape holds the group and stationary records), the subject's cells and
their cotangents (`sbar` a step's own, weighted into them), the state and its
cotangent as duals, the snapshots, the layer's own (`base`), and the
forward's program: `(kind, index, snapshot)`,
kind 1 a group (its tape slot), 2 a prediction substep, 3 a TD impulse, 4 an
update (the row), 5 a step of an iterated update, 6 a moment-matched step's
cubature, 7 a row's categorical observations (the row), 8 and 10 the
stationary moments or elements, each with the snapshot it read, 9 the block's
stationary moments (`_tan_block_start!`).
"""
mutable struct TanRows{W,DW,A,M}
    awsW::A
    allW::Vector{DW}
    allbar::Vector{DW}
    sbar::Vector{DW}
    xW::Vector{DW}
    xbarW::Vector{DW}
    snaps::Vector{TanSnap{W,DW}}
    base::TanSnap{W,DW}
    prog::Vector{NTuple{3,Int}}
    ng::Int
    # An iterated update's steps (kind 5), the row's measurement covariance as
    # its prior evaluated it, which its steps keep, and the prior mean's
    # cotangent the reverse carries beside the iterates'.
    relins::Vector{TanRelinRec{W}}
    nrl::Int
    Rrow::TanSnap{W,DW}
    xpbar::TanVec{W}
    xn::TanVec{W}
    # A moment-matched step's covariance and cotangents as duals, and its mean
    # correction's cotangent, from its prediction's reverse (`affbar`).
    PW::Matrix{DW}
    PbarW::Matrix{DW}
    cbar::TanVec{W}
    # A jet sweep's chunk: its lanes sit at `lane0 + 1` on of the engine's jets.
    lane0::Int
    # The matrices a group's cells give, and the matrices' cotangents as duals
    # for a flush (`_tan_mats_alloc`): reused, where each row's or flush's own
    # were most of what a sweep allocated.
    mats::M
    C::M
    t0::Matrix{DW}      # a flush's initial covariance scratch (`_tan_bar_of!`)
    # What each group (predict, TD, update) writes (`_tan_layer_mask`), and
    # the drift's version count (`TanSnap.dv`).
    gmasks::NTuple{3,UInt16}
    dvn::Int
    # A block's stationary moments where its subjects share the layer
    # (`_tan_block_start!`): their kind (0 none, else the program's 8 or 10),
    # their tape slot, the moments, and the subjects' cotangents of them,
    # weighted, for the block's one reverse.
    bkind::Int
    bslot::Int
    x0::TanVec{W}
    P0::TanMat{W}
    x0bar::TanVec{W}
    P0bar::TanMat{W}
    # The hybrid's slopes where they vary by subject (`_tan_hybrid_slopes!`) at
    # the engine's element type: the slopes and the cells at the subject
    # values, a copy of those values and the cells as scratch, and the reverse's
    # slopes' cotangent, the values' and the cells' cotangents and the raw
    # values' (`_tan_hybrid_slope_reverse!`).
    hJ::Matrix{DW}
    hjb::Vector{DW}
    hsv::Vector{DW}
    hap::Vector{DW}
    hJbar::Matrix{DW}
    hsvbar::Vector{DW}
    hapbar::Vector{DW}
    hvb::Vector{DW}
end
function TanRows(awsW, sp, n::Int, m::Int, ntd::Int, ::Val{W}, ::Type{DW}) where {W,DW}
    nall = length(sp.mutables)
    nxc = _tan_cat_ncells(sp)
    mats = _tan_mats_alloc(DW, n, m, ntd, nxc)
    return TanRows{W,DW,typeof(awsW),typeof(mats)}(awsW, zeros(DW, nall), zeros(DW, nall),
        zeros(DW, nall), zeros(DW, n), zeros(DW, n), TanSnap{W,DW}[], TanSnap{W,DW}(n, m, ntd, nxc),
        NTuple{3,Int}[], 0, TanRelinRec{W}[], 0, TanSnap{W,DW}(n, m, ntd, nxc), TanVec{W}(n),
        TanVec{W}(n), zeros(DW, n, n), zeros(DW, n, n), TanVec{W}(n),
        0, mats, _tan_mats_alloc(DW, n, m, ntd, nxc),
        zeros(DW, n, n), (_tan_layer_mask(sp, awsW.predict_indices),
            _tan_layer_mask(sp, awsW.td_indices), _tan_layer_mask(sp, awsW.update_indices)),
        0, 0, 0, TanVec{W}(n), TanMat{W}(n, n), TanVec{W}(n), TanMat{W}(n, n),
        zeros(DW, 0, 0), DW[], DW[], DW[], zeros(DW, 0, 0), DW[], DW[], DW[])
end

"""
Each subject's hybrid factor where the slopes vary (`CTSEMHybrid`'s
`varying`): the slopes at its subject values `sv` (`_hybrid_slopes!`, at the
engine's element type, so with the lanes' tangents) into `mod.J`, and
`G = J F`.
"""
function _tan_hybrid_slopes!(mod::TanModel{W}, R::TanRows{W,DW}, sp, sv::AbstractVector,
    nl::Int) where {W,DW}
    h = mod.hyb
    nc = mod.nh
    size(R.hJ) == (nc, nc) || (R.hJ = zeros(DW, nc, nc))
    length(R.hjb) == nc || (R.hjb = zeros(DW, nc))
    length(R.hsv) == length(sv) || (R.hsv = zeros(DW, length(sv)))
    length(R.hap) == length(sp.mutables) || (R.hap = zeros(DW, length(sp.mutables)))
    fill!(R.hJ, zero(DW))
    _hybrid_slopes!(R.hJ, R.hjb, R.hsv, R.hap, h, sv, sp)
    _tan_rows_from!(mod.J, R.hJ, nl, R)
    _tan_mul!(mod.G, mod.J, mod.F)
    return nothing
end

"""
The closing's cotangent `Gbar` split where `G = J F` (`_tan_hybrid_slopes!`):
the effects' factor's, `Fbar = J' Gbar`, and the slopes', `Jbar = Gbar F'`.
"""
function _tan_hybrid_split!(mod::TanModel, Gbar::TanMat)
    _tan_mulTN!(mod.Fbar, mod.J, Gbar)
    _tan_mulNT!(mod.Jbar, Gbar, mod.F)
    return nothing
end

"""
The slopes' cotangent (`mod.Jbar`) back through the items' cells onto the raw
values' cotangent `vb`, times `kw`: at the subject values the slopes were
taken at (`R.hsv`), then through the TI effects (`_ctsem_ti_pullback!`).
"""
function _tan_hybrid_slope_reverse!(vb::AbstractVector, mod::TanModel{W},
    R::TanRows{W,DW}, sp, awsW, tipreds, xw::AbstractVector, kw::Float64) where {W,DW}
    h = mod.hyb
    nc = mod.nh
    size(R.hJbar) == (nc, nc) || (R.hJbar = zeros(DW, nc, nc))
    _tan_rows_to!(R.hJbar, mod.Jbar, R)
    nsv = length(R.hsv)
    length(R.hsvbar) == nsv || (R.hsvbar = zeros(DW, nsv))
    fill!(R.hsvbar, zero(DW))
    length(R.hapbar) == length(sp.mutables) ||
        (R.hapbar = zeros(DW, length(sp.mutables)))
    fill!(R.hapbar, zero(DW))
    _hybrid_slope_cells_pullback!(R.hsvbar, R.hapbar, R.hsv, R.hJbar,
        1:_hybrid_items(h), _hybrid_items(h), h, sp, awsW.regular_supports,
        awsW.regular_dual_scratch) || return vb
    length(R.hvb) == length(vb) || (R.hvb = zeros(DW, length(vb)))
    fill!(R.hvb, zero(DW))
    _ctsem_ti_pullback!(R.hvb, R.hsvbar, sp, tipreds, xw)
    @inbounds for j in eachindex(vb)
        vb[j] += kw * R.hvb[j]
    end
    return vb
end

"""`out` the duals of `X`'s values and tangents, lane `w` its `w`-th."""
function _tan_to_duals!(out::AbstractArray{DW}, X::Union{TanMat{W},TanVec{W}}) where {W,DW}
    @inbounds for idx in eachindex(X.v)
        o = W * (idx - 1)
        out[idx] = DW(X.v[idx], ForwardDiff.Partials(ntuple(w -> X.d[o + w], Val(W))))
    end
    return out
end

"""
The sweep's conversions to and from the engine's element type `DW`: a dual's
partials are the lanes; a jet's (`CTSEMTraceJet`) first parts `R.lane0 + 1` on
are, beside its second parts, the chunk of a jet sweep (`_tan_jet_member!`).
"""
@inline _tan_rows_to!(out::AbstractArray, X, R::TanRows) = _tan_to_duals!(out, X)
@inline _tan_rows_to!(out::AbstractArray{CTSEMTraceJet{JW}}, X,
    R::TanRows{W,CTSEMTraceJet{JW}}) where {W,JW} = _tan_to_jets!(out, X, R.lane0)
@inline _tan_rows_from!(X, D::AbstractArray, nl::Int, R::TanRows) = _tan_lanes!(X, D, nl)
@inline _tan_rows_from!(X, D::AbstractArray{CTSEMTraceJet{JW}}, nl::Int,
    R::TanRows{W,CTSEMTraceJet{JW}}) where {W,JW} = _tan_jet_lanes!(X, D, R.lane0, nl, true)
@inline _tan_rows_add!(X, D::AbstractArray, nl::Int, R::TanRows) = _tan_add_lanes!(X, D, nl)
@inline _tan_rows_add!(X, D::AbstractArray{CTSEMTraceJet{JW}}, nl::Int,
    R::TanRows{W,CTSEMTraceJet{JW}}) where {W,JW} = _tan_add_jet_lanes!(X, D, R.lane0, nl)

"""The jets `out` from `X`: its values, its tangents as first parts `lane0 + 1`
on (those past the jet's width dropped, zero there), its second parts."""
function _tan_to_jets!(out::AbstractArray{CTSEMTraceJet{JW}},
    X::Union{TanMat{W},TanVec{W}}, lane0::Int) where {W,JW}
    son = _tan_snz(X)
    @inbounds for idx in eachindex(X.v)
        o = W * (idx - 1)
        d = ntuple(j -> lane0 < j <= lane0 + W ? X.d[o + j - lane0] : 0.0, Val(JW))
        out[idx] = CTSEMTraceJet{JW}(X.v[idx], d, son ? X.s[idx] : 0.0)
    end
    return out
end

"""`X += D`, the jets' values, their first parts `lane0 + 1` on as `nl`
tangents, and their second parts."""
function _tan_add_jet_lanes!(X::Union{TanMat{W},TanVec{W}},
    D::AbstractArray{CTSEMTraceJet{JW}}, lane0::Int, nl::Int) where {W,JW}
    @inbounds for i in eachindex(D)
        di = D[i]
        X.v[i] += di.v
        for w in 1:nl
            p = di.d[lane0 + w]
            iszero(p) && continue
            X.nz[] = true
            X.d[w + W * (i - 1)] += p
        end
        if !iszero(di.s)
            if !_tan_snz(X)
                fill!(X.s, 0.0)
                X.snz[] = true
            end
            X.s[i] += di.s
        end
    end
    return X
end

"""`X += D`, the duals' values and their first `nl` lanes as tangents."""
function _tan_add_lanes!(X::Union{TanMat{W},TanVec{W}}, D::AbstractArray, nl::Int) where {W}
    @inbounds for i in eachindex(D)
        X.v[i] += ForwardDiff.value(D[i])
        p = ForwardDiff.partials(D[i])
        for w in 1:nl
            iszero(p[w]) && continue
            # Zero tangents are stored zero, so marking them live needs no fill.
            X.nz[] = true
            X.d[w + W * (i - 1)] += p[w]
        end
    end
    return X
end

"""
The model's matrices in `mask` (`_TAN_M_*`) from the subject's cells
`R.allW` as the filter builds them, their lanes the tangents, and `DmJ`.
"""
function _tan_rows_refresh!(mod::TanModel{W}, R::TanRows, sp, nl::Int,
    mask::UInt16=_TAN_M_ALL) where {W}
    mw = _tan_mats_of!(R.mats, R.awsW, sp, R.allW, mask)
    _tan_each_layer((X, M) -> _tan_rows_from!(X, M, nl, R), mod, mw, mask)
    (mask & (_TAN_M_DRIFT | _TAN_M_JAX)) != 0 &&
        _tan_comb!(mod.DmJ, ((1.0, mod.DRIFT), (-1.0, mod.JAx)))
    (mask & (_TAN_M_JAX | _TAN_M_QC)) != 0 && _tan_aug_refresh!(mod)
    return mod
end

"""
Group `g`'s cells at the state `x` (a context as the filter's for row `t`,
`time`, `dt`): recorded on the workspace's tape, applied to the cells, the
model refreshed and kept. Returns the snapshot the model now holds, `snap`
where the group is empty -- decided before the call, which most rows of most
models make three times for nothing.
"""
@inline function _tan_rows_group!(R::TanRows{W,DW}, g::Int, x::TanVec{W},
    mod::TanModel{W}, sw::TanSweep{W}, sp, so, subject::Int, t::Int, time::Float64,
    dt::Float64, snap::Int, nl::Int, keepR::Bool=false) where {W,DW}
    awsW = R.awsW
    indices = g == 1 ? awsW.predict_indices : g == 2 ? awsW.td_indices : awsW.update_indices
    isempty(indices) && return snap
    return _tan_rows_group_eval!(R, g, indices, x, mod, sw, sp, so, subject, t, time, dt,
        nl, keepR)
end

function _tan_rows_group_eval!(R::TanRows{W,DW}, g::Int, indices::Vector{Int},
    x::TanVec{W}, mod::TanModel{W}, sw::TanSweep{W}, sp, so, subject::Int, t::Int,
    time::Float64, dt::Float64, nl::Int, keepR::Bool) where {W,DW}
    awsW = R.awsW
    _tan_rows_to!(R.xW, x, R)
    pars = CTSEMPars(R.allW, sp.parameter_axis)
    ctx = CTSEMRowContext(R.xW, pars, view(so.tdpreds, :, t),
        _tan_tipreds(awsW.tipreds, so.tipreds), time, dt,
        subject, t)
    slot = _record_group_slot!(awsW.tape, g, indices, R.allW, ctx)
    # One call per group: the three transform collections are different types.
    if g == 1
        apply_complex_transforms_at_indices!(R.allW, indices, sp.predict_transforms, ctx)
    elseif g == 2
        apply_complex_transforms_at_indices!(R.allW, indices, sp.td_transforms, ctx)
    else
        apply_complex_transforms_at_indices!(R.allW, indices, sp.update_transforms, ctx)
    end
    # Only what the group writes: an iterated update's steps keep the
    # measurement covariance its prior evaluated (`_ekf_iterated_rows!`), so
    # theirs flushes it too, as that prior's.
    mask = R.gmasks[g] | (keepR ? _TAN_M_R : 0x0000)
    _tan_rows_refresh!(mod, R, sp, nl, mask)
    mod.momon[] = false
    keepR && _tan_copy!(mod.R, R.Rrow.R)
    # The drift's factors for the predictions that read it, where it moved.
    drift = (mask & (_TAN_M_JAX | _TAN_M_QC)) != 0
    drift && (R.dvn += 1)
    g == 1 && drift && _tan_sweep_begin!(sw, mod)
    R.ng += 1
    R.ng > length(R.snaps) &&
        push!(R.snaps, TanSnap{W,DW}(sw.n, sw.m, mod.ntd, length(mod.XC.v)))
    sn = R.snaps[R.ng]
    _tan_snap_save!(sn, mod, R.allW, sp)
    keepR && (sn.rawR .= R.Rrow.rawR)
    sn.mask[] = mask
    sn.dv[] = R.dvn
    push!(R.prog, (1, slot, R.ng))
    return R.ng
end

"""
The prediction substep's dynamics moment-matched (`_ekf_moment_cells!`), run as
the engine's own at the Hessian's dual on the subject's cells, after the
predict group at the mean: the cubature's points from `x` and the incoming
covariance `P`, each point's group recorded on the workspace's tape, the
averaged cells written and the mean correction into `mod.mc`; the model
refreshed and kept. Returns the snapshot, `snap` where the covariance does
not factor and the step stays the EKF's.
"""
function _tan_rows_moment!(R::TanRows{W,DW}, x::TanVec{W}, P::TanMat{W}, mod::TanModel{W},
    sw::TanSweep{W}, sp, so, subject::Int, t::Int, time::Float64, dt::Float64,
    snap::Int, nl::Int) where {W,DW}
    awsW = R.awsW
    ws = awsW.ekf_ws
    _tan_rows_to!(ws.state, x, R)
    _tan_rows_to!(R.PW, P, R)
    pars = CTSEMPars(R.allW, sp.parameter_axis)
    ctx = CTSEMRowContext(ws.state, pars, view(so.tdpreds, :, t),
        _tan_tipreds(awsW.tipreds, so.tipreds), time, dt, subject, t)
    _ekf_moment_cells!(ws, pars, sp, R.allW, ctx, awsW.tape, R.PW) || return snap
    _tan_rows_refresh!(mod, R, sp, nl)
    _tan_rows_from!(mod.mc, view(ws.moment_c, 1:sw.n), nl, R)
    mod.momon[] = true
    _tan_sweep_begin!(sw, mod)
    R.dvn += 1
    R.ng += 1
    R.ng > length(R.snaps) &&
        push!(R.snaps, TanSnap{W,DW}(sw.n, sw.m, mod.ntd, length(mod.XC.v)))
    sn = R.snaps[R.ng]
    _tan_snap_save!(sn, mod, R.allW, sp)
    sn.mask[] = _TAN_M_ALL
    sn.dv[] = R.dvn
    push!(R.prog, (6, awsW.tape.nmoments, R.ng))
    return R.ng
end

"""
The first row's stationary moments (`_ctsem_stationary!`) or stationary
elements (`_ctsem_stationary_elements_mean!`, `_cov!`), the engine's own at the
Hessian's dual on the worker's workspace: the initial state and covariance in
as duals and back, the record on the workspace's tape (program kind 8 or 10).
With `meanonly` the means alone (`_ctsem_stationary_start_mean!`), the first
step of a start whose noise reads a solved mean, `P` left as it was. `false`
where they do not exist.
"""
function _tan_rows_stationary!(x::TanVec{W}, P::TanMat{W}, R::TanRows{W,DW},
    sw::TanSweep{W}, sp, snap::Int, nl::Int, elements::Bool,
    meanonly::Bool=false) where {W,DW}
    awsW = R.awsW
    ws = awsW.ekf_ws
    n = sw.n
    _tan_rows_to!(ws.state, x, R)
    pars = CTSEMPars(R.allW, sp.parameter_axis)
    if meanonly
        _ctsem_stationary_start_mean!(ws.state, ws, pars, sp) || return false
        elements ? _record_stationary_elements!(awsW.tape, ws, pars, true) :
            _record_stationary!(awsW.tape, ws, pars, true)
        _tan_rows_from!(x, view(ws.state, 1:n), nl, R)
        push!(R.prog, (elements ? 10 : 8, awsW.tape.nstationaries, snap))
        return true
    end
    _tan_rows_to!(ws.P_predict.data, P, R)
    if elements
        se = sp.stationary_elements
        (_ctsem_stationary_elements_mean!(ws.state, ws, pars, se) &&
            _ctsem_stationary_elements_cov!(ws.P_predict.data, ws, pars, se)) || return false
        _record_stationary_elements!(awsW.tape, ws, pars)
    else
        _ctsem_stationary!(ws.P_predict.data, ws.state, ws, pars) || return false
        _record_stationary!(awsW.tape, ws, pars)
    end
    _tan_rows_from!(x, view(ws.state, 1:n), nl, R)
    _tan_rows_from!(P, ws.P_predict.data, nl, R)
    push!(R.prog, (elements ? 10 : 8, awsW.tape.nstationaries, snap))
    return true
end

"""
The stationary moments of a block whose subjects share the layer, taken once
before their sweeps (`shared`), which start from them: `R.x0`, `R.P0` from
the layer's cells in `R.allW`, recorded on the workspace's tape for the
block's one reverse (`_tan_block_stationary_reverse!`), their cotangents
emptied. Every subject's would be the same, and taken per subject they cost a
three-latent stationary model's Hessian 4 per cent (dev3). None where the model has no stationary
start, or folds initial means beside one (R folds none there), or where the
moments do not exist (`false`; each subject's sweep then finds that itself).
"""
function _tan_block_start!(R::TanRows{W}, sw::TanSweep{W}, mod::TanModel{W}, sp,
    nl::Int) where {W}
    elements = _stationary_elements_on(sp.stationary_elements)
    R.bkind = mod.fold ? 0 : elements ? 10 : sp.stationary ? 8 : 0
    R.bkind == 0 && return true
    _tan_copy!(R.x0, mod.T0M)
    _tan_copy!(R.P0, mod.T0V)
    _tan_zero!(R.x0bar)
    _tan_zero!(R.P0bar)
    R.awsW.tape.nstationaries = 0
    empty!(R.prog)
    if !_tan_rows_stationary!(R.x0, R.P0, R, sw, sp, 0, nl, elements)
        R.bkind = 0
        return false
    end
    R.bslot = R.awsW.tape.nstationaries
    return true
end

"""
The block's stationary moments' reverse (`_tan_block_start!`), once, from the
cotangents its subjects gathered with their weights in: the cells' onto
`R.allbar`, the diffusion covariance's onto `acc.Qc`, the initial moments'
onto `acc.T0M` and `acc.T0V`.
"""
function _tan_block_stationary_reverse!(acc::TanAcc{W}, R::TanRows{W}, sw::TanSweep{W},
    sp, nl::Int) where {W}
    R.bkind == 0 && return acc
    awsW = R.awsW
    _tan_rows_to!(R.xbarW, R.x0bar, R)
    _tan_rows_to!(R.PbarW, R.P0bar, R)
    tc = CTSEMPars(R.allbar, sp.parameter_axis)
    srec = awsW.tape.stationaries[R.bslot]
    if R.bkind == 8
        _reverse_stationary!(R.xbarW, R.PbarW, tc, srec, awsW.diffusion_state_indices,
            sw.n, awsW)
    else
        _reverse_stationary_elements!(R.xbarW, R.PbarW, tc, srec,
            awsW.diffusion_state_indices, sw.n, awsW, sp.stationary_elements)
    end
    _tan_take_diffusion!(acc.Qc, awsW, 1.0, nl, R)
    _tan_rows_from!(R.x0bar, R.xbarW, nl, R)
    _tan_rows_from!(R.P0bar, R.PbarW, nl, R)
    _tan_lincomb!(acc.T0M, true, acc.T0M, 1.0, R.x0bar)
    _tan_sym!(sw.rv.Ps, R.P0bar)
    _tan_comb!(acc.T0V, ((1.0, sw.rv.Ps),), true)
    return acc
end

"""
The cotangents in `acc` of the matrices in `mask` (`_TAN_M_*`) moved onto
the cells' (`R.allbar`), the covariances through their constructions at `s`'s
cells (T0VAR's at the subject's own, which no group writes), and emptied. A
group's flush moves what it wrote: the other matrices' cotangents keep
gathering until the walk reaches the cells that made them -- an earlier
group's, or the layer's -- whose covariances' cells they are pulled back at.
The exponential's queue must be empty where JAx is moved.
"""
function _tan_rows_flush!(R::TanRows{W,DW}, acc::TanAcc{W}, sp, s::TanSnap,
    mask::UInt16=_TAN_M_ALL) where {W,DW}
    _tan_each_layer((X, D) -> _tan_rows_to!(D, X, R), acc, R.C, mask)
    _tan_bar_of!(R.allbar, R.awsW, sp, R.C, s.rawD, s.rawR, R.allW, R.t0, mask)
    _tan_acc_zero!(acc, mask)
    return R
end

"""
One subject, `i` of `objective`, weight `w`: the sweep in the filter's order,
with whatever steps the model has -- groups of cells evaluated by row, an
iterated update, a moment-matched prediction, stationary initial conditions,
each the engine's own code at the Hessian's dual -- then the reverse walk,
restoring each step's matrices, each group's reverse moving the cotangents onto
the cells and through it. `R.allW` holds the subject's cells
(`_tan_layer_fill!` at `xw`, on `R.awsW`), `mod` its matrices.

Where no cell is evaluated by row (`!mod.rows`) nothing sends a cotangent back
into the state's through a cell, so the kernels weight theirs by `w` as they
add them. A subject that shares its layer with its block (`shared`, no cell by
row) then leaves them there, and the stationary moments' cells' in `R.allbar`,
for the block's one reverse (`_tan_block!`): the drift's factors are the
block's (`_tan_sweep_begin!`), and its exponential's directions and series
cotangents are flushed once for all its subjects. Otherwise the walk runs
unweighted where a group's pullback sends the cells' cotangents into the
state's, and the subject's cotangents go back through its own layer to the
raw parameters, `w` times lane `l` into `Hb[:, l]`, its gradient into `g0` and
a jet's second parts into `gS` where given, `buf` (`_tan_layer_buffers`) on
the subject values the fill left. The hybrid factor's cotangent, times `w`, is
added to `acc.Gbar`. `forward` stops before the reverse, each row's log
likelihood kept; `rec` records each row's moments (`TanTraceRecorder`,
`TanGNRecorder`).
"""
function _tan_sweep!(acc::TanAcc{W}, Hb::Matrix{Float64}, sw::TanSweep{W},
    mod::TanModel{W}, R::TanRows{W,DW}, objective::CTSEMObjective, i::Int, w::Float64,
    xw::Vector, nl::Int; forward::Bool=false, g0=nothing, gS=nothing,
    rec=nothing, shared::Bool=false, buf=nothing) where {W,DW}
    sp = objective.params
    so = objective.subject_objectives[i]
    awsW = R.awsW
    n, fw, rv = sw.n, sw.fw, sw.rv
    times, Y, TD, rule = so.timesteps, so.data, so.tdpreds, so.max_timestep
    T = length(times)
    rows = mod.rows
    shared && rows && throw(ArgumentError("a subject whose cells change by row has a layer of its own"))
    # The kernels' weight: the subject's where nothing sends a cotangent back
    # into the state's, else 1 and the subject weighted at the end.
    kw = rows ? 1.0 : w
    shared || copyto!(R.allW, awsW.ekf_ws.all_params)
    shared || fill!(R.allbar, zero(DW))
    _ctsem_tipred_fill!(awsW.tipreds, so.tipreds, xw)
    _ctsem_tipred_bar_reset!(awsW, so.tipreds, _ctsem_tipred_length(so.tipreds))
    awsW.tape.ngroups = 0
    awsW.tape.nmoments = 0
    awsW.tape.nbinaries = 0
    awsW.tape.nstationaries = 0
    awsW.tape.nmixtures = 0
    # A mixture row's components record updates, measurement covariances and
    # relinearisations through the engine's own steps; counted from zero at
    # each subject, as the gradient's reset counts them, or each pushed a new
    # record and the tape grew by every component of every row.
    awsW.tape.nupdates = 0
    awsW.tape.nthetas = 0
    awsW.tape.nrelins = 0
    awsW.tape.nmixchecks = 0
    awsW.tape.ndrawns = 0
    awsW.tape.ndshifts = 0
    # The records the engine's own steps push their program entries to; this
    # sweep keeps its own program.
    empty!(awsW.tape.program)
    empty!(R.prog)
    R.ng = 0
    R.dvn = 0
    if rows
        mod.momon[] = false
        _tan_snap_save!(R.base, mod, R.allW, sp)
        R.base.mask[] = _TAN_M_ALL
        R.base.dv[] = 0
    else
        # Nothing changes the model: its covariances' cells for the flush.
        _tan_snap_cells!(R.base, R.allW, sp)
    end
    shared || _tan_acc_zero!(acc)
    x, P = sw.x, sw.P
    fill!(sw.ll, 0.0)
    fill!(sw.llprev, 0.0)
    hs = sw.hs
    shared || _tan_sweep_begin!(sw, mod)
    snap = 0
    _tan_copy!(x, mod.T0M)
    _tan_copy!(P, mod.T0V)
    # Initial means folded into the first state (`_hybrid_fold!`); R folds
    # none where the first state is stationary.
    mod.fold && _tan_fold_start!(P, hs.C, mod)
    _tan_hcols(mod) && _tan_hybrid_start!(hs, mod.hyb)
    # Each subject's factor where the slopes vary by subject.
    _tan_hvarying(mod) && _tan_hybrid_slopes!(mod, R, sp, awsW.ekf_ws.subject_values, nl)
    elements = _stationary_elements_on(sp.stationary_elements)
    if shared && R.bkind != 0
        # The block's stationary moments, taken once for the subjects that
        # share its layer (`_tan_block_start!`).
        _tan_copy!(x, R.x0)
        _tan_copy!(P, R.P0)
        push!(R.prog, (9, 0, snap))
    elseif sp.stationary || elements
        # The predict group once ahead of the stationary moments, which read
        # what it writes (the filter's first row), then the moments as the
        # engine's own at the Hessian's dual. Where its noise reads a solved
        # mean, the mean first and the group again at it (`reevaluate`).
        if sp.stationary_elements.reevaluate
            snap = _tan_rows_group!(R, 1, x, mod, sw, sp, so, i, 1, times[1], 0.0, snap, nl)
            _tan_rows_stationary!(x, P, R, sw, sp, snap, nl, elements, true) ||
                return _TAN_INVALID
        end
        snap = _tan_rows_group!(R, 1, x, mod, sw, sp, so, i, 1, times[1], 0.0, snap, nl)
        _tan_rows_stationary!(x, P, R, sw, sp, snap, nl, elements) || return _TAN_INVALID
    end
    npred = 0
    R.nrl = 0
    relin = awsW.ekf_ws.relinearise && _CTSEM_RELINEARISE[]
    moment = awsW.ekf_ws.moment && _CTSEM_MOMENT_PREDICT[]
    # The filter's midpoint step where a Jacobian reads the state, on its
    # conditions (`_ekf_midpoint_substep!`).
    midpoint = awsW.ekf_ws.midpoint && _CTSEM_MIDPOINT[] && mod.ct && mod.nh == 0
    cat = !isempty(mod.gmask)
    # Rows whose items have a non-mean cell reading a state, as the filter
    # takes them (`_ekf_mixture_row`; none beside the hybrid's columns).
    mixture = _mixture_possible(awsW.ekf_ws) && !_tan_hcols(mod)
    # Rows run once per drawn value, likewise (`_drawn_row!`).
    drawn = _drawn_possible(awsW.ekf_ws)
    for t in 1:T
        if t == 1
            # The predict group once at the first row, with no prediction.
            snap = _tan_rows_group!(R, 1, x, mod, sw, sp, so, i, 1, times[1], 0.0, snap, nl)
        else
            dtrow = times[t] - times[t - 1]
            k = _ctsem_substeps(dtrow, rule, t)
            h = dtrow / k
            for s in 1:k
                if midpoint
                    # The first stage over half the substep from its start,
                    # then the group and moments at the midpoint and the step
                    # from the start about them; the start's cotangents,
                    # set aside by the second stage's reverse, return at the
                    # entry before both (kind 11).
                    t0 = times[t - 1] + (s - 1) * h
                    push!(R.prog, (11, 0, snap))
                    snap = _tan_rows_group!(R, 1, x, mod, sw, sp, so, i, t, t0, h, snap, nl)
                    moment && (snap = _tan_rows_moment!(R, x, P, mod, sw, sp, so, i, t,
                        t0, h, snap, nl))
                    _tan_copy!(sw.mid0, x)
                    _tan_copy!(sw.midP0, P)
                    npred += 1
                    npred > length(sw.preds) && push!(sw.preds, TanPredRec(n, sw.nh, W))
                    _tan_predict!(x, P, sw.preds[npred], fw, mod, h / 2, hs) ||
                        return _TAN_REFUSED
                    push!(R.prog, (2, npred, snap))
                    snap = _tan_rows_group!(R, 1, x, mod, sw, sp, so, i, t, t0 + h / 2, h,
                        snap, nl)
                    moment && (snap = _tan_rows_moment!(R, x, P, mod, sw, sp, so, i, t,
                        t0 + h / 2, h, snap, nl))
                    _tan_copy!(sw.midh, x)
                    _tan_copy!(x, sw.mid0)
                    _tan_copy!(P, sw.midP0)
                    npred += 1
                    npred > length(sw.preds) && push!(sw.preds, TanPredRec(n, sw.nh, W))
                    _tan_predict!(x, P, sw.preds[npred], fw, mod, h, hs, sw.midh, true) ||
                        return _TAN_REFUSED
                    push!(R.prog, (2, npred, snap))
                    rec === nothing || _tan_record_transition!(rec, t, s, sw.preds[npred].A)
                    continue
                end
                snap = _tan_rows_group!(R, 1, x, mod, sw, sp, so, i, t,
                    times[t - 1] + s * h, h, snap, nl)
                moment && (snap = _tan_rows_moment!(R, x, P, mod, sw, sp, so, i, t,
                    times[t - 1] + s * h, h, snap, nl))
                npred += 1
                npred > length(sw.preds) && push!(sw.preds, TanPredRec(n, sw.nh, W))
                _tan_predict!(x, P, sw.preds[npred], fw, mod, h, hs) || return _TAN_REFUSED
                push!(R.prog, (2, npred, snap))
                # A discrete-time step's transition is JAx itself.
                rec === nothing || _tan_record_transition!(rec, t, s,
                    mod.ct ? sw.preds[npred].A : mod.JAx)
            end
        end
        dt = t == 1 ? 0.0 : times[t] - times[t - 1]
        snap = _tan_rows_group!(R, 2, x, mod, sw, sp, so, i, t, times[t], dt, snap, nl)
        if mod.ntd > 0
            _tan_td!(x, P, sw, mod, view(TD, :, t), t)
            push!(R.prog, (3, t, snap))
            rec === nothing || t == 1 || _tan_record_td_transition!(rec, t, mod.Jtd)
        end
        snap = _tan_rows_group!(R, 3, x, mod, sw, sp, so, i, t, times[t], dt, snap, nl)
        t > length(sw.upds) && push!(sw.upds, TanUpdRec(n, sw.m, sw.nh, W))
        upd = sw.upds[t]
        upd.relin = 0
        # A row's categorical observations first, each an exact scalar
        # conditioning (`tangent_categorical.jl`), then its Gaussian ones from
        # there.
        rec === nothing || _tan_record!(rec, 1, t, x, P, sw)
        if (mixture && _tan_mixture_row(awsW.ekf_ws, Y, t)) ||
                (drawn && _tan_drawn_row(awsW.ekf_ws, Y, TD, t,
                    _drawn_reports(_tan_mixture_trace(rec, awsW.tape))))
            _tan_rows_mixture!(x, P, R, sw, sp, so, i, t, times[t], dt, nl, Y, rec) ||
                return _TAN_INVALID
            push!(R.prog, (12, length(awsW.tape.program), snap))
            forward && _tan_llrow!(sw, t)
            rec === nothing || _tan_record!(rec, 2, t, x, P, sw)
            continue
        end
        if cat
            st = _tan_cat_row!(x, P, sw, mod, view(Y, :, t), t)
            st == _TAN_OK || return st
            push!(R.prog, (7, t, snap))
        end
        if relin && any(k -> isfinite(Y[k, t]) && (isempty(mod.gmask) || mod.gmask[k]),
            axes(Y, 1))
            snap = _tan_relin_row!(x, P, upd, R, mod, sw, sp, so, i, t, times[t], dt, snap,
                nl, view(Y, :, t))
            snap < 0 && return _TAN_INVALID
        end
        _tan_update!(x, P, upd, fw, mod, view(Y, :, t), sw.ll, hs) || return _TAN_INVALID
        push!(R.prog, (4, t, snap))
        forward && _tan_llrow!(sw, t)
        rec === nothing || _tan_record!(rec, 2, t, x, P, sw)
    end
    isfinite(sw.ll[1]) || return _TAN_INVALID
    # The row scores need the forward alone.
    forward && return _TAN_OK
    # The deviations the filter integrates: the closing term, whose reverse
    # starts the walk.
    if _tan_hcols(mod)
        (mod.fixed ? _tan_hybrid_closing!(hs, mod.G, mod.wlog, sw.ll, mod.dfix) :
            _tan_hybrid_closing!(hs, mod.G, mod.wlog, sw.ll)) || return _TAN_INVALID
        isfinite(sw.ll[1]) || return _TAN_INVALID
    end
    # A pass whose log likelihood is not finite in every tangent and second
    # part has no derivative to give, and its reverse walk is not run: NaN in
    # the drift's tangents made the series tables read their own drift as
    # another one's (`_tan_table_for!` compares by `==`) and throw.
    all(isfinite, sw.ll) || return _TAN_INVALID

    # The reverse walk.
    xbar, Pbar = _tan_zero!(sw.xbar), _tan_zero!(sw.Pbar)
    _tan_zero!(R.xpbar)
    held = -1     # the snapshot the model holds
    factored = -1 # the drift's version its factors are of
    snapof(s) = s == 0 ? R.base : R.snaps[s]
    for e in length(R.prog):-1:1
        kind, idx, s = R.prog[e]
        if kind == 1
            # The stretch this group began is over: the cotangents of what it
            # wrote onto the cells -- the exponential's directions first where
            # it wrote the drift, on the drift they were queued at -- then
            # through the group.
            sn = R.snaps[s]
            (sn.mask[] & _TAN_M_JAX) != 0 && _tan_flush_frechet!(acc, fw, mod, sw.sT)
            _tan_rows_flush!(R, acc, sp, sn, sn.mask[])
            fill!(R.xbarW, zero(DW))
            _reverse_group!(R.allbar, R.xbarW, awsW.tape.groups[idx], sp, awsW)
            _tan_rows_add!(xbar, R.xbarW, nl, R)
            continue
        elseif kind == 9
            # The block's stationary moments: this subject's cotangents of
            # them, weighted, gathered for the block's one reverse; none goes
            # further back from here.
            _tan_lincomb!(R.x0bar, true, R.x0bar, kw, xbar)
            _tan_comb!(R.P0bar, ((kw, Pbar),), true)
            _tan_zero!(xbar)
            _tan_zero!(Pbar)
            continue
        elseif kind == 11
            # A midpoint step's start: what its second stage's reverse set
            # aside for the start moments (`_tan_predict_handback!`).
            _tan_lincomb!(xbar, true, xbar, true, rv.midx)
            _tan_comb!(Pbar, ((1.0, rv.midP),), true)
            continue
        end
        # A model with no cell by row holds the layer's matrices throughout,
        # and the drift's factors from the start.
        if rows && s != held
            # The exponential's directions queued on the drift held, flushed
            # before the walk moves to another.
            held >= 0 && snapof(s).dv[] != snapof(held).dv[] &&
                _tan_flush_frechet!(acc, fw, mod, sw.sT)
            _tan_snap_load!(mod, snapof(s))
            held = s
        end
        if kind == 8 || kind == 10
            # The stationary moments or elements, by the engine's own reverse
            # at the Hessian's dual, its cells' cotangents weighted as the
            # kernels' are; the diffusion covariance's it deferred joins
            # `acc.Qc`, which the flush pulls back once with the kernels'.
            _tan_rows_to!(R.xbarW, xbar, R)
            _tan_rows_to!(R.PbarW, Pbar, R)
            tbar = kw == 1 ? R.allbar : fill!(R.sbar, zero(DW))
            tc = CTSEMPars(tbar, sp.parameter_axis)
            srec = awsW.tape.stationaries[idx]
            if kind == 8
                _reverse_stationary!(R.xbarW, R.PbarW, tc, srec, awsW.diffusion_state_indices,
                    n, awsW)
            else
                _reverse_stationary_elements!(R.xbarW, R.PbarW, tc, srec,
                    awsW.diffusion_state_indices, n, awsW, sp.stationary_elements)
            end
            _tan_take_diffusion!(acc.Qc, awsW, kw, nl, R)
            kw == 1 || (R.allbar .+= kw .* R.sbar)
            _tan_rows_from!(xbar, R.xbarW, nl, R)
            _tan_rows_from!(Pbar, R.PbarW, nl, R)
            continue
        elseif kind == 12
            # A mixture row, by the engine's own reverse at the Hessian's dual
            # or the jet: its stages' entries walked back from the row's
            # `:mixrow` mark (`_tan_rows_mixture!`), each mixture's components'
            # update and group, then the factor its prior was placed with. A
            # measurement covariance no group writes takes its cotangent in
            # `acc.R`, pulled back with the kernels' at the last flush.
            _tan_rows_to!(R.xbarW, xbar, R)
            _tan_rows_to!(R.PbarW, Pbar, R)
            tbar = kw == 1 ? R.allbar : fill!(R.sbar, zero(DW))
            Thbar = fill!(awsW.manifest_cov_bar, zero(DW))
            tcab = CTSEMPars(tbar, sp.parameter_axis)
            tape = awsW.tape
            # A mixture update kept as its inputs runs again on the row's own:
            # the cells as the forward pass wrote them, the measurement
            # covariance no group writes as it built it.
            replay = CTSEMMixtureReplay(awsW.ekf_ws, CTSEMPars(R.allW, sp.parameter_axis), Y,
                so.tdpreds, _tan_tipreds(awsW.tipreds, so.tipreds))
            awsW.ekf_ws.manifestvar_static && sdcovsqrt2cov!(awsW.ekf_ws.bufferΘ,
                replay.pars.MANIFESTVAR, _ctsem_manifestvar_code(sp), sw.m)
            e = idx - 1
            while e > tape.program[idx][2]
                ek, ei = tape.program[e]
                if ek === :mixture
                    e = _reverse_mixture!(R.xbarW, R.PbarW, Thbar, tbar, tcab, tape,
                        tape.mixtures[ei], sp, awsW, n, sw.m, awsW.diffusion_state_indices)
                elseif ek === :mixcheck
                    _reverse_mixture_check!(R.xbarW, R.PbarW, Thbar, tbar, tcab, tape,
                        tape.mixchecks[ei], sp, awsW, n, sw.m, awsW.diffusion_state_indices,
                        replay)
                elseif ek === :drawn
                    e = _reverse_drawn!(R.xbarW, R.PbarW, Thbar, tbar, tcab, tape,
                        tape.drawns[ei], sp, awsW, n, sw.m, awsW.diffusion_state_indices,
                        replay, one(DW))
                else
                    _reverse_entry!(ek, ei, R.xbarW, R.PbarW, Thbar, tbar, tcab, tape, sp,
                        awsW, n, sw.m, awsW.diffusion_state_indices, one(DW))
                end
                e -= 1
            end
            if awsW.ekf_ws.manifestvar_static
                kw == 1 || (Thbar .*= kw)
                _tan_rows_add!(acc.R, Thbar, nl, R)
            end
            kw == 1 || (R.allbar .+= kw .* R.sbar)
            _tan_rows_from!(xbar, R.xbarW, nl, R)
            _tan_rows_from!(Pbar, R.PbarW, nl, R)
            continue
        elseif kind == 7
            # A row's categorical observations.
            _tan_reverse_cat_row!(xbar, Pbar, sw, mod, acc, kw, idx)
            continue
        elseif kind == 6
            # A moment-matched step's cubature: the averaged cells' cotangents
            # onto the cells, its correction's from the prediction's reverse,
            # then through the points to the mean and the covariance.
            _tan_flush_frechet!(acc, fw, mod, sw.sT)
            _tan_rows_flush!(R, acc, sp, R.snaps[s])
            ms = awsW.moment
            _tan_rows_to!(view(ms.cbar, 1:n), R.cbar, R)
            fill!(R.xbarW, zero(DW))
            fill!(R.PbarW, zero(DW))
            _reverse_moment!(R.xbarW, R.PbarW, R.allbar,
                CTSEMPars(R.allbar, sp.parameter_axis), awsW.tape.moments[idx], awsW.tape,
                sp, awsW, n, sw.m)
            _tan_rows_add!(xbar, R.xbarW, nl, R)
            _tan_rows_add!(Pbar, R.PbarW, nl, R)
            continue
        elseif kind == 5
            _tan_reverse_relin!(xbar, R.xpbar, Pbar, R.relins[idx], acc, fw) ||
                return _TAN_INVALID
        elseif kind == 4
            upd = sw.upds[idx]
            _tan_reverse_row_update!(xbar, Pbar, upd, fw, mod, acc, kw, hs) ||
                return _TAN_INVALID
            # An iterated update's prior mean and linearisation point.
            if upd.relin > 0
                u = _tan_row(fw, length(upd.o)).u
                _tan_relin_route!(xbar, R.xpbar, upd.Lam, u.H, u.ybarbar, upd.relin == 1,
                    _tan_row(fw, length(upd.o)).H)
            end
        elseif kind == 3
            _tan_reverse_td!(xbar, Pbar, sw, mod, acc, kw, view(TD, :, idx), idx)
        else
            if rows && snapof(s).dv[] != factored
                _tan_sweep_begin!(sw, mod)
                factored = snapof(s).dv[]
            end
            # The exponential's direction queued by interval on this drift
            # (`_tan_enqueue!`), flushed where the walk leaves it.
            _tan_reverse_predict!(xbar, Pbar, sw.preds[idx], rv, fw, mod, acc, kw, hs)
            # A moment-matched step's correction's cotangent, its offset's.
            mod.momon[] && _tan_copy!(R.cbar, rv.affbar)
        end
    end
    _tan_lincomb!(acc.T0M, true, acc.T0M, kw, xbar)
    _tan_sym!(rv.Ps, Pbar)
    _tan_comb!(acc.T0V, ((kw, rv.Ps),), true)
    # A fold's factor cotangent, where the closing's would be; unweighted, as
    # the closing's is.
    if mod.fold
        _tan_zero!(hs.Gbar)
        _tan_fold_reverse!(hs.Gbar, hs.Cbar, rv.Ps, hs.C, mod, 1.0)
    end
    # The hybrid factor's cotangent, kept in `acc` past the flushes, which
    # leave it; where the slopes vary, the effects' factor's share of it, the
    # slopes' share going back through their cells below.
    if _tan_hvarying(mod)
        _tan_hybrid_split!(mod, hs.Gbar)
        _tan_comb!(acc.Gbar, ((w, mod.Fbar),), true)
    elseif mod.nh > 0
        _tan_comb!(acc.Gbar, ((w, hs.Gbar),), true)
    end
    # A shared layer's reverse is the block's.
    shared && return _TAN_OK
    _tan_flush_frechet!(acc, fw, mod, sw.sT)
    _tan_rows_flush!(R, acc, sp, R.base)
    # The cells back to the raw parameters, and the subject's weight where the
    # walk ran unweighted; on the subject values the fill left (`buf`) where no
    # cell ran by row, and materialised again where cells did. Two calls: one
    # handed `nothing` or the buffers boxed them, a dynamic call each subject.
    vb = rows ? _tan_values_reverse(awsW, sp, xw, R.allbar, so.tipreds) :
        _tan_values_reverse(awsW, sp, xw, R.allbar, so.tipreds, buf)
    # The slopes' share of the hybrid factor's cotangent, weighted as the
    # walk's cells are.
    _tan_hvarying(mod) && _tan_hybrid_slope_reverse!(vb, mod, R, sp, awsW, so.tipreds, xw,
        rows ? 1.0 : w)
    # What cells reading a sampled TI predictor sent back to it.
    _ctsem_tipred_scatter!(vb, awsW, so.tipreds)
    _tan_rows_out!(Hb, g0, gS, vb, rows ? w : 1.0, nl, R)
    return _TAN_OK
end

"""Whether row `t` is run once per drawn value (`_drawn_row!`, which leaves
the values it is run over on the workspace): with nothing observed, where
values act on the states or the pass reports the row (`report`)."""
function _tan_drawn_row(ws, Y::AbstractMatrix, TD::AbstractMatrix, t::Int,
    report::Bool=false)
    no = 0
    @inbounds for k in axes(Y, 1)
        if _ctsem_observed(Y[k, t])
            no += 1
            ws.observed_buf[no] = k
        end
    end
    return (no > 0 || ws.drawn.shifts || report) &&
        _drawn_row!(ws, view(ws.observed_buf, 1:no), view(TD, :, t), report)
end

"""Whether row `t` takes the mixture update: an observed item with a non-mean
cell reading a state (`_ekf_mixture_row`)."""
function _tan_mixture_row(ws, Y::AbstractMatrix, t::Int)
    items = ws.mix.items
    @inbounds for k in axes(Y, 1)
        _ctsem_observed(Y[k, t]) && items[k] && return true
    end
    return false
end

"""
A mixture row (`_ekf_mixture_update!`), the engine's own at the Hessian's dual
or the jet on the subject's cells: the predicted moments in, each component's
group and update recorded on the workspace's tape, the collapsed moments and
the row's log likelihood back (program kind 12). `false` where a component's
update fails. A forward pass that writes a Kalman trace (`TanTraceRecorder`)
hands the mixture that trace instead, so its report -- the predicted moments
over the nodes, each component's linear predictor -- is the filter's.
"""
function _tan_rows_mixture!(x::TanVec{W}, P::TanMat{W}, R::TanRows{W,DW},
    sw::TanSweep{W}, sp, so, subject::Int, t::Int, time::Float64, dt::Float64, nl::Int,
    Y::AbstractMatrix, rec=nothing) where {W,DW}
    awsW = R.awsW
    ws = awsW.ekf_ws
    n, m = sw.n, sw.m
    _tan_rows_to!(ws.state, x, R)
    _tan_rows_to!(ws.P_predict.data, P, R)
    pars = CTSEMPars(R.allW, sp.parameter_axis)
    # The measurement covariance no group writes, as the filter builds it once.
    ws.manifestvar_static && sdcovsqrt2cov!(ws.bufferΘ, pars.MANIFESTVAR,
        _ctsem_manifestvar_code(sp), m)
    no = 0
    @inbounds for k in 1:m
        if _ctsem_observed(Y[k, t])
            no += 1
            ws.observed_buf[no] = k
        end
    end
    ctx = CTSEMRowContext(ws.state, pars, view(so.tdpreds, :, t),
        _tan_tipreds(awsW.tipreds, so.tipreds), time, dt, subject, t)
    start = length(awsW.tape.program)
    obs = view(ws.observed_buf, 1:no)
    tr = _tan_mixture_trace(rec, awsW.tape)
    steps = _ctsem_relin_steps(so.relin, t)
    # Over its drawn values where it has any, else over the states its cells
    # read, as the filter takes the row (`_ekf_update_observed!`).
    ll = _drawn_row!(ws, obs, ctx.tdpreds, _drawn_reports(tr)) ?
        _ekf_drawn_update!(ws, pars, Y, t, obs, log(2π), tr, ctx, steps) :
        _ekf_mixture_rows!(ws, pars, Y, t, obs, log(2π), tr, ctx, steps)
    ll === nothing && return false
    _tape_push!(awsW.tape, :mixrow, start)
    _tan_rows_from!(x, view(ws.state, 1:n), nl, R)
    _tan_rows_from!(P, ws.P_update.data, nl, R)
    _tan_rows_ll!(sw.ll, ll, nl, R)
    return true
end

_tan_mixture_trace(rec, tape) = tape

"""
    _tan_tipreds(buffer, tipreds)

The subject's TI predictors as its cells read them: its row, or with sampled
values the buffer `_ctsem_tipred_fill!` filled at the start of the sweep. Of the
subject's own type, so that a row's context and the calls taking it are
static: held as an `AbstractVector`, every mixture row's update and reverse
was a dynamic call, which boxed the filter workspace and the parameters, about
a gigabyte an evaluation on a Wiener mixture at three nodes.
"""
@inline _tan_tipreds(buffer::AbstractVector, tipreds::AbstractVector) = tipreds
@inline _tan_tipreds(buffer::AbstractVector, ::TIMissingRecipe) = buffer

"""`ll += d`, a row's log likelihood at the engine's element type: its value,
its lanes, and a jet's second part."""
@inline function _tan_rows_ll!(ll::Vector{Float64}, d, nl::Int, R::TanRows)
    ll[1] += ForwardDiff.value(d)
    p = ForwardDiff.partials(d)
    @inbounds for w in 1:nl
        ll[1 + w] += p[w]
    end
    return ll
end
@inline function _tan_rows_ll!(ll::Vector{Float64}, d::CTSEMTraceJet{JW}, nl::Int,
    R::TanRows{W,CTSEMTraceJet{JW}}) where {W,JW}
    ll[1] += d.v
    @inbounds for w in 1:nl
        ll[1 + w] += d.d[R.lane0 + w]
    end
    ll[2 + W] += d.s
    return ll
end

"""
The diffusion covariance's cotangent an engine reverse deferred
(`_defer_diffusion!`), times `kw`, onto `Qbar` (`acc.Qc`), and the deferral
cleared: the flush then pulls it back through the construction with the
kernels' (`_tan_rows_flush!`, or a shared layer's one reverse). Released on
its own (`_flush_diffusion!`) the pullback ran twice a subject.
"""
function _tan_take_diffusion!(Qbar::TanMat{W}, awsW, kw::Float64, nl::Int,
    R::TanRows) where {W}
    awsW.dvar_pending || return Qbar
    awsW.dvar_pending = false
    D = awsW.dvar_bar
    kw == 1 || (D .*= kw)
    return _tan_rows_add!(Qbar, D, nl, R)
end

"""
The raw gradient `vb` at the engine's element type, times `w`, out: its lanes
into `Hb`'s columns, its values into `g0` where given, and a jet's second
parts into `gS` where given (added: a jet sweep's chunks sum them).
"""
function _tan_rows_out!(Hb, g0, gS, vb::AbstractVector, w::Float64, nl::Int, R::TanRows)
    @inbounds for l in 1:nl, j in eachindex(vb)
        Hb[j, l] += w * ForwardDiff.partials(vb[j], l)
    end
    if g0 !== nothing
        @inbounds for j in eachindex(vb)
            g0[j] = w * ForwardDiff.value(vb[j])
        end
    end
    return nothing
end
function _tan_rows_out!(Hb, g0, gS, vb::AbstractVector{CTSEMTraceJet{JW}}, w::Float64,
    nl::Int, R::TanRows) where {JW}
    @inbounds for l in 1:nl, j in eachindex(vb)
        Hb[j, l] += w * vb[j].d[R.lane0 + l]
    end
    if g0 !== nothing
        @inbounds for j in eachindex(vb)
            g0[j] = w * vb[j].v
        end
    end
    if gS !== nothing
        @inbounds for j in eachindex(vb)
            gS[j] += w * vb[j].s
        end
    end
    return nothing
end

"""
The measurement linearised at the state `x` on the observed rows `o`, into
`rr`: Jy's and LAMBDA's rows, the intercept `MANIFESTMEANS + (LAMBDA - Jy) x`
(`_ekf_relin_offset!`), the linearisation point, and `R`'s block.
"""
function _tan_relin_linearise!(rr::TanRelinRec{W}, mod::TanModel{W}, x::TanVec{W},
    o::Vector{Int}) where {W}
    n, mo = length(x.v), length(o)
    if size(rr.H.v, 1) != mo
        rr.H, rr.Lam, rr.c, rr.R, rr.y = TanMat{W}(mo, n), TanMat{W}(mo, n), TanVec{W}(mo),
            TanMat{W}(mo, mo), TanVec{W}(mo)
    end
    resize!(rr.o, mo)
    copyto!(rr.o, o)
    _tan_gather!(rr.H, mod.Jy, o, 1:n)
    _tan_gather!(rr.Lam, mod.LAMBDA, o, 1:n)
    _tan_gather!(rr.c, mod.MM, o)
    _tan_mulvec!(rr.c, rr.Lam, x, true, true)
    _tan_mulvec!(rr.c, rr.H, x, -1.0, true)
    _tan_copy!(rr.xl, x)
    _tan_gather!(rr.R, mod.R, o, o)
    return rr
end

"""
The mean of the update linearised as `rr` says, from its prior
(`_ekf_relin_mean!`): `xp + Pr H' S^-1 (y - c - H xp)`, `Pr = P + eps I`,
`S = sym(H Pr H' + R) + eps I`, into `xn`. `false` where S does not factor or
the mean is not finite.
"""
function _tan_relin_mean!(xn::TanVec{W}, rr::TanRelinRec{W}, rs::TanRowScratch{W}) where {W}
    yt = rs.yt
    _tan_copy!(yt, rr.c)
    _tan_mulvec!(yt, rr.H, rr.xp, true, true)
    _tan_lincomb!(yt, true, rr.y, -1.0, yt)
    _tan_copy!(rs.Pr, rr.P)
    _tan_diag!(rs.Pr, 1e-10)
    _tan_mulNT!(rs.PHt, rs.Pr, rr.H)
    _tan_mul!(rs.S, rr.H, rs.PHt)
    _tan_comb!(rs.S, ((1.0, rr.R),), true)
    _tan_sym!(rs.Xc, rs.S)
    _tan_copy!(rs.S, rs.Xc)
    _tan_diag!(rs.S, 1e-10)
    _tan_cholinv!(rs.Ui, rs.S, rs.Xc, rs.Tc, rs.F) || return false
    _tan_mulTvec!(rs.e, rs.Ui, yt, true, false, Val(:AupperT))
    _tan_mulvec!(rs.a, rs.Ui, rs.e, true, false, Val(:Aupper))
    _tan_copy!(xn, rr.xp)
    _tan_mulvec!(xn, rs.PHt, rs.a, true, true)
    return all(isfinite, xn.v)
end

"""
Row `t`'s iterated update before its final update (`_ekf_iterated_rows!`):
the frozen count of steps where the subject's plan gives one, else to the
mode, halving the steps where they stop shrinking; each step recorded
(program kind 5) and the update group evaluated at the new iterate, the
measurement covariance kept as the prior evaluated it. Leaves `x` at the prior
mean and `upd` set for the final update, linearised at the last iterate.
Returns the snapshot the model holds, or -1 where a step fails.
"""
function _tan_relin_row!(x::TanVec{W}, P::TanMat{W}, upd::TanUpdRec{W},
    R::TanRows{W,DW}, mod::TanModel{W}, sw::TanSweep{W}, sp, so, i::Int, t::Int,
    time::Float64, dt::Float64, snap::Int, nl::Int,
    y::AbstractVector{Float64}) where {W,DW}
    n = sw.n
    o = Int[k for k in eachindex(y) if isfinite(y[k]) &&
        (isempty(mod.gmask) || mod.gmask[k])]
    mo = length(o)
    rs = _tan_row(sw.fw, mo)
    # The covariance the prior evaluated, and the prior mean.
    _tan_snap_save!(R.Rrow, mod, R.allW, sp)
    xp = R.xn
    _tan_copy!(xp, x)
    first = true
    steps = _ctsem_relin_steps(so.relin, t)
    alpha = 1.0
    last = Inf
    for it in 1:(steps >= 0 ? steps : _CTSEM_RELIN_MAXIT)
        R.nrl += 1
        R.nrl > length(R.relins) && push!(R.relins, TanRelinRec(n, mo, Val(W)))
        rr = R.relins[R.nrl]
        _tan_relin_linearise!(rr, mod, x, o)
        _tan_copy!(rr.xp, xp)
        _tan_copy!(rr.P, P)
        @inbounds for k in 1:mo
            rr.y.v[k] = y[o[k]]
        end
        _tan_setnz!(rr.y, false)
        xn = rs.u.xbar   # scratch: the reverse's, unused in the forward
        _tan_relin_mean!(xn, rr, rs) || return -1
        if steps < 0
            step = 0.0
            @inbounds for j in 1:n
                step = max(step, abs(xn.v[j] - x.v[j]) / sqrt(abs(P.v[j, j]) + 1e-10))
            end
            if step <= _CTSEM_RELIN_TOL
                R.nrl -= 1
                break
            end
            step >= last && (alpha = max(alpha / 2, 1 / 1024))
            last = step
        end
        rr.first = first
        rr.alpha = alpha
        push!(R.prog, (5, R.nrl, snap))
        # x <- x + alpha (xn - x).
        _tan_lincomb!(x, 1.0 - alpha, x, alpha, xn)
        first = false
        snap = _tan_rows_group!(R, 3, x, mod, sw, sp, so, i, t, time, dt, snap, nl, true)
    end
    # The final update, linearised at the last iterate, from the prior.
    upd.relin = first ? 1 : 2
    mo == size(upd.Lam.v, 1) || (upd.c = TanVec{W}(mo); upd.Lam = TanMat{W}(mo, n))
    _tan_gather!(upd.Lam, mod.LAMBDA, o, 1:n)
    _tan_gather!(upd.c, mod.MM, o)
    _tan_mulvec!(upd.c, upd.Lam, x, true, true)
    _tan_gather!(rs.H, mod.Jy, o, 1:n)
    _tan_mulvec!(upd.c, rs.H, x, -1.0, true)
    _tan_copy!(upd.xl, x)
    _tan_copy!(x, xp)
    return snap
end

"""
The end of an iterated update's reverse (`_relin_route!`): `xbar`, the prior
mean's cotangent, joins `xpbar` and leaves as the linearisation point's,
through the intercept `c = MANIFESTMEANS + (Lam - H) xl`, `-(Lam - H)' ybar`;
at the first step the point is the prior mean, and `xpbar` is spent. `D` is
scratch the shape of `H`.
"""
function _tan_relin_route!(xbar::TanVec{W}, xpbar::TanVec{W}, Lam::TanMat{W}, H::TanMat{W},
    ybar::TanVec{W}, first::Bool, D::TanMat{W}) where {W}
    _tan_lincomb!(xpbar, true, xpbar, true, xbar)
    _tan_comb!(D, ((1.0, Lam), (-1.0, H)))
    _tan_mulTvec!(xbar, D, ybar, -1.0, false)
    if first
        _tan_lincomb!(xbar, true, xbar, true, xpbar)
        _tan_zero!(xpbar)
    end
    return xbar
end

"""
Undo one step of an iterated update (`_reverse_relin!`): `xbar` the step's
cotangent, `alpha` of it the mean's; the prior mean's share into `xpbar`, the
prior covariance's into `Pbar`, the measurement's and its covariance's into
`acc`, and `xbar` left as the linearisation point's. `false` where S does not
factor.
"""
function _tan_reverse_relin!(xbar::TanVec{W}, xpbar::TanVec{W}, Pbar::TanMat{W},
    rr::TanRelinRec{W}, acc::TanAcc{W}, fw::TanForward{W}) where {W}
    o = rr.o
    mo = length(o)
    n = fw.n
    rs = _tan_row(fw, mo)
    u = rs.u
    H, xp, xl = rr.H, rr.xp, rr.xl
    # The forward's intermediates, with its ridges and its factorization.
    Pr, PHt, S, Ui = rs.Pr, rs.PHt, rs.S, rs.Ui
    _tan_copy!(Pr, rr.P)
    _tan_diag!(Pr, 1e-10)
    _tan_mulNT!(PHt, Pr, H)
    _tan_mul!(S, H, PHt)
    _tan_comb!(S, ((1.0, rr.R),), true)
    _tan_sym!(rs.Xc, S)
    _tan_copy!(S, rs.Xc)
    _tan_diag!(S, 1e-10)
    _tan_cholinv!(Ui, S, rs.Xc, rs.Tc, rs.F) || return false
    yt, e, a = rs.yt, rs.e, rs.a
    _tan_copy!(yt, rr.c)
    _tan_mulvec!(yt, H, xp, true, true)
    _tan_lincomb!(yt, true, rr.y, -1.0, yt)
    _tan_mulTvec!(e, Ui, yt, true, false, Val(:AupperT))
    _tan_mulvec!(a, Ui, e, true, false, Val(:Aupper))
    # The step: alpha xbar reaches the mean, the rest the point it left.
    keep = u.We
    _tan_lincomb!(keep, 1.0 - rr.alpha, xbar, false, xbar)
    _tan_scale!(xbar, rr.alpha)
    v = u.HKx
    _tan_mulvec!(v, Pr, xbar)                              # Pr xbar
    wv, ybar = u.Kx, u.yt
    _tan_mulvec!(wv, H, v)                                 # abar = H Pr xbar
    _tan_mulTvec!(u.a, Ui, wv, true, false, Val(:AupperT))
    _tan_mulvec!(ybar, Ui, u.a, true, false, Val(:Aupper))   # ybar = S^-1 abar
    Ha = u.Ky
    _tan_mulTvec!(Ha, H, a)                                # H' a
    Sbar = u.Y
    _tan_ger!(Sbar, -0.5, ybar, a, false)                  # Sbar = -sym(ybar a')
    _tan_ger!(Sbar, -0.5, a, ybar, true)
    _tan_ger!(Pbar, 0.5, xbar, Ha, true)                   # Pbar += sym(xbar (H'a)')
    _tan_ger!(Pbar, 0.5, Ha, xbar, true)
    SH, Hbar = rs.L, u.Hbar
    _tan_mul!(SH, Sbar, H)
    _tan_mulTN!(Pbar, H, SH, true, true)                   # Pbar += H' Sbar H
    _tan_mul!(Hbar, SH, Pr, 2.0, false)                    # Hbar = 2 Sbar H Pr
    _tan_ger!(Hbar, true, a, v, true)                      # + a v'
    dxv = u.Ppx
    _tan_lincomb!(dxv, true, xl, -1.0, xp)
    _tan_ger!(Hbar, true, ybar, dxv, true)                 # + ybar (xl - xp)'
    allstates = 1:n
    _tan_scatter!(acc.MM, -1.0, ybar, o)
    G = rs.H
    _tan_ger!(G, true, ybar, xl, false)
    _tan_scatter!(acc.LAMBDA, -1.0, G, o, allstates)
    _tan_scatter!(acc.Jy, 1.0, Hbar, o, allstates)
    _tan_scatter!(acc.R, 1.0, Sbar, o, o)
    _tan_mulTvec!(xbar, H, ybar, -1.0, true)               # xp's: xbar - H' ybar
    _tan_relin_route!(xbar, xpbar, rr.Lam, H, ybar, rr.first, rs.H)
    _tan_lincomb!(xbar, true, xbar, true, keep)
    return true
end
