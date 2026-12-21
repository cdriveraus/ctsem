# A subject's filter sweep with its tangents by hand, on `tangent_primitives.jl`
# and `tangent_kernels.jl`: the forward pass, recorded, then the reverse walk,
# for a linear Gaussian continuous-time model (DRIFT = JAx, LAMBDA = Jy), every
# state diffusing (`dyn = 1:n`, `naff = n`), any manifests missing, and the
# discretisation's closed forms (an interval needing the series refuses). The
# forward is the operations of `my_exp!`, `_compute_discrete_time_form!`,
# `_ekf_predict_step!` and `_ekf_masked_update_step!` in their order, the
# reverse those of `_reverse_update!` and `_reverse_predict!`, each paired with
# its tangent: what the adjoint gradient's subject pass computes at the
# Hessian's dual, up to the parameter layer (`tangent_hessian.jl`), into the
# parameter matrices' cotangents and their tangents.

"""`f.Y = exp(A)` with tangents, as `my_exp!` computes it (Padé 13, squaring
in pairs); `f`'s other buffers are scratch."""
function _tan_exp!(f::TanFrechet{W}, A::TanMat{W}) where {W}
    n = f.n
    As, Y = f.As, f.Y
    a1 = _opnorm1_noalloc(A.v, n)
    if !isfinite(a1)
        fill!(Y.v, NaN)
        fill!(Y.d, NaN)
        Y.nz[] = true
        Y.jet && (fill!(Y.s, NaN); Y.snz[] = true)
        return Y
    end
    theta = 5.371920351148152
    s = a1 <= theta ? 0 : ceil(Int, log2(a1 / theta))
    _tan_copy!(As, A)
    _tan_scale!(As, inv(2.0^s))
    A2, A4, A6, W1, Wm, Z1, V, U, T1 = f.A2, f.A4, f.A6, f.W1, f.Wm, f.Z1, f.V, f.U, f.T1
    _tan_mul!(A2, As, As)
    _tan_mul!(A4, A2, A2)
    _tan_mul!(A6, A4, A2)
    b = _pade13_b(Float64)
    _tan_comb!(W1, ((b[14], A6), (b[12], A4), (b[10], A2)))
    _tan_mul!(Wm, A6, W1)
    _tan_comb!(Wm, ((b[8], A6), (b[6], A4), (b[4], A2)), true)
    _tan_diag!(Wm, b[2])
    _tan_mul!(U, As, Wm)
    _tan_comb!(Z1, ((b[13], A6), (b[11], A4), (b[9], A2)))
    _tan_mul!(V, A6, Z1)
    _tan_comb!(V, ((b[7], A6), (b[5], A4), (b[3], A2)), true)
    _tan_diag!(V, b[1])
    _tan_comb!(T1, ((1.0, V), (-1.0, U)))
    _tan_comb!(Y, ((1.0, V), (1.0, U)))
    copyto!(f.F, T1.v)
    _lu_factor_generic!(f.F, f.piv, n)
    _tan_solve!(Y, f.F, f.piv, T1)
    for _ in 1:div(s, 2)
        _tan_mul!(W1, Y, Y)
        _tan_mul!(Y, W1, W1)
    end
    if isodd(s)
        _tan_mul!(W1, Y, Y)
        _tan_copy!(Y, W1)
    end
    return Y
end

"""What the reverse of a prediction reads (`CTSEMPredictRecord`), with tangents."""
struct TanPredRec{W}
    A::TanMat{W}            # exp(JAx dt)
    x::TanVec{W}            # the state in
    P::TanMat{W}            # the covariance in
    affine::TanVec{W}       # CINT: DRIFT = JAx, so the offset reads no state
    dINT::TanVec{W}
    dt::Base.RefValue{Float64}
    Xh::TanMat{W}           # the hybrid's columns in, and the intercepts' increment
    Xinc::TanMat{W}
    sint::Base.RefValue{Bool}   # the intercept's integral taken as a series
    snoise::Base.RefValue{Bool} # and the noise's
    # A midpoint step's second stage (`_ekf_midpoint_substep!`): the offset
    # taken about the midpoint mean `lin`, not the state in.
    mid::Base.RefValue{Bool}
    lin::TanVec{W}
end
TanPredRec(n::Int, nh::Int, W::Int) = TanPredRec{W}(TanMat{W}(n, n), TanVec{W}(n),
    TanMat{W}(n, n), TanVec{W}(n), TanVec{W}(n), Ref(0.0), TanMat{W}(n, nh), TanMat{W}(n, nh),
    Ref(false), Ref(false), Ref(false), TanVec{W}(n))

"""
The state a prediction's offset is taken about: `x`, the state in, or where
`mid`, a midpoint step's midpoint mean `lin`, kept in the record
(`TanPredRec.mid`). Always handed a vector, so that the prediction is one
method either way.
"""
@inline function _tan_offset_state!(rec::TanPredRec{W}, x::TanVec{W}, lin::TanVec{W},
    mid::Bool) where {W}
    rec.mid[] = mid
    mid || return x
    _tan_copy!(rec.lin, lin)
    return rec.lin
end

"""
What the reverse of an update reads (`CTSEMUpdateRecord`), with tangents: the
manifests observed (`o`, none where the row updates nothing), the steps, the
predicted state and the hybrid's columns going in. An iterated update's
(`relin` 1 at its first step, 2 after): the point `xl` the measurement was
linearised at, its intercept `c = MANIFESTMEANS + (LAMBDA - Jy) xl` on the
observed rows, and those rows of `LAMBDA - Jy` as columns (`D`).
"""
mutable struct TanUpdRec{W}
    o::Vector{Int}
    st::TanSteps{W}
    x::TanVec{W}
    Xh::TanMat{W}
    relin::Int
    c::TanVec{W}
    xl::TanVec{W}
    D::TanMat{W}
end
TanUpdRec(n::Int, m::Int, nh::Int, W::Int) = TanUpdRec{W}(Int[], TanSteps(n, m, nh, W),
    TanVec{W}(n), TanMat{W}(n, nh), 0, TanVec{W}(m), TanVec{W}(n), TanMat{W}(n, m))

"""
The parameter matrices of a Gaussian model, with tangents, `ntd` TD
predictors' among them; whether it is in continuous time (`ct`), and has cells
evaluated by row (`rows`, `tangent_rows.jl`), where DRIFT need not be the
drift's Jacobian JAx, nor the
measurement's Jacobian Jy its loadings: the local affine model's offset
reads `DmJ = DRIFT - JAx`, the update's gain `Jy`, and where the prediction
is moment-matched (`momon`) the offset gains the cubature's mean correction
`mc` (`_ekf_moment_cells!`). Whether the drift, its Jacobian or the
diffusion can change by row (`drows`, `_tan_drift_by_row`): only then do the
series kernels go by Horner's rule and the prediction take its own
exponential, where a model by row for another reason -- a measurement that
reads the state -- keeps the tables and the chain. Where the filter
integrates deviations, their spec, their factor `G` and the closing term's
weight on the logdet (1 for the integral, 0 for the profile); or, `fixed`,
the deviations held at `dfix` (`_HYBRID_FIXED`), one per item. Beside a
categorical manifest they are initial means folded into the first state
(`fold`, `_hybrid_fold!`): `G` and its cotangent without columns
(`_tan_hcols`). Where manifests are categorical (`gmask`), the cells their
extras read (`XC`) and how each row's are assembled from them (`cat`,
`tangent_categorical.jl`). Where the hybrid's slopes vary by subject
(`CTSEMHybrid`'s `varying`), `G = J F` is each subject's: `F` the effects'
factor, the parameter layer's, and `J` the slopes at the subject's values
(`_tan_hybrid_slopes!`); `Fbar` and `Jbar` are the closing's cotangent split
between them (`_tan_hybrid_split!`). Every one of these is `nh x nh`, `nh` the
larger of the items' and the effects' counts, the rest zero.
"""
struct TanModel{W}
    n::Int
    m::Int
    ct::Bool
    rows::Bool
    drows::Bool
    JAx::TanMat{W}; DRIFT::TanMat{W}; DmJ::TanMat{W}; CINT::TanVec{W}; Qc::TanMat{W}
    LAMBDA::TanMat{W}; Jy::TanMat{W}; MM::TanVec{W}; R::TanMat{W}
    T0M::TanVec{W}; T0V::TanMat{W}
    mc::TanVec{W}; momon::Base.RefValue{Bool}
    gmask::Vector{Bool}         # the Gaussian manifests (empty: every one)
    # The leading block of genuine dynamics (`na`) and the diffusing states
    # (`dyn`), which the intercept's solve and the noise's Lyapunov solve run
    # over; `aug` where they are not every state, as with the random effects'
    # carriers of the augmented route. JAx's and Qc's blocks.
    na::Int
    dyn::Vector{Int}
    aug::Bool
    JAa::TanMat{W}; JAd::TanMat{W}; Qd::TanMat{W}
    ntd::Int
    tdeye::Bool                 # Jtd the fixed identity (`_ctsem_td_identity`)
    TDE::TanMat{W}; Jtd::TanMat{W}
    nh::Int
    hyb::CTSEMHybrid
    G::TanMat{W}
    wlog::Float64
    fixed::Bool
    dfix::TanVec{W}
    XC::TanVec{W}
    cat::TanCatPlan
    fold::Bool
    F::TanMat{W}
    J::TanMat{W}
    Fbar::TanMat{W}
    Jbar::TanMat{W}
    indep::Bool                 # no two manifests' errors can covary
end
TanModel(n::Int, m::Int, W::Int; ct::Bool=true, rows::Bool=false, drows::Bool=rows,
    gmask::Vector{Bool}=Bool[], na::Int=n, dyn::Vector{Int}=collect(1:n), ntd::Int=0,
    hyb::CTSEMHybrid=CTSEMHybrid(), nh::Int=0, wlog::Float64=1.0, fixed::Bool=false,
    cat::TanCatPlan=TanCatPlan(), tdeye::Bool=false, indep::Bool=false) =
    TanModel{W}(n, m, ct, rows, drows, TanMat{W}(n, n), TanMat{W}(n, n), TanMat{W}(n, n),
    TanVec{W}(n), TanMat{W}(n, n), TanMat{W}(m, n), TanMat{W}(m, n), TanVec{W}(m),
    TanMat{W}(m, m), TanVec{W}(n), TanMat{W}(n, n), TanVec{W}(n), Ref(false), gmask,
    na, dyn, na < n || dyn != 1:n, TanMat{W}(na, na), TanMat{W}(length(dyn), length(dyn)),
    TanMat{W}(length(dyn), length(dyn)), ntd, tdeye, TanMat{W}(n, ntd), TanMat{W}(n, n),
    nh, hyb,
    TanMat{W}(nh, nh), wlog, fixed, _tan_setnz!(TanVec{W}(nh), false), TanVec{W}(cat.nxc),
    cat, nh > 0 && !isempty(gmask), TanMat{W}(nh, nh), TanMat{W}(nh, nh), TanMat{W}(nh, nh),
    TanMat{W}(nh, nh), indep)

"""Whether the sweep builds each subject's hybrid factor from its slopes
(`TanModel`'s `J`)."""
@inline _tan_hvarying(mod::TanModel) = mod.nh > 0 && mod.hyb.varying && !mod.fold

"""Whether the sweep carries the hybrid's columns: integrated deviations
that are not folded into the first state (`TanModel.fold`)."""
@inline _tan_hcols(mod::TanModel) = mod.nh > 0 && !mod.fold

"""
The fold's start (`_hybrid_fold!`): `P += C C'`, `C` the factor `G` (with its
tangents) in the initial means' latents' rows, built into `C`, which the
reverse reads (`_tan_fold_reverse!`).
"""
function _tan_fold_start!(P::TanMat{W}, C::TanMat{W}, mod::TanModel{W}) where {W}
    G, h = mod.G, mod.hyb
    _tan_zero!(C)
    on, son = _tan_nz(G), _tan_snz(G)
    _tan_jet_check(C, son)
    @inbounds for k in 1:mod.nh, f in 1:mod.nh
        l = h.target[k]
        C.v[l, f] = G.v[k, f]
        on && _tan_put!(C, l, f, _tan_col(G, k, f))
        son && (C.s[l, f] = G.s[k, f])
    end
    on ? (C.nz[] = true) : _tan_setnz!(C, false)
    son ? (C.snz[] = true) : _tan_setsnz!(C, false)
    _tan_mulNT!(P, C, C, true, true)
    return P
end

"""
The fold's reverse, from the first state's symmetrised cotangent `Ps`:
`Gbar += 2 w (Ps C)` in the initial means' latents' rows, with tangents,
`Cbar` scratch (`n x nh`).
"""
function _tan_fold_reverse!(Gbar::TanMat{W}, Cbar::TanMat{W}, Ps::TanMat{W},
    C::TanMat{W}, mod::TanModel{W}, w::Float64) where {W}
    h = mod.hyb
    _tan_mul!(Cbar, Ps, C, 2.0 * w, false)
    on, son = _tan_nz(Cbar), _tan_snz(Cbar)
    _tan_jet_check(Gbar, son)
    @inbounds for k in 1:mod.nh, f in 1:mod.nh
        l = h.target[k]
        Gbar.v[k, f] += Cbar.v[l, f]
        on && _tan_put!(Gbar, k, f, _tan_axpby(1.0, _tan_col(Gbar, k, f), 1.0,
            _tan_col(Cbar, l, f)))
        son && (Gbar.s[k, f] += Cbar.s[l, f])
    end
    on && (Gbar.nz[] = true)
    son && (Gbar.snz[] = true)
    return Gbar
end

"""
Which manifests are Gaussian (`TanModel.gmask`), empty where every one is,
and where the categorical ones' extras are (`TanModel.cat`).
"""
function _tan_cat_masks(sp, m::Int)
    any(t -> t != 0, sp.manifesttype) || return (gmask=Bool[], cat=TanCatPlan())
    return (gmask=Bool[k > length(sp.manifesttype) || sp.manifesttype[k] == 0 for k in 1:m],
        cat=_tan_cat_plan(sp, m))
end

"""
What the blocks of a model with states outside them need (`TanModel.aug`):
the Lyapunov solve and its solution over the diffusing states, JAx's factors
over the leading block of genuine dynamics and its transpose's for the
reverse, the two series at the blocks' sizes and their tables, and scratch.
"""
struct TanAugFw{W}
    lya::TanLyap{W}; Xd::TanMat{W}
    FJa::Matrix{Float64}; pivJa::Vector{Int}
    JTa::TanMat{W}; FTa::Matrix{Float64}; pivTa::Vector{Int}
    seria::TanSeries{W}; serna::TanSeries{W}
    tabi::TanSeriesTable{W}; tabn::TanSeriesTable{W}
    Aa::TanMat{W}; Qb::TanMat{W}; JAdbar::TanMat{W}; Qdbar::TanMat{W}
    JAabar::TanMat{W}; Phibar::TanMat{W}
    ra::TanVec{W}; dINTa::TanVec{W}; sbar::TanVec{W}; affa::TanVec{W}
end
TanAugFw(n::Int, na::Int, k::Int, W::Int) = TanAugFw{W}(TanLyap(k, W), TanMat{W}(k, k),
    zeros(na, na), zeros(Int, na), TanMat{W}(na, na), zeros(na, na), zeros(Int, na),
    TanSeries(na, W), TanSeries(k, W), TanSeriesTable(na, W, false),
    TanSeriesTable(k, W, true), TanMat{W}(na, na),
    (TanMat{W}(k, k) for _ in 1:3)..., TanMat{W}(na, na), TanMat{W}(na, na),
    (TanVec{W}(na) for _ in 1:4)...)

"""JAx's and Qc's blocks into the model, where it has blocks."""
function _tan_aug_refresh!(mod::TanModel)
    mod.aug || return mod
    _tan_gather!(mod.JAa, mod.JAx, 1:mod.na, 1:mod.na)
    _tan_gather!(mod.JAd, mod.JAx, mod.dyn, mod.dyn)
    _tan_gather!(mod.Qd, mod.Qc, mod.dyn, mod.dyn)
    return mod
end

"""
The cotangent of the stationary covariance `X` from the predictions under one
drift and diffusion, weighted (`_tan_stationary_add!`), held `pending` until
either changes and pulled back once (`_tan_intervals_release!`), into `Jbar`
and `Qbar`; over the diffusing states.
"""
mutable struct TanStationaryBar{W}
    pending::Bool
    const Xbar::TanMat{W}
    const Jbar::TanMat{W}
    const Qbar::TanMat{W}
end
TanStationaryBar(k::Int, W::Int) =
    TanStationaryBar{W}(false, TanMat{W}(k, k), TanMat{W}(k, k), TanMat{W}(k, k))

"""
A block's forward state: the Lyapunov solution and the drift's factors, which
every prediction of a linear model shares, with the two numbers the series
test reads (`_series_needed`); the exponentials by interval, a ring of
`_CTSEM_EXP_TABLE` as the filter's `ExpTable`; and an update's scratch by the
number of manifests a row observes.
"""
struct TanForward{W}
    n::Int
    m::Int
    nh::Int
    aug::Union{Nothing,TanAugFw{W}}     # the blocks' own, where there are blocks
    fr::TanFrechet{W}
    ly::TanLyap{W}
    X::TanMat{W}                        # lyap(JAx, Qc)
    stat::TanStationaryBar{W}           # its cotangent
    FJ::Matrix{Float64}                 # LU of JAx's values
    pivJ::Vector{Int}
    minpivot::Base.RefValue{Float64}    # JAx's smallest pivot
    conditioning::Base.RefValue{Float64}  # the Lyapunov operator's smallest sum
    dts::Vector{Float64}
    exps::Vector{TanMat{W}}
    count::Base.RefValue{Int}
    next::Base.RefValue{Int}
    As::TanMat{W}; nn1::TanMat{W}; v1::TanVec{W}
    upd::TanUpdScratch{W}
    seri::TanSeries{W}      # the intercept's series, and the noise's
    sern::TanSeries{W}
    # Their tables, where the drift holds over the rows; `tabi`, of the drift
    # over every state, the exponential's too (`_tan_exp_cached!`).
    tabi::TanSeriesTable{W}
    tabn::TanSeriesTable{W}
end
TanForward(n::Int, m::Int, nh::Int, W::Int, na::Int=n, k::Int=n) = TanForward{W}(n, m, nh,
    na < n || k < n ? TanAugFw(n, na, k, W) : nothing, TanFrechet(n, W),
    TanLyap(n, W), TanMat{W}(n, n), TanStationaryBar(k, W),
    zeros(n, n), zeros(Int, n), Ref(0.0), Ref(0.0),
    zeros(_CTSEM_EXP_TABLE), [TanMat{W}(n, n) for _ in 1:_CTSEM_EXP_TABLE], Ref(0), Ref(1),
    TanMat{W}(n, n), TanMat{W}(n, n), TanVec{W}(n),
    TanUpdScratch(n, m, nh, W), TanSeries(n, W), TanSeries(n, W),
    TanSeriesTable(n, W, false), TanSeriesTable(n, W, true))

"""
What every prediction of a block shares: X = lyap(JAx, Qc) and JAx's factors,
and the series test's two numbers from them; the exponential ring emptied.
"""
function _tan_forward_begin!(fw::TanForward{W}, mod::TanModel{W}) where {W}
    fw.count[] = 0
    fw.next[] = 1
    # A discrete-time step reads none of them.
    mod.ct || return fw
    if mod.aug
        fa = fw.aug::TanAugFw{W}
        _tan_lyap!(fa.Xd, mod.JAd, mod.Qd, fa.lya, false)
        fw.conditioning[] = _series_lyap_conditioning(fa.lya.buf)
        copyto!(fa.FJa, mod.JAa.v)
        _lu_factor_generic!(fa.FJa, fa.pivJa, mod.na)
        fw.minpivot[] = _series_min_pivot(fa.FJa, mod.na)
        return fw
    end
    _tan_lyap!(fw.X, mod.JAx, mod.Qc, fw.ly, false)
    fw.conditioning[] = _series_lyap_conditioning(fw.ly.buf)
    copyto!(fw.FJ, mod.JAx.v)
    _lu_factor_generic!(fw.FJ, fw.pivJ, fw.n)
    fw.minpivot[] = _series_min_pivot(fw.FJ, fw.n)
    return fw
end

"""The exponential off the intercept series' chain on or off; off is the
Pade approximant and its Frechet derivative, the oracle."""
const _TAN_CHAIN_EXP = Ref(true)
ctsem_set_chain_exponential!(on::Bool) = (_TAN_CHAIN_EXP[] = on)

# Whether a prediction takes `exp(JAx dt)` off its intercept series' chain
# (`_tan_series_exp!`): the series is the interval's route (`sint`), on the
# table (the drift holds over the rows), over every state.
@inline _tan_chain_exp(mod::TanModel, sint::Bool, n::Int) =
    _TAN_CHAIN_EXP[] && sint && !mod.drows && (!mod.aug || mod.na == n)

"""The stationary covariance every prediction under this drift and diffusion
shares, over the diffusing states."""
@inline _tan_stationary(fw::TanForward{W}, mod::TanModel{W}) where {W} =
    mod.aug ? (fw.aug::TanAugFw{W}).Xd : fw.X

"""`P += c X`, `X` over the diffusing states."""
@inline function _tan_add_stationary!(P::TanMat{W}, c::Float64, X::TanMat{W},
    mod::TanModel{W}) where {W}
    mod.aug ? _tan_scatter!(P, c, X, mod.dyn, mod.dyn) : _tan_comb!(P, ((c, X),), true)
    return P
end

# `P = A P A'` through `tmp`, by `lists`' terms where the exponential is the
# chain's and so has its pattern, the covariance taken as dense.
function _tan_apa!(P::TanMat{W}, tmp::TanMat{W}, A::TanMat{W},
    lists::Union{Nothing,TanSeriesLists}) where {W}
    if lists === nothing
        _tan_mul!(tmp, A, P)
        _tan_mulNT!(P, tmp, A)
    else
        _tan_mul_list!(tmp, A, P, lists.ED)
        _tan_mul_list!(P, tmp, A, lists.DEt)
    end
    return P
end

# The reverse of `A Pt A'` for the cotangent `Ps`: `Abar += 2 Ps A Pt` and
# `Pnew = A' Ps A`, through `t`.
function _tan_apa_reverse!(Abar::TanMat{W}, Pnew::TanMat{W}, t::TanMat{W},
    Ps::TanMat{W}, A::TanMat{W}, Pt::TanMat{W},
    lists::Union{Nothing,TanSeriesLists}) where {W}
    if lists === nothing
        _tan_mul!(t, Ps, A)
        _tan_mulTN!(Pnew, A, t)
    else
        _tan_mul_list!(t, Ps, A, lists.DE)
        _tan_mul_list!(Pnew, A, t, lists.EtD)
    end
    _tan_mul!(Abar, t, Pt, 2.0, true)
    return Abar
end

"""
The covariance's share of a prediction, `P` already in `P`: `X + A (P + eps I
- X) A'`, `X` the stationary covariance over the diffusing states, or, where
the noise is taken as a series, `A (P + eps I) A' + V` (`_ekf_predict_step!`).
"""
function _tan_predict_cov!(P::TanMat{W}, A::TanMat{W}, fw::TanForward{W}, mod::TanModel{W},
    dt::Float64, snoise::Bool, lists::Union{Nothing,TanSeriesLists}) where {W}
    _tan_diag!(P, 1e-10)
    _tan_lower_to_upper!(P)
    if snoise
        _tan_apa!(P, fw.nn1, A, lists)
        V = if mod.aug
            fa = fw.aug::TanAugFw{W}
            _tan_noise_series!(fa.serna, fa.tabn, mod.JAd, mod.Qd, dt, mod.drows)
        else
            _tan_noise_series!(fw.sern, fw.tabn, mod.JAx, mod.Qc, dt, mod.drows)
        end
        _tan_add_stationary!(P, 1.0, V, mod)
    else
        X = _tan_stationary(fw, mod)
        _tan_add_stationary!(P, -1.0, X, mod)
        _tan_apa!(P, fw.nn1, A, lists)
        _tan_add_stationary!(P, 1.0, X, mod)
    end
    _tan_lower_to_upper!(P)
    return P
end

"""exp(JAx dt) with tangents, from the ring or computed into it: from the drift's
powers, in the table over every state, from its third interval on
(`_exp_from_powers!`)."""
function _tan_exp_cached!(fw::TanForward{W}, mod::TanModel{W}, dt::Float64) where {W}
    @inbounds for e in 1:fw.count[]
        fw.dts[e] == dt && return fw.exps[e]
    end
    E = if fw.count[] >= _CTSEM_EXP_SHARED - 1 && isfinite(_series_norm1(mod.JAx.v, fw.n) * dt)
        _tan_exp_table!(fw.seri, _tan_table_for!(fw.tabi, mod.JAx, nothing), dt)
    else
        _tan_copy!(fw.As, mod.JAx)
        _tan_scale!(fw.As, dt)
        _tan_exp!(fw.fr, fw.As)
    end
    slot = fw.next[]
    fw.dts[slot] = dt
    _tan_copy!(fw.exps[slot], E)
    fw.count[] = max(fw.count[], slot)
    fw.next[] = slot == length(fw.dts) ? 1 : slot + 1
    return fw.exps[slot]
end

"""
One prediction over `dt`: `x <- A x + dINT`, `P <- X + A (P + eps I - X) A'`,
`A = exp(JAx dt)`, `dINT = JAx \\ (A CINT - CINT)`, `X` the stationary
covariance; recorded into `rec`. Where a pivot is small against the interval
(`_series_needed`) the filter takes `dINT = Phi CINT` and `P <- A (P + eps I) A'
+ V` with `V` a series instead, and so does this (`tangent_series.jl`).
"""
function _tan_predict!(x::TanVec{W}, P::TanMat{W}, rec::TanPredRec{W}, fw::TanForward{W},
    mod::TanModel{W}, dt::Float64, hs::TanHybState{W}, lin::TanVec{W}=x,
    mid::Bool=false) where {W}
    mod.ct || return _tan_predict_dt!(x, P, rec, fw, mod, hs)
    mod.aug && return _tan_predict_aug!(x, P, rec, fw, mod, dt, hs, lin, mid)
    sint = _series_needed(fw.minpivot[], dt)
    snoise = _series_needed(fw.conditioning[], dt)
    rec.sint[] = sint
    rec.snoise[] = snoise
    # The exponential off the intercept series' chain, where there is one.
    chain = _tan_chain_exp(mod, sint, fw.n)
    Phi = nothing
    A = if chain
        Phi = _tan_intercept_series!(fw.seri, fw.tabi, mod.JAx, dt, mod.drows)
        _tan_series_exp!(fw.seri, fw.tabi)
    else
        _tan_exp_cached!(fw, mod, dt)
    end
    lists = chain && fw.tabi.lists.on ? fw.tabi.lists : nothing
    _tan_copy!(rec.A, A)
    _tan_copy!(rec.x, x)
    _tan_copy!(rec.P, P)
    rec.dt[] = dt
    # The intercept: s = A affine - affine, dINT = JAx \ s; or Phi affine.
    # affine = CINT + (DRIFT - JAx) xl, the local affine model's offset, `xl`
    # the state in or a midpoint step's midpoint mean.
    xl = _tan_offset_state!(rec, x, lin, mid)
    _tan_copy!(rec.affine, mod.CINT)
    mod.rows && _tan_mulvec!(rec.affine, mod.DmJ, xl, true, true)
    mod.momon[] && _tan_lincomb!(rec.affine, true, rec.affine, true, mod.mc)
    dINT = rec.dINT
    if sint
        chain || (Phi = _tan_intercept_series!(fw.seri, fw.tabi, mod.JAx, dt, mod.drows))
        _tan_mulvec!(dINT, Phi, rec.affine)
    else
        _tan_mulvec!(dINT, A, rec.affine)
        _tan_lincomb!(dINT, true, dINT, -1.0, rec.affine)
        _tan_solve!(dINT, fw.FJ, fw.pivJ, mod.JAx)
    end
    # The mean.
    _tan_mulvec!(fw.v1, A, x)
    _tan_lincomb!(x, true, fw.v1, true, dINT)
    _tan_predict_cov!(P, A, fw, mod, dt, snoise, lists)
    _tan_hcols(mod) && _tan_hybrid_predict!(hs, rec.Xh, rec.Xinc, mod.hyb, A, mod.JAx, fw.FJ,
        fw.pivJ, Phi)
    return true
end

"""
One discrete-time step (`_compute_one_step_form!`): `x <- JAx x + CINT`,
`P <- JAx (P + eps I) JAx' + Qc`, recorded into `rec`; the hybrid's columns
`X <- JAx X`, an intercept's (`kind` 3) gaining `e_l`.
"""
function _tan_predict_dt!(x::TanVec{W}, P::TanMat{W}, rec::TanPredRec{W},
    fw::TanForward{W}, mod::TanModel{W}, hs::TanHybState{W}) where {W}
    A = mod.JAx
    _tan_copy!(rec.x, x)
    _tan_copy!(rec.P, P)
    rec.dt[] = 0.0
    # The offset, CINT + (DRIFT - JAx) x.
    _tan_copy!(rec.affine, mod.CINT)
    mod.rows && _tan_mulvec!(rec.affine, mod.DmJ, x, true, true)
    mod.momon[] && _tan_lincomb!(rec.affine, true, rec.affine, true, mod.mc)
    _tan_mulvec!(fw.v1, A, x)
    _tan_lincomb!(x, true, fw.v1, true, rec.affine)
    _tan_diag!(P, 1e-10)
    _tan_lower_to_upper!(P)
    _tan_mul!(fw.nn1, A, P)
    _tan_mulNT!(P, fw.nn1, A)
    _tan_comb!(P, ((1.0, mod.Qc),), true)
    _tan_lower_to_upper!(P)
    if _tan_hcols(mod)
        h = mod.hyb
        _tan_copy!(rec.Xh, hs.X)
        _tan_mul!(hs.X, A, rec.Xh)
        @inbounds for k in eachindex(h.kind)
            h.kind[k] == 3 && (hs.X.v[h.target[k], k] += 1.0)
        end
    end
    return true
end

"""
A row's update with tangents (`_ekf_masked_update_step!`), on the manifests `y`
observes (finite; a categorical row's took its own), its steps kept in `rec`;
the row's log likelihood, its tangents and a jet's second part into `ll`. A row
observing nothing leaves the state as it is. `false` where an innovation
variance is not positive.
"""
function _tan_update!(x::TanVec{W}, P::TanMat{W}, rec::TanUpdRec{W}, fw::TanForward{W},
    mod::TanModel{W}, y::AbstractVector{Float64}, ll::Vector{Float64},
    hs::TanHybState{W}) where {W}
    o = empty!(rec.o)
    for i in eachindex(y)
        isfinite(y[i]) && (isempty(mod.gmask) || mod.gmask[i]) && push!(o, i)
    end
    m = length(o)
    m == 0 && return true
    st, c = rec.st, fw.upd
    # The gain's loading, Jy, which is LAMBDA in a linear model; the mean's,
    # LAMBDA, or Jy too where the update is iterated, its intercept then the
    # linearised one.
    rel = rec.relin > 0
    H = mod.rows ? mod.Jy : mod.LAMBDA
    _tan_rows_gather!(c.Lt, rel ? H : mod.LAMBDA, o)
    _tan_copy!(rec.x, x)
    _tan_load_steps!(st, H, c.Lt, rel ? rec.c : mod.MM, rel, x, P, mod.R, y, o, mod.indep,
        ll) || return false
    _tan_sequential_update!(st, c, m, ll) || return false
    ll[1] -= m * log(2pi) / 2
    _tan_join!(x, st.delta)
    _tan_col_set!(x, 1, 1.0, st.delta, m + 1, 1.0)
    _tan_copy!(P, st.P)
    if _tan_hcols(mod)
        _tan_copy!(rec.Xh, hs.X)
        _tan_hybrid_update!(hs, st, c, mod.hyb, o)
    end
    return true
end

"""
The parameter matrices' cotangents with their tangents, and the exponential's
directions queued by interval (`_frechet_enqueue!`), which a block flushes once
for all its subjects (`_tan_flush_frechet!`).
"""
struct TanAcc{W}
    JAx::TanMat{W}; DRIFT::TanMat{W}; CINT::TanVec{W}; Qc::TanMat{W}
    LAMBDA::TanMat{W}; Jy::TanMat{W}; MM::TanVec{W}; R::TanMat{W}
    T0M::TanVec{W}; T0V::TanMat{W}
    TDE::TanMat{W}; Jtd::TanMat{W}
    Gbar::TanMat{W}             # the hybrid's factor's
    queue::Dict{Float64,Int}    # interval -> its slot in Abars
    Abars::Vector{TanMat{W}}
    XC::TanVec{W}               # the categorical extras' cells'
end
TanAcc(n::Int, m::Int, ntd::Int, nh::Int, W::Int, nxc::Int=0) = TanAcc{W}(TanMat{W}(n, n),
    TanMat{W}(n, n), TanVec{W}(n), TanMat{W}(n, n), TanMat{W}(m, n), TanMat{W}(m, n),
    TanVec{W}(m), TanMat{W}(m, m), TanVec{W}(n), TanMat{W}(n, n), TanMat{W}(n, ntd),
    TanMat{W}(n, n), TanMat{W}(nh, nh), Dict{Float64,Int}(), TanMat{W}[], TanVec{W}(nxc))

function _tan_zero!(X)
    fill!(X.v, 0.0)
    _tan_setnz!(X, false)
    _tan_setsnz!(X, false)
    return X
end

"""Every cotangent zero and the queue empty. Each written out: a loop over
them, matrices and vectors, called `_tan_zero!` dynamically."""
function _tan_acc_zero!(acc::TanAcc)
    _tan_zero!(acc.JAx); _tan_zero!(acc.DRIFT); _tan_zero!(acc.CINT); _tan_zero!(acc.Qc)
    _tan_zero!(acc.LAMBDA); _tan_zero!(acc.Jy); _tan_zero!(acc.MM); _tan_zero!(acc.R)
    _tan_zero!(acc.T0M); _tan_zero!(acc.T0V); _tan_zero!(acc.TDE); _tan_zero!(acc.Jtd)
    _tan_zero!(acc.Gbar); _tan_zero!(acc.XC)
    empty!(acc.queue)
    return acc
end
"""The cotangents of the layer's matrices in `mask` (`_TAN_M_*`) zero; the
hybrid factor's and the exponential's queue left as they are."""
function _tan_acc_zero!(acc::TanAcc, mask::UInt16)
    (mask & _TAN_M_JAX) != 0 && _tan_zero!(acc.JAx)
    (mask & _TAN_M_DRIFT) != 0 && _tan_zero!(acc.DRIFT)
    (mask & _TAN_M_CINT) != 0 && _tan_zero!(acc.CINT)
    (mask & _TAN_M_QC) != 0 && _tan_zero!(acc.Qc)
    (mask & _TAN_M_LAM) != 0 && _tan_zero!(acc.LAMBDA)
    (mask & _TAN_M_JY) != 0 && _tan_zero!(acc.Jy)
    (mask & _TAN_M_MM) != 0 && _tan_zero!(acc.MM)
    (mask & _TAN_M_R) != 0 && _tan_zero!(acc.R)
    (mask & _TAN_M_T0M) != 0 && _tan_zero!(acc.T0M)
    (mask & _TAN_M_T0V) != 0 && _tan_zero!(acc.T0V)
    (mask & _TAN_M_TDE) != 0 && _tan_zero!(acc.TDE)
    (mask & _TAN_M_JTD) != 0 && _tan_zero!(acc.Jtd)
    (mask & _TAN_M_XC) != 0 && _tan_zero!(acc.XC)
    return acc
end

"""`acc += b`, the queues merged by interval; both flushed or both not."""
function _tan_acc_add!(acc::TanAcc{W}, b::TanAcc{W}) where {W}
    _tan_comb!(acc.JAx, ((1.0, b.JAx),), true)
    _tan_comb!(acc.DRIFT, ((1.0, b.DRIFT),), true)
    _tan_comb!(acc.Jy, ((1.0, b.Jy),), true)
    _tan_lincomb!(acc.CINT, true, acc.CINT, true, b.CINT)
    _tan_comb!(acc.Qc, ((1.0, b.Qc),), true)
    _tan_comb!(acc.LAMBDA, ((1.0, b.LAMBDA),), true)
    _tan_lincomb!(acc.MM, true, acc.MM, true, b.MM)
    _tan_comb!(acc.R, ((1.0, b.R),), true)
    _tan_lincomb!(acc.T0M, true, acc.T0M, true, b.T0M)
    _tan_comb!(acc.T0V, ((1.0, b.T0V),), true)
    _tan_comb!(acc.TDE, ((1.0, b.TDE),), true)
    _tan_comb!(acc.Jtd, ((1.0, b.Jtd),), true)
    _tan_comb!(acc.Gbar, ((1.0, b.Gbar),), true)
    _tan_lincomb!(acc.XC, true, acc.XC, true, b.XC)
    for (dt, k) in b.queue
        _tan_enqueue!(acc, dt, b.Abars[k], 1.0)
    end
    return acc
end

"""Queue `w Abar`, the exponential's direction at interval `dt`."""
function _tan_enqueue!(acc::TanAcc{W}, dt::Float64, Abar::TanMat{W}, w::Float64) where {W}
    k = get(acc.queue, dt, 0)
    if k == 0
        k = length(acc.queue) + 1
        acc.queue[dt] = k
        length(acc.Abars) < k && push!(acc.Abars, TanMat{W}(size(Abar.v)...))
        _tan_comb!(acc.Abars[k], ((w, Abar),))
    else
        _tan_comb!(acc.Abars[k], ((w, Abar),), true)
    end
    return acc
end

"""The queued directions into JAx's cotangent, `dt L(dt JAx', Abar)` each, or
together through the drift's powers (`_flush_frechet_powers!`), and
the pending cotangents of what the intervals share into JAx's and Qc's
(`_tan_intervals_release!`)."""
function _tan_flush_frechet!(acc::TanAcc{W}, fw::TanForward{W}, mod::TanModel{W},
    sT::TanMat{W}) where {W}
    powers = length(acc.queue) >= _CTSEM_EXP_SHARED &&
        isfinite(_series_norm1(mod.JAx.v, fw.n) * maximum(keys(acc.queue)))
    powers && _tan_table_for!(fw.tabi, mod.JAx, nothing)
    for (dt, k) in acc.queue
        if powers
            _tan_exp_table!(fw.seri, fw.tabi, dt)
            _tan_exp_table_pullback!(fw.tabi, fw.seri, acc.Abars[k])
            continue
        end
        _tan_add!(sT, dt, mod.JAx, false, Val(:T))
        _tan_exp_frechet!(fw.fr, sT, acc.Abars[k])
        _tan_comb!(acc.JAx, ((dt, fw.fr.L),), true)
    end
    empty!(acc.queue)
    _tan_intervals_release!(acc, fw, mod)
    return acc
end

"""The pending cotangents of the stationary covariance and of the forward's
series tables, weighted as they were added, pulled back into `acc`: JAx's and
Qc's, or their blocks' where the model has blocks (`TanAugFw`)."""
function _tan_intervals_release!(acc::TanAcc{W}, fw::TanForward{W}, mod::TanModel{W}) where {W}
    st = fw.stat
    if st.pending
        st.pending = false
        if mod.aug
            fa = fw.aug::TanAugFw{W}
            _tan_lyap_pullback!(st.Jbar, st.Qbar, fa.lya, mod.JAd, fa.Xd, st.Xbar)
        else
            _tan_lyap_pullback!(st.Jbar, st.Qbar, fw.ly, mod.JAx, fw.X, st.Xbar)
        end
        _tan_add_stationary!(acc.JAx, 1.0, st.Jbar, mod)
        _tan_add_stationary!(acc.Qc, 1.0, st.Qbar, mod)
    end
    _tan_table_release!(fw.tabi) && _tan_comb!(acc.JAx, ((1.0, fw.tabi.Jbar),), true)
    if mod.aug
        fa = fw.aug::TanAugFw{W}
        _tan_table_release!(fa.tabi) &&
            _tan_scatter!(acc.JAx, 1.0, fa.tabi.Jbar, 1:mod.na, 1:mod.na)
        if _tan_table_release!(fa.tabn)
            _tan_scatter!(acc.JAx, 1.0, fa.tabn.Jbar, mod.dyn, mod.dyn)
            _tan_scatter!(acc.Qc, 1.0, fa.tabn.Qbar, mod.dyn, mod.dyn)
        end
        return acc
    end
    if _tan_table_release!(fw.tabn)
        _tan_comb!(acc.JAx, ((1.0, fw.tabn.Jbar),), true)
        _tan_comb!(acc.Qc, ((1.0, fw.tabn.Qbar),), true)
    end
    return acc
end

"""Drop the pending cotangents: what a walk that stopped short left."""
function _tan_intervals_drop!(fw::TanForward{W}) where {W}
    fw.stat.pending = false
    fw.tabi.pending = false
    fw.tabn.pending = false
    if fw.aug !== nothing
        fa = fw.aug::TanAugFw{W}
        fa.tabi.pending = false
        fa.tabn.pending = false
    end
    return fw
end

"""The reverse of a prediction's scratch, and JAx' with its factors."""
struct TanPredRev{W}
    Abar::TanMat{W}; JAxbar::TanMat{W}; Pnew::TanMat{W}; Ps::TanMat{W}; Pt::TanMat{W}
    nn1::TanMat{W}; JAxdbar::TanMat{W}; Qcdbar::TanMat{W}
    xnew::TanVec{W}; sbar::TanVec{W}; affbar::TanVec{W}
    JT::TanMat{W}
    FT::Matrix{Float64}
    pivT::Vector{Int}
    Phibar::TanMat{W}           # the intercept series' cotangent
    # A midpoint step's (`_tan_predict_handback!`): the midpoint mean's
    # cotangent, and the start's, set aside until the step's program entry.
    linbar::TanVec{W}
    midx::TanVec{W}
    midP::TanMat{W}
end
TanPredRev(n::Int, W::Int) = TanPredRev{W}((TanMat{W}(n, n) for _ in 1:8)...,
    (TanVec{W}(n) for _ in 1:3)..., TanMat{W}(n, n), zeros(n, n), zeros(Int, n),
    TanMat{W}(n, n), TanVec{W}(n), TanVec{W}(n), TanMat{W}(n, n))

"""
Undo a prediction's covariance (`_tan_predict_cov!`), the cotangent `Pbar` in
and `rv.Pnew` out: the exponential's onto `Abar`, the stationary covariance's
or the noise series' with the subject's weight `w` onto what the intervals
share, or, where the drift changes by row, that series' own pulled back at once.
"""
function _tan_reverse_predict_cov!(Abar::TanMat{W}, JAxbar::TanMat{W}, Pbar::TanMat{W},
    rec::TanPredRec{W}, rv::TanPredRev{W}, fw::TanForward{W}, mod::TanModel{W},
    acc::TanAcc{W}, w::Float64, lists::Union{Nothing,TanSeriesLists}) where {W}
    Ps, Pt, dyn = rv.Ps, rv.Pt, mod.dyn
    snoise, dt = rec.snoise[], rec.dt[]
    _tan_sym!(Ps, Pbar)
    _tan_copy!(Pt, rec.P)
    _tan_diag!(Pt, 1e-10)
    snoise || _tan_add_stationary!(Pt, -1.0, _tan_stationary(fw, mod), mod)
    _tan_apa_reverse!(Abar, rv.Pnew, rv.nn1, Ps, rec.A, Pt, lists)
    if !snoise
        # X's cotangent, `Ps - A' Ps A` over the diffusing states.
        st = fw.stat
        if mod.aug
            Qb = (fw.aug::TanAugFw{W}).Qb
            _tan_gather!(Qb, Ps, dyn, dyn)
            _tan_comb!(st.Xbar, ((w, Qb),), st.pending)
            _tan_gather!(Qb, rv.Pnew, dyn, dyn)
            _tan_comb!(st.Xbar, ((-w, Qb),), true)
        else
            _tan_comb!(st.Xbar, ((w, Ps), (-w, rv.Pnew)), st.pending)
        end
        st.pending = true
    elseif mod.aug
        fa = fw.aug::TanAugFw{W}
        _tan_gather!(fa.Qb, Ps, dyn, dyn)
        _tan_noise_series!(fa.serna, fa.tabn, mod.JAd, mod.Qd, dt, mod.drows)
        if mod.drows
            _tan_zero!(fa.JAdbar)
            _tan_zero!(fa.Qdbar)
            _tan_series_noise_pullback!(fa.JAdbar, fa.Qdbar, fa.serna, fa.Qb)
            _tan_scatter!(JAxbar, 1.0, fa.JAdbar, dyn, dyn)
            _tan_scatter!(acc.Qc, w, fa.Qdbar, dyn, dyn)
        else
            _tan_series_noise_table_pullback!(fa.tabn, fa.serna, fa.Qb, w)
        end
    else
        # The series run again and pulled back, onto its table's powers,
        # weighted, where it has one.
        _tan_noise_series!(fw.sern, fw.tabn, mod.JAx, mod.Qc, dt, mod.drows)
        if mod.drows
            _tan_zero!(rv.JAxdbar)
            _tan_zero!(rv.Qcdbar)
            _tan_series_noise_pullback!(rv.JAxdbar, rv.Qcdbar, fw.sern, Ps)
            _tan_comb!(JAxbar, ((1.0, rv.JAxdbar),), true)
            _tan_comb!(acc.Qc, ((w, rv.Qcdbar),), true)
        else
            _tan_series_noise_table_pullback!(fw.tabn, fw.sern, Ps, w)
        end
    end
    return nothing
end

"""
Undo one prediction (`_reverse_predict!`, continuous time, closed forms, every
state diffusing, DRIFT = JAx): `xbar`, `Pbar` in and out, the matrices'
cotangents into `acc` with the subject's weight `w`, the exponential's
direction queued by interval.
"""
function _tan_reverse_predict!(xbar::TanVec{W}, Pbar::TanMat{W}, rec::TanPredRec{W},
    rv::TanPredRev{W}, fw::TanForward{W}, mod::TanModel{W}, acc::TanAcc{W},
    w::Float64, hs::TanHybState{W}) where {W}
    mod.ct || return _tan_reverse_predict_dt!(xbar, Pbar, rec, rv, mod, acc, w, hs)
    mod.aug && return _tan_reverse_predict_aug!(xbar, Pbar, rec, rv, fw, mod, acc, w, hs)
    A, JAx = rec.A, mod.JAx
    Abar, JAxbar = rv.Abar, rv.JAxbar
    sint, dt = rec.sint[], rec.dt[]
    chain = _tan_chain_exp(mod, sint, fw.n)
    lists = chain && fw.tabi.lists.on ? fw.tabi.lists : nothing
    _tan_zero!(JAxbar)
    sint && _tan_zero!(rv.Phibar)
    # The mean: x+ = A x + dINT; and the hybrid's columns, X+ = A X + Xinc.
    _tan_ger!(Abar, true, xbar, rec.x, false)
    # Each branch a call of its own: an argument that is a matrix or `nothing`
    # made it a dynamic call every substep.
    if _tan_hcols(mod)
        if sint
            _tan_hybrid_reverse_predict!(hs, mod.hyb, rec.Xh, rec.Xinc, A, Abar, JAxbar,
                rv.JT, rv.FT, rv.pivT, rv.Phibar)
        else
            _tan_hybrid_reverse_predict!(hs, mod.hyb, rec.Xh, rec.Xinc, A, Abar, JAxbar,
                rv.JT, rv.FT, rv.pivT, nothing)
        end
    end
    _tan_mulTvec!(rv.xnew, A, xbar)
    _tan_reverse_predict_cov!(Abar, JAxbar, Pbar, rec, rv, fw, mod, acc, w, lists)
    if sint
        # dINT = Phi affine, the series run again: affine's cotangent Phi'
        # xbar, and Phi's, with the hybrid's columns', pulled back.
        Phi = _tan_intercept_series!(fw.seri, fw.tabi, JAx, dt, mod.drows)
        _tan_mulTvec!(rv.affbar, Phi, xbar)
        _tan_ger!(rv.Phibar, true, xbar, rec.affine, true)
        if mod.drows
            _tan_series_intercept_pullback!(JAxbar, fw.seri, rv.Phibar)
        elseif chain
            _tan_series_intercept_table_pullback!(fw.tabi, fw.seri, rv.Phibar, w, Abar)
        else
            _tan_series_intercept_table_pullback!(fw.tabi, fw.seri, rv.Phibar, w)
        end
    else
        # dINT = JAx \ s, s = A affine - affine: sbar = JAx' \ dINTbar.
        _tan_copy!(rv.sbar, xbar)
        _tan_solve!(rv.sbar, rv.FT, rv.pivT, rv.JT)
        _tan_ger!(JAxbar, -1.0, rv.sbar, rec.dINT, true)
        _tan_mulTvec!(rv.affbar, A, rv.sbar)
        _tan_lincomb!(rv.affbar, true, rv.affbar, -1.0, rv.sbar)
        _tan_ger!(Abar, true, rv.sbar, rec.affine, true)
    end
    # affine = CINT + (DRIFT - JAx) x: CINT's cotangent; DRIFT's and JAx's
    # parts cancel where DRIFT is JAx, and otherwise go to each, and to x.
    _tan_lincomb!(acc.CINT, true, acc.CINT, w, rv.affbar)
    mod.rows && _tan_offset_reverse!(acc, JAxbar, rv, rec, mod, rv.affbar, w)
    _tan_comb!(acc.JAx, ((w, JAxbar),), true)
    chain || _tan_enqueue!(acc, rec.dt[], Abar, w)
    return _tan_predict_handback!(xbar, Pbar, rv, rec)
end

"""
`affine = CINT + (DRIFT - JAx) xl` reversed for its cotangent `abar`: DRIFT's
onto `acc` with the weight `w`, JAx's onto `JAxbar`, and `xl`'s onto the state
in's, `rv.xnew`, or, where `xl` was a midpoint step's midpoint mean
(`rec.mid`), onto its own, `rv.linbar`.
"""
function _tan_offset_reverse!(acc::TanAcc{W}, JAxbar::TanMat{W}, rv::TanPredRev{W},
    rec::TanPredRec{W}, mod::TanModel{W}, abar::TanVec{W}, w::Float64) where {W}
    mid = rec.mid[]
    xl = mid ? rec.lin : rec.x
    mid && _tan_zero!(rv.linbar)
    _tan_ger!(acc.DRIFT, w, abar, xl, true)
    _tan_ger!(JAxbar, -1.0, abar, xl, true)
    _tan_mulTvec!(mid ? rv.linbar : rv.xnew, mod.DmJ, abar, true, true)
    return nothing
end

"""
A prediction's reverse's cotangents handed back: those of the state and
covariance in, or, at a midpoint step's second stage (`rec.mid`), those set
aside for the step's start (`rv.midx`, `rv.midP`, added back at its program
entry) and the midpoint mean's in their place, the midpoint covariance's
none, as `_reverse_predict!` does.
"""
function _tan_predict_handback!(xbar::TanVec{W}, Pbar::TanMat{W}, rv::TanPredRev{W},
    rec::TanPredRec{W}) where {W}
    if rec.mid[]
        _tan_copy!(rv.midx, rv.xnew)
        _tan_copy!(rv.midP, rv.Pnew)
        _tan_copy!(xbar, rv.linbar)
        _tan_zero!(Pbar)
        return xbar, Pbar
    end
    _tan_copy!(xbar, rv.xnew)
    _tan_copy!(Pbar, rv.Pnew)
    return xbar, Pbar
end

"""
Undo one discrete-time step: `JAx`'s, `CINT`'s and `Qc`'s cotangents into
`acc` with the subject's weight `w`; `xbar`, `Pbar` and the hybrid's `Xbar`
carried back.
"""
function _tan_reverse_predict_dt!(xbar::TanVec{W}, Pbar::TanMat{W}, rec::TanPredRec{W},
    rv::TanPredRev{W}, mod::TanModel{W}, acc::TanAcc{W}, w::Float64,
    hs::TanHybState{W}) where {W}
    A, Abar, Ps = mod.JAx, rv.Abar, rv.Ps
    # The offset's cotangent, which a moment-matched step's reverse reads.
    _tan_copy!(rv.affbar, xbar)
    # The mean: x+ = A x + CINT + (DRIFT - JAx) x; the hybrid's columns,
    # X+ = A X (+ e_l).
    _tan_ger!(Abar, true, xbar, rec.x, false)
    _tan_lincomb!(acc.CINT, true, acc.CINT, w, xbar)
    if mod.rows
        _tan_ger!(acc.DRIFT, w, xbar, rec.x, true)
        _tan_ger!(Abar, -1.0, xbar, rec.x, true)
    end
    if _tan_hcols(mod)
        _tan_mulNT!(Abar, hs.Xbar, rec.Xh, true, true)
        _tan_copy!(hs.Xt, hs.Xbar)
        _tan_mulTN!(hs.Xbar, A, hs.Xt)
    end
    _tan_mulTvec!(rv.xnew, A, xbar)
    mod.rows && _tan_mulTvec!(rv.xnew, mod.DmJ, xbar, true, true)
    # The covariance: P+ = A (P + eps I) A' + Qc.
    _tan_sym!(Ps, Pbar)
    _tan_copy!(rv.Pt, rec.P)
    _tan_diag!(rv.Pt, 1e-10)
    _tan_apa_reverse!(Abar, rv.Pnew, rv.nn1, Ps, A, rv.Pt, nothing)
    _tan_comb!(acc.Qc, ((w, Ps),), true)
    _tan_comb!(acc.JAx, ((w, Abar),), true)
    _tan_copy!(xbar, rv.xnew)
    _tan_copy!(Pbar, rv.Pnew)
    return xbar, Pbar
end

const _TAN_OK = 0
const _TAN_INVALID = 1     # the filter's invalid point: S did not factor, or worse
const _TAN_REFUSED = 2     # a layer the sweep does not take (`_TAN_NOT_JACOBIAN`)

"""A worker's sweep: its records, the walk's state, its scratch."""
struct TanSweep{W}
    n::Int
    m::Int
    fw::TanForward{W}
    rv::TanPredRev{W}
    preds::Vector{TanPredRec{W}}
    upds::Vector{TanUpdRec{W}}
    x::TanVec{W}; P::TanMat{W}; xbar::TanVec{W}; Pbar::TanMat{W}
    sT::TanMat{W}               # dt JAx', the flush's argument
    ll::Vector{Float64}         # the log likelihood, its W tangents, a jet's second part
    nh::Int
    hs::TanHybState{W}
    tdP::Vector{TanMat{W}}      # each row's covariance before its TD impulse
    tdv::TanVec{W}              # a row's TD predictors (no tangent)
    tdn1::TanMat{W}; tdn2::TanMat{W}
    # Each row's log likelihood and its tangents, (1 + W) a row, for the row
    # scores (`_tan_row_scores!`), and the running total they difference.
    llrow::Vector{Float64}
    llprev::Vector{Float64}
    # Each row's categorical observations, and their scratch
    # (`tangent_categorical.jl`).
    cats::Vector{TanCatRec{W}}
    cat::TanCatScratch{W}
    # A midpoint step's start moments and midpoint mean
    # (`_ekf_midpoint_substep!`).
    mid0::TanVec{W}
    midP0::TanMat{W}
    midh::TanVec{W}
end
TanSweep(n::Int, m::Int, ntd::Int, nh::Int, W::Int, na::Int=n, k::Int=n) = TanSweep{W}(n, m,
    TanForward(n, m, nh, W, na, k), TanPredRev(n, W),
    TanPredRec{W}[], TanUpdRec{W}[],
    TanVec{W}(n), TanMat{W}(n, n), TanVec{W}(n), TanMat{W}(n, n), TanMat{W}(n, n), zeros(2 + W),
    nh, TanHybState(n, nh, W), TanMat{W}[], TanVec{W}(ntd), TanMat{W}(n, n),
    TanMat{W}(n, n), Float64[], zeros(2 + W), TanCatRec{W}[],
    TanCatScratch(n, Val(W)), TanVec{W}(n), TanMat{W}(n, n), TanVec{W}(n))

"""Row `t`'s log likelihood and its tangents, what the total gained since the
last row, kept in `sw.llrow`."""
function _tan_llrow!(sw::TanSweep{W}, t::Int) where {W}
    o = (t - 1) * (1 + W)
    length(sw.llrow) < o + 1 + W && resize!(sw.llrow, o + 1 + W)
    @inbounds for a in 1:(1 + W)
        sw.llrow[o + a] = sw.ll[a] - sw.llprev[a]
        sw.llprev[a] = sw.ll[a]
    end
    return sw
end

"""
A row's TD impulse (`_apply_td_impulse!`): `x += TDE u`, `P = Jtd P Jtd'`, with
`u` the row's predictors `td`, the covariance before it recorded for row `t`;
and a predictor effect the filter integrates (`kind` 4) gains `u` in its
column at its latent (`_hybrid_td_impulse!`).
"""
function _tan_td!(x::TanVec{W}, P::TanMat{W}, sw::TanSweep{W}, mod::TanModel{W},
    td::AbstractVector{Float64}, t::Int) where {W}
    tdv = sw.tdv
    @inbounds for j in eachindex(td)
        tdv.v[j] = td[j]
    end
    _tan_setnz!(tdv, false)
    _tan_mulvec!(x, mod.TDE, tdv, true, true)
    if !mod.tdeye
        t > length(sw.tdP) && push!(sw.tdP, TanMat{W}(sw.n, sw.n))
        _tan_copy!(sw.tdP[t], P)
        _tan_mul!(sw.tdn1, mod.Jtd, P)
        _tan_mulNT!(P, sw.tdn1, mod.Jtd)
    end
    if _tan_hcols(mod)
        h = mod.hyb
        @inbounds for k in eachindex(h.kind)
            h.kind[k] == 4 && (sw.hs.X.v[h.target[k], k] += td[h.pred[k]])
        end
    end
    return nothing
end

"""
Undo row `t`'s TD impulse (`_reverse_td!`): `TDE`'s and `Jtd`'s cotangents into
`acc`, times `w`; `xbar` passes through, `Pbar <- Jtd' Ps Jtd`; the hybrid's
columns' cotangent passes through too.
"""
function _tan_reverse_td!(xbar::TanVec{W}, Pbar::TanMat{W}, sw::TanSweep{W},
    mod::TanModel{W}, acc::TanAcc{W}, w::Float64, td::AbstractVector{Float64},
    t::Int) where {W}
    tdv = sw.tdv
    @inbounds for j in eachindex(td)
        tdv.v[j] = td[j]
    end
    _tan_setnz!(tdv, false)
    _tan_ger!(acc.TDE, w, xbar, tdv, true)
    Ps = sw.rv.Ps
    _tan_sym!(Ps, Pbar)
    if mod.tdeye
        # `Jtd' Ps Jtd` is `Ps`, and a fixed Jtd's cotangent reaches nothing.
        _tan_copy!(Pbar, Ps)
        return nothing
    end
    # Jtd_bar = Ps Jtd P' + Ps' Jtd P, P the covariance before the impulse.
    _tan_mul!(sw.tdn1, Ps, mod.Jtd)
    _tan_mulNT!(sw.tdn2, sw.tdn1, sw.tdP[t])
    _tan_mul!(sw.tdn2, sw.tdn1, sw.tdP[t], true, true)
    _tan_comb!(acc.Jtd, ((w, sw.tdn2),), true)
    _tan_mulTN!(sw.tdn1, mod.Jtd, Ps)
    _tan_mul!(Pbar, sw.tdn1, mod.Jtd)
    return nothing
end

"""
Undo row `rec`'s update, if it observed anything (`_reverse_update!`), its
measurement's cotangents into `acc` with the weight `w`. An iterated update's
share of the linearisation point is `_tan_relin_route!`'s, which reads `c.r`.
"""
function _tan_reverse_row_update!(xbar::TanVec{W}, Pbar::TanMat{W}, rec::TanUpdRec{W},
    fw::TanForward{W}, mod::TanModel{W}, acc::TanAcc{W}, w::Float64,
    hs::TanHybState{W}) where {W}
    o, st, c = rec.o, rec.st, fw.upd
    m, n = length(o), fw.n
    m == 0 && return nothing
    rel = rec.relin > 0
    q = _tan_hcols(mod) ? mod.nh : 0
    q == 0 || _tan_hybrid_reverse_steps!(hs, c, st, m)
    _tan_sequential_reverse!(c, st, xbar, Pbar, m, 1.0, q > 0)
    if st.correlated
        st.P.jet ? _tan_unwhiten!(c, st, n, m, q, 1.0, Val(true)) :
            _tan_unwhiten!(c, st, n, m, q, 1.0, Val(false))
    end
    _tan_reverse_errors!(acc.R, w, c, st, o)
    # r = y - (L x + mu): mubar = -rbar, Lbar = -rbar x', and x's share.
    H = mod.rows ? mod.Jy : mod.LAMBDA
    _tan_rows_gather!(c.Lt, rel ? H : mod.LAMBDA, o)
    Lx = c.Lx
    _tan_live!(Lx, _tan_liveness(c.r, rec.x)...)
    _tan_join!(xbar, c.r)
    _tan_join!(xbar, c.Lt)
    for i in 1:m
        _tan_col_axpy!(Lx, i, -1.0, c.r, i, rec.x, 1, 0.0)
        _tan_col_axpy!(xbar, 1, -1.0, c.r, i, c.Lt, i, 1.0)
    end
    q == 0 || _tan_hybrid_reverse_loading!(hs, c, rec.Xh, m)
    _tan_rows_scatter!(acc.MM, -w, c.r, o)
    _tan_rows_scatter!(mod.rows ? acc.Jy : acc.LAMBDA, w, c.h, o)
    if rel
        # Iterated: both loadings were Jy, and the intercept
        # c = MANIFESTMEANS + (LAMBDA - Jy) xl, whose cotangent is -rbar.
        _tan_rows_scatter!(acc.Jy, w, Lx, o)
        _tan_live!(Lx, _tan_liveness(c.r, rec.xl)...)
        for i in 1:m
            _tan_col_axpy!(Lx, i, 1.0, c.r, i, rec.xl, 1, 0.0)
        end
        _tan_rows_scatter!(acc.LAMBDA, -w, Lx, o)
        _tan_rows_scatter!(acc.Jy, w, Lx, o)
    else
        _tan_rows_scatter!(acc.LAMBDA, w, Lx, o)
    end
    return nothing
end

"""The error variances' cotangents into `Rbar`'s diagonal, or their covariance's."""
function _tan_reverse_errors!(Rbar::TanMat{W}, w::Float64, c::TanUpdScratch{W},
    st::TanSteps{W}, o::Vector{Int}) where {W}
    if st.correlated
        m = length(o)
        _tan_join!(Rbar, c.R)
        on, son = _tan_nz(c.R), _tan_snz(c.R)
        @inbounds for j in 1:m, i in 1:m
            Rbar.v[o[i], o[j]] += w * c.R.v[i, j]
            on && _tan_put!(Rbar, o[i], o[j], _tan_axpby(1.0, _tan_col(Rbar, o[i], o[j]), w,
                _tan_col(c.R, i, j)))
            son && (Rbar.s[o[i], o[j]] += w * c.R.s[i, j])
        end
    else
        _tan_join!(Rbar, c.d)
        on, son = _tan_nz(c.d), _tan_snz(c.d)
        @inbounds for (i, k) in enumerate(o)
            Rbar.v[k, k] += w * c.d.v[i]
            on && _tan_put!(Rbar, k, k, _tan_axpby(1.0, _tan_col(Rbar, k, k), w,
                _tan_col(c.d, i)))
            son && (Rbar.s[k, k] += w * c.d.s[i])
        end
    end
    return nothing
end

"""What a block's subjects share: `_tan_forward_begin!`, and JAx' and its
factors; no cotangents pending."""
function _tan_sweep_begin!(sw::TanSweep{W}, mod::TanModel{W}) where {W}
    _tan_forward_begin!(sw.fw, mod)
    _tan_intervals_drop!(sw.fw)
    mod.ct || return sw
    if mod.aug
        fa = sw.fw.aug::TanAugFw{W}
        _tan_add!(fa.JTa, true, mod.JAa, false, Val(:T))
        copyto!(fa.FTa, fa.JTa.v)
        _lu_factor_generic!(fa.FTa, fa.pivTa, mod.na)
        return sw
    end
    rv = sw.rv
    _tan_add!(rv.JT, true, mod.JAx, false, Val(:T))
    copyto!(rv.FT, rv.JT.v)
    _lu_factor_generic!(rv.FT, rv.pivT, sw.n)
    return sw
end

"""
`_tan_predict!` where the model has states outside its blocks
(`_compute_discrete_time_form!`'s `naff` and `dyn`): the exponential over every
state, the intercept's solve over the leading block of genuine dynamics,
`dINT = JAa \\ (Aa affine_a - affine_a)` or its series, zero beyond it; the
hybrid's columns as the intercept (`_tan_hybrid_predict_aug!`).
"""
function _tan_predict_aug!(x::TanVec{W}, P::TanMat{W}, rec::TanPredRec{W},
    fw::TanForward{W}, mod::TanModel{W}, dt::Float64, hs::TanHybState{W},
    lin::TanVec{W}=x, mid::Bool=false) where {W}
    fa = fw.aug::TanAugFw{W}
    na = mod.na
    sint = _series_needed(fw.minpivot[], dt)
    snoise = _series_needed(fw.conditioning[], dt)
    rec.sint[] = sint
    rec.snoise[] = snoise
    # The exponential off the intercept series' chain, where that block is
    # every state.
    chain = _tan_chain_exp(mod, sint, fw.n)
    Phi = nothing
    A = if chain
        Phi = _tan_intercept_series!(fa.seria, fa.tabi, mod.JAa, dt, mod.drows)
        _tan_series_exp!(fa.seria, fa.tabi)
    else
        _tan_exp_cached!(fw, mod, dt)
    end
    lists = chain && fa.tabi.lists.on ? fa.tabi.lists : nothing
    _tan_copy!(rec.A, A)
    _tan_copy!(rec.x, x)
    _tan_copy!(rec.P, P)
    rec.dt[] = dt
    xl = _tan_offset_state!(rec, x, lin, mid)
    _tan_copy!(rec.affine, mod.CINT)
    mod.rows && _tan_mulvec!(rec.affine, mod.DmJ, xl, true, true)
    mod.momon[] && _tan_lincomb!(rec.affine, true, rec.affine, true, mod.mc)
    ra, da = fa.ra, fa.dINTa
    _tan_gather!(ra, rec.affine, 1:na)
    if sint
        chain || (Phi = _tan_intercept_series!(fa.seria, fa.tabi, mod.JAa, dt, mod.drows))
        _tan_mulvec!(da, Phi, ra)
    else
        _tan_gather!(fa.Aa, A, 1:na, 1:na)
        _tan_mulvec!(da, fa.Aa, ra)
        _tan_lincomb!(da, true, da, -1.0, ra)
        _tan_solve!(da, fa.FJa, fa.pivJa, mod.JAa)
    end
    dINT = rec.dINT
    _tan_zero!(dINT)
    _tan_scatter!(dINT, 1.0, da, 1:na)
    _tan_mulvec!(fw.v1, A, x)
    _tan_lincomb!(x, true, fw.v1, true, dINT)
    _tan_predict_cov!(P, A, fw, mod, dt, snoise, lists)
    # The hybrid's columns, on scratch the intercept is done with; each branch
    # a call of its own, as `_tan_reverse_predict!`'s.
    if _tan_hcols(mod)
        if sint
            _tan_hybrid_predict_aug!(hs, rec.Xh, rec.Xinc, mod.hyb, A, fa.Aa, mod.JAa,
                fa.FJa, fa.pivJa, fa.seria.out, na, fa.ra)
        else
            _tan_gather!(fa.Aa, A, 1:na, 1:na)
            _tan_hybrid_predict_aug!(hs, rec.Xh, rec.Xinc, mod.hyb, A, fa.Aa, mod.JAa,
                fa.FJa, fa.pivJa, nothing, na, fa.ra)
        end
    end
    return true
end

"""Undo `_tan_predict_aug!`, as `_tan_reverse_predict!` undoes the full-state one."""
function _tan_reverse_predict_aug!(xbar::TanVec{W}, Pbar::TanMat{W}, rec::TanPredRec{W},
    rv::TanPredRev{W}, fw::TanForward{W}, mod::TanModel{W}, acc::TanAcc{W},
    w::Float64, hs::TanHybState{W}) where {W}
    fa = fw.aug::TanAugFw{W}
    na = mod.na
    A = rec.A
    Abar, JAxbar = rv.Abar, rv.JAxbar
    sint, dt = rec.sint[], rec.dt[]
    chain = _tan_chain_exp(mod, sint, fw.n)
    lists = chain && fa.tabi.lists.on ? fa.tabi.lists : nothing
    _tan_zero!(JAxbar)
    # The mean, x+ = A x + dINT; and the hybrid's columns, X+ = A X + Xinc, a
    # series intercept's column into Phibar before the intercept's own.
    _tan_ger!(Abar, true, xbar, rec.x, false)
    sint && _tan_zero!(fa.Phibar)
    if _tan_hcols(mod)
        if sint
            _tan_hybrid_reverse_predict_aug!(hs, mod.hyb, rec.Xh, rec.Xinc, A, Abar, JAxbar,
                fa.JTa, fa.FTa, fa.pivTa, fa.Phibar, na, fa.affa, fa.dINTa, fa.JAabar)
        else
            _tan_hybrid_reverse_predict_aug!(hs, mod.hyb, rec.Xh, rec.Xinc, A, Abar, JAxbar,
                fa.JTa, fa.FTa, fa.pivTa, nothing, na, fa.affa, fa.dINTa, fa.JAabar)
        end
    end
    _tan_mulTvec!(rv.xnew, A, xbar)
    _tan_reverse_predict_cov!(Abar, JAxbar, Pbar, rec, rv, fw, mod, acc, w, lists)
    # The intercept over the leading block.
    ra, xa, affa = fa.ra, fa.sbar, fa.affa
    _tan_gather!(ra, rec.affine, 1:na)
    _tan_gather!(xa, xbar, 1:na)
    if sint
        Phi = _tan_intercept_series!(fa.seria, fa.tabi, mod.JAa, dt, mod.drows)
        _tan_mulTvec!(affa, Phi, xa)
        _tan_ger!(fa.Phibar, true, xa, ra, true)
        if mod.drows
            _tan_zero!(fa.JAabar)
            _tan_series_intercept_pullback!(fa.JAabar, fa.seria, fa.Phibar)
            _tan_scatter!(JAxbar, 1.0, fa.JAabar, 1:na, 1:na)
        elseif chain
            _tan_series_intercept_table_pullback!(fa.tabi, fa.seria, fa.Phibar, w, Abar)
        else
            _tan_series_intercept_table_pullback!(fa.tabi, fa.seria, fa.Phibar, w)
        end
    else
        # dINT_a = JAa \ s, s = Aa affine_a - affine_a: sbar = JAa' \ dINTbar_a.
        _tan_solve!(xa, fa.FTa, fa.pivTa, fa.JTa)
        _tan_gather!(fa.dINTa, rec.dINT, 1:na)
        _tan_ger!(fa.JAabar, -1.0, xa, fa.dINTa, false)
        _tan_scatter!(JAxbar, 1.0, fa.JAabar, 1:na, 1:na)
        _tan_gather!(fa.Aa, A, 1:na, 1:na)
        _tan_mulTvec!(affa, fa.Aa, xa)
        _tan_lincomb!(affa, true, affa, -1.0, xa)
        _tan_ger!(fa.Phibar, true, xa, ra, false)
        _tan_scatter!(Abar, 1.0, fa.Phibar, 1:na, 1:na)
    end
    affbar = rv.affbar
    _tan_zero!(affbar)
    _tan_scatter!(affbar, 1.0, affa, 1:na)
    _tan_lincomb!(acc.CINT, true, acc.CINT, w, affbar)
    mod.rows && _tan_offset_reverse!(acc, JAxbar, rv, rec, mod, affbar, w)
    _tan_comb!(acc.JAx, ((w, JAxbar),), true)
    chain || _tan_enqueue!(acc, dt, Abar, w)
    _tan_predict_handback!(xbar, Pbar, rv, rec)
    return xbar, Pbar
end
