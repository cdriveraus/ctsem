# The soft-direction quadrature's exact gradient by a reverse pass: laplace.jl's
# `_laplace_soft_quadrature_term`, differentiated by hand, in passes whose count does not
# depend on the number of parameters.
#
# Forward mode over the parameters (`_laplace_soft_quadrature_unit_gradient`'s fallback)
# repeats the whole rule -- the inner mode, the curvature at the mode and at
# two quadrature nodes, the conditional Newton points -- once per chunk of
# parameters, in nested duals. On the SNSF pilot (346 parameters) that made a
# soft-quadrature unit cost a few hundred ordinary ones.
#
# The rule touches the parameters only through the unit objective `g` at five
# points -- the mode `z0`, the nodes `ub_j` and the Newton points `zz_j` -- and
# there only through `g`, `grad g` and `M = -hess g`. So the reverse runs in
# two layers:
#
#   * the rule's own small dense algebra, reversed in Float64: the softmax over
#     the nodes, the smoothstep weight, the smallest eigenpair (first-order
#     perturbation, as the forward dual code takes it), the complement basis
#     (which moves only with `v1`), each node's curvature floor
#     (Daleckii-Krein), the Newton solve
#     and the logdets. That leaves adjoints `(alpha, beta, Gamma)` of
#     `alpha g + beta' grad g + tr(Gamma M)` at each point, and the adjoint of
#     each point's position;
#   * each point's term back to the parameters by seeded passes in `z`
#     (`_laplace_soft_quadrature_vjp!`): the value pass for `alpha`, one first-order pass
#     along `beta`, one second-order pass per eigendirection of `Gamma` -- each
#     returning the derivative with respect to every parameter at once, the
#     same forward-over-reverse the seeded gradient uses, with its seed types.
#
# The mode's own dependence closes it: `dz0 = M0^-1 d(grad g)/dtheta`, one more
# first-order pass along `M0^-1 z0bar`.
#
# The unit's coordinates are its own, or for an objective whose filter
# integrates deviations (`CTSEMHybrid`) the joint ones `(u, d_1, ...)`, where
# the soft-direction quadrature runs (`_hybrid_joint_soft_quadrature`); the two differ only in the three
# functions handed in.

"""
Whether `_laplace_soft_quadrature_unit_gradient` takes the reverse pass, or forward mode
over the parameters (the oracle the reverse pass is tested against).
"""
const _LAPLACE_SOFT_QUADRATURE_ADJOINT = Ref(true)

"""
    ctsem_set_soft_quadrature_adjoint!(on)

Choose the soft-direction quadrature's gradient route: the reverse pass (`true`, the default)
or forward mode over the parameters. Returns the previous setting.
"""
function ctsem_set_soft_quadrature_adjoint!(on::Bool)
    previous = _LAPLACE_SOFT_QUADRATURE_ADJOINT[]
    _LAPLACE_SOFT_QUADRATURE_ADJOINT[] = on
    return previous
end
export ctsem_set_soft_quadrature_adjoint!

"""
    _laplace_unit_theta_gradient(laplace, U, theta, Ls, dL, positions, z, layout)

At fixed coordinates `z`, the unit objective's gradient with respect to the raw
vector -- through each member's filter, and for the level parameters through
`L z` (`_laplace_chol_chain!`) -- and with respect to `z`, as
`(theta, z)`, or `nothing` if a member cannot be evaluated. Generic in
`eltype(z)`, so a seeded `z` returns both gradients' directional derivatives.
`layout` is `nothing` for the unit's own coordinates, or the joint layout for
`z = (u, d_1, ...)`, the filter at the fixed deviations `d_m`. `group` (member
positions) and `prior` (coordinates) restrict the objective to those members
and those coordinates' prior, all where empty: a nested unit's subtree given
the rest of the unit (`_laplace_block_sum`).
"""
function _laplace_unit_theta_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, dL, positions,
    z::AbstractVector{S}, layout; group::Vector{Int}=Int[],
    prior::Vector{Int}=Int[]) where {S}
    spec = laplace.spec
    units = laplace.units
    members = units.members[U]
    npar = length(theta)
    D = length(z)
    d = layout === nothing ? D : layout.d
    aws = _laplace_workspace!(laplace, S, npar)
    grad = _laplace_scratch_vector!(laplace, S, npar, :soft_theta_grad)
    shift = _laplace_scratch_vector!(laplace, S, npar, :soft_theta_shift)
    u = _laplace_scratch_vector!(laplace, S, d, :soft_theta_u)
    @inbounds for a in 1:d
        u[a] = z[a]
    end
    Gtheta = zeros(S, npar)
    Gz = zeros(S, D)
    mode = layout === nothing ? _laplace_hmode(laplace) : _HYBRID_FIXED
    for m in (isempty(group) ? eachindex(members) : group)
        offsets = units.offsets[U][m]
        shifted = _laplace_member_values!(shift, theta, spec, Ls, u, offsets)
        if layout !== nothing
            hb = aws.ekf_ws.hyb
            q = layout.q[m]
            length(hb.dfix) >= q || (hb.dfix = zeros(S, q))
            @inbounds for c in 1:q
                hb.dfix[c] = z[layout.offs[m] + c]
            end
        end
        loglik = _laplace_subject_value_gradient!(grad,
            laplace.objective.subject_objectives[members[m]], aws, shifted, nothing,
            mode)
        _laplace_finite(loglik) || return nothing
        @inbounds for t in 1:npar
            Gtheta[t] += grad[t]
        end
        _laplace_chol_chain!(Gtheta, grad, spec, dL, positions, u, offsets)
        _laplace_loading_chain!(Gz, grad, spec, Ls, offsets)
        if layout !== nothing
            hb = aws.ekf_ws.hyb
            q = layout.q[m]
            _hybrid_ndev(hb) == q || error(string("member ", m, " integrates ",
                _hybrid_ndev(hb), " deviations in joint coordinates laid out for ", q))
            _hybrid_fixed_gradient!(Gz, layout.offs[m], hb; add = true)
        end
    end
    @inbounds for a in (isempty(prior) ? (1:D) : prior)
        Gz[a] -= z[a]
    end
    return (theta=Gtheta, z=Gz)
end

"""
The soft-direction quadrature's unit, its point's parameters and layout, which its passes
hand the hand-coded sweeps (`_tan_laplace_theta_gradient!`,
`_tan_laplace_theta_jet!`), and the coordinates each member reads
(`_soft_quadrature_member_coordinates`). Called, `_laplace_unit_theta_gradient`
at `zz`: what the tests' oracle differentiates (test/dual_oracles.jl).
`group` and `prior` are that function's: a subtree's objective
(`_laplace_block_sum`), every member and coordinate where empty.
"""
struct _SoftQuadratureThetaGradient{L,DL,P,Y}
    laplace::L
    U::Int
    theta::Vector{Float64}
    Ls::Vector{Matrix{Float64}}
    dL::DL
    positions::P
    layout::Y
    coords::Vector{Vector{Int}}
    group::Vector{Int}
    prior::Vector{Int}
end
_SoftQuadratureThetaGradient(laplace, U, theta, Ls, dL, positions, layout;
    group::Vector{Int}=Int[], prior::Vector{Int}=Int[]) =
    _SoftQuadratureThetaGradient(laplace, Int(U), theta, Ls, dL, positions, layout,
        _soft_quadrature_member_coordinates(laplace, U, layout), group, prior)
(g::_SoftQuadratureThetaGradient)(zz) = _laplace_unit_theta_gradient(g.laplace, g.U, g.theta,
    g.Ls, g.dL, g.positions, zz, g.layout; group=g.group, prior=g.prior)

"""
    _soft_quadrature_member_coordinates(laplace, U, layout)

The coordinates of the unit's `z` each member's filter reads: those of every
block holding it -- its own and its ancestors' -- and in joint coordinates
(`layout`) its own fixed deviations. A member's curvature is zero outside
them, which is what lets a trace term be taken member by member
(`_soft_quadrature_trace!`).
"""
function _soft_quadrature_member_coordinates(laplace::CTSEMLaplaceObjective, U::Integer,
    layout)
    nm = length(laplace.units.members[U])
    coords = [Int[] for _ in 1:nm]
    for block in laplace.units.blocks[U], m in block.members
        append!(coords[m], (block.offset + 1):(block.offset + block.size))
    end
    if layout !== nothing
        for m in 1:nm
            append!(coords[m], layout.offs[m] .+ (1:layout.q[m]))
        end
    end
    return coords
end

"""
`G`'s gradients and their derivatives along `beta`, `(theta, z)` as
`G(z + eps beta)`'s partials, by the hand-coded sweeps. `nothing` if a member
cannot be evaluated.
"""
function _soft_quadrature_directional(G::_SoftQuadratureThetaGradient, z::Vector{Float64},
    beta::Vector{Float64})
    npar, D = length(G.theta), length(z)
    Gt = zeros(Float64, npar, 2)
    Gz = zeros(Float64, D, 2)
    _tan_laplace_theta_gradient!(Gt, Gz, G.laplace, G.U, G.theta, G.Ls, G.dL,
        G.positions, z, reshape(beta, D, 1), 1, G.layout; group=G.group,
        prior=G.prior) || return nothing
    return (theta=Gt[:, 2], z=Gz[:, 2])
end

"""
    _laplace_soft_quadrature_vjp!(thetabar, G, z, alpha, beta, Gamma)

Add `d/dtheta [alpha g + beta' grad g + tr(Gamma M)]` at fixed `z` to
`thetabar` and return its `z`-gradient, or `nothing` if a pass fails. `G` is
`_laplace_unit_theta_gradient` at the unit's coordinates; `beta` and `Gamma`
may be `nothing`. `Gamma` is a dense matrix or a `_SoftGamma`; its trace term
is `_soft_quadrature_trace!`'s.
"""
function _laplace_soft_quadrature_vjp!(thetabar::Vector{Float64}, G, z::Vector{Float64},
    alpha::Float64, beta, Gamma)
    D = length(z)
    npar = length(thetabar)
    zbar = zeros(Float64, D)
    if alpha != 0
        r = G(z)
        r === nothing && return nothing
        @inbounds for t in 1:npar
            thetabar[t] += alpha * r.theta[t]
        end
        @inbounds for a in 1:D
            zbar[a] += alpha * r.z[a]
        end
    end
    if beta !== nothing && any(!iszero, beta)
        r = _soft_quadrature_directional(G, z, collect(Float64, beta))
        r === nothing && return nothing
        @inbounds for t in 1:npar
            thetabar[t] += r.theta[t]
        end
        @inbounds for a in 1:D
            zbar[a] += r.z[a]
        end
    end
    if Gamma !== nothing
        _soft_quadrature_trace!(thetabar, zbar, G, z, Gamma) || return nothing
    end
    return zbar
end

"""
    _soft_quadrature_trace!(thetabar, zbar, G, z, Gamma)

Add the derivatives of `tr(Gamma M)` at fixed `z`, with respect to the raw
vector and to `z`, to `thetabar` and `zbar`; `false` if a pass fails. `M = I -
sum_m hess g_m`, member `m`'s Hessian zero outside the coordinates it reads
(`G.coords[m]`), so the trace is the members' `-tr(Gamma_m hess g_m)`,
`Gamma_m` `Gamma`'s block on those coordinates (`_soft_member_gamma`): over
`Gamma_m`'s eigenpairs a sum of second directional derivatives along
`sqrt(|sigma_i|) gamma_i`, which a jet (`CTSEMTraceJet`) carries
`_CTSEM_JET_WIDTH` at a time (at `_ctsem_jet_width` of the widest member's
count), each member along its own, the positive and the negative `sigma_i` in
passes of their own. A nested unit then costs two sweeps of its members where
`Gamma`'s own eigendirections, each reaching every member, cost about `d / 8`.
"""
function _soft_quadrature_trace!(thetabar::Vector{Float64}, zbar::Vector{Float64},
    G::_SoftQuadratureThetaGradient, z::Vector{Float64}, Gamma)
    coords = G.coords
    nm = length(coords)
    pos = Vector{Matrix{Float64}}(undef, nm)
    neg = Vector{Matrix{Float64}}(undef, nm)
    for m in 1:nm
        # A subtree's objective (`G.group`) holds its own members alone.
        if !isempty(G.group) && !(m in G.group)
            pos[m] = neg[m] = zeros(Float64, 0, 0)
            continue
        end
        Gm = _soft_member_gamma(Gamma, G, m)
        n = size(Gm, 1)
        if n == 0
            pos[m] = neg[m] = zeros(Float64, 0, 0)
            continue
        end
        E = _ctsem_symeig(Gm)
        ip = findall(>(0), E.values)
        ineg = findall(<(0), E.values)
        pos[m] = [sqrt(E.values[c]) * E.vectors[i, c] for i in 1:n, c in ip]
        neg[m] = [sqrt(-E.values[c]) * E.vectors[i, c] for i in 1:n, c in ineg]
    end
    W = _CTSEM_JET_WIDTH
    Gts, Gzs = zeros(length(thetabar)), zeros(length(z))
    for (dirs, sgn) in ((pos, 1.0), (neg, -1.0))
        most = maximum(d -> size(d, 2), dirs; init=0)
        for first in 1:W:most
            nds = [clamp(size(dirs[m], 2) - first + 1, 0, W) for m in 1:nm]
            chunk = [dirs[m][:, first:(first + nds[m] - 1)] for m in 1:nm]
            ok = _ctsem_jet_width(maximum(nds)) == _CTSEM_JET_NARROW ?
                _tan_laplace_theta_jet!(Gts, Gzs, G.laplace, G.U, G.theta, G.Ls, G.dL,
                    G.positions, z, coords, chunk, nds, G.layout,
                    CTSEMTraceJet{_CTSEM_JET_NARROW}) :
                _tan_laplace_theta_jet!(Gts, Gzs, G.laplace, G.U, G.theta, G.Ls, G.dL,
                    G.positions, z, coords, chunk, nds, G.layout,
                    CTSEMTraceJet{_CTSEM_JET_WIDTH})
            ok || return false
            @inbounds for t in eachindex(thetabar)
                thetabar[t] -= sgn * Gts[t]
            end
            @inbounds for a in eachindex(zbar)
                zbar[a] -= sgn * Gzs[a]
            end
        end
    end
    return true
end

"""`Gamma`'s block on member `m`'s coordinates (`G.coords[m]`), symmetrised."""
function _soft_member_gamma(Gamma::AbstractMatrix, G::_SoftQuadratureThetaGradient,
    m::Integer)
    S = G.coords[m]
    return [(Gamma[S[i], S[j]] + Gamma[S[j], S[i]]) / 2 for i in eachindex(S),
        j in eachindex(S)]
end

"""
A trace term's adjoint as the soft-direction quadrature's factorized reverse
forms it (`_laplace_soft_quadrature_reverse_factored`): `c M^-1 + sum_k w_k
sym(a_k b_k')`, `M` a block curvature held as the entries of its inverse in its
own sparsity pattern (`_laplace_selected_inverse`) -- all a member's block of
it needs, since a member's blocks form a chain. Nothing `d x d` is formed.
"""
struct _SoftGamma
    c::Float64
    Cdiag::Vector{Matrix{Float64}}
    Ccoup::Vector{Vector{Matrix{Float64}}}
    blocks::Vector{CTSEMLaplaceBlock}
    # Each coordinate's block and its place there.
    block_of::Vector{Int}
    place::Vector{Int}
    w::Vector{Float64}
    a::Vector{Vector{Float64}}
    b::Vector{Vector{Float64}}
end

"""`_SoftGamma` from `c`, the factorization `F` of `M` (`_soft_shifted_factor`)
and its blocks, and the low-rank terms."""
function _SoftGamma(c::Float64, F, blocks::Vector{CTSEMLaplaceBlock},
    w::Vector{Float64}=Float64[], a::Vector{Vector{Float64}}=Vector{Float64}[],
    b::Vector{Vector{Float64}}=Vector{Float64}[])
    Cdiag, Ccoup = iszero(c) ?
        ([zeros(Float64, k.size, k.size) for k in blocks],
            [[zeros(Float64, k.size, blocks[s].size) for s in k.ancestors] for k in blocks]) :
        _laplace_selected_inverse(F.factors, F.coupling, blocks)
    return _soft_gamma_entries(c, Cdiag, Ccoup, blocks, w, a, b)
end

"""
`_SoftGamma` from `c` and the entries `Cdiag`, `Ccoup` of a symmetric matrix in
`M`'s own block pattern, shaped as `_laplace_selected_inverse` returns `M^-1`'s:
`c` times that matrix, plus the low-rank terms. A trace term's adjoint that is
not an inverse, such as the pivot floor's (`_laplace_pivot_floor_adjoint`).
"""
function _soft_gamma_entries(c::Float64, Cdiag::Vector{Matrix{Float64}},
    Ccoup::Vector{Vector{Matrix{Float64}}}, blocks::Vector{CTSEMLaplaceBlock},
    w::Vector{Float64}=Float64[], a::Vector{Vector{Float64}}=Vector{Float64}[],
    b::Vector{Vector{Float64}}=Vector{Float64}[])
    D = sum(k.size for k in blocks; init=0)
    block_of, place = zeros(Int, D), zeros(Int, D)
    for (bi, k) in enumerate(blocks), i in 1:k.size
        block_of[k.offset + i] = bi
        place[k.offset + i] = i
    end
    return _SoftGamma(c, Cdiag, Ccoup, blocks, block_of, place, w, a, b)
end

function _soft_member_gamma(Gamma::_SoftGamma, G::_SoftQuadratureThetaGradient,
    m::Integer)
    S = G.coords[m]
    n = length(S)
    out = zeros(Float64, n, n)
    if !iszero(Gamma.c)
        for j in 1:n, i in 1:n
            out[i, j] = Gamma.c * _soft_inverse_entry(Gamma, S[i], S[j])
        end
    end
    for k in eachindex(Gamma.w)
        wk, ak, bk = Gamma.w[k], Gamma.a[k], Gamma.b[k]
        iszero(wk) && continue
        @inbounds for j in 1:n, i in 1:n
            out[i, j] += wk * (ak[S[i]] * bk[S[j]] + bk[S[i]] * ak[S[j]]) / 2
        end
    end
    return out
end

# `M^-1[p, q]` for two coordinates whose blocks are the same or one an
# ancestor of the other, as every pair of one member's are.
function _soft_inverse_entry(Gamma::_SoftGamma, p::Int, q::Int)
    bp, bq = Gamma.block_of[p], Gamma.block_of[q]
    ip, iq = Gamma.place[p], Gamma.place[q]
    bp == bq && return Gamma.Cdiag[bp][ip, iq]
    t = findfirst(==(bq), Gamma.blocks[bp].ancestors)
    t === nothing || return Gamma.Ccoup[bp][t][ip, iq]
    t = findfirst(==(bp), Gamma.blocks[bq].ancestors)
    t === nothing || return Gamma.Ccoup[bq][t][iq, ip]
    error("coordinates ", p, " and ", q, " are in blocks with no ancestor relation")
end

# Dense helpers for the rule's own algebra: loops, never BLAS (no lock).
function _dense_mul(A::AbstractMatrix, B::AbstractMatrix)
    C = zeros(Float64, size(A, 1), size(B, 2))
    @inbounds for j in axes(B, 2), k in axes(A, 2)
        b = B[k, j]
        iszero(b) && continue
        for i in axes(A, 1)
            C[i, j] += A[i, k] * b
        end
    end
    return C
end
_dense_t(A::AbstractMatrix) = Matrix{Float64}(transpose(A))
function _dense_mulvec(A::AbstractMatrix, x::AbstractVector)
    y = zeros(Float64, size(A, 1))
    @inbounds for k in axes(A, 2)
        xk = x[k]
        for i in axes(A, 1)
            y[i] += A[i, k] * xk
        end
    end
    return y
end
function _dense_tmulvec(A::AbstractMatrix, x::AbstractVector)
    y = zeros(Float64, size(A, 2))
    @inbounds for j in axes(A, 2)
        acc = 0.0
        for i in axes(A, 1)
            acc += A[i, j] * x[i]
        end
        y[j] = acc
    end
    return y
end
_dense_sym(A) = (A .+ transpose(A)) ./ 2

"""A soft-direction node's curvature `B` with each eigenvalue floored, `Q f(mu)
Q'`, as its pieces: `f` the floor `_laplace_soft_node_curvature_floor`, as the
forward rule takes it (`_laplace_soft_node_floored_curvature`)."""
function _soft_node_floored_curvature_pieces(B::Matrix{Float64})
    E = _ctsem_symeig(B)
    Q, mu = E.vectors, E.values
    f = [_laplace_soft_node_curvature_floor(x) for x in mu]
    return (Q=Q, mu=mu, f=f)
end

"""The adjoint of a soft-direction node's floored curvature
(`_soft_node_floored_curvature_pieces`) given `Cbar`, by Daleckii-Krein with the
forward's coincidence rule."""
function _soft_node_floored_curvature_adjoint(Q::Matrix{Float64},
    mu::Vector{Float64}, Cbar::Matrix{Float64})
    n = length(mu)
    Ct = _dense_mul(_dense_t(Q), _dense_mul(Cbar, Q))
    f = _laplace_soft_node_curvature_floor
    fp = _laplace_soft_node_curvature_floor_slope
    @inbounds for j in 1:n, i in 1:n
        coef = (i == j || abs(mu[i] - mu[j]) <= 1e-12 * max(1.0, abs(mu[i]))) ?
            fp(mu[i]) : (f(mu[i]) - f(mu[j])) / (mu[i] - mu[j])
        Ct[i, j] *= coef
    end
    return _dense_mul(Q, _dense_mul(Ct, _dense_t(Q)))
end

"""`Q diag(v) Q'`."""
function _dense_spectral(Q::Matrix{Float64}, v::Vector{Float64})
    n = length(v)
    S = zeros(Float64, size(Q, 1), size(Q, 1))
    @inbounds for k in 1:n
        vk = v[k]
        iszero(vk) && continue
        for j in axes(Q, 1), i in axes(Q, 1)
            S[i, j] += Q[i, k] * vk * Q[j, k]
        end
    end
    return S
end

"""
    _laplace_soft_quadrature_reverse(laplace, z0, objf, curvf, G, npar)

The soft-quadrature term's gradient at the unit's mode `z0`, by the reverse pass at the
top of this file in dense algebra, or `nothing` where the forward rule would
not take its eigenvalue path (the caller then differentiates it the other
way). `objf(z)` is the unit objective's `(value, gradient)`, `curvf(z)` its
curvature as a dense matrix, `G` `_laplace_unit_theta_gradient` in the same
coordinates. Where the floor at the nodes is the identity
`_laplace_soft_quadrature_reverse_factored` takes the same gradient from block
factorizations, and this is its oracle.
"""
function _laplace_soft_quadrature_reverse(laplace::CTSEMLaplaceObjective, z0::Vector{Float64},
    objf, curvf, G, npar::Integer; restrict=nothing)
    D = length(z0)
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    r0 = objf(z0)
    g0 = Float64(r0.value)
    isfinite(g0) || return nothing
    M0 = Matrix{Float64}(curvf(z0))
    M0 = _dense_sym(M0)
    Mw = copy(M0)
    F0 = _ctsem_cholesky(Mw, D)
    indefinite = !issuccess(F0)
    Ld = indefinite ? NaN : logdet(F0)
    E0 = _ctsem_symeig(M0)
    lam, V = E0.values, E0.vectors
    # Held to `restrict` (`_laplace_soft_restricted`): the direction is the Schur
    # complement's, its eigenpairs' derivatives `L' dM L` along the lifted
    # eigenvectors (`_soft_restricted_pieces`).
    R = restrict === nothing ? nothing :
        indefinite ? nothing : _soft_restricted_pieces(M0, restrict)
    restrict === nothing || R !== nothing || return nothing
    # The pair hand-off's share and its derivatives in the two smallest
    # eigenvalues, as the forward rule (`_laplace_soft_pair_weight`).
    lamp = R === nothing ? lam : R.lamK
    k2 = (length(lamp) > 1 && !indefinite) ? _laplace_soft_partner(lamp) : 0
    slope = k2 > 0 ? _laplace_soft_pair_slope(lamp[1], lamp[k2], lo,
        laplace.soft_pair_lo, laplace.soft_pair_hi) : (p=1.0, d1=0.0, d2=0.0)
    pair = (p=slope.p, d1=slope.d1, d2=slope.d2, k2=k2)
    (indefinite && D > 1 && (lam[2] - lam[1]) <= 1e-3 * max(abs(lam[2]), 1.0)) &&
        return nothing
    p = pair.p
    lam1 = lamp[1]
    v1 = R === nothing ? V[:, 1] : R.v1
    # Where the nodes start: `v1`, or held, where the others follow it.
    vt = R === nothing ? v1 : R.vt
    # The smoothstep weight and its derivative.
    w, wp = if lam1 <= lo
        (1.0, 0.0)
    elseif lam1 >= hi
        (0.0, 0.0)
    else
        s = (lam1 - lo) / (hi - lo)
        (1 - (3 * s^2 - 2 * s^3), -(6 * s - 6 * s^2) / (hi - lo))
    end
    lap = indefinite ? NaN : g0 - Ld / 2
    # The Laplace term floored as the nodes are, which the rule hands off to.
    Tc = indefinite ? NaN : R === nothing ?
        lap - _laplace_soft_floor_logratio_sum(lam) / 2 :
        lap - (_laplace_soft_floor_logratio_sum([lam1]) +
            _laplace_soft_floor_logratio_sum(R.mu0)) / 2
    thetabar = zeros(Float64, npar)
    gbar0 = 0.0
    Mbar0 = zeros(Float64, D, D)
    zbar0 = zeros(Float64, D)
    M0inv = _dense_spectral(V, [1 / l for l in lam])
    if (iszero(w) || iszero(p)) && R !== nothing
        Vhbar = zeros(Float64, D, max(D - 1, 0))
        hb = _soft_restricted_handoff!(Mbar0, Vhbar, M0, M0inv, R, lap, Tc, pair)
        Mbar0 .-= (p / 2) .* M0inv
        return _soft_restricted_close!(thetabar, G, z0, p + hb.g, Mbar0, zbar0, M0,
            M0inv, R, hb.lam1, zeros(Float64, D), zeros(Float64, D), Vhbar, hb.lam2)
    end
    if (iszero(w) || iszero(p)) && !indefinite
        # The forward rule returns the plain term, or the floored one, handed off.
        gbar0 = p + _soft_handoff_dense!(Mbar0, M0inv, V, lam, lap, Tc, pair)
        Mbar0 .-= (p / 2) .* M0inv
        return _laplace_soft_quadrature_close!(thetabar, G, z0, gbar0, Mbar0, zbar0, M0inv)
    end
    lam1c = max(lam1, 1.0)
    Vh = R === nothing ? V[:, 2:D] : R.Vh
    xs, ws = _gauss_hermite(3)
    nn = length(xs)
    terms = zeros(Float64, nn)
    # What each node keeps for the reverse.
    nodes = Vector{Any}(undef, nn)
    for j in 1:nn
        x = xs[j]
        if abs(x) < 1e-12 || D == 1
            if D == 1
                a = sqrt(2) * x / sqrt(lam1c)
                ub = z0 .+ a .* vt
                if abs(x) < 1e-12
                    h = g0
                    nodes[j] = (kind=:centre1,)
                else
                    rb = objf(ub)
                    h = Float64(rb.value)
                    # No mass outside the support, as the forward rule.
                    if _laplace_soft_node_outside(h)
                        terms[j] = -Inf
                        nodes[j] = (kind=:outside,)
                        continue
                    end
                    nodes[j] = (kind=:node1, a=a, ub=ub)
                end
            else
                B0 = _dense_mul(_dense_t(Vh), _dense_mul(M0, Vh))
                C0 = _soft_node_floored_curvature_pieces(_dense_sym(B0))
                h = g0 - sum(log, C0.f) / 2
                nodes[j] = (kind=:centre, C=C0)
            end
        else
            a = sqrt(2) * x / sqrt(lam1c)
            ub = z0 .+ a .* vt
            rb = objf(ub)
            if _laplace_soft_node_outside(rb.value)
                terms[j] = -Inf
                nodes[j] = (kind=:outside,)
                continue
            end
            rgrad = Vector{Float64}(rb.gradient)
            Mb = _dense_sym(Matrix{Float64}(curvf(ub)))
            B = _dense_sym(_dense_mul(_dense_t(Vh), _dense_mul(Mb, Vh)))
            C = _soft_node_floored_curvature_pieces(B)
            Bcinv = _dense_spectral(C.Q, [1 / f for f in C.f])
            y = _dense_tmulvec(Vh, rgrad)
            zeta = _dense_mulvec(Bcinv, y)
            zz = ub .+ _dense_mulvec(Vh, zeta)
            hb, hs = Float64(rb.value), Float64(objf(zz).value)
            h = _laplace_soft_node_stepped(hb, hs) - sum(log, C.f) / 2
            nodes[j] = (kind=:node, a=a, ub=ub, rgrad=rgrad, Mb=Mb, C=C, Bcinv=Bcinv,
                y=y, zeta=zeta, zz=zz, ps=_laplace_soft_node_stepped_slope(hb, hs))
        end
        terms[j] = h + log(ws[j]) + x^2
    end
    peak = maximum(terms)
    isfinite(peak) || return nothing
    ex = [exp(t - peak) for t in terms]
    total = sum(ex)
    soft = peak + log(total) - log(lam1c) / 2 - log(pi) / 2
    # Reverse.
    if indefinite
        lapbar, softbar, wbar = 0.0, 1.0, 0.0
    else
        lapbar, softbar, wbar = p * (1 - w), p * w, p * (soft - lap)
    end
    lam1bar = wbar * wp
    lam1 > 1.0 && (lam1bar -= softbar / (2 * lam1c))
    Vhbar = zeros(Float64, D, max(D - 1, 0))
    v1bar = zeros(Float64, D)
    vtbar = R === nothing ? v1bar : zeros(Float64, D)
    for j in 1:nn
        hbar = softbar * ex[j] / total
        node = nodes[j]
        node.kind === :outside && continue
        if node.kind === :centre1
            gbar0 += hbar
        elseif node.kind === :centre
            gbar0 += hbar
            C = node.C
            # -sum log f(mu) / 2 is a spectral function of B: its gradient is
            # Q diag(-f'(mu) / (2 f(mu))) Q', f the node floor.
            Bbar = _dense_spectral(C.Q, [(-hbar / 2) *
                _laplace_soft_node_curvature_floor_slope(C.mu[i]) / C.f[i]
                for i in eachindex(C.mu)])
            Mbar0 .+= _dense_mul(Vh, _dense_mul(Bbar, _dense_t(Vh)))
            Vhbar .+= 2 .* _dense_mul(M0, _dense_mul(Vh, Bbar))
        elseif node.kind === :node1
            ubbar = _laplace_soft_quadrature_vjp!(thetabar, G, node.ub, hbar, nothing, nothing)
            ubbar === nothing && return nothing
            zbar0 .+= ubbar
            vtbar .+= node.a .* ubbar
            lam1 > 1.0 && (lam1bar += dot(vt, ubbar) * (-node.a / (2 * lam1c)))
        else
            # The stepped point's share of the node's value and the node's own
            # point the rest (`_laplace_soft_node_stepped`): a step taken back
            # entirely is not read at all.
            hz = hbar * node.ps
            zzbar = iszero(hz) ? zeros(Float64, D) :
                _laplace_soft_quadrature_vjp!(thetabar, G, node.zz, hz, nothing, nothing)
            zzbar === nothing && return nothing
            C = node.C
            Bcbar = .-(hbar / 2) .* node.Bcinv
            ubbar = copy(zzbar)
            zeta = node.zeta
            @inbounds for k in 1:(D - 1), i in 1:D
                Vhbar[i, k] += zzbar[i] * zeta[k]
            end
            zetabar = _dense_tmulvec(Vh, zzbar)
            ybar = _dense_mulvec(node.Bcinv, zetabar)
            @inbounds for jj in 1:(D - 1), ii in 1:(D - 1)
                Bcbar[ii, jj] -= (ybar[ii] * zeta[jj] + zeta[ii] * ybar[jj]) / 2
            end
            Bbar = _dense_sym(_soft_node_floored_curvature_adjoint(C.Q, C.mu, _dense_sym(Bcbar)))
            Mbbar = _dense_mul(Vh, _dense_mul(Bbar, _dense_t(Vh)))
            Vhbar .+= 2 .* _dense_mul(node.Mb, _dense_mul(Vh, Bbar))
            rbar = _dense_mulvec(Vh, ybar)
            @inbounds for k in 1:(D - 1), i in 1:D
                Vhbar[i, k] += node.rgrad[i] * ybar[k]
            end
            ub2 = _laplace_soft_quadrature_vjp!(thetabar, G, node.ub, hbar - hz, rbar,
                _dense_sym(Mbbar))
            ub2 === nothing && return nothing
            ubbar .+= ub2
            zbar0 .+= ubbar
            vtbar .+= node.a .* ubbar
            lam1 > 1.0 && (lam1bar += dot(vt, ubbar) * (-node.a / (2 * lam1c)))
        end
    end
    if R !== nothing
        gbar0 += lapbar
        Mbar0 .-= (lapbar / 2) .* M0inv
        hb = _soft_restricted_handoff!(Mbar0, Vhbar, M0, M0inv, R, lap + w * (soft - lap),
            Tc, pair)
        return _soft_restricted_close!(thetabar, G, z0, gbar0 + hb.g, Mbar0, zbar0, M0,
            M0inv, R, lam1bar + hb.lam1, v1bar, vtbar, Vhbar, hb.lam2)
    end
    # The complement basis moves with v1 alone: dVh = -v1 dv1' Vh.
    if D > 1
        t = _dense_tmulvec(Vhbar, v1)
        v1bar .-= _dense_mulvec(Vh, t)
    end
    # The smallest eigenpair, as the forward's first-order perturbation.
    @inbounds for jj in 1:D, ii in 1:D
        Mbar0[ii, jj] += lam1bar * v1[ii] * v1[jj]
    end
    for k in 2:D
        c = dot(v1bar, view(V, :, k)) / (lam1 - lam[k])
        iszero(c) && continue
        @inbounds for jj in 1:D, ii in 1:D
            Mbar0[ii, jj] += c * (V[ii, k] * v1[jj] + v1[ii] * V[jj, k]) / 2
        end
    end
    if !indefinite
        gbar0 += lapbar
        Mbar0 .-= (lapbar / 2) .* M0inv
        gbar0 += _soft_handoff_dense!(Mbar0, M0inv, V, lam, lap + w * (soft - lap), Tc,
            pair)
    end
    return _laplace_soft_quadrature_close!(thetabar, G, z0, gbar0, Mbar0, zbar0, M0inv)
end

"""
    _soft_restricted_pieces(M0, restrict)

`_laplace_soft_restricted` at Float64 for the reverse pass: the Schur
complement's eigenpairs (`lamK`, `VK`), each eigenvector lifted, `L u = (u on
restrict, X u on the others)` with `X = -M_rr^-1 M_rs`, so that `dK = L' dM L`
(`lift`), `v1`, `vt` (`lift[1]`), the complement's basis `Vh` in the forward's
order, the complement's eigenpairs at the mode (`mu0`, `Q0`), and the pair's
partner `k2`. `nothing` where `M_rr` does not factor.
"""
function _soft_restricted_pieces(M0::Matrix{Float64}, restrict)
    D = size(M0, 1)
    soft = collect(Int, restrict)
    rest = setdiff(1:D, soft)
    ns, nr = length(soft), length(rest)
    K = M0[soft, soft]
    X = zeros(Float64, nr, ns)
    if nr > 0
        Xs = _laplace_spd_solve(M0[rest, rest], M0[rest, soft])
        Xs === nothing && return nothing
        X .= .-Xs
        K .+= _dense_mul(M0[soft, rest], X)
    end
    E = _ctsem_symeig(_dense_sym(K))
    lamK, VK = E.values, E.vectors
    lift = Vector{Vector{Float64}}(undef, ns)
    for k in 1:ns
        l = zeros(Float64, D)
        l[soft] .= view(VK, :, k)
        nr > 0 && (l[rest] .= _dense_mulvec(X, view(VK, :, k)))
        lift[k] = l
    end
    v1 = zeros(Float64, D)
    v1[soft] .= view(VK, :, 1)
    Vh = zeros(Float64, D, max(D - 1, 0))
    for k in 2:ns
        Vh[soft, k - 1] .= view(VK, :, k)
    end
    for (k, r) in enumerate(rest)
        Vh[r, ns - 1 + k] = 1.0
    end
    B0 = _dense_sym(_dense_mul(_dense_t(Vh), _dense_mul(M0, Vh)))
    Eb = _ctsem_symeig(B0)
    k2 = ns > 1 ? _laplace_soft_partner(lamK) : 0
    return (soft=soft, lamK=lamK, VK=VK, lift=lift, v1=v1, vt=lift[1], Vh=Vh,
        mu0=Eb.values, Q0=Eb.vectors, k2=k2)
end

"""
The restricted rule's hand-off share (`_soft_handoff_dense!` where the
direction is held, `_soft_restricted_pieces`): `(1 - p) T_c`, `T_c` flooring
`kappa` and the complement's eigenvalues at the mode, and the share's own
derivative `(R - T_c) (d1 dkappa + d2 dkappa2)`. Adds what it has in `M` to
`Mbar` and in the complement's basis to `Vhbar`, and returns the shares of the
mode value's cotangent (`g`), `kappa`'s (`lam1`) and the partner's (`lam2`).
"""
function _soft_restricted_handoff!(Mbar::Matrix{Float64}, Vhbar::Matrix{Float64},
    M0::Matrix{Float64}, M0inv::Matrix{Float64}, R, Rv::Float64, Tc::Float64, pair)
    isone(pair.p) && return (g=0.0, lam1=0.0, lam2=0.0)
    q = 1 - pair.p
    Mbar .-= (q / 2) .* M0inv
    top = _laplace_soft_node_curvature_floor_top()
    c = Rv - Tc
    l1 = R.lamK[1]
    a1 = (l1 < top ? -(q / 2) * _soft_floor_logratio_slope(l1) : 0.0) + c * pair.d1
    cb = [m < top ? -(q / 2) * _soft_floor_logratio_slope(m) : 0.0 for m in R.mu0]
    if any(!iszero, cb)
        Bbar = _dense_spectral(R.Q0, cb)
        Mbar .+= _dense_mul(R.Vh, _dense_mul(Bbar, _dense_t(R.Vh)))
        Vhbar .+= 2 .* _dense_mul(M0, _dense_mul(R.Vh, Bbar))
    end
    return (g=q, lam1=a1, lam2=c * pair.d2)
end

"""
The restricted rule's reverse from its direction on (`_soft_restricted_pieces`):
`vt = kappa M^-1 v1` into `kappa`, `v1` and `M`; the complement's basis into
`v1`; `kappa`'s and `v1`'s cotangents into `M` through `dK = L' dM L`, along the
lifted eigenvectors, and the partner's; then the mode's own terms
(`_laplace_soft_quadrature_close!`).
"""
function _soft_restricted_close!(thetabar, G, z0, gbar0, Mbar0, zbar0, M0, M0inv, R,
    lam1bar, v1bar, vtbar, Vhbar, lam2bar)
    D = length(z0)
    lam1 = R.lamK[1]
    if any(!iszero, vtbar)
        s = _dense_mulvec(M0inv, vtbar)
        lam1bar += dot(R.vt, vtbar) / lam1
        v1bar .+= lam1 .* s
        @inbounds for jj in 1:D, ii in 1:D
            Mbar0[ii, jj] -= (s[ii] * R.vt[jj] + R.vt[ii] * s[jj]) / 2
        end
    end
    if D > 1
        t = _dense_tmulvec(Vhbar, R.v1)
        v1bar .-= _dense_mulvec(R.Vh, t)
    end
    vb = v1bar[R.soft]
    L1 = R.lift[1]
    @inbounds for jj in 1:D, ii in 1:D
        Mbar0[ii, jj] += lam1bar * L1[ii] * L1[jj]
    end
    for k in 2:length(R.lamK)
        c = dot(vb, view(R.VK, :, k)) / (lam1 - R.lamK[k])
        iszero(c) && continue
        Lk = R.lift[k]
        @inbounds for jj in 1:D, ii in 1:D
            Mbar0[ii, jj] += c * (Lk[ii] * L1[jj] + L1[ii] * Lk[jj]) / 2
        end
    end
    if !iszero(lam2bar) && R.k2 > 0
        L2 = R.lift[R.k2]
        @inbounds for jj in 1:D, ii in 1:D
            Mbar0[ii, jj] += lam2bar * L2[ii] * L2[jj]
        end
    end
    return _laplace_soft_quadrature_close!(thetabar, G, z0, gbar0, Mbar0, zbar0, M0inv)
end

"""
The floored Laplace term's share of a term the rule hands off
(`_laplace_soft_pair_weight`), `(1 - p) T_c`, `T_c = lap - sum_k phi(lambda_k)
/ 2` with `phi` the node floor's log ratio (`_soft_floor_logratio`), and the
share's own derivative, `(R - T_c) (d1 dlambda1 + d2 dlambda2)`, `R` the
rule's value and `dlambda_k = v_k' dM v_k`, added to the mode curvature's
cotangent `Mbar` (dense; `V`, `lam` its eigenpairs); returns the share of the
mode value's cotangent. Nothing where the rule holds the whole term.
"""
function _soft_handoff_dense!(Mbar::Matrix{Float64}, M0inv::Matrix{Float64},
    V::Matrix{Float64}, lam::Vector{Float64}, R::Float64, Tc::Float64, pair)
    isone(pair.p) && return 0.0
    q = 1 - pair.p
    Mbar .-= (q / 2) .* M0inv
    D = size(V, 1)
    top = _laplace_soft_node_curvature_floor_top()
    c = R - Tc
    for k in eachindex(lam)
        a = lam[k] < top ? -(q / 2) * _soft_floor_logratio_slope(lam[k]) : 0.0
        k == 1 && (a += c * pair.d1)
        k == pair.k2 && (a += c * pair.d2)
        iszero(a) && continue
        @inbounds for jj in 1:D, ii in 1:D
            Mbar[ii, jj] += a * V[ii, k] * V[jj, k]
        end
    end
    return q
end

"""The mode's own terms, then its dependence: `dz0 = M0^-1 d(grad g)/dtheta`."""
function _laplace_soft_quadrature_close!(thetabar, G, z0, gbar0, Mbar0, zbar0, M0inv)
    zb = _laplace_soft_quadrature_vjp!(thetabar, G, z0, gbar0, nothing, _dense_sym(Mbar0))
    zb === nothing && return nothing
    zbar0 .+= zb
    beta = _dense_mulvec(M0inv, zbar0)
    _laplace_soft_quadrature_vjp!(thetabar, G, z0, 0.0, beta, nothing) === nothing && return nothing
    return thetabar
end

"""
    _laplace_soft_quadrature_reverse_factored(laplace, z0, objf, curvb, blocks, G, npar)

`_laplace_soft_quadrature_reverse` by block factorizations, where the forward
rule takes them (`_laplace_soft_quadrature_factored`): `nothing` wherever that
declines, and the caller then takes the dense reverse. `curvb(z)` is the
unit's curvature as a block matrix on `blocks`.

The same reverse in the forward's terms. With `q = Mb^-1 v1`, `beta = v1' q`
and `P = Mb^-1 - q q' / beta`, a node's complement logdet is `logdet Mb + log
beta` and its step `s = P grad`; `P` is `V (V' Mb V)^-1 V'`, so `dP = -P dMb
P`. Each point's trace adjoint is then a multiple of its curvature's inverse
plus outer products (`_SoftGamma`), and the eigenvector's own derivative,
`-(M0 - lambda1)^+ dM0 v1`, is a solve in `v1`'s complement
(`_soft_deflated_solve`). Where the floor binds, the centre's floored
eigenvalues add `phi'(lambda_k) w_k w_k'` to the mode's trace adjoint and a
node's take `_soft_floored_node_reverse!`.
"""
function _laplace_soft_quadrature_reverse_factored(laplace::CTSEMLaplaceObjective,
    z0::Vector{Float64}, objf, curvb, blocks::Vector{CTSEMLaplaceBlock}, G,
    npar::Integer)
    D = length(z0)
    D >= 2 || return nothing
    lo, hi = laplace.soft_blend_lo, laplace.soft_blend_hi
    r0 = objf(z0)
    g0 = Float64(r0.value)
    isfinite(g0) || return nothing
    M0 = curvb(z0)
    F0 = _soft_shifted_factor(M0, blocks, 0.0)
    F0 === nothing && return nothing
    thetabar = zeros(Float64, npar)
    plain() = _soft_factored_close!(thetabar, G, z0, 1.0, _SoftGamma(-0.5, F0, blocks),
        zeros(Float64, D), F0, blocks)
    # Above the gate the forward rule returns the plain term.
    _soft_shifted_factor(M0, blocks, hi) === nothing || return plain()
    eig = _soft_smallest_eigenpair(M0, blocks, F0)
    eig === nothing && return nothing
    lam1, v1 = eig.lambda, eig.v
    # The pair hand-off (`_soft_pair`), its share and derivatives, as the
    # forward rule.
    pair = _soft_pair(M0, blocks, v1, lam1, lo, laplace.soft_pair_lo, laplace.soft_pair_hi)
    pair === nothing && return nothing
    p = pair.p
    w, wp = if lam1 <= lo
        (1.0, 0.0)
    elseif lam1 >= hi
        (0.0, 0.0)
    else
        s = (lam1 - lo) / (hi - lo)
        (1 - (3 * s^2 - 2 * s^3), -(6 * s - 6 * s^2) / (hi - lo))
    end
    (iszero(w) && isone(p)) && return plain()
    top = _laplace_soft_node_curvature_floor_top()
    centre = _soft_centre_floor(M0, blocks, v1, lam1, top)
    centre === nothing && return nothing
    lap = g0 - F0.logdet / 2
    # The Laplace term floored as the nodes are, which the rule hands off to.
    Tc = lap - ((lam1 < top ? _soft_floor_logratio(lam1) : 0.0) + centre.logratio) / 2
    if iszero(w) || iszero(p)
        # The plain term, or the floored one, handed off: `p lap + (1 - p) T_c`.
        hand = _soft_handoff_factored(lap, Tc, pair, v1, lam1, centre)
        return _soft_factored_close!(thetabar, G, z0, 1.0,
            _SoftGamma(-p / 2 + hand.c0, F0, blocks, hand.wts, hand.as, hand.as),
            zeros(Float64, D), F0, blocks)
    end
    lam1c = max(lam1, 1.0)
    xs, ws = _gauss_hermite(3)
    nn = length(xs)
    terms = zeros(Float64, nn)
    nodes = Vector{Any}(undef, nn)
    for j in 1:nn
        x = xs[j]
        if abs(x) < 1e-12
            h = g0 - (F0.logdet - log(lam1) + centre.logratio) / 2
            nodes[j] = (kind=:centre,)
        else
            a = sqrt(2) * x / sqrt(lam1c)
            ub = z0 .+ a .* v1
            rb = objf(ub)
            if _laplace_soft_node_outside(rb.value)
                terms[j] = -Inf
                nodes[j] = (kind=:outside,)
                continue
            end
            rgrad = Vector{Float64}(rb.gradient)
            # A copy: a nested unit's curvature is the slot's scratch, and the
            # next node's overwrites it before the reverse reads this one's.
            Mb = _laplace_copy_blockmatrix(curvb(ub))
            Fb = _soft_node_factor(Mb, blocks)
            Fb === nothing && return nothing
            low = _soft_node_low_pairs(Mb, blocks, v1, top)
            low === nothing && return nothing
            q = _soft_solve(Fb, blocks, v1)
            beta = dot(v1, q)
            y = _soft_solve(Fb, blocks, rgrad)
            s0 = y .- q .* (dot(v1, y) / beta)
            s = copy(s0)
            ratio = 0.0
            for (k, mu) in enumerate(low.values)
                wk = view(low.vectors, :, k)
                s .+= wk .* (_soft_floor_inverse_gap(mu) * dot(wk, rgrad))
                ratio += _soft_floor_logratio(mu)
            end
            zz = ub .+ s
            hb, hs = Float64(rb.value), Float64(objf(zz).value)
            h = _laplace_soft_node_stepped(hb, hs) - (Fb.logdet + log(abs(beta)) + ratio) / 2
            nodes[j] = (kind=:node, a=a, ub=ub, Fb=Fb, q=q, beta=beta, y=y, s=s, zz=zz,
                ps=_laplace_soft_node_stepped_slope(hb, hs), low=low, rgrad=rgrad, Mb=Mb,
                s0=s0)
        end
        terms[j] = h + log(ws[j]) + x^2
    end
    peak = maximum(terms)
    isfinite(peak) || return nothing
    ex = [exp(t - peak) for t in terms]
    total = sum(ex)
    soft = peak + log(total) - log(lam1c) / 2 - log(pi) / 2
    # Reverse.
    lapbar, softbar, wbar = p * (1 - w), p * w, p * (soft - lap)
    lam1bar = wbar * wp
    lam1 > 1.0 && (lam1bar -= softbar / (2 * lam1c))
    gbar0, c0 = 0.0, 0.0
    v1bar = zeros(Float64, D)
    zbar0 = zeros(Float64, D)
    # The mode's trace adjoint beyond `c0 M0^-1`: the centre's floored
    # eigenvalues, `d lambda_k = w_k' dM0 w_k`.
    cw, ca = Float64[], Vector{Float64}[]
    for j in 1:nn
        hbar = softbar * ex[j] / total
        node = nodes[j]
        node.kind === :outside && continue
        if node.kind === :centre
            # -(logdet M0 - log lambda1) / 2.
            gbar0 += hbar
            c0 -= hbar / 2
            lam1bar += hbar / (2 * lam1)
            for (k, mu) in enumerate(centre.values)
                push!(cw, -(hbar / 2) * _soft_floor_logratio_slope(mu))
                push!(ca, centre.vectors[:, k])
            end
            continue
        end
        # The stepped point's share, as in the dense reverse.
        hz = hbar * node.ps
        zzbar = iszero(hz) ? zeros(Float64, D) :
            _laplace_soft_quadrature_vjp!(thetabar, G, node.zz, hz, nothing, nothing)
        zzbar === nothing && return nothing
        q, beta, y, s = node.q, node.beta, node.y, node.s
        ys = _soft_solve(node.Fb, blocks, zzbar)
        t = ys .- q .* (dot(v1, ys) / beta)
        if !isempty(node.low.values)
            back = _soft_floored_node_reverse!(thetabar, G, node, zzbar, t, hbar, hz, v1,
                blocks)
            back === nothing && return nothing
            ubbar = zzbar .+ back.ub
            @inbounds for i in 1:D
                v1bar[i] += back.v1[i] + node.a * ubbar[i]
                zbar0[i] += ubbar[i]
            end
            lam1 > 1.0 && (lam1bar += dot(v1, ubbar) * (-node.a / (2 * lam1c)))
            continue
        end
        # -(hbar / 2) P from the logdet, -sym(s t') from the step.
        Gb = _SoftGamma(-hbar / 2, node.Fb, blocks, [hbar / (2 * beta), -1.0], [q, s],
            [q, t])
        ub2 = _laplace_soft_quadrature_vjp!(thetabar, G, node.ub, hbar - hz, t, Gb)
        ub2 === nothing && return nothing
        ubbar = zzbar .+ ub2
        # v1 through `log beta` and through P.
        v1y, v1ys = dot(v1, y), dot(v1, ys)
        @inbounds for i in 1:D
            v1bar[i] += -hbar * q[i] / beta - (v1y * ys[i] + v1ys * y[i]) / beta +
                2 * v1ys * v1y * q[i] / beta^2 + node.a * ubbar[i]
            zbar0[i] += ubbar[i]
        end
        lam1 > 1.0 && (lam1bar += dot(v1, ubbar) * (-node.a / (2 * lam1c)))
    end
    # The eigenvector's derivative, -(M0 - lambda1)^+ dM0 v1.
    vperp = v1bar .- v1 .* dot(v1, v1bar)
    y1 = _soft_deflated_solve(eig, blocks, vperp)
    y1 === nothing && return nothing
    gbar0 += lapbar
    c0 -= lapbar / 2
    if !isone(p)
        hand = _soft_handoff_factored(lap + w * (soft - lap), Tc, pair, v1, lam1, centre)
        gbar0 += 1 - p
        c0 += hand.c0
        append!(cw, hand.wts)
        append!(ca, hand.as)
    end
    G0 = _SoftGamma(c0, F0, blocks, vcat([lam1bar, -1.0], cw), vcat([v1, y1], ca),
        vcat([v1, v1], ca))
    return _soft_factored_close!(thetabar, G, z0, gbar0, G0, zbar0, F0, blocks)
end

"""
`_soft_handoff_dense!` in the factorized reverse's terms: the floored Laplace
term's share of the mode curvature's cotangent as a multiple of its inverse
(`c0`) and low-rank terms (`wts`, each on `as[k] as[k]'`): its floored
eigenvalues', those below the floor's top (`lambda1` and `centre`'s), and the
hand-off's own derivative, `(R - T_c) (d1 v1 v1' + d2 v2 v2')`.
"""
function _soft_handoff_factored(R::Float64, Tc::Float64, pair, v1::Vector{Float64},
    lam1::Float64, centre)
    q = 1 - pair.p
    top = _laplace_soft_node_curvature_floor_top()
    wts, as = Float64[], Vector{Float64}[]
    c = R - Tc
    a1 = (lam1 < top ? -(q / 2) * _soft_floor_logratio_slope(lam1) : 0.0) + c * pair.d1
    iszero(a1) || (push!(wts, a1); push!(as, v1))
    for (k, mu) in enumerate(centre.values)
        push!(wts, -(q / 2) * _soft_floor_logratio_slope(mu))
        push!(as, centre.vectors[:, k])
    end
    if !iszero(c * pair.d2)
        push!(wts, c * pair.d2)
        push!(as, pair.v2)
    end
    return (c0=-q / 2, wts=wts, as=as)
end

"""
A node's share of `_laplace_soft_quadrature_reverse_factored` where its
complement's floor binds: `node.low` holds the complement's eigenpairs `mu_k,
w_k` below the floor's top, and the forward took the step `s = N g`, `N = Pb +
sum_k (1 / f(mu_k) - 1 / mu_k) w_k w_k'` (`Pb = Mb^-1 - q q' / beta`), and the
logdet `logdet Mb + log beta + sum_k (log f(mu_k) - log mu_k)`. With `zzbar`
the stepped point's cotangent and `t = Pb zzbar`, the gradient in the
complement's curvature `C` is, in the unit's coordinates,

    Lbar (Pb + sum_k phi'(mu_k) w_k w_k') - sym(t s0')
      + sum_jk [delta]_jk (w_j' Nbar w_k) w_j w_k' - sum_k delta_k 2 sym(w_k r_k'),

`Lbar = -hbar / 2`, `phi = log f - log`, `delta = 1/f - 1/mu` and `[delta]` its
divided difference, `Nbar = sym(zzbar g')`, `s0 = Pb g`, and `r_k = (C_H -
mu_k)^-1` of `Nbar w_k`'s part off `v1` and the `w` (`_soft_high_solve`): the
floor's Daleckii-Krein adjoint in low rank, the dense reverse's
`_soft_node_floored_curvature_adjoint` without the dense eigenbasis. `g`'s
cotangent is `N zzbar`, and `v1`'s, through the projection, `-s (v1'zzbar) -
(N zzbar)(v1'g) - 2 Bbar Mb v1`, the dense reverse's basis term in the unit's
coordinates. Returns the node point's cotangent from the trace and gradient
terms (`ub`) and `v1`'s (`v1`), or `nothing` where a solve fails.
"""
function _soft_floored_node_reverse!(thetabar::Vector{Float64}, G, node,
    zzbar::Vector{Float64}, t::Vector{Float64}, hbar::Float64, hz::Float64,
    v1::Vector{Float64}, blocks::Vector{CTSEMLaplaceBlock})
    low, g, Mb = node.low, node.rgrad, node.Mb
    q, beta, s, s0 = node.q, node.beta, node.s, node.s0
    W, mu = low.vectors, low.values
    k = length(mu)
    Lbar = -hbar / 2
    aw = [dot(view(W, :, i), zzbar) for i in 1:k]
    gw = [dot(view(W, :, i), g) for i in 1:k]
    gap = [_soft_floor_inverse_gap(m) for m in mu]
    rbar = copy(t)
    for i in 1:k
        rbar .+= view(W, :, i) .* (gap[i] * aw[i])
    end
    wts, as, bs = [-1.0], [s0], [t]
    for i in 1:k
        wi = W[:, i]
        push!(wts, Lbar * _soft_floor_logratio_slope(mu[i]))
        push!(as, wi)
        push!(bs, wi)
        for i2 in i:k
            c = _soft_floor_inverse_gap_divided(mu[i], mu[i2]) *
                (aw[i] * gw[i2] + gw[i] * aw[i2]) / 2
            iszero(c) && continue
            push!(wts, i == i2 ? c : 2 * c)
            push!(as, wi)
            push!(bs, W[:, i2])
        end
    end
    Z = hcat(v1, W)
    for i in 1:k
        r = _soft_high_solve(Mb, blocks, Z, mu[i], (zzbar .* gw[i] .+ g .* aw[i]) ./ 2)
        r === nothing && return nothing
        push!(wts, -2 * gap[i])
        push!(as, W[:, i])
        push!(bs, r)
    end
    # Lbar Pb is `Lbar Mb^-1` and `-(Lbar / beta) q q'`.
    Gb = _SoftGamma(Lbar, node.Fb, blocks, vcat(-Lbar / beta, wts), vcat([q], as),
        vcat([q], bs))
    ub = _laplace_soft_quadrature_vjp!(thetabar, G, node.ub, hbar - hz, rbar, Gb)
    ub === nothing && return nothing
    # Pb Mb v1 = v1 - q / beta.
    Mbv = _soft_block_mulvec(Mb, blocks, v1)
    BMv = Lbar .* (v1 .- q ./ beta)
    for (wt, a, b) in zip(wts, as, bs)
        BMv .+= (wt / 2) .* (a .* dot(b, Mbv) .+ b .* dot(a, Mbv))
    end
    return (ub=ub, v1=.-(s .* dot(v1, zzbar)) .- (rbar .* dot(v1, g)) .- 2 .* BMv)
end

"""`_laplace_soft_quadrature_close!` on a factorization: the mode's own terms,
then `dz0 = M0^-1 d(grad g)/dtheta` by a block solve."""
function _soft_factored_close!(thetabar, G, z0, gbar0, Gamma0::_SoftGamma, zbar0, F0,
    blocks)
    zb = _laplace_soft_quadrature_vjp!(thetabar, G, z0, gbar0, nothing, Gamma0)
    zb === nothing && return nothing
    zbar0 .+= zb
    beta = _soft_solve(F0, blocks, zbar0)
    _laplace_soft_quadrature_vjp!(thetabar, G, z0, 0.0, beta, nothing) === nothing &&
        return nothing
    return thetabar
end

"""
    _laplace_soft_quadrature_unit_adjoint(laplace, U, theta)

Unit `U`'s soft-quadrature term's gradient by `_laplace_soft_quadrature_reverse`, in the unit's own
coordinates or, for a filter-integrating objective, the joint ones; `nothing`
where the reverse pass does not apply.
"""
function _laplace_soft_quadrature_unit_adjoint(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64})
    st = _laplace_soft_quadrature_setup(laplace, U, theta, laplace.modes[U])
    st === nothing && return nothing
    if _LAPLACE_SOFT_QUADRATURE_FACTORED[]
        g = _laplace_soft_quadrature_reverse_factored(laplace, st.z0, st.objf, st.curvb,
            st.blocks, st.G, length(theta))
        g === nothing || return g
    end
    return _laplace_soft_quadrature_reverse(laplace, st.z0, st.objf, st.curvf, st.G,
        length(theta))
end

"""
    _laplace_soft_quadrature_setup(laplace, U, theta, uhat)

What the soft-direction quadrature's reverse pass reads at unit `U`'s mode `uhat`: the
coordinates `z0` -- the unit's own, or for an objective whose filter integrates
deviations the joint ones, the deviations at their modes -- the unit objective
`objf` and its curvature there, as a dense matrix (`curvf`) and as a block
matrix (`curvb`) on `blocks`, and the passes' `G` (`_SoftQuadratureThetaGradient`);
`nothing` where the unit has no coordinate or a member cannot be evaluated.
Shared by the soft-quadrature term's gradient
(`_laplace_soft_quadrature_unit_adjoint`) and a mode's fade in its unit's sum
(`_laplace_mode_fade`).
"""
function _laplace_soft_quadrature_setup(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, uhat::Vector{Float64})
    spec = laplace.spec
    npar = length(theta)
    isempty(uhat) && return nothing
    members = laplace.units.members[U]
    Ls = _laplace_popchols(theta, spec)
    dL = _laplace_level_chol_derivatives(theta, spec)
    positions = [_laplace_level_positions(spec, l) for l in eachindex(spec.levels)]
    aws = _laplace_workspace!(laplace, Float64, npar)
    if _laplace_joint_hybrid(laplace)
        modes = _HybridModeHook{Float64}(length(members))
        r = _laplace_unit_loglik_gradient(laplace, U, theta, Ls, uhat, aws,
            eachindex(members), nothing, _HYBRID_PROFILE, modes)
        isfinite(r.value) || return nothing
        layout = _hybrid_layout(length(uhat), modes.q)
        z0 = zeros(Float64, layout.n)
        z0[1:layout.d] .= uhat
        for m in eachindex(members), c in 1:layout.q[m]
            z0[layout.offs[m] + c] = modes.dhat[m][c]
        end
        objf = let layout = layout
            zz -> _hybrid_joint_objective_gradient(laplace, U, theta, Ls, zz, aws, layout)
        end
        # `let` wherever a closure captures a name both branches assign, or the
        # name is boxed.
        curvb = let layout = layout
            zz -> _hybrid_joint_curvature(laplace, U, theta, Ls, zz, layout)
        end
        curvf = let curvb = curvb
            zz -> curvb(zz).diag[1]
        end
        blocks = [CTSEMLaplaceBlock(0, layout.n, collect(eachindex(members)), 1, Int[])]
    else
        layout = nothing
        z0 = copy(uhat)
        blocks = laplace.units.blocks[U]
        objf = zz -> _laplace_unit_objective_gradient(laplace, U, theta, Ls, zz, aws)
        curvb = zz -> _laplace_unit_curvature(laplace, U, theta, Ls, zz)
        curvf = let curvb = curvb, blocks = blocks
            zz -> _laplace_block_dense(curvb(zz), blocks, length(zz))
        end
    end
    G = _SoftQuadratureThetaGradient(laplace, Int(U), theta, Ls, dL, positions, layout)
    return (z0=z0, objf=objf, curvf=curvf, curvb=curvb, blocks=blocks, G=G)
end

"""
    _laplace_mode_fade(laplace, U, theta, uhat; gradient=false)

The smallest eigenvalue `lam` of unit `U`'s curvature at its mode `uhat`, in
the coordinates the soft-direction quadrature decides on (`_laplace_soft_quadrature_setup`), and with
`gradient` its derivative with respect to the raw vector, the mode's own
movement included: `v' dM v` along its eigenvector, the soft-direction quadrature's closing
pass seeded with `v v'` (`_laplace_soft_quadrature_close!`). What fades a mode out of its
unit's sum at a fold (`_laplace_mode_sum`). `nothing` where the unit cannot be
set up or a pass fails.
"""
function _laplace_mode_fade(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, uhat::Vector{Float64}; gradient::Bool=false)
    geo = _laplace_modes_geometry(laplace, U, theta, [uhat])
    geo === nothing && return nothing
    m = geo.geos[1]
    if isempty(m.low.values)
        # Above the fade's band the geometry keeps no pair: the smallest from
        # the factorization, by inverse iteration.
        m.F === nothing && return nothing
        eig = _soft_smallest_eigenpair(m.M, m.blocks, m.F)
        eig === nothing && return nothing
        lam, v1 = eig.lambda, eig.v
    else
        lam, v1 = m.low.values[1], m.low.vectors[:, 1]
    end
    gradient || return (lam=lam, grad=nothing)
    npar = length(theta)
    lam > 0 || return (lam=lam, grad=zeros(Float64, npar))
    grad = _laplace_mode_close(laplace, U, theta, uhat, m, 0.0,
        (w=[1.0], v=[collect(Float64, v1)]), zeros(Float64, length(v1)))
    grad === nothing && return nothing
    return (lam=lam, grad=grad)
end

"""
    _laplace_mode_lowest(M, blocks, d)

The eigenpairs of a maximum's curvature `M` (a block matrix on `blocks`, width
`d`) below `_LAPLACE_MODE_FADE`, the only ones its fade in the unit's
combination reads (`_laplace_fade_weight` is one above them): from the blocks
(`_laplace_block_lowest`), or by a dense decomposition where that declines.
`nothing` where neither gives finite values.
"""
function _laplace_mode_lowest(M::CTSEMBlockMatrix{Float64},
    blocks::Vector{CTSEMLaplaceBlock}, d::Integer)
    low = _laplace_block_lowest(M, blocks, _LAPLACE_MODE_FADE)
    low === nothing || return low
    E = _ctsem_symeig(_dense_sym(Matrix{Float64}(_laplace_block_dense(M, blocks, d))))
    all(isfinite, E.values) || return nothing
    n = count(<(_LAPLACE_MODE_FADE), E.values)
    return (values=E.values[1:n], vectors=E.vectors[:, 1:n])
end

"""
    _laplace_modes_geometry(laplace, U, theta, modes)

Unit `U`'s maxima `modes` as their combination reads them
(`_laplace_mode_sum`), in the soft-direction quadrature's coordinates
(`_laplace_soft_quadrature_setup`): for each, its point `z0`, the unit objective `g`
there, its curvature `M` as a block matrix on `blocks`, that curvature's
factorization `F` (`nothing` where it is not positive definite) and its
eigenpairs below the fade's band, `low` (`_laplace_mode_lowest`) (`geos`);
for each pair, the
valley between them, the lowest `g` on the segment between them
(`valley[k, j]`), and where on the segment it lies, as the fraction of the way
from `k` (`vt[k, j]`). Numbers only, since the setup's closures hold the
calling task's workspace. `nothing` where a mode's quadratic cannot be had.

The valley is the segment's minimum (`_laplace_segment_valley`), and at it the
valley's derivative is the one its point gives with the point held, which is
what `_laplace_mode_sum_gradient!` reads.

Never a whole eigendecomposition: the fade reads only the eigenvalues under
its band, and its reverse their vectors and solves with `M`. A nested unit's
curvature made dense and decomposed by Jacobi was its width cubed at each
maximum and evaluation: on the affect pilot's persons in studies, two
maxima in a study of 200 persons was Jacobi on 2,200 coordinates, and a fit's
setup took 44 minutes, mostly on one thread.
"""
function _laplace_modes_geometry(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, modes::AbstractVector)
    K = length(modes)
    geos = Vector{Any}(undef, K)
    objf = nothing
    for k in 1:K
        st = _laplace_soft_quadrature_setup(laplace, U, theta, modes[k])
        st === nothing && return nothing
        k == 1 && (objf = st.objf)
        g = Float64(st.objf(st.z0).value)
        # A copy: the curvature is the slot's scratch.
        M0 = _laplace_copy_blockmatrix(st.curvb(st.z0))
        for D in M0.diag
            _laplace_symmetrise!(D)
        end
        (isfinite(g) && all(D -> all(isfinite, D), M0.diag) &&
            all(row -> all(C -> all(isfinite, C), row), M0.coupling)) || return nothing
        low = _laplace_mode_lowest(M0, st.blocks, length(st.z0))
        low === nothing && return nothing
        geos[k] = (z0=copy(st.z0), g=g, M=M0, blocks=st.blocks,
            F=_soft_shifted_factor(M0, st.blocks, 0.0), low=low)
    end
    valley = fill(Inf, K, K)
    vt = zeros(Float64, K, K)
    for k in 1:K, j in (k + 1):K
        h = let objf = objf, zk = geos[k].z0, zj = geos[j].z0
            t -> _laplace_segment_value(objf, zk, zj, t)
        end
        v = _laplace_segment_valley(h, geos[k].g, geos[j].g)
        valley[k, j] = valley[j, k] = v.value
        vt[k, j] = v.t
        vt[j, k] = 1 - v.t
    end
    return (geos=geos, valley=valley, vt=vt)
end

"""
    _laplace_segment_valley(h, gk, gj)

The valley between two maxima of heights `gk` and `gj` at the ends of a
segment, `h(t)` the objective at the fraction `t` of the way from the first:
the lowest of the seven interior points `_laplace_modes_separated` reads, and
where it may fade either maximum (less than `_LAPLACE_MODE_DEPTH` below the
lower), the lowest of the segment's minima at every dip those points show,
each refined between its point's neighbours (`_laplace_segment_min`).
`(value, t)`.

Not the lowest point alone: seven points are a minimum of seven smooth
functions of the parameters, kinked wherever two of them cross. On the affect
pilot a unit's valley moved from the point at 3/4 to the one at 7/8 just where
a run's certification stalled; its lower maximum's fade and share bent there,
and the Newton step was refused at every radius. Nor the dip of the lowest
point alone, refined: where two dips lie on the segment the lowest point can
pass from one to the other while the deeper stays deeper, and the valley would
jump between their minima. Refined at every dip it moves smoothly, except
where two dips' own minima cross, a bend of the minimum's kind. A dip narrower
than the points' spacing can lie between two of them, unseen until it
reaches one; every dip an eighth of the segment wide is seen.
"""
function _laplace_segment_valley(h, gk::Float64, gj::Float64)
    hs = Float64[h(i / 8) for i in 1:7]
    lo, i0 = findmin(hs)
    at = i0 / 8
    isfinite(lo) || return (value=lo, t=at)
    # A dip deeper than this fades neither maximum, and refining it only
    # deepens it; where the lowest point is one, so is the valley.
    reach = min(gk, gj) - _LAPLACE_MODE_DEPTH
    lo > reach || return (value=lo, t=at)
    for i in 1:7
        hs[i] > reach || continue
        left = i == 1 ? gk : hs[i - 1]
        right = i == 7 ? gj : hs[i + 1]
        (hs[i] <= left && hs[i] <= right) || continue
        m = _laplace_segment_min(h, (i - 1) / 8, i / 8, (i + 1) / 8, hs[i])
        if m.value <= lo
            lo, at = m.value, m.t
        end
    end
    return (value=lo, t=at)
end

# `g` at the fraction `t` of the way from `zk` to `zj`, `-Inf` where it is not
# finite: separate, as `_laplace_modes_separated` reads it.
function _laplace_segment_value(objf, zk::Vector{Float64}, zj::Vector{Float64}, t::Float64)
    v = Float64(objf(zk .+ t .* (zj .- zk)).value)
    return isfinite(v) ? v : -Inf
end

"""
    _laplace_segment_min(h, a, x, b, hx)

The minimum of `h` on `[a, b]` from `x` inside it, `h(x) = hx` no higher than
at either end: Brent's method, golden sections and parabolic steps, to
`sqrt(eps)` in `t`, the closest a minimum's place can be read from its values.
`(t, value)`; `value` is `-Inf` where `h` was not finite at a trial.
"""
function _laplace_segment_min(h, a::Float64, x::Float64, b::Float64, hx::Float64)
    golden = 0.3819660112501051
    tol = sqrt(eps(Float64))
    w = v = x
    hw = hv = hx
    d = e = 0.0
    for _ in 1:100
        mid = (a + b) / 2
        tol1 = tol * abs(x) + 1e-12
        abs(x - mid) <= 2 * tol1 - (b - a) / 2 && break
        parabolic = false
        if abs(e) > tol1
            r = (x - w) * (hx - hv)
            q = (x - v) * (hx - hw)
            p = (x - v) * q - (x - w) * r
            q = 2 * (q - r)
            q > 0 && (p = -p)
            q = abs(q)
            if abs(p) < abs(q * e / 2) && p > q * (a - x) && p < q * (b - x)
                e, d = d, p / q
                (x + d - a < 2 * tol1 || b - x - d < 2 * tol1) &&
                    (d = copysign(tol1, mid - x))
                parabolic = true
            end
        end
        if !parabolic
            e = x >= mid ? a - x : b - x
            d = golden * e
        end
        u = abs(d) >= tol1 ? x + d : x + copysign(tol1, d)
        hu = h(u)
        isfinite(hu) || return (t=u, value=-Inf)
        if hu <= hx
            u >= x ? (a = x) : (b = x)
            v, hv, w, hw, x, hx = w, hw, x, hx, u, hu
        else
            u < x ? (a = u) : (b = u)
            if hu <= hw || w == x
                v, hv, w, hw = w, hw, u, hu
            elseif hu <= hv || v == x || v == w
                v, hv = u, hu
            end
        end
    end
    return (t=x, value=hx)
end

"""
    _laplace_mode_point_gradient(laplace, U, theta, uhat, z)

Unit `U`'s objective's gradient with respect to the raw vector and to the
coordinates at the point `z` of the soft-direction quadrature's coordinates, set up at its
maximum `uhat` (`_laplace_soft_quadrature_setup`): `(theta, z)`, or `nothing` where it
cannot be had. What a valley between two maxima moves by (`_laplace_mode_sum`).
"""
function _laplace_mode_point_gradient(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, uhat::Vector{Float64}, z::Vector{Float64})
    st = _laplace_soft_quadrature_setup(laplace, U, theta, uhat)
    st === nothing && return nothing
    r = st.G(z)
    (r === nothing || !all(isfinite, r.theta) || !all(isfinite, r.z)) && return nothing
    return r
end

"""
    _laplace_mode_close(laplace, U, theta, uhat, geo, gbar, Mbar, zbar)

The derivative with respect to the raw vector of `gbar g + tr(Mbar M) +
zbar' z0` at unit `U`'s mode `uhat`, in the soft-direction quadrature's coordinates
(`_laplace_soft_quadrature_setup`), the mode's own movement included: the
soft-direction quadrature's closing pass on the curvature's factorization
(`_soft_factored_close!`), `geo` the mode's entry in `_laplace_modes_geometry`.
`Mbar` is `sum_i w_i v_i v_i'`, as `(w, v)`, the fading eigenvalues' seeds
(`_laplace_mode_seeds`), and the mode's movement is a block solve: nothing
`d x d` is formed. `nothing` where the curvature is not positive definite, a
pass fails or the result is not finite.
"""
function _laplace_mode_close(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, uhat::Vector{Float64}, geo, gbar::Float64, Mbar,
    zbar::AbstractVector{Float64})
    geo.F === nothing && return nothing
    st = _laplace_soft_quadrature_setup(laplace, U, theta, uhat)
    st === nothing && return nothing
    Gamma = _SoftGamma(0.0, geo.F, geo.blocks, collect(Float64, Mbar.w),
        Vector{Float64}[collect(Float64, v) for v in Mbar.v],
        Vector{Float64}[collect(Float64, v) for v in Mbar.v])
    grad = _soft_factored_close!(zeros(Float64, length(theta)), st.G, st.z0, gbar,
        Gamma, collect(Float64, zbar), geo.F, geo.blocks)
    (grad === nothing || !all(isfinite, grad)) && return nothing
    return grad
end
