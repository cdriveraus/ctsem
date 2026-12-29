"""
A row's categorical items conditioned on together.

A row with one categorical item is conditioned on exactly by the scalar update
(`_ekf_binary_update!`). With several, applying them one at a time projects the
state to a Gaussian after each, and the projections compound: on the affect
pilot's rows of up to fourteen censored items on two to five directions the
one pass erred by 0.01 nats a row on average and up to 2 in a row, and on
simulated rows of binary, ordinal and censored items at a predictor sd of 4 by
0.03 to 0.14 (`review/CATEGORICAL-row-update-item-order-against-exact-2026-12-28.md`).
So a row of two or more is integrated as one:

    x̃ = x - x̄ ~ N(0, P),  η = η̄ + Λ x̃ (+ a dispersion term per item),
    Z = ∫ N(z; 0, I) ∏ p(y_i | η_i(z)) dz,   η(z) = η̄ + G z,

in coordinates `z` of the states the row's items load, `Q`, whitened by the
factor `L` of their covariance (`G = Λ[:, Q] L`), with a coordinate more for
each count's dispersion and Wiener item's drift variability, which the scalar
update adds to the predictor's variance (`_count_dispersion`). The integral is
a sparse grid (Smolyak's, on Gauss-Hermite rules) placed at the one pass's
posterior in those coordinates and scaled by its covariance's factor; no mode
search, so the rule is an explicit smooth function of the row and its
derivatives are plain. The state is then updated from the coordinates'
posterior moments: `x = x̄ + B m_z`, `P = P - B (I - V_z) B'`, with `B` the
state's covariance with the coordinates.

The forward (`_jr_forward!`) and its reverse (`_jr_reverse!`) are written once,
generic in the number type: the filter runs them at `Float64`, the second-order
sweep at its jets (`_tan_joint_row!`), so there is no transcription with
tangents to keep in step. The pointwise likelihoods and their partials are the
engine's own (`_category_loglikelihood`, `_category_floor_partials!`), and so
are the one pass's moments and their Jacobian (`_binary_moments`,
`_binary_moment_jacobian`), so every measurement kind is covered as the scalar
update covers it.

The model's measurement rule says whether a row is integrated so, and on what
grid (`CTSEMMeasurementRule.joint`): 0, the default, applies the items one at
a time; a level of 1 or more integrates the row on that level's grid, or on
the largest level below it whose nodes fit a budget of 400. Level 3 is exact
to total degree 7: 7 nodes on one coordinate, 105 on three, 341 on five.
Measured on 1183 of the affect pilot's rows against Genz's box probability,
level 3 on five coordinates erred 2.5e-4 nats a row on average and at most
0.024, level 2 1.3e-3; the one pass 0.014 and at most 1.0
(`scripts/categorical-joint-row-update-all-kinds-2026-12/`). R sets it for the
refined fit and the categorical check (`categorical_joint`).

A censored item's interval on the latent response is the same at every node,
so it is placed once per row (`_jr_censored_prepare!`) and the node loop
reads it (`_jr_node_loglik`, `_jr_node_partial!`); its extras' cotangents are
summed over the nodes and mapped once (`_jr_censored_extras!`). Every other
kind takes the engine's pointwise functions at each node.
"""

# The most nodes a row's grid may take: its level is lowered until it fits.
const _CTSEM_JOINT_ROW_NODES = 400

"""A row's sparse grid on `r` coordinates: nodes `U` (`r x N`), weights `w`
against the standard normal, and `|u|^2 / 2` at each node."""
struct _JointGrid
    U::Matrix{Float64}
    w::Vector{Float64}
    uu::Vector{Float64}
end

# By the level asked for and the number of coordinates. Read without the
# lock: a miss builds a new table and replaces the old one whole, so a reader
# holds one or the other.
const _JOINT_GRIDS = Ref(Matrix{Union{Nothing,_JointGrid}}(nothing, 0, 0))
const _JOINT_GRID_LOCK = ReentrantLock()

"""
Smolyak's sparse grid of level `ell` on `d` coordinates, on probabilists'
Gauss-Hermite rules of 1, 3, 5, ... nodes by the combination technique, nodes
merged: exact for polynomials of total degree `2 ell + 1` against the standard
normal. Some weights are negative.
"""
function _jr_smolyak(d::Int, ell::Int)
    q = d + ell
    acc = Dict{Vector{Float64},Float64}()
    rules = map(1:(ell + 1)) do i
        t, w = _gauss_hermite(2i - 1)
        (sqrt(2.0) .* t, w ./ sqrt(pi))
    end
    for idx in Iterators.product(ntuple(_ -> 1:(ell + 1), d)...)
        s = sum(idx)
        (q - d + 1 <= s <= q) || continue
        c = (-1)^(q - s) * binomial(d - 1, q - s)
        for nidx in Iterators.product((1:length(rules[i][1]) for i in idx)...)
            x = [rules[idx[j]][1][nidx[j]] for j in 1:d]
            wt = c * prod(rules[idx[j]][2][nidx[j]] for j in 1:d)
            # Plus zero, so a node at -0.0 merges with one at 0.0.
            key = round.(x; digits=12) .+ 0.0
            acc[key] = get(acc, key, 0.0) + wt
        end
    end
    keys_ = sort!(collect(keys(acc)))
    keep = [k for k in keys_ if abs(acc[k]) > 1e-15]
    U = Matrix{Float64}(undef, d, length(keep))
    w = Vector{Float64}(undef, length(keep))
    for (j, k) in enumerate(keep)
        U[:, j] = k
        w[j] = acc[k]
    end
    return U, w
end

"""The grid a row on `r` coordinates takes at `level` (`_JointGrid`): that
level's, or the largest below it within the node budget; built once."""
@inline function _joint_grid(r::Int, level::Int)
    table = _JOINT_GRIDS[]
    if level <= size(table, 1) && r <= size(table, 2)
        g = @inbounds table[level, r]
        g === nothing || return g
    end
    return _joint_grid_build(r, level)
end

@noinline function _joint_grid_build(r::Int, level::Int)
    level >= 1 || throw(ArgumentError("a joint row's grid level is at least 1"))
    lock(_JOINT_GRID_LOCK) do
        table = _JOINT_GRIDS[]
        if level <= size(table, 1) && r <= size(table, 2)
            g = table[level, r]
            g === nothing || return g
        end
        U, w = _jr_smolyak(r, 1)
        for ell in 2:level
            U2, w2 = _jr_smolyak(r, ell)
            length(w2) <= _CTSEM_JOINT_ROW_NODES || break
            U, w = U2, w2
        end
        uu = [sum(abs2, view(U, :, j)) / 2 for j in axes(U, 2)]
        g = _JointGrid(U, w, uu)
        new = Matrix{Union{Nothing,_JointGrid}}(nothing, max(level, size(table, 1)),
            max(r, size(table, 2)))
        for c in axes(table, 2), l in axes(table, 1)
            new[l, c] = table[l, c]
        end
        new[level, r] = g
        _JOINT_GRIDS[] = new
        return g
    end
end

"""
`(reach, dispersed)`: per manifest, the states its measurement Jacobian's row
can be nonzero on, and whether it carries a dispersion coordinate (a count or
Wiener item whose MANIFESTVAR cell can be nonzero, which the scalar update adds
to the predictor's variance). Read off the specification with every free cell
and every cell a transform writes at a nonzero probe, and the fixed ones at
their values: a state outside an item's reach is one no evaluation loads.
"""
function _ctsem_measurement_reach(sp)
    m = length(sp.manifesttype)
    probe = collect(range(0.31, step=0.013, length=length(sp.mutables)))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    for written in (sp.transform_indices, sp.predict_transforms_indices,
        sp.update_transforms_indices, sp.td_transforms_indices)
        for k in 1:min(length(written), length(probe))
            written[k] && (probe[k] = 0.29 + 0.007 * k)
        end
    end
    pars = CTSEMPars(probe, sp.parameter_axis)
    Jy = pars.Jy
    n = size(Jy, 2)
    reach = [Int[j for j in 1:n if !iszero(Jy[i, j])] for i in 1:m]
    dispersed = fill(false, m)
    for i in 1:m
        kind = _item_kind(sp, i)
        dispersed[i] = (kind == CTSEM_OBS_COUNT || kind == CTSEM_OBS_WIENER) &&
            hasproperty(pars, :MANIFESTVAR) && !iszero(pars.MANIFESTVAR[i, i])
    end
    return (reach, dispersed)
end

"""Grow `st` to hold `k` items, `n` states, `r` coordinates and `N` nodes."""
function _jr_capacity!(st::CTSEMJointRowStore{T}, k::Int, n::Int, r::Int,
    N::Int) where {T}
    if k > st.ck || n > st.cn || r > st.cr
        ck, cn, cr = max(k, st.ck), max(n, st.cn), max(r, st.cr)
        st.ck, st.cn, st.cr = ck, cn, cr
        resize!(st.kinds, ck)
        resize!(st.ys, ck)
        while length(st.taus) < ck
            push!(st.taus, T[])
            push!(st.taubar, T[])
            push!(st.pJ, zeros(T, 0, 0))
            push!(st.Jf, zeros(T, 0, 0))
        end
        st.lam = zeros(T, ck, cn)
        st.mu = zeros(T, ck)
        st.dcol = zeros(Int, ck)
        st.sig = zeros(T, ck)
        st.x0 = zeros(T, cn)
        st.P0 = zeros(T, cn, cn)
        st.eta = zeros(T, ck)
        st.G = zeros(T, ck, cr)
        st.L = zeros(T, cn, cn)
        st.B = zeros(T, cn, cr)
        st.m = zeros(T, cr)
        st.V = zeros(T, cr, cr)
        st.C = zeros(T, cr, cr)
        st.mz = zeros(T, cr)
        st.Vz = zeros(T, cr, cr)
        st.pm = zeros(T, cr, ck)
        st.pV = zeros(T, cr, cr, ck)
        st.pc = zeros(T, cr, ck)
        st.pa = zeros(T, ck)
        st.pb = zeros(T, ck)
        st.poff = zeros(T, ck)
        st.pv = zeros(T, ck)
        st.pfloor = fill(true, ck)
        st.cform = zeros(Int, ck)
        st.clo, st.chi, st.csd, st.cconst = zeros(T, ck), zeros(T, ck), zeros(T, ck),
            zeros(T, ck)
        st.clopen, st.chopen = fill(false, ck), fill(false, ck)
        st.csum = zeros(T, 3, ck)
        st.etabar = zeros(T, ck)
        st.Gbar = zeros(T, ck, cr)
        st.lambar = zeros(T, ck, cn)
        st.mubar = zeros(T, ck)
        st.sigbar = zeros(T, ck)
        st.v1, st.v2, st.v3, st.v4, st.v5 =
            zeros(T, cr), zeros(T, cr), zeros(T, cr), zeros(T, cr), zeros(T, cr)
        st.R1, st.R2, st.R3, st.R4 =
            zeros(T, cr, cr), zeros(T, cr, cr), zeros(T, cr, cr), zeros(T, cr, cr)
        st.N1, st.N2, st.N3 = zeros(T, cn, cr), zeros(T, cn, cr), zeros(T, cn, cr)
        st.cN = 0
    end
    if N > st.cN || size(st.Z, 1) < st.cr
        st.cN = max(N, st.cN)
        st.Z = zeros(T, st.cr, st.cN)
        st.lg = zeros(T, st.cN)
    end
    return st
end

"""
Set `st` up for a row of the categorical manifests `items`, in the order they
are applied, on `n` states, integrated on a grid of `level`: the states they
load, `Q`, and each item's dispersion coordinate; their count `r` with `Q`'s.
"""
function _jr_prepare!(st::CTSEMJointRowStore{T}, items, n::Int, reach,
    dispersed, level::Int) where {T}
    k = length(items)
    Q = st.Q
    empty!(Q)
    nd = 0
    @inbounds for i in items
        for j in reach[i]
            j in Q || push!(Q, j)
        end
        dispersed[i] && (nd += 1)
    end
    sort!(Q)
    q = length(Q)
    r = q + nd
    N = r == 0 ? 0 : length(_joint_grid(r, level).w)
    _jr_capacity!(st, k, n, r, N)
    st.k, st.n, st.q, st.r, st.N = k, n, q, r, N
    st.level = level
    d = q
    @inbounds for (j, i) in enumerate(items)
        st.dcol[j] = dispersed[i] ? (d += 1) : 0
    end
    return st
end

"""
`L L' = A[idx, idx]` (`idx === nothing`: `A[1:p, 1:p]`), lower, by columns; a
pivot at or under `rel` times its diagonal element, or the variance floor,
leaves its column zero, a direction with no variance.
"""
function _jr_chol!(L::AbstractMatrix{T}, A::AbstractMatrix{T}, idx, p::Int,
    rel::Float64) where {T}
    ix(a) = idx === nothing ? a : @inbounds(idx[a])
    @inbounds for j in 1:p
        ajj = A[ix(j), ix(j)]
        s = ajj
        for c in 1:(j - 1)
            s -= L[j, c] * L[j, c]
        end
        for i in 1:(j - 1)
            L[i, j] = zero(T)
        end
        if _primal(s) > max(rel * _primal(ajj), _CTSEM_MIN_VARIANCE[])
            d = sqrt(s)
            L[j, j] = d
            for i in (j + 1):p
                t = A[ix(i), ix(j)]
                for c in 1:(j - 1)
                    t -= L[i, c] * L[j, c]
                end
                L[i, j] = t / d
            end
        else
            for i in j:p
                L[i, j] = zero(T)
            end
        end
    end
    return L
end

"""
`Abar`, `p x p` and symmetric, the cotangent of `A` in `L = chol(A)` given
`Lbar`'s lower triangle: `sym(L^{-T} Φ(L' Lbar) L^{-1})`, Φ the lower
triangle with its diagonal halved. A dead pivot's row and column of `L^{-1}`
are taken as zero. `W1`, `W2` scratch, `p x p` at least.
"""
function _jr_chol_reverse!(Abar::AbstractMatrix{T}, L::AbstractMatrix{T},
    Lbar::AbstractMatrix{T}, p::Int, W1::AbstractMatrix{T},
    W2::AbstractMatrix{T}) where {T}
    @inbounds begin
        # W1 = Φ(L' Lbar).
        for b in 1:p, a in 1:p
            if a < b
                W1[a, b] = zero(T)
                continue
            end
            t = zero(T)
            for c in a:p
                t += L[c, a] * Lbar[c, b]
            end
            W1[a, b] = a == b ? t / 2 : t
        end
        # W2 = L^{-T} W1: L' W2 = W1, by back substitution down each column.
        for b in 1:p
            for a in p:-1:1
                t = W1[a, b]
                for c in (a + 1):p
                    t -= L[c, a] * W2[c, b]
                end
                d = L[a, a]
                W2[a, b] = iszero(_primal(d)) ? zero(T) : t / d
            end
        end
        # W1 = W2 L^{-1}: W1 L = W2, along each row.
        for a in 1:p
            for b in p:-1:1
                t = W2[a, b]
                for c in (b + 1):p
                    t -= W1[a, c] * L[c, b]
                end
                d = L[b, b]
                W1[a, b] = iszero(_primal(d)) ? zero(T) : t / d
            end
        end
        for b in 1:p, a in 1:p
            Abar[a, b] = (W1[a, b] + W1[b, a]) / 2
        end
    end
    return Abar
end

"""
The row's integral in its coordinates (the file's docstring): the one pass's
posterior `(m, V)` from the standard normal, the grid at `m + C u`, `C C' =
V`; the log likelihood, and the coordinates' posterior mean and covariance in
`st.mz`, `st.Vz`. `-Inf` where the row has no support. With `trace`, the one
pass's steps and its moments' Jacobians are kept for the reverse.
"""
function _jr_integrate!(st::CTSEMJointRowStore{T}, trace::Bool) where {T}
    k, r = st.k, st.r
    G, eta = st.G, st.eta
    m, V, C, mz, Vz = st.m, st.V, st.C, st.mz, st.Vz
    nodes, weights = _binary_rule()
    if r == 0
        # The items load nothing that varies: the likelihood at the means.
        ll = zero(T)
        @inbounds for i in 1:k
            ll += _category_loglikelihood(eta[i], st.ys[i], st.taus[i], st.kinds[i])
        end
        return ll
    end
    @inbounds for a in 1:r
        m[a] = zero(T)
        for b in 1:r
            V[a, b] = a == b ? one(T) : zero(T)
        end
    end
    c = st.v1
    @inbounds for j in 1:k
        a = eta[j]
        for p in 1:r
            a += G[j, p] * m[p]
        end
        b = zero(T)
        for p in 1:r
            acc = zero(T)
            for s in 1:r
                acc += V[p, s] * G[j, s]
            end
            c[p] = acc
            b += G[j, p] * acc
        end
        if trace
            for p in 1:r
                st.pm[p, j] = m[p]
                st.pc[p, j] = c[p]
                for s in 1:r
                    st.pV[p, s, j] = V[p, s]
                end
            end
            st.pa[j] = a
            st.pb[j] = b
        end
        st.pfloor[j] = true
        _primal(b) > _CTSEM_MIN_VARIANCE[] || continue
        if trace
            lz, off, v, J = _binary_moment_jacobian(a, b, st.ys[j], nodes, weights,
                st.taus[j], st.kinds[j], st.pJ[j])
            st.pJ[j] = J
        else
            lz, off, v = _binary_moments(a, sqrt(b), st.ys[j], nodes, weights,
                st.taus[j], st.kinds[j])
        end
        isfinite(_primal(lz)) || continue
        st.pfloor[j] = false
        if trace
            st.poff[j] = off
            st.pv[j] = v
        end
        shift = off / b
        shrink = (one(T) - v / b) / b
        for p in 1:r
            m[p] += c[p] * shift
        end
        for s in 1:r, p in s:r
            V[p, s] -= shrink * c[p] * c[s]
        end
        for s in 1:r, p in 1:(s - 1)
            V[p, s] = V[s, p]
        end
    end
    _jr_chol!(C, V, nothing, r, 0.0)
    grid = _joint_grid(r, st.level)
    U, w, uu = grid.U, grid.w, grid.uu
    N = st.N
    Z, lg = st.Z, st.lg
    Mx = -Inf
    @inbounds for jn in 1:N
        zz = zero(T)
        for a in 1:r
            za = m[a]
            for b in 1:a
                za += C[a, b] * U[b, jn]
            end
            Z[a, jn] = za
            zz += za * za
        end
        l = uu[jn] - zz / 2
        for i in 1:k
            η = eta[i]
            for a in 1:r
                η += G[i, a] * Z[a, jn]
            end
            l += _jr_node_loglik(st, i, η)
        end
        lg[jn] = l
        pl = Float64(_primal(l))
        (isfinite(pl) && pl > Mx) && (Mx = pl)
    end
    isfinite(Mx) || return T(-Inf)
    S = zero(T)
    @inbounds for a in 1:r
        mz[a] = zero(T)
    end
    @inbounds for jn in 1:N
        isfinite(_primal(lg[jn])) || continue
        e = w[jn] * exp(lg[jn] - Mx)
        S += e
        for a in 1:r
            mz[a] += e * Z[a, jn]
        end
    end
    _primal(S) > 0 || return T(-Inf)
    @inbounds for a in 1:r
        mz[a] /= S
        for b in 1:r
            Vz[a, b] = zero(T)
        end
    end
    @inbounds for jn in 1:N
        isfinite(_primal(lg[jn])) || continue
        e = w[jn] * exp(lg[jn] - Mx) / S
        for b in 1:r
            db = Z[b, jn] - mz[b]
            for a in b:r
                Vz[a, b] += e * (Z[a, jn] - mz[a]) * db
            end
        end
    end
    @inbounds for b in 1:r, a in 1:(b - 1)
        Vz[a, b] = Vz[b, a]
    end
    st.Mx = Mx
    st.S = S
    logZ = Mx + log(S)
    @inbounds for a in 1:r
        logZ += log(C[a, a])
    end
    return logZ
end

"""
The row's update (the file's docstring) from the state `x` and covariance
`P`, both overwritten, with `st` holding the row (`_jr_prepare!` and its
items' Jacobian rows, intercepts, extras, kinds and values); its log
likelihood, `-Inf` where it has none and nothing moved. Generic in `T`.
"""
function _jr_forward!(st::CTSEMJointRowStore{T}, x::AbstractVecOrMat{T},
    P::AbstractMatrix{T}, trace::Bool) where {T}
    k, n, q, r = st.k, st.n, st.q, st.r
    Q, dcol = st.Q, st.dcol
    x0, P0, L, G, B = st.x0, st.P0, st.L, st.G, st.B
    @inbounds for s in 1:n
        x0[s] = x[s]
        for t in 1:n
            P0[t, s] = P[t, s]
        end
    end
    @inbounds for j in 1:k
        e = st.mu[j]
        for s in 1:n
            e += st.lam[j, s] * x0[s]
        end
        st.eta[j] = e
    end
    _jr_chol!(L, P0, Q, q, 1e-12)
    @inbounds for j in 1:k
        for a in 1:r
            g = zero(T)
            if a <= q
                for b in a:q
                    g += st.lam[j, Q[b]] * L[b, a]
                end
            end
            G[j, a] = g
        end
        dcol[j] > 0 && (G[j, dcol[j]] = st.sig[j])
    end
    # B = P0[:, Q] L^{-T}: L B' = P0[Q, :], one state at a time.
    @inbounds for s in 1:n
        for a in 1:q
            t = P0[Q[a], s]
            for b in 1:(a - 1)
                t -= L[a, b] * B[s, b]
            end
            d = L[a, a]
            B[s, a] = iszero(_primal(d)) ? zero(T) : t / d
        end
        for a in (q + 1):r
            B[s, a] = zero(T)
        end
    end
    logZ = _jr_integrate!(st, trace)
    st.logZ = logZ
    (r == 0 || !isfinite(_primal(logZ))) && return logZ
    mz, Vz = st.mz, st.Vz
    BM = st.N1
    # x = x0 + B m_z; P = P0 - B (I - V_z) B', on the lower triangle and mirrored.
    @inbounds for s in 1:n
        acc = x0[s]
        for a in 1:r
            acc += B[s, a] * mz[a]
            t = B[s, a]
            for b in 1:r
                t -= B[s, b] * Vz[b, a]
            end
            BM[s, a] = t
        end
        x[s] = acc
    end
    @inbounds for s in 1:n, t in s:n
        acc = P0[t, s]
        for a in 1:r
            acc -= BM[t, a] * B[s, a]
        end
        P[t, s] = acc
    end
    @inbounds for s in 1:n, t in 1:(s - 1)
        P[t, s] = P[s, t]
    end
    return logZ
end

"""
The integral's reverse: from the cotangents of the log likelihood `lbar`, of
the coordinates' posterior mean `mzbar` and covariance `Vzbar`, the
cotangents of the predictors' means and loadings into `st.etabar`, `st.Gbar`,
and of each item's extras into `st.taubar`. Every node's pointwise partials
are taken again (`_category_floor_partials!`); the one pass is reversed from
its kept steps.
"""
function _jr_integrate_reverse!(st::CTSEMJointRowStore{T}, lbar::T,
    mzbar::AbstractVector{T}, Vzbar::AbstractMatrix{T}) where {T}
    k, r, N = st.k, st.r, st.N
    G, eta, Z, lg = st.G, st.eta, st.Z, st.lg
    m, C, mz, Vz = st.m, st.C, st.mz, st.Vz
    etabar, Gbar = st.etabar, st.Gbar
    @inbounds for i in 1:k
        etabar[i] = zero(T)
        for a in 1:r
            Gbar[i, a] = zero(T)
        end
        tb = st.taubar[i]
        resize!(tb, length(st.taus[i]))
        fill!(tb, zero(T))
        e = length(st.taus[i])
        Jf = st.Jf[i]
        size(Jf) == (3, 2 + e) || (st.Jf[i] = zeros(T, 3, 2 + e))
    end
    if r == 0
        @inbounds for i in 1:k
            Jf = st.Jf[i]
            fill!(Jf, zero(T))
            _category_floor_partials!(Jf, eta[i], st.ys[i], st.taus[i], st.kinds[i])
            etabar[i] += lbar * Jf[1, 1]
            tb = st.taubar[i]
            for t in eachindex(tb)
                tb[t] += lbar * Jf[1, 2 + t]
            end
        end
        return nothing
    end
    grid = _joint_grid(r, st.level)
    U, w = grid.U, grid.w
    mbar, zbar, d = st.v3, st.v4, st.v5
    @inbounds for i in 1:k, c in 1:3
        st.csum[c, i] = zero(T)
    end
    Cbar, Vs, Vbar = st.R2, st.R3, st.R4
    tv = zero(T)
    @inbounds for b in 1:r
        mbar[b] = zero(T)
        for a in 1:r
            Cbar[a, b] = zero(T)
            Vs[a, b] = Vzbar[a, b] + Vzbar[b, a]
            tv += Vzbar[a, b] * Vz[a, b]
        end
    end
    S, Mx = st.S, st.Mx
    @inbounds for jn in 1:N
        isfinite(_primal(lg[jn])) || continue
        p = w[jn] * exp(lg[jn] - Mx) / S
        q1 = zero(T)
        for a in 1:r
            d[a] = Z[a, jn] - mz[a]
            q1 += mzbar[a] * d[a]
        end
        q2 = zero(T)
        for b in 1:r, a in 1:r
            q2 += d[a] * Vzbar[a, b] * d[b]
        end
        lgbar = p * (lbar + q1 + q2 - tv)
        for a in 1:r
            t = mzbar[a]
            for b in 1:r
                t += Vs[a, b] * d[b]
            end
            zbar[a] = p * t - lgbar * Z[a, jn]
        end
        for i in 1:k
            η = eta[i]
            for a in 1:r
                η += G[i, a] * Z[a, jn]
            end
            ls = lgbar * _jr_node_partial!(st, i, η, lgbar)
            etabar[i] += ls
            for a in 1:r
                Gbar[i, a] += ls * Z[a, jn]
                zbar[a] += ls * G[i, a]
            end
        end
        for a in 1:r
            mbar[a] += zbar[a]
            for b in 1:a
                Cbar[a, b] += zbar[a] * U[b, jn]
            end
        end
    end
    for i in 1:k
        _jr_censored_extras!(st, i)
    end
    @inbounds for a in 1:r
        iszero(_primal(C[a, a])) || (Cbar[a, a] += lbar / C[a, a])
    end
    _jr_chol_reverse!(Vbar, C, Cbar, r, st.R1, Vs)
    # The one pass, last item first.
    cbar = st.v1
    @inbounds for j in k:-1:1
        st.pfloor[j] && continue
        b = st.pb[j]
        off, v = st.poff[j], st.pv[j]
        J = st.pJ[j]
        shift = off / b
        shrink = (one(T) - v / b) / b
        shiftbar = zero(T)
        shrinkbar = zero(T)
        for p in 1:r
            shiftbar += mbar[p] * st.pc[p, j]
        end
        for p in 1:r
            t = zero(T)
            for s in 1:r
                t += (Vbar[p, s] + Vbar[s, p]) * st.pc[s, j]
                shrinkbar -= st.pc[p, j] * Vbar[p, s] * st.pc[s, j]
            end
            cbar[p] = mbar[p] * shift - shrink * t
        end
        bb = b * b
        offbar = shiftbar / b
        bbar = -shiftbar * off / bb + shrinkbar * (-one(T) / bb + 2 * v / (bb * b))
        vbar = -shrinkbar / bb
        abar = offbar * J[2, 1] + vbar * J[3, 1]
        bbar += offbar * J[2, 2] + vbar * J[3, 2]
        if size(J, 2) > 2
            tb = st.taubar[j]
            for t in eachindex(tb)
                tb[t] += offbar * J[2, 2 + t] + vbar * J[3, 2 + t]
            end
        end
        # a = η̄_j + g'm; b = g'V g, directly; c = V g.
        etabar[j] += abar
        for p in 1:r
            g = G[j, p]
            Gbar[j, p] += abar * st.pm[p, j] + 2 * bbar * st.pc[p, j]
            mbar[p] += abar * g
            t = zero(T)
            for s in 1:r
                t += st.pV[p, s, j] * cbar[s]
            end
            Gbar[j, p] += t
        end
        for s in 1:r, p in 1:r
            Vbar[p, s] += bbar * G[j, p] * G[j, s] + cbar[p] * G[j, s]
        end
    end
    return nothing
end

"""
The row update's reverse at what `st` kept from its forward: `xbar`, `Pbar`,
the cotangents of the updated state and covariance, become those of the state
and covariance it was applied to; the log likelihood's is `llbar`. The items'
Jacobian rows', intercepts', extras' and dispersions' cotangents into
`st.lambar`, `st.mubar`, `st.taubar` and `st.sigbar`. Generic in `T`.
"""
function _jr_reverse!(st::CTSEMJointRowStore{T}, xbar::AbstractVecOrMat{T},
    Pbar::AbstractMatrix{T}, llbar::T) where {T}
    k, n, q, r = st.k, st.n, st.q, st.r
    Q, dcol = st.Q, st.dcol
    x0, L, G, B = st.x0, st.L, st.G, st.B
    mz, Vz = st.mz, st.Vz
    mzbar, Vzbar = st.v2, st.R1
    Bbar, BM, PB = st.N1, st.N2, st.N3
    if r > 0
        @inbounds for a in 1:r
            t = zero(T)
            for s in 1:n
                t += B[s, a] * xbar[s]
            end
            mzbar[a] = t
        end
        @inbounds for a in 1:r, s in 1:n
            t = B[s, a]
            for b in 1:r
                t -= B[s, b] * Vz[b, a]
            end
            BM[s, a] = t
            Bbar[s, a] = xbar[s] * mz[a]
        end
        # P = P0 - B M B', M = I - V_z: Bbar -= (Pbar + Pbar') B M, and
        # V_z's cotangent is B' Pbar B.
        @inbounds for a in 1:r, s in 1:n
            t = zero(T)
            u = zero(T)
            for v in 1:n
                t += (Pbar[s, v] + Pbar[v, s]) * BM[v, a]
                u += Pbar[s, v] * B[v, a]
            end
            Bbar[s, a] -= t
            PB[s, a] = u
        end
        @inbounds for b in 1:r, a in 1:r
            t = zero(T)
            for s in 1:n
                t += B[s, a] * PB[s, b]
            end
            Vzbar[a, b] = t
        end
    end
    # The integral's reverse takes R1 to R4 as scratch once it has read Vzbar.
    _jr_integrate_reverse!(st, llbar, mzbar, Vzbar)
    etabar, Gbar = st.etabar, st.Gbar
    # η̄_j = μ_j + λ_j'x0.
    @inbounds for j in 1:k
        st.mubar[j] = etabar[j]
        for s in 1:n
            st.lambar[j, s] = etabar[j] * x0[s]
            xbar[s] += st.lam[j, s] * etabar[j]
        end
        st.sigbar[j] = dcol[j] > 0 ? Gbar[j, dcol[j]] : zero(T)
    end
    q == 0 && return nothing
    # G[:, 1:q] = λ[:, Q] L.
    Lbar = st.R2
    W = st.N2
    @inbounds for a in 1:q, b in 1:q
        Lbar[b, a] = zero(T)
    end
    @inbounds for j in 1:k, a in 1:q
        gb = Gbar[j, a]
        for b in a:q
            st.lambar[j, Q[b]] += gb * L[b, a]
            Lbar[b, a] += st.lam[j, Q[b]] * gb
        end
    end
    # B[:, 1:q] = P0[:, Q] L^{-T}: W = Bbar L^{-1}, onto the cells read, and
    # Lbar -= W'B.
    @inbounds for s in 1:n
        for a in q:-1:1
            t = Bbar[s, a]
            for c in (a + 1):q
                t -= W[s, c] * L[c, a]
            end
            d = L[a, a]
            W[s, a] = iszero(_primal(d)) ? zero(T) : t / d
        end
        for a in 1:q
            Pbar[Q[a], s] += W[s, a]
        end
    end
    @inbounds for b in 1:q, a in b:q
        t = zero(T)
        for s in 1:n
            t += W[s, a] * B[s, b]
        end
        Lbar[a, b] -= t
    end
    # L = chol(P0[Q, Q]).
    Abar = st.R3
    _jr_chol_reverse!(Abar, L, Lbar, q, st.R4, st.R1)
    @inbounds for b in 1:q, a in 1:q
        Pbar[Q[a], Q[b]] += Abar[a, b]
    end
    return nothing
end

"""
    _ekf_joint_row!(ws, pars, data, obs_col, items, record)

The filter's update for a row's categorical manifests `items` (two or more, in
the order they are applied) together, from `ws.state` and `ws.P_predict`
(the row's Gaussian items' posterior); their log likelihood, or `nothing`
where the row has no support. A traced pass keeps the row in its record's
store for `_reverse_joint_row!`.
"""
function _ekf_joint_row!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, items, record)
    T = eltype(ws.state)
    n = ws.state_dim
    sp = ws.sp
    st = record === nothing ? ws.jointrow : record.jstore
    _jr_prepare!(st, items, n, ws.catreach, ws.catdispersed, sp.measurement.joint)
    prior = ws.catprior
    @inbounds for (j, i) in enumerate(items)
        for s in 1:n
            st.lam[j, s] = pars.Jy[i, s]
        end
        st.mu[j] = _ekf_categorical_offset(pars, i, prior, n)
        τ = _ordinal_thresholds!(ws, pars, i)
        kind = _item_kind(sp, i)
        _jr_item!(st, j, τ, kind, Float64(data[i, obs_col]))
    end
    logZ = _jr_forward!(st, ws.state, ws.P_predict.data, record !== nothing)
    if record !== nothing
        record.joint = true
        record.applied = length(items)
    end
    return isfinite(_primal(logZ)) ? logZ : nothing
end

"""
Item `j` of the row in `st`: its extras `τ` (copied), kind and value, and its
dispersion where it has a coordinate for one, a count's or a Wiener item's
first extra (`_count_dispersion`). A Wiener item's drift variability is then
its coordinate's, and its pointwise likelihood takes none.
"""
function _jr_item!(st::CTSEMJointRowStore{T}, j::Int, τ, kind::Int, y::Float64) where {T}
    tj = st.taus[j]
    resize!(tj, length(τ))
    @inbounds for t in eachindex(τ)
        tj[t] = τ[t]
    end
    st.kinds[j] = kind
    st.ys[j] = y
    if st.dcol[j] > 0
        st.sig[j] = _count_dispersion(tj, T)
        kind == CTSEM_OBS_WIENER && !isempty(tj) && (tj[1] = zero(T))
    else
        st.sig[j] = zero(T)
    end
    _jr_censored_prepare!(st, j)
    return st
end

"""
Item `j`'s interval on the latent response where it is a censored item, as
`_category_loglikelihood` places it: the same at every node of the row, so
the node loop reads it rather than transforming the response again at each.
A value inside the limits keeps its transformed value and its density's
constant instead.
"""
function _jr_censored_prepare!(st::CTSEMJointRowStore{T}, j::Int) where {T}
    @inbounds st.cform[j] = 0
    @inbounds st.kinds[j] == CTSEM_OBS_CENSORED || return nothing
    τ = @inbounds st.taus[j]
    y = @inbounds st.ys[j]
    lower, upper, sd = _censor_limits(τ, T)
    half, power = _censor_response(τ, T)
    atlower = _censored_at(y, lower, false)
    atupper = _censored_at(y, upper, true)
    @inbounds st.csd[j] = sd
    if !atlower && !atupper && !(_primal(half) > 0)
        origin = _response_origin(lower)
        @inbounds st.clo[j] = _response_transform(T(y), origin, power)
        @inbounds st.cconst[j] = -log(sd) - log(sqrt(2 * T(pi))) +
            _response_logslope(T(y), origin, power)
        @inbounds st.cform[j] = 2
        return nothing
    end
    lo, hi = _response_interval(y, lower, upper, half, power, atlower, atupper)
    @inbounds begin
        st.clopen[j] = lo === nothing
        st.chopen[j] = hi === nothing
        st.clo[j] = lo === nothing ? zero(T) : lo
        st.chi[j] = hi === nothing ? zero(T) : hi
        st.cform[j] = 1
    end
    return nothing
end

"""Item `i`'s log likelihood at predictor `η`, a node of the row."""
@inline function _jr_node_loglik(st::CTSEMJointRowStore{T}, i::Int, η::T) where {T}
    f = @inbounds st.cform[i]
    f == 0 && return @inbounds _category_loglikelihood(η, st.ys[i], st.taus[i],
        st.kinds[i])
    @inbounds sd = st.csd[i]
    if f == 2
        z = (@inbounds(st.clo[i]) - η) / sd
        return -z * z / 2 + @inbounds(st.cconst[i])
    end
    @inbounds logZ, _, _ = _interval_moments(
        st.clopen[i] ? nothing : (st.clo[i] - η) / sd,
        st.chopen[i] ? nothing : (st.chi[i] - η) / sd)
    return logZ
end

"""
Item `i`'s log likelihood's partial in `η` at a node of the row, whose log
integrand's cotangent is `lgbar`; its extras' cotangents are added to
`st.taubar[i]`, or for a censored item summed over the nodes in `st.csum`
(`_jr_censored_extras!` maps them): an interval's `-ra`, `rb` and
`ra α - rb β`, a value's 1, its deviation and `z^2 - 1`, each times `lgbar`,
which `_censored_partials!`'s partials at no prior variance are linear in.
"""
@inline function _jr_node_partial!(st::CTSEMJointRowStore{T}, i::Int, η::T,
    lgbar::T) where {T}
    f = @inbounds st.cform[i]
    if f == 0
        Jf = @inbounds st.Jf[i]
        fill!(Jf, zero(T))
        @inbounds _category_floor_partials!(Jf, η, st.ys[i], st.taus[i], st.kinds[i])
        tb = @inbounds st.taubar[i]
        @inbounds for t in eachindex(tb)
            tb[t] += lgbar * Jf[1, 2 + t]
        end
        return @inbounds Jf[1, 1]
    end
    @inbounds sd = st.csd[i]
    if f == 2
        dev = @inbounds(st.clo[i]) - η
        z = dev / sd
        @inbounds begin
            st.csum[1, i] += lgbar
            st.csum[2, i] += lgbar * dev
            st.csum[3, i] += lgbar * (z * z - 1)
        end
        return dev / (sd * sd)
    end
    lopen, hopen = @inbounds st.clopen[i], st.chopen[i]
    α = lopen ? zero(T) : (@inbounds(st.clo[i]) - η) / sd
    β = hopen ? zero(T) : (@inbounds(st.chi[i]) - η) / sd
    _, _, _, ra, rb = _interval_terms(lopen ? nothing : α, hopen ? nothing : β)
    @inbounds begin
        st.csum[1, i] -= lgbar * ra
        st.csum[2, i] += lgbar * rb
        st.csum[3, i] += lgbar * (ra * α - rb * β)
    end
    return (ra - rb) / sd
end

"""
A censored item's extras' cotangents from its sums over the nodes
(`_jr_node_partial!`), into `st.taubar[i]`: `_censored_partials!`'s first row
at no prior variance, with each node's ratios replaced by their sums.
"""
function _jr_censored_extras!(st::CTSEMJointRowStore{T}, i::Int) where {T}
    f = @inbounds st.cform[i]
    f == 0 && return nothing
    τ = @inbounds st.taus[i]
    y = @inbounds st.ys[i]
    n = length(τ)
    lower, upper, sd = _censor_limits(τ, T)
    half, power = _censor_response(τ, T)
    response = n >= 5
    V = sd * sd
    S1, S2, S3 = @inbounds st.csum[1, i], st.csum[2, i], st.csum[3, i]
    origin = _response_origin(lower)
    J = @inbounds st.Jf[i]
    fill!(J, zero(T))
    if f == 2
        # A value: `J[1, 5] = 2 sd (z^2 - 1) / (2 V)`, the power's
        # `-dev gκ / V` and the log slope's, the knots' likewise.
        n >= 3 && (J[1, 5] = sd * S3 / V)
        u = response ? log1p(y - origin) : zero(T)
        if response
            _, _, gκ = _response_partials(y, origin, power, response)
            J[1, 7] = -S2 / V * gκ + S1 * _censored_logslope_power(power, u)
        end
        if power isa _ResponseSpline
            # The log slope's own partials, each node's weighted by its `lgbar`,
            # first, then the transformed value's.
            _rs_knot_partials!(J, 7, zero(T), zero(T), zero(T), power, u, true)
            @inbounds for c in 8:size(J, 2)
                J[1, c] *= S1
            end
            _rs_knot_partials!(J, 7, -S2 / V, zero(T), zero(T), power, u, false)
        end
    else
        atlower = @inbounds st.clopen[i]
        atupper = @inbounds st.chopen[i]
        # `J[1, 5] = 2 sd (ra α - rb β) / (2 V)`; the half-width's and the
        # power's through the ends, `-ra` and `rb` times each end's partial.
        n >= 3 && (J[1, 5] = sd * S3 / V)
        rlo = atupper ? upper - half : y - half > lower ? y - half : lower
        rhi = atlower ? lower + half : y + half < upper ? y + half : upper
        _, lo_h, lo_κ = atlower ? (zero(T), zero(T), zero(T)) :
            _censored_end(rlo, atupper || y - half > lower ? -1 : 0, origin, power,
                response, T)
        _, hi_h, hi_κ = atupper ? (zero(T), zero(T), zero(T)) :
            _censored_end(rhi, atlower || y + half < upper ? 1 : 0, origin, power,
                response, T)
        if response
            J[1, 6] = (S1 * lo_h + S2 * hi_h) / sd
            J[1, 7] = (S1 * lo_κ + S2 * hi_κ) / sd
        end
        if power isa _ResponseSpline
            atlower || _rs_knot_partials!(J, 7, S1 / sd, zero(T), zero(T), power,
                log1p(rlo - origin), false)
            atupper || _rs_knot_partials!(J, 7, S2 / sd, zero(T), zero(T), power,
                log1p(rhi - origin), false)
        end
    end
    tb = @inbounds st.taubar[i]
    @inbounds for t in eachindex(tb)
        tb[t] += J[1, 2 + t]
    end
    return nothing
end

"""
    _reverse_joint_row!(x̄, P̄, θ̄ca, record, n, llbar)

`_ekf_joint_row!`'s reverse, at the row its record's store kept: the
cotangents of the state and covariance after the row, `x̄` and `P̄`, become
those before it, and the items' cells take theirs, as `_reverse_binary!`
hands them on.
"""
function _reverse_joint_row!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    record::CTSEMBinaryRecord{T}, n::Int, llbar::T) where {T}
    st = record.jstore
    _jr_reverse!(st, x̄, P̄, llbar)
    priorbar = record.priorbar
    prior = record.prior
    θ̄Jy = θ̄ca.Jy
    @inbounds for j in 1:st.k
        row = record.rows[j]
        for s in 1:n
            θ̄Jy[row, s] += st.lambar[j, s]
        end
        _intercept_cotangent!(θ̄ca, priorbar, record, j, row, prior, st.mubar[j], n)
        kind = record.kinds[j]
        τ = record.thresholds[j]
        tb = st.taubar[j]
        if !isempty(τ) && kind != CTSEM_OBS_COUNT
            _extras_cotangent!(θ̄ca, row, record.asymptoterows[j], τ, kind, t -> tb[t])
        end
        st.dcol[j] > 0 && (θ̄ca.MANIFESTVAR[row, row] += st.sigbar[j])
    end
    return nothing
end

################################################################################
# In the second-order sweep (tangent_categorical.jl)
################################################################################

"""
The lane width a sweep of `W` lanes takes a joint row at: a jet sweep's own
(2 or 8), whose second parts sum over all its lanes, and otherwise 4 lanes a
group (the curvature sweeps' width; a Hessian's 12 in three groups), 2 where
the sweep has at most 2. The forward and reverse above run at `CTSEMTraceJet`
of that width, so their tangents are the sweep's along its lanes and a jet's
second parts its own.
"""
@inline _tan_joint_width(W::Int, jet::Bool) = jet ? W : W <= 2 ? 2 : 4

_tan_joint_lanes(rec, ::Val{8}) = rec.lanes8
_tan_joint_lanes(rec, ::Val{4}) = rec.lanes4
_tan_joint_lanes(rec, ::Val{2}) = rec.lanes2

"""`t` as a jet along lanes `g0 + 1:g0 + K` of its `W`."""
@inline function _tan_jet(::Val{K}, t::TanS{W}, g0::Int) where {K,W}
    return CTSEMTraceJet{K}(t.v,
        ntuple(k -> (w = g0 + k; w <= W ? @inbounds(t.d[w]) : 0.0), Val(K)), t.s)
end

"""A `TanS{W}` from its lane groups' jets, `f(g)` group `g`'s: the value and
second part the first's, each lane its group's."""
@inline function _tan_from_jets(::Val{W}, ::Val{K}, f::F) where {W,K,F}
    j1 = f(1)
    d = ntuple(Val(W)) do w
        g = (w - 1) ÷ K + 1
        kk = w - (g - 1) * K
        g == 1 ? @inbounds(j1.d[kk]) : @inbounds(f(g).d[kk])
    end
    return TanS{W}(j1.v, d, j1.s)
end

"""
The sweep's update for row `rec.items`, two or more categorical manifests in
the order they are applied, together (`_ekf_joint_row!`): `x` and `P` updated
with their tangents, the log likelihood's share into `ll`. A status code.
"""
function _tan_joint_row!(x::TanVec{W}, P::TanMat{W}, rec::TanCatRec{W},
    cs::TanCatScratch{W}, mod, y::AbstractVector{Float64}, ll::Vector{Float64}) where {W}
    K = _tan_joint_width(W, x.jet)
    rec.width = K
    return K == 4 ?
        _ctsem_barrier(_tan_joint_forward!, x, P, rec, cs, mod, y, ll, Val(4))::Int :
        K == 8 ?
        _ctsem_barrier(_tan_joint_forward!, x, P, rec, cs, mod, y, ll, Val(8))::Int :
        K == 2 ?
        _ctsem_barrier(_tan_joint_forward!, x, P, rec, cs, mod, y, ll, Val(2))::Int :
        error("a jet sweep of $W lanes")
end

function _tan_joint_forward!(x::TanVec{W}, P::TanMat{W}, rec::TanCatRec{W},
    cs::TanCatScratch{W}, mod, y::AbstractVector{Float64}, ll::Vector{Float64},
    ::Val{K}) where {W,K}
    plan = mod.cat::TanCatPlan
    n = length(x.v)
    items = rec.items
    ng = cld(W, K)
    rec.ngroups = ng
    lanes = _tan_joint_lanes(rec, Val(K))
    while length(lanes) < ng
        push!(lanes, CTSEMJointRowLanes{K}(n))
    end
    for g in 1:ng
        g0 = (g - 1) * K
        L = lanes[g]
        length(L.x) == n || (L = lanes[g] = CTSEMJointRowLanes{K}(n))
        st = L.st
        _jr_prepare!(st, items, n, plan.reach, plan.dispersed, plan.joint)
        @inbounds for (j, i) in enumerate(items)
            for s in 1:n
                st.lam[j, s] = _tan_jet(Val(K), _ts_get(mod.Jy, i, s), g0)
            end
            # The intercept, MANIFESTMEANS[i] + (LAMBDA[i, :] - Jy[i, :])' prior
            # (`_ekf_categorical_offset`).
            mu = _tan_jet(Val(K), _ts_get(mod.MM, i), g0)
            for s in 1:n
                mu += (_tan_jet(Val(K), _ts_get(mod.LAMBDA, i, s), g0) - st.lam[j, s]) *
                    _tan_jet(Val(K), _ts_get(rec.prior, s), g0)
            end
            st.mu[j] = mu
            e = _tan_cat_tau!(cs.tau, mod.XC, plan, i)
            resize!(L.tau, e)
            for t in 1:e
                L.tau[t] = _tan_jet(Val(K), _ts_get(cs.tau, t), g0)
            end
            _jr_item!(st, j, L.tau, plan.kind[i], y[i])
        end
        @inbounds for s in 1:n
            L.x[s] = _tan_jet(Val(K), _ts_get(x, s), g0)
            for t in 1:n
                L.P[t, s] = _tan_jet(Val(K), _ts_get(P, t, s), g0)
            end
        end
        logZ = _jr_forward!(st, L.x, L.P, true)
        isfinite(logZ.v) || return _TAN_INVALID
        if g == 1
            ll[1] += logZ.v
            x.jet && (ll[2 + W] += logZ.s)
        end
        @inbounds for k in 1:K
            w = g0 + k
            w <= W && (ll[1 + w] += logZ.d[k])
        end
    end
    @inbounds for s in 1:n
        _ts_set!(x, s, _tan_from_jets(Val(W), Val(K), g -> lanes[g].x[s]))
        for t in 1:n
            _ts_set!(P, t, s, _tan_from_jets(Val(W), Val(K), g -> lanes[g].P[t, s]))
        end
    end
    return _TAN_OK
end

"""
`_tan_joint_row!`'s reverse (`_reverse_joint_row!`): `xbar`, `Pbar` carried
back, the measurement's and the extras' cotangents into `acc` times `w`, the
intercepts' share of the prior's into `rec.priorbar`.
"""
function _tan_reverse_joint_row!(xbar::TanVec{W}, Pbar::TanMat{W}, rec::TanCatRec{W},
    cs::TanCatScratch{W}, mod, acc, w::Float64) where {W}
    K = rec.width
    K == 4 ?
        _ctsem_barrier(_tan_joint_reverse!, xbar, Pbar, rec, cs, mod, acc, w, Val(4)) :
        K == 8 ?
        _ctsem_barrier(_tan_joint_reverse!, xbar, Pbar, rec, cs, mod, acc, w, Val(8)) :
        _ctsem_barrier(_tan_joint_reverse!, xbar, Pbar, rec, cs, mod, acc, w, Val(2))
    return nothing
end

function _tan_joint_reverse!(xbar::TanVec{W}, Pbar::TanMat{W}, rec::TanCatRec{W},
    cs::TanCatScratch{W}, mod, acc, w::Float64, ::Val{K}) where {W,K}
    J = CTSEMTraceJet{K}
    plan = mod.cat::TanCatPlan
    n = length(xbar.v)
    items = rec.items
    lanes = _tan_joint_lanes(rec, Val(K))
    for g in 1:rec.ngroups
        g0 = (g - 1) * K
        L = lanes[g]
        @inbounds for s in 1:n
            L.x[s] = _tan_jet(Val(K), _ts_get(xbar, s), g0)
            for t in 1:n
                L.P[t, s] = _tan_jet(Val(K), _ts_get(Pbar, t, s), g0)
            end
        end
        _jr_reverse!(L.st, L.x, L.P, one(J))
    end
    @inbounds for s in 1:n
        _ts_set!(xbar, s, _tan_from_jets(Val(W), Val(K), g -> lanes[g].x[s]))
        for t in 1:n
            _ts_set!(Pbar, t, s, _tan_from_jets(Val(W), Val(K), g -> lanes[g].P[t, s]))
        end
    end
    lamb = cs.v1
    tb = cs.taub
    st1 = lanes[1].st
    @inbounds for (j, i) in enumerate(items)
        # The Jacobian row, then the intercept's cells and prior
        # (`_intercept_cotangent!`).
        _tan_cat_loading!(cs, mod, i)
        for s in 1:n
            _ts_set!(lamb, s, _tan_from_jets(Val(W), Val(K), g -> lanes[g].st.lambar[j, s]))
        end
        _ts_rowadd!(acc.Jy, i, w, lamb)
        mubar = _tan_from_jets(Val(W), Val(K), g -> lanes[g].st.mubar[j])
        _ts_addat!(acc.MM, i, _ts_scale(mubar, w))
        _ts_rowaxpy!(acc.LAMBDA, i, w, mubar, rec.prior)
        _ts_rowaxpy!(acc.Jy, i, -w, mubar, rec.prior)
        _ts_vaxpy!(rec.priorbar, mubar, cs.dl)
        # The extras, but a count's, which rides its dispersion; a Wiener item's
        # drift variability rides its coordinate too.
        e = length(st1.taus[j])
        if plan.kind[i] != CTSEM_OBS_COUNT && e > 0
            for t in 1:e
                tb[t] = _tan_from_jets(Val(W), Val(K), g -> lanes[g].st.taubar[j][t])
            end
            st1.dcol[j] > 0 && (tb[1] = TanS{W}(0.0))
            _tan_cat_extras_bar!(acc.XC, plan, i, tb, e, w)
        end
        if st1.dcol[j] > 0
            sig = _tan_from_jets(Val(W), Val(K), g -> lanes[g].st.sigbar[j])
            _ts_addat!(acc.XC, plan.first[i] + 1, _ts_scale(sig, w))
        end
    end
    return nothing
end
