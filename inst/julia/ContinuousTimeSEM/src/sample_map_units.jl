################################################################################
# The units' learnt parts: their scale and the members' functions of theta
################################################################################
#
# A member's fixed summary follows theta only through its cells and its line,
# so where a unit's conditional moves with theta otherwise the map's units do
# not follow, and their latent coordinates swing with theta
# (review/SAMPLING-map-learnt-units-2026-12-06.md). Placing each unit at its
# mode (`_jmap_place`) follows it exactly at 9 to 20 times a gradient. Two
# parts learnt from posterior draws follow it approximately, once the windows
# have learnt the rest and again at each refit during the kept draws
# (`_jmap_learn_units`). Each is a fixed function of theta once learnt, so the
# change of variables stays exact whatever they are and they decide only the
# geometry.
#
# - The units' scale (`_JMapScale`, `_jmap_learn_scale`): every unit's latent
#   coordinates times `exp(e / 2)`, `e` linear in theta's features, regressed
#   on draws carried into the map. No solve.
# - Unit functions (`_JMapUnitFns`, `_jmap_fit_unitfns`): each member's
#   summary written by where it is expanded -- its raw effects at its unit's
#   mode and its own gradient there, and its curvature as a log size and a
#   symmetric matrix in the few directions its shape varies in -- each linear
#   in a few combinations of theta's features that every member shares, fitted
#   to exact solves at a few hundred of the last window's draws of theta. A
#   unit keeps its fixed summaries unless the functions describe posterior draws
#   better (`_jmap_choose_unitfns`). Chosen instead by how close the functions
#   came to the normal at the unit's mode on held-out solves, they took nearly
#   every unit and widened the kept draws' latent spread on most of the race's
#   models (gA14 12 against 2.2): where a unit's posterior has heavy tails,
#   the fixed summaries, score-matched to draws, describe it better than that
#   normal does. Until 2026-12-08 each member's functions read every feature,
#   and its curvature took one of two forms, a scale or the whole matrix
#   (review/SAMPLING-map-corrections-cost-2026-12-08.md).

const _JMapFeatureSat = _JMAP_TRI_SAT

"""Theta's features before they are standardised: each loading column of a
reduced-rank level times its agreement with the estimate's, the rest as they
are."""
function _jmap_feature_values(F::_JMapFeatures, theta::AbstractVector)
    v = Float64[theta[j] for j in eachindex(theta)]
    for (c, idx) in enumerate(F.columns)
        r = 0.0
        @inbounds for (t, i) in enumerate(idx)
            r += theta[i] * F.ref[c][t]
        end
        @inbounds for i in idx
            v[i] = theta[i] * r
        end
    end
    return v
end

"""Theta's features: standardised and saturated (`_JMapFeatures`)."""
function _jmap_features(F::_JMapFeatures, theta::AbstractVector)
    v = _jmap_feature_values(F, theta)
    phi = zeros(length(F.use))
    @inbounds for (k, j) in enumerate(F.use)
        phi[k] = _JMapFeatureSat * tanh((v[j] - F.centre[k]) / F.sd[k] / _JMapFeatureSat)
    end
    return phi
end

"""The features' cotangent `phibar` carried back to theta, added into
`gtheta`."""
function _jmap_features_pullback!(gtheta::AbstractVector{Float64}, F::_JMapFeatures,
    theta::AbstractVector, phibar::AbstractVector{Float64})
    v = _jmap_feature_values(F, theta)
    vbar = zeros(length(v))
    @inbounds for (k, j) in enumerate(F.use)
        t = tanh((v[j] - F.centre[k]) / F.sd[k] / _JMapFeatureSat)
        vbar[j] += phibar[k] * (1 - t^2) / F.sd[k]
    end
    for (c, idx) in enumerate(F.columns)
        r = 0.0
        rbar = 0.0
        @inbounds for (t, i) in enumerate(idx)
            r += theta[i] * F.ref[c][t]
            rbar += vbar[i] * theta[i]
        end
        @inbounds for (t, i) in enumerate(idx)
            gtheta[i] += vbar[i] * r + rbar * F.ref[c][t]
            vbar[i] = 0.0
        end
    end
    @inbounds for j in eachindex(vbar)
        gtheta[j] += vbar[j]
    end
    return gtheta
end

"""The features of draws of theta `Th` (a column each, free parameters): what
varies over them, standardised by their spread. A loading column the estimate
holds at zero is left out, since its agreement with the estimate says
nothing."""
function _jmap_features_learn(m::CTSEMJointMap, Th::AbstractMatrix)
    npar = m.npar
    columns = Vector{Int}[]
    refs = Vector{Float64}[]
    out = fill(false, npar)
    for (_, _, idx) in _jmap_loading_columns(m)
        nrm = sum(abs2, view(m.thref, idx))
        if nrm > 1e-12
            push!(columns, idx)
            push!(refs, m.thref[idx] ./ nrm)
        else
            out[idx] .= true
        end
    end
    F0 = _JMapFeatures(Int[], Float64[], Float64[], columns, refs)
    V = reduce(hcat, [_jmap_feature_values(F0, view(Th, :, t)) for t in axes(Th, 2)])
    centre = vec(mean(V; dims=2))
    sd = vec(std(V; dims=2))
    use = [j for j in 1:npar if !out[j] && sd[j] > 1e-10 * (1 + abs(centre[j]))]
    return _JMapFeatures(use, centre[use], sd[use], columns, refs)
end

"""The features at every column of `Th`, a row each."""
_jmap_feature_rows(F::_JMapFeatures, Th::AbstractMatrix) =
    Matrix{Float64}(reduce(vcat, [transpose(_jmap_features(F, view(Th, :, t)))
                                  for t in axes(Th, 2)]))

"""Ridge of each `Ys[k]` (rows by targets) on `X` (rows by features), one
design for all: the coefficients (features by targets) and intercepts. The
penalty is `lam` times the rows."""
function _jmap_ridge(X::Matrix{Float64}, Ys::Vector{Matrix{Float64}}, lam::Float64)
    n, p = size(X)
    Bs = Matrix{Float64}[]
    as = Vector{Float64}[]
    if p == 0
        for Y in Ys
            push!(Bs, zeros(0, size(Y, 2)))
            push!(as, vec(mean(Y; dims=1)))
        end
        return Bs, as
    end
    xm = vec(mean(X; dims=1))
    F = svd(X .- transpose(xm))
    Wl = F.V * Diagonal(F.S ./ (F.S .^ 2 .+ lam * n)) * transpose(F.U)
    for Y in Ys
        ym = vec(mean(Y; dims=1))
        B = Wl * (Y .- transpose(ym))
        push!(Bs, B)
        push!(as, ym .- transpose(B) * xm)
    end
    return Bs, as
end

"""The ridge penalty on `grid` with the `held` rows held out (every fourth
where none are given), each target's error against its own variance."""
function _jmap_ridge_penalty(X::Matrix{Float64}, Ys::Vector{Matrix{Float64}};
    grid=(1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0), held=nothing)
    n = size(X, 1)
    val = held === nothing ? collect(4:4:n) : findall(held)
    fit = held === nothing ? [i for i in 1:n if i % 4 != 0] : findall(!, held)
    best = (Inf, Float64(grid[1]))
    Yf = [Y[fit, :] for Y in Ys]
    for lam in grid
        Bs, as = _jmap_ridge(X[fit, :], Yf, Float64(lam))
        err = 0.0
        for (k, Y) in enumerate(Ys)
            pred = X[val, :] * Bs[k] .+ transpose(as[k])
            sc = vec(var(Yf[k]; dims=1))
            for j in axes(Y, 2)
                sc[j] > 0 || continue
                err += sum(abs2, view(pred, :, j) .- view(Y, val, j)) / sc[j]
            end
        end
        err < best[1] && (best = (err, Float64(lam)))
    end
    return best[2]
end

"""At most `n` of the columns of `Th`, spread evenly through them."""
function _jmap_spread_columns(Th::AbstractMatrix, n::Int)
    cols = size(Th, 2)
    pick = cols > n ? unique(round.(Int, range(1, cols; length=n))) : collect(1:cols)
    return Matrix{Float64}(Th[:, pick])
end

################################################################################
# The common scale
################################################################################

"""The scale's exponent `e` at theta."""
function _jmap_scale_exponent(sc::_JMapScale, theta::AbstractVector)
    phi = _jmap_features(sc.features, theta)
    e = sc.a
    @inbounds for k in eachindex(phi)
        e += sc.g[k] * phi[k]
    end
    return e
end

"""`ebar` times the exponent's gradient in theta, added into `gtheta`."""
_jmap_scale_pullback!(gtheta::AbstractVector{Float64}, sc::_JMapScale, theta::AbstractVector,
    ebar::Float64) = _jmap_features_pullback!(gtheta, sc.features, theta, ebar .* sc.g)

"""The units' own coordinates at latent `xt` (a copy, every unit coordinate
times `exp(e / 2)` under the common scale) and the exponent `e` (0 without
one)."""
function _jmap_scaled(m::CTSEMJointMap, theta::AbstractVector, xt::AbstractVector)
    zt = collect(Float64, xt)
    m.scale === nothing && return zt, 0.0
    e = _jmap_scale_exponent(m.scale, theta)
    f = exp(e / 2)
    sampler = m.sampler
    for U in 1:sampler.nunits, i in _sample_urange(sampler, U)
        zt[i] *= f
    end
    return zt, e
end

"""`_jmap_scaled` undone: the units' coordinates in `xt` divided by
`exp(e / 2)` at theta, in place."""
function _jmap_unscaled!(xt::AbstractVector, m::CTSEMJointMap, theta::AbstractVector)
    m.scale === nothing && return xt
    f = exp(-_jmap_scale_exponent(m.scale, theta) / 2)
    sampler = m.sampler
    for U in 1:sampler.nunits, i in _sample_urange(sampler, U)
        xt[i] *= f
    end
    return xt
end

"""
    _jmap_scale_reverse!(g, gtheta, m, theta, zt, e)

The scale in the map's reverse pass (`_jmap_reverse!`), for `z = z' exp(e / 2)`
on every unit coordinate and the log Jacobian's `D e / 2`: `g` holds the
gradient in `z` on the units' coordinates, which becomes the gradient in `z'`,
`g_z exp(e / 2)`, and `e`'s gradient in theta times `(g_z' z + D) / 2` is
added into `gtheta`. Nothing without a scale.
"""
function _jmap_scale_reverse!(g::AbstractVector{Float64}, gtheta::Vector{Float64},
    m::CTSEMJointMap, theta::AbstractVector, zt::AbstractVector, e::Float64)
    m.scale === nothing && return g
    sampler = m.sampler
    nz = sum(sampler.udims; init=0)
    dz = 0.0
    for U in 1:sampler.nunits, i in _sample_urange(sampler, U)
        dz += g[i] * zt[i]
    end
    _jmap_scale_pullback!(gtheta, m.scale, theta, (dz + nz) / 2)
    f = exp(e / 2)
    for U in 1:sampler.nunits, i in _sample_urange(sampler, U)
        g[i] *= f
    end
    return g
end

"""
    _jmap_learn_scale(m, X)

The map with a common scale on its units (`_JMapScale`), from latent draws `X`
under `m` (a column each): the log of the units' sum of squares in the map's
own coordinates over their number, ridge-regressed on theta's features (the
penalty by held-out rows, from 1e-4 to 1). Under a map that fits, that sum is a
chi-square whatever theta is; what it still does with theta is taken out. Also
returns a summary: the rows read, the penalty, the fitted exponent's sd over
the rows (how far the scale moves), the residual sd, and the features the
exponent moves with most. `m` and `nothing` with fewer than 60 rows.
"""
function _jmap_learn_scale(m::CTSEMJointMap, X::AbstractMatrix)
    sampler = m.sampler
    npar = m.npar
    D = sum(sampler.udims; init=0)
    n = size(X, 2)
    (D == 0 || n < 60) && return m, nothing
    Th = _jmap_thetas(m, view(X, 1:npar, :))
    y = zeros(n)
    for t in 1:n
        S = 0.0
        for U in 1:sampler.nunits, i in _sample_urange(sampler, U)
            S += X[i, t]^2
        end
        e0 = m.scale === nothing ? 0.0 : _jmap_scale_exponent(m.scale, view(Th, :, t))
        y[t] = log(max(S, 1e-300) / D) + e0
    end
    F = _jmap_features_learn(m, Th)
    Z = _jmap_feature_rows(F, Th)
    Y = [reshape(y, :, 1)]
    lam = _jmap_ridge_penalty(Z, Y; grid=(1e-4, 1e-3, 1e-2, 1e-1, 1.0))
    Bs, as = _jmap_ridge(Z, Y, lam)
    sc = _JMapScale(F, Bs[1][:, 1], as[1][1])
    fitted = Z * sc.g .+ sc.a
    top = sortperm(abs.(sc.g); rev=true)[1:min(3, length(sc.g))]
    return _jmap_with(m; scale=sc), (rows=n, penalty=lam, sd=std(fitted),
        residual=std(y .- fitted), with=F.use[top], slope=sc.g[top])
end

################################################################################
# The members' summaries as functions of theta
################################################################################

"""The symmetric `nP x nP` matrix whose lower triangle, column by column, is
`v`."""
function _jmap_unvech(v::AbstractVector, nP::Int)
    L = zeros(nP, nP)
    k = 0
    @inbounds for c in 1:nP, a in c:nP
        k += 1
        L[a, c] = v[k]
        L[c, a] = v[k]
    end
    return L
end

"""The number of entries in a `q x q` symmetric matrix's lower triangle."""
_jmap_qv(q::Int) = q * (q + 1) ÷ 2

"""Where the leading `q x q` block's lower triangle sits in a `qmax x qmax`
matrix's (column by column, `_jmap_unvech`'s order), in the block's own
order, and whether each entry is on the diagonal."""
function _jmap_vech_block(qmax::Int, q::Int)
    pos = Int[]
    diag = Bool[]
    k = 0
    for c in 1:qmax, a in c:qmax
        k += 1
        if a <= q && c <= q
            push!(pos, k)
            push!(diag, a == c)
        end
    end
    return pos, diag
end

"""`V diag(f) V'` by the engine's own products."""
function _jmap_eigen_rebuild(V::Matrix{Float64}, f::Vector{Float64})
    n = length(f)
    VF = similar(V)
    @inbounds for j in 1:n, i in 1:n
        VF[i, j] = V[i, j] * f[j]
    end
    out = zeros(n, n)
    _ctsem_mulNT!(out, VF, V)
    return out
end

"""The features' combinations at theta, `a0 + A' phi(theta)`."""
function _jmap_combinations(fns::_JMapUnitFns, theta::AbstractVector)
    z = copy(fns.a0)
    _ctsem_mulTvec!(z, fns.A, _jmap_features(fns.features, theta), true, true)
    return z
end

"""Member function `f` at the combinations `z`: its raw effects at the mode
`b`, its gradient there `g0`, its curvature's log size `t` before it is held
to its range, its curvature `L`, and the eigenpairs of its `M` (none where `q`
is 0)."""
function _jmap_fn_eval(f::_JMapUnitFn, z::Vector{Float64}, nP::Int)
    y = copy(f.a)
    _ctsem_mulTvec!(y, f.B, z, true, true)
    t = f.ta
    @inbounds for j in eachindex(z)
        t += f.tb[j] * z[j]
    end
    L = copy(f.R2)
    q = size(f.V, 2)
    vals = Float64[]
    vecs = zeros(0, 0)
    if q > 0
        mv = copy(f.Ma)
        _ctsem_mulTvec!(mv, f.MB, z, true, true)
        ev = _ctsem_symeig(_jmap_unvech(mv, q))
        vals = ev.values
        vecs = ev.vectors
        E = _jmap_eigen_rebuild(vecs, exp.(clamp.(vals, f.lo, f.hi)) .- 1)
        VE = zeros(nP, q)
        _ctsem_mul!(VE, f.V, E)
        _ctsem_mulNT!(L, VE, f.V, true, true)
    end
    c = exp(clamp(t, f.tlo, f.thi))
    @inbounds for j in 1:nP, i in 1:j
        v = c * (L[i, j] + L[j, i]) / 2
        L[i, j] = v
        L[j, i] = v
    end
    return y[1:nP], y[(nP + 1):end], t, L, vals, vecs
end

"""
    _jmap_fns_at!(Lam, h, G, m, theta)

Each member with a learnt summary takes it at theta into `Lam` and `h` (copies
of the map's, its entries replaced), with no coupling in `G` (likewise): its
part of the map at theta (`_jmap_at`). Returns the tape its reverse pass reads
(`_JMapFnAt`).
"""
function _jmap_fns_at!(Lam::Vector{Matrix{Float64}}, h::Vector{Vector{Float64}},
    G::Vector{Matrix{Float64}}, m::CTSEMJointMap, theta::AbstractVector)
    fns = m.fns::_JMapUnitFns
    nP = length(m.P)
    z = _jmap_combinations(fns, theta)
    nf = length(fns.fns)
    bs = Vector{Vector{Float64}}(undef, nf)
    Ls = Vector{Matrix{Float64}}(undef, nf)
    ts = zeros(nf)
    vals = Vector{Vector{Float64}}(undef, nf)
    vecs = Vector{Matrix{Float64}}(undef, nf)
    _laplace_partition(m.sampler.laplace, nf) do mine, _w
        for k in mine
            f = fns.fns[k]
            b, g0, t, L, va, ve = _jmap_fn_eval(f, z, nP)
            # h = g0 + L b.
            _ctsem_mulvec!(g0, L, b, true, true)
            bs[k] = b
            Ls[k] = L
            ts[k] = t
            vals[k] = va
            vecs[k] = ve
            Lam[f.s] = L
            h[f.s] = g0
            G[f.s] = zeros(size(m.G[f.s]))
        end
        return true
    end
    return _JMapFnAt(z, bs, Ls, ts, vals, vecs)
end

"""The divided difference of `exp(clamp(x, lo, hi))` between `x` and `y`."""
function _jmap_expclamp_dd(x::Float64, y::Float64, lo::Float64, hi::Float64)
    fx = exp(clamp(x, lo, hi))
    fy = exp(clamp(y, lo, hi))
    abs(x - y) > 1e-9 * max(1.0, abs(x), abs(y)) && return (fx - fy) / (x - y)
    c = (x + y) / 2
    return lo < c < hi ? exp(c) : 0.0
end

"""Function `k`'s member's cotangents (`bar`) carried back through the
function `f` to the combinations, added into `zb`."""
function _jmap_fn_pullback!(zb::Vector{Float64}, f::_JMapUnitFn, at::_JMapFnAt, k::Int,
    bar::_JMapSummaryBar, nP::Int)
    hb = bar.h[f.s]
    b = at.b[k]
    L = at.L[k]
    # h = g0 + L b: g0 takes hb, b takes L hb, L takes hb b'.
    Lb = (bar.L[f.s] .+ transpose(bar.L[f.s])) ./ 2
    @inbounds for c in 1:nP, a in 1:nP
        Lb[a, c] += (hb[a] * b[c] + b[a] * hb[c]) / 2
    end
    bb = zeros(nP)
    _ctsem_mulvec!(bb, L, hb)
    _ctsem_mulvec!(zb, f.B, vcat(bb, hb), true, true)
    t = at.t[k]
    if f.tlo < t < f.thi
        tb = 0.0
        @inbounds for c in 1:nP, a in 1:nP
            tb += Lb[a, c] * L[a, c]
        end
        @inbounds for j in eachindex(zb)
            zb[j] += tb * f.tb[j]
        end
    end
    q = size(f.V, 2)
    q == 0 && return zb
    # L = exp(t) (R2 + V (exp(M) - I) V'): exp(M) takes exp(t) V' Lb V, and M
    # takes that through its eigenvalues' divided differences
    # (Daleckii-Krein), its lower triangle each entry and its mirror.
    LV = zeros(nP, q)
    _ctsem_mul!(LV, Lb, f.V)
    Eb = zeros(q, q)
    _ctsem_mulTN!(Eb, f.V, LV, exp(clamp(t, f.tlo, f.thi)))
    Q = at.vecs[k]
    lam = at.vals[k]
    EQ = zeros(q, q)
    _ctsem_mul!(EQ, Eb, Q)
    K = zeros(q, q)
    _ctsem_mulTN!(K, Q, EQ)
    @inbounds for j in 1:q, i in 1:q
        K[i, j] *= _jmap_expclamp_dd(lam[i], lam[j], f.lo, f.hi)
    end
    QK = zeros(q, q)
    _ctsem_mul!(QK, Q, K)
    Mb = zeros(q, q)
    _ctsem_mulNT!(Mb, QK, Q)
    vb = [a == c ? Mb[a, a] : Mb[a, c] + Mb[c, a] for c in 1:q for a in c:q]
    _ctsem_mulvec!(zb, f.MB, vb, true, true)
    return zb
end

"""The learnt summaries' cotangents (`bar`, from the units' reverse pass)
carried back through their functions to theta, added into `gtheta`."""
function _jmap_fns_pullback!(gtheta::Vector{Float64}, m::CTSEMJointMap,
    theta::AbstractVector, at::_JMapFnAt, bar::_JMapSummaryBar)
    fns = m.fns
    nP = length(m.P)
    nz = length(at.z)
    zbar = zeros(nz)
    reduction = ReentrantLock()
    _laplace_partition(m.sampler.laplace, length(fns.fns)) do mine, _w
        zb = zeros(nz)
        for k in mine
            _jmap_fn_pullback!(zb, fns.fns[k], at, k, bar, nP)
        end
        Base.@lock reduction begin
            zbar .+= zb
        end
        return true
    end
    phibar = zeros(size(fns.A, 1))
    _ctsem_mulvec!(phibar, fns.A, zbar)
    _jmap_features_pullback!(gtheta, fns.features, theta, phibar)
    return gtheta
end

"""Of a positive semidefinite `L`, its root on its range, `Rr` (`|P| x rho`,
`L = Rr Rr'`), and that root's pseudo-inverse `Rp` (`rho x |P|`)."""
function _jmap_range_root(L::Matrix{Float64}; tol::Float64=1e-8)
    ev = _ctsem_symeig((L .+ transpose(L)) ./ 2)
    top = max(maximum(ev.values; init=0.0), 0.0)
    on = findall(>(tol * max(top, 1e-300)), ev.values)
    s = sqrt.(ev.values[on])
    Q = ev.vectors[:, on]
    return Q .* transpose(s), Matrix(transpose(Q) ./ s)
end

"""Every unit's mode at theta and each member's likelihood there as a quadratic
in its raw effects (`Lam`, `h`), as `_jmap_build` forms them at the estimate,
with the member's raw effects at the mode (`b`). `bad` lists the members whose
could not be formed, and `good` is false where none could."""
function _jmap_exact_summaries(m::CTSEMJointMap, theta::AbstractVector)
    sampler = m.sampler
    laplace = sampler.laplace
    th = _laplace_extend(laplace, collect(Float64, theta))
    Ls = _laplace_popchols(th, laplace.spec)
    modes = [zeros(d) for d in sampler.udims]
    _laplace_parallel(laplace, 1:sampler.nunits) do U
        sampler.udims[U] == 0 && return true
        _laplace_solve_unit_mode!(laplace, U, th, Ls)
        modes[U] = copy(laplace.modes[U])
        return true
    end
    nflat = length(sampler.flat_unit)
    nP = length(m.P)
    Lam = [zeros(nP, nP) for _ in 1:nflat]
    h = [fill(NaN, nP) for _ in 1:nflat]
    G = [zeros(nP, length(m.R) + length(m.own[s])) for s in 1:nflat]
    flat = _jmap_flat(m)
    _laplace_partition((mine, _w) -> _jmap_curvature_range!(Lam, h, G, sampler, m.P, m.R,
        m.own, flat, th, Ls, modes, mine), laplace, length(flat))
    b = [zeros(nP) for _ in 1:nflat]
    shifted = similar(th)
    for s in flat
        U = sampler.flat_unit[s]
        _laplace_member_values!(shifted, th, laplace.spec, Ls, modes[U],
            laplace.units.offsets[U][sampler.flat_member[s]])
        b[s] .= shifted[m.P]
    end
    bad = Int[s for s in flat if !(all(isfinite, h[s]) && all(isfinite, Lam[s]) &&
                                    all(isfinite, b[s]))]
    return (th=th, Ls=Ls, Lam=Lam, h=h, b=b, bad=bad, good=length(bad) < length(flat))
end

"""
    _jmap_fn_rows(stages, n, npar; batches = 1)

Draws of theta to solve at, from the moving chains of each stage (`(map,
results)`), at most `n` spread through each chain's share, which are held
out, and the batch each is solved in. Held out: the last quarter of each
chain's, a contiguous block, since a draw between two fitted neighbours of its
chain says little about a new one. Each chain's draws are dealt to the
`batches` in turn, so that every batch is spread through every chain and holds
out a quarter. The chains' draws are taken in turn, so that the first solves,
which fix the members' bases (`_jmap_cache_freeze!`), come from every chain."""
function _jmap_fn_rows(stages, n::Int, npar::Int; batches::Int=1)
    chains = Tuple{CTSEMJointMap,_ChainResult}[]
    for st in stages
        st === nothing && continue
        moved = _jmap_moved(st.results, npar)
        for (c, r) in enumerate(st.results)
            moved[c] && push!(chains, (st.map, r))
        end
    end
    isempty(chains) && return zeros(npar, 0), Bool[], Int[]
    k = cld(n, length(chains))
    per = Matrix{Float64}[_jmap_spread_columns(_jmap_fit_theta(mp, [r]), k)
                          for (mp, r) in chains]
    cols = Vector{Float64}[]
    held = Bool[]
    batch = Int[]
    for b in 1:batches, t in b:batches:maximum(Th -> size(Th, 2), per)
        for Th in per
            nk = size(Th, 2)
            t <= nk || continue
            push!(cols, Th[:, t])
            push!(held, nk >= 4 && t > nk - cld(nk, 4))
            push!(batch, b)
        end
    end
    return reduce(hcat, cols), held, batch
end

################################################################################
# The solves, kept as targets
################################################################################

"""
    _JMapBasis

A member's coordinates for its curvature's targets, fixed from the first 40
solves not held out (`_jmap_cache_freeze!`): `Rr` (`|P| x rho`) the root of
its mean curvature over those solves on that curvature's range, `Rp` its
pseudo-inverse, and `U` (`rho x q`) the
fewest directions holding all but a thousandth of the spread of its whitened
log curvature `W = log(Rp L Rp')` about its log size `t = tr(W) / rho`.
"""
struct _JMapBasis
    Rr::Matrix{Float64}
    Rp::Matrix{Float64}
    U::Matrix{Float64}
end

"""
    _JMapSolveCache

The exact solves `_jmap_fit_unitfns` has made, kept for its later fits: theta
at each and whether it is held out, and until the members' bases are fixed
(`_jmap_cache_freeze!`, at the first 40 solves not held out) the solves'
summaries themselves.
From then on a solve is kept only as its members' targets
(`_jmap_member_targets!`), member `k`'s in `offs[k] + 1:offs[k + 1]` of its
row, and a member whose summary could not be formed at some solve is left out
of every fit after (`failed`, by flat member). A solve's summaries hold every
member's curvature (21 MB at 46 effects a person on the affect pilot); its
targets about a sixteenth of that.

It also keeps the run's account of the solves (`_jmap_fn_pays!`): the seconds
spent on the functions (`secs`: solving, fitting, scoring) and a solve's share
of the last batch's (`persolve`), whether the run has stopped solving
(`stopped`), the functions' gain on the draws at the last fit (`gain`), and
the share of the sampling to come the last batch is taken to save (`value`).
"""
mutable struct _JMapSolveCache
    theta::Vector{Vector{Float64}}
    held::Vector{Bool}
    raw::Vector{NamedTuple}
    members::Vector{Int}
    bases::Vector{_JMapBasis}
    offs::Vector{Int}
    rows::Vector{Vector{Float64}}
    failed::Vector{Bool}
    frozen::Bool
    secs::Float64
    persolve::Float64
    stopped::Bool
    gain::Float64
    value::Float64
end

"""An empty store of exact solves for `_jmap_fit_unitfns`'s `cache`."""
_jmap_solve_cache() = _JMapSolveCache(Vector{Float64}[], Bool[], NamedTuple[], Int[],
    _JMapBasis[], Int[], Vector{Float64}[], Bool[], false, 0.0, 0.0, false, 0.0, 0.0)

_jmap_cache_empty(c::_JMapSolveCache) = isempty(c.theta)

"""A member's targets a solve under basis `B`."""
_jmap_target_width(B::_JMapBasis, nP::Int) = 2nP + 2 + _jmap_qv(size(B.U, 2))

"""`W - t I` and `t`, for `W = log(Rp L Rp')` and `t = tr(W) / rho` (both
empty or 0 where the member's mean curvature is 0)."""
function _jmap_whitened_log(B::_JMapBasis, L::Matrix{Float64})
    rho = size(B.Rp, 1)
    rho == 0 && return zeros(0, 0), 0.0
    nP = size(L, 1)
    PL = zeros(rho, nP)
    _ctsem_mul!(PL, B.Rp, L)
    X = zeros(rho, rho)
    _ctsem_mulNT!(X, PL, B.Rp)
    ev = _ctsem_symeig((X .+ transpose(X)) ./ 2)
    W = _jmap_eigen_rebuild(ev.vectors, log.(max.(ev.values, 1e-8)))
    t = tr(W) / rho
    @inbounds for i in 1:rho
        W[i, i] -= t
    end
    return W, t
end

"""A member's targets at one solve under basis `B`, into `out`
(`_jmap_target_width`): its raw effects at the mode `b`, its gradient there
`h - L b`, the log size `t` of its whitened log curvature, the lower triangle
of `M = U' (W - t I) U`, and `|W - t I|^2`."""
function _jmap_member_targets!(out::AbstractVector{Float64}, B::_JMapBasis,
    L::Matrix{Float64}, h::Vector{Float64}, b::Vector{Float64})
    nP = length(b)
    g0 = copy(h)
    _ctsem_mulvec!(g0, L, b, -1.0, true)
    @inbounds for a in 1:nP
        out[a] = b[a]
        out[nP + a] = g0[a]
    end
    D, t = _jmap_whitened_log(B, L)
    out[2nP + 1] = t
    q = size(B.U, 2)
    k = 2nP + 1
    if q > 0
        DU = zeros(size(D, 1), q)
        _ctsem_mul!(DU, D, B.U)
        M = zeros(q, q)
        _ctsem_mulTN!(M, B.U, DU)
        @inbounds for c in 1:q, a in c:q
            k += 1
            out[k] = (M[a, c] + M[c, a]) / 2
        end
    end
    out[k + 1] = sum(abs2, D)
    return out
end

"""Member `s`'s basis (`_JMapBasis`) from the solves' summaries `raw`, its
directions from the `fit` ones."""
function _jmap_member_basis(raw::Vector{NamedTuple}, s::Int, fit::Vector{Int})
    nP = size(raw[1].Lam[s], 1)
    L0 = zeros(nP, nP)
    for r in raw
        L0 .+= r.Lam[s]
    end
    L0 ./= length(raw)
    Rr, Rp = _jmap_range_root(L0)
    rho = size(Rp, 1)
    B0 = _JMapBasis(Rr, Rp, zeros(rho, 0))
    rho == 0 && return B0
    C = zeros(rho, rho)
    for i in fit
        D, _ = _jmap_whitened_log(B0, raw[i].Lam[s])
        _ctsem_mul!(C, D, D, true, true)
    end
    ev = _ctsem_symeig((C .+ transpose(C)) ./ 2)
    lam = max.(reverse(ev.values), 0.0)
    V = ev.vectors[:, rho:-1:1]
    total = sum(lam)
    q = 0
    if total > 1e-12 * rho
        acc = 0.0
        while q < rho && acc < (1 - 1e-3) * total
            q += 1
            acc += lam[q]
        end
    end
    return _JMapBasis(Rr, Rp, V[:, 1:q])
end

"""Fixes the members' bases from the solves held so far and keeps each solve
as its targets from then on (`_JMapSolveCache`). False, changing nothing,
where under 40 of them are not held out, or no member's summary formed at
every one."""
function _jmap_cache_freeze!(c::_JMapSolveCache, m::CTSEMJointMap)
    c.frozen && return true
    n = length(c.theta)
    count(!, c.held) >= 40 || return false
    failed = fill(false, length(m.sampler.flat_unit))
    for r in c.raw, sb in r.bad
        failed[sb] = true
    end
    members = Int[s for s in _jmap_flat(m) if !failed[s]]
    isempty(members) && return false
    nP = length(m.P)
    fit = findall(!, c.held)
    raw = c.raw
    bases = Vector{_JMapBasis}(undef, length(members))
    blocks = Vector{Matrix{Float64}}(undef, length(members))
    _laplace_partition(m.sampler.laplace, length(members)) do mine, _w
        for k in mine
            s = members[k]
            B = _jmap_member_basis(raw, s, fit)
            Y = zeros(_jmap_target_width(B, nP), n)
            for i in 1:n
                _jmap_member_targets!(view(Y, :, i), B, raw[i].Lam[s], raw[i].h[s],
                    raw[i].b[s])
            end
            bases[k] = B
            blocks[k] = Y
        end
        return true
    end
    c.offs = cumsum(vcat(0, [size(Y, 1) for Y in blocks]))
    c.rows = [reduce(vcat, [Y[:, i] for Y in blocks]) for i in 1:n]
    c.members = members
    c.bases = bases
    c.failed = failed
    c.raw = NamedTuple[]
    c.frozen = true
    return true
end

"""Adds one solve (`_jmap_exact_summaries`'s `ex`) at `theta` to `c`: its
summaries until the bases are fixed, its targets after."""
function _jmap_cache_add!(c::_JMapSolveCache, m::CTSEMJointMap, theta::Vector{Float64},
    ex, held::Bool)
    push!(c.theta, theta)
    push!(c.held, held)
    if !c.frozen
        push!(c.raw, ex)
        return c
    end
    failed = c.failed
    for s in ex.bad
        failed[s] = true
    end
    row = fill(NaN, c.offs[end])
    members = c.members
    bases = c.bases
    offs = c.offs
    _laplace_partition(m.sampler.laplace, length(members)) do mine, _w
        for k in mine
            s = members[k]
            failed[s] && continue
            _jmap_member_targets!(view(row, (offs[k] + 1):offs[k + 1]), bases[k],
                ex.Lam[s], ex.h[s], ex.b[s])
        end
        return true
    end
    push!(c.rows, row)
    return c
end

"""Member `k`'s targets over the cache's solves, a row each."""
function _jmap_member_rows(c::_JMapSolveCache, k::Int)
    r = (c.offs[k] + 1):c.offs[k + 1]
    Y = zeros(length(c.rows), length(r))
    @inbounds for (i, row) in enumerate(c.rows), (j, a) in enumerate(r)
        Y[i, j] = row[a]
    end
    return Y
end

################################################################################
# The fit: combinations of the features shared by every member, and one
# family of curvatures
################################################################################

"""Columns `cols` of `Y` centred on the rows `fr`, each to unit spread there
(zero where it does not move)."""
function _jmap_standardised(Y::Matrix{Float64}, cols, fr::Vector{Int})
    nf = length(fr)
    X = Y[:, cols]
    for j in axes(X, 2)
        mu = sum(view(X, fr, j)) / nf
        X[:, j] .-= mu
        sd = sqrt(sum(abs2, view(X, fr, j)) / nf)
        X[:, j] .*= sd > 1e-10 * (1 + abs(mu)) ? 1 / sd : 0.0
    end
    return X
end

"""A member's targets `Y` (`_jmap_member_targets!`, a row a solve) weighted
for the reduction's Grams: centred on the fitted rows `fr`, the location's and
the log size's columns each to unit spread there and the location's together
to one, and `M`'s lower triangle as a matrix, its spread in the Frobenius norm
to one. A column that does not move is left out."""
function _jmap_weighted_groups(Y::Matrix{Float64}, nP::Int, q::Int, fr::Vector{Int})
    nf = length(fr)
    E = _jmap_standardised(Y, 1:2nP, fr)
    E ./= sqrt(2nP)
    T = _jmap_standardised(Y, (2nP + 1):(2nP + 1), fr)
    M = Y[:, (2nP + 2):(2nP + 1 + _jmap_qv(q))]
    _, dg = _jmap_vech_block(q, q)
    total = 0.0
    for j in axes(M, 2)
        mj = sum(view(M, fr, j)) / nf
        M[:, j] .-= mj
        dg[j] || (M[:, j] .*= sqrt(2.0))
        total += sum(abs2, view(M, fr, j)) / nf
    end
    M .*= total > 1e-12 ? 1 / sqrt(total) : 0.0
    return (E, T, M)
end

"""The Grams over the solves of every active member's weighted targets
(`_jmap_weighted_groups`), one each for the location, the log size and `M`."""
function _jmap_target_grams(c::_JMapSolveCache, active::Vector{Int}, fr::Vector{Int},
    nP::Int, laplace)
    n = length(c.rows)
    S = [zeros(n, n) for _ in 1:3]
    reduction = ReentrantLock()
    _laplace_partition(laplace, length(active)) do mine, _w
        Sl = [zeros(n, n) for _ in 1:3]
        for i in mine
            k = active[i]
            groups = _jmap_weighted_groups(_jmap_member_rows(c, k), nP,
                size(c.bases[k].U, 2), fr)
            for g in 1:3
                _ctsem_mulNT!(Sl[g], groups[g], groups[g], true, true)
            end
        end
        Base.@lock reduction begin
            for g in 1:3
                S[g] .+= Sl[g]
            end
        end
        return true
    end
    return S
end

"""The features `Z` (a row a solve) centred on the rows `fr`, and the SVD of
those rows, kept across penalties."""
function _jmap_reduction_svd(Z::Matrix{Float64}, fr::Vector{Int})
    nf = length(fr)
    zbar = vec(sum(view(Z, fr, :); dims=1)) ./ nf
    Zc = Z .- transpose(zbar)
    sv = svd(Zc[fr, :])
    keep = sv.S .> 1e-10 * max(maximum(sv.S; init=0.0), 1e-300)
    return (Zc=Zc, zbar=zbar, U=sv.U[:, keep], S=sv.S[keep], V=sv.V[:, keep], nf=nf)
end

"""The directions over the rows `fr` of the targets' fitted values under a
ridge on the features with penalty `lam`, largest first: the eigenvectors of
`H S H`, `H` that ridge's hat over `fr` (`R`, `_jmap_reduction_svd`) and `S`
the targets' Gram (`_jmap_target_grams`)."""
function _jmap_reduction_directions(R, S::Matrix{Float64}, fr::Vector{Int}, lam::Float64)
    H = R.U * Diagonal(R.S .^ 2 ./ (R.S .^ 2 .+ lam * R.nf)) * transpose(R.U)
    HSH = H * S[fr, fr] * H
    ev = eigen(Symmetric((HSH .+ transpose(HSH)) ./ 2))
    return ev.vectors[:, sortperm(ev.values; rev=true)]
end

"""`r` combinations of the features from the leading `r` of the directions `G`
(`_jmap_reduction_directions`), each scaled to unit spread, as the ridge of
them on the features: the coefficients (features by `r`) and the
combinations at every row, centred on the rows the SVD `R` was taken over."""
function _jmap_reduction_coefs(R, G::Matrix{Float64}, lam::Float64, r::Int)
    r = min(r, length(R.S), size(G, 2))
    r == 0 && return zeros(size(R.V, 1), 0), zeros(size(R.Zc, 1), 0)
    A = R.V * Diagonal(R.S ./ (R.S .^ 2 .+ lam * R.nf)) *
        (transpose(R.U) * (G[:, 1:r] .* sqrt(R.nf)))
    return A, R.Zc * A
end

"""
    _jmap_reduction(Z, S, fr, lam, r)

`r` combinations of the features `Z` (a row a solve) from the rows `fr`: the
`r` leading directions over those rows of the targets' fitted values under a
ridge on the features with penalty `lam`, each scaled to unit spread, and the
ridge of them on the features. Returns the coefficients (`A`, features by
`r`), the combinations at every row, centred on `fr`, and the features' mean
over `fr`.
"""
function _jmap_reduction(Z::Matrix{Float64}, S::Matrix{Float64}, fr::Vector{Int},
    lam::Float64, r::Int)
    R = _jmap_reduction_svd(Z, fr)
    (r == 0 || isempty(R.S)) && return zeros(size(Z, 2), 0), zeros(size(Z, 1), 0), R.zbar
    A, Zr = _jmap_reduction_coefs(R, _jmap_reduction_directions(R, S, fr, lam), lam, r)
    return A, Zr, R.zbar
end

"""
    _jmap_select(Z, S, fr, hr)

The combinations' penalty, number and the targets' penalties, by the
targets' error on the held rows `hr` from the fitted rows `fr`, all from the
Grams `S` (`_jmap_target_grams`) since one design serves every member: for
`P` the held rows' prediction from the fitted ones, the error is `tr S_hh - 2
tr(P S_fh) + tr(P S_ff P')`. Each of the three target groups takes its own
penalty, and the number and the combinations' penalty minimise their sum.
Returns them, the held error a share of the error of the fitted rows' mean
there, and the same at the most combinations the solves allow.
"""
function _jmap_select(Z::Matrix{Float64}, S::Vector{Matrix{Float64}}, fr::Vector{Int},
    hr::Vector{Int}; lams=(1e-4, 1e-3, 1e-2, 1e-1, 1.0),
    mus=(1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0))
    nf = length(fr)
    Stot = S[1] .+ S[2] .+ S[3]
    base = [tr(view(Sg, hr, hr)) for Sg in S]
    total0 = max(sum(base), 1e-300)
    R = _jmap_reduction_svd(Z, fr)
    rank = length(R.S)
    ranks = unique(vcat([2^j for j in 0:30 if 2^j <= rank], rank))
    filter!(>(0), ranks)
    best = (err=sum(base), lam=Float64(lams[1]), r=0, mu=fill(Float64(mus[1]), 3))
    full = Inf
    for lam in lams
        isempty(ranks) && break
        G = _jmap_reduction_directions(R, Stot, fr, Float64(lam))
        for r in ranks
            _, Zr = _jmap_reduction_coefs(R, G, Float64(lam), r)
            Rf = Zr[fr, :]
            Rh = Zr[hr, :]
            ef = eigen(Symmetric(transpose(Rf) * Rf))
            Hh = transpose(Rh) * Rh
            errs = zeros(3)
            mug = zeros(3)
            for g in 1:3
                J = transpose(Rf) * S[g][fr, hr] * Rh
                K = transpose(Rf) * S[g][fr, fr] * Rf
                errs[g] = Inf
                for mu in mus
                    Mi = ef.vectors * Diagonal(1 ./ (ef.values .+ mu * nf)) *
                        transpose(ef.vectors)
                    e = base[g] - 2 * tr(Mi * J) + tr(Mi * K * Mi * Hh)
                    if e < errs[g]
                        errs[g] = e
                        mug[g] = mu
                    end
                end
            end
            tot = sum(errs)
            r == ranks[end] && (full = min(full, tot))
            tot < best.err && (best = (err=tot, lam=Float64(lam), r=size(Zr, 2), mu=mug))
        end
    end
    return (lam=best.lam, r=best.r, mu=best.mu, heldout=best.err / total0,
        heldout_full=full / total0)
end

"""`(Zr' Zr + mu n I)^-1 Zr'` over the rows `rows` of `Zr`, centred there."""
function _jmap_ridge_map(Zr::Matrix{Float64}, rows::Vector{Int}, mu::Float64)
    Rf = Zr[rows, :]
    r = size(Rf, 2)
    r == 0 && return zeros(0, length(rows))
    K = Symmetric(transpose(Rf) * Rf + mu * length(rows) * Matrix{Float64}(I, r, r))
    return cholesky(K) \ Matrix(transpose(Rf))
end

"""
    _jmap_member_fn(Y, s, B, nP, fr, hr, Ph, W)

Member `s`'s function (`_JMapUnitFn`) from its targets `Y` (a row a solve)
under its basis `B`: the number `q` of `B`'s directions its curvature moves in
by the held rows' Frobenius error of `W` from the fitted rows (`Ph`, the held
rows' prediction maps for the log size and `M`, from the fitted rows'
combinations), from `0, 1, 2, 4, ...` and all of them; then every coefficient
from every row (`W`, the ridge maps for the location, the log size and `M`,
`_jmap_ridge_map`), the log size and `M`'s eigenvalues held to the range the
solves showed plus half a log unit.
"""
function _jmap_member_fn(Y::Matrix{Float64}, s::Int, B::_JMapBasis, nP::Int,
    fr::Vector{Int}, hr::Vector{Int}, Ph, W)
    n = size(Y, 1)
    rho = size(B.Rp, 1)
    qmax = size(B.U, 2)
    tc = 2nP + 1
    Mc = (2nP + 2):(2nP + 1 + _jmap_qv(qmax))
    dd = Y[:, end]
    # The held rows' log size and M from the fitted rows.
    T = Y[:, tc]
    tm = sum(view(T, fr)) / length(fr)
    that = fill(tm, length(hr))
    _ctsem_mulvec!(that, Ph[1], T[fr] .- tm, true, true)
    Mv = Y[:, Mc]
    mm = vec(sum(view(Mv, fr, :); dims=1)) ./ length(fr)
    Mhat = repeat(transpose(mm), length(hr))
    _ctsem_mul!(Mhat, Ph[2], Mv[fr, :] .- transpose(mm), true, true)
    qbest = 0
    ebest = Inf
    cands = unique(vcat(0, [2^j for j in 0:30 if 2^j <= qmax], qmax))
    for q in cands
        pos, dg = _jmap_vech_block(qmax, q)
        e = 0.0
        for (i, row) in enumerate(hr)
            dt = T[row] - that[i]
            e += rho * dt^2 + dd[row]
            for (j, p) in enumerate(pos)
                w = dg[j] ? 1.0 : 2.0
                e += w * (Mhat[i, p]^2 - 2 * Mv[row, p] * Mhat[i, p])
                dg[j] && (e -= 2 * dt * Mhat[i, p])
            end
        end
        if e < ebest
            ebest = e
            qbest = q
        end
    end
    # Every coefficient from every row.
    q = qbest
    pos, _ = _jmap_vech_block(qmax, q)
    r = size(W[1], 1)
    ym = vec(sum(Y; dims=1)) ./ n
    BE = zeros(r, 2nP)
    _ctsem_mul!(BE, W[1], Y[:, 1:2nP] .- transpose(ym[1:2nP]))
    bT = zeros(r)
    _ctsem_mulvec!(bT, W[2], T .- ym[tc])
    Mq = Mv[:, pos]
    mq = ym[Mc][pos]
    BM = zeros(r, length(pos))
    _ctsem_mul!(BM, W[3], Mq .- transpose(mq))
    tlo, thi = extrema(T)
    lo = Inf
    hi = -Inf
    for i in 1:n
        q == 0 && break
        ev = _ctsem_symeig(_jmap_unvech(view(Mq, i, :), q))
        lo = min(lo, ev.values[1])
        hi = max(hi, ev.values[end])
    end
    q == 0 && (lo = hi = 0.0)
    R2 = zeros(nP, nP)
    _ctsem_mulNT!(R2, B.Rr, B.Rr)
    V = zeros(nP, q)
    _ctsem_mul!(V, B.Rr, B.U[:, 1:q])
    return _JMapUnitFn(s, BE, ym[1:2nP], bT, ym[tc], tlo - 0.5, thi + 0.5, BM, mq,
        lo - 0.5, hi + 0.5, (R2 .+ transpose(R2)) ./ 2, V)
end

"""
    _jmap_fit_unitfns(m, Theta, held; progress, cache)

Each member's summary as a function of theta, fitted to exact solves
(`_jmap_exact_summaries`) at the columns of `Theta`. A member's summary is
written by where it is expanded: its raw effects at its unit's mode and its
own gradient there, and its curvature `exp(t) Rr exp(U M U') Rr'`, `Rr` its
mean curvature's root and `U` the directions its whitened log curvature
varies in (`_JMapBasis`); `t` is the curvature's log size and `M` a `q x q`
symmetric matrix, `q` the member's own. Every function is linear in `r`
combinations of theta's features shared by every member, chosen with `r` and
the penalties on the `held` solves (`_jmap_select`); then each member's `q`
on the held solves, and the coefficients from all of them. Expanded at the
mode, the unit's centre is right whatever the curvature, so centre and width
are fitted apart. Which units take the functions is chosen on draws
(`_jmap_choose_unitfns`). With a `cache` (`_jmap_solve_cache`) the solves join
those it holds and the functions are fitted to all of them; with no columns,
to those it holds. Returns the fit (`nothing` where fewer than 40 solves
succeed) and a summary.
"""
function _jmap_fit_unitfns(m::CTSEMJointMap, Theta::AbstractMatrix, held::AbstractVector{Bool};
    progress=nothing, cache=nothing)
    sampler = m.sampler
    flat = _jmap_flat(m)
    nP = length(m.P)
    n0 = size(Theta, 2)
    t0 = time()
    store = cache === nothing ? _jmap_solve_cache() : cache
    (isempty(flat) || nP == 0 || (n0 == 0 && _jmap_cache_empty(store))) &&
        return nothing, nothing
    solved = 0
    for t in 1:n0
        ex = try
            _jmap_exact_summaries(m, view(Theta, :, t))
        catch err
            _ctsem_must_propagate(err) && rethrow()
            nothing
        end
        if ex !== nothing && ex.good
            _jmap_cache_add!(store, m, collect(Float64, view(Theta, :, t)), ex, held[t])
            solved += 1
            store.frozen || _jmap_cache_freeze!(store, m)
        end
        _ctsem_call_hook(progress, t, n0)
    end
    solve_secs = time() - t0
    n = length(store.theta)
    active = store.frozen ? [k for k in eachindex(store.members)
                             if !store.failed[store.members[k]]] : Int[]
    info = (solves=n0, solved=solved, rows=n, members=length(active),
        solve_secs=solve_secs)
    (!isempty(active) && 0 < count(store.held) < n) ||
        return nothing, merge(info, (penalty=Float64[],))
    fr = findall(!, store.held)
    hr = findall(store.held)
    Th = reduce(hcat, store.theta)
    F = _jmap_features_learn(m, view(Th, :, fr))
    Z = _jmap_feature_rows(F, Th)
    S = _jmap_target_grams(store, active, fr, nP, sampler.laplace)
    sel = _jmap_select(Z, S, fr, hr)
    # Each member's q from the fitted rows' combinations; its coefficients
    # from every row's.
    _, Zf, _ = _jmap_reduction(Z, S[1] .+ S[2] .+ S[3], fr, sel.lam, sel.r)
    Ph = Matrix{Float64}[]
    for g in 2:3
        Mp = _jmap_ridge_map(Zf, fr, sel.mu[g])
        push!(Ph, size(Zf, 2) == 0 ? zeros(length(hr), length(fr)) : Zf[hr, :] * Mp)
    end
    allrows = collect(1:n)
    Stot = S[1] .+ S[2] .+ S[3]
    J = Matrix{Float64}(I, n, n) .- 1 / n
    A, Zr, zbar = _jmap_reduction(Z, J * Stot * J, allrows, sel.lam, sel.r)
    a0 = -(transpose(A) * zbar)
    W = [_jmap_ridge_map(Zr, allrows, sel.mu[g]) for g in 1:3]
    fns = Vector{_JMapUnitFn}(undef, length(active))
    members = store.members
    bases = store.bases
    _laplace_partition(sampler.laplace, length(active)) do mine, _w
        for i in mine
            k = active[i]
            fns[i] = _jmap_member_fn(_jmap_member_rows(store, k), members[k], bases[k], nP,
                fr, hr, Ph, W)
        end
        return true
    end
    kof = zeros(Int, length(sampler.flat_unit))
    for (i, k) in enumerate(active)
        kof[members[k]] = i
    end
    qs = [size(f.V, 2) for f in fns]
    fit = (F=F, A=Matrix{Float64}(A), a0=Vector{Float64}(a0), kof=kof, fns=fns)
    return fit, merge(info, (penalty=[sel.lam, sel.mu...], combinations=size(A, 2),
        features=size(Z, 2), heldout=sel.heldout, heldout_full=sel.heldout_full,
        q_mean=mean(qs), q_max=maximum(qs), held=length(hr), secs=time() - t0))
end

"""The units' functions as `fit` gives them, each unit `U` taking them where
`form[U]` is 2 and keeping its fixed summaries where it is 1."""
function _jmap_unitfns_build(m::CTSEMJointMap, fit, form::AbstractVector{Int})
    nflat = length(m.sampler.flat_unit)
    fnlist = _JMapUnitFn[]
    slot = zeros(Int, nflat)
    for U in eachindex(form)
        form[U] == 1 && continue
        for s in m.members[U]
            k = fit.kof[s]
            k == 0 && continue
            push!(fnlist, fit.fns[k])
            slot[s] = length(fnlist)
        end
    end
    isempty(fnlist) && return _jmap_with(m; fns=nothing)
    return _jmap_with(m; fns=_JMapUnitFns(fit.F, fit.A, fit.a0, fnlist, slot))
end

"""
    _jmap_choose_unitfns(m, fit, stages; maxdraws, progress)

Which units take the functions `fit` holds, judged on posterior draws (each
stage's moving chains, at most `maxdraws`): each unit keeps its fixed summaries
or takes its functions by the draws' log density under the map's conditional
normal at their theta, `log det R_U - |z_U|^2 / 2`. A proper score, so the map
that describes the draws best wins, heavy tails and all, where a comparison
with the normal at each unit's mode prefers whatever matches that normal.
The fixed summaries were refitted from the last window's draws, so on those
they are scored in sample: the choice leans their way. A unit takes whichever
scores higher. Held to a gain of twice its standard error over the chains, as
from 2026-12-06 to 12-08, the choice was level on the 11 test models and
needed up to ten times the kept gradients an effective draw on the
hc-wellbeing stand-ins, where many units sit near that bar
(review/SAMPLING-map-corrections-race-2026-12-07.md). Draws are read in the
loadings' signs at the estimate (`_jmap_reflect!`), where the map is used:
the fixed summaries couple a member to the loadings linearly and the functions
do not, so a flipped draw would count against the fixed summaries alone.
Returns the map and a summary (scores a draw, summed over units).
"""
function _jmap_choose_unitfns(m::CTSEMJointMap, fit, stages; maxdraws::Int=400,
    progress=nothing)
    picks = _jmap_picks(stages, maxdraws, m.npar)
    isempty(picks) && return m, nothing
    nchain = maximum(st -> st === nothing ? 0 : length(st.results), stages)
    point = function (i)
        k, ch, t = picks[i]
        p = try
            _jmap_point(stages[k].map, view(stages[k].results[ch].draws, :, t))
        catch err
            _ctsem_must_propagate(err) && rethrow()
            nothing
        end
        return p === nothing ? nothing : (p[1], p[2], ch)
    end
    mc, info = _jmap_choose_unitfns_at(_jmap_with(m; fns=nothing), fit, length(picks), nchain,
        point; progress=progress)
    return mc === nothing ? (m, nothing) : (mc, info)
end

"""
    _jmap_choose_unitfns_at(base, fit, n, nchain, point; progress)

`_jmap_choose_unitfns`'s choice against the summaries of `base` (a map with no
functions), on the `n` joint points `point(i)` gives, each `(theta, x, chain)`
with `x` the joint vector (or `nothing`, skipped), `chain` one of `nchain`
groups whose scores the record counts apart. Each point is reflected into the
loadings' signs at the estimate in place, so `point` hands over copies.
Returns `nothing` and no summary where no point could be scored.
NUTS through the map scores its chains' draws against its refitted fixed
summaries; tempered SMC on the joint target a stage's particles against the
stage's blended summaries (sample_smc_joint.jl).
"""
function _jmap_choose_unitfns_at(m0::CTSEMJointMap, fit, n::Int, nchain::Int, point;
    progress=nothing)
    sampler = m0.sampler
    laplace = sampler.laplace
    t0 = time()
    units = [U for U in 1:sampler.nunits if sampler.udims[U] > 0 &&
             any(s -> fit.kof[s] > 0, m0.members[U])]
    cands = (m0, _jmap_unitfns_build(m0, fit, fill(2, sampler.nunits)))
    score = zeros(2, sampler.nunits, nchain)
    drawn = zeros(Int, nchain)
    for i in 1:n
        p = point(i)
        p === nothing && continue
        theta, x, ch = p
        _jmap_reflect!(m0, theta, x)
        th = _laplace_extend(laplace, theta)
        Ls = _laplace_popchols(th, laplace.spec)
        mu = th[m0.P]
        shift = th[m0.R] .- m0.thref[m0.R]
        # Each candidate read at theta: its learnt summaries, or its members'
        # shifts through their cells.
        at = (first(_jmap_at(cands[1], theta)), first(_jmap_at(cands[2], theta)))
        _laplace_partition(laplace, length(units)) do mine, _w
            for q in mine
                U = units[q]
                u = view(x, _sample_urange(sampler, U))
                for k in 1:2
                    v = try
                        F, c = _jmap_unit(at[k], Ls, mu, shift, th, U)
                        _jmap_halflogdet(F) - sum(abs2, _jmap_umul(F, u .- c)) / 2
                    catch err
                        _ctsem_must_propagate(err) && rethrow()
                        -Inf
                    end
                    score[k, U, ch] += isfinite(v) ? v : -Inf
                end
            end
            return true
        end
        drawn[ch] += 1
        _ctsem_call_hook(progress, i, n)
    end
    chains = findall(>(0), drawn)
    used = sum(drawn)
    used == 0 && return nothing, nothing
    form = ones(Int, sampler.nunits)
    for U in units
        g = 0.0
        for c in chains
            g += score[2, U, c] - score[1, U, c]
        end
        isfinite(g) && g > 0 && (form[U] = 2)
    end
    # The record's totals over the units both could score.
    totals = zeros(3)
    for U in units
        all(isfinite, view(score, :, U, chains)) || continue
        for c in chains
            totals[1] += score[1, U, c]
            totals[2] += score[2, U, c]
            totals[3] += score[form[U], U, c]
        end
    end
    totals ./= used
    info = (units=length(units), taken=count(==(2), form),
        coordinates=sum(U -> form[U] == 2 ? sampler.udims[U] : 0, units; init=0),
        draws=used, chains=length(chains), score_today=totals[1],
        score_functions=totals[2], score_chosen=totals[3], choose_secs=time() - t0)
    return _jmap_unitfns_build(m0, fit, form), info
end

"""
    _jmap_fn_pays!(c, chose, solves, secs, ahead, elapsed)

Whether the next batch of `ahead` exact solves pays, from the choice just made
(`chose`, `_jmap_choose_unitfns`) on the run's store `c`, whose account it
updates. The fit before it took `secs`, solving, fitting and scoring, and
added `solves` solves; with none, a fit from the solves held alone, it sets
the gain the next batch is measured from. `elapsed` is the run's time so far.

A unit's misfit of size `e` (its scale off by a share `e`, or its centre off
by `e` sds as theta moves) costs the sampler about a share `e` of its steps,
and removing it raises the draws' log density by about `e^2` a coordinate. So
a batch that raised the chosen map's gain on the draws by `dG` nats a draw, in
units with `D` coordinates in all that take the functions, is taken to save a
share `sqrt(dG / D)` of the sampling still to come: as if spread evenly over
those coordinates, the least it can save. The sampling still to come is taken
as the run's time so far without the functions' own, which the kept draws
outlast. The next batch is made where that share is at least its cost, the
last batch's time as a share of the same; never where no unit takes the
functions or the batch lowered their gain. At a refit the functions are
scored on newer draws without new solves; a gain lower than the last one is
misfit those draws expose, valued in the same way, since solves at the newer
draws are what can remove it. Charles ruled out a rule by model size
(2026-12-14); this one reads only what the solves bought and cost.
"""
function _jmap_fn_pays!(c::_JMapSolveCache, chose, solves::Int, secs::Float64,
    ahead::Int, elapsed::Float64)
    gain = chose.score_chosen - chose.score_today
    gain = isfinite(gain) ? gain : 0.0
    if solves > 0
        step = gain - c.gain
        c.value = (chose.taken > 0 && step > 0) ?
            sqrt(step / max(chose.coordinates, 1)) : 0.0
        c.persolve = secs / solves
    elseif gain < c.gain && chose.taken > 0
        c.value = max(c.value, sqrt((c.gain - gain) / max(chose.coordinates, 1)))
    end
    c.gain = gain
    cost = ahead * c.persolve / max(elapsed - c.secs, 1e-3)
    pays = chose.taken > 0 && c.value >= cost
    c.stopped = !pays
    return (pays=pays, value=c.value, cost=cost, gain=gain)
end

"""A random scale and random learnt summaries on `m`, for the exactness check
(`ctsem_sample_map_check`): every member in turn with `q` 0, 1 and its
curvature's whole width, through three random combinations of the
features."""
function _jmap_random_learnt(m::CTSEMJointMap, rng; scale::Bool=false, fns::Bool=false)
    npar = m.npar
    nP = length(m.P)
    columns = Vector{Int}[]
    refs = Vector{Float64}[]
    for (_, _, idx) in _jmap_loading_columns(m)
        nrm = sum(abs2, view(m.thref, idx))
        nrm > 1e-12 || continue
        push!(columns, idx)
        push!(refs, m.thref[idx] ./ nrm)
    end
    F = _JMapFeatures(collect(1:npar), m.theta0 .+ 0.1 .* randn(rng, npar),
        0.5 .+ rand(rng, npar), columns, refs)
    sc = scale ? _JMapScale(F, 0.3 .* randn(rng, npar), 0.2 * randn(rng)) : nothing
    ufns = nothing
    if fns && nP > 0
        flat = _jmap_flat(m)
        r = 3
        A = 0.4 .* randn(rng, npar, r)
        a0 = 0.1 .* randn(rng, r)
        list = _JMapUnitFn[]
        slot = zeros(Int, length(m.sampler.flat_unit))
        for (k, s) in enumerate(flat)
            q = (0, min(1, nP), nP)[mod1(k, 3)]
            L0 = m.Lam[s] .+ 0.1 .* Matrix{Float64}(I, nP, nP)
            Rr, _ = _jmap_range_root(L0)
            U = Matrix(qr(randn(rng, nP, nP)).Q)[:, 1:q]
            V = Rr * U
            fn = _JMapUnitFn(s, 0.1 .* randn(rng, r, 2nP),
                vcat(m.thref[m.P], 0.1 .* randn(rng, nP)), 0.1 .* randn(rng, r),
                0.1 * randn(rng), -20.0, 20.0, 0.1 .* randn(rng, r, _jmap_qv(q)),
                0.1 .* randn(rng, _jmap_qv(q)), -3.0, 3.0, Rr * transpose(Rr), V)
            push!(list, fn)
            slot[s] = length(list)
        end
        ufns = _JMapUnitFns(F, A, a0, list, slot)
    end
    return _jmap_with(m; scale=sc, fns=ufns)
end
