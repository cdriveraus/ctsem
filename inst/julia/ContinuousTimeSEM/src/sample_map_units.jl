################################################################################
# Learnt functions of theta on the map's units
################################################################################
#
# The members' summaries are fixed in their raw effects, so where a unit's
# conditional moves with theta the map's units do not follow, and their latent
# coordinates swing with theta (review/SAMPLING-map-learnt-units-2026-12-06.md).
# Placing each unit at its mode (`_jmap_place`) follows it exactly at 9 to 20
# times a gradient. Two cheaper ways follow it approximately, learnt once the
# windows have learnt everything else; both are functions of theta applied to
# the units, so the change of variables stays exact whatever they are and they
# decide only the geometry.
#
# - A common scale (`_JMapScale`, `_jmap_learn_scale`): every unit's latent
#   coordinates times `exp(e / 2)`, `e` linear in theta's features, regressed
#   from the last window's draws carried into the final map and the check
#   window's. No solve.
# - Unit functions (`_JMapUnitFns`, `_jmap_fit_unitfns`): each member's
#   summary written by where it is expanded -- its raw effects at its unit's
#   mode and its own gradient there, each linear in theta's features, and a
#   curvature in one of two forms -- fitted to exact solves at a few hundred of
#   the last window's draws of theta. One form is taken for all units where it
#   describes posterior draws better than today's summaries, each unit keeping
#   today's where the form describes its own clearly worse
#   (`_jmap_choose_unitfns`). Chosen
#   instead by how close each form came to the normal at the unit's mode on
#   held-out solves, the functions took nearly every unit and widened the kept
#   draws' latent spread on most of the race's models (gA14 12 against 2.2):
#   where a unit's posterior has heavy tails, today's summaries, score-matched
#   to draws, describe it better than that normal does.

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

"""Chains' latent states under `m` carried to `m2` (`_jmap_carry`). A function
of its own, so that the caller's maps are not captured by a comprehension."""
_jmap_carry_all(m::CTSEMJointMap, m2::CTSEMJointMap, starts) =
    [_jmap_carry(m, m2, s) for s in starts]

"""The common scale on `m` (`_jmap_learn_scale`) from the last full window's
draws carried into `m` and the check window's (`stage`s, each its map and
chains, `nothing` where there was none)."""
function _jmap_scale_stage(m::CTSEMJointMap, stages...)
    cols = Vector{Float64}[]
    for st in stages
        st === nothing && continue
        for r in st.results, t in axes(r.draws, 2)
            x = r.draws[:, t]
            try
                push!(cols, st.map === m ? x : _jmap_carry(st.map, m, x))
            catch err
                _ctsem_must_propagate(err) && rethrow()
            end
        end
    end
    isempty(cols) && return m, nothing
    return _jmap_learn_scale(m, reduce(hcat, cols))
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

"""The members' learnt summaries at one theta, kept for the reverse pass
(`_jmap_at_pullback!`): the features, each function's raw effects at the mode
and curvature, and its curvature's log size (scale form) or its log's
eigenpairs (matrix form)."""
struct _JMapFnAt
    phi::Vector{Float64}
    b::Vector{Vector{Float64}}
    L::Vector{Matrix{Float64}}
    t::Vector{Float64}
    vals::Vector{Vector{Float64}}
    vecs::Vector{Matrix{Float64}}
end

"""The cotangents of the members' learnt summaries, a curvature and a linear
term each, filled by the units' reverse pass (`_jmap_fnbar_record!`)."""
struct _JMapFnBar
    slot::Vector{Int}
    L::Vector{Matrix{Float64}}
    h::Vector{Vector{Float64}}
end

_jmap_fnbar(m::CTSEMJointMap) = m.fns === nothing ? nothing :
    _JMapFnBar(m.fns.slot, [zeros(length(m.P), length(m.P)) for _ in m.fns.fns],
        [zeros(length(m.P)) for _ in m.fns.fns])

# Member `s`'s cotangents where its summary is learnt: from `Q += J' Lam J` the
# curvature takes `J S J'`, from `lin = h - Lam mu` the linear term `linb` and
# the curvature `-linb mu'`.
_jmap_fnbar_record!(::Nothing, s, J, S, linb, mu) = nothing
function _jmap_fnbar_record!(fb::_JMapFnBar, s::Int, J, S, linb, mu)
    k = fb.slot[s]
    k == 0 && return nothing
    nP, d = size(J)
    JS = zeros(nP, d)
    _ctsem_mul!(JS, J, S)
    Lb = fb.L[k]
    _ctsem_mulNT!(Lb, JS, J)
    @inbounds for c in 1:nP, a in 1:nP
        Lb[a, c] -= linb[a] * mu[c]
    end
    @inbounds for a in 1:nP
        fb.h[k][a] = linb[a]
    end
    return nothing
end

_jmap_vech(L::AbstractMatrix) = [L[a, c] for c in axes(L, 2) for a in c:size(L, 1)]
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

"""The map at theta: each member with a learnt summary takes it there, with no
coupling, and the map's scale and functions are dropped from the copy, which
is read in its own coordinates. Also returns what the reverse pass needs
(`_JMapFnAt`), `nothing` without learnt summaries."""
function _jmap_at(m::CTSEMJointMap, theta::AbstractVector)
    fns = m.fns
    fns === nothing && return m, nothing
    nP = length(m.P)
    phi = _jmap_features(fns.features, theta)
    nf = length(fns.fns)
    bs = Vector{Vector{Float64}}(undef, nf)
    Ls = Vector{Matrix{Float64}}(undef, nf)
    ts = zeros(nf)
    vals = Vector{Vector{Float64}}(undef, nf)
    vecs = Vector{Matrix{Float64}}(undef, nf)
    Lam = copy(m.Lam)
    h = copy(m.h)
    G = copy(m.G)
    _laplace_partition(m.sampler.laplace, nf) do mine, _w
        for k in mine
            f = fns.fns[k]
            y = copy(f.a)
            _ctsem_mulTvec!(y, f.B, phi, true, true)
            b = y[1:nP]
            L = if f.matrix
                av = copy(f.Wa)
                _ctsem_mulTvec!(av, f.WB, phi, true, true)
                ev = _ctsem_symeig(_jmap_unvech(av, nP))
                vals[k] = ev.values
                vecs[k] = ev.vectors
                E = _jmap_eigen_rebuild(ev.vectors, exp.(clamp.(ev.values, f.lo, f.hi)))
                RE = zeros(nP, nP)
                _ctsem_mul!(RE, f.root, E)
                out = zeros(nP, nP)
                _ctsem_mul!(out, RE, f.root)
                (out .+ transpose(out)) ./ 2
            else
                t = f.sa
                @inbounds for j in eachindex(phi)
                    t += f.sb[j] * phi[j]
                end
                ts[k] = t
                vals[k] = Float64[]
                vecs[k] = zeros(0, 0)
                exp(clamp(t, f.lo, f.hi)) .* f.N
            end
            hk = y[(nP + 1):end]
            _ctsem_mulvec!(hk, L, b, true, true)
            bs[k] = b
            Ls[k] = L
            Lam[f.s] = L
            h[f.s] = hk
            G[f.s] = zeros(size(m.G[f.s]))
        end
        return true
    end
    return _jmap_with(m; Lam=Lam, h=h, G=G, scale=nothing, fns=nothing),
        _JMapFnAt(phi, bs, Ls, ts, vals, vecs)
end

"""The divided difference of `exp(clamp(x, lo, hi))` between `x` and `y`."""
function _jmap_expclamp_dd(x::Float64, y::Float64, lo::Float64, hi::Float64)
    fx = exp(clamp(x, lo, hi))
    fy = exp(clamp(y, lo, hi))
    abs(x - y) > 1e-9 * max(1.0, abs(x), abs(y)) && return (fx - fy) / (x - y)
    c = (x + y) / 2
    return lo < c < hi ? exp(c) : 0.0
end

"""The learnt summaries' cotangents (`fb`, from the units' reverse pass)
carried back through their functions to theta, added into `gtheta`."""
function _jmap_at_pullback!(gtheta::Vector{Float64}, m::CTSEMJointMap, theta::AbstractVector,
    at::_JMapFnAt, fb::_JMapFnBar)
    fns = m.fns
    nP = length(m.P)
    nf = length(fns.fns)
    phibar = zeros(length(at.phi))
    reduction = ReentrantLock()
    _laplace_partition(m.sampler.laplace, nf) do mine, _w
        pb = zeros(length(at.phi))
        for k in mine
            f = fns.fns[k]
            hb = fb.h[k]
            b = at.b[k]
            L = at.L[k]
            # h = g0 + L b: g0 takes hb, b takes L hb, L takes hb b'.
            Lb = (fb.L[k] .+ transpose(fb.L[k])) ./ 2
            @inbounds for c in 1:nP, a in 1:nP
                Lb[a, c] += (hb[a] * b[c] + b[a] * hb[c]) / 2
            end
            bb = zeros(nP)
            _ctsem_mulvec!(bb, L, hb)
            _ctsem_mulvec!(pb, f.B, vcat(bb, hb), true, true)
            if f.matrix
                # L = R exp(A) R: A takes V ((V' R Lb R V) o F) V', F the
                # eigenvalues' divided differences (Daleckii-Krein), and the
                # lower triangle each entry and its mirror.
                RL = zeros(nP, nP)
                _ctsem_mul!(RL, f.root, Lb)
                M = zeros(nP, nP)
                _ctsem_mul!(M, RL, f.root)
                V = at.vecs[k]
                lam = at.vals[k]
                MV = zeros(nP, nP)
                _ctsem_mul!(MV, M, V)
                K = zeros(nP, nP)
                _ctsem_mulTN!(K, V, MV)
                @inbounds for j in 1:nP, i in 1:nP
                    K[i, j] *= _jmap_expclamp_dd(lam[i], lam[j], f.lo, f.hi)
                end
                VK = zeros(nP, nP)
                _ctsem_mul!(VK, V, K)
                Ab = zeros(nP, nP)
                _ctsem_mulNT!(Ab, VK, V)
                vb = [a == c ? Ab[a, a] : Ab[a, c] + Ab[c, a] for c in 1:nP for a in c:nP]
                _ctsem_mulvec!(pb, f.WB, vb, true, true)
            elseif f.lo < at.t[k] < f.hi
                tb = 0.0
                @inbounds for c in 1:nP, a in 1:nP
                    tb += Lb[a, c] * L[a, c]
                end
                @inbounds for j in eachindex(pb)
                    pb[j] += tb * f.sb[j]
                end
            end
        end
        Base.@lock reduction begin
            phibar .+= pb
        end
        return true
    end
    _jmap_features_pullback!(gtheta, fns.features, theta, phibar)
    return gtheta
end

"""Of a positive semidefinite `L`: its root, the inverse of its root on its
range, and the projector off its range."""
function _jmap_psd_parts(L::Matrix{Float64}; tol::Float64=1e-8)
    E = eigen(Symmetric((L .+ transpose(L)) ./ 2))
    top = max(maximum(E.values), 0.0)
    on = E.values .> tol * max(top, 1e-300)
    V = E.vectors
    lam = max.(E.values, 0.0)
    root = V * Diagonal(sqrt.(lam)) * transpose(V)
    iroot = V * Diagonal([on[j] ? 1 / sqrt(lam[j]) : 0.0 for j in eachindex(lam)]) * transpose(V)
    off = V * Diagonal([on[j] ? 0.0 : 1.0 for j in eachindex(lam)]) * transpose(V)
    return (root=(root .+ transpose(root)) ./ 2, iroot=iroot, off=off)
end

function _jmap_symlog(W::Matrix{Float64})
    E = eigen(Symmetric((W .+ transpose(W)) ./ 2))
    return E.vectors * Diagonal(log.(max.(E.values, 1e-8))) * transpose(E.vectors)
end

"""Every unit's mode at theta and each member's likelihood there as a quadratic
in its raw effects (`Lam`, `h`), as `_jmap_build` forms them at the estimate,
with the member's raw effects at the mode (`b`). `good` is false where some
member's could not be formed."""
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
    good = all(s -> all(isfinite, h[s]), flat)
    return (th=th, Ls=Ls, Lam=Lam, h=h, b=b, good=good)
end

"""Each member's summary under the fitted functions at features `z`, in form
`form` (1 scale, 2 matrix): curvature and linear term."""
function _jmap_fn_summary(fit, k::Int, z::AbstractVector, form::Int, nP::Int)
    y = transpose(fit.BE[k]) * z .+ fit.aE[k]
    L = if form == 1
        exp(clamp(dot(fit.BS[k][:, 1], z) + fit.aS[k][1], fit.srange[k][1] - 0.5,
            fit.srange[k][2] + 0.5)) .* fit.Nbar[k]
    else
        ev = eigen(Symmetric(_jmap_unvech(transpose(fit.BW[k]) * z .+ fit.aW[k], nP)))
        E = ev.vectors * Diagonal(exp.(clamp.(ev.values, fit.wrange[k][1] - 0.5,
            fit.wrange[k][2] + 0.5))) * transpose(ev.vectors)
        R = fit.parts[k].root
        L0 = R * E * R
        (L0 .+ transpose(L0)) ./ 2
    end
    return L, y[(nP + 1):end] .+ L * y[1:nP]
end

"""
    _jmap_fn_rows(stages, n, npar)

Draws of theta to solve at, from the moving chains of each stage (`(map,
results)`), at most `n` spread through each chain's share, and which are held
out: the last quarter of each chain's, a contiguous block, since a draw
between two fitted neighbours of its chain says little about a new one."""
function _jmap_fn_rows(stages, n::Int, npar::Int)
    chains = Tuple{CTSEMJointMap,_ChainResult}[]
    for st in stages
        st === nothing && continue
        moved = _jmap_moved(st.results, npar)
        for (c, r) in enumerate(st.results)
            moved[c] && push!(chains, (st.map, r))
        end
    end
    isempty(chains) && return zeros(npar, 0), Bool[]
    k = cld(n, length(chains))
    cols = Matrix{Float64}[]
    held = Bool[]
    for (mp, r) in chains
        Th = _jmap_spread_columns(_jmap_fit_theta(mp, [r]), k)
        nk = size(Th, 2)
        nh = nk >= 4 ? cld(nk, 4) : 0
        push!(cols, Th)
        append!(held, [t > nk - nh for t in 1:nk])
    end
    return reduce(hcat, cols), held
end

"""
    _jmap_fit_unitfns(m, Theta, held; progress)

Each member's summary as a function of theta, fitted to exact solves
(`_jmap_exact_summaries`) at the columns of `Theta`, in both forms. A member's
summary is written by where it is expanded: its raw effects at its unit's mode
and its own gradient there, each linear in theta's features, and a curvature
that is either the members' mean shape times a log-linear size (scale form) or
the mean curvature's root times the exponential of a symmetric matrix linear in
the features (matrix form), each held to the range the solves showed plus half
a log unit. Expanded at the mode, the unit's centre is right whatever the
curvature, so centre and width are fitted apart. One ridge penalty for all
members, chosen on the `held` solves; the coefficients from all of them.
Which units take which form is chosen on draws (`_jmap_choose_unitfns`).
Returns the fit (`nothing` where fewer than 40 solves succeed) and a summary.
"""
function _jmap_fit_unitfns(m::CTSEMJointMap, Theta::AbstractMatrix, held::AbstractVector{Bool};
    progress=nothing)
    sampler = m.sampler
    flat = _jmap_flat(m)
    nP = length(m.P)
    n0 = size(Theta, 2)
    t0 = time()
    (isempty(flat) || nP == 0 || n0 == 0) && return nothing, nothing
    rows = NamedTuple[]
    heldrows = Bool[]
    for t in 1:n0
        ex = try
            _jmap_exact_summaries(m, view(Theta, :, t))
        catch err
            _ctsem_must_propagate(err) && rethrow()
            nothing
        end
        if ex !== nothing && ex.good
            push!(rows, (theta=Theta[:, t], ex=ex))
            push!(heldrows, held[t])
        end
        _ctsem_call_hook(progress, t, n0)
    end
    n = length(rows)
    info = (solves=n0, solved=n, solve_secs=time() - t0)
    (n >= 40 && 0 < count(heldrows) < n) || return nothing, merge(info, (penalty=Float64[],))
    Th = reduce(hcat, [r.theta for r in rows])
    F = _jmap_features_learn(m, view(Th, :, findall(!, heldrows)))
    Z = _jmap_feature_rows(F, Th)
    nv = nP * (nP + 1) ÷ 2

    # Targets a member, on every row.
    YE = Matrix{Float64}[]
    YS = Matrix{Float64}[]
    YW = Matrix{Float64}[]
    Nbar = Matrix{Float64}[]
    parts = NamedTuple[]
    srange = Tuple{Float64,Float64}[]
    wrange = Tuple{Float64,Float64}[]
    for s in flat
        ye = zeros(n, 2nP)
        ys = zeros(n, 1)
        L0 = zeros(nP, nP)
        top = maximum(tr(r.ex.Lam[s]) for r in rows)
        N = zeros(nP, nP)
        for (i, r) in enumerate(rows)
            L = r.ex.Lam[s]
            ye[i, 1:nP] .= r.ex.b[s]
            ye[i, (nP + 1):end] .= r.ex.h[s] .- L * r.ex.b[s]
            ys[i, 1] = log(max(tr(L), 1e-9 * max(top, 1e-300)))
            N .+= L ./ exp(ys[i, 1])
            L0 .+= L
        end
        pt = _jmap_psd_parts(L0 ./ n)
        yw = zeros(n, nv)
        lo = Inf
        hi = -Inf
        for (i, r) in enumerate(rows)
            W = _jmap_symlog(pt.iroot * r.ex.Lam[s] * pt.iroot .+ pt.off)
            yw[i, :] .= _jmap_vech(W)
            ev = eigvals(Symmetric(W))
            lo = min(lo, minimum(ev))
            hi = max(hi, maximum(ev))
        end
        push!(YE, ye); push!(YS, ys); push!(YW, yw); push!(Nbar, N ./ n)
        push!(parts, pt); push!(srange, extrema(ys)); push!(wrange, (lo, hi))
    end
    grid = (1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0)
    lamE = _jmap_ridge_penalty(Z, YE; grid, held=heldrows)
    lamS = _jmap_ridge_penalty(Z, YS; grid, held=heldrows)
    lamW = _jmap_ridge_penalty(Z, YW; grid, held=heldrows)
    BE, aE = _jmap_ridge(Z, YE, lamE)
    BS, aS = _jmap_ridge(Z, YS, lamS)
    BW, aW = _jmap_ridge(Z, YW, lamW)
    kof = zeros(Int, length(sampler.flat_unit))
    for (k, s) in enumerate(flat)
        kof[s] = k
    end
    fit = (F=F, kof=kof, BE=BE, aE=aE, BS=BS, aS=aS, BW=BW, aW=aW, Nbar=Nbar,
        parts=parts, srange=srange, wrange=wrange)
    return fit, merge(info, (penalty=[lamE, lamS, lamW], held=count(heldrows),
        secs=time() - t0))
end

"""The units' functions as `fit` gives them, each unit `U` in the form
`form[U]` (1 today's summaries, 2 scale, 3 matrix)."""
function _jmap_unitfns_build(m::CTSEMJointMap, fit, form::AbstractVector{Int})
    nflat = length(m.sampler.flat_unit)
    fnlist = _JMapUnitFn[]
    slot = zeros(Int, nflat)
    for U in eachindex(form)
        form[U] == 1 && continue
        for s in m.members[U]
            k = fit.kof[s]
            k == 0 && continue
            fn = if form[U] == 2
                _JMapUnitFn(s, false, fit.BE[k], fit.aE[k], fit.BS[k][:, 1], fit.aS[k][1],
                    fit.srange[k][1] - 0.5, fit.srange[k][2] + 0.5, fit.Nbar[k], zeros(0, 0),
                    Float64[], zeros(0, 0))
            else
                _JMapUnitFn(s, true, fit.BE[k], fit.aE[k], Float64[], 0.0,
                    fit.wrange[k][1] - 0.5, fit.wrange[k][2] + 0.5, zeros(0, 0), fit.BW[k],
                    fit.aW[k], fit.parts[k].root)
            end
            push!(fnlist, fn)
            slot[s] = length(fnlist)
        end
    end
    isempty(fnlist) && return _jmap_with(m; fns=nothing)
    return _jmap_with(m; fns=_JMapUnitFns(fit.F, fnlist, slot))
end

"""
    _jmap_choose_unitfns(m, fit, stages; maxdraws, progress)

Which units take the functions `fit` holds, and in which form, judged on
posterior draws (each stage's moving chains, at most `maxdraws`): each unit
keeps today's summaries or takes a form by the draws' log density under the
map's conditional normal at their theta, `log det R_U - |z_U|^2 / 2`. A proper
score, so the map that describes the draws best wins, heavy tails and all,
where a comparison with the normal at each unit's mode prefers whatever
matches that normal. Today's summaries were refitted from the last window's
draws, so on those they are scored in sample: the choice leans their way. A
form is taken for every unit where its gain a draw, summed over the units,
is above zero by the one-sided 95 per cent t bar on the chains' mean gains
(`_jmap_unitfns_decide`), since draws within a chain are correlated (a
chain's draws in both stages are one group: the check window continues the
window's chains); a unit then keeps today's summaries where the form scores
it lower by the same bar on its own chains, or fails at any draw. Units
taking a form each on its own gain, with no margin, widened the
random-drift fixture's kept spread from 1.4 to 5 on gains of hundredths of a
nat a draw; with each unit held to its own margin, the 200-person written
stand-in kept 112 of 200 units on today's summaries, which scored its draws
8.6 a draw above today's where the matrix form for all units scored 17.4.
On the random-drift fixture both forms score below today's summaries in
total, so no form is taken. Today's summaries were refitted on the last
window's draws, most of those scored, so the comparison leans their way; the
record gives the leading form's gain on each stage's draws (`gain_window`,
`gain_check`) to measure it.
Draws are read in the loadings' signs at the estimate
(`_jmap_reflect!`), where the map is used: today's summaries couple a member
to the loadings linearly and the functions do not, so a flipped draw would
count against today's alone.
Returns the map and a summary (scores a draw, summed over units).
"""
function _jmap_choose_unitfns(m::CTSEMJointMap, fit, stages; maxdraws::Int=400,
    progress=nothing)
    sampler = m.sampler
    laplace = sampler.laplace
    t0 = time()
    picks = Tuple{CTSEMJointMap,_ChainResult,Int,Int,Int}[]
    nchain = 0
    for (s, st) in enumerate(stages)
        st === nothing && continue
        moved = _jmap_moved(st.results, m.npar)
        nchain = max(nchain, length(st.results))
        for (c, r) in enumerate(st.results)
            moved[c] || continue
            for t in axes(r.draws, 2)
                push!(picks, (st.map, r, t, c, s))
            end
        end
    end
    isempty(picks) && return m, nothing
    nd = length(picks)
    keep = nd > maxdraws ? unique(round.(Int, range(1, nd; length=maxdraws))) : collect(1:nd)
    units = [U for U in 1:sampler.nunits if sampler.udims[U] > 0 &&
             any(s -> fit.kof[s] > 0, m.members[U])]
    m0 = _jmap_with(m; fns=nothing)
    cands = (m0, _jmap_unitfns_build(m0, fit, fill(2, sampler.nunits)),
        _jmap_unitfns_build(m0, fit, fill(3, sampler.nunits)))
    score = zeros(3, sampler.nunits, nchain)
    drawn = zeros(Int, nchain)
    # The same by stage, for the record.
    sscore = zeros(3, sampler.nunits, length(stages))
    sdrawn = zeros(Int, length(stages))
    for (i, j) in enumerate(keep)
        mp, r, t, ch, st = picks[j]
        point = try
            _jmap_point(mp, view(r.draws, :, t))
        catch err
            _ctsem_must_propagate(err) && rethrow()
            nothing
        end
        point === nothing && continue
        theta, x = point
        _jmap_reflect!(m0, theta, x)
        th = _laplace_extend(laplace, theta)
        Ls = _laplace_popchols(th, laplace.spec)
        mu = th[m.P]
        shift = th[m.R] .- m.thref[m.R]
        at = (cands[1], first(_jmap_at(cands[2], theta)), first(_jmap_at(cands[3], theta)))
        _laplace_partition(laplace, length(units)) do mine, _w
            for q in mine
                U = units[q]
                u = view(x, _sample_urange(sampler, U))
                for k in 1:3
                    v = try
                        F, c = _jmap_unit(at[k], Ls, mu, shift, th, U)
                        _jmap_halflogdet(F) - sum(abs2, _jmap_umul(F, u .- c)) / 2
                    catch err
                        _ctsem_must_propagate(err) && rethrow()
                        -Inf
                    end
                    score[k, U, ch] += isfinite(v) ? v : -Inf
                    sscore[k, U, st] += isfinite(v) ? v : -Inf
                end
            end
            return true
        end
        drawn[ch] += 1
        sdrawn[st] += 1
        _ctsem_call_hook(progress, i, length(keep))
    end
    chains = findall(>(0), drawn)
    used = sum(drawn)
    used == 0 && return m, nothing
    d = _jmap_unitfns_decide(score, drawn, units)
    form = d.form
    # The leading form's gain on each stage's draws, over the units it and
    # today's summaries score at every draw.
    lead = d.lead > 1 ? d.lead : 3
    both = [U for U in units if all(c -> isfinite(score[lead, U, c]) &&
                                         isfinite(score[1, U, c]), chains)]
    bystage = [s <= length(sdrawn) && sdrawn[s] > 0 ?
        sum(sscore[lead, U, s] - sscore[1, U, s] for U in both; init=0.0) / sdrawn[s] :
        NaN for s in 1:2]
    # The record's totals over the units every candidate could score.
    totals = zeros(4)
    for U in units
        all(isfinite, view(score, :, U, chains)) || continue
        for c in chains
            for k in 1:3
                totals[k] += score[k, U, c]
            end
            totals[4] += score[form[U], U, c]
        end
    end
    totals ./= used
    info = (units=length(units), form=d.chosen, scale=count(==(2), form),
        matrix=count(==(3), form), optout=d.optout, draws=used, chains=length(chains),
        lead=d.lead, gain=d.gain, gain_se=d.se, gain_window=bystage[1],
        gain_check=bystage[2], score_today=totals[1], score_scale=totals[2],
        score_matrix=totals[3], score_chosen=totals[4], choose_secs=time() - t0)
    return _jmap_unitfns_build(m0, fit, form), info
end

# One-sided 95 per cent quantiles of Student's t, by degrees of freedom.
const _JMAP_T95 = (6.314, 2.920, 2.353, 2.132, 2.015, 1.943, 1.895, 1.860, 1.833, 1.812)

_jmap_t95(df::Int) = df < 1 ? Inf : df <= length(_JMAP_T95) ? _JMAP_T95[df] : 1.645 + 1.6 / df

"""
    _jmap_unitfns_decide(score, drawn, units)

The units' form from their scores: `score[k, U, c]` is form `k`'s log density
of unit `U`'s draws summed over chain `c`'s `drawn[c]` draws, form 1 today's
summaries, 2 the scale form, 3 the matrix form. A form's gain is the mean
over chains of each chain's gain a draw, summed over the units it and today's
summaries score at every draw; its bound is the gain less the one-sided 95
per cent t quantile on the chains times their standard error. The form with
the larger bound above zero is taken for every unit in `units`, except a unit
the form fails on at any draw and a unit whose own bound, its gain plus the
quantile times its standard error, is below zero: those keep today's
summaries. A unit whose today's summaries fail where the form does not takes
the form. Returns the forms, the form chosen (1 for none), the count kept on
today's summaries, and the leading form's gain and standard error (`lead` 0
where neither can be read).
"""
function _jmap_unitfns_decide(score::Array{Float64,3}, drawn::AbstractVector{Int},
    units::AbstractVector{Int})
    chains = findall(>(0), drawn)
    nc = length(chains)
    q = _jmap_t95(nc - 1)
    scored(k, U) = all(c -> isfinite(score[k, U, c]), chains)
    chosen = 1
    best = 0.0
    lead, lgain, lse, lbound = 0, NaN, NaN, -Inf
    for k in 2:3
        both = [U for U in units if scored(k, U) && scored(1, U)]
        means = [sum(score[k, U, c] - score[1, U, c] for U in both; init=0.0) / drawn[c]
                 for c in chains]
        g = nc > 0 ? sum(means) / nc : NaN
        se = nc > 1 ? std(means) / sqrt(nc) : Inf
        bound = nc > 1 ? g - q * se : -Inf
        if bound > lbound
            lead, lgain, lse, lbound = k, g, se, bound
        end
        if bound > best
            best = bound
            chosen = k
        end
    end
    form = ones(Int, size(score, 2))
    optout = 0
    if chosen > 1
        for U in units
            if !scored(chosen, U)
                optout += 1
            elseif !scored(1, U)
                form[U] = chosen
            else
                gains = [(score[chosen, U, c] - score[1, U, c]) / drawn[c] for c in chains]
                if sum(gains) / nc + q * std(gains) / sqrt(nc) < 0
                    optout += 1
                else
                    form[U] = chosen
                end
            end
        end
    end
    return (form=form, chosen=chosen, optout=optout, lead=lead, gain=lgain, se=lse)
end

"""A random scale and random learnt summaries on `m`, for the exactness check
(`ctsem_sample_map_check`): every member alternately in the scale and the
matrix form."""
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
        nv = nP * (nP + 1) ÷ 2
        list = _JMapUnitFn[]
        slot = zeros(Int, length(m.sampler.flat_unit))
        for (k, s) in enumerate(flat)
            B = 0.05 .* randn(rng, npar, 2nP)
            a = vcat(m.thref[m.P], 0.1 .* randn(rng, nP))
            L0 = m.Lam[s] .+ 0.1 .* Matrix{Float64}(I, nP, nP)
            fn = if isodd(k)
                _JMapUnitFn(s, false, B, a, 0.1 .* randn(rng, npar), 0.1 * randn(rng),
                    -20.0, 20.0, L0 ./ tr(L0), zeros(0, 0), Float64[], zeros(0, 0))
            else
                _JMapUnitFn(s, true, B, a, Float64[], 0.0, -3.0, 3.0, zeros(0, 0),
                    0.05 .* randn(rng, npar, nv), 0.1 .* randn(rng, nv),
                    _jmap_psd_parts(L0).root)
            end
            push!(list, fn)
            slot[s] = length(list)
        end
        ufns = _JMapUnitFns(F, list, slot)
    end
    return _jmap_with(m; scale=sc, fns=ufns)
end
