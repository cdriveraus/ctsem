# The mixture measurement update's forward pass, tape hooks and reverse; see
# mixture_types.jl for what it is. A PROTOTYPE: value and adjoint gradient.

const _MIX_NO_STATES = Int[]
const _GL_CACHE = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
const _GL_CACHE_LOCK = ReentrantLock()

"""
    _gauss_legendre01(k)

Gauss-Legendre nodes and weights on (0, 1), by Golub-Welsch.
"""
function _gauss_legendre01(k::Int)
    k >= 1 || throw(ArgumentError("need at least one node"))
    lock(_GL_CACHE_LOCK) do
        cached = get(_GL_CACHE, k, nothing)
        cached === nothing || return cached
        built = if k == 1
            ([0.5], [1.0])
        else
            beta = [i / sqrt(4i^2 - 1) for i in 1:(k - 1)]
            e = eigen(SymTridiagonal(zeros(k), beta))
            ((e.values .+ 1) ./ 2, e.vectors[1, :] .^ 2)
        end
        _GL_CACHE[k] = built
        return built
    end
end

"""Whether this row takes the mixture update (`_ekf_mixture_update!`)."""
@inline function _ekf_mixture_row(ws::ContinuousEKFWorkspace, observed)
    mix = ws.mix
    _mixture_possible(mix) || return false
    ws.hyb.active && return false
    cfg = _CTSEM_MIXTURE[]
    if cfg.nodes > 0 && !isempty(mix.S)
        for i in observed
            mix.items[i] && return true
        end
    end
    if _mixture_hidden(cfg)
        for i in observed
            mix.wiener[i] && return true
        end
    end
    return false
end

"""
    _ekf_mixture_update!(ws, pars, data, obs_col, observed, log2π_const, trace,
        context, steps)

One row's mixture update. With `S` the states read by a non-mean cell of an
observed item (`_ctsem_mixture_states`), `B` the factor columns over `S`
(`_moment_class_factor!`: rows `S` the prior's Cholesky factor there, the other
rows the other states' regression on `S`) and `z_q` the product Gauss-Hermite
nodes, component `q` starts from the prior `m0 + B z_q`, `P0 - B B'` (zero in
the rows and columns of `S`), evaluates the update group there and runs the
row's ordinary update (`_ekf_update_kinds!`), giving `L_q` and a posterior.
A Wiener item's hidden variables multiply the components (Gauss-Legendre over
a uniform nondecision time and start) and add one, a contaminant whose
posterior is the prior. The row's log likelihood is `log sum_q w_q L_q`, its
posterior the mixture collapsed to its mean and covariance.
"""
function _ekf_mixture_update!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed, log2π_const, trace, context, steps::Int)
    T = eltype(ws.state)
    cfg = _CTSEM_MIXTURE[]
    mix = ws.mix
    n = ws.state_dim
    all_params = getdata(pars)
    useS = false
    if cfg.nodes > 0 && !isempty(mix.S)
        for i in observed
            mix.items[i] && (useS = true; break)
        end
    end
    R = useS ? mix.S : _MIX_NO_STATES
    r = length(R)
    nq = useS ? cfg.nodes : 1
    Jq = nq^r
    wrow = 0
    if _mixture_hidden(cfg)
        for i in observed
            mix.wiener[i] && (wrow = i; break)
        end
    end
    hst0 = wrow > 0 && cfg.st0 != (0, 0)
    hsz = wrow > 0 && cfg.sz != (0, 0)
    hcont = wrow > 0 && cfg.pcont != (0, 0)
    na = hst0 ? cfg.nst0 : 1
    nb = hsz ? cfg.nsz : 1
    Jm = Jq * na * nb
    J = Jm + (hcont ? 1 : 0)
    cont = hcont ? J : 0

    # The prior, symmetric from its lower triangle, its factor over S, and
    # the covariance given S.
    m0 = mix.m0
    P0 = mix.P0
    Pc = mix.Pc
    Pp = ws.P_predict.data
    @inbounds for j in 1:n
        m0[j] = ws.state[j]
        for i in 1:n
            P0[i, j] = _ctsem_lower(Pp, i, j)
        end
    end
    if size(mix.B) != (n, r)
        mix.B = zeros(T, n, r)
    end
    B = mix.B
    r > 0 && (_moment_class_factor!(B, P0, R, 0, n) || return nothing)
    @inbounds for j in 1:n, i in 1:n
        acc = P0[i, j]
        for q in 1:r
            acc -= B[i, q] * B[j, q]
        end
        Pc[i, j] = acc
    end
    @inbounds for s in R, i in 1:n
        Pc[s, i] = zero(T)
        Pc[i, s] = zero(T)
    end

    if length(mix.lls) != J
        resize!(mix.lls, J)
        resize!(mix.logw, J)
        mix.means = zeros(T, n, J)
        mix.covs = zeros(T, n, n, J)
    end
    lls = mix.lls
    logw = mix.logw
    means = mix.means
    covs = mix.covs

    gx, gw = nq > 1 ? _gauss_hermite(nq) : ([0.0], [sqrt(pi)])
    ga, wa = _gauss_legendre01(na)
    gb, wbw = _gauss_legendre01(nb)

    st0 = zero(T)
    sz = zero(T)
    p = zero(T)
    yabs = 0.0
    if wrow > 0
        hst0 && (st0 = pars.PARS[cfg.st0[1], cfg.st0[2]])
        hsz && (sz = pars.PARS[cfg.sz[1], cfg.sz[2]])
        hcont && (p = pars.PARS[cfg.pcont[1], cfg.pcont[2]])
        yabs = abs(Float64(data[wrow, obs_col]))
    end
    edge = yabs - cfg.edge

    record = _record_mixture_begin!(trace, J, r, n, R)
    z = zeros(r)
    for jj in 1:J
        if jj == cont
            lls[jj] = yabs < cfg.contmax ? T(log(0.5 / cfg.contmax)) : T(-Inf)
            logw[jj] = log(p)
            @inbounds for j in 1:n
                means[j, jj] = m0[j]
                for i in 1:n
                    covs[i, j, jj] = P0[i, j]
                end
            end
            fill!(z, 0.0)
            _record_mixture_component!(record, jj, 1, 0, z, 0.5, 0.5, false, zero(T))
            continue
        end
        k = jj - 1
        ib = k % nb + 1
        k = k ÷ nb
        ia = k % na + 1
        q = k ÷ na
        lw = zero(T)
        for d in 1:r
            id = q % nq + 1
            q = q ÷ nq
            z[d] = sqrt(2.0) * gx[id]
            lw += log(gw[id] / sqrt(pi))
        end
        @inbounds for i in 1:n
            acc = m0[i]
            for d in 1:r
                acc += B[i, d] * z[d]
            end
            ws.state[i] = acc
        end
        copyto!(Pp, Pc)
        start = _mixture_entry_count(trace) + 1
        if !isempty(ws.update_param_indices)
            _record_group!(trace, 3, ws.update_param_indices, all_params, context)
            apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
                ws.sp.update_transforms, context)
        end
        trunc = false
        taub = zero(T)
        wbase = zero(T)
        if hst0 || hsz
            taub = pars.WIENER[wrow, 2]
            wbase = pars.WIENER[wrow, 3]
            if hst0
                lo = taub - st0 / 2
                if edge < taub + st0 / 2 && edge > lo
                    trunc = true
                    span = edge - lo
                    pars.WIENER[wrow, 2] = lo + span * ga[ia]
                    lw += log(span / st0)
                else
                    pars.WIENER[wrow, 2] = lo + st0 * ga[ia]
                end
                lw += log(wa[ia])
            end
            if hsz
                wnode = wbase + sz * (gb[ib] - 0.5)
                # A start outside (0, 1) is no start: the Wiener series reads
                # anything there (+2.7e10 on a fit whose sz ran to 1e6).
                if !(zero(T) < wnode < one(T))
                    pars.WIENER[wrow, 2] = taub
                    pars.WIENER[wrow, 3] = wbase
                    return nothing
                end
                pars.WIENER[wrow, 3] = wnode
                lw += log(wbw[ib])
            end
            _record_mixshift!(trace, jj)
        end
        hcont && (lw += log1p(-p))
        if !ws.manifestvar_static
            ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ, pars.MANIFESTVAR,
                _ctsem_manifestvar_code(ws.sp), ws.manifest_dim)
            _record_theta!(trace, pars, ws.manifest_dim)
        end
        ll = _ekf_update_kinds!(ws, pars, data, obs_col, observed, log2π_const, trace,
            nothing, context, steps, nothing)
        if hst0 || hsz
            pars.WIENER[wrow, 2] = taub
            pars.WIENER[wrow, 3] = wbase
        end
        ll === nothing && return nothing
        lls[jj] = ll
        logw[jj] = lw
        Pu = ws.P_update.data
        @inbounds for j in 1:n
            means[j, jj] = ws.state[j]
            for i in 1:n
                covs[i, j, jj] = _ctsem_lower(Pu, i, j)
            end
        end
        _record_mixture_component!(record, jj, start, _mixture_entry_count(trace), z,
            ga[ia], gb[ib], trunc, taub)
    end

    # Collapse.
    amax = T(-Inf)
    for j in 1:J
        a = logw[j] + lls[j]
        a > amax && (amax = a)
    end
    isfinite(amax) || return nothing
    tot = zero(T)
    for j in 1:J
        tot += exp(logw[j] + lls[j] - amax)
    end
    L = amax + log(tot)
    μ = view(ws.state, 1:n)
    fill!(μ, zero(T))
    Σ = ws.P_update.data
    fill!(Σ, zero(T))
    @inbounds for j in 1:J
        π = exp(logw[j] + lls[j] - L)
        iszero(π) && continue
        for i in 1:n
            μ[i] += π * means[i, j]
        end
    end
    @inbounds for j in 1:J
        π = exp(logw[j] + lls[j] - L)
        iszero(π) && continue
        for b in 1:n, a in 1:n
            Σ[a, b] += π * (covs[a, b, j] + (means[a, j] - μ[a]) * (means[b, j] - μ[b]))
        end
    end
    copyto!(Pp, P0)
    _record_mixture_end!(trace, record, mix, J, r, cont, wrow, yabs, edge, st0, sz, p)
    return L
end

# Tape hooks: every trace but the adjoint tape ignores them.
@inline _record_mixture_begin!(::Any, args...) = nothing
@inline _mixture_entry_count(::Any) = 0
@inline _mixture_entry_count(tape::CTSEMAdjointTape) = length(tape.program)
@inline _record_mixshift!(::Any, jj) = nothing
@inline _record_mixshift!(tape::CTSEMAdjointTape, jj::Int) = _tape_push!(tape, :mixshift, jj)
@inline _record_mixture_component!(::Nothing, args...) = nothing
@inline _record_mixture_end!(::Any, ::Nothing, args...) = nothing

function _record_mixture_begin!(tape::CTSEMAdjointTape{T}, J::Int, r::Int, n::Int,
    R) where {T}
    index = (tape.nmixtures += 1)
    index > length(tape.mixtures) && push!(tape.mixtures, CTSEMMixtureRecord{T}())
    rec = tape.mixtures[index]
    _tape_push!(tape, :mixbegin, index)
    rec.begin_entry = length(tape.program)
    resize!(rec.starts, J)
    resize!(rec.stops, J)
    rec.S = collect(Int, R)
    size(rec.z) == (r, J) || (rec.z = zeros(r, J))
    resize!(rec.gst0, J)
    resize!(rec.gsz, J)
    resize!(rec.trunc, J)
    resize!(rec.taub, J)
    return rec
end

function _record_mixture_component!(rec::CTSEMMixtureRecord{T}, jj::Int, start::Int,
    stop::Int, z, ga, gb, trunc::Bool, taub) where {T}
    rec.starts[jj] = start
    rec.stops[jj] = stop
    for d in eachindex(z)
        rec.z[d, jj] = z[d]
    end
    rec.gst0[jj] = ga
    rec.gsz[jj] = gb
    rec.trunc[jj] = trunc
    rec.taub[jj] = taub
    return nothing
end

function _record_mixture_end!(tape::CTSEMAdjointTape{T}, rec::CTSEMMixtureRecord{T},
    mix, J::Int, r::Int, cont::Int, wrow::Int, yabs, edge, st0, sz, p) where {T}
    rec.logw = copy(mix.logw)
    rec.lls = copy(mix.lls)
    rec.means = copy(mix.means)
    rec.covs = copy(mix.covs)
    rec.B = copy(mix.B)
    rec.cont = cont
    rec.wrow = wrow
    rec.yabs = Float64(yabs)
    rec.edge = Float64(edge)
    rec.st0 = st0
    rec.sz = sz
    rec.p = p
    _tape_push!(tape, :mixture, tape.program[rec.begin_entry][2])
    return nothing
end

"""
    _reverse_mixture!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, rec, sp, aws, n, m, dyn)

Reverse one row's mixture update, given the cotangents of its collapsed
posterior in `x̄`, `P̄` and a unit cotangent of its log likelihood; returns
the program index of the row's `:mixbegin`, where the walk goes on.

With `a_q = log w_q + log L_q`, `π = softmax(a)`, `μ = sum π_q m_q` and
`Σ = sum π_q (P_q + d_q d_q')`, `d_q = m_q - μ`:

    ā_q = π_q (1 + h_q - sum_k π_k h_k),  h_q = μ̄'m_q + <Σ̄, P_q + d_q d_q'>
    m̄_q = π_q (μ̄ + (Σ̄ + Σ̄') d_q),        P̄_q = π_q Σ̄

and each component's entries are walked with those, `ā_q` the cotangent of
its log likelihood (`_reverse_entry!`'s `llbar`). A component's prior
`m0 + B z_q`, `P0 - B B'` then hands its cotangents to `m0`, `P0` and `B`, and
`B` to `P0` through the factor (`_moment_class_factor_pullback!`).
"""
function _reverse_mixture!(x̄::Vector{T}, P̄::Matrix{T}, Θ̄::Matrix{T}, θ̄, θ̄ca,
    tape::CTSEMAdjointTape{T}, rec::CTSEMMixtureRecord{T}, sp, aws, n::Int, m::Int,
    dyn) where {T}
    cfg = _CTSEM_MIXTURE[]
    J = length(rec.lls)
    r = length(rec.S)
    means = rec.means
    covs = rec.covs
    amax = T(-Inf)
    for j in 1:J
        a = rec.logw[j] + rec.lls[j]
        a > amax && (amax = a)
    end
    π = zeros(T, J)
    for j in 1:J
        π[j] = exp(rec.logw[j] + rec.lls[j] - amax)
    end
    π ./= sum(π)
    μ = zeros(T, n)
    for j in 1:J
        iszero(π[j]) && continue
        for i in 1:n
            μ[i] += π[j] * means[i, j]
        end
    end
    μ̄ = copy(x̄)
    Σ̄ = copy(P̄)
    Σ̄s = Σ̄ .+ transpose(Σ̄)
    d = zeros(T, n)
    Σ̄d = zeros(T, n)
    h = zeros(T, J)
    for j in 1:J
        iszero(π[j]) && continue
        hj = zero(T)
        for i in 1:n
            d[i] = means[i, j] - μ[i]
            hj += μ̄[i] * means[i, j]
        end
        for b in 1:n, a in 1:n
            hj += Σ̄[a, b] * (covs[a, b, j] + d[a] * d[b])
        end
        h[j] = hj
    end
    hbar = sum(π .* h)
    x̄0 = zeros(T, n)
    P̄0 = zeros(T, n, n)
    B̄ = zeros(T, n, r)
    pbar = zero(T)
    hascont = rec.cont > 0
    for j in 1:J
        iszero(π[j]) && continue
        abar = π[j] * (one(T) + h[j] - hbar)
        for i in 1:n
            d[i] = means[i, j] - μ[i]
        end
        _ctsem_mulvec!(Σ̄d, Σ̄s, d)
        if j == rec.cont
            for i in 1:n
                x̄0[i] += π[j] * (μ̄[i] + Σ̄d[i])
            end
            P̄0 .+= π[j] .* Σ̄
            pbar += abar / rec.p
            continue
        end
        hascont && (pbar -= abar / (one(T) - rec.p))
        for i in 1:n
            x̄[i] = π[j] * (μ̄[i] + Σ̄d[i])
        end
        P̄ .= π[j] .* Σ̄
        snapτ = zero(T)
        snapw = zero(T)
        if rec.wrow > 0
            snapτ = θ̄ca.WIENER[rec.wrow, 2]
            snapw = θ̄ca.WIENER[rec.wrow, 3]
        end
        e = rec.stops[j]
        while e >= rec.starts[j]
            kind, idx = tape.program[e]
            if kind === :mixshift
                _reverse_mixshift!(θ̄ca, rec, cfg, j, abar, snapτ, snapw)
            else
                _reverse_entry!(kind, idx, x̄, P̄, Θ̄, θ̄, θ̄ca, tape, sp, aws, n, m, dyn,
                    abar)
            end
            e -= 1
        end
        # x_q = m0 + B z_q and P_q = P0 - B B', zero in S's rows and columns.
        for i in 1:n
            x̄0[i] += x̄[i]
            for dd in 1:r
                B̄[i, dd] += x̄[i] * rec.z[dd, j]
            end
        end
        for s in rec.S, i in 1:n
            P̄[s, i] = zero(T)
            P̄[i, s] = zero(T)
        end
        P̄0 .+= P̄
        for dd in 1:r, i in 1:n
            acc = zero(T)
            for k in 1:n
                acc += (P̄[i, k] + P̄[k, i]) * rec.B[k, dd]
            end
            B̄[i, dd] -= acc
        end
    end
    hascont && (θ̄ca.PARS[cfg.pcont[1], cfg.pcont[2]] += pbar)
    if r > 0
        ms = (G=zeros(T, n, r), U=zeros(T, r, r), Ubar=zeros(T, r, r), Pp=zeros(T, r, r),
            cholB=zeros(T, r, r), cholZ=zeros(T, r, r))
        _moment_class_factor_pullback!(P̄0, rec.B, B̄, rec.S, 0, n, ms)
    end
    copyto!(x̄, x̄0)
    copyto!(P̄, P̄0)
    return rec.begin_entry
end

"""A component's hidden-variable shift, reversed: the nondecision time's and
start's cotangents within the component (since `snapτ`, `snapw`) to `st0`,
`sz` and the base nondecision time, and the cut range's log weight's."""
function _reverse_mixshift!(θ̄ca, rec::CTSEMMixtureRecord{T}, cfg, j::Int, abar::T,
    snapτ::T, snapw::T) where {T}
    W = θ̄ca.WIENER
    w = rec.wrow
    if cfg.st0 != (0, 0)
        Δ = W[w, 2] - snapτ
        g = rec.gst0[j]
        if rec.trunc[j]
            span = rec.edge - (rec.taub[j] - rec.st0 / 2)
            W[w, 2] += -g * Δ - abar / span
            θ̄ca.PARS[cfg.st0[1], cfg.st0[2]] += -(1 - g) / 2 * Δ +
                abar * (T(0.5) / span - one(T) / rec.st0)
        else
            θ̄ca.PARS[cfg.st0[1], cfg.st0[2]] += (g - 0.5) * Δ
        end
    end
    if cfg.sz != (0, 0)
        θ̄ca.PARS[cfg.sz[1], cfg.sz[2]] += (rec.gsz[j] - 0.5) * (W[w, 3] - snapw)
    end
    return nothing
end

"""Whether an objective's model takes the mixture update under the session's
settings: its Hessian is then differences of adjoint gradients, since the
hand-coded second order has no mixture step."""
function _ctsem_mixture_active(sp::EKFParameters)
    cfg = _CTSEM_MIXTURE[]
    (cfg.nodes > 0 || _mixture_hidden(cfg)) || return false
    ws = _init_continuous_ekf_workspace(Float64, sp)
    return (cfg.nodes > 0 && !isempty(ws.mix.S)) ||
        (_mixture_hidden(cfg) && any(ws.mix.wiener))
end

# Generation: the trial's hidden variables drawn as the update integrates
# them -- a contaminant with probability p, uniform on (0, contmax) at either
# boundary (its signed time returned as `cont`, else 0), otherwise a
# nondecision time uniform over tau +- st0/2 and a start uniform over
# w +- sz/2. Draws nothing, and leaves the stream alone, when no hidden
# variable is set.
function _wiener_hidden_draw(pars, tau::Float64, w::Float64, rng)
    cfg = _CTSEM_MIXTURE[]
    _mixture_hidden(cfg) || return tau, w, 0.0
    if cfg.pcont != (0, 0)
        p = Float64(_primal(pars.PARS[cfg.pcont[1], cfg.pcont[2]]))
        uc = rand(rng)
        ut = rand(rng)
        us = rand(rng)
        uc < p && return tau, w, cfg.contmax * ut * (us < 0.5 ? -1.0 : 1.0)
    end
    if cfg.st0 != (0, 0)
        tau += Float64(_primal(pars.PARS[cfg.st0[1], cfg.st0[2]])) * (rand(rng) - 0.5)
    end
    if cfg.sz != (0, 0)
        w += Float64(_primal(pars.PARS[cfg.sz[1], cfg.sz[2]])) * (rand(rng) - 0.5)
    end
    return tau, w, 0.0
end
