# The mixture measurement update's forward pass, tape hooks and reverse; see
# mixture_types.jl for what it is.

"""Whether this row takes the mixture update (`_ekf_mixture_update!`): an
observed item has a non-mean cell that reads a state."""
@inline function _ekf_mixture_row(ws::ContinuousEKFWorkspace, observed)
    _mixture_possible(ws) || return false
    ws.hyb.active && return false
    items = ws.mix.items
    for i in observed
        @inbounds items[i] && return true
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
The row's log likelihood is `log sum_q w_q L_q`, its posterior the mixture
collapsed to its mean and covariance.
"""
function _ekf_mixture_update!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed, log2π_const, trace, context, steps::Int)
    T = eltype(ws.state)
    mix = ws.mix
    n = ws.state_dim
    all_params = getdata(pars)
    R = mix.S
    r = length(R)
    nq = ws.sp.measurement.nodes
    J = nq^r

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
    _moment_class_factor!(B, P0, R, 0, n) || return nothing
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

    gx, gw = _gauss_hermite(nq)
    record = _record_mixture_begin!(trace, J, r, n, R)
    z = zeros(r)
    for jj in 1:J
        q = jj - 1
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
        if !ws.manifestvar_static
            ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ, pars.MANIFESTVAR,
                _ctsem_manifestvar_code(ws.sp), ws.manifest_dim)
            _record_theta!(trace, pars, ws.manifest_dim)
        end
        ll = _ekf_update_kinds!(ws, pars, data, obs_col, observed, log2π_const, trace,
            nothing, context, steps, nothing)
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
        _record_mixture_component!(record, jj, start, _mixture_entry_count(trace), z)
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
    _record_mixture_end!(trace, record, mix)
    return L
end

# Tape hooks: every trace but the adjoint tape ignores them.
@inline _record_mixture_begin!(::Any, args...) = nothing
@inline _mixture_entry_count(::Any) = 0
@inline _mixture_entry_count(tape::CTSEMAdjointTape) = length(tape.program)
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
    return rec
end

function _record_mixture_component!(rec::CTSEMMixtureRecord{T}, jj::Int, start::Int,
    stop::Int, z) where {T}
    rec.starts[jj] = start
    rec.stops[jj] = stop
    for d in eachindex(z)
        rec.z[d, jj] = z[d]
    end
    return nothing
end

function _record_mixture_end!(tape::CTSEMAdjointTape{T}, rec::CTSEMMixtureRecord{T},
    mix) where {T}
    rec.logw = copy(mix.logw)
    rec.lls = copy(mix.lls)
    rec.means = copy(mix.means)
    rec.covs = copy(mix.covs)
    rec.B = copy(mix.B)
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
    for j in 1:J
        iszero(π[j]) && continue
        abar = π[j] * (one(T) + h[j] - hbar)
        for i in 1:n
            d[i] = means[i, j] - μ[i]
        end
        _ctsem_mulvec!(Σ̄d, Σ̄s, d)
        for i in 1:n
            x̄[i] = π[j] * (μ̄[i] + Σ̄d[i])
        end
        P̄ .= π[j] .* Σ̄
        e = rec.stops[j]
        while e >= rec.starts[j]
            kind, idx = tape.program[e]
            _reverse_entry!(kind, idx, x̄, P̄, Θ̄, θ̄, θ̄ca, tape, sp, aws, n, m, dyn, abar)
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
    if r > 0
        ms = (G=zeros(T, n, r), U=zeros(T, r, r), Ubar=zeros(T, r, r), Pp=zeros(T, r, r),
            cholB=zeros(T, r, r), cholZ=zeros(T, r, r))
        _moment_class_factor_pullback!(P̄0, rec.B, B̄, rec.S, 0, n, ms)
    end
    copyto!(x̄, x̄0)
    copyto!(P̄, P̄0)
    return rec.begin_entry
end

"""Whether an objective's model takes the mixture update: its Hessian is then
differences of adjoint gradients, since the hand-coded second order has no
mixture step."""
function _ctsem_mixture_active(sp::EKFParameters)
    sp.measurement.nodes > 1 || return false
    ws = _init_continuous_ekf_workspace(Float64, sp)
    return _mixture_possible(ws)
end
