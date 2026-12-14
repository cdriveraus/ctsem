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

# Whether a row's groups of items are integrated in turn (`_ekf_mixture_rows!`);
# `ctsem_set_mixture_groups!`.
const _CTSEM_MIXTURE_GROUPS = Ref(true)

# Whether the adjoint tape keeps a mixture update's inputs and runs it again in
# the reverse pass (`CTSEMMixtureCheck`); `ctsem_set_mixture_recompute!`.
const _CTSEM_MIXTURE_RECOMPUTE = Ref(true)

"""
    ctsem_set_mixture_recompute!(on)

Whether the reverse pass runs a mixture update again from its inputs (`true`,
the default: `CTSEMMixtureCheck`), so the tape holds one row's components at a
time, or keeps every component's records from the forward pass (`false`): the
oracle, the same gradient. Read at every row.
"""
function ctsem_set_mixture_recompute!(on::Bool)
    _CTSEM_MIXTURE_RECOMPUTE[] = on
    return on
end

# Whether the forward pass of a mixture update the reverse runs again records
# its components anyway, to be dropped; `ctsem_set_mixture_forward_records!`.
const _CTSEM_MIXTURE_FORWARD_RECORDS = Ref(false)

"""
    ctsem_set_mixture_forward_records!(on)

Whether the forward pass of a mixture update that the reverse pass runs again
(`ctsem_set_mixture_recompute!`) records its components and drops the records
once it is done (`true`), or runs them with no trace (`false`, the default):
the oracle, the same values and gradient. Read at every row.
"""
function ctsem_set_mixture_forward_records!(on::Bool)
    _CTSEM_MIXTURE_FORWARD_RECORDS[] = on
    return on
end

# Whether a mixture node evaluates only the update cells it can change;
# `ctsem_set_mixture_cells!`.
const _CTSEM_MIXTURE_CELLS = Ref(true)

"""
    ctsem_set_mixture_cells!(on)

Whether each node of a mixture row evaluates only the update group's cells a
node can change (`true`, the default; `_ctsem_mixture_cells!`), or the whole
group (`false`): the oracle, the same values and gradient. Read at every node.
"""
function ctsem_set_mixture_cells!(on::Bool)
    _CTSEM_MIXTURE_CELLS[] = on
    return on
end

"""
    ctsem_set_mixture_groups!(on)

Whether a mixture row takes its items in stages (`true`, the default:
`_ekf_mixture_rows!`), each group of items whose states covary over its own
states, or integrates every state any item reads together (`false`), at
`nodes^states` components: the oracle, equal to roundoff. Read at every row.
"""
function ctsem_set_mixture_groups!(on::Bool)
    _CTSEM_MIXTURE_GROUPS[] = on
    return on
end

"""
    _ekf_mixture_rows!(ws, pars, data, obs_col, observed, log2π_const, trace,
        context, steps)

A mixture row in stages. The observed items outside every group of
`ws.mix.parts` -- no non-mean cell of theirs or of any item whose states
covary with theirs reads a state -- take the ordinary update first; then each
group with an observed item, a mixture over that group's states
(`_ekf_mixture_update!`), from the moments the stage before left. The groups'
states never covary, so the prior and every stage's posterior factor over
them and the stages are the joint integral, at the sum of the groups'
`nodes^states` where one mixture over every state costs their product. The
log likelihood is the stages' sum. A reporting trace keeps the items'
predicted moments from the row's prior (`_mixture_rows_report`).
"""
function _ekf_mixture_rows!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed, log2π_const, trace, context, steps::Int)
    mix = ws.mix
    parts = mix.parts
    (_CTSEM_MIXTURE_GROUPS[] && !isempty(parts)) ||
        return _ekf_mixture_update!(ws, mix, pars, data, obs_col, observed, log2π_const,
            trace, context, steps)
    part = mix.part
    obs = mix.obs
    nplain = 0
    for i in observed
        @inbounds part[i] == 0 && (nplain += 1)
    end
    stages = 0
    only = 0
    for g in eachindex(parts)
        for i in observed
            @inbounds part[i] == g && (stages += 1; only = g; break)
        end
    end
    nplain == 0 && stages == 1 &&
        return _ekf_mixture_update!(ws, parts[only], pars, data, obs_col, observed,
            log2π_const, trace, context, steps)

    T = eltype(ws.state)
    n = ws.state_dim
    Pp = ws.P_predict.data
    Prow = mix.Prow
    @inbounds for j in 1:n
        mix.m0[j] = ws.state[j]
        for i in 1:n
            Prow[i, j] = _ctsem_lower(Pp, i, j)
        end
    end
    report = _mixture_rows_report(ws, parts, pars, context, trace, obs_col, observed)
    ll = zero(T)
    started = false
    if nplain > 0
        k = 0
        for i in observed
            @inbounds part[i] == 0 && (k += 1; obs[k] = i)
        end
        # The update group and the measurement covariance at the row's prior,
        # recorded as a component records them, so the row's reverse walks
        # its own entries alone.
        all_params = getdata(pars)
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
        lp = _ekf_update_kinds!(ws, pars, data, obs_col, view(obs, 1:k), log2π_const,
            trace, nothing, context, steps, nothing)
        lp === nothing && return nothing
        ll += lp
        started = true
    end
    for g in eachindex(parts)
        k = 0
        for i in observed
            @inbounds part[i] == g && (k += 1; obs[k] = i)
        end
        k == 0 && continue
        started && copyto!(Pp, ws.P_update.data)
        lg = _ekf_mixture_update!(ws, parts[g], pars, data, obs_col, view(obs, 1:k),
            log2π_const, trace, context, steps)
        lg === nothing && return nothing
        ll += lg
        started = true
    end
    copyto!(Pp, Prow)
    _mixture_rows_report_end!(report, trace, ws, mix.m0, Prow)
    return ll
end

"""
    _mixture_rows_report(ws, parts, pars, context, trace, obs_col, observed)

A staged row's predicted moments, as a reporting trace keeps them: each
group's items over that group's states' nodes at the row's prior, by the
nodes' weights, the covariance with the spread of the means, their
covariances with the items not yet taken from the same nodes; the other items
as the trace stored them at the predicted state. Every other trace keeps
nothing. The stages' own reports then keep each non-Gaussian item's
distribution function bounds, conditioned on the items before it, and
`_mixture_rows_report_end!` puts these moments and the row's prior back.
"""
function _mixture_rows_report(ws, parts, pars, context, trace, obs_col::Int, observed)
    rep = _report_mixture_begin!(trace, obs_col, 1, observed)
    rep === nothing && return nothing
    T = eltype(ws.state)
    n = ws.state_dim
    r = rep.r
    y = copy(_trace_prior_y(trace, r))
    Y = copy(_trace_prior_ycov(trace, r))
    m = length(y)
    all_params = getdata(pars)
    psave = copy(all_params)
    Θsave = copy(ws.bufferΘ.out)
    m0 = ws.mix.m0
    P0 = ws.mix.Prow
    Pp = ws.P_predict.data
    done = fill(false, m)
    linear = Any[]
    for g in eachindex(parts)
        part = parts[g]
        any(i -> part.items[i], observed) || continue
        R = part.S
        rr = length(R)
        B = zeros(T, n, rr)
        _moment_class_factor!(B, P0, R, 0, n) || continue
        Pc = P0 - B * transpose(B)
        for s in R, i in 1:n
            Pc[s, i] = zero(T)
            Pc[i, s] = zero(T)
        end
        ybar = zeros(T, m)
        M2 = zeros(T, m, m)
        z = zeros(rr)
        Zr, lwr = _mixture_rule!(part, ws.sp.measurement)
        J = length(lwr)
        grep = _report_mixture_new(trace, T, rep.row, r, J, observed, m)
        wq = zeros(J)
        for jj in 1:J
            w = exp(lwr[jj])
            for d in 1:rr
                z[d] = Zr[d, jj]
            end
            for i in 1:n
                acc = m0[i]
                for d in 1:rr
                    acc += B[i, d] * z[d]
                end
                ws.state[i] = acc
            end
            copyto!(Pp, Pc)
            isempty(ws.update_param_indices) ||
                apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
                    ws.sp.update_transforms, context)
            ws.manifestvar_static || ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ,
                pars.MANIFESTVAR, _ctsem_manifestvar_code(ws.sp), ws.manifest_dim)
            _record_row_prior!(trace, ws, pars, rep.row)
            _report_mixture_linear!(grep, trace, jj)
            wq[jj] = w
            yq = _trace_prior_y(trace, r)
            Yq = _trace_prior_ycov(trace, r)
            for j in 1:m
                ybar[j] += w * yq[j]
                for i in 1:m
                    M2[i, j] += w * (Yq[i, j] + yq[i] * yq[j])
                end
            end
        end
        for i in 1:m
            part.items[i] || continue
            y[i] = ybar[i]
            for j in 1:m
                done[j] && continue
                v = M2[i, j] - ybar[i] * ybar[j]
                Y[i, j] = v
                Y[j, i] = v
            end
        end
        for i in 1:m
            part.items[i] && (done[i] = true)
        end
        push!(linear, (grep, wq, copy(part.items)))
    end
    copyto!(view(ws.state, 1:n), m0)
    copyto!(Pp, P0)
    copyto!(all_params, psave)
    copyto!(ws.bufferΘ.out, Θsave)
    return (rep, y, Y, linear)
end

_mixture_rows_report_end!(::Nothing, args...) = nothing
function _mixture_rows_report_end!(saved, trace, ws, m0, P0)
    rep, y, Y, linear = saved
    r = rep.r
    m = length(y)
    copyto!(_trace_prior_y(trace, r), y)
    copyto!(_trace_prior_ycov(trace, r), Y)
    # A response-scale item's covariances with the others stay zero, as the
    # trace reports them (`_kalman_store_response_rows!`).
    Yt = _trace_prior_ycov(trace, r)
    @inbounds for i in 1:m
        _trace_response_scale(trace, ws, i) || continue
        for j in 1:m
            j == i && continue
            Yt[i, j] = 0
            Yt[j, i] = 0
        end
    end
    _trace_prior_state!(trace, r, m0, P0, ws.state_dim)
    _trace_linear_restore!(trace, r, rep.saved)
    _trace_lin_wanted(trace) && _mixlinear_clear!(trace, r)
    for (grep, wq, which) in linear
        _report_mixture_linear_end!(grep, trace, wq, which)
    end
    return nothing
end

"""
    _ekf_mixture_update!(ws, mix, pars, data, obs_col, observed, log2π_const,
        trace, context, steps)

One row's mixture update over `mix`'s states. With `S` the states read by a
non-mean cell of an observed item (`_ctsem_mixture_states`), `B` the factor columns over `S`
(`_moment_class_factor!`: rows `S` the prior's Cholesky factor there, the other
rows the other states' regression on `S`) and `z_q` the product Gauss-Hermite
nodes, component `q` starts from the prior `m0 + B z_q`, `P0 - B B'` (zero in
the rows and columns of `S`), evaluates the update group there and runs the
row's ordinary update (`_ekf_update_kinds!`), giving `L_q` and a posterior.
The row's log likelihood is `log sum_q w_q L_q`, its posterior the mixture
collapsed to its mean and covariance.

On the adjoint tape the update keeps what it read instead of the components'
records (`CTSEMMixtureCheck`), and the reverse pass runs it again from that and
walks the components back (`_reverse_mixture_check!`). Kept, a subject's
records grew with its rows times the components, 13 times the plug-in's on a
20-state model at 49 components: 3 GB a hand-coded Hessian at 200 rows a
subject. The forward pass then runs the components with no trace, so it
records nothing and forms none of the partials a record holds: recorded and
dropped, they were an eighth of a Laplace value and gradient on a Wiener
row whose boundary reads a state (`ctsem_set_mixture_forward_records!`).
"""
function _ekf_mixture_update!(ws::ContinuousEKFWorkspace, mix::CTSEMMixture,
    pars, data::AbstractMatrix, obs_col::Int, observed, log2π_const, trace, context,
    steps::Int)
    check = _mixture_check_begin!(trace, ws, mix, pars, obs_col, observed, log2π_const,
        context, steps)
    check === nothing && return _ekf_mixture_components!(ws, mix, pars, data, obs_col,
        observed, log2π_const, trace, context, steps)
    L = _ekf_mixture_components!(ws, mix, pars, data, obs_col, observed, log2π_const,
        _CTSEM_MIXTURE_FORWARD_RECORDS[] ? trace : nothing, context, steps)
    L === nothing || _mixture_check_end!(trace, check)
    return L
end

"""The parameter positions the predict, TD and update groups write by row, in
that order; every other position holds its subject's value all pass."""
@inline _mixture_written(ws) = (ws.predict_param_indices, ws.td_param_indices,
    ws.update_param_indices)

"""Which of the workspace's mixtures `mix` is: 0 its own, `g` its group `g`."""
function _mixture_part(ws, mix)
    mix === ws.mix && return 0
    parts = ws.mix.parts
    for g in eachindex(parts)
        parts[g] === mix && return g
    end
    throw(ArgumentError("a mixture that is not the workspace's"))
end

@inline _mixture_check_begin!(::Any, args...) = nothing

"""Keep a mixture update's inputs on the tape (`CTSEMMixtureCheck`) and return
its index with the tape's mark before the update (`_tape_mark`); `nothing`
where the tape keeps the components (`ctsem_set_mixture_recompute!`)."""
_mixture_check_begin!(tape::CTSEMAdjointTape, ws, mix, pars, obs_col::Int, observed,
    log2π_const, context, steps::Int) = _mixture_check_part!(tape, ws,
    _mixture_part(ws, mix), pars, obs_col, observed, log2π_const, context, steps)

"""`_mixture_check_begin!` for the workspace's mixture `part`, or with -1 for
a row's runs over its drawn values."""
function _mixture_check_part!(tape::CTSEMAdjointTape{T}, ws, part::Int, pars,
    obs_col::Int, observed, log2π_const, context, steps::Int) where {T}
    _CTSEM_MIXTURE_RECOMPUTE[] || return nothing
    eltype(ws.state) === T || return nothing
    index = (tape.nmixchecks += 1)
    index > length(tape.mixchecks) && push!(tape.mixchecks, CTSEMMixtureCheck{T}())
    c = tape.mixchecks[index]
    c.part = part
    k = length(observed)
    length(c.obs) < k && resize!(c.obs, k)
    @inbounds for i in 1:k
        c.obs[i] = observed[i]
    end
    c.nobs = k
    n = ws.state_dim
    resize!(c.m0, n)
    @inbounds for i in 1:n
        c.m0[i] = ws.state[i]
    end
    c.P0 = _mixture_keep(c.P0, ws.P_predict.data)
    all_params = getdata(pars)
    nv = 0
    for idx in _mixture_written(ws)
        nv += length(idx)
    end
    resize!(c.vals, nv)
    v = 0
    for idx in _mixture_written(ws)
        @inbounds for p in idx
            v += 1
            c.vals[v] = all_params[p]
        end
    end
    c.time = context.time
    c.dt = context.dt
    c.subject = context.subject
    c.row = context.row
    c.obs_col = obs_col
    c.log2pi = log2π_const
    c.steps = steps
    d = ws.drawn
    if d.rows
        resize!(c.td, length(context.tdpreds))
        copyto!(c.td, context.tdpreds)
        resize!(c.pin, length(d.pin))
        copyto!(c.pin, d.pin)
    else
        empty!(c.td)
    end
    return (index, _tape_mark(tape))
end

"""Drop the components' records and keep the update's inputs in their place."""
function _mixture_check_end!(tape::CTSEMAdjointTape, check)
    index, mark = check
    _tape_truncate!(tape, mark)
    _tape_push!(tape, :mixcheck, index)
    return nothing
end

"""
    _reverse_mixture_check!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, c, sp, aws, n, m, dyn, replay)

Reverse a mixture update the tape kept as its inputs (`CTSEMMixtureCheck`):
the cells the predict, TD and update groups wrote by row set back to the row's
values, the prior and the row's context restored on the subject's own inputs
(`CTSEMMixtureReplay`), the update run again with its records on the tape,
walked back (`_reverse_mixture!`), and dropped. The parameter values are put
back as they were after. `llbar` is the cotangent of the update's log
likelihood: one, or inside a run over drawn values that run's share
(`_reverse_drawn!`). A row's runs over drawn values, kept the same way with
part -1, are run again and walked back here too, with a set-aside of their own
since a mixture over states runs inside a run.
"""
function _reverse_mixture_check!(x̄::Vector{T}, P̄::Matrix{T}, Θ̄::Matrix{T}, θ̄, θ̄ca,
    tape::CTSEMAdjointTape{T}, c::CTSEMMixtureCheck{T}, sp, aws, n::Int, m::Int, dyn,
    replay, llbar::T=one(T)) where {T}
    ws = replay.ws
    pars = replay.pars
    all_params = getdata(pars)
    keep = c.part < 0 ? tape.drawnkeep : tape.mixkeep
    resize!(keep, length(c.vals))
    v = 0
    for idx in _mixture_written(ws)
        @inbounds for p in idx
            v += 1
            keep[v] = all_params[p]
            all_params[p] = c.vals[v]
        end
    end
    @inbounds for i in 1:n
        ws.state[i] = c.m0[i]
    end
    copyto!(ws.P_predict.data, c.P0)
    # The row's TD predictors: the data's, or under drawn values what the
    # update read, with the values it held.
    d = ws.drawn
    tdrow = view(replay.tdpreds, :, c.row)
    if !isempty(c.td)
        copyto!(d.td, c.td)
        copyto!(d.pin, c.pin)
        tdrow = view(d.td, :, 1)
    end
    context = CTSEMRowContext(ws.state, pars, tdrow, replay.tipreds, c.time, c.dt,
        c.subject, c.row)
    mark = _tape_mark(tape)
    obs = view(c.obs, 1:c.nobs)
    if c.part < 0
        # The checks its runs' mixtures over states keep are dead once it is
        # reversed.
        nchecks = tape.nmixchecks
        _drawn_row!(ws, obs, tdrow)
        L = _ekf_drawn_components!(ws, pars, replay.data, c.obs_col, obs, c.log2pi, tape,
            context, c.steps)
        L === nothing && throw(ErrorException(
            "a row over drawn values that the forward pass evaluated failed when run again"))
        _reverse_drawn!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, tape.drawns[mark[13] + 1], sp, aws, n,
            m, dyn, replay, llbar)
        tape.nmixchecks = nchecks
    else
        mix = c.part == 0 ? ws.mix : ws.mix.parts[c.part]
        L = _ekf_mixture_components!(ws, mix, pars, replay.data, c.obs_col, obs, c.log2pi,
            tape, context, c.steps)
        L === nothing && throw(ErrorException(
            "a mixture row that the forward pass evaluated failed when run again"))
        _reverse_mixture!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, tape.mixtures[mark[12] + 1], sp, aws,
            n, m, dyn, llbar)
    end
    _tape_truncate!(tape, mark)
    isempty(c.td) || _drawn_release!(d)
    # Back in the opposite order, so a position two groups write ends as it was.
    for idx in reverse(_mixture_written(ws))
        @inbounds for j in length(idx):-1:1
            all_params[idx[j]] = keep[v]
            v -= 1
        end
    end
    return nothing
end

"""The components of `_ekf_mixture_update!`, and the collapse, recorded on
`trace` as they run."""
function _ekf_mixture_components!(ws::ContinuousEKFWorkspace, mix::CTSEMMixture,
    pars, data::AbstractMatrix, obs_col::Int, observed, log2π_const, trace, context,
    steps::Int)
    T = eltype(ws.state)
    n = ws.state_dim
    all_params = getdata(pars)
    R = mix.S
    r = length(R)
    Zr, lwr = _mixture_rule!(mix, ws.sp.measurement)
    J = length(lwr)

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

    record = _record_mixture_begin!(trace, J, r, n, R)
    report = _report_mixture_begin!(trace, obs_col, J, observed)
    length(mix.z) == r || resize!(mix.z, r)
    z = mix.z
    for jj in 1:J
        lw = zero(T) + lwr[jj]
        for d in 1:r
            z[d] = Zr[d, jj]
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
        cells = ws.mix
        if _CTSEM_MIXTURE_CELLS[] && !isempty(cells.cell_exprs)
            # The cells a node can change, alone (`_ctsem_mixture_cells!`).
            _record_group!(trace, 4, cells.cell_indices, all_params, context)
            apply_complex_transforms_at_indices!(all_params, cells.cell_indices,
                cells.cell_exprs, context)
        elseif !isempty(ws.update_param_indices)
            _record_group!(trace, 3, ws.update_param_indices, all_params, context)
            apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
                ws.sp.update_transforms, context)
        end
        if !ws.manifestvar_static
            ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ, pars.MANIFESTVAR,
                _ctsem_manifestvar_code(ws.sp), ws.manifest_dim)
            _record_theta!(trace, pars, ws.manifest_dim)
        end
        _report_mixture_prior!(report, trace, ws, pars, jj, lw)
        ll = _ekf_update_kinds!(ws, pars, data, obs_col, observed, log2π_const, trace,
            nothing, context, steps, nothing)
        ll === nothing && return nothing
        _report_mixture_after!(report, trace, jj)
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
    _report_mixture_end!(report, trace, ws, mix)
    return L
end

"""
What a reporting trace keeps of a mixture row (`ctsem_kalman`'s trace, the
Laplace sequential mixture's): the row's predicted moments of the manifests,
and each non-Gaussian item's distribution function bounds, over the
components. The trace's own `_record_row_prior!` stores each component's
moments at its node and covariance; they are mixed by the nodes' weights, the
covariance with the spread of the means. A non-Gaussian item's bounds
(item_pit.jl) are mixed by each component's weight times its probability of
the row's items applied before it, so the item is still conditioned on them.
Every other trace keeps nothing (`nothing`).
"""
mutable struct CTSEMMixtureReport{T}
    row::Int                # the row as the trace's hooks take it
    r::Int                  # and in its arrays
    items::Vector{Int}
    lw::Vector{Float64}
    y::Matrix{T}
    ycov::Array{T,3}
    pit::Array{Float64,3}   # lower, upper, time; item; component
    pitlw::Matrix{Float64}
    saved::Any              # the plug-in linear predictor (`_trace_linear_save`)
    # Each component's linear predictor, its variance and extras, item by
    # component, where the trace keeps them (`_trace_lin_wanted`).
    lin::Matrix{T}
    linvar::Matrix{T}
    linext::Matrix{Vector{Float64}}
end

@inline _report_mixture_begin!(::Any, args...) = nothing
@inline _report_mixture_prior!(::Nothing, args...) = nothing
@inline _report_mixture_after!(::Nothing, args...) = nothing
@inline _report_mixture_end!(::Nothing, args...) = nothing

function _report_mixture_new(trace, ::Type{T}, row::Int, r::Int, J::Int, observed,
    m::Int) where {T}
    k = _trace_lin_wanted(trace) ? J : 0
    return CTSEMMixtureReport{T}(row, r, collect(Int, observed), zeros(J), zeros(T, m, J),
        zeros(T, m, m, J), fill(NaN, 3, m, J), fill(-Inf, m, J),
        _trace_linear_save(trace, r), fill(T(NaN), m, k), fill(T(NaN), m, k),
        [Float64[] for _ in 1:m, _ in 1:k])
end

"""Component `jj`'s linear predictors as the trace stored them at its node."""
function _report_mixture_linear!(rep::CTSEMMixtureReport, trace, jj::Int)
    size(rep.lin, 2) == 0 && return nothing
    lin, var, ext = _trace_prior_lin(trace, rep.r)
    @inbounds for i in axes(rep.lin, 1)
        rep.lin[i, jj] = lin[i]
        rep.linvar[i, jj] = var[i]
        rep.linext[i, jj] = copy(ext[i])
    end
    return nothing
end

"""Each item's components into the trace (`CTSEMMixtureLinear`), by the
weights `w`, for the items in `which` (all where `nothing`) whose linear
predictor the trace keeps."""
function _report_mixture_linear_end!(rep::CTSEMMixtureReport, trace, w, which=nothing)
    size(rep.lin, 2) == 0 && return nothing
    for i in axes(rep.lin, 1)
        which === nothing || which[i] || continue
        any(q -> !isnan(_primal(rep.lin[i, q])), axes(rep.lin, 2)) || continue
        _mixlinear_set!(trace, rep.r, i, w, view(rep.lin, i, :), view(rep.linvar, i, :),
            view(rep.linext, i, :))
    end
    return nothing
end

function _report_mixture_prior!(rep::CTSEMMixtureReport, trace, ws, pars, jj::Int, lw)
    _record_row_prior!(trace, ws, pars, rep.row)
    _report_mixture_linear!(rep, trace, jj)
    y = _trace_prior_y(trace, rep.r)
    Y = _trace_prior_ycov(trace, rep.r)
    rep.lw[jj] = Float64(_primal(lw))
    m = length(y)
    @inbounds for j in 1:m
        rep.y[j, jj] = y[j]
        for i in 1:m
            rep.ycov[i, j, jj] = Y[i, j]
        end
    end
    if trace.pitwanted
        @inbounds for i in rep.items
            trace.pitlower[rep.r, i] = NaN
        end
    end
    return nothing
end

function _report_mixture_after!(rep::CTSEMMixtureReport, trace, jj::Int)
    trace.pitwanted || return nothing
    r = rep.r
    c = rep.lw[jj]
    logz = trace.pitlogz
    @inbounds for i in rep.items
        isfinite(trace.pitlower[r, i]) || continue
        rep.pitlw[i, jj] = c
        rep.pit[1, i, jj] = trace.pitlower[r, i]
        rep.pit[2, i, jj] = trace.pitupper[r, i]
        rep.pit[3, i, jj] = trace.pittime[r, i]
        z = isempty(logz) ? 0.0 : logz[r, i]
        c += isfinite(z) ? z : 0.0
    end
    return nothing
end

function _report_mixture_end!(rep::CTSEMMixtureReport{T}, trace, ws, mix) where {T}
    r = rep.r
    J = length(rep.lw)
    m = size(rep.y, 1)
    n = length(mix.m0)
    a = maximum(rep.lw)
    w = exp.(rep.lw .- a)
    w ./= sum(w)
    y = _trace_prior_y(trace, r)
    Y = _trace_prior_ycov(trace, r)
    @inbounds for i in 1:m
        acc = zero(T)
        for q in 1:J
            acc += w[q] * rep.y[i, q]
        end
        y[i] = acc
    end
    @inbounds for j in 1:m, i in 1:m
        acc = zero(T)
        for q in 1:J
            acc += w[q] * (rep.ycov[i, j, q] + (rep.y[i, q] - y[i]) * (rep.y[j, q] - y[j]))
        end
        Y[i, j] = acc
    end
    # A response-scale item's covariances with the others stay zero, as the
    # trace reports them (`_kalman_store_response_rows!`).
    @inbounds for i in 1:m
        _trace_response_scale(trace, ws, i) || continue
        for j in 1:m
            j == i && continue
            Y[i, j] = zero(T)
            Y[j, i] = zero(T)
        end
    end
    _trace_prior_state!(trace, r, mix.m0, mix.P0, n)
    _trace_linear_restore!(trace, r, rep.saved)
    _report_mixture_linear_end!(rep, trace, w)
    trace.pitwanted || return nothing
    @inbounds for i in rep.items
        b = maximum(view(rep.pitlw, i, :))
        isfinite(b) || continue
        tot = 0.0
        lo = 0.0; hi = 0.0; tm = 0.0
        for q in 1:J
            isfinite(rep.pitlw[i, q]) || continue
            v = exp(rep.pitlw[i, q] - b)
            tot += v
            lo += v * rep.pit[1, i, q]
            hi += v * rep.pit[2, i, q]
            tm += v * rep.pit[3, i, q]
        end
        trace.pitlower[r, i] = lo / tot
        trace.pitupper[r, i] = hi / tot
        trace.pittime[r, i] = tm / tot
    end
    return nothing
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
    resize!(rec.S, r)
    copyto!(rec.S, R)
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
    rec.logw = _mixture_keep(rec.logw, mix.logw)
    rec.lls = _mixture_keep(rec.lls, mix.lls)
    rec.means = _mixture_keep(rec.means, mix.means)
    rec.covs = _mixture_keep(rec.covs, mix.covs)
    rec.B = _mixture_keep(rec.B, mix.B)
    _tape_push!(tape, :mixture, tape.program[rec.begin_entry][2])
    return nothing
end

"""
    _reverse_mixture!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, rec, sp, aws, n, m, dyn)

Reverse one row's mixture update, given the cotangents of its collapsed
posterior in `x̄`, `P̄` and `llbar`, its log likelihood's (one, or inside a run
over drawn values that run's share); returns the program index of the row's
`:mixbegin`, where the walk goes on.

With `a_q = log w_q + log L_q`, `π = softmax(a)`, `μ = sum π_q m_q` and
`Σ = sum π_q (P_q + d_q d_q')`, `d_q = m_q - μ`:

    ā_q = π_q (llbar + h_q - sum_k π_k h_k),  h_q = μ̄'m_q + <Σ̄, P_q + d_q d_q'>
    m̄_q = π_q (μ̄ + (Σ̄ + Σ̄') d_q),        P̄_q = π_q Σ̄

and each component's entries are walked with those, `ā_q` the cotangent of
its log likelihood (`_reverse_entry!`'s `llbar`). A component's prior
`m0 + B z_q`, `P0 - B B'` then hands its cotangents to `m0`, `P0` and `B`, and
`B` to `P0` through the factor (`_moment_class_factor_pullback!`).
"""
function _reverse_mixture!(x̄::Vector{T}, P̄::Matrix{T}, Θ̄::Matrix{T}, θ̄, θ̄ca,
    tape::CTSEMAdjointTape{T}, rec::CTSEMMixtureRecord{T}, sp, aws, n::Int, m::Int,
    dyn, llbar::T=one(T)) where {T}
    J = length(rec.lls)
    r = length(rec.S)
    means = rec.means
    covs = rec.covs
    sc = _mixture_scratch!(tape.mixscratch, n, r, J)
    amax = T(-Inf)
    for j in 1:J
        a = rec.logw[j] + rec.lls[j]
        a > amax && (amax = a)
    end
    π = sc.π
    tot = zero(T)
    for j in 1:J
        π[j] = exp(rec.logw[j] + rec.lls[j] - amax)
        tot += π[j]
    end
    for j in 1:J
        π[j] /= tot
    end
    μ = fill!(sc.μ, zero(T))
    for j in 1:J
        iszero(π[j]) && continue
        for i in 1:n
            μ[i] += π[j] * means[i, j]
        end
    end
    μ̄ = copyto!(sc.μ̄, x̄)
    Σ̄ = copyto!(sc.Σ̄, P̄)
    Σ̄s = sc.Σ̄s
    @inbounds for b in 1:n, a in 1:n
        Σ̄s[a, b] = Σ̄[a, b] + Σ̄[b, a]
    end
    d = fill!(sc.d, zero(T))
    Σ̄d = fill!(sc.Σ̄d, zero(T))
    h = fill!(sc.h, zero(T))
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
    hbar = zero(T)
    for j in 1:J
        hbar += π[j] * h[j]
    end
    x̄0 = fill!(sc.x̄0, zero(T))
    P̄0 = fill!(sc.P̄0, zero(T))
    B̄ = fill!(sc.B̄, zero(T))
    for j in 1:J
        iszero(π[j]) && continue
        abar = π[j] * (llbar + h[j] - hbar)
        for i in 1:n
            d[i] = means[i, j] - μ[i]
        end
        _ctsem_mulvec!(Σ̄d, Σ̄s, d)
        for i in 1:n
            x̄[i] = π[j] * (μ̄[i] + Σ̄d[i])
        end
        @inbounds for b in 1:n, a in 1:n
            P̄[a, b] = π[j] * Σ̄[a, b]
        end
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
        @inbounds for b in 1:n, a in 1:n
            P̄0[a, b] += P̄[a, b]
        end
        for dd in 1:r, i in 1:n
            acc = zero(T)
            for k in 1:n
                acc += (P̄[i, k] + P̄[k, i]) * rec.B[k, dd]
            end
            B̄[i, dd] -= acc
        end
    end
    if r > 0
        ms = (G=fill!(sc.G, zero(T)), U=fill!(sc.U, zero(T)), Ubar=fill!(sc.Ubar, zero(T)),
            Pp=fill!(sc.Pp, zero(T)), cholB=fill!(sc.cholB, zero(T)),
            cholZ=fill!(sc.cholZ, zero(T)))
        _moment_class_factor_pullback!(P̄0, rec.B, B̄, rec.S, 0, n, ms)
    end
    copyto!(x̄, x̄0)
    copyto!(P̄, P̄0)
    return rec.begin_entry
end
