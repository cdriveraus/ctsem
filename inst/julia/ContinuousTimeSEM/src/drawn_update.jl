# Values drawn at each row (ctModel's `TDrandom`): a row run once per value.
#
# A drawn value is a TD predictor the data hold as zero. At each row of the
# data it is drawn anew, independently of the states and of every other row:
# binary, 1 with the probability in its row of TDRANDOM, or standard normal.
# The data say which rows are theirs with one more TD predictor, the mark
# (`CTSEMDrawn.mark`), 1 at each of their rows. A row a function adds for a
# time grid has every TD predictor zero, the mark among them, so no value is
# drawn there and the row changes nothing, and the likelihood leaves it out
# (`_ctsem_likelihood_rows`) while it keeps a row of the data with nothing
# observed. A cell reads a value as it reads any TD predictor, and a binary
# value can have mixture components, what a manifest is when the value is 1
# (component_mixture.jl).
#
# A row of the data with nothing observed draws the values that act on the
# states, with no update: the state after it is the mixture over them.
#
# A trace that reports each row's predicted observation (`_drawn_reports`)
# runs every row over every value a manifest reads or shares, whatever is
# observed there and whether or not the row is the data's, so the prediction
# is the same mixture at every row; where no value acts on the states the
# state is left exactly as it was.
#
# Where a value touches one observed manifest only, through a component, that
# manifest's own update mixes it (`_mixture_moments`), from the copy of the
# proportion in the manifest's row of MIXTURE. Otherwise the row is a mixture
# over the value (`_ekf_drawn_update!`): for each run -- a 0 or 1 of each
# binary value, a Gauss-Hermite node of each normal one -- the values go into
# the row's TD predictors, the update group is evaluated there, each binary
# value's components take the held value as their proportion (`pin`), and the
# row's ordinary update runs from the row's prior, giving `L_q` and a
# posterior. The row's log likelihood is `log sum_q w_q L_q`, `w_q` the
# product of the values' probabilities, and its posterior the runs' mixture
# collapsed to its mean and covariance, as a mixture over states is
# (`_ekf_mixture_update!`), which a run's update can itself be.
#
# The collapse is the approximation: after a row the filter carries one
# Gaussian where the exact posterior is a mixture. Against a point-mass filter
# on a scalar process it cost at most a tenth of a standard error in an
# estimate, most where the measurement is too noisy to tell the values apart
# (CT-SEM scripts/occasion-value-2026-12/collapse_probe.R).

"""
    _drawn_row!(ws, observed, tdrow, report=false)

Whether this row is run once per drawn value, with the values it is run over
left in `ws.drawn.active`: those that act on the states, those a measurement
cell of an observed manifest reads, and those with a mixture component on two
or more observed manifests. `tdrow` is the row's TD predictors as the data
have them: no value is drawn where their mark is zero (`_drawn_here`, kept in
`ws.drawn.here`). Such a row has nothing observed; one with an observation is
refused, since a manifest's components would take their proportions there as
if drawn.

For a trace that reports the row's predicted observation (`report`) the row
is also run over every value a cell of any manifest reads and every value
with components on two or more manifests, observed or not and at a row that
is not the data's too: the prediction of what would be observed is the
mixture over them at every row. Only the values that act on the states wait
for the data's rows.
"""
function _drawn_row!(ws::ContinuousEKFWorkspace, observed, tdrow, report::Bool=false)
    d = ws.drawn
    d.rows || return false
    here = _drawn_here(d, tdrow)
    d.here = here
    if !here
        isempty(observed) || throw(ArgumentError("a row with an observation has " *
            "zero in the TD predictor that marks the rows the TDrandom values are " *
            "drawn at; only a row with nothing observed can be left out"))
        if !report
            d.nactive = 0
            return false
        end
    end
    na = 0
    @inbounds for v in eachindex(d.kind)
        # A value a particle drew is held, and one taken in the covariance has
        # no runs.
        (d.held[v] || d.analytic[v]) && continue
        on = here && d.always[v]
        if !on && report
            on = length(d.items[v]) >= 2
            if !on
                for i in axes(d.reads, 1)
                    d.reads[i, v] && (on = true; break)
                end
            end
        end
        if !on
            for i in observed
                d.reads[i, v] && (on = true; break)
            end
        end
        if !on
            hits = 0
            for i in observed, k in d.items[v]
                k == i && (hits += 1)
            end
            on = hits >= 2
        end
        if on
            na += 1
            d.active[na] = v
        end
    end
    d.nactive = na
    # One run where the only values are taken in the covariance.
    (na == 0 && !(here && d.shifts && any(d.analytic) && !d.holding)) && return false
    ws.hyb.active && throw(ArgumentError("a row run once per drawn value cannot " *
        "carry the deviations the filter integrates"))
    return true
end

"""
    _drawn_shift!(ws, pars)

The row's drawn values acting on the states, in the run the workspace holds:
`state += E_v c_v` for each value with a column of TDPREDEFFECT that is not
zero, `c_v` the value the run holds, and for a normal value read nowhere
(`analytic`) its column's outer product added to the covariance, which is the
value integrated exactly.
"""
function _drawn_shift!(ws::ContinuousEKFWorkspace, pars)
    d = ws.drawn
    d.here || return nothing
    E = pars.TDPREDEFFECT
    n = ws.state_dim
    Pp = ws.P_predict.data
    @inbounds for v in eachindex(d.kind)
        d.effect[v] || continue
        s = d.slot[v]
        if d.analytic[v] && !d.held[v]
            for j in 1:n, i in 1:n
                Pp[i, j] += E[i, s] * E[j, s]
            end
        else
            c = d.td[s, 1]
            c == 0 && continue
            for i in 1:n
                ws.state[i] += E[i, s] * c
            end
        end
    end
    return nothing
end

@inline _record_drawn_shift!(::Any, args...) = nothing

function _record_drawn_shift!(tape::CTSEMAdjointTape{T}, ws, pars) where {T}
    d = ws.drawn
    index = (tape.ndshifts += 1)
    index > length(tape.dshifts) && push!(tape.dshifts, CTSEMDrawnShiftRecord{T}())
    rec = tape.dshifts[index]
    n = ws.state_dim
    ne = count(d.effect)
    size(rec.E) == (n, ne) || (rec.E = zeros(T, n, ne))
    resize!(rec.slot, ne)
    resize!(rec.c, ne)
    resize!(rec.analytic, ne)
    E = pars.TDPREDEFFECT
    k = 0
    @inbounds for v in eachindex(d.kind)
        d.effect[v] || continue
        k += 1
        s = d.slot[v]
        rec.slot[k] = s
        rec.c[k] = d.td[s, 1]
        rec.analytic[k] = d.analytic[v]
        for i in 1:n
            rec.E[i, k] = E[i, s]
        end
    end
    _tape_push!(tape, :drawnshift, index)
    return nothing
end

"""
Reverse `_drawn_shift!`: `x_q = x + sum_v E_v c_v` hands `x̄ c_v` to each
column, `P_q = P + E_u E_u'` hands `(P̄ + P̄') E_u`, and the state's and the
covariance's cotangents pass through.
"""
function _reverse_drawn_shift!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    rec::CTSEMDrawnShiftRecord{T}, n::Int) where {T}
    θ̄E = θ̄ca.TDPREDEFFECT
    @inbounds for k in eachindex(rec.slot)
        s = rec.slot[k]
        if rec.analytic[k]
            for i in 1:n
                acc = zero(T)
                for j in 1:n
                    acc += (P̄[i, j] + P̄[j, i]) * rec.E[j, k]
                end
                θ̄E[i, s] += acc
            end
        else
            c = rec.c[k]
            c == 0 && continue
            for i in 1:n
                θ̄E[i, s] += x̄[i] * c
            end
        end
    end
    return nothing
end

"""The normal values' nodes and log weights at `q` a value, kept on `d`."""
function _drawn_nodes!(d::CTSEMDrawnWork, q::Int)
    d.gq == q && return nothing
    gx, gw = _gauss_hermite(q)
    d.gz = sqrt(2.0) .* gx
    d.glw = log.(gw ./ sqrt(pi))
    d.gq = q
    return nothing
end

"""The row's runs: each of its values' node counts into `digits`, a binary
value's two and a normal one's `q`, and their product."""
function _drawn_count_runs!(d::CTSEMDrawnWork, q::Int)
    J = 1
    @inbounds for a in 1:d.nactive
        d.digits[a] = d.kind[d.active[a]] == _DRAWN_BINARY ? 2 : q
        J *= d.digits[a]
    end
    return J
end

"""
Put run `jj` of the row's values in place: each value in the row's TD
predictors, a binary one held for its components (`pin`). Returns the run's
log weight, from the proportions `R` (TDRANDOM), and with `dlogw` a matrix
writes its derivative in each value's proportion to column `jj`.
"""
function _drawn_set_run!(d::CTSEMDrawnWork, R, jj::Int, ::Type{T}, dlogw) where {T}
    k = jj - 1
    lw = zero(T)
    @inbounds for a in 1:d.nactive
        v = d.active[a]
        id = k % d.digits[a]
        k = k ÷ d.digits[a]
        if d.kind[v] == _DRAWN_BINARY
            p = R[v, 1]
            d.td[d.slot[v], 1] = id
            d.pin[v] = id
            if id == 1
                lw += log(p)
                dlogw === nothing || (dlogw[a, jj] = inv(p))
            else
                lw += log1p(-p)
                dlogw === nothing || (dlogw[a, jj] = -inv(1 - p))
            end
        else
            d.td[d.slot[v], 1] = d.gz[id + 1]
            lw += d.glw[id + 1]
            dlogw === nothing || (dlogw[a, jj] = zero(T))
        end
    end
    return lw
end

"""Whether the values are drawn at the row whose TD predictors, as the data
have them, are `tdrow`: where the mark is not zero (`CTSEMDrawn.mark`), which
is at each row of the data and at no row a function added for a time grid.
With no mark every row draws."""
@inline _drawn_here(d::CTSEMDrawnWork, tdrow) =
    d.mark == 0 || @inbounds(tdrow[d.mark]) != 0

"""Leave no value held: every component's proportion its own again."""
@inline function _drawn_release!(d::CTSEMDrawnWork)
    fill!(d.pin, -1)
    return nothing
end

"""
    _ekf_drawn_update!(ws, pars, data, obs_col, observed, log2π_const, trace,
        context, steps)

One row's update as a mixture over its drawn values (`_drawn_row!`), from the
predicted moments in the workspace to the collapsed posterior; the row's log
likelihood, or `nothing` where a run's update fails. On the adjoint tape the
row keeps what it read (`CTSEMMixtureCheck`, with part -1) and the reverse pass
runs it again, as a mixture over states does.
"""
function _ekf_drawn_update!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed, log2π_const, trace, context, steps::Int)
    check = _drawn_check_begin!(trace, ws, pars, obs_col, observed, log2π_const,
        context, steps)
    check === nothing && return _ekf_drawn_components!(ws, pars, data, obs_col,
        observed, log2π_const, trace, context, steps)
    L = _ekf_drawn_components!(ws, pars, data, obs_col, observed, log2π_const,
        _CTSEM_MIXTURE_FORWARD_RECORDS[] ? trace : nothing, context, steps)
    L === nothing || _mixture_check_end!(trace, check)
    return L
end

@inline _drawn_check_begin!(::Any, args...) = nothing
_drawn_check_begin!(tape::CTSEMAdjointTape, ws, pars, obs_col::Int, observed,
    log2π_const, context, steps::Int) = _mixture_check_part!(tape, ws, -1, pars, obs_col,
    observed, log2π_const, context, steps)

"""
Whether manifest `i`'s observation `y` is possible in the run the workspace
holds: not where the first of its components held at 1 is a fixed density with
no mass at `y` and no component before it can give `y`. Such a run has
likelihood zero, which a row's update would report as a failure.
"""
function _drawn_item_possible(ws::ContinuousEKFWorkspace, pars, y, i::Int)
    kind = _item_kind(ws.sp, i)
    _mixed_kind(kind) || return true
    x = _ordinal_thresholds!(ws, pars, i)
    base = kind - CTSEM_OBS_MIXED
    l = _mix_layout(x)
    o = l.nb + l.K
    @inbounds for k in 1:l.K
        s = Float64(_primal(x[l.nb + k]))
        body = _mix_body(x, l, k)
        if s > 0
            body == _MIX_CELLS && return true
            L, _, _ = _mix_fixed(y, x, l, base, body, _mix_value(x, l, k), x[o + 1])
            _primal(L) > -Inf && return true
            s == 1 && return false
        end
        o += body == _MIX_CELLS ? 2 + l.nb : 1
    end
    return true
end

function _drawn_run_possible(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed)
    d = ws.drawn
    mxs = ws.sp.measurement.mixtures
    @inbounds for i in observed
        i <= length(mxs) || continue
        held = false
        for v in mxs[i].source
            (v > 0 && d.pin[v] == 1) && (held = true)
        end
        held || continue
        _drawn_item_possible(ws, pars, data[i, obs_col], i) || return false
    end
    return true
end

"""The runs of `_ekf_drawn_update!`, and the collapse, recorded on `trace` as
they run."""
function _ekf_drawn_components!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed, log2π_const, trace, context, steps::Int)
    T = eltype(ws.state)
    d = ws.drawn
    n = ws.state_dim
    sp = ws.sp
    na = d.nactive
    q = sp.measurement.nodes
    _drawn_nodes!(d, q)
    J = _drawn_count_runs!(d, q)

    # The row's TD predictors, the values' places as the data have them, and
    # a context over them of the row's own type.
    tdrow = context.tdpreds
    @inbounds for j in eachindex(tdrow)
        d.td[j, 1] = tdrow[j]
    end
    ctx = CTSEMRowContext(context.state, pars, view(d.td, :, 1), context.tipreds,
        context.time, context.dt, context.subject, context.row)

    # The prior, symmetric from its lower triangle.
    m0 = d.m0
    P0 = d.P0
    Pp = ws.P_predict.data
    @inbounds for j in 1:n
        m0[j] = ws.state[j]
        for i in 1:n
            P0[i, j] = _ctsem_lower(Pp, i, j)
        end
    end
    if length(d.lls) != J
        resize!(d.lls, J)
        resize!(d.logw, J)
        d.dlogw = zeros(T, length(d.kind), J)
        d.means = zeros(T, n, J)
        d.covs = zeros(T, n, n, J)
    end

    record = _record_drawn_begin!(trace, J, d)
    report = _report_mixture_begin!(trace, obs_col, J, observed)
    ok = _drawn_runs!(ws, pars, data, obs_col, observed, log2π_const, trace, ctx, steps,
        J, record, report)
    # The values' places as the data have them again, and no value held.
    @inbounds for a in 1:na
        v = d.active[a]
        d.td[d.slot[v], 1] = tdrow[d.slot[v]]
    end
    _drawn_release!(d)
    ok || return nothing

    # Collapse.
    lls = d.lls
    logw = d.logw
    means = d.means
    covs = d.covs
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
    # A row with nothing observed and no value acting on the states, run for
    # its report: the state is the prior, exactly.
    if isempty(observed) && !(d.here && d.shifts)
        copyto!(μ, m0)
        copyto!(Σ, P0)
    end
    _record_drawn_end!(trace, record, d)
    _report_mixture_end!(report, trace, ws, d)
    _drawn_report_prior!(report, trace, ws, d, J)
    return L
end

# What a reporting trace keeps of the values acting on the states: the row's
# predicted state is the mixture of the runs' priors, as it is the state after
# an observed predictor's impulse. Every other trace keeps nothing.
@inline _drawn_report_state!(::Nothing, args...) = nothing
@inline _drawn_report_prior!(::Nothing, args...) = nothing

function _drawn_report_state!(::CTSEMMixtureReport, d::CTSEMDrawnWork{T}, ws,
    jj::Int) where {T}
    n = ws.state_dim
    J = length(d.lls)
    if size(d.pm) != (n, J)
        d.pm = zeros(T, n, J)
        d.pP = zeros(T, n, n, J)
    end
    Pp = ws.P_predict.data
    @inbounds for j in 1:n
        d.pm[j, jj] = ws.state[j]
        for i in 1:n
            d.pP[i, j, jj] = _ctsem_lower(Pp, i, j)
        end
    end
    return nothing
end

function _drawn_report_prior!(rep::CTSEMMixtureReport, trace, ws,
    d::CTSEMDrawnWork{T}, J::Int) where {T}
    (d.shifts && d.here && size(d.pm, 2) == J) || return nothing
    n = ws.state_dim
    m = zeros(T, n)
    P = zeros(T, n, n)
    @inbounds for j in 1:J
        w = exp(d.logw[j])
        for i in 1:n
            m[i] += w * d.pm[i, j]
        end
    end
    @inbounds for j in 1:J
        w = exp(d.logw[j])
        for b in 1:n, a in 1:n
            P[a, b] += w * (d.pP[a, b, j] + (d.pm[a, j] - m[a]) * (d.pm[b, j] - m[b]))
        end
    end
    _trace_prior_state!(trace, rep.r, m, P, n)
    return nothing
end

"""Each run of a row over its drawn values; `false` where a run's update
fails. A run the observations are impossible in has log likelihood `-Inf` and
no update."""
function _drawn_runs!(ws::ContinuousEKFWorkspace, pars, data::AbstractMatrix,
    obs_col::Int, observed, log2π_const, trace, ctx, steps::Int, J::Int, record, report)
    T = eltype(ws.state)
    d = ws.drawn
    n = ws.state_dim
    sp = ws.sp
    all_params = getdata(pars)
    na = d.nactive
    Pp = ws.P_predict.data
    R = pars.TDRANDOM
    inner = _ekf_mixture_row(ws, observed)
    for jj in 1:J
        lw = _drawn_set_run!(d, R, jj, T, d.dlogw)
        @inbounds for i in 1:n
            ws.state[i] = d.m0[i]
        end
        copyto!(Pp, d.P0)
        start = _mixture_entry_count(trace) + 1
        # The values acting on the states, from TDPREDEFFECT as the TD group
        # gives it at the run's values; then the update group at the state
        # that leaves, as a row's is after its TD predictors' impulse.
        if d.shifts && d.here
            if !isempty(ws.td_param_indices)
                _record_group!(trace, 2, ws.td_param_indices, all_params, ctx)
                apply_complex_transforms_at_indices!(all_params, ws.td_param_indices,
                    sp.td_transforms, ctx)
            end
            _record_drawn_shift!(trace, ws, pars)
            _drawn_shift!(ws, pars)
            _drawn_report_state!(report, d, ws, jj)
        end
        if !isempty(ws.update_param_indices)
            _record_group!(trace, 3, ws.update_param_indices, all_params, ctx)
            apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
                sp.update_transforms, ctx)
        end
        if !ws.manifestvar_static
            ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ, pars.MANIFESTVAR,
                _ctsem_manifestvar_code(sp), ws.manifest_dim)
            _record_theta!(trace, pars, ws.manifest_dim)
        end
        d.logw[jj] = lw
        if !_drawn_run_possible(ws, pars, data, obs_col, observed)
            d.lls[jj] = T(-Inf)
            _record_drawn_run!(record, jj, start, start - 1)
            continue
        end
        _report_mixture_prior!(report, trace, ws, pars, jj, lw)
        if isempty(observed)
            # Nothing observed: the run's posterior is its prior.
            ll = zero(T)
            copyto!(ws.P_update.data, Pp)
        else
            ll = inner ?
                _ekf_mixture_rows!(ws, pars, data, obs_col, observed, log2π_const, trace,
                    ctx, steps) :
                _ekf_update_kinds!(ws, pars, data, obs_col, observed, log2π_const, trace,
                    nothing, ctx, steps, nothing)
            ll === nothing && return false
        end
        _report_mixture_after!(report, trace, jj)
        d.lls[jj] = ll
        Pu = ws.P_update.data
        @inbounds for j in 1:n
            d.means[j, jj] = ws.state[j]
            for i in 1:n
                d.covs[i, j, jj] = _ctsem_lower(Pu, i, j)
            end
        end
        _record_drawn_run!(record, jj, start, _mixture_entry_count(trace))
    end
    return true
end

# Tape hooks: every trace but the adjoint tape ignores them.
@inline _record_drawn_begin!(::Any, args...) = nothing
@inline _record_drawn_run!(::Nothing, args...) = nothing
@inline _record_drawn_end!(::Any, ::Nothing, args...) = nothing

function _record_drawn_begin!(tape::CTSEMAdjointTape{T}, J::Int, d) where {T}
    index = (tape.ndrawns += 1)
    index > length(tape.drawns) && push!(tape.drawns, CTSEMDrawnRecord{T}())
    rec = tape.drawns[index]
    _tape_push!(tape, :drawnbegin, index)
    rec.begin_entry = length(tape.program)
    resize!(rec.starts, J)
    resize!(rec.stops, J)
    resize!(rec.active, d.nactive)
    @inbounds for a in 1:d.nactive
        rec.active[a] = d.active[a]
    end
    return rec
end

function _record_drawn_run!(rec::CTSEMDrawnRecord, jj::Int, start::Int, stop::Int)
    rec.starts[jj] = start
    rec.stops[jj] = stop
    return nothing
end

function _record_drawn_end!(tape::CTSEMAdjointTape{T}, rec::CTSEMDrawnRecord{T},
    d) where {T}
    rec.logw = _mixture_keep(rec.logw, d.logw)
    rec.lls = _mixture_keep(rec.lls, d.lls)
    rec.dlogw = _mixture_keep(rec.dlogw, d.dlogw)
    rec.means = _mixture_keep(rec.means, d.means)
    rec.covs = _mixture_keep(rec.covs, d.covs)
    _tape_push!(tape, :drawn, tape.program[rec.begin_entry][2])
    return nothing
end

"""
    _reverse_drawn!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, rec, sp, aws, n, m, dyn, replay, llbar)

Reverse one row's mixture over drawn values, given the cotangents of its
collapsed posterior in `x̄`, `P̄` and `llbar`, its log likelihood's; returns
the program index of the row's `:drawnbegin`, where the walk goes on.

The collapse's reverse is a mixture over states' (`_reverse_mixture!`): with
`a_q = log w_q + log L_q` and `π = softmax(a)`,

    ā_q = π_q (llbar + h_q - sum_k π_k h_k),  h_q = μ̄'m_q + <Σ̄, P_q + d_q d_q'>
    m̄_q = π_q (μ̄ + (Σ̄ + Σ̄') d_q),            P̄_q = π_q Σ̄

and each run's entries are walked with those, `ā_q` the cotangent of its log
likelihood: a mixture over states among them is reversed with it, run again
from what it kept (`replay`). Every run starts from the row's prior, which
takes the sum of their cotangents, and `ā_q` times the derivative of `log w_q`
goes to each binary value's proportion in TDRANDOM.
"""
function _reverse_drawn!(x̄::Vector{T}, P̄::Matrix{T}, Θ̄::Matrix{T}, θ̄, θ̄ca,
    tape::CTSEMAdjointTape{T}, rec::CTSEMDrawnRecord{T}, sp, aws, n::Int, m::Int, dyn,
    replay, llbar::T) where {T}
    J = length(rec.lls)
    means = rec.means
    covs = rec.covs
    sc = _mixture_scratch!(tape.drawnscratch, n, 0, J)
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
    θ̄R = θ̄ca.TDRANDOM
    for j in 1:J
        iszero(π[j]) && continue
        abar = π[j] * (llbar + h[j] - hbar)
        @inbounds for a in eachindex(rec.active)
            θ̄R[rec.active[a], 1] += abar * rec.dlogw[a, j]
        end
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
            if kind === :mixture
                e = _reverse_mixture!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, tape.mixtures[idx], sp, aws,
                    n, m, dyn, abar)
            elseif kind === :mixcheck
                _reverse_mixture_check!(x̄, P̄, Θ̄, θ̄, θ̄ca, tape, tape.mixchecks[idx], sp,
                    aws, n, m, dyn, replay, abar)
            else
                _reverse_entry!(kind, idx, x̄, P̄, Θ̄, θ̄, θ̄ca, tape, sp, aws, n, m, dyn,
                    abar)
            end
            e -= 1
        end
        @inbounds for i in 1:n
            x̄0[i] += x̄[i]
        end
        @inbounds for b in 1:n, a in 1:n
            P̄0[a, b] += P̄[a, b]
        end
    end
    copyto!(x̄, x̄0)
    copyto!(P̄, P̄0)
    return rec.begin_entry
end

"""
    _drawn_generate!(ws, pars, gen, tdrow, tipreds, time, dt, subject, row)

Draw the row's values while generating: every value from `gen.rng`, binary at
its proportion and normal standard, put in the row's TD predictors and, the
binary ones, held for their components (`pin`), and the update group evaluated
there, so that the row's observations are generated at the drawn values. Every
value is drawn and held, also one a manifest's own update would mix: a
component at a held 0 or 1 is that mixture's draw. At a row that is not the
data's (`_drawn_here`) nothing is drawn and every value is zero. `gen.drawn`
keeps the values. Returns the context over them; `_drawn_release!` after the
row.
"""
function _drawn_generate!(ws::ContinuousEKFWorkspace, pars, gen, tdrow, tipreds, time,
    dt, subject::Int, row::Int)
    d = ws.drawn
    sp = ws.sp
    all_params = getdata(pars)
    @inbounds for j in eachindex(tdrow)
        d.td[j, 1] = tdrow[j]
    end
    R = pars.TDRANDOM
    r = gen.offset + row
    here = _drawn_here(d, tdrow)
    @inbounds for v in eachindex(d.kind)
        if d.kind[v] == _DRAWN_BINARY
            id = (here && rand(gen.rng) < Float64(_primal(R[v, 1]))) ? 1 : 0
            d.td[d.slot[v], 1] = id
            d.pin[v] = id
        else
            d.td[d.slot[v], 1] = here ? randn(gen.rng) : 0.0
        end
        # Kept where the generation keeps them: a pass that records through
        # the generator (`_ctsem_joint_record`) has no place for them.
        v <= size(gen.drawn, 1) && (gen.drawn[v, r] = d.td[d.slot[v], 1])
    end
    ctx = CTSEMRowContext(ws.state, pars, view(d.td, :, 1), tipreds, time, dt, subject,
        row)
    if d.shifts
        isempty(ws.td_param_indices) ||
            apply_complex_transforms_at_indices!(all_params, ws.td_param_indices,
                sp.td_transforms, ctx)
        E = pars.TDPREDEFFECT
        @inbounds for v in eachindex(d.kind)
            d.effect[v] || continue
            c = d.td[d.slot[v], 1]
            for i in 1:ws.state_dim
                ws.state[i] += E[i, d.slot[v]] * c
            end
        end
    end
    isempty(ws.update_param_indices) ||
        apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
            sp.update_transforms, ctx)
    ws.manifestvar_static || ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferΘ,
        pars.MANIFESTVAR, _ctsem_manifestvar_code(sp), ws.manifest_dim)
    return ctx
end

"""
    _drawn_particle!(ws, pars, all_params, sp, rng, tdrow, tipreds, time, dt,
        subject, row)

A particle's draw of the values that act on the states or that TDPREDEFFECT
reads: each from `rng`, put in the row's TD predictors and held (`held`), the
TD group evaluated there, the particle's state moved, and the update group
evaluated at it. The row's density then runs over the other values alone
(`_drawn_state_row!`). `_drawn_particle_done!` after the row.
"""
function _drawn_particle!(ws::ContinuousEKFWorkspace, pars, all_params, sp, rng, tdrow,
    tipreds, time, dt, subject::Int, row::Int)
    d = ws.drawn
    @inbounds for j in eachindex(tdrow)
        d.td[j, 1] = tdrow[j]
    end
    R = pars.TDRANDOM
    d.holding = true
    d.here = true
    @inbounds for v in eachindex(d.kind)
        (d.effect[v] || d.tdreads[v]) || continue
        d.held[v] = true
        if d.kind[v] == _DRAWN_BINARY
            id = rand(rng) < Float64(_primal(R[v, 1])) ? 1 : 0
            d.td[d.slot[v], 1] = id
            d.pin[v] = id
        else
            d.td[d.slot[v], 1] = randn(rng)
        end
    end
    ctx = CTSEMRowContext(ws.state, pars, view(d.td, :, 1), tipreds, time, dt, subject,
        row)
    isempty(ws.td_param_indices) ||
        apply_complex_transforms_at_indices!(all_params, ws.td_param_indices,
            sp.td_transforms, ctx)
    _drawn_shift!(ws, pars)
    isempty(ws.update_param_indices) ||
        apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
            sp.update_transforms, ctx)
    return nothing
end

function _drawn_particle_done!(d::CTSEMDrawnWork)
    fill!(d.held, false)
    d.holding = false
    _drawn_release!(d)
    return nothing
end

"""Whether a row's update needs its context for the drawn values: where rows
are run once per value, and while generating a model with any."""
@inline _drawn_context(ws, generate) = ws.drawn.rows ||
    (generate !== nothing && !isempty(ws.drawn.kind))

"""
    _drawn_state_row!(ws, pars, all_params, sp, data, col, tdrow, tipreds, time,
        dt, subject, buffers..., log2pi)

A row's conditional log density given the state (`_ctsem_state_row!`) where
rows are run once per drawn value: over the row's values (`_drawn_row!`), the
update group and the row's density at each run, and the log of their weighted
sum. Given the state the runs' densities are exact, so nothing is collapsed:
the state-explicit pass and the particle filter take the model itself here.
"""
function _drawn_state_row!(ws::ContinuousEKFWorkspace, pars, all_params, sp,
    data::AbstractMatrix, col::Int, tdrow, tipreds, time, dt, subject::Int,
    pred::AbstractVector{T}, theta, chol, resid, scratch, gaussian, log2pi) where {T}
    d = ws.drawn
    no = 0
    @inbounds for i in 1:ws.manifest_dim
        if _ctsem_observed(data[i, col])
            no += 1
            ws.observed_buf[no] = i
        end
    end
    obs = view(ws.observed_buf, 1:no)
    # A row with nothing observed has no density given the state.
    no > 0 || return _ctsem_state_row!(ws, pars, data, col, pred, theta, chol, resid,
        scratch, gaussian, log2pi, nothing)
    (d.shifts && !d.holding) && throw(ArgumentError("a drawn value that acts on the " *
        "states is integrated by the filter: the state-explicit pass " *
        "(intoverstates = FALSE) does not take it"))
    _drawn_row!(ws, obs, tdrow) || return _ctsem_state_row!(ws, pars, data, col,
        pred, theta, chol, resid, scratch, gaussian, log2pi, nothing)
    _drawn_nodes!(d, sp.measurement.nodes)
    J = _drawn_count_runs!(d, sp.measurement.nodes)
    # The row's TD predictors; a particle's draw has put them in place
    # already, with the values it holds (`_drawn_particle!`).
    if !d.holding
        @inbounds for j in eachindex(tdrow)
            d.td[j, 1] = tdrow[j]
        end
    end
    ctx = CTSEMRowContext(ws.state, pars, view(d.td, :, 1), tipreds, time, dt, subject,
        col)
    R = pars.TDRANDOM
    acc = T(-Inf)
    ok = true
    for jj in 1:J
        lw = _drawn_set_run!(d, R, jj, T, nothing)
        isempty(ws.update_param_indices) ||
            apply_complex_transforms_at_indices!(all_params, ws.update_param_indices,
                sp.update_transforms, ctx)
        _drawn_run_possible(ws, pars, data, col, obs) || continue
        ll = _ctsem_state_row!(ws, pars, data, col, pred, theta, chol, resid, scratch,
            gaussian, log2pi, nothing)
        if !isfinite(ll)
            ok = false
            break
        end
        acc = _logaddexp(acc, lw + ll)
    end
    @inbounds for a in 1:d.nactive
        v = d.active[a]
        d.td[d.slot[v], 1] = tdrow[d.slot[v]]
    end
    _drawn_release!(d)
    ok || return _ctsem_invalid(T)
    return acc
end

"""`_ctsem_state_row!` for an evaluation: over the row's drawn values where the
model's rows are run once per value (`_drawn_state_row!`)."""
@inline function _ctsem_state_row_eval!(ws, pars, all_params, sp, data::AbstractMatrix,
    col::Int, tdrow, tipreds, time, dt, subject::Int, pred, theta, chol, resid, scratch,
    gaussian, log2pi)
    ws.drawn.rows || return _ctsem_state_row!(ws, pars, data, col, pred, theta, chol,
        resid, scratch, gaussian, log2pi, nothing)
    return _drawn_state_row!(ws, pars, all_params, sp, data, col, tdrow, tipreds, time,
        dt, subject, pred, theta, chol, resid, scratch, gaussian, log2pi)
end
