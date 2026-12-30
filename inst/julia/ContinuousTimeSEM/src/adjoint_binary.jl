"""
The reverse pass for binary observations.

The forward update (see `binary_measurement.jl`) applies each binary
observation as an exact scalar conditioning:

    c = Pλ,  b = λ'Pλ,  a = λ'x + μ,
    λ = Jy[i, :],  μ = MANIFESTMEANS[i] + (LAMBDA[i, :] - λ)'x₀
    (logZ, m, v) = moments(a, b, y)   # m is the mean's offset from a
    x ← x + c m/b
    P ← P - c c' (1 - v/b)/b

so the reverse is the differential of that, with the moment function's own
partials supplied by `_binary_moment_jacobian`. `x₀` is where the measurement
is linearised (`_ekf_categorical_offset`): the point the update group was
evaluated at, the row's prior or an iterated Gaussian update's last iterate. So
the cotangent of `μ` reaches `LAMBDA`, `Jy`, `MANIFESTMEANS` and that point,
and the direction's reaches `Jy`. Where the measurement is linear in the state
`Jy` holds the same cells as `LAMBDA`, and the two routes agree.

# Why the record holds what the forward saw, not only the prior

The moments are the expensive part: a 21-node rule per observation, and their
Jacobian is that rule again with its partials accumulated beside it. Recording
only the prior meant the reverse replayed the chain to find each observation's
`(x, P)` and evaluated the rule there, so a traced pass paid for the rule twice
per observation -- plainly in the forward, with partials in the replay. A
traced forward now evaluates the Jacobian itself (`_record_binary_step!`),
whose moments are the ones the plain rule would have returned, and keeps it
with the state the observation was applied to; the reverse reads them. One evaluation per
observation per pass instead of two: an ordinal gradient sweep about a third
cheaper on ord4 (local), and the rule's Jacobian is now taken at exactly the
point the forward used rather than at a replayed one that could differ from it
in the last bit. An untraced pass evaluates the plain rule, as before.

# The row's Gaussian items come first

The forward applies a row's Gaussian items first and its categorical ones from
their posterior (`_ekf_update_kinds!`), so the chain here reverses before the
Gaussian update does. Its intercepts read `x₀`, which comes before that update:
their cotangent is gathered apart (`priorbar`) and added by the tape's
`:catprior` entry, which the forward pushed just before the update's record,
so it runs once the update is undone and the cotangent is `x₀`'s.
"""

"""One row's binary observations, and what the forward pass saw at each."""
mutable struct CTSEMBinaryRecord{T}
    rows::Vector{Int}         # manifest indices, in application order
    Lambda::Matrix{T}         # LAMBDA[rows, :]
    Jac::Matrix{T}            # Jy[rows, :], each observation's direction
    manifestmeans::Vector{T}  # MANIFESTMEANS[rows]
    y::Vector{T}              # the observations themselves
    # Cumulated thresholds per observation, empty for a binary one. Copied
    # rather than referenced: `_ordinal_thresholds!` hands back a view into a
    # workspace scratch that the next observation overwrites.
    thresholds::Vector{Vector{T}}
    # Which kind of observation each row is, in the same order. The forward
    # pass reads it from the workspace; the reverse has no workspace to read,
    # and inferring it from `thresholds` being empty would make a count look
    # like a Bernoulli -- the one confusion this whole argument exists to stop.
    kinds::Vector{Int}
    # The ASYMPTOTES row each observation's asymptotes came from, 0 for none,
    # for the same reason: the reverse pass has no workspace to look it up in.
    asymptoterows::Vector{Int}
    # Written by the forward pass as it applies each observation
    # (`_record_binary_step!`): how many it has applied, and for each the
    # state and covariance it was applied to, `c = P λ`, the predictor's mean
    # `a` and variance `b` (a count's dispersion included), and the moments'
    # offset, variance and Jacobian there. `states[1]` and `covs[1]` are the
    # Gaussian items' posterior. Sized on first use and reused by every later
    # pass.
    applied::Int
    states::Vector{Vector{T}}
    covs::Vector{Matrix{T}}
    cs::Vector{Vector{T}}
    ab::Vector{Tuple{T,T}}
    moments::Vector{Tuple{T,T,Matrix{T}}}
    # The reverse pass's cotangent of `c`, one observation at a time.
    cbar::Vector{T}
    # The cotangent of `prior` through the observations' intercepts, gathered
    # apart from the chain's and added where the tape's `:catprior` entry is.
    priorbar::Vector{T}
    # Where the intercepts are linearised (`ws.catprior`): the point the update
    # group was evaluated at.
    prior::Vector{T}
    # Whether the row's items were conditioned on together
    # (`_ekf_joint_row!`), and what that kept for its reverse; the fields
    # from `applied` to `cbar` are then unused.
    joint::Bool
    jstore::CTSEMJointRowStore{T}
end

"""
    _extras_cotangent!(θ̄ca, row, asymrow, τ, kind, cot)

Push a row's extras cotangents back onto the matrix cells they came from.

`cot(i)` is the cotangent with respect to the i-th *assembled* extra -- what
`_ordinal_thresholds!` wrote -- and the cells are what the parameter vector
holds, which is not the same thing for any kind that accumulates. One function
because the two reverse passes below both need it and had a copy each, and the
copies were the place a new kind's rule could be added to one and not the
other.

The three rules:

  * censored, whose extras are two constant limits, a standard deviation
    that belongs to MANIFESTVAR, and with a response scale a half-width and
    power that are RESPONSE's;
  * binary with asymptotes, whose two extras are the cells `c` and `d` of
    ASYMPTOTES row `asymrow` themselves, so each takes its own cotangent;
  * ordinal, where threshold `k` is the sum of the first `k` cells, so a
    cell's cotangent is the running sum of every threshold at or above it.

Getting one wrong is not visible in a likelihood -- the forward pass is
untouched by it -- and shows up only as an optimizer walking off a cliff.
Measured when asymptotes were stored as a gap and the ordinal rule was applied
to them: the fit stopped at a gradient norm of 6536 where a converged one is
1e-3, and every downstream diagnostic then described a point that was not a
mode.
"""
@inline function _extras_cotangent!(θ̄ca, row::Int, asymrow::Int, τ,
    kind::Int, cot::F) where {F}
    # A row with mixture components: its own extras by the rules below, and
    # the components' (component_mixture.jl).
    kind >= CTSEM_OBS_MIXED &&
        return _mixture_extras_cotangent!(θ̄ca, row, asymrow, τ, kind, cot)
    if kind == CTSEM_OBS_CENSORED
        @inbounds θ̄ca.MANIFESTVAR[row, row] += cot(3)
        # A response scale's half-width and power are RESPONSE's first two
        # cells, and a shaped transform's knot values the next; its first
        # knot and step, the last two extras, are constants.
        if length(τ) >= 5
            @inbounds begin
                θ̄ca.RESPONSE[row, 1] += cot(4)
                θ̄ca.RESPONSE[row, 2] += cot(5)
                for j in 1:(length(τ) - 7)
                    θ̄ca.RESPONSE[row, 2 + j] += cot(5 + j)
                end
            end
        end
        return nothing
    end
    # A Wiener row's boundary, nondecision time and start are WIENER's three
    # cells; its drift variability's cotangent rides `b` (`_reverse_binary!`).
    if kind == CTSEM_OBS_WIENER
        @inbounds begin
            θ̄ca.WIENER[row, 1] += cot(2)
            θ̄ca.WIENER[row, 2] += cot(3)
            θ̄ca.WIENER[row, 3] += cot(4)
            # The nondecision time's and the start's ranges; the last extra
            # is the rule's node count, a constant.
            if length(τ) >= _WIENER_HIDDEN_EXTRAS
                for c in 4:5
                    θ̄ca.WIENER[row, c] += cot(c + 1)
                end
            end
        end
        return nothing
    end
    if kind == CTSEM_OBS_BINARY
        @inbounds begin
            θ̄ca.ASYMPTOTES[asymrow, 1] += cot(1)
            θ̄ca.ASYMPTOTES[asymrow, 2] += cot(2)
        end
        return nothing
    end
    running = zero(cot(1))
    θ̄TH = θ̄ca.THRESHOLDS
    @inbounds for i in length(τ):-1:1
        running += cot(i)
        θ̄TH[row, i] += running
    end
    return nothing
end

"""
    _record_binary!(tape, ws, pars, data, obs_col, rows, n)

Start the record of one row's categorical observations, `rows`, before the
forward pass applies them, and return it for `_record_binary_step!` to fill as
it does; `nothing` when nothing is being taped.
"""
function _record_binary!(tape, ws, pars, data, obs_col, rows, n)
    # Two different tracing mechanisms reach this: the adjoint tape, and the
    # Kalman trace that `ctKalman`/`ctPredict` use to collect filtered states.
    # Only the first wants a record, and only the first has anywhere to put one.
    # Tested by field rather than by type because this file is included before
    # the tape's own -- the tape holds a vector of these records, so the record
    # type has to exist first, and naming `CTSEMAdjointTape` here would make
    # that circular. Dropping the annotation entirely was the first attempt and
    # it turned a dispatch error into a `FieldError` on the Kalman trace, which
    # is worse: it surfaced in `ctKalman`, `ctPredict`, `ctLOO`,
    # `ctACFresiduals` and `ctPostPredPlots` all at once, far from the cause.
    tape === nothing && return nothing
    hasproperty(tape, :nbinaries) || return nothing
    # By the workspace's type: a Gaussian model compiles no record; see
    # `_ekf_categorical_call`. The type asserted so that the caller, which
    # hands the record on to the forward update, stays inferable.
    _ekf_has_categorical(ws) || return nothing
    isempty(rows) && return nothing
    return _ekf_categorical_call(ws, _record_binary_rows!, tape, ws, pars, data,
        obs_col, rows, n)::CTSEMBinaryRecord{eltype(ws.state)}
end

function _record_binary_rows!(tape, ws, pars, data, obs_col, rows, n)
    T = eltype(ws.state)
    n = Int(n)
    obs_col = Int(obs_col)
    index = (tape.nbinaries += 1)
    if index > length(tape.binaries)
        push!(tape.binaries, CTSEMBinaryRecord{T}(Int[], zeros(T, 0, n),
            zeros(T, 0, n), T[], T[], Vector{T}[], Int[], Int[], 0, Vector{T}[],
            Matrix{T}[], Vector{T}[], Tuple{T,T}[], Tuple{T,T,Matrix{T}}[], T[],
            T[], T[], false, CTSEMJointRowStore{T}()))
    end
    # Refilled in place, as the tape's other records are (`_tape_fill!`): the
    # arrays of the last pass at this index already have the row's shape.
    record = tape.binaries[index]
    _tape_fill!(record.rows, rows)
    record.Lambda = _tape_gather!(record.Lambda, pars.LAMBDA, rows, n)
    record.Jac = _tape_gather!(record.Jac, pars.Jy, rows, n)
    _tape_gather!(record.manifestmeans, pars.MANIFESTMEANS, rows)
    resize!(record.y, length(rows))
    resize!(record.kinds, length(rows))
    resize!(record.asymptoterows, length(rows))
    length(record.thresholds) < length(rows) &&
        resize!(record.thresholds, length(rows))
    @inbounds for (k, i) in enumerate(rows)
        record.y[k] = data[i, obs_col]
        record.kinds[k] = _item_kind(ws.sp, i)
        record.asymptoterows[k] = _asymptote_row(ws, i)
        τ = _ordinal_thresholds!(ws, pars, i)
        if isassigned(record.thresholds, k)
            _tape_fill!(record.thresholds[k], τ)
        else
            record.thresholds[k] = collect(T, τ)
        end
    end
    _tape_fill!(record.prior, ws.catprior)
    record.applied = 0
    record.joint = false
    push!(tape.program, (:binary, index))
    return record
end

"""
    _record_binary_step!(record, ws, c, a, b, y, nodes, weights, thresholds,
        kind, n)

The moments of the next observation of `record`'s row, `(logZ, offset,
variance)`, for a traced forward pass: the state and covariance it is applied
to (`ws.state`, `ws.P_predict`), `c`, `a` and `b` are kept, and where `b` is
above the variance floor so are the moments' offset, variance and Jacobian,
from `_binary_moment_jacobian`, whose moments are what `_binary_moments`
returns. At or below the floor the forward adds only the likelihood at `a` and
moves nothing, and the reverse differentiates that instead, so the plain rule
serves.
"""
function _record_binary_step!(record::CTSEMBinaryRecord{T}, ws, c, a::T, b::T,
    y::Real, nodes, weights, thresholds, kind::Int, n::Int) where {T}
    j = (record.applied += 1)
    if length(record.states) < j
        push!(record.states, Vector{T}(undef, n))
        push!(record.covs, Matrix{T}(undef, n, n))
        push!(record.cs, Vector{T}(undef, n))
        push!(record.ab, (a, b))
        push!(record.moments, (zero(T), zero(T), zeros(T, 0, 0)))
    end
    x = record.states[j]
    length(x) == n || resize!(x, n)
    P = record.covs[j]
    size(P) == (n, n) || (P = record.covs[j] = Matrix{T}(undef, n, n))
    cj = record.cs[j]
    length(cj) == n || resize!(cj, n)
    source = ws.P_predict.data
    @inbounds for q in 1:n
        x[q] = ws.state[q]
        cj[q] = c[q]
        for p in 1:n
            P[p, q] = source[p, q]
        end
    end
    record.ab[j] = (a, b)
    b > T(_CTSEM_MIN_VARIANCE[]) ||
        return _binary_moments(a, sqrt(b), y, nodes, weights, thresholds, kind)
    # Last pass's matrix at this slot is refilled: its reverse has run.
    logZ, m, v, J = _binary_moment_jacobian(a, b, y, nodes, weights, thresholds,
        kind, record.moments[j][3])
    record.moments[j] = (m, v, J)
    return (logZ, m, v)
end

"""
    _reverse_binary!(x̄, P̄, θ̄ca, record, n)

Reverse one row's chain of binary conditionings, last observation first, at
the state, covariance and moments the forward pass kept for each
(`_record_binary_step!`).
"""
function _reverse_binary!(x̄::Vector{T}, P̄::Matrix{T}, θ̄ca,
    record::CTSEMBinaryRecord{T}, n::Int, llbar::T=one(T)) where {T}
    k = length(record.rows)
    # Zeroed first: the tape's `:catprior` entry adds it whatever the row held.
    priorbar = record.priorbar
    length(priorbar) == n || resize!(priorbar, n)
    fill!(priorbar, zero(T))
    k == 0 && return nothing
    # A reverse pass exists only for a forward pass that applied the whole row:
    # one that stopped on an observation it could not score was invalid.
    record.applied == k || error("binary record: the forward pass applied ",
        record.applied, " of ", k, " observations")
    record.joint && return _reverse_joint_row!(x̄, P̄, θ̄ca, record, n, llbar)
    cbar = record.cbar
    length(cbar) == n || resize!(cbar, n)
    prior = record.prior

    for j in k:-1:1
        λ = view(record.Jac, j, :)
        x0 = record.states[j]
        P0 = record.covs[j]
        c = record.cs[j]
        a, b = record.ab[j]
        τ = record.thresholds[j]
        row = record.rows[j]
        if !(b > T(_CTSEM_MIN_VARIANCE[]))
            # The forward left the state and covariance alone here and added
            # `log P(y | a)`. That term is not nothing: it depends on the
            # linear predictor, and so on the state, LAMBDA, MANIFESTMEANS and
            # the thresholds. Skipping the whole observation -- which is what
            # `continue` did -- drops all of it, and drops it exactly where a
            # variance is collapsing, which is where an optimiser most needs
            # the gradient to point somewhere sensible.
            Jf = zeros(T, 3, 2 + length(τ))
            _category_floor_partials!(Jf, a, record.y[j], τ, record.kinds[j])
            score = llbar * Jf[1, 1]
            θ̄Jy = θ̄ca.Jy
            @inbounds for i in 1:n
                x̄[i] += score * λ[i]
                θ̄Jy[row, i] += score * x0[i]
            end
            _intercept_cotangent!(θ̄ca, priorbar, record, j, row, prior, score, n)
            # A count's extra is excluded: it is not a parameter of
            # `_category_loglikelihood` at all -- see `_count_dispersion` -- so
            # differentiating that against it gives zero, and the `else` below
            # would then write the zero into a THRESHOLDS matrix a count model
            # has no reason to have. Its cotangent rides `b`, which is
            # degenerate here.
            if !isempty(τ) && record.kinds[j] != CTSEM_OBS_COUNT
                _extras_cotangent!(θ̄ca, row, record.asymptoterows[j], τ,
                    record.kinds[j], i -> llbar * Jf[1, 2 + i])
            end
            continue
        end
        m, v, J = record.moments[j]
        dlogZ_da, dlogZ_db = J[1, 1], J[1, 2]
        dm_da, dm_db = J[2, 1], J[2, 2]
        dv_da, dv_db = J[3, 1], J[3, 2]
        shift = m / b
        shrink = (one(T) - v / b) / b

        # Cotangents of the two things this step wrote.
        shiftbar = zero(T)
        @inbounds for i in 1:n
            shiftbar += x̄[i] * c[i]
        end
        @inbounds for i in 1:n
            cbar[i] = x̄[i] * shift
        end
        shrinkbar = zero(T)
        @inbounds for jj in 1:n, ii in 1:n
            shrinkbar -= P̄[ii, jj] * c[ii] * c[jj]
        end
        # P -= shrink c c' contributes -shrink (P̄ + P̄') c to c̄.
        #
        # Written out rather than as -2 shrink P̄ c, because P̄ is *not*
        # symmetric: `c = Pλ` two blocks below adds `c̄ λ'` to it, which is a
        # rank-one term with no reason to be. With one latent state that makes
        # no difference and every gradient test the binary path had used one;
        # with two -- a second latent, or a random effect under
        # `intoverpop='augmented'`, which expands the state by one per varying
        # parameter -- the adjoint came back about 1% wrong on DRIFT and
        # DIFFUSION and 12% on the random effect's own variance, against
        # forward mode. Small enough to look like quadrature error and quite
        # large enough to stop an optimiser short.
        @inbounds for i in 1:n
            acc = zero(T)
            for jj in 1:n
                acc += (P̄[i, jj] + P̄[jj, i]) * c[jj]
            end
            cbar[i] -= shrink * acc
        end

        # Through shift = m/b and shrink = 1/b - v/b². `m` is the posterior
        # mean's *offset* from `a` now, so the explicit `-a` that used to sit
        # here is gone: its derivative lives inside `dm_da` instead.
        mbar = shiftbar / b
        abar = zero(T)
        bbar = -shiftbar * m / (b * b)
        vbar = -shrinkbar / (b * b)
        bbar += shrinkbar * (-one(T) / (b * b) + T(2) * v / (b * b * b))

        # Through the moment function, including the likelihood it returned.
        # The row log likelihood's cotangent: one, or a mixture component's
        # share of it (`_reverse_mixture!`).
        logZbar = llbar
        abar += logZbar * dlogZ_da + mbar * dm_da + vbar * dv_da
        bbar += logZbar * dlogZ_db + mbar * dm_db + vbar * dv_db

        # A count's dispersion enters only through `b`, so its cotangent is
        # `bbar` times `d b/d σ = 2σ` and nothing else moves: `b`'s own flow to
        # LAMBDA and to P below is unaltered, because the term `b` gained
        # depends on neither.
        if (record.kinds[j] == CTSEM_OBS_COUNT ||
                record.kinds[j] == CTSEM_OBS_WIENER) && !isempty(τ)
            @inbounds θ̄ca.MANIFESTVAR[row, row] += bbar * T(2) * τ[1]
        end

        # The row's extras, when this observation has any -- see
        # `_extras_cotangent!` for where each kind's cotangent goes.
        if !isempty(τ) && record.kinds[j] != CTSEM_OBS_COUNT
            _extras_cotangent!(θ̄ca, row, record.asymptoterows[j], τ,
                record.kinds[j],
                i -> logZbar * J[1, 2 + i] + mbar * J[2, 2 + i] +
                    vbar * J[3, 2 + i])
        end

        θ̄Jy = θ̄ca.Jy
        @inbounds for i in 1:n
            x̄[i] += abar * λ[i]
            θ̄Jy[row, i] += abar * x0[i]
        end
        _intercept_cotangent!(θ̄ca, priorbar, record, j, row, prior, abar, n)

        # b = λ'Pλ, taken directly rather than through c so nothing is counted
        # twice: c's own cotangent below carries only the state and covariance
        # updates.
        @inbounds for i in 1:n
            θ̄Jy[row, i] += T(2) * bbar * c[i]
            for jj in 1:n
                P̄[i, jj] += bbar * λ[i] * λ[jj]
            end
        end

        # c = Pλ.
        @inbounds for i in 1:n
            for jj in 1:n
                P̄[i, jj] += cbar[i] * λ[jj]
            end
            acc = zero(T)
            for jj in 1:n
                acc += P0[i, jj] * cbar[jj]
            end
            θ̄Jy[row, i] += acc
        end
    end
    # The intercepts read `record.prior`, which comes before the row's Gaussian
    # update: `priorbar` waits for the tape's `:catprior` entry.
    return nothing
end

"""
    _intercept_cotangent!(θ̄ca, priorbar, record, j, row, prior, μbar, n)

Push the cotangent `μbar` of observation `j`'s intercept, `MANIFESTMEANS[row] +
(LAMBDA[row, :] - Jy[row, :])' prior`, onto the cells it read and onto
`priorbar`, the prior state's share.
"""
@inline function _intercept_cotangent!(θ̄ca, priorbar, record, j::Int, row::Int,
    prior, μbar, n::Int)
    θ̄ca.MANIFESTMEANS[row] += μbar
    θ̄LAMBDA = θ̄ca.LAMBDA
    θ̄Jy = θ̄ca.Jy
    @inbounds for i in 1:n
        θ̄LAMBDA[row, i] += μbar * prior[i]
        θ̄Jy[row, i] -= μbar * prior[i]
        priorbar[i] += μbar * (record.Lambda[j, i] - record.Jac[j, i])
    end
    return nothing
end
