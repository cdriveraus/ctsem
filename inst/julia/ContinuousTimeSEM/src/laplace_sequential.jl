# Predicted and updated states and observations of a Laplace fit, each
# conditional on the subject's own record up to that row only.
#
# `ctsem_kalman` on a Laplace fit filters every subject at its random effects'
# modes, solved from the whole record, so its predicted and updated passes see
# the subject's later data through those effects. Here every row's prediction
# is the fitted model's own: the subject's Laplace posterior given its rows so
# far -- the inner mode solved on the truncated record as the objective solves
# it, probes and all, and the curvature there -- with the
# deviations its filter integrates (`CTSEMHybrid`) at their conditional
# posterior given the same rows. Solved at checkpoints; between them, one
# Newton step from the last checkpoint on the rows since, held within one
# posterior sd of it (`_laplace_sequential_segment!`), so a record of T rows
# costs O(D log T) solves rather than T. The mean is the filter's at the mode, and
# the uncertainty of the effects is added to the filter's own by the delta
# method, the Jacobian taken by one dual pass seeded in the effects -- for a
# non-Gaussian item on its linear predictor, before the response map
# (`_laplace_sequential_response!`). Each row's
# log predictive density is the difference of the subject's Laplace terms with
# and without it, so a subject's rows sum to its term in the objective.
#
# The smoothed rows come from the passes over the whole record, at the
# effects' posterior given all of it, the plug-in smoother run on those passes
# at their dual so that the effects' uncertainty is added to them by the same
# delta method. Without it a smoothed sd was the filter's at the modes alone:
# at a subject's last row it read 0.0002 where the updated sd, which it must
# equal, read 0.17 (a random initial level), and over a random rate the bands
# outside the observed ages were half the exact smoother's width
# (`scripts/review-mbr-ald-2026-12/exactsmooth.R` in the CT-SEM repository).
#
# A unit with no coordinate, whose effects the filter integrates whole, needs
# none of that: its model is linear and Gaussian in the deviations, so one pass
# gives every row exactly (`_laplace_sequential_filtered!`).
#
# Initial means folded into the first state beside a categorical indicator
# (`_hybrid_fold!`) have no joint curvature with the coordinates (the sweeps
# take a fold integrated, not at fixed values) and are not linear Gaussian, so
# the passes integrate them as the two-step term does (`_HYBRID_FULL`), and
# the effects' uncertainty is the coordinates' alone, from the term's own
# curvature. Their reported posterior is each member's mode given the
# coordinates and its curvature (`_hybrid_fold_member_modes`).

# The seeded passes run at the dual type of a unit's curvature sweeps
# (`_laplace_curvature_dual`), each carrying as many of the coordinates as that
# type has lanes. A type of their own, as wide as a unit's coordinates, compiled
# the filter again for each width at a user's first call.

"""Coordinate `a`'s value as a dual of a pass seeded in coordinates
`offset + 1:offset + N`, its partial `a - offset` one where the pass carries
it."""
@inline function _laplace_sequential_seed(::Type{ForwardDiff.Dual{G,V,N}}, v,
    a::Integer, offset::Integer=0) where {G,V,N}
    return ForwardDiff.Dual{G,V,N}(V(v), ForwardDiff.Partials{N,V}(
        ntuple(j -> j == a - offset ? one(V) : zero(V), Val(N))))
end

"""The pass, and the lane in it, that carries coordinate `b` at `W` a pass."""
@inline _laplace_sequential_lane(b::Integer, W::Integer) =
    ((b - 1) ÷ W + 1, (b - 1) % W + 1)

"""A truncated copy of a subject's record, rows `1:t` of its every row, in
place on `so`; the update plan is indexed by row and stays whole."""
function _laplace_truncate!(so, full, t::Integer)
    so.data = full.data[:, 1:t]
    so.timesteps = full.timesteps[1:t]
    so.tdpreds = full.tdpreds[:, 1:t]
    so.max_timestep = _ctsem_subject_substeps(full.max_timestep, 1:t)
    so.relin = full.relin
    return so
end

"""A subject's record, as `_laplace_truncate!` and `_laplace_unit_restore!`
read it."""
_laplace_record(so) = (data=so.data, timesteps=so.timesteps, tdpreds=so.tdpreds,
    max_timestep=so.max_timestep, relin=so.relin)

"""
What a pass over a prefix of a unit's record overwrites: its retained mode and
inner-solve flags, and (in `own`) the member's record as the likelihood reads
it, which `_laplace_truncate!` replaces. `_laplace_unit_restore!` puts both
back, in a `finally`, so a unit is as the objective left it whatever the pass
did. `full` is the member's record with every row (`full_subjects`), which the
prefixes are cut from: the likelihood's record leaves out rows with nothing to
filter, and each row is reported.
"""
function _laplace_unit_saved(laplace, U::Integer, so)
    fs = laplace.objective.full_subjects[laplace.units.members[U][1]]
    return (mode=copy(laplace.modes[U]), iterations=laplace.inner_iterations[U],
        gradient=laplace.inner_gradient[U], converged=laplace.inner_converged[U],
        hrepaired=laplace.hessian_repaired[U], mrepaired=laplace.mode_repaired[U],
        floored=laplace.logdet_floored[U], own=_laplace_record(so),
        full=_laplace_record(fs))
end

"""Put a record (`_laplace_record`) back on `so`."""
function _laplace_set_record!(so, rec)
    so.data = rec.data
    so.timesteps = rec.timesteps
    so.tdpreds = rec.tdpreds
    so.max_timestep = rec.max_timestep
    so.relin = rec.relin
    return so
end

function _laplace_unit_restore!(laplace, U::Integer, so, saved)
    _laplace_set_record!(so, saved.own)
    laplace.modes[U] = saved.mode
    laplace.inner_iterations[U] = saved.iterations
    laplace.inner_gradient[U] = saved.gradient
    laplace.inner_converged[U] = saved.converged
    laplace.hessian_repaired[U] = saved.hrepaired
    laplace.mode_repaired[U] = saved.mrepaired
    laplace.logdet_floored[U] = saved.floored
    return nothing
end

"""Inverse of a symmetric curvature by its eigenvalues, each floored at
`1e-8`: a covariance even where the mode is not a strict maximum."""
function _laplace_sequential_inverse(M::AbstractMatrix)
    d = size(M, 1)
    d == 0 && return zeros(Float64, 0, 0)
    E = _ctsem_symeig(Matrix{Float64}(M))
    out = zeros(Float64, d, d)
    @inbounds for k in 1:d
        w = 1 / max(E.values[k], 1e-8)
        for j in 1:d, i in 1:d
            out[i, j] += E.vectors[i, k] * w * E.vectors[j, k]
        end
    end
    return out
end

"""
    ctsem_laplace_sequential(laplace, values)

For every data row, the state and observation predicted from the subject's
rows before it (leading index 1) and updated with it (2), each with the
subject's random effects at their Laplace posterior given those rows alone, and
smoothed (3), given the whole record, as the top of this file describes;
`llrow` each row's log predictive density. `effect` and `effectcov` have the
first two.
Single-level fits only: in a nested unit a person's truncated record moves the
effects shared with the other members.
"""
function ctsem_laplace_sequential(laplace::CTSEMLaplaceObjective, values::AbstractVector;
    compact::Bool=false)
    return _laplace_sequential_run(laplace, laplace, values, compact)
end

"""
The rows of `ctsem_laplace_sequential` for an objective `obj` built on
`laplace`, the Laplace objective itself or a variational one: each unit's by
`_laplace_sequential_unit!(out, obj, ...)`, which dispatches on `obj`, with
what `_laplace_sequential_prep(obj, theta)` makes once for every unit.
"""
function _laplace_sequential_run(obj, laplace::CTSEMLaplaceObjective,
    values::AbstractVector, compact::Bool)
    theta = _laplace_extend(laplace, collect(Float64, values))
    units = laplace.units
    all(length(m) == 1 for m in units.members) || throw(ArgumentError(
        "sequential prediction needs every subject to be its own unit: a single " *
        "level of random effects"))
    Ls = _laplace_popchols(theta, laplace.spec)
    sp = laplace.objective.params
    subjects = laplace.objective.full_subjects
    ws0 = _init_continuous_ekf_workspace(Float64, sp)
    n = ws0.state_dim
    m = ws0.manifest_dim
    rows = [size(s.data, 2) for s in subjects]
    first_row = cumsum(vcat(0, rows[1:(end - 1)]))
    nrows = sum(rows)
    # The effects' own posterior at each row, on the raw scale: the deviation
    # of each varying parameter and its covariance, given the rows before it
    # (1) and with it (2) -- what an augmented fit's carrier states are.
    k = nrandomeffects(laplace.spec.levels[1])
    out = (pitlower=fill(NaN, 0, 0), pitupper=fill(NaN, 0, 0),
        eta=fill(NaN, 3, nrows, n), etacov=fill(NaN, 3, nrows, n, n),
        y=fill(NaN, 3, nrows, m), ycov=fill(NaN, 3, nrows, m, m),
        llrow=fill(NaN, nrows), subject=zeros(Int, nrows),
        effect=fill(NaN, 2, nrows, max(k, 1)),
        effectcov=fill(NaN, 2, nrows, max(k, 1), max(k, 1)))
    for (i, r) in enumerate(rows)
        out.subject[(first_row[i] + 1):(first_row[i] + r)] .= i
    end
    S = _laplace_curvature_dual(laplace)
    prep = _laplace_sequential_prep(obj, theta)
    _laplace_ensure_pool!(laplace)
    _laplace_parallel(laplace, eachindex(units.members)) do U
        _laplace_sequential_unit!(out, obj, U, theta, Ls,
            first_row[units.members[U][1]], S, prep)
        return true
    end
    return compact ? _ctsem_kalman_compact(out) : out
end

_laplace_sequential_prep(::CTSEMLaplaceObjective, theta::Vector{Float64}) = nothing

"""What every row of unit `U`'s sequential pass shares: its subject, the map
from the filter's integrated items to the effects, the passes' width and the
filter's sizes."""
function _laplace_sequential_shared(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, ::Type{S}) where {S}
    sp = laplace.objective.params
    hyb = sp.hybrid
    hybrid = _hybrid_on(hyb)
    lv = laplace.spec.levels[1]
    ews = _laplace_workspace!(laplace, Float64, length(theta)).ekf_ws
    return (i=laplace.units.members[U][1], hyb=hyb, hybrid=hybrid, lv=lv,
        B=hybrid ? _hybrid_dev_map(hyb, lv, theta) : zeros(0, 0),
        W=ForwardDiff.npartials(S), n=ews.state_dim, m=ews.manifest_dim,
        nall=length(sp.mutables))
end

"""
The largest step, in the posterior's own standard deviations
(`sqrt(delta' M delta)`), that the sequential pass takes from a checkpoint by
its expansion before it solves the truncated record's mode again
(`_laplace_sequential_segment!`). 0 solves every prefix: the oracle. On the
speed/accuracy choice-RT model's first 800 trials (dev4, 2026-12-08), against
solving every prefix (41.7 s): at 1, 1.3 s with predicted means up to 0.15
and sds up to 12% off; at 0.7, 1.8 s, 0.02 and 5%, each row's log density
within 0.04; at 0.5, 2.3 s and little closer. The largest differences were
in the first 200 trials, where the posterior still moves most.
"""
const _LAPLACE_SEQ_STEP = Ref(0.7)

"""
    ctsem_set_sequential_step!(x)

The sequential pass's step bar (`_LAPLACE_SEQ_STEP`), in posterior standard
deviations; 0 solves the mode of every prefix of a record, the oracle for the
expansion between checkpoints. Returns the bar it replaces.
"""
function ctsem_set_sequential_step!(x::Real)
    x >= 0 || throw(ArgumentError("the step bar is a number of standard deviations, at least 0"))
    previous = _LAPLACE_SEQ_STEP[]
    _LAPLACE_SEQ_STEP[] = Float64(x)
    return previous
end

function _laplace_sequential_unit!(out, laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, offset::Integer,
    ::Type{S}, prep=nothing) where {S}
    fold = _hybrid_folds(laplace)
    laplace.units.dims[U] == 0 && !fold &&
        return _laplace_sequential_filtered!(out, laplace, U, theta, Ls, offset, S)
    c = _laplace_sequential_shared(laplace, U, theta, S)
    so = laplace.objective.subject_objectives[c.i]
    saved = _laplace_unit_saved(laplace, U, so)
    full = saved.full
    T = size(full.data, 2)
    d = length(saved.mode)
    aws = _laplace_workspace!(laplace, Float64, length(theta))
    prevterm = 0.0
    prevmodes = nothing
    start = nothing
    try
        t = 0
        while t <= T
            # A checkpoint: the posterior of the effects given rows 1:t, solved.
            post = _laplace_sequential_posterior(laplace, U, theta, Ls, c, so, full, t,
                d, fold, aws, prevmodes, start)
            if t >= 1
                out.llrow[offset + t] = post.term - prevterm
                prevterm = post.term
            end
            if !post.ok
                t += 1
                start = nothing
                continue
            end
            fold && t >= 1 && (prevmodes = post.modes)
            t, prevterm, start = _laplace_sequential_segment!(out, laplace, U, theta, Ls,
                offset, S, c, so, full, t, T, post, prevterm, fold)
        end
    finally
        _laplace_unit_restore!(laplace, U, so, saved)
    end
    return nothing
end

"""
The effects' posterior given rows `1:t` of unit `U`'s record, as the objective
solves it: the mode by Newton, probes and all, from `start` (where the last
checkpoint's expansion put it) or else from the mode last solved, the first
row's from the origin; the unit's term there; the deviations the filter
integrates at their conditional modes; and the covariance, laid out in the
passes' coordinates (`_laplace_sequential_coordinates`). `ok` is false where
those deviations' modes could not be found, and the row then has its term
alone.
"""
function _laplace_sequential_posterior(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, c, so, full, t::Integer,
    d::Integer, fold::Bool, aws, prevmodes, start)
    items = Int[]
    dhat = Float64[]
    foldcov = zeros(Float64, 0, 0)
    modes = nothing
    term = 0.0
    if t == 0
        u = zeros(Float64, d)
        Sigma = Matrix{Float64}(LinearAlgebra.I, d, d)
        if fold
            items, dhat, foldcov = _laplace_sequential_fold_prior(c.hyb)
        end
    else
        _laplace_truncate!(so, full, t)
        if d > 0
            start === nothing || (laplace.modes[U] = copy(start))
            _laplace_solve_unit_mode!(laplace, U, theta, Ls; retain=t > 1)
        end
        u = copy(laplace.modes[U])
        term = _laplace_unit_term(laplace, U, theta, Ls, u, aws)
        blocks = laplace.units.blocks[U]
        if fold
            modes = _hybrid_member_modes(laplace, U, theta, Ls, u, aws; previous=prevmodes)
            modes === nothing && return (ok=false, term=term)
            items = modes.items[1]
            dhat = modes.dhat[1]
            foldcov = _laplace_sequential_inverse(modes.A[1])
            # The term's own curvature: the deviations integrated out.
            Mj = d > 0 ? _laplace_block_dense(_laplace_unit_curvature(laplace, U,
                theta, Ls, u), blocks, d) : zeros(Float64, 0, 0)
        elseif c.hybrid
            modes = _hybrid_member_modes(laplace, U, theta, Ls, u, aws)
            modes === nothing && return (ok=false, term=term)
            items = modes.items[1]
            dhat = modes.dhat[1]
            layout = _hybrid_layout(d, modes.q)
            Mj = d > 0 ?
                _hybrid_joint_curvature(laplace, U, theta, Ls, vcat(u, dhat),
                    layout).diag[1] :
                modes.A[1]
        else
            Mj = d > 0 ? _laplace_block_dense(_laplace_unit_curvature(laplace, U,
                theta, Ls, u), blocks, d) : zeros(Float64, 0, 0)
        end
        Sigma = _laplace_sequential_inverse(Mj)
    end
    co = _laplace_sequential_coordinates(c, fold, u, items, dhat, Sigma)
    return (ok=true, term=term, u=u, items=items, dhat=dhat, foldcov=foldcov,
        modes=modes, z0=co.z0, Sigma=co.Sigma, pass_items=co.pass_items, D=co.D)
end

"""
Rows `tc` onwards of unit `U`, from the checkpoint `post` (the posterior given
rows `1:tc`) to the next checkpoint, whose row it returns with the running
term and the start of that checkpoint's Newton.

The checkpoint's own rows are the passes' at its posterior. After it, the
posterior given rows `1:t` is the checkpoint's moved by one Newton step on the
rows since: their log likelihoods' gradients at the checkpoint, read off the
same passes, and their curvature, from the gradients of passes moved a
hundredth of a posterior sd either way along each axis of the checkpoint's
covariance. With `G` the gradients' sum and `M` the checkpoint's precision
plus that curvature, the mode moves by `delta = M^-1 G`, and the curvature
there is `M` less the third derivatives along `delta`, of which the same
passes give the axes' diagonal (the rest is of the order of the segment's
share of the rows). Taken at the checkpoint instead, the posterior widened
where the solves narrowed it, and each row's term came out high. With `M'`
that curvature, the posterior is `N(z0 + delta, M'^-1)`: the rows are the
passes' values, means and covariances, moved by their derivatives times
`delta` and widened by `J M'^-1 J'`, and the term adds the rows' log
likelihoods, `G' delta / 2` and the change in `-logdet / 2`. The next
checkpoint is the first row whose step `sqrt(G' M^-1 G)` passes
`_LAPLACE_SEQ_STEP[]`, where `M` is not positive definite, the record's last
row (so a subject's rows still sum to its term), or the last row the passes
reach.

Within one posterior sd of the checkpoint, the step leaves each row's mean an
error of second order in it, no larger than what the delta method leaves out,
and the posterior's covariance an error that falls with the record's length.
The step grows as a random walk whose square in the posterior's sds gains
about `D / t` a row, `D` the coordinates, so a segment is expected to last
`bar^2 t / D` rows, and the passes run twice that far. Where that is under two
rows the next row is a checkpoint, as when every prefix is solved, and no
curvature passes run. So a record of `T` rows costs about `D log T`
checkpoints after its first `2 D`, where solving every prefix cost `T` solves
over `T / 2` rows each: 0.7, 2.7, 12 and 56 s a person at 100, 200, 400 and 800
trials of the speed/accuracy choice-RT model, two thirds of it the solves
(dev4, 2026-12-08).
"""
function _laplace_sequential_segment!(out, laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, offset::Integer, ::Type{S},
    c, so, full, tc::Integer, T::Integer, post, prevterm::Float64, fold::Bool) where {S}
    D = post.D
    d = length(post.u)
    W = c.W
    bar = _LAPLACE_SEQ_STEP[]
    # A fold's deviations move the report as the coordinates do.
    rank = D + (fold ? length(post.items) : 0)
    expected = rank > 0 ? bar^2 * tc / rank : Inf
    expand = bar > 0 && tc < T && expected >= 2
    tend = expand ? min(T, tc + 4 + ceil(Int, min(2 * expected, T))) : min(tc + 1, T)
    _laplace_sequential_report!(out, offset, tc, T, Ls, c, post, fold, post.z0, post.Sigma)
    traces = _laplace_sequential_traces(laplace, U, theta, Ls, S, c, so, full, tend,
        post.z0, d, post.pass_items, fold)
    traces === nothing && return (tc + 1, prevterm, nothing)
    tc >= 1 && _laplace_sequential_record!(out, 2, offset + tc, traces, W, tc,
        post.Sigma, D)
    tc + 1 <= T && _laplace_sequential_record!(out, 1, offset + tc + 1, traces, W,
        tc + 1, post.Sigma, D)
    if tc == T
        _laplace_sequential_smoothed!(out, offset, traces, W, T, post.Sigma, D)
        return (T + 1, prevterm, nothing)
    end
    expand || return (tc + 1, prevterm, nothing)
    nr = tend - tc
    # The rows' log likelihoods and gradients at the checkpoint.
    vals = zeros(Float64, nr)
    G = zeros(Float64, D, nr)
    @inbounds for r in 1:nr
        vals[r] = ForwardDiff.value(traces[1].llrow[tc + r])
        for a in 1:D
            pass, lane = _laplace_sequential_lane(a, W)
            G[a, r] = ForwardDiff.partials(traces[pass].llrow[tc + r])[lane]
        end
    end
    # Their curvature and third derivatives, by the gradients at points moved
    # either way along each axis `q_j` of the checkpoint's covariance,
    # `steps[j]` its sds: `DG[:, j, r]` is row r's Hessian times `steps[j] q_j`,
    # `T3[:, j, r]` its third derivative along `q_j` twice, and `T3old` the
    # same summed over the checkpoint's own rows.
    M0 = zeros(Float64, D, D)
    ldet0 = 0.0
    Q = zeros(Float64, D, D)
    steps = zeros(Float64, D)
    DG = zeros(Float64, D, D, nr)
    T3 = zeros(Float64, D, D, nr)
    T3old = zeros(Float64, D, D)
    if D > 0
        E = _ctsem_symeig(post.Sigma)
        Q .= E.vectors
        up = nothing
        down = nothing
        for j in 1:D
            sd = sqrt(max(E.values[j], 1e-300))
            steps[j] = 1e-2 * sd
            ldet0 -= 2 * log(sd)
            @inbounds for b in 1:D, a in 1:D
                M0[a, b] += Q[a, j] * Q[b, j] / sd^2
            end
            up = _laplace_sequential_traces(laplace, U, theta, Ls, S, c, so, full,
                tend, post.z0 .+ steps[j] .* view(Q, :, j), d, post.pass_items, fold;
                reuse=up, linear=false)
            up === nothing && return (tc + 1, prevterm, nothing)
            down = _laplace_sequential_traces(laplace, U, theta, Ls, S, c, so, full,
                tend, post.z0 .- steps[j] .* view(Q, :, j), d, post.pass_items, fold;
                reuse=down, linear=false)
            down === nothing && return (tc + 1, prevterm, nothing)
            @inbounds for r in 1:tend, a in 1:D
                pass, lane = _laplace_sequential_lane(a, W)
                gp = ForwardDiff.partials(up[pass].llrow[r])[lane]
                gm = ForwardDiff.partials(down[pass].llrow[r])[lane]
                g0 = ForwardDiff.partials(traces[pass].llrow[r])[lane]
                t3 = (gp - 2 * g0 + gm) / steps[j]^2
                if r <= tc
                    T3old[a, j] += t3
                else
                    DG[a, j, r - tc] = (gp - gm) / 2
                    T3[a, j, r - tc] = t3
                end
            end
        end
    end
    lsum = 0.0
    Gs = zeros(Float64, D)
    DGs = zeros(Float64, D, D)
    T3s = copy(T3old)
    Mt = zeros(Float64, D, D)
    delta = zeros(Float64, D)
    shift = zeros(Float64, D)
    start = nothing
    for r in 1:nr
        t = tc + r
        lsum += vals[r]
        @inbounds for a in 1:D
            Gs[a] += G[a, r]
            for j in 1:D
                DGs[a, j] += DG[a, j, r]
                T3s[a, j] += T3[a, j, r]
            end
        end
        # M = M0 - the rows' Hessian, `DGs` mapped back from the moved axes.
        @inbounds for b in 1:D, a in 1:D
            h = 0.0
            for j in 1:D
                h += (DGs[a, j] * Q[b, j] + DGs[b, j] * Q[a, j]) / steps[j]
            end
            Mt[a, b] = M0[a, b] - h / 2
        end
        if D > 0
            F = _ctsem_cholesky(copy(Mt), D)
            issuccess(F) || return (t, prevterm, start)
            ldiv!(delta, F, Gs)
        end
        s2 = dot(Gs, delta)
        start = post.z0[1:d] .+ delta[1:d]
        (s2 > bar^2 || t == T || t == tend) && return (t, prevterm, start)
        # The curvature at the moved mode: `M - T(delta)` to first order, `T`
        # the third derivatives, on the axes' diagonal.
        if D > 0
            @inbounds for j in 1:D
                cj = 0.0
                for a in 1:D
                    cj += delta[a] * T3s[a, j]
                end
                shift[j] = cj
            end
            @inbounds for b in 1:D, a in 1:D
                h = 0.0
                for j in 1:D
                    h += shift[j] * Q[a, j] * Q[b, j]
                end
                Mt[a, b] -= h
            end
            F = _ctsem_cholesky(copy(Mt), D)
            issuccess(F) || return (t, prevterm, start)
            ldet = logdet(F)
            Sigma = inv(F)
        else
            ldet = 0.0
            Sigma = zeros(Float64, 0, 0)
        end
        term = post.term + lsum + s2 / 2 - (ldet - ldet0) / 2
        out.llrow[offset + t] = term - prevterm
        prevterm = term
        _laplace_sequential_report!(out, offset, t, T, Ls, c, post, fold,
            post.z0 .+ delta, Sigma)
        _laplace_sequential_record!(out, 2, offset + t, traces, W, t, Sigma, D, delta)
        _laplace_sequential_record!(out, 1, offset + t + 1, traces, W, t + 1, Sigma, D,
            delta)
    end
    return (tend, prevterm, start)
end

"""
The passes' coordinates for the effects' posterior centred at `u` and the
observed integrated items' conditional modes `dhat` (the items `items`), with
covariance `Sigma` ordered `u` then `items`: `u`, then every item the filter
integrates (none for a fold, which the passes integrate), each at its
posterior mean given the rows so far -- zero, with the prior's unit variance,
for one not observed by then, which a prediction of that item still carries.
"""
function _laplace_sequential_coordinates(c, fold::Bool, u::AbstractVector,
    items::AbstractVector, dhat::AbstractVector, Sigma::AbstractMatrix)
    d = length(u)
    pass_items = c.hybrid && !fold ? collect(1:_hybrid_items(c.hyb)) : Int[]
    D = d + length(pass_items)
    z0 = zeros(Float64, D)
    SigmaP = zeros(Float64, D, D)
    z0[1:d] .= u
    known = zeros(Int, length(pass_items))
    for (ci, k) in enumerate(pass_items)
        j = findfirst(==(k), items)
        if j === nothing
            SigmaP[d + ci, d + ci] = 1.0
        else
            known[ci] = j
            z0[d + ci] = dhat[j]
        end
    end
    # The covariance's blocks over `u` and the known items, from `Sigma`.
    for a in 1:D, b in 1:D
        ia = a <= d ? a : (known[a - d] == 0 ? 0 : d + known[a - d])
        ib = b <= d ? b : (known[b - d] == 0 ? 0 : d + known[b - d])
        (ia == 0 || ib == 0) && continue
        SigmaP[a, b] = Sigma[ia, ib]
    end
    return (z0=z0, Sigma=SigmaP, pass_items=pass_items, D=D)
end

"""The effects' posterior at `z`, in the passes' coordinates, with covariance
`Sigma`, as row `t`'s updated and row `t + 1`'s predicted report; with `fold`,
the folded deviations at `post`'s modes and covariance beside it."""
function _laplace_sequential_report!(out, offset::Integer, t::Integer, T::Integer,
    Ls::Vector{Matrix{Float64}}, c, post, fold::Bool, z::Vector{Float64},
    Sigma::Matrix{Float64})
    d = length(post.u)
    if fold
        q = length(post.items)
        Sf = zeros(Float64, d + q, d + q)
        Sf[1:d, 1:d] .= Sigma
        Sf[(d + 1):(d + q), (d + 1):(d + q)] .= post.foldcov
        _laplace_sequential_effects!(out, offset, t, T, Ls[1], c.B,
            collect(Int, post.items), vcat(z, collect(Float64, post.dhat)), Sf, d, d + q)
    else
        _laplace_sequential_effects!(out, offset, t, T, Ls[1], c.B, post.pass_items, z,
            Sigma, d, post.D)
    end
    return nothing
end

"""
The seeded plug-in passes over rows `1:tt` at the passes' coordinates `z0`
(the unit's `d`, then the items `pass_items` the filter integrates), `W` of
them a pass; nothing where a pass is not finite. `reuse` is passes of the same
length to write over; `linear = false` keeps nothing for the linear predictor.
"""
function _laplace_sequential_traces(laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, ::Type{S}, c, so, full,
    tt::Integer, z0::Vector{Float64}, d::Integer, pass_items::Vector{Int}, fold::Bool;
    reuse=nothing, linear::Bool=true) where {S}
    spec = laplace.spec
    W = c.W
    B = c.B
    lv = c.lv
    D = length(z0)
    _laplace_truncate!(so, full, tt)
    traces = CTSEMKalmanTrace{S}[]
    for pass in 1:max(cld(D, W), 1)
        zd = [_laplace_sequential_seed(S, z0[a], a, (pass - 1) * W) for a in 1:D]
        ud = S[zd[a] for a in 1:d]
        x = _laplace_member_values(theta, spec, Ls, ud, laplace.units.offsets[U][1])
        for (ci, k) in enumerate(pass_items), p in axes(B, 1)
            b = B[p, k]
            iszero(b) || (x[lv.re_index[p]] += b * zd[d + ci])
        end
        trace = reuse !== nothing ? reuse[pass] : linear ?
            _kalman_want_linear!(CTSEMKalmanTrace(S, c.n, c.m, tt, 1, c.nall)) :
            CTSEMKalmanTrace(S, c.n, c.m, tt, 1, c.nall)
        trace.offset = 0
        trace.current_subject = 1
        _laplace_sequential_pass!(trace, laplace, theta, c.i, x,
            clamp(D - (pass - 1) * W, 0, W), fold ? _HYBRID_FULL : _HYBRID_OFF) ||
            return nothing
        push!(traces, trace)
    end
    return traces
end

"""The folded deviations' posterior before any row: every item, at the
prior's mean and unit variance."""
function _laplace_sequential_fold_prior(hyb::CTSEMHybrid)
    q = _hybrid_items(hyb)
    return (collect(1:q), zeros(Float64, q), Matrix{Float64}(LinearAlgebra.I, q, q))
end

"""
Row `t`'s updated values and row `t + 1`'s predicted ones, both given rows
`1:t`, from the effects' posterior given those rows: centred at `u` and the
observed hybrid items' conditional modes `dhat` (the items `items`), with
joint covariance `Sigma`, ordered `u` then `items`. `c` is
`_laplace_sequential_shared`'s, `so` the subject's record and `full` its
every row. With `fold`, the passes integrate the folded deviations
(`_HYBRID_FULL`), `Sigma` is the coordinates' alone, and `items`, `dhat` and
`foldcov` are the deviations' modes given the coordinates and their
covariance, for the effects' report. The variational fit's sequential pass
(variational.jl), which solves every prefix.
"""
function _laplace_sequential_rows!(out, laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, offset::Integer, ::Type{S},
    c, so, full, t::Integer, T::Integer, u::AbstractVector, items::AbstractVector,
    dhat::AbstractVector, Sigma::AbstractMatrix; fold::Bool=false,
    foldcov::AbstractMatrix=zeros(Float64, 0, 0)) where {S}
    co = _laplace_sequential_coordinates(c, fold, u, items, dhat, Sigma)
    post = (u=u, items=items, dhat=dhat, foldcov=foldcov, pass_items=co.pass_items,
        D=co.D)
    _laplace_sequential_report!(out, offset, t, T, Ls, c, post, fold, co.z0, co.Sigma)
    traces = _laplace_sequential_traces(laplace, U, theta, Ls, S, c, so, full,
        min(t + 1, T), co.z0, length(u), co.pass_items, fold)
    traces === nothing && return nothing
    t >= 1 && _laplace_sequential_record!(out, 2, offset + t, traces, c.W, t,
        co.Sigma, co.D)
    t + 1 <= T && _laplace_sequential_record!(out, 1, offset + t + 1, traces, c.W,
        t + 1, co.Sigma, co.D)
    t == T && _laplace_sequential_smoothed!(out, offset, traces, c.W, T, co.Sigma, co.D)
    return nothing
end

"""
Every row's smoothed values from the seeded passes over the whole record: the
plug-in smoother on each pass's trace (`_kalman_smooth!` at the passes' dual,
the transitions recorded by the sweep), the effects' uncertainty given the
whole record added as for the other rows (`_laplace_sequential_record!`). The
effects' own smoothed posterior is their updated one at the last row, which R
reads from there (`effect`, `effectcov`).
"""
function _laplace_sequential_smoothed!(out, offset::Integer, traces::Vector, W::Integer,
    T::Integer, Sigma::Matrix{Float64}, D::Integer, centre=nothing)
    for tr in traces
        _kalman_smooth!(tr, nothing, 1, T)
    end
    for r in 1:T
        _laplace_sequential_record!(out, 3, offset + r, traces, W, r, Sigma, D, centre)
    end
    return nothing
end

"""
    _laplace_sequential_filtered!(out, laplace, U, theta, Ls, offset, S)

The rows of a unit with no coordinate, from one filter pass. Every effect it
has is integrated by its member's filter (`CTSEMHybrid`), which needs a linear
Gaussian model, or it has none. At deviations `z` (one standard normal
coordinate per integrated item, mapped by `_hybrid_dev_map`) the plug-in
filter's prediction of row `r` is then `value_r + V_r z`, with a covariance
`S_r` that does not depend on `z`, and its log density is quadratic in `z`. So
one pass seeded at `z = 0` gives each row's `V_r`, `S_r`, value and score, and
the posterior of `z` given rows `1:t` is Gaussian: precision
`M_t = I + sum V_r' S_r^-1 V_r` over the observed manifests, mean
`M_t^-1 g_t`, `g_t` the summed scores. Rows are recorded at that mean, with
`J Sigma J'` added as the general path adds it; the record's marginal is
`sum value + g' M^-1 g / 2 - logdet M / 2`, and each row's log predictive
density is its difference with and without the row. The same numbers as the
general path, which filters every prefix again.
"""
function _laplace_sequential_filtered!(out, laplace::CTSEMLaplaceObjective, U::Integer,
    theta::Vector{Float64}, Ls::Vector{Matrix{Float64}}, offset::Integer,
    ::Type{S}) where {S}
    spec = laplace.spec
    i = laplace.units.members[U][1]
    so = laplace.objective.subject_objectives[i]
    # Every row is reported: the passes run on the full record, which the
    # subject the likelihood reads holds meanwhile (`_laplace_truncate!`).
    fs = laplace.objective.full_subjects[i]
    T = size(fs.data, 2)
    sp = laplace.objective.params
    hyb = sp.hybrid
    lv = spec.levels[1]
    D = _hybrid_on(hyb) ? _hybrid_items(hyb) : 0
    B = D > 0 ? _hybrid_dev_map(hyb, lv, theta) : zeros(Float64, nrandomeffects(lv), 0)
    items = collect(1:D)
    ews = _laplace_workspace!(laplace, Float64, length(theta)).ekf_ws
    n = ews.state_dim
    m = ews.manifest_dim
    W = ForwardDiff.npartials(S)
    traces = CTSEMKalmanTrace{S}[]
    own = _laplace_record(so)
    try
        _laplace_truncate!(so, _laplace_record(fs), T)
        for pass in 1:max(cld(D, W), 1)
            x = _laplace_member_values(theta, spec, Ls, S[], laplace.units.offsets[U][1])
            for c in 1:D
                zc = _laplace_sequential_seed(S, 0.0, c, (pass - 1) * W)
                for p in axes(B, 1)
                    b = B[p, c]
                    iszero(b) || (x[lv.re_index[p]] += b * zc)
                end
            end
            trace = _kalman_want_linear!(CTSEMKalmanTrace(S, n, m, T, 1, length(sp.mutables)))
            trace.offset = 0
            trace.current_subject = 1
            _laplace_sequential_pass!(trace, laplace, theta, i, x,
                clamp(D - (pass - 1) * W, 0, W)) || return nothing
            push!(traces, trace)
        end
    finally
        _laplace_set_record!(so, own)
    end
    trace = traces[1]
    # The posterior given rows 1:t, in information form: H the rows' summed
    # precisions in z, g their summed scores at zero, c their summed values.
    H = zeros(Float64, D, D)
    g = zeros(Float64, D)
    c = 0.0
    zhat = zeros(Float64, D)
    Sigma = Matrix{Float64}(LinearAlgebra.I, D, D)
    prevterm = 0.0
    V = zeros(Float64, m, D)
    SV = zeros(Float64, m, D)
    observed = zeros(Int, m)
    for t in 0:T
        if t >= 1
            lr = trace.llrow[t]
            c += ForwardDiff.value(lr)
            p = 0
            for j in 1:m
                _ctsem_observed(fs.data[j, t]) && (p += 1; observed[p] = j)
            end
            if D > 0
                @inbounds for a in 1:D
                    pass, lane = _laplace_sequential_lane(a, W)
                    g[a] += ForwardDiff.partials(traces[pass].llrow[t])[lane]
                end
                if p > 0
                    Sr = zeros(Float64, p, p)
                    @inbounds for b in 1:p, a in 1:p
                        Sr[a, b] = ForwardDiff.value(trace.ycov[1, t, observed[a], observed[b]])
                    end
                    @inbounds for a in 1:p, e in 1:D
                        pass, lane = _laplace_sequential_lane(e, W)
                        V[a, e] = ForwardDiff.partials(traces[pass].y[1, t, observed[a]])[lane]
                    end
                    F = _ctsem_cholesky(Sr, p)
                    issuccess(F) || return nothing
                    @inbounds for e in 1:D
                        ldiv!(view(SV, 1:p, e), F, view(V, 1:p, e))
                    end
                    @inbounds for f in 1:D, e in 1:D, a in 1:p
                        H[e, f] += V[a, e] * SV[a, f]
                    end
                end
                M = Matrix{Float64}(LinearAlgebra.I, D, D) .+ H
                FM = _ctsem_cholesky(M, D)
                issuccess(FM) || return nothing
                ldiv!(zhat, FM, g)
                Sigma = inv(FM)
                term = c + dot(g, zhat) / 2 - logdet(FM) / 2
            else
                term = c
            end
            out.llrow[offset + t] = term - prevterm
            prevterm = term
            _laplace_sequential_record!(out, 2, offset + t, traces, W, t, Sigma, D, zhat)
        end
        _laplace_sequential_effects!(out, offset, t, T, Ls[1], B, items, zhat, Sigma, 0, D)
        t + 1 <= T && _laplace_sequential_record!(out, 1, offset + t + 1, traces, W,
            t + 1, Sigma, D, zhat)
    end
    # The smoothed rows at the whole record's posterior, the loop's last.
    _laplace_sequential_smoothed!(out, offset, traces, W, T, Sigma, D, zhat)
    return nothing
end

"""
One seeded plug-in pass of subject `i` at the duals `x` (`nl` lanes seeded)
into `trace`, by the hand-coded forward sweep (`_tan_laplace_trace!`), the
deviations the filter integrates as `mode` asks (`_HYBRID_OFF`: none, they
ride in `x`; `_HYBRID_FULL`: a fold's, integrated). Whether it came out
finite.
"""
_laplace_sequential_pass!(trace::CTSEMKalmanTrace, laplace::CTSEMLaplaceObjective,
    theta::Vector{Float64}, i::Integer, x::Vector, nl::Integer,
    mode::Integer=_HYBRID_OFF) =
    _tan_laplace_trace!(trace, laplace, theta, Int(i), x, Int(nl), Int(mode))

"""
    _laplace_sequential_effects!(out, offset, t, T, L, B, items, z0, Sigma, d, D)

The effects' posterior given rows `1:t` on the raw scale, recorded as row `t`'s
updated value and row `t + 1`'s predicted one: each varying parameter's
deviation `A z0` and covariance `A Sigma A'`, `A` the level's loading for the
effects and `B`'s column (`_hybrid_dev_map`) for each integrated item.
"""
function _laplace_sequential_effects!(out, offset::Integer, t::Integer, T::Integer,
    L::AbstractMatrix, B::AbstractMatrix, items::Vector{Int},
    z0::Vector{Float64}, Sigma::Matrix{Float64}, d::Integer, D::Integer)
    k = size(L, 1)
    k == 0 && return out
    A = zeros(Float64, k, D)
    @inbounds for a in 1:min(d, size(L, 2)), j in 1:k
        A[j, a] = L[j, a]
    end
    for (c, item) in enumerate(items), p in axes(B, 1)
        A[p, d + c] += B[p, item]
    end
    # The engine's own products: this runs per row on every thread, where a BLAS
    # matrix product would queue on OpenBLAS's lock.
    centre = zeros(Float64, k)
    @inbounds for a in 1:D, j in 1:k
        centre[j] += A[j, a] * z0[a]
    end
    AS = zeros(Float64, k, D)
    _ctsem_mul!(AS, A, Sigma)
    spread = zeros(Float64, k, k)
    _ctsem_mulNT!(spread, AS, A)
    if t >= 1
        out.effect[2, offset + t, 1:k] .= centre
        out.effectcov[2, offset + t, 1:k, 1:k] .= spread
    end
    if t + 1 <= T
        out.effect[1, offset + t + 1, 1:k] .= centre
        out.effectcov[1, offset + t + 1, 1:k, 1:k] .= spread
    end
    return out
end

"""One row's means and covariances from the seeded passes (`W` coordinates a
pass): the filter's values at the effects' posterior means, its covariance plus
`J Sigma J'`. A pass seeded elsewhere moves its values to the means by their
first derivatives, the filter's covariance as well as its mean: `+ J centre`,
`centre` the means less the seeds (`_laplace_sequential_segment!`; zero
derivatives in the covariance where it reads no effect, as on
`_laplace_sequential_filtered!`'s linear models)."""
function _laplace_sequential_record!(out, k::Integer, row::Integer, traces::Vector,
    W::Integer, r::Integer, Sigma::Matrix{Float64}, D::Integer, centre=nothing)
    trace = traces[1]
    for (mean, cov, means, covs, parts, cparts) in (
            (trace.eta, trace.etacov, out.eta, out.etacov, [tr.eta for tr in traces],
                [tr.etacov for tr in traces]),
            (trace.y, trace.ycov, out.y, out.ycov, [tr.y for tr in traces],
                [tr.ycov for tr in traces]))
        p = size(mean, 3)
        J = zeros(Float64, p, D)
        @inbounds for a in 1:p
            e = mean[k, r, a]
            means[k, row, a] = ForwardDiff.value(e)
            for b in 1:D
                pass, lane = _laplace_sequential_lane(b, W)
                J[a, b] = ForwardDiff.partials(parts[pass][k, r, a])[lane]
            end
            if centre !== nothing
                for b in 1:D
                    means[k, row, a] += J[a, b] * centre[b]
                end
            end
        end
        JS = zeros(Float64, p, D)
        @inbounds for b in 1:D, c in 1:D
            s = Sigma[c, b]
            iszero(s) && continue
            for a in 1:p
                JS[a, b] += J[a, c] * s
            end
        end
        @inbounds for bb in 1:p, a in 1:p
            acc = ForwardDiff.value(cov[k, r, a, bb])
            for c in 1:D
                acc += JS[a, c] * J[bb, c]
            end
            if centre !== nothing
                for b in 1:D
                    pass, lane = _laplace_sequential_lane(b, W)
                    acc += ForwardDiff.partials(cparts[pass][k, r, a, bb])[lane] * centre[b]
                end
            end
            covs[k, row, a, bb] = acc
        end
    end
    _laplace_sequential_response!(out, k, row, traces, W, r, Sigma, D, centre)
    return nothing
end

"""
Each non-Gaussian observation's response-scale mean and variance, with the
effects' uncertainty added on its linear predictor, where they enter (an item
intercept affinely), and mapped as the filter maps it (`_response_moments`):
the predictor `N(eta + J centre, s2 + J Sigma J')`, `s2` the filter's own
variance. Added on the response scale instead, by the delta method above, its
slope vanishes where the map is flat -- an item at its floor, a binary item
near certainty -- so effects that could move the person off it added nothing,
and an answer off the floor read as 20 to 80 predictive sds out. Covariances
with the other items are zero, as the filter reports them
(`_kalman_store_response!`).
"""
function _laplace_sequential_response!(out, k::Integer, row::Integer, traces::Vector,
    W::Integer, r::Integer, Sigma::AbstractMatrix, D::Integer, centre)
    trace = traces[1]
    trace.linearwanted || return nothing
    p = size(trace.ylin, 3)
    J = zeros(Float64, D)
    @inbounds for a in 1:p
        mean = ForwardDiff.value(trace.ylin[k, r, a])
        isnan(mean) && continue
        for b in 1:D
            pass, lane = _laplace_sequential_lane(b, W)
            J[b] = ForwardDiff.partials(traces[pass].ylin[k, r, a])[lane]
        end
        if centre !== nothing
            for b in 1:D
                mean += J[b] * centre[b]
            end
        end
        v = ForwardDiff.value(trace.ylinvar[k, r, a])
        if centre !== nothing
            for b in 1:D
                pass, lane = _laplace_sequential_lane(b, W)
                v += ForwardDiff.partials(traces[pass].ylinvar[k, r, a])[lane] * centre[b]
            end
        end
        for b in 1:D, c in 1:D
            s = Sigma[c, b]
            iszero(s) || (v += J[c] * s * J[b])
        end
        value, variance = _response_moments(mean, v, trace.ykind[a],
            trace.yextras[k, r, a])
        for bb in 1:p
            out.ycov[k, row, a, bb] = 0.0
            out.ycov[k, row, bb, a] = 0.0
        end
        out.y[k, row, a] = value
        out.ycov[k, row, a, a] = variance
    end
    return nothing
end

export ctsem_laplace_sequential, ctsem_set_sequential_step!
