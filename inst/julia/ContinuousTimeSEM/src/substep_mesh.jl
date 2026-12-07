"""
substep_mesh.jl

Choosing how many prediction substeps each observation interval needs.

# What substepping is for

Between two observations the filter forms the discrete-time system from the
continuous one -- `exp(JAx h)`, the intercept and the process covariance -- with
`JAx`, `DRIFT` and `CINT` frozen at one state. For a linear model that is exact
at any `h`. For a state-dependent model its error grows with how much the
drift's linearisation changes across the step. Frozen where the step starts,
the single step, that is exponential Rosenbrock-Euler on the mean and the
linearised recursion on the covariance, first order in `h`; frozen at the
midpoint moments the single step over `h / 2` finds, the midpoint step that
runs wherever a Jacobian reads the state (`_ekf_midpoint_substep!`), second
order. Splitting the interval into substeps re-linearises at each one.

`maxtimestep` bounds every step by one global number, which is either wasted
work (linear elements, slow dynamics) or not enough (fast nonlinear ones), and
nothing tells the user which. This file measures the need instead.

# The estimator

After a step from `x0` to `x1` with the Jacobian `J = JAx(x0)` the step used,
re-evaluate the drift at `x1` and form the defect

    r = f(x1) - f(x0) - J (x1 - x0),      f(x) = DRIFT(x) x + CINT(x).

`r` is exactly the part of the drift's change over the step that the local
affine model did not see. It is identically zero for a linear model, so a
criterion built on it never substeps one, and it is per state, so it says which
elements are nonlinear without any per-model configuration. It costs one extra
evaluation of the predict-group transforms and no exponential.

The mean error the step commits is about `h |r| / 2`. It is compared with the
state's own predicted standard deviation `sqrt(P_predict[i,i])`: a linearisation
error far inside the uncertainty the filter already carries for that state
cannot move the likelihood. The indicator for a row is the largest such ratio
over its substeps and states, and a row is refined while its indicator exceeds
`tol`, by the factor the `h^2` scaling of the error predicts. The midpoint step
takes the defect against its own model, about the midpoint, at both ends of
the step (`_record_midpoint_defect!`): `h^3`, and a cube root.

Noise that reads a moving state (`_ctsem_noise_moves`) is frozen too: at the
start of the single step, at the midpoint mean of the midpoint step. Its error
is the covariance's, measured from the noise covariance `Q` at the ends of the
step (and the midpoint): `h |Q(x1) - Q(x0)| / 2` for the single step, the
midpoint rule's error for the midpoint step. It enters the same indicator as
the relative error it puts on the state's predicted standard deviation, half
the error in `P_predict[i,i]` over it.

# Frozen, not adaptive

The count per row is decided by `ctsem_auto_substeps` and then held fixed: it is
data on the objective (`_ctsem_substeps`), so the likelihood stays smooth in the
parameters, the tape has a stable shape, and every consumer -- gradient, Hessian,
state-explicit dimension, generation -- integrates the same way. The R side
decides the mesh from the starting values, fits, decides again at the optimum
and refits once if the mesh moved. `maxtimestep` remains a floor on the count.
"""

export ctsem_auto_substeps, ctsem_relin_plan

"""Default tolerance for the substep indicator; see `ctsem_auto_substeps`."""
# 0.01 from review/INTEGRATOR-substeps: on a simulated process with a
# state-dependent drift, one step per interval cost 5 to 64 log-likelihood
# units and biased estimates by 2 to 5 standard errors; 0.01 brought that
# to about 0.1 to 0.25 units and 0.2 standard errors at two to three substeps
# per interval on average, and 0.003 halved it again at roughly double the cost.
const _CTSEM_SUBSTEP_TOL = Ref(0.01)

"""
    CTSEMSubstepRecorder(T, nrows, n, npredict)

Per-subject storage for the defect estimator: the row indicators, the state the
step started from, the two drift evaluations, and the predict-group parameter
cells saved while the group is re-evaluated at the new state.
"""
mutable struct CTSEMSubstepRecorder{T}
    indicator::Vector{T}
    x0::Vector{T}
    f0::Vector{T}
    f1::Vector{T}
    saved::Vector{T}
    # A midpoint step's model at the midpoint, and its defect at the start
    # (`_record_midpoint_defect!`).
    fh::Vector{T}
    r0::Vector{T}
    # The noise covariance at the step's start, its midpoint and its end, where
    # a cell of DIFFUSION is evaluated per row (`_ctsem_noise_defect`).
    Q0::Matrix{T}
    Qh::Matrix{T}
    Q1::Matrix{T}
end

CTSEMSubstepRecorder(::Type{T}, nrows::Int, n::Int, npredict::Int) where {T} =
    CTSEMSubstepRecorder{T}(zeros(T, nrows), zeros(T, n), zeros(T, n), zeros(T, n),
        zeros(T, npredict), zeros(T, n), zeros(T, n), zeros(T, n, n), zeros(T, n, n),
        zeros(T, n, n))

# The noise covariance from DIFFUSION's cells as they stand, into `Q`. Built in
# the workspace's own buffer, which every prediction step builds again before
# it reads it; a recording pass keeps no trace that could read it in between.
function _ctsem_noise_cov!(Q, ws, pars)
    ContinuousTimeSEM.sdcovsqrt2cov!(ws.bufferQ, pars.DIFFUSION,
        _ctsem_diffusion_code(ws.sp), ws.state_dim)
    copyto!(Q, ws.bufferQ.out)
    return Q
end

"""
    _ctsem_noise_defect(rec, ws, pars, h, midpoint)

The largest relative error over the states that freezing the noise puts on a
step's predicted standard deviations, half the error in each `P_predict[i,i]`
over it. The single step takes the noise covariance where it starts,
`Q0`, and errs in `P` by about `h (Q1 - Q0) / 2`. The midpoint step takes it at
the midpoint, `Qh`, and errs by the midpoint rule's error, from the curvature
of `Q` along the step and the weight `exp(J (h - s))` the propagation puts on
its slope: `h / 6 (Q0 - 2 Qh + Q1) - h^2 / 12 (J dQ + dQ J')`, `dQ = Q1 - Q0`,
both terms taken by size.
"""
function _ctsem_noise_defect(rec::CTSEMSubstepRecorder{T}, ws, pars, h,
    midpoint::Bool) where {T}
    P = ws.P_predict.data
    n = length(rec.x0)
    Q0, Qh, Q1 = rec.Q0, rec.Qh, rec.Q1
    worst = zero(T)
    if midpoint
        JAx = pars.JAx
        @inbounds for i in 1:n
            slope = zero(T)
            for j in 1:n
                slope += JAx[i, j] * (Q1[j, i] - Q0[j, i])
            end
            err = h / 6 * (abs(Q0[i, i] - 2 * Qh[i, i] + Q1[i, i]) + h * abs(slope))
            worst = max(worst, err / (2 * (max(P[i, i], zero(T)) + T(1e-12))))
        end
    else
        @inbounds for i in 1:n
            err = h * abs(Q1[i, i] - Q0[i, i]) / 2
            worst = max(worst, err / (2 * (max(P[i, i], zero(T)) + T(1e-12))))
        end
    end
    return worst
end

@inline _begin_substep!(::Nothing, ws) = nothing
@inline _record_substep_defect!(::Nothing, ws, pars, sp, all_params, h, t, ctx) = nothing
@inline _begin_midpoint!(::Nothing, ws, pars) = nothing
@inline _record_midpoint_defect!(::Nothing, ws, pars, sp, all_params, h, t, ctx) = nothing

@inline function _begin_substep!(rec::CTSEMSubstepRecorder, ws)
    copyto!(rec.x0, ws.state)
    return nothing
end

"""`f .= DRIFT x + CINT` over the first `n` states, with the matrices as they stand."""
@inline function _ctsem_affine_field!(f, pars, x, n::Int)
    DRIFT = pars.DRIFT
    CINT = pars.CINT
    @inbounds for i in 1:n
        acc = CINT[i]
        for j in 1:n
            acc += DRIFT[i, j] * x[j]
        end
        f[i] = acc
    end
    return f
end

function _record_substep_defect!(rec::CTSEMSubstepRecorder{T}, ws, pars, sp, all_params,
    h, t::Int, ctx) where {T}
    x0 = rec.x0
    x1 = ws.state
    n = length(x0)
    idx = ws.predict_param_indices
    # The cells are restored at the end, so nothing downstream -- the TD and
    # measurement groups, or a trace -- can tell this ran.
    @inbounds for (k, i) in enumerate(idx)
        rec.saved[k] = all_params[i]
    end
    noise = !ws.diffusion_static
    noise && _ctsem_noise_cov!(rec.Q0, ws, pars)
    # The drift at the start state, with the matrices the step used: for a
    # moment-matched step (`_ekf_moment_cells!`) the cubature's averages and
    # its mean correction, the moment field `E f(x)` at the incoming moments.
    _ctsem_affine_field!(rec.f0, pars, x0, n)
    moment = ws.moment_now[]
    if moment
        @inbounds for i in 1:n
            rec.f0[i] += ws.moment_c[i]
        end
    end
    # Re-materialise the predict group at the new state. `ctx.state` is
    # `ws.state` itself, which the step has just moved, so the same context
    # evaluates the transforms at `x1`. For a moment-matched step, the moment
    # field there, at the predicted moments: what the step's affine model
    # missed includes the covariance's change, which the mean path alone does
    # not see.
    apply_complex_transforms_at_indices!(all_params, idx, sp.predict_transforms, ctx)
    if moment && _ekf_moment_cells!(ws, pars, sp, all_params, ctx, nothing,
            ws.P_predict.data)
        _ctsem_affine_field!(rec.f1, pars, x1, n)
        @inbounds for i in 1:n
            rec.f1[i] += ws.moment_c[i]
        end
    else
        _ctsem_affine_field!(rec.f1, pars, x1, n)
    end
    noise && _ctsem_noise_cov!(rec.Q1, ws, pars)
    @inbounds for (k, i) in enumerate(idx)
        all_params[i] = rec.saved[k]
    end
    # Defect against the step's own affine model (JAx is restored above).
    P = ws.P_predict.data
    worst = zero(T)
    JAx = pars.JAx
    @inbounds for i in 1:n
        r = rec.f1[i] - rec.f0[i]
        for j in 1:n
            r -= JAx[i, j] * (x1[j] - x0[j])
        end
        err = abs(r) * h / 2
        scale = sqrt(max(P[i, i], zero(T)) + T(1e-12))
        worst = max(worst, err / scale)
    end
    noise && (worst = max(worst, _ctsem_noise_defect(rec, ws, pars, h, false)))
    rec.indicator[t] = max(rec.indicator[t], worst)
    return nothing
end

"""
At a midpoint step's start (`_ekf_midpoint_substep!`), after the first stage's
cells and moments: the start state and the moment field there.
"""
function _begin_midpoint!(rec::CTSEMSubstepRecorder, ws, pars)
    n = length(rec.x0)
    @inbounds for i in 1:n
        rec.x0[i] = ws.state[i]
    end
    _ctsem_affine_field!(rec.f0, pars, rec.x0, n)
    if ws.moment_now[]
        @inbounds for i in 1:n
            rec.f0[i] += ws.moment_c[i]
        end
    end
    ws.diffusion_static || _ctsem_noise_cov!(rec.Q0, ws, pars)
    return nothing
end

"""
The defect of a midpoint step (`_ekf_midpoint_substep!`), on the same scale as
the single step's (`_record_substep_defect!`). The step's model is
`f_h + J_h (x - m_h)`, taken about the midpoint moments, and its defect
`r(t) = f(x(t)) - f_h - J_h (x(t) - m_h)` is near zero at the midpoint and
quadratic about it, so the mean's error over the substep, its integral, is
about `h (r0 + r1) / 6` from the defects at the two ends; taken as
`h (|r0| + |r1|) / 6`, which a defect odd about the middle -- a midpoint the
first stage put off -- does not cancel. Third order in `h` where the single
step's is second, so a row's count grows by the cube root of its excess
(`_ctsem_subject_mesh`). Called with the cells and moments of the second stage
in place and the step taken, it evaluates the group and the moments at the
end, as the single step's does, and puts the cells back.
"""
function _record_midpoint_defect!(rec::CTSEMSubstepRecorder{T}, ws, pars, sp, all_params,
    h, t::Int, ctx) where {T}
    x0 = rec.x0
    x1 = ws.state
    mh = ws.mid_mh
    n = length(x0)
    idx = ws.predict_param_indices
    @inbounds for (k, i) in enumerate(idx)
        rec.saved[k] = all_params[i]
    end
    noise = !ws.diffusion_static
    noise && _ctsem_noise_cov!(rec.Qh, ws, pars)
    # The midpoint's model, its defect at the start, and its value at the end
    # (into `fh`, which is not read again).
    _ctsem_affine_field!(rec.fh, pars, mh, n)
    if ws.moment_now[]
        @inbounds for i in 1:n
            rec.fh[i] += ws.moment_c[i]
        end
    end
    JAx = pars.JAx
    @inbounds for i in 1:n
        r0 = rec.f0[i] - rec.fh[i]
        m1 = rec.fh[i]
        for j in 1:n
            r0 -= JAx[i, j] * (x0[j] - mh[j])
            m1 += JAx[i, j] * (x1[j] - mh[j])
        end
        rec.r0[i] = r0
        rec.fh[i] = m1
    end
    apply_complex_transforms_at_indices!(all_params, idx, sp.predict_transforms, ctx)
    if ws.moment_now[] && _ekf_moment_cells!(ws, pars, sp, all_params, ctx, nothing,
            ws.P_predict.data)
        _ctsem_affine_field!(rec.f1, pars, x1, n)
        @inbounds for i in 1:n
            rec.f1[i] += ws.moment_c[i]
        end
    else
        _ctsem_affine_field!(rec.f1, pars, x1, n)
    end
    noise && _ctsem_noise_cov!(rec.Q1, ws, pars)
    @inbounds for (k, i) in enumerate(idx)
        all_params[i] = rec.saved[k]
    end
    P = ws.P_predict.data
    worst = zero(T)
    @inbounds for i in 1:n
        err = (abs(rec.r0[i]) + abs(rec.f1[i] - rec.fh[i])) * h / 6
        scale = sqrt(max(P[i, i], zero(T)) + T(1e-12))
        worst = max(worst, err / scale)
    end
    noise && (worst = max(worst, _ctsem_noise_defect(rec, ws, pars, h, true)))
    rec.indicator[t] = max(rec.indicator[t], worst)
    return nothing
end

"""
The power of the substep length a row's indicator scales by: 2 for the single
exponential step, 3 for the midpoint step (`_ekf_midpoint_substep!`).
"""
_ctsem_indicator_power(ws) = (ws.midpoint && _CTSEM_MIDPOINT[] && ws.continuous_time) ?
    3 : 2

"""
    ctsem_auto_substeps(objective, values; tol, max_substeps, passes, floor_rule)

Choose a substep mesh for every row of `objective`'s data at the parameter
values `values`: one raw parameter vector used for every subject, or a matrix
whose row `i` is subject `i`'s own. A row is what the filter is handed, so
TI-predictor effects go on top of it exactly as they do in a fit. The matrix
form is how a Laplace objective measures each subject at its random-effect
modes; that method is in laplace.jl.

Returns a NamedTuple: `mesh`, one `Int` per row in the order of the data (entry
1 of each subject is unused); `intervals`, the number of observation intervals;
`refined`, how many of them got more than the floor; `max_substeps`; `total`,
the sum over intervals; `passes`, how many filter passes it took; `finite`,
false if the likelihood was not finite at `values`, in which case `mesh` is the
floor and nothing was measured; and `stopped`, how many subjects' refinement
stopped at a coarser mesh because the filter was not finite on a finer one,
which at a fit's start says the dynamics blow up near the starting values.

`tol` is the largest acceptable indicator (see the file header); `max_substeps`
caps a row; `floor_rule` is the `maxtimestep` rule whose counts the mesh never
goes below, `Inf` for one step. A model with no state-dependent predict-group
transform has a defect of exactly zero everywhere and returns the floor without
running the filter.

`fallback`, a full mesh (one entry per row), is where a subject restarts when
the filter is not finite at the floor. Every pass begins from the floor so the
mesh can coarsen between calls, but at the optimum of a stiff model the
one-step filter may not be finite at all -- seen on a cubic-damping process at
dt = 2.5, where the re-mesh came back empty and the fit was lost to one step --
and the mesh the fit was found with is then the right place to start.

Each pass runs the primal filter once per subject with a recorder attached, so
the whole thing costs a few likelihood evaluations. The mesh is not installed
into `objective`; the caller passes it back as the `max_timestep` argument of
`ctsem_objective`, which is how it also reaches everything built from the same
specification later.
"""
function ctsem_auto_substeps(objective::CTSEMObjective, values::AbstractVecOrMat;
    tol::Real=_CTSEM_SUBSTEP_TOL[], max_substeps::Integer=64, passes::Integer=4,
    floor_rule::Real=Inf, fallback=nothing)
    tol > 0 || throw(ArgumentError("tol must be positive"))
    max_substeps >= 1 || throw(ArgumentError("max_substeps must be at least 1"))
    floor_rule > 0 || throw(ArgumentError("floor_rule must be positive"))
    subjects = objective.full_subjects
    persubject = values isa AbstractMatrix
    persubject && size(values, 1) != length(subjects) && throw(DimensionMismatch(
        "one row of parameters per subject is required"))
    x = persubject ? Vector{Float64}(undef, size(values, 2)) : Vector{Float64}(values)
    meshes = Vector{Vector{Int}}(undef, length(subjects))
    finite = true
    used = 0
    offset = 0
    stopped = 0
    for (i, sub) in enumerate(subjects)
        persubject && copyto!(x, view(values, i, :))
        nrows = length(sub.timesteps)
        fb = fallback === nothing ? nothing :
            Int[Int(fallback[offset + t]) for t in 1:nrows]
        offset += nrows
        mesh, ok, np, st = _ctsem_subject_mesh(sub, x, Float64(tol), Int(max_substeps),
            Int(passes), Float64(floor_rule), fb)
        meshes[i] = mesh
        finite &= ok
        used = max(used, np)
        stopped += st
    end
    mesh = isempty(meshes) ? Int[] : reduce(vcat, meshes)
    counts = Int[]
    for m in meshes
        append!(counts, view(m, 2:length(m)))
    end
    floors = Int[]
    for sub in subjects
        ts = sub.timesteps
        for t in 2:length(ts)
            push!(floors, _ctsem_substeps(ts[t] - ts[t - 1], Float64(floor_rule), t))
        end
    end
    refined = count(k -> counts[k] > floors[k], eachindex(counts))
    return (mesh=mesh, intervals=length(counts), refined=refined,
        max_substeps=isempty(counts) ? 0 : maximum(counts), total=sum(counts),
        passes=used, finite=finite, stopped=stopped, subjects=length(subjects))
end

function _ctsem_subject_mesh(sub, x::Vector{Float64}, tol::Float64, cap::Int, passes::Int,
    floor_rule::Float64, fallback::Union{Nothing,Vector{Int}}=nothing)
    ts = sub.timesteps
    nrows = length(ts)
    mesh = ones(Int, nrows)
    @inbounds for t in 2:nrows
        mesh[t] = min(cap, _ctsem_substeps(ts[t] - ts[t - 1], floor_rule, t))
    end
    ws = _get_or_init_objective_workspace!(sub, Float64)
    # No predict-group transform: the drift is the same matrix at every state,
    # the defect is identically zero, and the floor is the answer.
    isempty(ws.predict_param_indices) && return (mesh, true, 0, false)
    tipred_vec = _ctsem_tipred_vector(sub.tipreds, x)
    rec = CTSEMSubstepRecorder(Float64, nrows, ws.state_dim,
        length(ws.predict_param_indices))
    used = 0
    restarted = false
    pass = 0
    # The last mesh whose filter was finite here.
    finite_mesh = Int[]
    while pass < passes
        pass += 1
        fill!(rec.indicator, 0.0)
        ll = _extended_kalman_filter_continuous!(ws, x, sub.data, ts, sub.params,
            sub.tdpreds, tipred_vec, sub.subject, mesh, nothing, nothing, rec, sub.relin)
        used = pass
        if !isfinite(ll)
            # Finite on a coarser mesh and not on this one: where the moments
            # blow up within an interval, finer steps follow them to it, as the
            # midpoint step does sooner than the single one. The refinement
            # stops at the coarser mesh, and the levels choose the mesh again
            # where the fit goes (`.ctJuliaOptimiseFit()`). Giving the mesh up
            # instead put every subject on one step an interval for the fit.
            if !isempty(finite_mesh)
                copyto!(mesh, finite_mesh)
                return (mesh, true, used, true)
            end
            # Not finite at this mesh. Once, restart from the mesh the caller
            # was already using; a second failure is reported as such.
            (restarted || fallback === nothing) && return (mesh, false, used, false)
            restarted = true
            copyto!(mesh, fallback)
            @inbounds for t in 2:nrows
                mesh[t] = min(cap, max(mesh[t], _ctsem_substeps(ts[t] - ts[t - 1], floor_rule, t)))
            end
            pass = 0
            continue
        end
        finite_mesh = copy(mesh)
        changed = false
        power = _ctsem_indicator_power(ws)
        @inbounds for t in 2:nrows
            indicator = rec.indicator[t]
            if !(indicator <= tol) && mesh[t] < cap
                # The error scales as h^2 (h^3 for the midpoint step), so the
                # count wanted is the current one times sqrt(indicator / tol)
                # (its cube root); at least a doubling, so a row that
                # is only just over the line does not creep up one step per pass.
                # Bounded in floating point before it becomes an integer: a row
                # whose state has run away reports an indicator of 1e40 or NaN,
                # and the answer to that is the cap, not an InexactError.
                wanted = mesh[t] * (indicator / tol)^(1 / power)
                mesh[t] = (isfinite(wanted) && wanted < cap) ? max(2 * mesh[t], ceil(Int, wanted)) : cap
                mesh[t] = min(cap, mesh[t])
                changed = true
            end
        end
        changed || break
    end
    return (mesh, true, used, false)
end

# Whether any row of `objective` iterates its measurement update, so that a
# plan is learnt at all, and whether any subject's mesh is measured rather
# than the floor (`_ctsem_subject_mesh`). Neither depends on the values a
# subject is filtered at, so a caller that would work to find those values --
# the Laplace route, a mode for every unit -- asks first.
function _ctsem_relin_planned(objective::CTSEMObjective)
    subjects = objective.full_subjects
    (isempty(subjects) || !_CTSEM_RELINEARISE[]) && return false
    return _get_or_init_objective_workspace!(first(subjects), Float64).relinearise
end

_ctsem_mesh_measured(objective::CTSEMObjective) = any(sub ->
    !isempty(_get_or_init_objective_workspace!(sub, Float64).predict_param_indices),
    objective.full_subjects)

"""
    ctsem_relin_plan(objective, values)

Each row's count of steps for the iterated measurement update
(`_ekf_iterated_rows!`), learnt at `values` -- one parameter vector, or one row
a subject -- as the substep mesh is: R learns it at a fit's start, fits, learns
it again at the optimum and refits once if it moved, and every objective built
from the specification then takes exactly those steps a row. A frozen count is
a fixed computation, so the objective is smooth however few the steps; a
tolerance on the step makes the count jump as the parameters move, which was
why the update iterated to 1e-9 and cost three to four times the EKF's
gradient. A row's count is the fewest steps whose iterate is within
`_CTSEM_RELIN_PLAN_TOL` prior sds of its mode: a third to a fifth of the steps
to 1e-9 on the scalar prototype, within 1e-3 nats a subject of the converged
likelihood at the plan's own values.

-1 for a row whose steps had to be halved, or whose subject's filter is not
finite at `values`: it iterates to its mode under the plan. `nothing` where no
row iterates -- a linear measurement, or the iteration switched off
(`ctsem_set_relinearise!`) -- which is the same as no plan; not an empty
vector, which JuliaConnectoR cannot carry back to R.
"""
function ctsem_relin_plan(objective::CTSEMObjective, values::AbstractVecOrMat)
    _ctsem_relin_planned(objective) || return nothing
    subjects = objective.full_subjects
    persubject = values isa AbstractMatrix
    persubject && size(values, 1) != length(subjects) && throw(DimensionMismatch(
        "one row of parameters per subject is required"))
    x = persubject ? Vector{Float64}(undef, size(values, 2)) : Vector{Float64}(values)
    plan = Int[]
    for (i, sub) in enumerate(subjects)
        persubject && copyto!(x, view(values, i, :))
        learn = zeros(Int, length(sub.timesteps))
        ws = _get_or_init_objective_workspace!(sub, Float64)
        ll = _extended_kalman_filter_continuous!(ws, x, sub.data, sub.timesteps,
            sub.params, sub.tdpreds, _ctsem_tipred_vector(sub.tipreds, x), sub.subject,
            sub.max_timestep, nothing, nothing, nothing, _CTSEM_NO_RELIN, learn)
        isfinite(ll) || fill!(learn, -1)
        append!(plan, learn)
    end
    return plan
end
