# Evaluating an objective at many points at once.
#
# Tempered SMC moves its particles, DAIS and the full and coreset batches
# (`_ctsem_batch_mode`) evaluate their draws, each point independent of the
# others, and each spends nearly all its time there. One layout serves them
# all (`_each_point!`):
#
#   * On an objective that is a sum over units (`_ctsem_unit_sum`) the points
#     go to the pool (`_laplace_parallel`), each worker task holding one copy
#     of the objective as that sum (`_laplace_draw_copy`: its own per-unit
#     state, everything else shared), and the pool's nesting bounds the
#     workers alive by the `cores` ceiling whether a point's evaluation asks
#     for helpers over its units or not. On the marginal route the copy is of
#     its view, a unit a subject. Before the view, a marginal objective's
#     points ran one after another, each split over the pool, so a coreset of
#     a dozen subjects left most of the pool waiting.
#   * On a filter objective whose subjects are fewer than the pool -- a time
#     series is one -- the units cannot fill it, so the points are spread over
#     deep copies of the objective, one a worker, each task running its share
#     with the chunk ceiling held at one so that the copies together stay
#     within the ceiling.
#   * On the joint density, which several tasks may evaluate at once on one
#     objective (NUTS's chains through the map do), the points go to the pool on
#     that objective itself, each worker task with scratch of its own
#     (`:shared`, tempered SMC's joint target).
#   * Otherwise, one after another on the shared objective.
#
# Each task's copy and scratch are built inside a function of its own
# (`_points_share`): built inline in a spawned block, names the enclosing
# function also used were rebound, and every task wrote one shared NUTS
# workspace (CLAUDE.md, "Julia threads").

"""
    _points_mode(objective, parallel)

How a set of points is evaluated: `:serial`, one after another on the shared
objective; `:pool`, over the pool on copies of the objective as a sum over
units (`_ctsem_unit_sum`); `:copies`, over deep copies of a filter objective
whose subjects are fewer than the pool. The pool's width is the `cores`
ceiling capped by the threads there are. A marginal objective whose points
take a gradient other than the adjoint (`gradient_method`, the caller's) stays
off the pool, whose view takes the adjoint whatever it is asked.
"""
function _points_mode(objective, parallel::Bool; gradient_method=:adjoint)
    (parallel && Threads.nthreads() > 1 && _laplace_pool_width() > 1) || return :serial
    objective isa CTSEMLaplaceObjective && return :pool
    if objective isa CTSEMObjective
        length(objective.subject_objectives) < _laplace_pool_width() && return :copies
        return Symbol(gradient_method) === :adjoint ? :pool : :serial
    end
    return :serial
end

"""A copy of `laplace` for one worker's points, with its own state for the
units it will solve, the coreset's or all (`_laplace_draw_copy`)."""
_points_laplace_copy(laplace::CTSEMLaplaceObjective, coreset) = _laplace_draw_copy(laplace,
    coreset === nothing ? eachindex(laplace.modes) : coreset.units)

"""
The pool's side of an objective (`_each_point!`'s `:pool`): `_points_units`,
what each worker holds a copy of, the objective as a sum over units by
default; `_points_pool`, the Laplace objective whose pool runs the points;
`_points_copy`, one worker's copy. A variational objective's are itself, its
Laplace objective and `_vf_draw_copy` (variational_readers.jl).
"""
_points_units(objective) = _ctsem_units_of(objective)
_points_pool(laplace::CTSEMLaplaceObjective) = laplace
_points_copy(laplace::CTSEMLaplaceObjective, coreset) = _points_laplace_copy(laplace, coreset)

"""No scratch: a point that needs none beside its objective."""
_points_no_scratch() = nothing

"""
    _each_point!(f, objective, n, mode; coreset=nothing, scratch=_points_no_scratch)

`f(i, objective_i, scratch_i)` for every point `i` in `1:n`, with the
objective it may evaluate and scratch of its own (`scratch()` builds one per
task). `mode` is `_points_mode`'s or `_ctsem_batch_mode`'s. On the pool a
worker's copy, of the objective as a sum over units (`_points_units`),
solves the coreset's units, or all where `coreset` is `nothing`; on the
marginal route `objective_i` is that view, which evaluates what the objective
does. Under `:shared` it is `objective` itself, on the pool. `f` writes only
into its point's own columns and slots.
"""
function _each_point!(f, objective, n::Int, mode::Symbol; coreset=nothing,
    scratch=_points_no_scratch)
    if mode == :pool
        _each_point_pool!(f, _points_units(objective), n, coreset, scratch)
        return nothing
    end
    if mode == :shared
        _each_point_shared!(f, objective, n, scratch)
        return nothing
    end
    if mode == :copies
        ncopies = min(_laplace_pool_width(), n)
        ceiling = _CTSEM_MAX_CHUNKS[]
        _CTSEM_MAX_CHUNKS[] = 1
        try
            tasks = [Threads.@spawn(_points_share(f, objective, c, ncopies, n, scratch))
                for c in 1:ncopies]
            foreach(wait, tasks)
        finally
            _CTSEM_MAX_CHUNKS[] = ceiling
        end
        return nothing
    end
    _points_share(f, objective, 1, 1, n, scratch; copy=false)
    return nothing
end

const _POINTS_KEY = :ctsem_point_scratch

"""
`_each_point!`'s `:shared`: the points over the pool on the one objective, no
copy, each worker task with scratch of its own. For a density several tasks
may evaluate at once, as the joint density is (NUTS's chains through the map run
so); tempered SMC on the joint target (`_smc_mode`).
"""
function _each_point_shared!(f, laplace::CTSEMLaplaceObjective, n::Int, scratch)
    try
        _laplace_parallel(i -> _points_shared_item(f, laplace, scratch, i), laplace, 1:n)
    finally
        delete!(task_local_storage(), _POINTS_KEY)
    end
    return nothing
end

"""Point `i` on the shared objective with this task's scratch, built the first
time the task runs a point; a function of its own, as `_points_pool_item` is."""
function _points_shared_item(f, laplace, scratch, i::Int)
    _ctsem_interrupt_check()
    st = task_local_storage()
    mine = get(st, _POINTS_KEY, nothing)
    if mine === nothing
        mine = scratch()
        st[_POINTS_KEY] = mine
    end
    f(i, laplace, mine)
    return true
end

"""`_each_point!`'s pool, on `units`, the objective as a sum over units."""
function _each_point_pool!(f, units, n::Int, coreset, scratch)
    try
        _laplace_parallel(i -> _points_pool_item(f, units, coreset, scratch, i),
            _points_pool(units), 1:n)
    finally
        # The calling task runs points too, and its storage outlives the
        # region: drop its copy rather than hold it for the session.
        delete!(task_local_storage(), _POINTS_KEY)
    end
    return nothing
end

"""
    _points_pool_item(f, objective, coreset, scratch, i)

Point `i` on the pool: on this worker task's copy of the objective and its
scratch, built the first time the task runs a point and kept in its storage
for the rest of the region. A function of its own, not the region's closure:
written inline, its locals were the enclosing function's, and the tasks
shared one (CLAUDE.md, "Julia threads").
"""
function _points_pool_item(f, objective, coreset, scratch, i::Int)
    _ctsem_interrupt_check()
    st = task_local_storage()
    mine = get(st, _POINTS_KEY, nothing)
    if mine === nothing
        mine = (obj=_points_copy(objective, coreset), scratch=scratch())
        st[_POINTS_KEY] = mine
    end
    f(i, mine.obj, mine.scratch)
    return true
end

"""
    _points_share(f, objective, first, stride, n, scratch; copy)

`f(i, objective_i, scratch_i)` for points `first:stride:n` in turn, on a deep
copy of `objective` (or the objective itself with `copy = false`) and scratch
that belongs to this call alone.
"""
function _points_share(f, objective, first::Int, stride::Int, n::Int, scratch;
    copy::Bool=true)
    obj = copy ? deepcopy(objective) : objective
    own = scratch()
    for i in first:stride:n
        _ctsem_interrupt_check()
        f(i, obj, own)
    end
    return nothing
end
