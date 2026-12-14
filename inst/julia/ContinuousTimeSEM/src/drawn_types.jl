# Values drawn at each row (ctModel's `TDrandom`): the filter workspace's
# buffers. See drawn_update.jl for what a row does with them.

const _DRAWN_BINARY = 1
const _DRAWN_NORMAL = 2

"""
A filter workspace's buffers for the values drawn at each row
(`CTSEMDrawn`). `items[v]` are the manifests with a mixture component of value
`v`, `reads[i, v]` whether a measurement cell of manifest `i` reads it
(`_ctsem_drawn_reads`), and `rows` whether any row can be run once per value
(`_drawn_row!`). `effect[v]` says the value acts on the states at each row,
through its column of TDPREDEFFECT (`_ctsem_drawn_effects`), and `tdreads[v]`
that a cell of TDPREDEFFECT reads it; such a value is drawn at every row of
the data, observed or not (`always`), except a normal one that acts on the
states and is read nowhere, which every run takes as its effect's outer
product added to the covariance (`analytic`, exact). `mark` is the TD
predictor that is not zero at a row of the data (`_drawn_here`): at a row a
function adds for a time grid it is zero, as every TD predictor is there, no
value is drawn, and the row changes nothing; `here` is whether the row in
hand is one the values are drawn at. `shifts` is whether any value acts on
the states. `held` marks the values a particle has drawn (`_drawn_particle!`),
which a row's runs leave as they are. Then a row's state: `active`, the
values it is run over,
`digits` their node counts; `pin`, the 0 or 1 a run holds each binary value
at, -1 outside a run, which is what a mixture component of the value takes as
its proportion (`_mixture_extras!`); `td`, the row's TD predictors with the
run's values in place, one column, of the type the data's are so a context
over it is the row's own type. The rest is the mixture over the runs, as
`CTSEMMixture` keeps a mixture over states: the prior, each run's log
likelihood, log weight and posterior, and `dlogw[a, j]`, the derivative of
run `j`'s log weight in the proportion of the row's value `a`.
"""
mutable struct CTSEMDrawnWork{T}
    kind::Vector{Int}
    slot::Vector{Int}
    mark::Int
    items::Vector{Vector{Int}}
    reads::Matrix{Bool}
    rows::Bool
    effect::Vector{Bool}
    tdreads::Vector{Bool}
    always::Vector{Bool}
    analytic::Vector{Bool}
    shifts::Bool
    held::Vector{Bool}
    holding::Bool
    here::Bool
    active::Vector{Int}
    nactive::Int
    digits::Vector{Int}
    pin::Vector{Int}
    td::Matrix{Float64}
    m0::Vector{T}
    P0::Matrix{T}
    lls::Vector{T}
    logw::Vector{T}
    dlogw::Matrix{T}
    means::Matrix{T}
    covs::Array{T,3}
    # The normal values' nodes and log weights, and the count they were made at.
    gz::Vector{Float64}
    glw::Vector{Float64}
    gq::Int
    # Each run's prior after its values acted on the states, which a
    # reporting trace mixes into the row's predicted state
    # (`_drawn_report_prior!`).
    pm::Matrix{T}
    pP::Array{T,3}
end

function CTSEMDrawnWork{T}(sp::EKFParameters, update_indices::AbstractVector{Int},
    td_indices::AbstractVector{Int}, n::Int, m::Int, ntd::Int) where {T}
    dr = sp.measurement.drawn
    nv = length(dr.kind)
    items = [Int[] for _ in 1:nv]
    mx = sp.measurement.mixtures
    for i in eachindex(mx), v in mx[i].source
        (1 <= v <= nv && !(i in items[v])) && push!(items[v], i)
    end
    reads = _ctsem_drawn_reads(sp, update_indices, n, m, ntd)
    effect = _ctsem_drawn_effects(sp)
    tdreads = _ctsem_drawn_tdreads(sp, td_indices, n, ntd)
    analytic = Bool[dr.kind[v] == _DRAWN_NORMAL && effect[v] && !tdreads[v] &&
        !any(view(reads, :, v)) for v in 1:nv]
    always = Bool[(effect[v] && !analytic[v]) || tdreads[v] for v in 1:nv]
    rows = any(reads) || any(x -> length(x) >= 2, items) || any(effect) || any(tdreads)
    return CTSEMDrawnWork{T}(dr.kind, dr.slot, dr.mark, items, reads, rows, effect, tdreads,
        always, analytic, any(effect), fill(false, nv), false, true, zeros(Int, nv), 0,
        zeros(Int, nv), fill(-1, nv), zeros(nv == 0 ? 0 : ntd, 1), zeros(T, rows ? n : 0),
        zeros(T, rows ? n : 0, rows ? n : 0), T[], T[], zeros(T, 0, 0), zeros(T, n, 0),
        zeros(T, n, n, 0), Float64[], Float64[], 0, zeros(T, n, 0), zeros(T, n, n, 0))
end

"""
    _ctsem_drawn_reads(sp, update_indices, n, m, ntd)

Which manifests' measurement cells read each drawn value, manifest by value:
the update group run at a probe and with each value's TD predictor moved in
turn, comparing the measurement's matrices cell by cell, as
`_ctsem_mixture_states` probes for the states they read. A group that throws
at the probe gives every manifest reading every value, so every row is run
once per value.
"""
function _ctsem_drawn_reads(sp::EKFParameters, update_indices::AbstractVector{Int},
    n::Int, m::Int, ntd::Int)
    dr = sp.measurement.drawn
    nv = length(dr.kind)
    reads = fill(false, m, nv)
    (nv == 0 || isempty(update_indices)) && return reads
    probe = collect(range(0.31, step=0.013, length=length(sp.mutables)))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    parsp = CTSEMPars(copy(probe), sp.parameter_axis)
    names = Symbol[nm for nm in (:LAMBDA, :MANIFESTMEANS, :Jy, :MANIFESTVAR, :THRESHOLDS,
            :ASYMPTOTES, :RESPONSE, :WIENER, :MIXTURE)
        if hasproperty(parsp, nm)]
    state = reshape(collect(range(0.23, step=0.011, length=n)), n, 1)
    run = function (td)
        pk = copy(probe)
        parsk = CTSEMPars(pk, sp.parameter_axis)
        ctx = CTSEMRowContext(state, parsk, td, _CTSEMProbePredictors(), 0.5, 0.25, 1, 2)
        apply_complex_transforms_at_indices!(pk, update_indices, sp.update_transforms, ctx)
        return parsk
    end
    base = collect(range(0.19, step=0.007, length=ntd))
    try
        at = run(base)
        for v in 1:nv
            moved = copy(base)
            moved[dr.slot[v]] += 0.37
            pk = run(moved)
            for nm in names
                A = getproperty(at, nm)
                Bm = getproperty(pk, nm)
                for c in CartesianIndices(A)
                    A[c] == Bm[c] && continue
                    i, j = Tuple(c)
                    if nm === :MANIFESTVAR
                        i <= m && (reads[i, v] = true)
                        j <= m && (reads[j, v] = true)
                    elseif nm === :ASYMPTOTES
                        for q in eachindex(sp.asymptoterow)
                            (sp.asymptoterow[q] == i && q <= m) && (reads[q, v] = true)
                        end
                    else
                        i <= m && (reads[i, v] = true)
                    end
                end
            end
        end
    catch
        fill!(reads, true)
    end
    return reads
end

"""
    _ctsem_drawn_effects(sp)

Which drawn values act on the states: those with a cell of their column of
TDPREDEFFECT that is not fixed at zero, read off the parameter vector at a
probe with the fixed cells at their values.
"""
function _ctsem_drawn_effects(sp::EKFParameters)
    dr = sp.measurement.drawn
    nv = length(dr.kind)
    effect = fill(false, nv)
    nv == 0 && return effect
    probe = collect(range(0.31, step=0.013, length=length(sp.mutables)))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    parsp = CTSEMPars(probe, sp.parameter_axis)
    hasproperty(parsp, :TDPREDEFFECT) || return effect
    E = parsp.TDPREDEFFECT
    for v in 1:nv, i in axes(E, 1)
        iszero(E[i, dr.slot[v]]) || (effect[v] = true)
    end
    return effect
end

"""
    _ctsem_drawn_tdreads(sp, td_indices, n, ntd)

Which drawn values a cell of TDPREDEFFECT reads: the TD group at a probe and
with each value moved in turn, as `_ctsem_drawn_reads` probes the update
group. A group that throws gives every value read.
"""
function _ctsem_drawn_tdreads(sp::EKFParameters, td_indices::AbstractVector{Int}, n::Int,
    ntd::Int)
    dr = sp.measurement.drawn
    nv = length(dr.kind)
    reads = fill(false, nv)
    (nv == 0 || isempty(td_indices)) && return reads
    probe = collect(range(0.31, step=0.013, length=length(sp.mutables)))
    map_fixed_values!(probe, sp.fixed_indices, sp.fixed_values)
    state = reshape(collect(range(0.23, step=0.011, length=n)), n, 1)
    run = function (td)
        pk = copy(probe)
        parsk = CTSEMPars(pk, sp.parameter_axis)
        ctx = CTSEMRowContext(state, parsk, td, _CTSEMProbePredictors(), 0.5, 0.25, 1, 2)
        apply_complex_transforms_at_indices!(pk, td_indices, sp.td_transforms, ctx)
        return parsk.TDPREDEFFECT
    end
    base = collect(range(0.19, step=0.007, length=ntd))
    try
        at = copy(run(base))
        for v in 1:nv
            moved = copy(base)
            moved[dr.slot[v]] += 0.37
            reads[v] = run(moved) != at
        end
    catch
        fill!(reads, true)
    end
    return reads
end

"""Whether a workspace's rows can be run once per drawn value."""
@inline _drawn_possible(ws) = ws.drawn.rows

"""Whether a trace reports each row's predicted observation (the Kalman
trace): such a row is run over every value a manifest reads, observed or not
(`_drawn_row!`)."""
@inline _drawn_reports(::Any) = false

"""
Whether a model has a drawn value with mixture components on two or more
manifests, from its specification: its rows are then run once per value
though no cell is evaluated by row.
"""
function _drawn_shared(sp::EKFParameters)
    nv = length(sp.measurement.drawn.kind)
    nv == 0 && return false
    count = zeros(Int, nv)
    for mx in sp.measurement.mixtures
        seen = 0
        for v in mx.source
            (1 <= v <= nv && v != seen) || continue
            count[v] += 1
            seen = v
        end
    end
    return any(>=(2), count)
end

"""
One row's runs over drawn values on the adjoint tape (`_ekf_drawn_update!`).
`begin_entry` is the program index of its `:drawnbegin`; run `j`'s entries are
`starts[j]:stops[j]`, none for a run the observations are impossible in.
`active` the values the row was run over; then each run's log weight, its
derivative in each of those values' proportions, its log likelihood, posterior
mean and covariance.
"""
mutable struct CTSEMDrawnRecord{T}
    begin_entry::Int
    starts::Vector{Int}
    stops::Vector{Int}
    active::Vector{Int}
    logw::Vector{T}
    lls::Vector{T}
    dlogw::Matrix{T}
    means::Matrix{T}
    covs::Array{T,3}
end

CTSEMDrawnRecord{T}() where {T} = CTSEMDrawnRecord{T}(0, Int[], Int[], Int[], T[], T[],
    zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0, 0))

"""
A run's drawn values acting on the states, on the adjoint tape
(`_drawn_shift!`): the columns of TDPREDEFFECT it took, `E` (one a value),
each value's place among the TD predictors and what multiplied its column,
`c`, the value the run held; or for a value taken in the covariance
(`analytic`) nothing, its column's outer product added.
"""
mutable struct CTSEMDrawnShiftRecord{T}
    E::Matrix{T}
    slot::Vector{Int}
    c::Vector{Float64}
    analytic::Vector{Bool}
end

CTSEMDrawnShiftRecord{T}() where {T} = CTSEMDrawnShiftRecord{T}(zeros(T, 0, 0), Int[],
    Float64[], Bool[])
