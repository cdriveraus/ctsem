# The mixture measurement update: its workspace buffers and tape record.
#
# A measurement cell other than a mean -- MANIFESTVAR, THRESHOLDS, ASYMPTOTES,
# WIENER -- that reads a latent state is otherwise evaluated at the predicted
# state, so the row never updates that state through it (the plug-in update).
# Here a row whose observed items have such a cell is integrated over the
# states those cells read: Gauss-Hermite nodes over them from the predicted
# moments, the other states at their regression on them, the row's ordinary
# update at each node, and the posterior the nodes' mixture, collapsed to its
# mean and covariance (`_ekf_mixture_update!`, mixture_update.jl). The node
# count per state is the specification's (`EKFParameters.measurement`); one
# node is the plug-in update.

"""
A filter workspace's mixture buffers. `S` the states a non-mean measurement
cell reads and `items` the manifest variables with such a cell
(`_ctsem_mixture_states`); then a row's prior, its factor columns over `S` and
conditional covariance, and each component's log likelihood, log weight,
posterior mean and covariance.
"""
mutable struct CTSEMMixture{T}
    S::Vector{Int}
    items::Vector{Bool}
    m0::Vector{T}
    P0::Matrix{T}
    Pc::Matrix{T}
    B::Matrix{T}
    lls::Vector{T}
    logw::Vector{T}
    means::Matrix{T}
    covs::Array{T,3}
end

CTSEMMixture{T}(S::Vector{Int}, items::Vector{Bool}, n::Int) where {T} =
    CTSEMMixture{T}(S, items, zeros(T, n), zeros(T, n, n), zeros(T, n, n),
        zeros(T, n, length(S)), T[], T[], zeros(T, n, 0), zeros(T, n, n, 0))

"""Whether a workspace's rows can take the mixture update: a state read by a
non-mean measurement cell, and more than one node a state."""
@inline _mixture_possible(ws) = !isempty(ws.mix.S) && ws.sp.measurement.nodes > 1

"""
One row's mixture on the adjoint tape. `begin_entry` is the program index of
its `:mixbegin`; component `j`'s entries are `starts[j]:stops[j]`. `z` the
components' standard normal coordinates over `S`, `B` the factor columns, then
each component's log weight, log likelihood, posterior mean and covariance.
"""
mutable struct CTSEMMixtureRecord{T}
    begin_entry::Int
    starts::Vector{Int}
    stops::Vector{Int}
    S::Vector{Int}
    z::Matrix{Float64}
    B::Matrix{T}
    logw::Vector{T}
    lls::Vector{T}
    means::Matrix{T}
    covs::Array{T,3}
end

CTSEMMixtureRecord{T}() where {T} = CTSEMMixtureRecord{T}(0, Int[], Int[], Int[],
    zeros(0, 0), zeros(T, 0, 0), T[], T[], zeros(T, 0, 0), zeros(T, 0, 0, 0))

"""
    _ctsem_mixture_states(sp, update_indices, n, m)

The states a non-mean measurement cell reads, and the manifest variables with
such a cell: the update group run in order at a probe state and with each
state moved in turn, comparing MANIFESTVAR, THRESHOLDS, ASYMPTOTES and WIENER
cell by cell, as `_ctsem_moment_classes` probes the predict group. A group that
throws at the probe gives none, and the plug-in update.
"""
function _ctsem_mixture_states(sp::EKFParameters, update_indices::AbstractVector{Int},
    n::Int, m::Int)
    items = fill(false, m)
    isempty(update_indices) && return (Int[], items)
    probe = collect(range(0.31, step=0.013, length=length(sp.mutables)))
    parsp = CTSEMPars(copy(probe), sp.parameter_axis)
    names = Symbol[nm for nm in (:MANIFESTVAR, :THRESHOLDS, :ASYMPTOTES, :WIENER)
        if hasproperty(parsp, nm)]
    isempty(names) && return (Int[], items)
    ntd = hasproperty(parsp, :TDPREDEFFECT) ? size(parsp.TDPREDEFFECT, 2) : 0
    run = function (state)
        pk = copy(probe)
        parsk = CTSEMPars(pk, sp.parameter_axis)
        tdpreds = collect(range(0.19, step=0.007, length=ntd))
        ctx = CTSEMRowContext(state, parsk, tdpreds, _CTSEMProbePredictors(), 0.5, 0.25,
            1, 2)
        apply_complex_transforms_at_indices!(pk, update_indices, sp.update_transforms, ctx)
        return parsk
    end
    base = reshape(collect(range(0.23, step=0.011, length=n)), n, 1)
    S = Int[]
    try
        at = run(base)
        for k in 1:n
            moved = copy(base)
            moved[k, 1] += 0.37
            pk = run(moved)
            reads = false
            for nm in names
                A = getproperty(at, nm)
                Bm = getproperty(pk, nm)
                for c in CartesianIndices(A)
                    A[c] == Bm[c] && continue
                    reads = true
                    i, j = Tuple(c)
                    if nm === :MANIFESTVAR
                        i <= m && (items[i] = true)
                        j <= m && (items[j] = true)
                    elseif nm === :ASYMPTOTES
                        for q in eachindex(sp.asymptoterow)
                            sp.asymptoterow[q] == i && q <= m && (items[q] = true)
                        end
                    else
                        i <= m && (items[i] = true)
                    end
                end
            end
            reads && push!(S, k)
        end
    catch
        return (Int[], fill(false, m))
    end
    return (S, items)
end
