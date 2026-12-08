# The mixture measurement update: its settings, workspace buffers and tape
# record. A PROTOTYPE (branch mixture-update, review/FILTER-mixture-update-2026-12.md):
# value and adjoint gradient on the marginal route only.
#
# A measurement cell other than a mean -- MANIFESTVAR, THRESHOLDS, ASYMPTOTES,
# WIENER -- that reads a latent state is otherwise evaluated at the predicted
# state, so the row never updates that state (the plug-in update). Here a row
# whose observed items have such a cell is integrated over the states those
# cells read: Gauss-Hermite nodes over them from the predicted moments, the
# other states at their regression on them, the row's ordinary update at each
# node, and the posterior the nodes' mixture, collapsed to its mean and
# covariance (`_ekf_mixture_update!`, mixture_update.jl). The same loop takes a
# Wiener row's hidden variables: a nondecision time spread uniformly over
# `st0`, a start spread uniformly over `sz`, and a fast-guess contaminant.

"""
Settings of the mixture update, one for the session (`ctsem_set_mixture!`).
`nodes` Gauss-Hermite nodes per state read by a non-mean measurement cell (0
turns the state integration off). The Wiener hidden variables are PARS cells
`(row, column)`, `(0, 0)` for none: `st0` the width of a uniform nondecision
time, `sz` the width of a uniform relative start, `pcont` a contaminant's
probability; `nst0`, `nsz` their Gauss-Legendre nodes; a contaminant's response
time is uniform on `(0, contmax)` with either response equally likely. A
nondecision time's range is cut where it passes the response time less `edge`
seconds, where the density ends.
"""
mutable struct CTSEMMixtureConfig
    nodes::Int
    st0::Tuple{Int,Int}
    sz::Tuple{Int,Int}
    pcont::Tuple{Int,Int}
    contmax::Float64
    nst0::Int
    nsz::Int
    edge::Float64
end

const _CTSEM_MIXTURE = Ref(CTSEMMixtureConfig(0, (0, 0), (0, 0), (0, 0), 3.0, 5, 5,
    0.005))

"""
    ctsem_set_mixture!(; nodes, st0, sz, pcont, contmax, nst0, nsz, edge)

Set the mixture measurement update for the session (see
`CTSEMMixtureConfig`); `nodes = 0` and no hidden variables is the plug-in
update every row took before. Returns the settings.
"""
function ctsem_set_mixture!(; nodes::Integer=_CTSEM_MIXTURE[].nodes,
    st0=_CTSEM_MIXTURE[].st0, sz=_CTSEM_MIXTURE[].sz, pcont=_CTSEM_MIXTURE[].pcont,
    contmax::Real=_CTSEM_MIXTURE[].contmax, nst0::Integer=_CTSEM_MIXTURE[].nst0,
    nsz::Integer=_CTSEM_MIXTURE[].nsz, edge::Real=_CTSEM_MIXTURE[].edge)
    cell(x) = (Int(x[1]), Int(x[2]))
    _CTSEM_MIXTURE[] = CTSEMMixtureConfig(Int(nodes), cell(st0), cell(sz), cell(pcont),
        Float64(contmax), Int(nst0), Int(nsz), Float64(edge))
    return _CTSEM_MIXTURE[]
end

@inline _mixture_hidden(cfg::CTSEMMixtureConfig) =
    cfg.st0 != (0, 0) || cfg.sz != (0, 0) || cfg.pcont != (0, 0)

"""
A filter workspace's mixture buffers. `S` the states a non-mean measurement
cell reads and `items` the manifest variables with such a cell
(`_ctsem_mixture_states`), `wiener` the Wiener items; then a row's prior, its
factor columns over `S` and conditional covariance, and each component's log
likelihood, log weight, posterior mean and covariance.
"""
mutable struct CTSEMMixture{T}
    S::Vector{Int}
    items::Vector{Bool}
    wiener::Vector{Bool}
    m0::Vector{T}
    P0::Matrix{T}
    Pc::Matrix{T}
    B::Matrix{T}
    lls::Vector{T}
    logw::Vector{T}
    means::Matrix{T}
    covs::Array{T,3}
end

CTSEMMixture{T}(S::Vector{Int}, items::Vector{Bool}, wiener::Vector{Bool},
    n::Int) where {T} = CTSEMMixture{T}(S, items, wiener, zeros(T, n), zeros(T, n, n),
    zeros(T, n, n), zeros(T, n, length(S)), T[], T[], zeros(T, n, 0), zeros(T, n, n, 0))

"""Whether a model can take the mixture update at all: a state read by a
non-mean measurement cell, or a Wiener item for the hidden variables."""
@inline _mixture_possible(mix::CTSEMMixture) = !isempty(mix.S) || any(mix.wiener)

"""
One row's mixture on the adjoint tape. `begin_entry` is the program index of
its `:mixbegin`; component `j`'s entries are `starts[j]:stops[j]` (empty for a
contaminant). `z` the components' standard normal coordinates over `S`, `B`
the factor columns, then each component's log weight, log likelihood,
posterior mean and covariance; `cont` the contaminant's component (0 none);
the Wiener row with hidden variables, its absolute response time, base
the edge (response time less `edge`), each component's Gauss-Legendre
coordinates, whether its nondecision range was cut at the edge, and its base
nondecision time.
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
    cont::Int
    wrow::Int
    yabs::Float64
    edge::Float64
    gst0::Vector{Float64}
    gsz::Vector{Float64}
    trunc::Vector{Bool}
    st0::T
    sz::T
    p::T
    taub::Vector{T}
end

CTSEMMixtureRecord{T}() where {T} = CTSEMMixtureRecord{T}(0, Int[], Int[], Int[],
    zeros(0, 0), zeros(T, 0, 0), T[], T[], zeros(T, 0, 0), zeros(T, 0, 0, 0), 0, 0,
    0.0, 0.0, Float64[], Float64[], Bool[], zero(T), zero(T), zero(T), T[])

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
