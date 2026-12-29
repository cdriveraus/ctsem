"""
What a row's categorical items conditioned on together
(`categorical_joint_row.jl`) keep: the row as the forward read it, its
integral's pieces, and the reverse's cotangents and scratch. One in each
filter workspace (`ws.jointrow`) for an untraced pass, one in each row's
binary record (`CTSEMBinaryRecord.jstore`) for a traced one, and one in each
row of a sweep at its jet type. Sized to capacity on first use and reused;
every loop runs over the row's own sizes, `k` items, `n` states, `q` of them
loaded, `r` coordinates and `N` nodes.
"""
mutable struct CTSEMJointRowStore{T}
    k::Int
    n::Int
    q::Int
    r::Int
    N::Int
    # Capacities, of the items, states, coordinates and nodes.
    ck::Int
    cn::Int
    cr::Int
    cN::Int
    # The row: each item's kind, value, extras (a Wiener item's drift
    # variability zeroed where its coordinate carries it), Jacobian row and
    # intercept; the states the items load, each item's dispersion
    # coordinate, 0 for none, and its dispersion there.
    kinds::Vector{Int}
    ys::Vector{Float64}
    taus::Vector{Vector{T}}
    lam::Matrix{T}
    mu::Vector{T}
    Q::Vector{Int}
    dcol::Vector{Int}
    sig::Vector{T}
    # The state and covariance the row was applied to, the predictors' means,
    # the predictors' loadings on the coordinates `G`, the factor `L` of the
    # loaded states' covariance and the state's covariance with the
    # coordinates `B`.
    x0::Vector{T}
    P0::Matrix{T}
    eta::Vector{T}
    G::Matrix{T}
    L::Matrix{T}
    B::Matrix{T}
    # Where the rule is placed, the one pass's mean `m`, covariance `V` and
    # its factor `C`; the nodes `Z`, their log integrand `lg`, its largest
    # value `Mx`, the weights' sum `S` beside it; the row's log likelihood and
    # the coordinates' posterior mean and covariance.
    m::Vector{T}
    V::Matrix{T}
    C::Matrix{T}
    Z::Matrix{T}
    lg::Vector{T}
    Mx::Float64
    S::T
    logZ::T
    mz::Vector{T}
    Vz::Matrix{T}
    # The one pass's steps, for the reverse: each item's mean, covariance,
    # `c = V g`, predictor mean and variance, moments and their Jacobian, and
    # whether it moved nothing.
    pm::Matrix{T}
    pV::Array{T,3}
    pc::Matrix{T}
    pa::Vector{T}
    pb::Vector{T}
    poff::Vector{T}
    pv::Vector{T}
    pJ::Vector{Matrix{T}}
    pfloor::Vector{Bool}
    # The reverse's cotangents: of the predictors' means and loadings, of
    # each item's Jacobian row, intercept, extras and dispersion.
    etabar::Vector{T}
    Gbar::Matrix{T}
    lambar::Matrix{T}
    mubar::Vector{T}
    taubar::Vector{Vector{T}}
    sigbar::Vector{T}
    Jf::Vector{Matrix{T}}
    # The grid's level (`CTSEMMeasurementRule.joint`).
    level::Int
    # A censored item's interval on the latent response, the same at every
    # node (`_jr_censored_prepare!`): its form, 0 for an item the node loop
    # takes through the general functions, 1 an interval, 2 a value inside
    # the limits; the interval's ends, each with whether it is open, or the
    # value on the latent response; the item's sd; a value's density
    # constant; and the reverse's three sums over the nodes, per item
    # (`_jr_node_partial!`).
    cform::Vector{Int}
    clo::Vector{T}
    chi::Vector{T}
    clopen::Vector{Bool}
    chopen::Vector{Bool}
    csd::Vector{T}
    cconst::Vector{T}
    csum::Matrix{T}
    # Scratch: vectors of the coordinates, matrices of the coordinates by
    # the coordinates and of the states by the coordinates.
    v1::Vector{T}
    v2::Vector{T}
    v3::Vector{T}
    v4::Vector{T}
    v5::Vector{T}
    R1::Matrix{T}
    R2::Matrix{T}
    R3::Matrix{T}
    R4::Matrix{T}
    N1::Matrix{T}
    N2::Matrix{T}
    N3::Matrix{T}
end

function CTSEMJointRowStore{T}() where {T}
    z1 = T[]
    z2 = zeros(T, 0, 0)
    return CTSEMJointRowStore{T}(0, 0, 0, 0, 0, 0, 0, 0, 0,
        Int[], Float64[], Vector{T}[], z2, T[], Int[], Int[], T[],
        T[], zeros(T, 0, 0), T[], zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
        T[], zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), T[], 0.0, zero(T),
        zero(T), T[], zeros(T, 0, 0),
        zeros(T, 0, 0), zeros(T, 0, 0, 0), zeros(T, 0, 0), T[], T[], T[], T[],
        Matrix{T}[], Bool[],
        T[], zeros(T, 0, 0), zeros(T, 0, 0), T[], Vector{T}[], T[], Matrix{T}[],
        0, Int[], T[], T[], Bool[], Bool[], T[], T[], zeros(T, 0, 0),
        T[], T[], T[], T[], T[], zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0),
        zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0), zeros(T, 0, 0))
end

"""
A jointly integrated row in a tangent sweep, for one group of `K` of its lanes
(`_tan_joint_row!`): the row as its forward kept it, the state and covariance
it carries at those lanes, and its extras' scratch.
"""
mutable struct CTSEMJointRowLanes{K}
    st::CTSEMJointRowStore{CTSEMTraceJet{K}}
    x::Vector{CTSEMTraceJet{K}}
    P::Matrix{CTSEMTraceJet{K}}
    tau::Vector{CTSEMTraceJet{K}}
end
CTSEMJointRowLanes{K}(n::Int) where {K} = CTSEMJointRowLanes{K}(
    CTSEMJointRowStore{CTSEMTraceJet{K}}(), zeros(CTSEMTraceJet{K}, n),
    zeros(CTSEMTraceJet{K}, n, n), CTSEMTraceJet{K}[])
