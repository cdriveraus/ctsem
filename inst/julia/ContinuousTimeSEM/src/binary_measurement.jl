"""
Categorical observations, integrated rather than linearised.

# Why not the usual extended-Kalman treatment

ctsem's Stan path handles a binary indicator by moment-matching it to a
Gaussian: predict `p = inv_logit(η)`, take a Jacobian of that, and run the
ordinary Kalman update with `p(1-p)` added to the innovation covariance. It is
the standard extended-filter move and it is biased, because the covariance step
`P -= K H P` uses a linearisation of a saturating function and so understates
how uncertain the state still is. The understatement compounds over time.

Measured on ctsem's Stan path: process noise for a latent seen only through
binary indicators comes back at 0.71 of truth with 5 indicators and 0.46 with
30 -- worse with more data, which is what a systematic bias looks like. Against
a reference fit that samples the states exactly, a drift of -0.935 was reported
as -0.095.

# What this does instead

The Bernoulli likelihood depends on the state only through the scalar linear
predictor `η = λ'x + μ`, and under the predicted Gaussian that is a *scalar*
normal: `η ~ N(λ'x̂ + μ, λ'Pλ)`. So the entire difficulty is one-dimensional,
and Gauss-Hermite integrates it directly:

    Z      = E[ P(y | η) ]                 the observation's marginal likelihood
    E[η|y] = E[ η P(y | η) ] / Z
    V[η|y] = E[ η² P(y | η) ] / Z - E[η|y]²

Those are exact up to quadrature error -- no linearisation anywhere. Lifting
back to the full state needs no approximation either, because `x | η` is
linear-Gaussian:

    c = Pλ,  s² = λ'Pλ
    x̂  ← x̂ + c (E[η|y] - η̂) / s²
    P  ← P - (c c' / s²) (1 - V[η|y] / s²)

The bracketed factor is the whole point: the ordinary update has `1` there,
which is the `V[η|y] → 0` limit. Keeping the term is what stops the filter
believing the state is pinned down.

# Cost

A few Newton steps to locate the scalar mode, then one logistic evaluation per
node and O(n) vector work -- against an O(n²m) matrix update and a Cholesky for
the Gaussian path. Several binary indicators observed at one row are
conditionally independent given the state, so they are applied one at a time,
each an exact scalar update with a Gaussian projection between, which is both
cheaper and more accurate than one joint linearisation.

# Ordinal

Nothing above is Bernoulli-specific except `P(y | η)` itself, so an ordinal
variable is the same machinery with the cumulative logit in that slot:

    P(y <= k | η) = inv_logit(τ_k - η)

Binary is its `K = 2` case with a single threshold at zero, and the two agree
to the last bit -- which is why `_category_loglikelihood` and
`_category_score` carry both and the binary fast path is an optimisation rather than a separate
model. The reverse pass generalises unchanged apart from one extra cotangent,
for the thresholds themselves.

The same substitution would admit a Poisson or a censored observation. What it
will not admit is nonlinear *dynamics*: those are multivariate in the
prediction step, and none of this applies to them.
"""

"""
Nodes for the scalar integration.

Twenty-one, chosen by measurement rather than by taste. Relative error in the
posterior variance against dense numerical integration, with the rule centred
on the posterior mode:

    nodes    s=1      s=2      s=4      s=8
        7   3.4e-5   2.2e-3   2.0e-1   3.3e-1
       21   1.2e-10  3.1e-6   5.5e-3   3.8e-2
       41   1.1e-14  2.8e-9   6.1e-5   1.9e-2

`s` is the predicted standard deviation of the linear predictor. Seven is ample
for the `s <= 2` that ordinary data produces and visibly not enough at `s = 4`,
which happens with a diffuse initial covariance and during optimisation while
the parameters are still poor -- exactly when a bad likelihood does most damage.
Twenty-one costs twenty-one logistic evaluations against a Cholesky for the
Gaussian path, which is not a trade worth economising on.

Ordinal is easier at the same node count, measured the same way over the four
categories of a `τ = (-1.0, 0.4, 1.9)` variable:

    nodes    s=0.5    s=1      s=2      s=4      s=8
        7   8.4e-08  2.1e-05  7.7e-04  1.9e-02  1.3e-01
       21   5.5e-14  7.6e-11  7.1e-08  5.3e-06  3.7e-04
       41   5.3e-14  8.2e-14  3.8e-11  9.2e-08  3.8e-05

An interior category as narrow as these is a bump rather than a step, and a
mode-centred rule has less work to do on a bump. The end categories are the
binary case again, and so is an interior category several units wide: a plateau
with a step at each end.

Large `s` is where this rule fails, and it is not where the error matters
least. Against a prior of sd `s` much above the logistic's unit width, a binary
posterior is a step at the threshold attached to a body of width `s`: the rule's
scale, set by the curvature at a mode just past the step, spaces its nodes far
wider than the step, and its error depends on where the step falls between
them. At `s = 100` it put `P(1) + P(0)` at 1.03, at 500 at 1.06, and the sign
changes with `s`, so a likelihood flat towards large variance had spurious
maxima tens of nats high, where fits stopped. An interior category 5 to 13
units wide was up to 0.035 out in `log P` at `s = 34`, with a sign that changes
with `s` too, and over a sample that gave the likelihood along the latent scale
about twice its curvature (`scripts/ordinal-wide-categories-2026-12/`, in the
CT-SEM project). So above `s` of 2.5 a binary or ordinal observation is
integrated in the logistic variable instead (`_binary_vquadrature`), and more
nodes here would not have done: the error falls as about `1/n`.
"""
const _CTSEM_BINARY_NODES = Ref(21)

"""
Nodes for the rule in the logistic variable (`_binary_vquadrature`): 41. Its
integrand has the logistic density's exponential tails, which a Gaussian rule
takes more nodes to follow than the near-Gaussian posteriors the rule in `η`
sees at small `s`. Worst error in `log P` over predicted means within five sds
of the threshold, against direct integration
(`scripts/binary-quadrature-2026-10/proto_dual.R`, in the CT-SEM project):

    nodes    s=2      s=3      s=4      s=6      s>=16
       31   1.1e-6   3.8e-6   1.8e-4   3.6e-6   ~1e-5
       41   1.2e-7   4.9e-7   1.5e-5   3.1e-7   ~5e-8

The `s = 4` column is observations the prediction makes unlikely, where the
posterior in `V` sits in the logistic's tail. The rule in `η` at 21 nodes is
2.6e-4 there and 0.07-0.7 from `s = 45` up.
"""
const _CTSEM_BINARY_VNODES = Ref(41)

"""
The predicted sds over which an observation moves from the rule in
`η` to the rule in `V`, blended between by a weight smooth to every order
(`_binary_vweight`).
A switch would put a step of the two rules' difference into the objective
wherever a row's `s` crossed it. Placed above the rows of the bench's
categorical fits, whose largest `s` was 3.2 and 99th percentile at most 2.6, so
that the rows paying for both rules are few: a row in the band costs about 3.6
times a row below it, one above about 2.4 times (local, `_binary_moments`).
Inside the band the error is the rule in `η`'s share of its own, up to about
6e-5 in `log P`, which is what it was before; a band at 2-3 would cut that to
2e-6 and put ord4's end categories, at `s` of 2.0-2.3, in it.
"""
const _CTSEM_BINARY_VBAND = (2.5, 3.5)

# The rule `_binary_rule` hands out, with the node count it was built for.
# Mutable, so the atomic field below holds a pointer: Julia implements an
# atomic field wider than one -- as the `(m, nodes, weights)` tuple this used to
# be, stored inline at 24 bytes -- with a lock on the parent object, which every
# read takes. That read was 38x slower at eight threads than serially (dev1),
# and up to 5% of an 8-thread pass on mvmix; a pointer-sized one is a plain load.
mutable struct _CTSEMBinaryRuleValue
    const m::Int
    const nodes::Vector{Float64}
    const weights::Vector{Float64}
end

mutable struct _CTSEMBinaryRule
    @atomic rule::_CTSEMBinaryRuleValue
end
const _CTSEM_BINARY_RULE = _CTSEMBinaryRule(_CTSEMBinaryRuleValue(0, Float64[], Float64[]))
const _CTSEM_BINARY_VRULE = _CTSEMBinaryRule(_CTSEMBinaryRuleValue(0, Float64[], Float64[]))

"""
    _binary_rule(rule = _CTSEM_BINARY_RULE, count = _CTSEM_BINARY_NODES)

`_gauss_hermite(count[])` without taking its lock. Every
categorical observation of every pass asks for this rule, and on ord4 (local)
the uncontended lock alone was 2% of an ordinal gradient and 5% of a value.
An atomic read of the rule last built, rebuilt through the locked cache when
the node count has changed; the vectors are never written after they are built.
`_binary_vrule()` is the rule in the logistic variable, cached the same way.
"""
@inline function _binary_rule(rule::_CTSEMBinaryRule=_CTSEM_BINARY_RULE,
    count::Base.RefValue{Int}=_CTSEM_BINARY_NODES)
    cached = @atomic :acquire rule.rule
    m = count[]
    cached.m == m && return (cached.nodes, cached.weights)
    nodes, weights = _gauss_hermite(m)
    @atomic :release rule.rule = _CTSEMBinaryRuleValue(m, nodes, weights)
    return (nodes, weights)
end

@inline _binary_vrule() = _binary_rule(_CTSEM_BINARY_VRULE, _CTSEM_BINARY_VNODES)


"""
Iterations the scalar mode solve may take before giving up.

One budget for every kind, where there used to be six for a logistic and
fourteen for a count. The two numbers existed because the walk was undamped and
capped, so the budget had to cover the whole distance in fixed-size steps and
the distance differs by kind. With a line search the iteration is globally
convergent on this objective and stops on its own as soon as the step it would
take is worth less than the tolerance, so this is a bound against pathology
rather than a tuning parameter: it is reached only if something is wrong, and
raising it does not buy accuracy in any case that was already converging.
"""
const _CTSEM_MODE_MAXITER = Ref(30)

"""
Halvings the mode solve's line search may try before it concludes the step is
not an improvement at all.

Twenty, as the Laplace inner solve uses, which is the same rule applied to the
same kind of objective: `2^-20` of a Newton step is far below the point where
an accepted step could still matter, so exhausting them means the objective is
not improvable in that direction rather than that the step was too long.
"""
const _CTSEM_MODE_BACKTRACKS = 20

"""
Predicted variance below which the observation is treated as exact.

The scalar update divides by `s²` once for the mean shift and twice for the
covariance shrink, and the reverse pass divides by `s²` cubed. A variance that
is *positive but tiny* passes a `> 0` test and then overflows those: `b³`
underflows to zero at `b = 6e-103` and `1/b²` overflows at `7.5e-155`, so a
denormal variance produces `Inf - Inf` and a NaN cotangent. It arrives by
ordinary means -- one subject's TI-predictor shift on a variance parameter is
quite enough -- and the NaN then lands on that parameter and every threshold
sharing the row.

Below this the exact update is replaced by its `s² -> 0` limit, which is the
Fisher-scoring form `shift = score`, `shrink = information`: both bounded, both
continuous, and *more* accurate here than the exact expression, whose
cancellation costs it about half a percent by `s² = 1e-12`. The error the
substitution introduces is `O(s² h)`, so 4e-11 relative at the boundary.

Used by the forward update and the reverse pass alike. They have to agree on
where the boundary is, or the adjoint differentiates a function the forward
never computed.
"""
const _CTSEM_MIN_VARIANCE = Ref(1e-100)

"""
The observation kinds the scalar quadrature path handles, matching ctsem's
`manifesttype`: 1 binary, 2 ordinal, 3 count, 4 censored, 5 choice and
response time (the Wiener first-passage density, `wiener_measurement.jl`).

The kind travels as an integer beside the thresholds rather than being inferred
from them. Inferring worked while there were two kinds -- no thresholds meant
Bernoulli -- and it is exactly the wrong shape for a third, because a count
also has no thresholds and would have been silently treated as binary. Every
call site passes it explicitly for the same reason: a default here would put
that failure back.
"""
const CTSEM_OBS_BINARY = 1
const CTSEM_OBS_ORDINAL = 2
const CTSEM_OBS_COUNT = 3
const CTSEM_OBS_CENSORED = 4
const CTSEM_OBS_WIENER = 5

"""
    _norm_logcdf(z)

`log Phi(z)`, accurate into the tail.

A censored observation at its limit contributes exactly this, and the tail is
where it matters: an observation pinned at a floor while the model predicts
well above it has `z` far negative, and `Phi(z)` underflows to zero long before
the log of it stops being a perfectly ordinary number. The engine's own
`_standard_normal_cdf` is an Abramowitz-Stegun approximation good to about
7.5e-08 *absolute*, which is no relative accuracy at all once `Phi` is 1e-20 --
and a likelihood needs the relative kind.

`logerfc` gives it directly. Checked against the asymptotic expansion: at
`z = -100` this returns -5005.524209 where the series gives -5005.524209.

At a dual or a trace jet its derivatives are its own, `λ` and `-λ (z + λ)`
from `_mills_terms`, not `logerfc`'s rule, which takes
`exp(-x^2 - logerfc(x))`: a difference of numbers of size `x^2`, off in the
ninth digit at `z = -1e4` and the sixth at `-1e5`. The binary rule in the
logistic variable sums such derivatives over nodes that cancel, and forward
mode through it read the variance's slope in `b` 2% off at a predicted sd of
1e4 and a thousandfold at 1e5, where the partials by hand, which take `λ`,
were right.
"""
@inline _norm_logcdf(z::Real) = logerfc(-z / sqrt(oftype(float(z), 2))) -
    log(oftype(float(z), 2))

@inline function _norm_logcdf(z::ForwardDiff.Dual{Tg}) where {Tg}
    x = ForwardDiff.value(z)
    lΦ = _norm_logcdf(x)
    λ, _, _, _ = _mills_terms(x, lΦ)
    return ForwardDiff.Dual{Tg}(lΦ, λ * ForwardDiff.partials(z))
end

@inline function _norm_logcdf(z::CTSEMTraceJet)
    lΦ = _norm_logcdf(z.v)
    λ, g, _, _ = _mills_terms(z.v, lΦ)
    return _jet_chain(z, lΦ, λ, -λ * g)
end

"""`log phi(z)`, the standard normal log density."""
@inline _norm_logpdf(z::Real) = -z * z / 2 - log(sqrt(2 * oftype(float(z), pi)))

"""
    _mills_terms(c, logPhi=nothing)

`(λ, g, W, Λ')` at `c`: the inverse Mills ratio `λ = phi(c) / Phi(c)`,
`g = c + λ`, `W = 1 - λ g` and `Λ' = dΛ/dc` for `Λ = λ g`. A standard normal
truncated above at `c` has mean `-λ` and variance `W`. `logPhi` is
`log Phi(c)` where the caller has it.

Above `_MILLS_CF_BELOW`, `λ` is the exponential of a difference of logarithms
rather than a quotient, which is `0/0` from about `c = -38` where both parts
underflow. `g` and `W` there are differences of nearly equal numbers, and
further out they lose every digit: by `c = -1e4` `g` came out with the wrong
sign, so that `Λ` was negative where it lies in `(0, 1)`, and the binary
rule's curvature in the logistic variable with it (a `DomainError` at a
predicted sd of 1e4). Below it all four come from Laplace's continued fraction
`λ = t + 1/(t + 2/(t + 3/(t + ...)))`, `t = -c`, written so that no difference
cancels: with `r_j = j / (t + r_{j+1})`, `g = 1 / (t + r_2)`,
`W = g (r_2 - g)` and `Λ' = -λ g² r_2² (1 - r_3 (r_4 - r_3)) / 2`.
`_MILLS_CF_TERMS` terms give each to roundoff from `t = 8`, where the two forms
agree to about 1e-12 of `W`.
"""
@inline function _mills_terms(c::T, logPhi=nothing) where {T}
    if !(_primal(c) < _MILLS_CF_BELOW)
        lΦ = logPhi === nothing ? _norm_logcdf(c) : logPhi
        λ = exp(_norm_logpdf(c) - lΦ)
        g = c + λ
        return (λ, g, 1 - λ * g, λ * (1 - g * (c + 2 * λ)))
    end
    t = -c
    r = zero(T)
    r4 = zero(T)
    for j in _MILLS_CF_TERMS:-1:3
        r = j / (t + r)
        j == 4 && (r4 = r)
    end
    r3 = r
    r2 = 2 / (t + r3)
    g = 1 / (t + r2)
    λ = t + g
    return (λ, g, g * (r2 - g), -λ * g * g * r2 * r2 * (1 - r3 * (r4 - r3)) / 2)
end

"""Below this `c`, `_mills_terms` takes the continued fraction."""
const _MILLS_CF_BELOW = -8.0

"""Terms of `_mills_terms`'s continued fraction."""
const _MILLS_CF_TERMS = 24

"""
    _logistic(x)

`1 / (1 + e^-x)`, as `inv(1 + exp(-x))` for `x >= 0` and `e^x / (1 + e^x)`
below, so that the exponential taken is never above one.

The difference is not in the value but in its derivatives. Past `x = -709.78`
`exp(-x)` overflows, and a dual's partials of `inv(Inf)` are `Inf / Inf`, NaN.
A second part -- a trace jet's, a nested dual's -- divides by the cube of
`1 + e^-x`, which overflows from about `x = -236`. A linear predictor that far
out is not a fitted value, but the Laplace optimiser's trial points and the
inner curvature reach it (bench gD3 on dev1: over a thousand categorical
evaluations at predicted means of -700 to -1000 in one fit), and the blend
between the binary rules takes the logistic of hundreds near the ends of its
band (`_binary_vweight`): switched at -700, a jet's second part was NaN there
at s = 3.498 on bench gD1, and the soft-direction quadrature's gradient with it.
"""
@inline _logistic(x::Real) = x < 0 ? (E = exp(x); E / (one(E) + E)) :
    inv(one(x) + exp(-x))

"""
    _censored_at(y, limit, upper::Bool)

Whether an observation sits at a censoring limit, decided on values alone.

ForwardDiff breaks comparison ties lexicographically on the partials, so a limit
that happens to carry a derivative seed does not compare equal to the number it
equals. Measured: `5.0 >= 5.0` is true, and `5.0 >= Dual(5.0, [0,1,0])` is
false. That is exactly the case here -- the limits share a vector with the
standard deviation, so they get seeded whenever it does -- and the effect was
that an observation *at* the upper limit silently took the interior branch
during differentiation, contributing a Gaussian density where the forward pass
had contributed a tail probability. The gradient for MANIFESTVAR came out 1%
wrong with two censored observations and 263% wrong with two hundred and
eighty-nine.

Censoring is a property of the data and of limits that are constants, so the
comparison has no business seeing derivative information at all.
"""
@inline _primal(x::Real) = x
@inline _primal(x::ForwardDiff.Dual) = _primal(ForwardDiff.value(x))
@inline _censored_at(y::Real, limit, upper::Bool) =
    upper ? y >= _primal(limit) : y <= _primal(limit)

_primal_type(::Type{T}) where {T} = T
_primal_type(::Type{ForwardDiff.Dual{G,V,N}}) where {G,V,N} = _primal_type(V)

"""Whether arithmetic in `T` carries derivatives, which a mode solved on
values must then be given by Newton steps in `T`: a dual, or a jet
(`CTSEMTraceJet`)."""
_carries_derivatives(::Type) = false
_carries_derivatives(::Type{<:ForwardDiff.Dual}) = true

"""
    _primals(v)

`map(_primal, v)` without the copy: a read-only view of a vector, the map of a
tuple. `_binary_mode` solves on values once per categorical observation of
every dual pass, and the copy was an allocation each time.
"""
struct _PrimalView{E,V<:AbstractVector} <: AbstractVector{E}
    parent::V
end
Base.size(v::_PrimalView) = size(v.parent)
Base.@propagate_inbounds Base.getindex(v::_PrimalView, i::Int) =
    _primal(v.parent[i])
@inline _primals(v::AbstractVector) =
    _PrimalView{_primal_type(eltype(v)),typeof(v)}(v)
@inline _primals(v::Tuple) = map(_primal, v)

"""
    _censor_limits(extras, ::Type{T})

The `(lower, upper, sd)` a censored row carries, from the same slot the ordinal
thresholds use.

A censored observation is the only non-Gaussian kind with a measurement error
of its own, so its parameters do not fit in `manifesttype` and `ncategories`
alone. They ride in the extras view because that view already flows everywhere
the kernel does -- through the quadrature, through the mode solve, and into the
adjoint's record -- so the standard deviation is differentiated with everything
else rather than needing a second channel.
"""
@inline function _censor_limits(extras, ::Type{T}) where {T}
    length(extras) >= 3 || return (T(-Inf), T(Inf), one(T))
    # Returned as they are rather than converted to `T`. `T` is the linear
    # predictor's type, and converting to it truncates whenever the extras
    # carry derivative information the predictor does not -- which is exactly
    # the case when the standard deviation is being differentiated. Arithmetic
    # against the predictor promotes correctly on its own.
    return (extras[1], extras[2], extras[3])
end

"""
    _count_dispersion(extras, ::Type{T})

The log-scale dispersion a count row carries, from the same slot the ordinal
thresholds and the censored limits use. Zero when the row carries nothing,
which is the equidispersed Poisson.

# Why this one does not enter the likelihood

Every other extra is a parameter of `P(y | eta)`: a threshold moves the category
boundaries, a censoring limit moves where the instrument saturates. This one is
not. A count's dispersion is a Gaussian term *added to* the linear predictor, so
`y | x` is a Poisson-lognormal mixture and the mixing is over exactly the scalar
the quadrature already integrates:

    eta = lam'x + mu + e,  e ~ N(0, s2)   =>   eta | x ~ N(lam'xhat + mu, lam'P lam + s2)

So it joins the variance the rule integrates over, and `_category_loglikelihood`
never sees it. That is also why the state update needs no new algebra:
`cov(x, eta)` is still `P lam`, so the projection that lifts the scalar posterior
back to the state holds with `lam'P lam + s2` in place of `lam'P lam` -- see
`_ekf_binary_update!`.

# Why a count gets one and a binary does not

Not a preference: for a binary or an ordinal indicator this parameter is not
identified. With a probit link the mixture is exact,

    E_e Phi(lam'x + mu + e) = Phi((lam'x + mu) / sqrt(1 + s2))

so the dispersion is absorbed into the loadings and thresholds and nothing in
the data separates it from them; the logistic link differs only in that the
absorption is approximate. A count has no such freedom, because the Poisson's
variance is locked to its mean: the dispersion shifts the mean by `s2/2`, which
MANIFESTMEANS absorbs, and multiplies the variance by a factor nothing else can
produce. So it is identified, and it is the only parameter in the model that
moves the variance-to-mean ratio.

Returned raw rather than converted to `T`, for the reason `_censor_limits`
gives: `T` is the predictor's type and converting truncates the derivative
information the dispersion carries and the predictor does not.
"""
@inline function _count_dispersion(extras, ::Type{T}) where {T}
    isempty(extras) && return zero(T)
    return extras[1]
end

"""
Largest linear predictor a count observation is allowed to reach.

The Poisson rate is `exp(η)`, which overflows to `Inf` at `η = 710`, and an
infinite rate is worse than a large one: the score becomes `y - Inf` and the
information `Inf`, so Newton's step is `-Inf/Inf` and the mode solve returns
NaN rather than walking back. Clamping the exponent keeps both finite and the
step bounded, so a trial point out here is merely bad rather than poisonous.

Two hundred rather than seven hundred so that the rate squares without
overflowing as well. For real data it never binds: a rate of `exp(20)` is
already half a billion events, and a parameter that reaches this is caught by
the saturation guard long before.

It is also what keeps a *generated* count finite when a parameter draw puts the
predictor out where `exp(η)` is not: a saturated draw is then a large finite
count, which plots and summarises as the nonsense it is, rather than an `Inf`
that takes the rest of the row's likelihood with it.
"""
const _CTSEM_COUNT_MAX_LOG_RATE = Ref(200.0)

"""
Hard ceiling on the count-generation walk.

Generating a count inverts its distribution one value at a time, so the work is
linear in the value drawn. `_ctsem_draw_count` hands over to a normal
approximation at `_CTSEM_POISSON_NORMAL_RATE`, so its walk is already bounded
by a rate of five hundred; this is the ceiling for the case that bound does not
cover, a `u` in the last representable sliver below one.
"""
const _CTSEM_COUNT_GENERATE_MAX = Ref(100000)

"""
    _log_factorial(y)

`log(y!)`, for the Poisson normalising constant.

Constant in the linear predictor, so it changes no mode, no score and no
posterior moment -- but it *is* part of the log likelihood the fit reports, and
leaving it out would make counts incomparable with every other likelihood in
the package. Computed here rather than through SpecialFunctions' `loggamma`;
the observation is data, so this never needs a derivative.

Kept in floating point throughout rather than counting in `Int`. A count is
unbounded, so a value past `typemax(Int64)` is reachable -- from generation
under a saturated rate, or from data someone hands us -- and there it is
Stirling's series that is wanted, evaluated on the float. Converting first
turned that into an `InexactError` from inside the likelihood, which named a
number and nothing else.
"""
@inline function _log_factorial(y::Real)
    x = float(round(y))
    x <= 1 && return 0.0
    if x < 16
        acc = 0.0
        for i in 2:Int(x)
            acc += log(i)
        end
        return acc
    end
    # Stirling with the first two correction terms: better than 1e-12 relative
    # from n = 16 up, which is far finer than a constant offset needs.
    return 0.5 * log(2 * pi * x) + x * log(x) - x +
        inv(12 * x) - inv(360 * x^3)
end

"""
    _category_score(η, y, thresholds, kind)

`(d log P(y|η)/dη, -d² log P(y|η)/dη²)`, the score and observed information of
one categorical observation.

# Why there is no division here

Write the interval probability as a product rather than a difference. With
`a = τ_{k-1} - η` and `b = τ_k - η`, and `F` the logistic CDF,

    P = F(b) - F(a) = F(-a) F(b) (1 - exp(-(b - a)))

and `b - a` is the *gap between adjacent thresholds*, which is what the model
parameterises. Differentiating the logarithm of that product term by term
gives, with no cancellation and no quotient anywhere,

    d log P / dη  =  F(a) - F(-b)
    -d² log P/dη² =  f(a) + f(b)

both bounded, both continuous as the gap closes. The end categories are the
same formulas with the missing tail set to zero, which is why there is no
branch on `k` beyond fetching the thresholds that exist.

The obvious implementation instead computes `(f(a) - f(b)) / (F(b) - F(a))`,
and that is what this was. It is correct and it is unusable: the denominator is
a difference of two nearly equal numbers, so it loses every significant digit
as the gap closes, and the curvature squares the result. A threshold gap is a
free parameter under a positive transform, so an optimizer reaches tiny gaps
routinely -- measured at a raw value of -7.5, giving a gap of 6e-7, the
gradient came back with eight of twenty-one entries NaN while the objective was
a perfectly ordinary -785. Sixty-eight trial points in one fit were thrown away
for it, the line search ran out of room, and the fit stopped 0.6 log units
short with a gradient of 11.

The *value* is large near a closed gap -- `d log P / dΔ` really is about `1/Δ`
-- but that is a true derivative, not an artefact, and the transform's own
Jacobian cancels it exactly: a gap of `2 log1p_exp(2x)` has `dΔ/dx ≈ 2Δ` when
`Δ` is small, so the raw gradient stays of order one.

Binary with a threshold at zero is the `K = 2` case and gives exactly
`(y - p, p(1-p))`, which is what the Bernoulli fast path computes -- they agree
identically, not just numerically, which is why the fast path can stay.
"""
@inline function _category_score(η::T, y::Real, thresholds,
    kind::Int) where {T}
    kind == CTSEM_OBS_WIENER && return _wiener_score(η, y, thresholds)
    if kind == CTSEM_OBS_COUNT
        # `y - λ` and `λ`. Log-concave in η like the others, so the Newton
        # solve above it is unchanged; the clamp is what keeps λ finite.
        λ = exp(min(η, T(_CTSEM_COUNT_MAX_LOG_RATE[])))
        return (T(y) - λ, max(λ, floatmin(T)))
    end
    if kind == CTSEM_OBS_CENSORED
        lower, upper, sd = _censor_limits(thresholds, T)
        prec = inv(sd * sd)
        # For a censored value the score is the inverse Mills ratio and the
        # information is `lambda(z)(z + lambda(z))`, which is the standard
        # truncated-normal result and is non-negative for every `z` -- so the
        # scalar posterior stays log-concave and the Newton solve above still
        # cannot diverge. Uncensored, both collapse to the Gaussian forms.
        half, power = _censor_response(thresholds, T)
        atlower = _censored_at(y, lower, false)
        atupper = _censored_at(y, upper, true)
        if !atlower && !atupper && !(_primal(half) > 0)
            g = _response_transform(T(y), _response_origin(lower), power)
            return ((g - η) * prec, prec)
        end
        # An interval's score is its truncated mean over `sd` and its
        # information one minus its truncated variance over `sd^2`, the censored
        # pair above being the open-ended case.
        lo, hi = _response_interval(y, lower, upper, half, power, atlower, atupper)
        _, m, d = _interval_moments(lo === nothing ? nothing : (lo - η) / sd,
            hi === nothing ? nothing : (hi - η) / sd)
        return (m / sd, max(d * prec, floatmin(T)))
    end
    if kind == CTSEM_OBS_BINARY || isempty(thresholds)
        F = _logistic(η)
        length(thresholds) >= 2 ||
            return (T(y > 0.5 ? 1 : 0) - F, F * (one(T) - F))
        # With asymptotes the likelihood is `q = flat + (d-c)F` for a one and
        # `flat + (d-c)(1-F)` for a zero. Writing `u` for `dq/dη` in absolute
        # value, the score is `+/-u/q` and the information is
        # `(u^2 - q u')/q^2`. At `c = 0, d = 1` this collapses to the pair
        # above, which is the check worth keeping in mind when reading it.
        #
        # This is only reached where the predicted variance has collapsed, and
        # from the adjoint's matching branch. The mode solve never sees it: the
        # asymptote route integrates through `_asymptote_moments`, which hands
        # the quadrature a plain binary row.
        c, d = _binary_asymptotes(thresholds, T)
        flat = y > 0.5 ? c : one(c) - d
        span = d - c
        q = flat + span * (y > 0.5 ? F : one(T) - F)
        u = span * F * (one(T) - F)
        du = span * F * (one(T) - F) * (one(T) - 2 * F)
        # `dq/dη` is `u` for a one and `-u` for a zero; `d^2q/dη^2` is `du`
        # and `-du`. Both signs cancel in the information.
        score = (y > 0.5 ? u : -u) / q
        # Returned as it is, and it is genuinely negative in places: a three
        # parameter logistic is not log-concave for a correct response, so the
        # curvature of its log likelihood changes sign. The other kinds clamp
        # at `floatmin` because theirs cannot, and clamping here would report
        # a convex region as a flat one -- and hand any Newton step that
        # divided by it something of order 1e308.
        #
        # Nothing takes such a step. `_binary_moments` sends an item with
        # asymptotes to `_asymptote_moments`, which integrates it as a mixture
        # precisely so that no mode solve ever meets this surface, and the
        # only other caller is the adjoint's degenerate-variance branch, which
        # uses the score and discards this.
        information = (u * u - q * (y > 0.5 ? du : -du)) / (q * q)
        return (score, information)
    end
    k = Int(y)
    n = length(thresholds)
    # `F(a)`, zero below the first threshold, and `F(-b)`, zero above the last.
    Fa = k <= 1 ? zero(T) : _logistic(thresholds[k - 1] - η)
    Fnb = k > n ? zero(T) : _logistic(η - thresholds[k])
    information = Fa * (one(T) - Fa) + Fnb * (one(T) - Fnb)
    return (Fa - Fnb, max(information, floatmin(T)))
end

"""
    _category_slope_derivatives(η, y, thresholds, kind)

`(A', B', A'', B'', clamped, info)` at `η`, for a kind the rule integrates: the
first two `η`-derivatives of two pieces the slope is written as,
`d log P/dη = A - B`. For the logistic kinds they are `_category_parts`' own,
`A = F(τ_lo - η)` and `B = F(η - τ_hi)`, so `A' = -A(1-A)` and `B' = B(1-B)`;
for a count `A = y` and `B` is the rate. Everything the mode's partials need
follows from them: the score's slope is `A' - B'` and the information's
`B'' - A''`, while a threshold moves `A` or `B` exactly as `η` does with the
sign reversed.

`clamped` when `_category_score` floors the information at `floatmin`, where
the curvature has no derivative in it; `info`, the information as it floors it.
"""
@inline function _category_slope_derivatives(η::T, y::Real, thresholds,
    kind::Int) where {T}
    if kind == CTSEM_OBS_COUNT
        cap = T(_CTSEM_COUNT_MAX_LOG_RATE[])
        λ = exp(min(η, cap))
        slope = η < cap ? λ : zero(λ)
        return (zero(λ), slope, zero(λ), slope, !(λ > floatmin(T)),
            max(λ, floatmin(T)))
    end
    G = promote_type(T, eltype(thresholds))
    if kind == CTSEM_OBS_BINARY || isempty(thresholds)
        A = y > 0.5 ? convert(G, _logistic(-η)) : zero(G)
        B = y > 0.5 ? zero(G) : convert(G, _logistic(η))
        floored = false
    else
        k = Int(y)
        n = length(thresholds)
        A = k <= 1 ? zero(G) : _logistic(thresholds[k - 1] - η)
        B = k > n ? zero(G) : _logistic(η - thresholds[k])
        floored = true
    end
    vA = A * (one(A) - A)
    vB = B * (one(B) - B)
    clamped = floored && !(vA + vB > floatmin(T))
    return (-vA, vB, vA * (one(A) - 2 * A), vB * (one(B) - 2 * B), clamped,
        floored ? max(vA + vB, floatmin(T)) : vA + vB)
end

"""
    _logaddexp(a, b)

`log(exp(a) + exp(b))` without forming either exponential.

One helper rather than the same three lines at each site: the asymptote
likelihood and the asymptote moments both add a component in log space, and
both have a component that legitimately underflows -- a guessing probability of
zero, or a two parameter logistic term whose mass is far into the tail.
"""
@inline function _logaddexp(a::Real, b::Real)
    isfinite(a) || return b
    isfinite(b) || return a
    m = max(a, b)
    m + log(exp(a - m) + exp(b - m))
end

"""
    _asymptote_row(ws, row)

The row of ASYMPTOTES manifest variable `row` reads, or 0 when it has none.
"""
@inline _asymptote_row(ws, row::Int) =
    row <= length(ws.sp.asymptoterow) ? @inbounds(ws.sp.asymptoterow[row]) : 0

"""
    _binary_asymptotes(extras, T)

A binary item's lower and upper asymptotes, `(c, d)`, or `(0, 1)` when it has
none.

Presence is decided by the length of the extras, never by comparing the values
to zero and one. A free asymptote sitting at zero is an ordinary place for an
optimizer to be, and `iszero` on a dual number tests the value while the
partials are the thing that would be lost -- the same tie-breaking hazard
`_censored_at` is written to avoid.

The pair arrives as ASYMPTOTES holds it, each cell a probability with its own
bounded transform. Nothing orders them, and nothing needs to: `c > d` is the
same curve reflected, a probability still between the two, and the likelihood
and the mixture moments score it as such.
"""
@inline function _binary_asymptotes(extras, ::Type{T}) where {T}
    length(extras) >= 2 || return (zero(T), one(T))
    return (extras[1], extras[2])
end


"""
    _censor_response(extras, ::Type{T})

A censored row's response scale, beyond its limits and standard deviation: the
half-width of the interval each recorded value stands for, and the power of the
response transform (`_response_transform`), as `RESPONSE` holds them. `(0, 1)`
-- a value recorded exactly, on a linear scale -- for a row that carries only
three extras, which is every model without a RESPONSE matrix. Returned as they
are, for the reason `_censor_limits` gives.

The default power is a plain `1.0`, never `one(T)`: `_is_linear_power` takes
any dual number for a parameter, whatever its value, so a dual one sent every
gradient of a model without RESPONSE through the general transform, whose
`log1p(r - origin)` throws at or below `origin - 1` -- a quarter of the values
of a standardised indicator with no censormin.
"""
@inline function _censor_response(extras, ::Type{T}) where {T}
    n = length(extras)
    n >= 5 || return (zero(T), one(_primal_type(T)))
    n > 7 || return (extras[4], extras[5])
    # A shaped transform: the knot values after the power, then the first
    # knot and the step between knots, constants (`_ordinal_thresholds!`).
    return (extras[4], _ResponseSpline(extras[5], view(extras, 6:(n - 2)),
        Float64(_primal(extras[n - 1])), Float64(_primal(extras[n]))))
end

"""The most extras a censored row carries with a RESPONSE matrix: five, and
a shaped transform's knot values, first knot and step."""
function _response_extras(sp)
    k = sp.measurement.responseknots
    m = isempty(k) ? 0 : maximum(k)
    return m > 0 ? 7 + m : 5
end

"""
    _ResponseSpline(power, knots, start, step)

A response transform with a shape: the monotone curve ctsem's `s(x,
monotone = TRUE)` writes (R/ctStateSmooth.R), in `u = log(1 + r - origin)`
and anchored at the origin, `G(r) = origin + f(u) - f(0)`. Its slope is a
smooth blend of `exp(l_j)` at knots `t_j = start + (j - 1) step`,

    f'(v) = sum_j exp(l_j) w_j(v),   l_j = power t_j + knots[j],

with `w_j` the logistic partition of unity whose steps sit half way between
knots, each over a width of half a step (`_RS_WIDTH`), the first and last
running on past the end knots. The `w_j` integrate to differences of
softplus terms, so `f` is exact, smooth in `u`, in the power and in the knot
values, and increasing for any of them. `power` is the trend of the log slope
in `u`, as it is the power transform's; R writes the knot values from
penalised coefficients that leave out a constant and a line, which the
origin's anchoring and the power carry. Passed where a plain power is
otherwise, so every reader of the transform dispatches on it.
"""
struct _ResponseSpline{P,V}
    power::P
    knots::V
    start::Float64
    step::Float64
end

"""A monotone curve's transition width over its knot step (R/ctStateSmooth.R
writes the same)."""
const _RS_WIDTH = 0.5

@inline _primal(s::_ResponseSpline) =
    _ResponseSpline(_primal(s.power), _primals(s.knots), s.start, s.step)

@inline _rs_knot(s::_ResponseSpline, j::Int) = s.start + (j - 1) * s.step
@inline _rs_edge(s::_ResponseSpline, j::Int) = s.start + (j - 0.5) * s.step

"""`log(1 + exp(x))` with no exponential above one, so its derivatives stay
finite at a jet too."""
@inline _rs_softplus(x) = x > 0 ? x + log1p(exp(-x)) : log1p(exp(x))

"""
    _rs_terms(s, u, j)

Knot `j`'s share of the curve at `u` before its slope is set to one at the
origin: `exp(l_j)` and the integral from 0 to `u` and the value at `u` of its
partition function. The integrals are differences of softplus terms at the
edges between knots, the first knot's lower edge at minus infinity.
"""
@inline function _rs_terms(s::_ResponseSpline, u, j::Int)
    m = length(s.knots)
    τ = _RS_WIDTH * s.step
    z = zero(s.power * s.knots[1]) * zero(u)
    lower = j == 1 ? (u + z, one(z)) : _rs_edge_terms(s, u, j - 1, τ, z)
    upper = j == m ? (z, z) : _rs_edge_terms(s, u, j, τ, z)
    E = exp(s.power * _rs_knot(s, j) + s.knots[j])
    return (E, lower[1] - upper[1], lower[2] - upper[2])
end

@inline function _rs_edge_terms(s::_ResponseSpline, u, j::Int, τ, z)
    e = _rs_edge(s, j)
    a = (u - e) / τ
    return (τ * (_rs_softplus(a) - _rs_softplus(-e / τ)) + z, _logistic(a) + z)
end

"""
    _rs_integral(s, u)

The monotone curve at `u` with its slope set to one at the origin, `F(u) =
f(u) / f'(0)`, its derivative in the power, its slope `F'(u)` and the slope's
derivative in the power. `f(u) = sum_j exp(l_j) int_0^u w_j` (`_rs_terms`).
One at the origin is the power transform's slope there, so the transform's
scale is fixed as it is without a shape.
"""
function _rs_integral(s::_ResponseSpline, u)
    z = zero(s.power * s.knots[1]) * zero(u)
    f = z
    fp = z
    g = z
    gp = z
    g0 = z
    g0p = z
    @inbounds for j in eachindex(s.knots)
        t = _rs_knot(s, j)
        E, I, w = _rs_terms(s, u, j)
        _, _, w0 = _rs_terms(s, zero(u), j)
        f += E * I
        fp += t * E * I
        g += E * w
        gp += t * E * w
        g0 += E * w0
        g0p += t * E * w0
    end
    return (f / g0, fp / g0 - f * g0p / g0^2, g / g0, gp / g0 - g * g0p / g0^2)
end

"""
    _rs_knot_partials!(J, col0, w1, w2, w3, s, u, slope)

Adds `w_r` times the curve's (`_rs_integral`) derivative in knot value `j` to
`J[r, col0 + j]`, and with `slope` the log slope's, `log F'(u)`'s, to
`J[1, col0 + j]`.
"""
function _rs_knot_partials!(J, col0::Int, w1, w2, w3, s::_ResponseSpline, u,
    slope::Bool)
    z = zero(s.power * s.knots[1]) * zero(u)
    f = z
    g = z
    g0 = z
    @inbounds for j in eachindex(s.knots)
        E, I, w = _rs_terms(s, u, j)
        _, _, w0 = _rs_terms(s, zero(u), j)
        f += E * I
        g += E * w
        g0 += E * w0
    end
    @inbounds for j in eachindex(s.knots)
        E, I, w = _rs_terms(s, u, j)
        _, _, w0 = _rs_terms(s, zero(u), j)
        _rs_knot_add!(J, col0 + j, w1, w2, w3, E * I / g0 - f * E * w0 / g0^2)
        slope && (J[1, col0 + j] += E * w / g - E * w0 / g0)
    end
    return nothing
end

@inline function _rs_knot_add!(J, c, w1, w2, w3, g)
    @inbounds begin
        J[1, c] += w1 * g
        J[2, c] += w2 * g
        J[3, c] += w3 * g
    end
    return nothing
end

"""
    _response_transform(r, origin, power)

`G(r) = origin + ((1 + r - origin)^power - 1) / power`: where on the latent
response scale -- the one the linear predictor and the measurement error are
on -- recorded value `r` sits. `origin` is the floor (`_response_origin`).

One transform for every form of an item, so an item asked on a 7-point scale
in one study and a slider in another has one curvature, estimated from both;
the forms differ only in which intervals of the common scale their responses
stand for (`_response_interval`). `power = 1` is the identity; below one the
transform is concave, so the latent response moves less per recorded unit high
on the scale and the recorded value moves faster there; `power = 0` is the
log, whose inverse is the exponential link. Defined, and monotone for every
power, only where `r > origin - 1`: every recorded value with a floor, and
without one (origin 0) only values above -1, which ctFit checks for a model
with RESPONSE.
"""
@inline function _response_transform(r, origin::Real, power)
    _is_linear_power(power) && return r
    u = log1p(r - origin)
    κu = power * u
    # expm1(κu)/κ, continuous through κ = 0, where it is u.
    return origin + (abs(_primal(power)) < 1e-8 ? u * (1 + κu / 2) :
        expm1(κu) / power)
end

"""`log G'(r)`, the transform's log slope, which a density on the latent
response carries back to the recorded scale."""
@inline _response_logslope(r, origin::Real, power) =
    _is_linear_power(power) ? zero(r) : (power - 1) * log1p(r - origin)

"""Whether a power is the identity's, decided where it carries no derivative:
a free power at one is still a parameter to be differentiated."""
@inline _is_linear_power(power) = !(power isa ForwardDiff.Dual) && power == 1

"""The transform's origin: the floor where there is one, 0 otherwise."""
@inline _response_origin(lower::Real) = isfinite(lower) ? lower : zero(lower)

"""
    _response_inverse(z, origin, power)

The recorded scale at latent response `z`, `G^{-1}(z)`, for generation and the
reported moments. Where `z` lies beyond the transform's range the recorded value is
past the scale's end on that side, and the limits clip it.
"""
@inline function _response_inverse(z, origin::Real, power)
    _is_linear_power(power) && return z
    x = z - origin
    abs(power) < 1e-8 && return origin + expm1(x)
    base = 1 + power * x
    base > 0 || return power > 0 ? oftype(float(z), -Inf) : oftype(float(z), Inf)
    return origin + expm1(log(base) / power)
end

@inline _response_transform(r, origin::Real, s::_ResponseSpline) =
    origin + first(_rs_integral(s, log1p(r - origin)))

@inline function _response_logslope(r, origin::Real, s::_ResponseSpline)
    u = log1p(r - origin)
    return log(_rs_integral(s, u)[3]) - u
end

@inline _is_linear_power(::_ResponseSpline) = false

"""
`G^{-1}(z)` for a shaped transform: the `u` where the curve (`_rs_integral`)
reaches `z - origin`, by Newton steps kept inside a bracket on the primal
values, then one Newton step at `z`'s and the curve's own type, which carries
their derivatives. The curve is increasing with linear tails, so the bracket
doubles out to it.
"""
function _response_inverse(z, origin::Real, s::_ResponseSpline)
    target = z - origin
    sp = _primal(s)
    tp = Float64(_primal(target))
    tp == 0 && return origin + zero(target)
    lo, hi = 0.0, 0.0
    width = tp > 0 ? 1.0 : -1.0
    for _ in 1:200
        f = first(_rs_integral(sp, width))
        (tp > 0 ? f >= tp : f <= tp) && break
        tp > 0 ? (lo = width) : (hi = width)
        width *= 2
        isfinite(width) || return oftype(float(target), tp > 0 ? Inf : -Inf)
    end
    tp > 0 ? (hi = width) : (lo = width)
    v = (lo + hi) / 2
    for _ in 1:100
        f, _, g, _ = _rs_integral(sp, v)
        step = (tp - f) / g
        next = v + step
        if abs(step) <= 1e-14 * max(1.0, abs(v))
            v = next
            break
        end
        f < tp ? (lo = v) : (hi = v)
        v = lo < next < hi ? next : (lo + hi) / 2
    end
    f, _, g, _ = _rs_integral(s, v)
    return origin + expm1(v + (target - f) / g)
end

"""
    _censored_record(z, lower, upper, half, power)

What the instrument records for latent response `z`: back to the recorded scale
(`_response_inverse`), onto the grid of its half-width -- steps of twice it from
the floor -- and inside the limits. Generation's half of
`_response_interval`.
"""
@inline function _censored_record(z, lower, upper, half, power)
    origin = _response_origin(_primal(lower))
    r = _response_inverse(_primal(z), origin, _primal(power))
    h = _primal(half)
    if h > 0 && isfinite(r)
        step = 2 * h
        r = origin + round((r - origin) / step) * step
    end
    return min(max(r, _primal(lower)), _primal(upper))
end

"""
    _response_interval(y, lower, upper, half, power, atlower, atupper)

The interval of the latent response that recorded value `y` stands for, as
`(lo, hi)` with `nothing` for an open end: `[G(y - half), G(y + half))` inside
the limits, everything below `G(lower + half)` at the floor and above
`G(upper - half)` at the ceiling -- a 7-point item's bottom category is every
response below half a step, a slider's below half its finer one. With no
half-width the limits are the censoring limits themselves, as they always
were. Each end is held to the limits, so a value recorded nearer a limit than
the half-width does not reach past it.
"""
@inline function _response_interval(y::Real, lower, upper, half, power,
    atlower::Bool, atupper::Bool)
    origin = _response_origin(lower)
    lo = atlower ? nothing : _response_transform(
        atupper ? upper - half : max(y - half, lower), origin, power)
    hi = atupper ? nothing : _response_transform(
        atlower ? lower + half : min(y + half, upper), origin, power)
    return (lo, hi)
end

"""
    _log1mexp(x)

`log(1 - exp(x))` for `x <= 0`, by whichever of the two forms is accurate there.
"""
@inline _log1mexp(x::Real) = x > -log(oftype(float(x), 2)) ? log(-expm1(x)) :
    log1p(-exp(x))

"""
    _window_terms(lo, hi)

A standard normal restricted to `[lo, hi)`, `nothing` for an open end:
`(logZ, m, d, W, ra, rb, ma, mb, Wa, Wb)`, the log of its probability, its mean,
one minus its variance, its variance `W`, the density at each end over the
probability (zero at an open end), and the partials of the mean and of the
variance in `lo` and in `hi`. `logZ` moves by `-ra` and `rb`.

An open end is the inverse Mills ratio's (`_mills_terms`). A closed window is
reflected so that `lo + hi <= 0`, where `log Phi` keeps its accuracy, and takes
one of two forms, neither of which subtracts nearly equal numbers:

- The normal below `hi` is the window and the normal below `lo`, mixed in the
  proportions `1 - q` and `q = Phi(lo) / Phi(hi)`. So the window's mean and
  variance are those at `hi` less what the part below `lo` contributes, with
  `r = q / (1 - q)`.
- Where the window is narrow (`_WINDOW_NARROW`) `q` is near one and that loses
  digits as `1 / (hi - lo)^2`. There the density is nearly flat, and a
  six-point Gauss-Legendre rule over the window is exact to roundoff.
"""
@inline function _window_terms(lo, hi)
    if lo === nothing
        lΦ = _norm_logcdf(hi)
        λ, g, W, Λp = _mills_terms(hi, lΦ)
        o = zero(λ)
        return (lΦ, -λ, λ * g, W, o, λ, o, λ * g, o, -Λp)
    elseif hi === nothing
        lΦ = _norm_logcdf(-lo)
        λ, g, W, Λp = _mills_terms(-lo, lΦ)
        o = zero(λ)
        return (lΦ, λ, λ * g, W, λ, o, λ * g, o, Λp, o)
    end
    flip = lo + hi > 0
    a, b = flip ? (-hi, -lo) : (lo, hi)
    centre = (a + b) / 2
    half = (b - a) / 2
    if half <= _WINDOW_NARROW && -centre * half <= 10 * _WINDOW_NARROW
        S0 = S1 = S2 = zero(half)
        @inbounds for i in eachindex(_WINDOW_NODES)
            u = half * _WINDOW_NODES[i]
            e = _WINDOW_WEIGHTS[i] * exp(-u * (centre + u / 2))
            S0 += e
            S1 += e * u
            S2 += e * u * u
        end
        shift = S1 / S0                    # the mean less the centre
        W = S2 / S0 - shift * shift
        logZ = _norm_logpdf(centre) + log(half * S0)
        ra = exp(half * (centre - half / 2)) / (half * S0)
        rb = exp(-half * (centre + half / 2)) / (half * S0)
        m = centre + shift
        below = half + shift               # from the lower end to the mean
        above = half - shift
    else
        la = _norm_logcdf(a)
        lb = _norm_logcdf(b)
        λa, _, Wa, _ = _mills_terms(a, la)
        λb, gb, Wb, _ = _mills_terms(b, lb)
        q = exp(la - lb)
        r = inv(expm1(lb - la))
        gap = r * (λa - λb)
        logZ = lb + _log1mexp(la - lb)
        m = gap - λb
        W = Wb + r * (Wb - Wa) - q * (m + λa)^2
        ra = λa * r
        rb = λb * (1 + r)
        below = m - a
        above = gb - gap
    end
    ma = ra * below
    mb = rb * above
    va = -ra * (below * below - W)
    vb = rb * (above * above - W)
    # Reflecting swaps the ends, and the sign of the mean and of the variance's
    # partials.
    return flip ? (logZ, -m, 1 - W, W, rb, ra, mb, ma, -vb, -va) :
        (logZ, m, 1 - W, W, ra, rb, ma, mb, va, vb)
end

"""Half-width under which `_window_terms` integrates a closed window by its
six-point rule, where its centre times its half-width is under ten times
this."""
const _WINDOW_NARROW = 0.05

"""The six-point Gauss-Legendre rule on `[-1, 1]`."""
const _WINDOW_NODES = (-0.932469514203152, -0.6612093864662645,
    -0.23861918608319693, 0.23861918608319693, 0.6612093864662645,
    0.932469514203152)
const _WINDOW_WEIGHTS = (0.17132449237917036, 0.3607615730481386,
    0.46791393457269104, 0.46791393457269104, 0.3607615730481386,
    0.17132449237917036)

"""
    _interval_moments(lo, hi)

`(logZ, m, d)` for a standard normal restricted to `[lo, hi)`: the log of its
probability, its mean, and one minus its variance. `nothing` is an open end,
the censored case (`_window_terms`).
"""
@inline function _interval_moments(lo, hi)
    logZ, m, d, _, _ = _interval_terms(lo, hi)
    return (logZ, m, d)
end

"""
    _interval_terms(lo, hi)

`_interval_moments` and the density at each end over the probability,
`phi(lo) / Z` and `phi(hi) / Z` (zero at an open end), which its derivatives
are written in (`_censored_partials!`).
"""
@inline function _interval_terms(lo, hi)
    logZ, m, d, _, ra, rb, _, _, _, _ = _window_terms(lo, hi)
    return (logZ, m, d, ra, rb)
end

"""
    _censored_moments(ηbar, s, y, thresholds)

`(logZ, mean - ηbar, variance)` for a censored observation, in closed form.

A censored row is a Gaussian observation of a Gaussian state, so everything
the filter wants about it can be written down. The other kinds need quadrature
because a logistic or a Poisson likelihood against a Gaussian prior has no
elementary integral; this one does, and integrating it numerically was only
ever costing accuracy. Measured against the closed form, the 21 node rule was
1.1e-02 out at a predicted sd of 5 and 7.4e-02 at 20 -- the worst of the four
kinds, on the one where no approximation was needed at all.

Write `V = sd^2 + s^2` for the variance of the observation `y* = η + ε`, which
is what is actually observed or known to lie beyond a limit.

*Inside the limits* the observation is `y` itself. Its density is
`N(y; ηbar, sqrt(V))`, and the posterior is the usual precision-weighted
combination: the mean moves `s^2/V` of the way from the prior to the
observation and the variance is `s^2 sd^2 / V`.

*At a limit* only `y* <= lower` (or `y* >= upper`) is known. Then `(η, y*)` is
jointly Gaussian with covariance `s^2`, so conditioning on a one-sided event in
`y*` gives the truncated-normal moments through that covariance. With `b` the
standardised distance to the limit, on the side the mass is, and `lambda` the
inverse Mills ratio at `b`:

    logZ      = log Phi(b)
    mean      = ηbar -/+ (s^2 / sqrt(V)) lambda
    variance  = s^2 - (s^4 / V) (b lambda + lambda^2)

`b lambda + lambda^2` is one minus the truncated variance of a standard normal,
and it is the one place here that cancels: both terms grow like `b^2` while
their sum tends to one. At `b = -40` that is three digits of sixteen, which is
where deep censoring lives and is comfortably enough.

Nothing special is needed for a zero measurement standard deviation, which the
formulas reduce to a noiseless observation, or for an infinite limit on one
side, which `_censored_at` never reports as censored.

*With a response scale* (a RESPONSE matrix: `_censor_response`) each recorded
value is an interval of the latent response, `_response_interval`, and the
limits above are the open ends of that; a closed interval conditions on a
two-sided event in `y*` by the same algebra (`_interval_moments`). A value
recorded exactly is still a density, of the transformed value, with the
transform's slope.
"""
@inline function _censored_moments(ηbar::T, s::T, y::Real, thresholds) where {T}
    lower, upper, sd = _censor_limits(thresholds, T)
    half, power = _censor_response(thresholds, T)
    s2 = s * s
    V = sd * sd + s2
    rootV = sqrt(V)
    atlower = _censored_at(y, lower, false)
    atupper = _censored_at(y, upper, true)
    if !atlower && !atupper && !(_primal(half) > 0)
        origin = _response_origin(lower)
        deviation = _response_transform(T(y), origin, power) - ηbar
        z = deviation / rootV
        logZ = -z * z / 2 - log(rootV) - log(sqrt(2 * T(pi))) +
            _response_logslope(T(y), origin, power)
        return (logZ, deviation * s2 / V, s2 * sd * sd / V)
    end
    # The standardised interval, and the moments of the latent response
    # restricted to it; `m` is its mean and `d` one minus its variance, so the
    # state's conditional moments are the censored ones with `d` for
    # `b lambda + lambda^2`.
    lo, hi = _response_interval(y, lower, upper, half, power, atlower, atupper)
    logZ, m, d = _interval_moments(lo === nothing ? nothing : (lo - ηbar) / rootV,
        hi === nothing ? nothing : (hi - ηbar) / rootV)
    offset = (s2 / rootV) * m
    variance = s2 - (s2 * s2 / V) * d
    return (logZ, offset, max(variance, zero(variance)))
end

"""
    _censored_partials!(J, a, s, y, thresholds)

`_censored_moments(a, s, y, thresholds)` with its partials written into `J`
by hand, as `_binary_moment_jacobian` lays them out: rows `logZ`, mean offset
and variance; columns `a`, `b = s^2`, then the extras, of which the standard
deviation (3), the half-width (4) and the power (5) are read
(`_extras_read`). Returns `(logZ, offset, variance, true)`.

The moments of a standard normal restricted to `[α, β)` move with its ends as
`d logZ = rb dβ - ra dα`, `d m = rb (β - m) dβ + ra (m - α) dα` and
`d (1 - var) = rb (var - (β - m)^2) dβ + ra ((m - α)^2 - var) dα`, with `ra`
and `rb` the density at each end over the probability (`_interval_terms`).
The ends are `(G(r) - a) / sqrt(V)`, `V = sd^2 + b`, where `G` is the response
transform (`_response_transform`) and `r` is set by the record and the
half-width (`_response_interval`). A value recorded exactly is a Gaussian
density of `G(y)`. The derivative of `max(y - half, lower)` at a tie is the
limit's, zero, as forward mode's ordering of duals (`_censored_at`) also takes
it.

This replaced forward mode through `_binary_moment_dual!`: a dual of the
row's reads carried over the filter's own type, which inside the Laplace
curvature was a dual of duals of duals, and a type no workload model compiled.
On the affect pilot that compile was 86 s of every session's first
evaluation (`review/PRECOMPILE-curvature-width-2026-10-26.md`).
"""
function _censored_partials!(J::AbstractMatrix{T}, a::T, s::T, y::Real,
    thresholds) where {T}
    n = length(thresholds)
    lower, upper, sd = _censor_limits(thresholds, T)
    half, power = _censor_response(thresholds, T)
    # The power is read, and so differentiated, only with a response scale;
    # then it takes the general transform even at one, as a seeded dual did.
    response = n >= 5
    s2 = s * s
    sd2 = sd * sd
    V = sd2 + s2
    rootV = sqrt(V)
    atlower = _censored_at(y, lower, false)
    atupper = _censored_at(y, upper, true)
    origin = _response_origin(lower)
    if !atlower && !atupper && !(_primal(half) > 0)
        g, _, gκ = _response_partials(y, origin, power, response)
        dev = g - a
        z = dev / rootV
        u = response ? log1p(y - origin) : zero(T)
        logZ = -z * z / 2 - log(rootV) - log(sqrt(2 * T(pi))) +
            (response ? _censored_logslope(power, u) : zero(T))
        LV = (z * z - 1) / (2 * V)
        J[1, 1] = dev / V
        J[1, 2] = LV
        J[2, 1] = -s2 / V
        J[2, 2] = dev * sd2 / (V * V)
        J[3, 2] = (sd2 / V)^2
        if n >= 3
            J[1, 5] = 2 * sd * LV
            J[2, 5] = -2 * sd * dev * s2 / (V * V)
            J[3, 5] = 2 * sd * (s2 / V)^2
        end
        if response
            J[1, 7] = -dev / V * gκ + _censored_logslope_power(power, u)
            J[2, 7] = s2 / V * gκ
        end
        # A shaped transform's knot values (columns 8 on), as the power's.
        power isa _ResponseSpline &&
            _rs_knot_partials!(J, 7, -dev / V, s2 / V, zero(T), power, u, true)
        return (logZ, dev * s2 / V, s2 * sd2 / V, true)
    end
    # The interval's ends on the latent response, as `_response_interval`
    # places them, with their derivatives in the half-width and the power.
    rlo = atupper ? upper - half : y - half > lower ? y - half : lower
    rhi = atlower ? lower + half : y + half < upper ? y + half : upper
    lo, lo_h, lo_κ = atlower ? (zero(T), zero(T), zero(T)) :
        _censored_end(rlo, atupper || y - half > lower ? -1 : 0, origin, power,
            response, T)
    hi, hi_h, hi_κ = atupper ? (zero(T), zero(T), zero(T)) :
        _censored_end(rhi, atlower || y + half < upper ? 1 : 0, origin, power,
            response, T)
    α = (lo - a) / rootV
    β = (hi - a) / rootV
    logZ, m, d, ra, rb = _interval_terms(atlower ? nothing : α, atupper ? nothing : β)
    var = 1 - d
    # Each moment's derivatives in α and β (an open end's ratio is zero), and
    # the ends' in `a`, in `V` (so `b`, and `sd` at `2 sd`), in the half-width
    # and in the power.
    L = (-ra, rb)
    M = (atlower ? zero(T) : ra * (m - α), atupper ? zero(T) : rb * (β - m))
    D = (atlower ? zero(T) : ra * ((m - α)^2 - var),
        atupper ? zero(T) : rb * (var - (β - m)^2))
    ea = (-1 / rootV, -1 / rootV)
    eV = (atlower ? zero(T) : -α / (2 * V), atupper ? zero(T) : -β / (2 * V))
    eh = (lo_h / rootV, hi_h / rootV)
    eκ = (lo_κ / rootV, hi_κ / rootV)
    c1 = s2 / rootV
    c2 = s2 * s2 / V
    variance = s2 - c2 * d
    LV, MV, DV = _censored_chain(L, eV), _censored_chain(M, eV), _censored_chain(D, eV)
    J[1, 1] = _censored_chain(L, ea)
    J[1, 2] = LV
    J[2, 1] = c1 * _censored_chain(M, ea)
    J[2, 2] = (2 * V - s2) / (2 * V * rootV) * m + c1 * MV
    clamped = variance < zero(variance)
    if !clamped
        J[3, 1] = -c2 * _censored_chain(D, ea)
        J[3, 2] = 1 - (2 * s2 / V - c2 / V) * d - c2 * DV
    end
    if n >= 3
        J[1, 5] = 2 * sd * LV
        J[2, 5] = -s2 * sd / (V * rootV) * m + c1 * 2 * sd * MV
        clamped || (J[3, 5] = 2 * sd * c2 / V * d - c2 * 2 * sd * DV)
    end
    if response
        J[1, 6] = _censored_chain(L, eh)
        J[2, 6] = c1 * _censored_chain(M, eh)
        J[1, 7] = _censored_chain(L, eκ)
        J[2, 7] = c1 * _censored_chain(M, eκ)
        if !clamped
            J[3, 6] = -c2 * _censored_chain(D, eh)
            J[3, 7] = -c2 * _censored_chain(D, eκ)
        end
    end
    if power isa _ResponseSpline
        atlower || _rs_knot_partials!(J, 7, L[1] / rootV, c1 * M[1] / rootV,
            clamped ? zero(T) : -c2 * D[1] / rootV, power, log1p(rlo - origin), false)
        atupper || _rs_knot_partials!(J, 7, L[2] / rootV, c1 * M[2] / rootV,
            clamped ? zero(T) : -c2 * D[2] / rootV, power, log1p(rhi - origin), false)
    end
    return (logZ, c1 * m, max(variance, zero(variance)), true)
end

"""The log slope of the response transform at `u = log(1 + y - origin)`."""
@inline _censored_logslope(power, u) = (power - 1) * u
@inline _censored_logslope(s::_ResponseSpline, u) = log(_rs_integral(s, u)[3]) - u

"""The log slope's derivative in the power: `u` for the power transform."""
@inline _censored_logslope_power(power, u) = u
@inline function _censored_logslope_power(s::_ResponseSpline, u)
    _, _, g, gp = _rs_integral(s, u)
    return gp / g
end

"""A moment's derivative through the two ends: `Q[1] x[1] + Q[2] x[2]`."""
@inline _censored_chain(Q::NTuple{2}, x::NTuple{2}) = Q[1] * x[1] + Q[2] * x[2]

"""
    _censored_end(r, dr, origin, power, general, T)

An interval end on the latent response, `G(r)`, with its derivatives in the
half-width (`r` moves `dr` with it) and in the power, as `T`.
"""
@inline function _censored_end(r, dr::Int, origin, power, general::Bool, ::Type{T}) where {T}
    g, gr, gκ = _response_partials(r, origin, power, general)
    return (convert(T, g), convert(T, dr * gr), convert(T, gκ))
end

"""
    _response_partials(r, origin, power, general)

`_response_transform(r, origin, power)` and its derivatives in `r` and in the
power. With `general` false the transform is the identity and the power is
not read.
"""
@inline function _response_partials(r, origin::Real, power, general::Bool)
    general || return (r, one(r), zero(r))
    u = log1p(r - origin)
    κu = power * u
    slope = exp((power - 1) * u)
    if abs(_primal(power)) < 1e-8
        return (origin + u * (1 + κu / 2), slope, u * u / 2)
    end
    e = expm1(κu)
    return (origin + e / power, slope, (u * (e + 1) - e / power) / power)
end

@inline function _response_partials(r, origin::Real, s::_ResponseSpline, general::Bool)
    u = log1p(r - origin)
    f, fp, g, _ = _rs_integral(s, u)
    return (origin + f, g * exp(-u), fp)
end

"""
    _mode_start(ηbar, y, thresholds, kind)

Where the mode iteration begins, as an offset from `ηbar`: the prior mean moved
to where this observation's own likelihood puts its mass.

Starting at `ηbar` is starting wherever the prior happens to be, which for an
observation the predicted state makes improbable is arbitrarily far from the
answer. The line search will still get there, but it gets there by halving, and
the distance it has to cover is then set by the prior rather than by the
likelihood. Projecting first does that part in closed form and leaves a
distance the logistic sets, which is a few units whatever `s` is.

Every kind that reaches the iteration, in one place. The count case has had
such a start since its own mode solve was fixed, and ordinal and binary got one
when the same failure was found there. Censored is absent because it does not
come here at all: it is solved in closed form by `_censored_moments`.

Written as branches on the observation rather than as a `clamp` against
infinities, so that no infinity meets a dual number: an infinite partial times
a zero is the NaN that travels silently.
"""
@inline function _mode_start(ηbar::T, y::Real, thresholds, kind::Int) where {T}
    if kind == CTSEM_OBS_COUNT
        # The likelihood's own mode, `log(y + 1/2)`. The half keeps `y = 0`
        # finite, which is the commonest observation in floor-heavy count data
        # and the corner a bare `log y` start sent back to `ηbar`.
        return log(T(y) + T(0.5)) - ηbar
    end
    if kind == CTSEM_OBS_ORDINAL && !isempty(thresholds)
        n = length(thresholds)
        k = Int(y)
        k <= 1 && return min(zero(T), thresholds[1] - ηbar)
        k > n && return max(zero(T), thresholds[n] - ηbar)
        lo = thresholds[k - 1] - ηbar
        hi = thresholds[k] - ηbar
        return min(max(zero(T), lo), hi)
    end
    # Binary, whose cut is at zero: the band is above it for a one and below it
    # for a zero.
    return y > 0.5 ? max(zero(T), -ηbar) : min(zero(T), -ηbar)
end

"""
    _mode_objective(ηbar, precision, offset, y, thresholds, kind)

`log N(η; ηbar, s²) + log P(y | η)` at `η = ηbar + offset`, up to a constant.

What the line search compares. The prior term is written from the offset rather
than from `η - ηbar`, for the reason `_binary_mode` writes its gradient that
way: the two differ by a cancellation when the prior is tight.
"""
@inline _mode_objective(ηbar::T, precision::T, offset::T, y::Real, thresholds,
    kind::Int) where {T} =
    -offset * offset * precision / 2 +
        _category_loglikelihood(ηbar + offset, y, thresholds, kind)

"""
    _newton_gain(gradient, step)

How much objective one Newton step is predicted to gain: `g² / 2M`, which for a
`step` of `g / M` is `g * step / 2`.

The scalar twin of `_laplace_stationary_gain`, deliberately the same quantity
written the same way, so that the two mode solves in this package declare
convergence by one rule rather than by two. The argument for preferring it to a
bound on the gradient is written out at `_laplace_inner_tolerance`: a gradient
bound asks for a number of digits that depends on how large the objective
happens to be, while the predicted gain is in the units of the value and
survives a reparameterisation of the thing being solved for.
"""
@inline function _newton_gain(gradient::T, step::T) where {T}
    gain = gradient * step / 2
    isfinite(gain) ? abs(gain) : T(Inf)
end

"""
    _mode_tolerance(value)

How much predicted gain the mode solve may leave unclaimed.

Relative to the value with an absolute floor, as `_laplace_inner_tolerance` is
and for the same reason. The mode places a quadrature rule rather than being
reported, and the rule's own error at these node counts is far above this when
the mode is right, so asking for more is asking for precision the answer does
not carry.
"""
@inline _mode_tolerance(value::T) where {T} = T(1e-12) * (one(T) + abs(value))

"""
    _binary_mode(ηbar, s2, y, thresholds, kind)

`(mode - ηbar, curvature, converged)` of `log N(η; ηbar, s²) + log P(y | η)`,
`converged` saying whether the solve on values reached the mode. The analytic
partials of the rule (`_binary_quadrature`) are the implicit function theorem's
and hold only where it did.

The *offset* rather than the mode, because everything downstream wants the
offset and forming it by subtraction afterwards throws away exactly the digits
that matter. When the prior is tight the mode sits a hair from `ηbar`, and
`mode - ηbar` computed from two numbers of order `ηbar` keeps only the digits
`ηbar` has to spare.

Strictly concave -- the prior contributes `-1/s²` and the observation a
non-positive term, since both the Bernoulli likelihood and a difference of
logistic CDFs are log-concave. Concavity makes the mode unique; it does not on
its own make undamped Newton find it, and the argument that used to stand here
-- that a score bounded by one bounds the step -- had the implication
backwards. A Newton step is `gradient / curvature`, so a bounded score with a
*vanishing* information is the dangerous combination, not a safe one: it is
what makes the step `±s²`. What bounds it is the line search below, which
takes a step only when it improves the objective; `_mode_start` then shortens
the journey rather than making it safe.

# Under differentiation

The iteration runs on values alone (the observation's too, which the reverse
pass carries as a dual), and then `_mode_polish_steps(T)` undamped Newton steps
from its mode, in the caller's arithmetic, take the mode to working precision
and give its partials: the implicit function theorem, as
`_laplace_dual_unit_mode` takes it. Every evaluation, differentiated or not,
centres the rule on that same point, so the reverse pass differentiates exactly
what the forward pass computed. Iterating in duals instead carried every
partial through every trial of the line search. A solve that used its whole
budget is iterated in the caller's arithmetic, as before.
"""
@inline function _binary_mode(ηbar::T, s2::T, y::Real, thresholds,
    kind::Int) where {T}
    τ = _carries_derivatives(T) ? _primals(thresholds) : thresholds
    # Where `T` carries derivatives both solves are calls. The solve on values
    # is the same Float64 code at every dual type, and the solve in `T` runs
    # only where that one used its budget. Inlined, both were copied into every
    # dual instance of the rules that inline this function: the engine's image
    # was 180 MB larger and its build peaked about 1.4 GB higher, and the rules
    # were no faster (dev1 and dev4, 2026-12-18). On values the solve stays
    # inline, where a call cost up to 1% of an observation's rule.
    base, curvature, converged = _carries_derivatives(T) ?
        (@noinline _binary_mode_solve(_primal(ηbar), _primal(s2), _primal(y),
            τ, kind)) :
        _binary_mode_solve(_primal(ηbar), _primal(s2), _primal(y), τ, kind)
    if !converged
        _carries_derivatives(T) || return (base, curvature, false)
        offset, curvature, _ = @noinline _binary_mode_solve(ηbar, s2, y,
            thresholds, kind)
        return (offset, curvature, false)
    end
    precision = inv(s2)
    offset = convert(T, base)
    for _ in 1:_mode_polish_steps(T)
        score, information = _category_score(ηbar + offset, y, thresholds,
            kind)
        offset += (score - offset * precision) / (precision + information)
    end
    _, information = _category_score(ηbar + offset, y, thresholds, kind)
    return (offset, precision + information, true)
end

"""
    _mode_polish_steps(T)

Newton steps from a converged mode: two, which take its value to working
precision, or the smallest `n` with `2^n` above `T`'s depth of dual nesting if
that is more, which makes every partial exact. Each step squares the error, a
sum of nilpotents once the value is exact, and a product of more of them than
`T` has layers is zero. The same count for every depth up to three is what
keeps a plain evaluation's value and a differentiated one's value part equal.
"""
@inline function _mode_polish_steps(::Type{T}) where {T}
    depth = _ctsem_dual_depth(T)
    steps = 2
    while (1 << steps) <= depth
        steps += 1
    end
    return steps
end

"""
    _binary_mode_solve(ηbar, s2, y, thresholds, kind)

`(offset, curvature, converged)`: the iteration `_binary_mode` describes, in
the arithmetic of its arguments; not converged only when it used its budget.
"""
@inline function _binary_mode_solve(ηbar::T, s2::T, y::Real, thresholds,
    kind::Int) where {T}
    precision = inv(s2)
    offset = _mode_start(ηbar, y, thresholds, kind)
    value = _mode_objective(ηbar, precision, offset, y, thresholds, kind)
    score, information = _category_score(ηbar + offset, y, thresholds, kind)
    curvature = precision + information
    converged = false
    @inbounds for _ in 1:_CTSEM_MODE_MAXITER[]
        # `-offset * precision`, not `-(η - ηbar) * precision`: the prior's
        # score is exact this way rather than a difference of two numbers of
        # order ηbar.
        gradient = -offset * precision + score
        step = gradient / curvature
        if _newton_gain(gradient, step) <= _mode_tolerance(value)
            converged = true
            break
        end
        # Concavity makes the Newton direction an ascent direction; it does not
        # make the Newton *step* an improvement, and that distinction is the
        # whole history of this function. An undamped step is
        # `gradient / curvature`, so wherever the likelihood contributes no
        # curvature -- an over-predicted zero for a count, a category the
        # predicted state makes improbable for an ordinal or a binary -- the
        # only curvature left is the prior's `1/s²` and the step is the
        # gradient times `s²`. That overshoots, the score flips sign, and the
        # iteration oscillates rather than converging. It was patched twice,
        # with a per-kind cap and a per-kind iteration budget, before a line
        # search replaced both: a step is taken when it improves the objective
        # and halved when it does not, which needs nothing chosen per kind and
        # cannot oscillate.
        scale = one(T)
        accepted = false
        for _ in 1:_CTSEM_MODE_BACKTRACKS
            candidate = offset + scale * step
            trial = _mode_objective(ηbar, precision, candidate, y, thresholds,
                kind)
            if isfinite(trial) && trial >= value
                offset = candidate
                value = trial
                score, information = _category_score(ηbar + offset, y,
                    thresholds, kind)
                curvature = precision + information
                accepted = true
                break
            end
            scale /= 2
        end
        # No scale of an ascent direction improved the value, so what is left
        # to gain has fallen below the objective's own roundoff. That is what
        # being at a mode looks like in floating point, and it is the
        # conclusion `_laplace_newton_unit_mode` reaches from the same evidence.
        if !accepted
            converged = true
            break
        end
    end
    return (offset, curvature, converged)
end

"""
    _category_loglikelihood(η, y, thresholds, kind)

`log P(y | η)` for an ordinal observation under the cumulative logit model:

    P(y <= k | η) = inv_logit(τ_k - η)

so category `k` has probability `inv_logit(τ_k - η) - inv_logit(τ_{k-1} - η)`,
with `τ_0 = -Inf` and `τ_K = +Inf`. Binary is the two-category case with a
single threshold at zero, and gives `inv_logit(η)` for a one -- which is why
`thresholds` being empty means binary and needs no separate code path.

In logs, with `log F(z) = -log1p_exp(-z)`, because a category probability
underflows to zero once the linear predictor is a few hundred away from the
threshold that bounds it, which an optimiser reaches while its parameters are
still poor; the probability form then makes the whole observation impossible
and the row invalid, where the log form is merely a large negative number. On
one 25-subject Laplace fit that difference was 38 of 78 trial points whose
inner mode solve had nothing to work with.

Written as a product of tails rather than as a difference of CDFs: at large
`|η|` one CDF rounds to one and the difference to zero, losing the category's
probability entirely, and as the gap between two thresholds closes the
difference loses its significant digits long before the probability itself
stops being representable. The product form has neither problem -- see
`_category_score`, which needs the same identity for its derivatives.
"""
@inline function _category_loglikelihood(η::T, y::Real, thresholds,
    kind::Int) where {T}
    kind >= CTSEM_OBS_MIXED && return _mixture_loglikelihood(η, y, thresholds, kind)
    kind == CTSEM_OBS_WIENER && return _wiener_loglikelihood(η, y, thresholds)
    if kind == CTSEM_OBS_COUNT
        # `y η - λ - log y!`. The clamp matches `_category_score`: the two have
        # to describe the same function or the mode solve chases a likelihood
        # the quadrature is not integrating.
        λ = exp(min(η, T(_CTSEM_COUNT_MAX_LOG_RATE[])))
        return T(y) * η - λ - T(_log_factorial(y))
    end
    if kind == CTSEM_OBS_CENSORED
        lower, upper, sd = _censor_limits(thresholds, T)
        half, power = _censor_response(thresholds, T)
        # An observation at or beyond a limit is the probability of being there
        # at all; one inside is the ordinary Gaussian density, or with a
        # half-width the probability of its interval (`_response_interval`).
        # Compared with `<=` and `>=` so a value sitting exactly on the limit
        # counts as censored, which is how censored data is recorded.
        atlower = _censored_at(y, lower, false)
        atupper = _censored_at(y, upper, true)
        if !atlower && !atupper && !(_primal(half) > 0)
            origin = _response_origin(lower)
            z = (_response_transform(T(y), origin, power) - η) / sd
            return -z * z / 2 - log(sd) - log(sqrt(2 * T(pi))) +
                _response_logslope(T(y), origin, power)
        end
        lo, hi = _response_interval(y, lower, upper, half, power, atlower, atupper)
        logZ, _, _ = _interval_moments(lo === nothing ? nothing : (lo - η) / sd,
            hi === nothing ? nothing : (hi - η) / sd)
        return logZ
    end
    if kind == CTSEM_OBS_BINARY || isempty(thresholds)
        # Two, three and four parameter logistic in one expression. With
        # `P(y=1) = c + (d-c)F(η)` both responses are a constant plus a
        # multiple of the plain logistic term -- `c` and `d-c` for a one,
        # `1-d` and `d-c` for a zero -- so the same two lines cover all of
        # them, and the plain binary case is `c = 0, d = 1` where the constant
        # drops out. Added in log space because the constant is legitimately
        # zero there and the logistic term legitimately underflows.
        length(thresholds) >= 2 || return y > 0.5 ? -log1p_exp(-η) :
            -log1p_exp(η)
        c, d = _binary_asymptotes(thresholds, T)
        flat = y > 0.5 ? c : one(c) - d
        logF = y > 0.5 ? -log1p_exp(-η) : -log1p_exp(η)
        span = d - c
        # A crossed pair, `c > d`, is the same curve reflected rather than a
        # degenerate one: the probability still lies between the two, so it is
        # formed directly where `log(span)` has no meaning.
        span > zero(span) || return log(flat + span * exp(logF))
        return _logaddexp(log(flat), log(span) + logF)
    end
    k = Int(y)
    n = length(thresholds)
    k <= 1 && return -log1p_exp(η - thresholds[1])
    k > n && return -log1p_exp(thresholds[n] - η)
    gap = thresholds[k] - thresholds[k - 1]
    gap > zero(gap) || return T(-Inf)
    return -log1p_exp(thresholds[k - 1] - η) - log1p_exp(η - thresholds[k]) +
        log(-expm1(-gap))
end

"""
    _log1p_exp_logistic(x)

`(log1p_exp(x), F(x))`, the second being the first's derivative, from one
exponential. The first is `log1p_exp`'s own expression, so it is the same
number to the bit.
"""
@inline function _log1p_exp_logistic(x::Real)
    if x > zero(x)
        E = exp(-x)
        return (x + log1p(E), inv(one(E) + E))
    end
    E = exp(x)
    return (log1p(E), E / (one(E) + E))
end

"""
    _category_parts(η, y, thresholds, kind, k, gapterm)

`(log P(y | η), A, B)` for a kind the rule integrates, with the slope written
as two pieces, `d log P/dη = A - B`, which is what the rule's analytic partials
accumulate (`_binary_quadrature`). For the logistic kinds `A = F(τ_lo - η)` and
`B = F(η - τ_hi)`, zero where that threshold does not exist -- a binary one is
the top category of a threshold at zero, a binary zero the bottom one -- and the
thresholds' own partials are `-A - g'` and `B + g'`, with `g'` the slope of the
interior category's gap term `gapterm`. For a count, which has no thresholds,
`A` is the whole slope `y - rate` (the rate is zero past the clamp, where the
likelihood is linear) and `B` zero: `y` and the rate are close wherever the
posterior has mass, and their difference is taken node by node rather than
between two sums.

The log likelihood is `_category_loglikelihood`'s, and the interior category's
the node sum's, to the bit.
"""
@inline function _category_parts(η::T, y::Real, thresholds, kind::Int, k::Int,
    gapterm) where {T}
    if kind == CTSEM_OBS_COUNT
        cap = T(_CTSEM_COUNT_MAX_LOG_RATE[])
        λ = exp(min(η, cap))
        return (T(y) * η - λ - T(_log_factorial(y)),
            T(y) - (η < cap ? λ : zero(T)), zero(T))
    end
    if kind == CTSEM_OBS_BINARY || isempty(thresholds)
        if y > 0.5
            l, A = _log1p_exp_logistic(-η)
            return (-l, A, zero(A))
        end
        l, B = _log1p_exp_logistic(η)
        return (-l, zero(B), B)
    end
    n = length(thresholds)
    if k <= 1
        l, B = _log1p_exp_logistic(η - thresholds[1])
        return (-l, zero(B), B)
    elseif k > n
        l, A = _log1p_exp_logistic(thresholds[n] - η)
        return (-l, A, zero(A))
    end
    l1, A = _log1p_exp_logistic(thresholds[k - 1] - η)
    l2, B = _log1p_exp_logistic(η - thresholds[k])
    return (-l1 - l2 + gapterm, A, B)
end

"""
    _as_scalar_type(T, thresholds)

The thresholds as element type `T`.

The two derivative helpers each differentiate one of `_binary_moments`' two
kinds of argument while holding the other fixed, so they call it with a dual
predictor and plain thresholds, or the reverse. Resolving that by promotion
does not work: under `intoverpop='laplace'` the fixed side is *already* a dual
carrying the Laplace seed tags, ForwardDiff's `promote_rule` has to order two
unrelated tags to combine them, and it throws rather than guess. Converting
instead needs no ordering -- widening a value into a dual is always defined --
and each caller knows which side is which.

The `Tuple{}` method is what keeps a binary observation free of all of it.
"""
@inline _as_scalar_type(::Type{T}, thresholds) where {T} = T.(thresholds)
@inline _as_scalar_type(::Type{T}, thresholds::Tuple{}) where {T} = thresholds

"""
    _binary_moments(ηbar, s, y, nodes, weights, thresholds, kind)

`(logZ, mean - ηbar, variance)` of `η` given one categorical observation.

# Why the mean comes back as an offset, and the variance about the mode

The filter never wants the posterior mean; it wants `(mean - ηbar)/s²`, and it
wants `(1 - variance/s²)/s²`. Both are differences that vanish as `s²` does,
and computing them from a mean and a variance of order one destroys them.

The variance is the worse of the two. Accumulated as `E[η²] - E[η]²` it is a
difference of two numbers near `ηbar²`, so it carries a relative error of about
`eps * ηbar²/v`; when `v` is `1e-8` and `ηbar` is `0.3` that is one part in
`4e-9`, and `1 - v/s²` -- itself of size `v * h` -- comes out with no correct
digits at all. Measured before this change, on a real fit's numbers: at
`s² = 1e-8` the covariance shrink came out as `1.024` where the answer is
`0.439`, and at `1e-10` as **`-2215`**. A negative shrink makes the filter
*widen* the covariance on an observation, which is not an approximation of
anything.

Accumulating the second moment about the mode instead, and the first as an
offset from `ηbar`, removes both cancellations: the quantities summed are the
small ones to begin with. A near-zero `T0VAR` is an ordinary place for an
optimizer to look, so this is not a corner case -- it was reached on eight of
ten starting draws of a 25-subject fit, and the Laplace route, which
differentiates all of this twice more, turned it into NaN gradients and a
line search with nothing left to accept.

Adaptive Gauss-Hermite: the rule is centred on the mode of the scalar posterior
and scaled by its curvature, so the integrand it sees is close to the Gaussian
the rule is exact for. A fixed rule centred on the prior instead sees
`inv_logit(ηbar + √2 s t)`, which becomes a step in `t` as `s` grows -- and a
polynomial rule converges slowly on a step, which is precisely where the
measured error was. Centring on the mode moves that failure out but does not
remove it: once `s` is several times the step's width the mode-centred rule's
nodes straddle the step too, so a binary or ordinal observation is integrated
in the logistic variable there (`_binary_quadrature`).

`_gauss_hermite` returns physicists' nodes, so `∫f(t)e^{-t²}dt ≈ Σ wᵢf(tᵢ)`;
re-centring turns that into `∫h(η)dη ≈ √2σ̂ Σ wᵢ exp(tᵢ²) h(η̂ + √2σ̂tᵢ)`.
"""
@inline function _binary_moments(ηbar::T, s::T, y::Real, nodes, weights,
    thresholds, kind::Int) where {T}
    # A row with mixture components (component_mixture.jl), before the floor:
    # its components take their own dispersion and floor.
    kind >= CTSEM_OBS_MIXED &&
        return _mixture_moments(ηbar, s, y, nodes, weights, thresholds, kind)
    s2 = s * s
    # A degenerate prior in this direction: `η` is known exactly, so the
    # observation contributes its likelihood at that point and moves nothing.
    if !(s2 > T(_CTSEM_MIN_VARIANCE[]))
        return (_category_loglikelihood(ηbar, y, thresholds, kind),
            zero(T), zero(T))
    end
    # Three strategies, chosen by what the observation is rather than by how
    # hard it looks. Closed form where one exists, a mixture where the
    # likelihood is a combination of things that have one, and the rule only
    # for what is left.
    kind == CTSEM_OBS_CENSORED &&
        return _censored_moments(ηbar, s, y, thresholds)
    kind == CTSEM_OBS_WIENER &&
        return _wiener_moments(ηbar, s, y, thresholds)
    kind == CTSEM_OBS_BINARY && length(thresholds) >= 2 &&
        return _asymptote_moments(ηbar, s, y, nodes, weights, thresholds)
    return _binary_quadrature(ηbar, s, y, nodes, weights, thresholds, kind)
end

"""
    _asymptote_moments(ηbar, s, y, nodes, weights, thresholds)

`(logZ, mean - ηbar, variance)` for a binary item with asymptotes, as a
mixture rather than as one integral.

A three or four parameter logistic likelihood is not log-concave in `η`. For a
correct response `P = c + (1-c)F(η)` is a constant plus an increasing bounded
term, so `log P` is convex and then concave, and against a wide enough prior
the posterior has two modes -- measured at 10 items with `a = 1.7` and
`c = 0.2`, two maxima for any prior mean below about -4.3, separated by as
much as ten units and by as little as 0.01 of log posterior. Everything in the
quadrature path assumes one mode: the solve is claimed globally convergent
because the objective is concave, and the rule is centred on *the* mode. Handed
a bimodal posterior it would centre on whichever mode it found and integrate
the wrong bump, silently, which is the failure this file has already had once.

None of that has to be faced, because the likelihood is a mixture before it is
anything else. `P(y|η) = A + B q(y|η)`, with `q` the plain logistic term and

    A = c,      B = d - c      for a correct response
    A = 1 - d,  B = d - c      for an incorrect one

so the posterior is a two component mixture of the *prior* -- which is known in
closed form and needs no integration at all -- and the *plain binary
posterior*, which is log-concave and is exactly what the rule already handles
well. Integrating the components separately and combining their moments is
algebraically identical to integrating the lump, and every piece of it is
unimodal. Checked against direct integration of the three parameter posterior
on a fine grid, including at prior means where that posterior is bimodal:
agreement to 1e-11, which is the grid's own error.

The moments combine in offset coordinates, relative to `ηbar`, rather than as
absolute means. The prior component contributes an offset of exactly zero and a
variance of `s^2`; forming the same thing from absolute first and second
moments would subtract two numbers of order `ηbar^2`, which is the cancellation
`_binary_quadrature` accumulates about the mode to avoid.
"""
@inline function _asymptote_moments(ηbar::T, s::T, y::Real, nodes, weights,
    thresholds) where {T}
    c, d = _binary_asymptotes(thresholds, T)
    logZq, offsetq, varq = _binary_quadrature(ηbar, s, y, nodes, weights, (),
        CTSEM_OBS_BINARY)
    logZ, offset, variance, _ = _asymptote_mix(T, logZq, offsetq, varq, s * s, y, c, d)
    return (logZ, offset, variance)
end

"""
    _asymptote_mix(T, logZq, offsetq, varq, s2, y, c, d)

`_asymptote_moments`' mixture of the prior (variance `s2`) and the plain
binary posterior `(logZq, offsetq, varq)`, for asymptotes `(c, d)`:
`(logZ, offset, variance, w)`, `w` the plain component's weight. One for the
values and their partials (`_asymptote_partials!`), so the two compute the
same numbers.
"""
@inline function _asymptote_mix(::Type{T}, logZq, offsetq, varq, s2, y::Real, c,
    d) where {T}
    flat = y > 0.5 ? c : one(c) - d
    span = d - c
    if span > zero(span)
        logspan = log(span) + logZq
        logZ = _logaddexp(log(flat), logspan)
        isfinite(logZ) || return (T(-Inf), zero(T), s2, zero(T))
        # The weight on the logistic component. Taken as a ratio of logarithms
        # so that a vanishing `flat` gives exactly one rather than `0/0`.
        w = exp(logspan - logZ)
    else
        # A crossed pair, `c > d`: the curve reflected, which the two cells
        # are free to reach because neither is bounded by the other. The total
        # is still positive -- at least `min(d, 1-c)`, since the logistic term
        # is at most one -- but the logistic component's weight is negative,
        # so it is formed directly rather than in logs. The moment formulas
        # below hold for a signed weight, being those of a positive density;
        # at `span = 0` the weight is zero and the posterior is the prior.
        Zq = exp(logZq)
        Z = flat + span * Zq
        Z > zero(Z) || return (T(-Inf), zero(T), s2, zero(T))
        logZ = log(Z)
        w = span * Zq / Z
    end
    offset = w * offsetq
    second = (one(w) - w) * s2 + w * (varq + offsetq * offsetq)
    return (logZ, offset, max(second - offset * offset, zero(second)), w)
end

"""
    _asymptote_partials!(J, a, s, y, nodes, weights, thresholds)

`_asymptote_moments` at `ηbar = a` with its exact partials written into `J`
(rows `logZ`, offset and variance; columns `a`, `b = s^2` and the two
asymptotes), and a fourth return, `false` where the plain posterior's rule
could not take them and forward mode has to (`_binary_quadrature`'s mode
solve used its budget). The plain component's partials come from the rule,
written into `J`'s first two columns and read before they are overwritten,
and reach the mixture through its weight `w = (d - c) Zq / Z` by the chain
rule; the asymptotes move only the flat part and the span.

In place of forward mode (`_binary_moment_dual!`), which every observation
of an asymptote item took behind `_ctsem_barrier`: a dynamic call each, and at
a session's first fit of such a model a compile of forward mode through the
rule, which no precompile workload model reaches -- 400 s of compile against
6 s for the same model without an asymptote (dev3,
`scripts/precompile-build/asym_first_fit.R`).
"""
@inline function _asymptote_partials!(J::AbstractMatrix{T}, a::T, s::T, y::Real, nodes,
    weights, thresholds) where {T}
    s2 = s * s
    c, d = _binary_asymptotes(thresholds, T)
    logZq, offq, varq, ok = _binary_quadrature(a, s, y, nodes, weights, (),
        CTSEM_OBS_BINARY, J)
    ok || return (T(-Inf), zero(T), zero(T), false)
    logZ, offset, variance, w = _asymptote_mix(T, logZq, offq, varq, s2, y, c, d)
    isfinite(logZ) || return (logZ, offset, variance, true)
    # Where the rule found no mass its columns are not written, and its weight
    # is zero: its partials are taken as none.
    plain = isfinite(logZq)
    @inbounds begin
        lq = plain ? (J[1, 1], J[1, 2]) : (zero(T), zero(T))
        oq = plain ? (J[2, 1], J[2, 2]) : (zero(T), zero(T))
        vq = plain ? (J[3, 1], J[3, 2]) : (zero(T), zero(T))
    end
    # Zq / Z and 1 / Z from logs: Z can be far from Zq's scale.
    zr = exp(logZq - logZ)
    iz = exp(-logZ)
    gap = varq + offq * offq - s2
    correct = y > 0.5
    positive = variance > zero(variance)
    @inbounds for col in 1:4
        if col <= 2
            dlq = lq[col]
            doq = oq[col]
            dvq = vq[col]
            dL = w * dlq
            dw = w * (dlq - dL)
            ds2 = col == 2 ? one(T) : zero(T)
        else
            # The lower asymptote shrinks the span and is the flat part of a
            # correct response; the upper one widens the span and lowers the
            # flat part of an incorrect one.
            dflat = col == 3 ? (correct ? one(T) : zero(T)) :
                (correct ? zero(T) : -one(T))
            dspan = col == 3 ? -one(T) : one(T)
            dL = dflat * iz + dspan * zr
            dw = dspan * zr - w * dL
            doq = zero(T)
            dvq = zero(T)
            ds2 = zero(T)
        end
        doffset = dw * offq + w * doq
        dsecond = dw * gap + (one(T) - w) * ds2 + w * (dvq + 2 * offq * doq)
        J[1, col] = dL
        J[2, col] = doffset
        J[3, col] = positive ? dsecond - 2 * offset * doffset : zero(T)
    end
    return (logZ, offset, variance, true)
end

"""
    _binary_quadrature(ηbar, s, y, nodes, weights, thresholds, kind, J=nothing)

The adaptive Gauss-Hermite rule: what is used for the kinds whose likelihood
against a Gaussian prior has no elementary integral, and whose scalar posterior
is log-concave so that the mode the rule is centred on is unique.

Given a `3 x (2 + e)` matrix `J`, also its exact partials, written there as
`_binary_moment_jacobian` describes, and a fourth return, `false` when they
could not be taken this way (a mode solve that used its budget): the same loop
and the same numbers, with the partials accumulated beside them rather than
carried as dual numbers.

A binary observation and every ordinal category, whose likelihood is the
probability of a window of `η` plus a logistic variable (`_binary_window`), is
integrated in `η` (`_binary_quadrature_eta`) up to the predicted sd `s` where
that rule stops resolving the steps at the window's ends, and in the logistic
variable above it (`_binary_vquadrature`), with the two blended across
`_CTSEM_BINARY_VBAND` by a weight `w(s)` whose every derivative vanishes at both
ends (`_binary_vweight`), so the objective and all its derivatives stay
continuous, as the Laplace route needs at third order and beyond; the blend's
partials are the rules' mixed by `w` and, in the `s²` column, `w'(s)/2s` times
the rules' difference. Which rule, or both, is decided on values. Counts keep
the rule in `η` at every `s`.
"""
@inline function _binary_quadrature(ηbar::T, s::T, y::Real, nodes, weights,
    thresholds, kind::Int, J=nothing) where {T}
    below, above = _binary_window(y, thresholds, kind)
    lo, hi = _CTSEM_BINARY_VBAND
    sp = _primal(s)
    (below < 0 || !(sp > lo)) &&
        return _binary_quadrature_eta(ηbar, s, y, nodes, weights, thresholds, kind,
            J)
    # The window's ends from the prediction. A binary item's threshold is zero.
    if below > 0 && above > 0
        a, b = thresholds[below], thresholds[above]
        # A closed gap has no probability, as the rule in `η` reports it.
        b > a || return _quadrature_out(J, T(-Inf), zero(T), s * s)
        vout = _binary_vquadrature(promote(a - ηbar, b - ηbar, s)..., J !== nothing)
    elseif below > 0 || above == 0 && y > 0.5
        a, sv = promote((below > 0 ? thresholds[below] : zero(ηbar)) - ηbar, s)
        vout = _binary_vquadrature(a, nothing, sv, J !== nothing)
    else
        b, sv = promote((above > 0 ? thresholds[above] : zero(ηbar)) - ηbar, s)
        vout = _binary_vquadrature(nothing, b, sv, J !== nothing)
    end
    lzv, dv, varv, okv, pv = vout
    # The rule in V's mode solve ends at the mode from any finite input
    # (`_binary_vmode_solve`), so its partials are always its own; an input
    # that is not finite is an invalid point.
    if !(sp < hi)
        (okv && isfinite(lzv)) || return _quadrature_out(J, T(-Inf), zero(T), s * s)
        J === nothing && return (lzv, dv, varv)
        _binary_vcolumns!(J, pv, below, above)
        return (lzv, dv, varv, true)
    end
    xout = _binary_quadrature_eta(ηbar, s, y, nodes, weights, thresholds, kind, J)
    lzx, dx, varx = xout[1], xout[2], xout[3]
    J === nothing || xout[4] ||
        return _quadrature_out(J, T(-Inf), zero(T), s * s, false)
    (okv && isfinite(lzx) && isfinite(lzv)) ||
        return _quadrature_out(J, T(-Inf), zero(T), s * s)
    w, dw = _binary_vweight(s)
    out = (lzx + w * (lzv - lzx), dx + w * (dv - dx), varx + w * (varv - varx))
    J === nothing && return out
    _binary_vcolumns!(J, pv, below, above, w, dw, (lzv - lzx, dv - dx, varv - varx))
    return (out[1], out[2], out[3], true)
end

"""
    _binary_window(y, thresholds, kind)

`(below, above)`: the positions in `thresholds` of the window of `η + V`, `V`
standard logistic, that an observation's likelihood is the probability of,
zero at an end that is open or is a binary item's, whose one threshold is zero.
`(0, 0)` for a binary item, whose `y` says which side of it; `(-1, -1)` for a
count, which is no window and keeps the rule in `η`.
"""
@inline function _binary_window(y::Real, thresholds, kind::Int)
    kind == CTSEM_OBS_COUNT && return (-1, -1)
    (kind == CTSEM_OBS_BINARY || isempty(thresholds)) && return (0, 0)
    k = Int(y)
    n = length(thresholds)
    return (clamp(k - 1, 0, n), k > n ? 0 : max(k, 1))
end

"""
    _binary_vweight(s)

The blend's weight on the rule in `V` at predicted sd `s` inside
`_CTSEM_BINARY_VBAND`, and its derivative in `b = s²`: with `t` the position
across the band, `w = F(1/(1-t) - 1/t)`, which is
`e^(-1/t) / (e^(-1/t) + e^(-1/(1-t)))`. Every derivative of it vanishes at both
ends, so the blend joins each rule to all orders. A polynomial smoothstep joins
to its degree only, and the Laplace route differentiates a row's likelihood
three times and more (the log determinant's gradient, its Hessian): at second
order, the quintic `t³(10 - 15t + 6t²)` left the Laplace gradient a kink at
each end of the band, of the rules' difference times 60.
"""
@inline function _binary_vweight(s::T) where {T}
    lo, hi = _CTSEM_BINARY_VBAND
    width = T(hi - lo)
    t = (s - T(lo)) / width
    u = 1 - t
    g = inv(u) - inv(t)
    w = _logistic(g)
    dwdt = w * _logistic(-g) * (inv(u * u) + inv(t * t))
    return (w, dwdt / (width * 2 * s))
end

"""
Write the rule in `V`'s partials into `J`: column 2 the variance's, the
bounding thresholds' their own, and column 1 the predictor's, which moves both
ends of the window the other way. `pv` holds `(b, lower end, upper end)`, each
the three outputs'.
"""
@inline function _binary_vcolumns!(J, pv, below::Int, above::Int)
    @inbounds for r in 1:3
        J[r, 1] = -(pv[2][r] + pv[3][r])
        J[r, 2] = pv[1][r]
        below > 0 && (J[r, 2 + below] = pv[2][r])
        above > 0 && (J[r, 2 + above] = pv[3][r])
    end
    return nothing
end

"""
`_binary_vcolumns!` blended into a `J` that holds the rule in `η`'s partials:
the two rules' mixed by the weight `w`, and in the variance's column the
weight's slope `dw` times the rules' difference `gap`.
"""
@inline function _binary_vcolumns!(J, pv, below::Int, above::Int, w, dw, gap)
    @inbounds for r in 1:3
        J[r, 1] += w * (-(pv[2][r] + pv[3][r]) - J[r, 1])
        J[r, 2] += w * (pv[1][r] - J[r, 2]) + dw * gap[r]
        below > 0 && (J[r, 2 + below] += w * (pv[2][r] - J[r, 2 + below]))
        above > 0 && (J[r, 2 + above] += w * (pv[3][r] - J[r, 2 + above]))
    end
    return nothing
end

"""
    _binary_vquadrature(lo, hi, s, partials::Bool)

`P(lo < x + V <= hi)` for `x ~ N(0, s²)` and `V` standard logistic, and the
mean and variance of `x` given that, by integrating over `V` instead of `x`:
`(logZ, mean, variance, converged, (∂b, ∂lo, ∂hi))`, the last the three
outputs' partials in `b = s²` and in each end (zeros unless `partials`, and at
an open end). `nothing` is an open end. A binary observation and every ordinal
category is such a window, its ends the thresholds less the predicted
`ηbar` and one of them open for an end category (`_binary_window`).

# Why another variable

Exchanging the integrals,

    P = E_x[F(hi - x) - F(lo - x)] = E_V[Phi((hi - V)/s) - Phi((lo - V)/s)]

The first integrand has steps of unit width against a Gaussian of width `s`,
which a Gaussian rule resolves only when `s` is small: one step for an end
category, two for an interior one, whose plateau between them is as wide as
its thresholds are apart. The second is the logistic density, of unit width,
times the normal's probability of a window moving across it, which is smooth
on its posterior's scale when `s` is large. Given `V = v`, `x / s` is a
standard normal restricted to `((lo - v)/s, (hi - v)/s)`, whose mean `z` and
variance `W` are closed form (`_window_terms`). So

    mean = s <z>,   variance = s² (<W> + Var(z))

under the posterior in `V`, the logistic density times the window's
probability, which is log-concave: a mode-centred Gauss-Hermite rule as in
`η`, its mode found on values and polished in the caller's arithmetic as
`_binary_mode` does. `Var(z)` is taken about the mode's `z`, where the nodes'
values differ little.

# Partials

Of the rule as computed, as `_quadrature_partials!` takes the rule in `η`'s.
With `f(v) = log psi(v) + log P(window at v)`, `f' = -tanh(v/2) + z/s` and the
curvature `C = 2 psi(v) + (1 - W)/s²` at the mode, the implicit function
theorem gives the mode's partials `dv/dθ = (∂f'/∂θ)/C`, and `ρ = -(dC/dθ)/2C` is
the scale's `d log σ/dθ`. A node at `v = mode + σ t` moves by `dv + ρ (v -
mode)`, each end of its window by its own explicit move less `dv/s`, its
exponent by `-tanh(v/2) dv` and the ends' densities, and its `z` and `W` by
their partials in the ends; `d logZ = ρ + <de>`, and each average moves by its
own change plus its covariance with `de`.
"""
function _binary_vquadrature(lo, hi, s::T, partials::Bool) where {T}
    nodes, weights = _binary_vrule()
    vm, C, converged = _binary_vmode(lo, hi, s)
    none = (zero(T), zero(T), zero(T))
    # `f` is strictly concave, so `C` is positive except where its terms
    # underflow together (a predicted sd past 1e154) or an input is not finite.
    _primal(C) > 0 ||
        return (T(-Inf), zero(T), s * s, false, (none, none, none))
    σ = sqrt(2 / C)
    is = inv(s)
    b = s * s
    # The mode's own quantities, for the partials and for `Var(z)`'s centre.
    α = _vwindow_end(lo, vm, is)
    β = _vwindow_end(hi, vm, is)
    terms = _window_terms(α, β)
    zm = terms[2]
    Z = zero(T)
    S1 = zero(T)
    S2 = zero(T)
    SW = zero(T)
    emax = T(-Inf)
    # Per input, the mode's and the scale's moves `(dv, ρ)`.
    mb = ma = mh = (zero(T), zero(T))
    if partials
        pv = _logistic(vm)
        pn = _logistic(-vm)
        ψ = pv * pn
        slope = 2 * ψ * (pn - pv)
        hb = inv(2 * b)
        mb = _vmode_moves(terms, C, slope, is, _vwindow_shrink(α, hb),
            _vwindow_shrink(β, hb), -zm * is * hb, -terms[3] / (b * b))
        lo === nothing ||
            (ma = _vmode_moves(terms, C, slope, is, is, zero(T), zero(T), zero(T)))
        hi === nothing ||
            (mh = _vmode_moves(terms, C, slope, is, zero(T), is, zero(T), zero(T)))
    end
    # Seven sums for each input's partials: <de>, <dz>, <d de>, <W de>, <dW>,
    # <d dz>, <d² de>, with `d = z - zm`.
    Ab = (zero(T), zero(T), zero(T), zero(T), zero(T), zero(T), zero(T))
    Aa = Ab
    Ah = Ab
    @inbounds for i in eachindex(nodes)
        t = T(nodes[i])
        v = vm + σ * t
        α = _vwindow_end(lo, v, is)
        β = _vwindow_end(hi, v, is)
        terms = _window_terms(α, β)
        e = t * t + _logistic_logpdf(v) + terms[1]
        if e > emax
            ratio = isfinite(emax) ? exp(emax - e) : zero(T)
            Z *= ratio
            S1 *= ratio
            S2 *= ratio
            SW *= ratio
            if partials
                Ab = Ab .* ratio
                Aa = Aa .* ratio
                Ah = Ah .* ratio
            end
            emax = e
        end
        u = T(weights[i]) * exp(e - emax)
        d = terms[2] - zm
        Z += u
        S1 += u * d
        S2 += u * d * d
        SW += u * terms[4]
        if partials
            slope = _logistic(-v) - _logistic(v)
            σt = σ * t
            Ab = Ab .+ _vnode_sums(u, σt, mb, slope, is, terms, d,
                _vwindow_shrink(α, hb), _vwindow_shrink(β, hb))
            lo === nothing || (Aa = Aa .+ _vnode_sums(u, σt, ma, slope, is, terms, d,
                is, zero(T)))
            hi === nothing || (Ah = Ah .+ _vnode_sums(u, σt, mh, slope, is, terms, d,
                zero(T), is))
        end
    end
    isfinite(emax) && Z > zero(T) ||
        return (T(-Inf), zero(T), b, converged, (none, none, none))
    iz = inv(Z)
    d1 = S1 * iz
    d2 = S2 * iz
    mz = zm + d1
    between = d2 - d1^2
    within = SW * iz
    logZ = log(Z) + emax + log(σ)
    offset = s * mz
    variance = b * (within + between)
    positive = variance > zero(T)
    variance = max(variance, zero(T))
    partials || return (logZ, offset, variance, converged, (none, none, none))
    move(A, ρ, dsdθ, dbdθ) = _binary_vmoves(A .* iz, ρ, dsdθ, dbdθ, d1, d2, mz,
        within, between, s, b, positive)
    return (logZ, offset, variance, converged,
        (move(Ab, mb[2], is / 2, one(T)),
            lo === nothing ? none : move(Aa, ma[2], zero(T), zero(T)),
            hi === nothing ? none : move(Ah, mh[2], zero(T), zero(T))))
end

"""An end of `_binary_vquadrature`'s window at `v` in the predictor's sds."""
@inline _vwindow_end(::Nothing, v, is) = nothing
@inline _vwindow_end(x, v, is) = (x - v) * is

"""How that end moves with `b = s²`, given `hb = 1 / 2b`; zero at an open one."""
@inline _vwindow_shrink(::Nothing, hb) = zero(hb)
@inline _vwindow_shrink(c, hb) = -c * hb

"""
One input's moves of `_binary_vquadrature`'s mode and log scale, `(dv, ρ)`,
from the mode's `_window_terms`, curvature `C` and `slope = 2 psi'(v)`, the
ends' explicit moves `cα` and `cβ`, and what `1/s` moves `f'` and `C` by.
"""
@inline function _vmode_moves(terms, C, slope, is, cα, cβ, dgrad, dcurv)
    _, _, _, _, _, _, ma, mb, Wa, Wb = terms
    dv = ((ma * cα + mb * cβ) * is + dgrad) / C
    dα = cα - dv * is
    dβ = cβ - dv * is
    return (dv, -(slope * dv - (Wa * dα + Wb * dβ) * is * is + dcurv) / (2 * C))
end

"""
`_binary_vquadrature`'s outputs' partials in one input, from its seven
normalised sums `A`, the scale's move `ρ`, `ds/dθ` and `db/dθ`, and the
averages `<d>`, `<d²>`, `<z>`, `<W>` and `Var(z)`: each average moves by its
own change plus its covariance with the exponent's, and then `mean = s <z>`,
`variance = b (<W> + Var(z))`.
"""
@inline function _binary_vmoves(A, ρ, dsdθ, dbdθ, d1, d2, mz, within, between, s,
    b, positive::Bool)
    de, dz, dde, Wde, dW, ddz, d2de = A
    dmz = dz + dde - d1 * de
    dwithin = dW + Wde - within * de
    dbetween = 2 * (ddz - d1 * dz) + d2de - d2 * de - 2 * d1 * (dde - d1 * de)
    return (ρ + de, dsdθ * mz + s * dmz,
        positive ? dbdθ * (within + between) + b * (dwithin + dbetween) :
        zero(de))
end

"""
One node's terms of `_binary_vquadrature`'s seven sums for one input: its
weight `u`, distance `σt` from the mode, the input's moves of the mode and the
scale, `1/s`, the slope `-tanh(v/2)` of `log psi`, the node's `_window_terms`
and `d = z - zm`, and the ends' explicit moves `cα` and `cβ`.
"""
@inline function _vnode_sums(u, σt, moves, slope, is, terms, d, cα, cβ)
    _, _, _, W, ra, rb, ma, mb, Wa, Wb = terms
    dv = moves[1] + moves[2] * σt
    dα = cα - dv * is
    dβ = cβ - dv * is
    ude = u * (slope * dv - ra * dα + rb * dβ)
    dz = ma * dα + mb * dβ
    return (ude, u * dz, d * ude, W * ude, u * (Wa * dα + Wb * dβ), u * d * dz,
        d * d * ude)
end

"""`log psi(v)`, the standard logistic log density, from one exponential."""
@inline _logistic_logpdf(v::Real) = (a = abs(v); -a - 2 * log1p(exp(-a)))

"""
    _binary_vslope(v, lo, hi, s)

`(f'(v), -f''(v))` of `_binary_vquadrature`'s log posterior in `V`.
"""
@inline function _binary_vslope(v::T, lo, hi, s::T) where {T}
    is = inv(s)
    terms = _window_terms(_vwindow_end(lo, v, is), _vwindow_end(hi, v, is))
    pv = _logistic(v)
    pn = _logistic(-v)
    return (pn - pv + terms[2] * is, 2 * pv * pn + terms[3] * is * is)
end

@inline _binary_vobjective(v, lo, hi, s) = _logistic_logpdf(v) +
    _window_terms(_vwindow_end(lo, v, inv(s)), _vwindow_end(hi, v, inv(s)))[1]

"""
    _binary_vmode(lo, hi, s)

`(mode, curvature, converged)` of `_binary_vquadrature`'s posterior in `V`:
solved on values (`_binary_vmode_solve`), then polished in the caller's
arithmetic, which gives the mode its partials by the implicit function
theorem, as `_binary_mode` does in `η`. The solve ends at the mode from any
finite input, so there is no iteration in the caller's arithmetic to fall back
on; `converged` is false only for a non-finite one.
"""
@inline function _binary_vmode(lo, hi, s::T) where {T}
    # A call where `T` carries derivatives, inline on values, as
    # `_binary_mode`'s solve and for the same reason.
    base, curvature, converged = _carries_derivatives(T) ?
        (@noinline _binary_vmode_solve(_vwindow_primal(lo), _vwindow_primal(hi),
            _primal(s))) :
        _binary_vmode_solve(_vwindow_primal(lo), _vwindow_primal(hi), _primal(s))
    converged || return (convert(T, base), convert(T, curvature), false)
    v = convert(T, base)
    for _ in 1:_mode_polish_steps(T)
        g, C = _binary_vslope(v, lo, hi, s)
        v += g / C
    end
    _, C = _binary_vslope(v, lo, hi, s)
    return (v, C, true)
end

@inline _vwindow_primal(::Nothing) = nothing
@inline _vwindow_primal(x) = _primal(x)

"""
    _binary_vmode_solve(lo, hi, s)

The root of `f'` (`_binary_vslope`), on values. `f` is strictly concave, so
`f'` is strictly decreasing, and a root is always bracketed: far to the left
`f'` tends to at least one and far to the right to at most minus one. So Newton
steps are kept inside a bracket and replaced by its midpoint where they would
leave it, which converges from any start, and the solve needs neither a line
search nor a budget that can run out (`_binary_mode_solve`'s, and the
forward-mode fallback behind it). It stops on that solve's rule, the predicted
gain under `_mode_tolerance`, or where the bracket has closed to roundoff.

It starts at zero, the logistic's own mode, unless the window lies more than
`s²` to one side of the prediction: then the observation is one the prediction
makes unlikely, the posterior is in that tail of the logistic, where `log psi`
has slope one, and the mode solves `z = ±s`, which puts it about `s²` short of
the window. The bracket's other end is found by doubling steps from there.
"""
@inline function _binary_vmode_solve(lo, hi, s::T) where {T}
    (lo === nothing || isfinite(lo)) && (hi === nothing || isfinite(hi)) &&
        isfinite(s) || return (T(NaN), T(NaN), false)
    v = zero(T)
    hi === nothing || (v = min(v, hi + s * s))
    lo === nothing || (v = max(v, lo - s * s))
    g, C = _binary_vslope(v, lo, hi, s)
    left = right = v
    if v * g < zero(T)
        # From a tail towards zero, where the window is still beyond.
        v < zero(T) ? (right = zero(T)) : (left = zero(T))
    elseif g != zero(T)
        width = one(T)
        while true
            g > zero(T) ? (left = right; right += width) : (right = left; left -= width)
            width *= 2
            ge, _ = _binary_vslope(g > zero(T) ? right : left, lo, hi, s)
            g * ge > zero(T) || break
        end
    end
    value = _binary_vobjective(v, lo, hi, s)
    @inbounds for _ in 1:_CTSEM_VMODE_MAXITER
        if g > zero(T)
            left = v
        elseif g < zero(T)
            right = v
        else
            break
        end
        step = g / C
        _newton_gain(g, step) <= _mode_tolerance(value) && break
        candidate = v + step
        (left < candidate < right) || (candidate = (left + right) / 2)
        (candidate == v || right - left <= 4 * eps(T) * (one(T) + abs(v))) && break
        v = candidate
        value = _binary_vobjective(v, lo, hi, s)
        g, C = _binary_vslope(v, lo, hi, s)
    end
    _, C = _binary_vslope(v, lo, hi, s)
    return (v, C, true)
end

"""Steps `_binary_vmode_solve` may take: enough for bisection alone to close
the widest bracket it can start from to roundoff; Newton ends it in a few."""
const _CTSEM_VMODE_MAXITER = 200

"""
    _binary_quadrature_eta(ηbar, s, y, nodes, weights, thresholds, kind, J=nothing)

The rule in `η` (`_binary_quadrature`): Gauss-Hermite centred on the mode of
the scalar posterior and scaled by its curvature. The derivation of its
partials is at `_quadrature_partials!`.
"""
@inline function _binary_quadrature_eta(ηbar::T, s::T, y::Real, nodes, weights,
    thresholds, kind::Int, J=nothing) where {T}
    s2 = s * s
    # An interior category's `log(1 - e^-gap)` does not depend on η: taken once,
    # and added where `_category_loglikelihood` adds it, so the node sum is the
    # same to the bit. A closed gap makes every node `-Inf`, reported as such.
    k = kind == CTSEM_OBS_ORDINAL ? Int(y) : 0
    interior = 1 < k <= length(thresholds)
    G = promote_type(T, eltype(thresholds))
    gapterm = zero(G)
    gapslope = zero(G)
    if interior
        gap = thresholds[k] - thresholds[k - 1]
        gap > zero(gap) || return _quadrature_out(J, T(-Inf), zero(T), s2)
        gapterm = convert(G, log(-expm1(-gap)))
        J === nothing || (gapslope = convert(G, inv(expm1(gap))))
    end
    mode_offset, curvature, converged = _binary_mode(ηbar, s2, y, thresholds,
        kind)
    J === nothing || converged ||
        return _quadrature_out(J, T(-Inf), zero(T), s2, false)
    scale = sqrt(T(2) / curvature)

    # Log-sum-exp over the nodes, rescaled to the largest exponent seen so far.
    #
    # Two underflows are being avoided at once. The likelihood itself vanishes
    # when the linear predictor is far from every threshold, and multiplying it
    # in would make the whole node -- and often the whole observation -- zero;
    # carried as a logarithm it is just a large negative number, and the
    # observation stays usable. And the accumulated sums have to stay away from
    # the bottom of the range because `M1/Z` divides by `Z²` under
    # differentiation, which underflows while `Z` is still representable and
    # leaves a finite value with NaN partials -- observed at a predicted
    # variance of 23, where nothing looks extreme at all.
    #
    # The rescaling is exact algebra, so it changes no value and no derivative,
    # and it costs a comparison per node plus a multiply on each accumulator
    # each time the maximum moves.
    Z = zero(T)
    M1 = zero(T)
    M2 = zero(T)
    sums = J === nothing ? nothing : ntuple(_ -> zero(G), Val(11))
    emax = T(-Inf)
    halfprec = inv(T(2) * s2)
    @inbounds for i in eachindex(nodes)
        t = T(nodes[i])
        centred = scale * t              # η - mode
        deviation = mode_offset + centred  # η - ηbar
        η = ηbar + deviation
        if J === nothing
            ll = interior ?
                -log1p_exp(thresholds[k - 1] - η) -
                    log1p_exp(η - thresholds[k]) + gapterm :
                _category_loglikelihood(η, y, thresholds, kind)
        else
            ll, A, B = _category_parts(η, y, thresholds, kind, k, gapterm)
        end
        # The `t²` undoes the rule's own kernel; the prior density is then
        # carried explicitly rather than folded into the nodes.
        e = t * t - deviation * deviation * halfprec + ll
        if e > emax
            ratio = isfinite(emax) ? exp(emax - e) : zero(T)
            Z *= ratio
            M1 *= ratio
            M2 *= ratio
            J === nothing || (sums = sums .* ratio)
            emax = e
        end
        u = T(weights[i]) * exp(e - emax)
        Z += u
        M1 += u * deviation
        M2 += u * centred * centred
        J === nothing || (sums = sums .+ _quadrature_node_sums(u, centred, A, B))
    end
    isfinite(emax) || return _quadrature_out(J, T(-Inf), zero(T), s2)
    # A zero means every node put zero probability on the observation, which is
    # a state so far from the data that the row carries no usable information.
    # The caller treats it as an invalid evaluation.
    Z > zero(T) || return _quadrature_out(J, T(-Inf), zero(T), s2)
    offset = M1 / Z                      # posterior mean - ηbar
    spread = offset - mode_offset        # posterior mean - mode
    variance = M2 / Z - spread * spread
    # Z above is √(2π)s times the marginal likelihood: the scale factor and the
    # prior's normalising constant are both outside the sum.
    logZ = log(Z) + emax + log(scale) - log(sqrt(T(2) * T(pi)) * s)
    J === nothing || _quadrature_partials!(J, sums, Z, M2, ηbar, s2, y,
        thresholds, kind, k, mode_offset, curvature, spread, variance > zero(T),
        gapslope)
    return _quadrature_out(J, logZ, offset, max(variance, zero(T)))
end

@inline _quadrature_out(::Nothing, logZ, offset, variance, handled=true) =
    (logZ, offset, variance)
@inline _quadrature_out(::AbstractMatrix, logZ, offset, variance, handled=true) =
    (logZ, offset, variance, handled)

"""
    _quadrature_node_sums(u, c, A, B)

One node's terms of the eleven sums `_quadrature_partials!` reads: `u c^j` for
`j = 1, 3, 4` (`j = 0` and `2` are `Z` and `M2`), then `u c^j A` and
`u c^j B` for `j = 0..3`, with `u` the node's weight, `c = η - mode` and
`A - B` the likelihood's slope there (`_category_parts`).
"""
@inline function _quadrature_node_sums(u, c, A, B)
    uc = u * c
    uc2 = uc * c
    uc3 = uc2 * c
    return (uc, uc3, uc3 * c, u * A, uc * A, uc2 * A, uc3 * A,
        u * B, uc * B, uc2 * B, uc3 * B)
end

"""
    _quadrature_partials!(J, sums, Z, M2, ηbar, s2, y, thresholds, kind, k,
        mode, curvature, spread, positive, gapslope)

The partials of the rule's `(logZ, offset, variance)` with respect to `ηbar`,
`s2` and the thresholds an ordinal observation reads, written into `J`'s
columns 1, 2 and `2 + i`: exactly the derivative of what `_binary_quadrature`
computed, nodes, weights and mode placement included.

# What the rule depends on

A seeded input `θ` reaches the rule through the mode `δ` (an offset from
`ηbar`), the curvature `C` there, which sets the scale `σ = sqrt(2/C)`, and the
likelihood itself. At the mode the prior's slope `-δ/s2` cancels the score, so
by the implicit function theorem, with `S` the score and `I` the information,

    dδ/dηbar = S'/C      dδ/ds2 = δ/(s2² C)      dδ/dτ = (dS/dτ)/C
    dC/dθ    = -[θ = s2]/s2² + I' (dδ/dθ + [θ = ηbar]) + dI/dτ

(`_category_slope_derivatives`). The node at `t` sits at `c = σ t` from the
mode, so `dc/dθ = ρ c` with `ρ = -(dC/dθ)/2C`, which is also `d log σ/dθ`. Its
exponent `e = t² - d²/2s2 + log P(y | η)`, `d = δ + c`, then moves by

    de/dθ = r (dδ/dθ + ρ c) + X,   r = S(η) - d/s2

with `X` the explicit part: `S(η)` for `ηbar`, `d²/2s2²` for `s2`, and
`d log P/dτ` for a threshold. Writing `<.>` for the normalised weights'
average, `E = <de/dθ>` moves `log Z`, and the moments follow by the quotient
rule:

    d logZ   = E + ρ - [θ = s2]/2s2
    d offset = dδ + ρ <c> + <c de> - <c> E
    d <c²>   = 2ρ <c²> + <c² de> - <c²> E
    d var    = d <c²> - 2 <c> (d offset - dδ)

Every average is a combination of `<c^j>` and `<c^j A>`, `<c^j B>` for small
`j`, which is what `_quadrature_node_sums` accumulates: eleven sums, where the
dual numbers carried a partial through every operation of every node.

# Two cancellations taken out by hand

A part of `de/dθ` that is the same at every node shifts `log Z` and nothing
else, so it goes to the `logZ` row directly: the gap term's slope `g'`, which is
`1/gap` and would otherwise be subtracted back out of the moments' rows
through `<c> E` (at a gap of 1e-4 that cost the second derivative five to
seven digits), and `δ²/2s2²` in the `s2` column.

The `s2` column is also rearranged. Its `ρ` is close to `1/2s2` and its explicit
part close to `c²/2s2²`, so `ρ <c^(j+1) r> + <c^j X>` is two terms of order
`1/s2` whose difference is of order one, and `d logZ` loses the same again
against the normaliser's `-1/2s2`. Written with `κ = 1/2s2 - ρ`, which is
`(I/s2 + I' dδ)/2C` exactly, neither difference is formed.

# Under differentiation

Generic in the element type, and itself differentiated whenever the pass is:
the continuation's exact Hessian and the Laplace seeds push their own duals
through these formulas, which are the derivative as a function of the inputs,
so what comes out is the second derivative. The mode carries its partials in
that arithmetic from `_binary_mode`'s polish, as it did before.
"""
function _quadrature_partials!(J, sums, Z, M2, ηbar, s2, y::Real, thresholds,
    kind::Int, k::Int, δ, C, spread, positive::Bool, gapslope)
    zi = inv(Z)
    u1 = sums[1] * zi
    u2 = M2 * zi
    u3 = sums[2] * zi
    u4 = sums[3] * zi
    a0, a1, a2, a3 = sums[4] * zi, sums[5] * zi, sums[6] * zi, sums[7] * zi
    b0, b1, b2, b3 = sums[8] * zi, sums[9] * zi, sums[10] * zi, sums[11] * zi
    # <c^j S>, S the likelihood's slope at a node, and <c^j r>, r the log
    # posterior's.
    S0, S1, S2, S3 = a0 - b0, a1 - b1, a2 - b2, a3 - b3
    p = inv(s2)
    r0 = S0 - (δ + u1) * p
    r1 = S1 - (δ * u1 + u2) * p
    r2 = S2 - (δ * u2 + u3) * p
    r3 = S3 - (δ * u3 + u4) * p
    r = (r0, r1, r2, r3)
    Ap, Bp, App, Bpp, clamped, info = _category_slope_derivatives(ηbar + δ, y,
        thresholds, kind)
    Iη = clamped ? zero(Bpp) : Bpp - App
    # ηbar: the node's η moves with it one for one.
    dδ = (Ap - Bp) / C
    ρ = -Iη * (one(dδ) + dδ) / (2 * C)
    _quadrature_column!(J, 1, dδ, ρ, (ρ * r1 + S0, ρ * r2 + S1, ρ * r3 + S2),
        ρ, r, spread, u2, positive)
    # s2: the prior's scale, in the exponent and in logZ's normaliser; see
    # "Two cancellations" for the arrangement.
    dδ = δ * p * p / C
    ρ = (p * p - Iη * dδ) / (2 * C)
    κ = (p * info + Iη * dδ) / (2 * C)
    w = δ * p * (p - ρ)
    _quadrature_column!(J, 2, dδ, ρ,
        (ρ * S1 + w * u1 + p * κ * u2, ρ * S2 + w * u2 + p * κ * u3,
            ρ * S3 + w * u3 + p * κ * u4),
        δ * δ * p * p / 2 - κ, r, spread, u2, positive)
    # The thresholds an ordinal observation reads: the lower one moves A, the
    # upper one B, each as η does with the sign reversed.
    (kind == CTSEM_OBS_ORDINAL && !isempty(thresholds)) || return nothing
    n = length(thresholds)
    if k >= 2
        dδ = -Ap / C
        ρ = -((clamped ? zero(App) : App) + Iη * dδ) / (2 * C)
        _quadrature_column!(J, 2 + min(k - 1, n), dδ, ρ,
            (ρ * r1 - a0, ρ * r2 - a1, ρ * r3 - a2), ρ - gapslope, r, spread, u2,
            positive)
    end
    if k <= n
        dδ = Bp / C
        ρ = -((clamped ? zero(Bpp) : -Bpp) + Iη * dδ) / (2 * C)
        _quadrature_column!(J, 2 + max(k, 1), dδ, ρ,
            (ρ * r1 + b0, ρ * r2 + b1, ρ * r3 + b2), ρ + gapslope, r, spread, u2,
            positive)
    end
    return nothing
end

"""
One column of `_quadrature_partials!`: the input's `dδ` and `ρ`, the node
averages `y = ρ <c^(j+1) r> + <c^j X>` for `j = 0, 1, 2` with `X` the
explicit part less any constant, and `L`, everything that moves `logZ` alone.
"""
@inline function _quadrature_column!(J, col::Int, dδ, ρ, y, L, r, spread, q,
    positive::Bool)
    E = dδ * r[1] + y[1]
    F1 = dδ * r[2] + y[2]
    F2 = dδ * r[3] + y[3]
    doffset = dδ + ρ * spread + F1 - spread * E
    @inbounds begin
        J[1, col] = E + L
        J[2, col] = doffset
        J[3, col] = positive ?
            2 * ρ * q + F2 - q * E - 2 * spread * (doffset - dδ) : zero(E)
    end
    return nothing
end

"""
    _ordinal_thresholds!(ws, pars, row)

The cumulated thresholds for manifest variable `row`, as a view into the
workspace scratch. Empty for a Gaussian variable or a binary one without
asymptotes, which is what makes the binary path fall through to its own
two-outcome branch everywhere.

# Why the matrix holds gaps rather than thresholds

Thresholds must increase, and an optimiser handed `K-1` unconstrained cells
will cross them -- at which point the category between the crossed pair has
probability zero, the likelihood is `-Inf`, and there is no gradient pointing
back out. So THRESHOLDS holds `τ₁` in its first column and the *gap to the
previous threshold* in the rest, each gap passed through a positive transform
on the R side, and this function accumulates them. Ordering then holds by
construction and no constraint has to be enforced anywhere.

The alternative -- writing `τ₁ + exp(δ₂) + ...` into each cell's transform
string -- keeps thresholds in the matrix but makes a transform read several
free parameters, which the adjoint's parameter layer does not support and which
would cost every model a ForwardDiff gradient per cell to support. A running
sum here costs a handful of additions on a vector of length `K-1`.
"""
@inline function _ordinal_thresholds!(ws, pars, row::Int)
    τ = _base_thresholds!(ws, pars, row)
    _item_mixed(ws.sp, row) || return τ
    # With mixture components, theirs after its own (component_mixture.jl).
    return _mixture_extras!(ws, pars, row, length(τ))
end

"""Manifest `row`'s extras without its mixture components
(`_ordinal_thresholds!`)."""
@inline function _base_thresholds!(ws, pars, row::Int)
    types = ws.sp.manifesttype
    # A censored row carries its limits and its own standard deviation in the
    # same slot. The standard deviation is `MANIFESTVAR`'s diagonal entry,
    # which is a standard deviation before `sdcovsqrt2cov` turns the matrix
    # into a covariance -- and taking it from there rather than from the
    # assembled covariance is what lets the reverse pass hand its cotangent
    # straight back to `MANIFESTVAR` without going through that construction.
    # Legitimate because a censored row is updated on its own, sequentially, so
    # it is never correlated with another row anyway.
    if row <= length(types) && types[row] == 4
        length(ws.thresholds) >= 3 || return view(ws.thresholds, 1:0)
        @inbounds begin
            ws.thresholds[1] = row <= length(ws.sp.censormin) ?
                ws.sp.censormin[row] : -Inf
            ws.thresholds[2] = row <= length(ws.sp.censormax) ?
                ws.sp.censormax[row] : Inf
            ws.thresholds[3] = pars.MANIFESTVAR[row, row]
        end
        # Its response scale, when the model has one: the half-width each
        # recorded value stands for and the transform's power
        # (`_censor_response`), from the row's RESPONSE cells.
        if hasproperty(pars, :RESPONSE) && length(ws.thresholds) >= 5
            @inbounds begin
                ws.thresholds[4] = pars.RESPONSE[row, 1]
                ws.thresholds[5] = pars.RESPONSE[row, 2]
            end
            # A shaped transform's knot values, RESPONSE's columns from the
            # third, and after them its first knot and step, constants of the
            # item (`_censor_response`).
            knots = ws.sp.measurement.responseknots
            nk = row <= length(knots) ? @inbounds(knots[row]) : 0
            if nk > 0 && length(ws.thresholds) >= 7 + nk
                @inbounds begin
                    for j in 1:nk
                        ws.thresholds[5 + j] = pars.RESPONSE[row, 2 + j]
                    end
                    ws.thresholds[6 + nk] = ws.sp.measurement.responsestart[row]
                    ws.thresholds[7 + nk] = ws.sp.measurement.responsestep[row]
                end
                return view(ws.thresholds, 1:(7 + nk))
            end
            return view(ws.thresholds, 1:5)
        end
        return view(ws.thresholds, 1:3)
    end
    # A Wiener row carries its drift variability, MANIFESTVAR's diagonal entry
    # as a standard deviation (which rides the predictor's variance as a
    # count's dispersion does), and its boundary separation, nondecision time
    # and relative start, its row of WIENER (`wiener_measurement.jl`).
    if row <= length(types) && types[row] == CTSEM_OBS_WIENER
        (hasproperty(pars, :WIENER) && length(ws.thresholds) >= 4) ||
            return view(ws.thresholds, 1:0)
        @inbounds begin
            ws.thresholds[1] = pars.MANIFESTVAR[row, row]
            ws.thresholds[2] = pars.WIENER[row, 1]
            ws.thresholds[3] = pars.WIENER[row, 2]
            ws.thresholds[4] = pars.WIENER[row, 3]
        end
        # The nondecision time's and the start's ranges, WIENER's fourth
        # and fifth cells, and the rule's node count (`_wiener_mixture!`).
        hidden = ws.sp.measurement.wienerhidden
        n = _WIENER_HIDDEN_EXTRAS
        if row <= length(hidden) && @inbounds(hidden[row]) && length(ws.thresholds) >= n
            @inbounds begin
                for c in 4:5
                    ws.thresholds[c + 1] = pars.WIENER[row, c]
                end
                ws.thresholds[n] = ws.sp.measurement.nodes
            end
            return view(ws.thresholds, 1:n)
        end
        return view(ws.thresholds, 1:4)
    end
    # A count row carries its dispersion in the same slot and for the same
    # reason: it is MANIFESTVAR's diagonal entry as a standard deviation, taken
    # before `sdcovsqrt2cov` assembles the matrix so that the reverse pass can
    # hand its cotangent straight back. A count is updated on its own,
    # sequentially, so it is never correlated with another row and the
    # off-diagonal it would otherwise need does not exist.
    if row <= length(types) && types[row] == CTSEM_OBS_COUNT
        isempty(ws.thresholds) && return view(ws.thresholds, 1:0)
        @inbounds ws.thresholds[1] = pars.MANIFESTVAR[row, row]
        return view(ws.thresholds, 1:1)
    end
    # A binary row with asymptotes carries its row of ASYMPTOTES, the lower and
    # upper, as they are: each is a probability of its own and nothing has to
    # be accumulated or ordered (see `_binary_asymptotes`). That matrix has a
    # row per binary indicator rather than per manifest variable, so the row
    # is looked up rather than shared.
    #
    # The map rather than the values decides whether the row has them: a free
    # guessing parameter sitting at zero is an ordinary place for an optimizer
    # to be, and inferring from the numbers would lose it there.
    if row <= length(types) && types[row] == CTSEM_OBS_BINARY
        k = _asymptote_row(ws, row)
        (k > 0 && hasproperty(pars, :ASYMPTOTES) &&
            length(ws.thresholds) >= 2) || return view(ws.thresholds, 1:0)
        @inbounds begin
            ws.thresholds[1] = pars.ASYMPTOTES[k, 1]
            ws.thresholds[2] = pars.ASYMPTOTES[k, 2]
        end
        return view(ws.thresholds, 1:2)
    end
    hasproperty(pars, :THRESHOLDS) || return view(ws.thresholds, 1:0)
    (row <= length(types) && types[row] == 2) ||
        return view(ws.thresholds, 1:0)
    ncat = row <= length(ws.sp.ncategories) ? ws.sp.ncategories[row] : 0
    k = min(max(ncat - 1, 0), size(pars.THRESHOLDS, 2))
    k == 0 && return view(ws.thresholds, 1:0)
    raw = view(pars.THRESHOLDS, row, :)
    @inbounds begin
        ws.thresholds[1] = raw[1]
        for j in 2:k
            ws.thresholds[j] = ws.thresholds[j - 1] + raw[j]
        end
    end
    return view(ws.thresholds, 1:k)
end

"""
    _ekf_binary_update!(ws, λ, μ, y, n, thresholds, kind, record=nothing)

One categorical observation, applied exactly in the scalar direction it informs.

Returns the log marginal likelihood of the observation, or `-Inf` if the
predicted state gives it no support. A traced pass passes its row's `record`
(`_record_binary!`), and the moments then come with their Jacobian and are
kept for the reverse pass (`_record_binary_step!`).
"""
function _ekf_binary_update!(ws, λ, μ, y::Real, n::Int, thresholds,
    kind::Int, record=nothing)
    T = eltype(ws.state)
    nodes, weights = _binary_rule()

    # c = P λ and s² = λ'Pλ, the predicted mean and variance of η.
    c = view(ws.bufferQ.r, 1:n)
    P = ws.P_predict.data
    s2 = zero(T)
    ηbar = μ
    @inbounds for i in 1:n
        acc = zero(T)
        for j in 1:n
            acc += P[i, j] * λ[j]
        end
        c[i] = acc
        s2 += λ[i] * acc
        ηbar += λ[i] * ws.state[i]
    end
    s2 = max(s2, zero(T))
    # A count's dispersion is additive and Gaussian on this same scalar, so it
    # joins the variance rather than the density -- see `_count_dispersion`.
    # Everything below is unchanged by it: `c` is still the covariance between
    # the state and the linear predictor and `s2` is still that predictor's
    # variance, which is all the projection below uses.
    # A Wiener row's drift variability is the same kind of term.
    if kind == CTSEM_OBS_COUNT || (kind == CTSEM_OBS_WIENER && !isempty(thresholds))
        σ = _count_dispersion(thresholds, T)
        s2 += σ * σ
    end
    logZ, ηoffset, vpost = record === nothing ?
        _binary_moments(ηbar, sqrt(s2), y, nodes, weights, thresholds, kind) :
        _record_binary_step!(record, ws, c, ηbar, s2, y, nodes, weights,
            thresholds, kind, n)
    isfinite(logZ) || return T(-Inf)

    # With no predicted variance in this direction the observation cannot move
    # the state, and the division below would be 0/0. The likelihood still
    # counts.
    s2 > T(_CTSEM_MIN_VARIANCE[]) || return logZ

    shift = ηoffset / s2
    shrink = (one(T) - vpost / s2) / s2
    @inbounds for i in 1:n
        ws.state[i] += c[i] * shift
    end
    # P ← P - (c c'/s²)(1 - V[η|y]/s²). Written on the lower triangle and
    # mirrored, matching how the rest of the filter keeps its covariances.
    @inbounds for j in 1:n, i in j:n
        ws.P_predict.data[i, j] -= shrink * c[i] * c[j]
    end
    _copy_lower_to_upper!(ws.P_predict.data, ws.state_dim)
    return logZ
end

"""
    _binary_moment_jacobian(a, b, y, nodes, weights, thresholds, kind,
        J=nothing)

`(logZ, m, v, J)` at `ηbar = a` and `s² = b`, where `m` is the posterior mean's
*offset* from `a` -- see `_binary_moments` for why nothing here works with the
mean itself -- and `J` is their `3 x (2 + e)` Jacobian: rows `logZ`, `m`, `v`;
columns `a`, `b`, and then each of the row's `e` extras (thresholds, asymptotes,
censoring limits; none for a count, whose extra rides `b`). Only the extras the
observation's likelihood reads are seeded (`_extras_read`); the other columns
are zero, which is what they are. A `J` of that shape passed in is overwritten
and returned, which is how the tape reuses last pass's (`_record_binary_step!`).

# Why this differentiates the quadrature rather than the moments

The tilted moments have exact derivatives, obtained by writing the Gaussian's
own derivatives inside the integral: with `d = m - a` and central moments `v`,
`κ₃`, `κ₄`,

    ∂logZ/∂a = d/b            ∂m/∂a = v/b          ∂v/∂a = κ₃/b
    ∂logZ/∂b = (v+d²-b)/(2b²) ∂m/∂b = (κ₃+2dv)/(2b²) ∂v/∂b = (κ₄+2dκ₃-v²)/(2b²)

Those were implemented first and they are correct -- for the *exact* moments.
The forward pass does not return the exact moments, it returns a quadrature
approximation of them, and a reverse pass has to differentiate the function the
forward pass actually computed. Where the quadrature is imperfect the two come
apart: on a one-observation model with a predicted sd near 2.6, the exact-moment
derivative disagreed with a finite difference of the objective by 2%, which is
not an error an optimiser should be asked to work around.

So the rule itself is differentiated: exactly consistent with the forward pass
by construction, which is the property that matters here.

# By hand where the rule is used, by forward mode elsewhere

For the kinds the rule integrates (binary, ordinal, count) the partials are
written out and accumulated in the rule's own loop (`_binary_quadrature` with a
`J`, derived at `_quadrature_partials!`): the same numbers the plain rule
returns, and their exact derivative, with the mode's partials from the implicit
function theorem. That replaced one nested dual carrying every seeded input
through every operation of every node, which under the Laplace seeds was a dual
of duals of duals and most of a categorical gradient's time. A censored row's
closed form is differentiated by hand the same way (`_censored_partials!`).

An asymptote item's mixture of the prior and that posterior takes the same
partials through its weights (`_asymptote_partials!`). Forward mode stays for
what that does not cover (`_binary_moment_dual!`): a predicted variance under
`_CTSEM_MIN_VARIANCE`, and a mode solve that used its budget, where the
implicit function theorem does not describe what the iteration returned. It sits behind an inference barrier, so a model that never
reaches it does not compile it. Its dual is seeded by hand
(`_ctsem_nested_seed`, under the nested tag for the reason given there) with
only the extras the observation reads, its width a type parameter.
"""
function _binary_moment_jacobian(a::T, b::T, y::Real, nodes, weights,
    thresholds, kind::Int, J=nothing) where {T}
    extras = kind == CTSEM_OBS_COUNT ? 0 : length(thresholds)
    if J isa Matrix{T} && size(J) == (3, 2 + extras)
        fill!(J, zero(T))
    else
        J = zeros(T, 3, 2 + extras)
    end
    if b <= zero(T)
        J[2, 1] = one(T)
        J[3, 2] = one(T)
        return (zero(T), zero(T), zero(T), J)
    end
    logZ, m, v, handled = _binary_moment_partials!(J, a, b, y, nodes, weights,
        thresholds, kind)
    if !handled
        # Nested: this runs inside the adjoint, which `ctsem_hessian`
        # differentiates.
        logZ, m, v, _ = _ctsem_barrier(_binary_moment_dual!, J, a, b, y, nodes,
            weights, thresholds, kind)::Tuple{T,T,T,Bool}
    end
    if !isfinite(logZ)
        fill!(J, zero(T))
        J[2, 1] = one(T)
        J[3, 2] = one(T)
        return (T(-Inf), m, v, J)
    end
    return (logZ, m, v, J)
end

"""
    _binary_moment_partials!(J, a, b, y, nodes, weights, thresholds, kind)

`_binary_moments` at `ηbar = a`, `s = sqrt(b)`, with the rule's partials
written into `J`, and a fourth return, `false` when this observation is not one
the rule's analytic partials cover and `_binary_moment_dual!` has to take it.
At the variance floor, `_category_floor_partials!`.
"""
@inline function _binary_moment_partials!(J::AbstractMatrix{T}, a::T, b::T, y::Real,
    nodes, weights, thresholds, kind::Int) where {T}
    kind >= CTSEM_OBS_MIXED &&
        return _mixture_partials!(J, a, b, y, nodes, weights, thresholds, kind)
    s = sqrt(b)
    promote_type(T, eltype(thresholds)) === T || return (T(-Inf), zero(T), zero(T), false)
    s * s > T(_CTSEM_MIN_VARIANCE[]) ||
        return _category_floor_partials!(J, a, y, thresholds, kind)
    kind == CTSEM_OBS_CENSORED && return _censored_partials!(J, a, s, y, thresholds)
    kind == CTSEM_OBS_WIENER && return _wiener_partials!(J, a, s, y, thresholds)
    kind == CTSEM_OBS_BINARY && length(thresholds) >= 2 &&
        return _asymptote_partials!(J, a, s, y, nodes, weights, thresholds)
    return _binary_quadrature(a, s, y, nodes, weights, thresholds, kind, J)
end

"""
    _category_floor_partials!(J, a, y, thresholds, kind)

At the variance floor, where the filter adds the observation's likelihood at
`a` and moves nothing (`_binary_moments`): that likelihood, and its partials
in `J`'s first row as `_binary_moment_partials!` lays them out -- `a`, then the
extras it reads (`_extras_read`) -- by hand; the moments, and `b`'s column,
zero, since nothing there reads `b`. `J` zero on entry. The slope and the
thresholds' partials are `_category_parts`', an asymptote's are the mixture's
own, and a censored item's are its moments' (`_censored_partials!`) at no
prior variance, where its likelihood is this one. Generic in `T`, so the
hand-coded sweeps take its tangents at their own types, as from the rule's.
"""
function _category_floor_partials!(J::AbstractMatrix{T}, a::T, y::Real, thresholds,
    kind::Int) where {T}
    if kind >= CTSEM_OBS_MIXED
        # The mixture at no predicted variance: a component with a dispersion
        # is still integrated over it, and the first row holds the partials.
        nodes, weights = _binary_rule()
        logZ, _, _, handled = _mixture_partials!(J, a, zero(T), y, nodes, weights,
            thresholds, kind)
        handled || error("a row with mixture components at the variance floor ",
            "needs a component's rule in forward mode, which is not built")
        @inbounds for cc in axes(J, 2)
            J[2, cc] = zero(T)
            J[3, cc] = zero(T)
        end
        @inbounds J[1, 2] = zero(T)
        return (logZ, zero(T), zero(T), true)
    end
    logZ = _category_loglikelihood(a, y, thresholds, kind)
    isfinite(logZ) || return (logZ, zero(T), zero(T), true)
    if kind == CTSEM_OBS_CENSORED || kind == CTSEM_OBS_WIENER
        kind == CTSEM_OBS_CENSORED ? _censored_partials!(J, a, zero(T), y, thresholds) :
            _wiener_partials!(J, a, zero(T), y, thresholds)
        @inbounds for cc in axes(J, 2)
            J[2, cc] = zero(T)
            J[3, cc] = zero(T)
        end
        J[1, 2] = zero(T)
        return (logZ, zero(T), zero(T), true)
    end
    if kind == CTSEM_OBS_BINARY && length(thresholds) >= 2
        # `q = c + (d - c) F(a)` for a one, `1 - d + (d - c)(1 - F(a))` for a
        # zero (`_category_loglikelihood`).
        c, d = _binary_asymptotes(thresholds, T)
        F = _logistic(a)
        q = exp(logZ)
        if y > 0.5
            J[1, 1] = (d - c) * F * (one(T) - F) / q
            J[1, 3] = (one(T) - F) / q
            J[1, 4] = F / q
        else
            J[1, 1] = -(d - c) * F * (one(T) - F) / q
            J[1, 3] = -(one(T) - F) / q
            J[1, 4] = -F / q
        end
        return (logZ, zero(T), zero(T), true)
    end
    # Count, binary and ordinal: the slope `A - B`, and an ordinal row's
    # bounding thresholds `-A - g'` and `B + g'` (`_category_parts`).
    n = kind == CTSEM_OBS_ORDINAL ? length(thresholds) : 0
    k = n > 0 ? Int(y) : 0
    gapterm = zero(T)
    gapslope = zero(T)
    if 1 < k <= n
        gap = thresholds[k] - thresholds[k - 1]
        gapterm = log(-expm1(-gap))
        gapslope = inv(expm1(gap))
    end
    _, A, B = _category_parts(a, y, thresholds, kind, k, gapterm)
    J[1, 1] = A - B
    if n > 0
        if k <= 1
            J[1, 3] = B
        elseif k > n
            J[1, 2 + n] = -A
        else
            J[1, 2 + k - 1] = -A - gapslope
            J[1, 2 + k] = B + gapslope
        end
    end
    return (logZ, zero(T), zero(T), true)
end

"""
    _binary_moment_dual!(J, a, b, y, nodes, weights, thresholds, kind)

The moments and their partials by forward mode, for what
`_binary_moment_partials!` does not cover: `_binary_moment_jacobian!` at the
width the observation reads.
"""
function _binary_moment_dual!(J::Matrix{T}, a::T, b::T, y::Real, nodes,
    weights, thresholds, kind::Int) where {T}
    read = _extras_read(y, thresholds, kind)
    nread = length(read)
    return nread == 0 ?
        _binary_moment_jacobian!(J, a, b, y, nodes, weights, thresholds, kind,
            read, Val(2)) :
        nread == 1 ?
        _binary_moment_jacobian!(J, a, b, y, nodes, weights, thresholds, kind,
            read, Val(3)) :
        nread == 2 ?
        _binary_moment_jacobian!(J, a, b, y, nodes, weights, thresholds, kind,
            read, Val(4)) :
        _binary_moment_jacobian!(J, a, b, y, nodes, weights, thresholds, kind,
            read, Val(2 + nread))
end

"""
    _binary_moment_jacobian!(J, a, b, y, nodes, weights, thresholds, kind, read,
        Val(N))

`_binary_moment_jacobian`'s evaluation at one width, `N = 2 + length(read)`:
the moments' values, whether `logZ` is finite, and where it is their partials
written into `J`.
"""
function _binary_moment_jacobian!(J::Matrix{T}, a::T, b::T, y::Real, nodes,
    weights, thresholds, kind::Int, read::UnitRange{Int}, ::Val{N}) where {T,N}
    S = ForwardDiff.Dual{ForwardDiff.Tag{CTSEMNestedTag,T},T,N}
    τ = _as_scalar_type(S, thresholds)
    @inbounds for (c, i) in enumerate(read)
        τ[i] = _ctsem_nested_seed(convert(T, thresholds[i]), 2 + c, Val(N))
    end
    ℓ, μ1, σ2 = _binary_moments(_ctsem_nested_seed(a, 1, Val(N)),
        sqrt(_ctsem_nested_seed(b, 2, Val(N))), y, nodes, weights, τ, kind)
    moments = (convert(S, ℓ), convert(S, μ1), convert(S, σ2))
    logZ = ForwardDiff.value(moments[1])
    m = ForwardDiff.value(moments[2])
    v = ForwardDiff.value(moments[3])
    isfinite(logZ) || return (logZ, m, v, false)
    @inbounds for r in 1:3
        J[r, 1] = ForwardDiff.partials(moments[r], 1)
        J[r, 2] = ForwardDiff.partials(moments[r], 2)
        for (c, i) in enumerate(read)
            J[r, 2 + i] = ForwardDiff.partials(moments[r], 2 + c)
        end
    end
    return (logZ, m, v, true)
end

"""
    _extras_read(y, thresholds, kind)

The extras an observation's likelihood reads, as a range into `thresholds`: an
ordinal row's two bounding thresholds, both asymptotes, a censored row's
standard deviation (its limits are constants), and none for a count.
"""
@inline function _extras_read(y::Real, thresholds, kind::Int)
    kind >= CTSEM_OBS_MIXED && return _mixture_extras_read(thresholds)
    n = length(thresholds)
    kind == CTSEM_OBS_COUNT && return 1:0
    # A shaped transform's knot values follow its power; its first knot and
    # step, the last two, are constants.
    kind == CTSEM_OBS_CENSORED && return n > 7 ? (3:(n - 2)) : n >= 5 ? (3:5) :
        n >= 3 ? (3:3) : (1:0)
    # A Wiener row's sv rides `b`, as a count's dispersion does; with
    # the ranges of its nondecision time and start it reads them too, and not the rule's node
    # count, its last.
    kind == CTSEM_OBS_WIENER && return n >= _WIENER_HIDDEN_EXTRAS ? (2:(n - 1)) :
        n >= 4 ? (2:4) : (1:0)
    if kind == CTSEM_OBS_ORDINAL && n > 0
        k = Int(y)
        return clamp(k - 1, 1, n):clamp(k, 1, n)
    end
    return 1:n
end

"""
    _standard_normal_cdf(z)

Φ(z), by the Zelen & Severo rational approximation (A&S 26.2.17).

Needed to turn one of the standard normals R supplies into the uniform a
Bernoulli draw wants. `Random` is a dependency and `rand()` would be simpler,
but the whole point of taking the base normals from R is that `set.seed()`
governs generation; drawing here would put half the randomness outside the
user's control.

Absolute error below 8e-8, which is nothing against a Bernoulli threshold, and
this is generation rather than likelihood so it is never differentiated.
"""
@inline function _standard_normal_cdf(z::Real)
    t = inv(1 + 0.2316419 * abs(z))
    poly = t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 +
        t * (-1.821255978 + t * 1.330274429))))
    tail = exp(-z * z / 2) / sqrt(2 * pi) * poly
    return z >= 0 ? 1 - tail : tail
end
