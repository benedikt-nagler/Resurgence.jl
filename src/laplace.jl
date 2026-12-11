# Borel–Padé–Laplace summation: QuadGK ray integrals through the Padé approximant of
# the reduced Borel function. The 1/Γ(β) dropped by the rising-factorial
# normalization (borel.jl) is re-applied here, numerically, in the caller's
# precision. Precision flows from the argument types - no global configuration.

_quad_order(::Type{Float64}) = 7
_quad_order(::Type{Float32}) = 7
_quad_order(::Type{T}) where {T<:AbstractFloat} = clamp(Int(cld(precision(T), 12)), 15, 31)

# Γ(x) for real x > 0 in the precision of x: exact for integers, else reduced to
# [1, 2) by the recurrence Γ(x+1) = xΓ(x) and integrated there with QuadGK.
# Keeps SpecialFunctions out of [deps]; the tests cross-check against it.
function _gamma(x::Real)
    x > 0 || throw(InvalidArgument("_gamma requires x > 0, got $x"))
    if isinteger(x)
        return oftype(float(x), factorial(big(Int(x) - 1)))
    end
    T = typeof(float(x))
    frac = float(x) - floor(float(x))          # in (0, 1)
    y = frac + 1                                # in (1, 2)
    # Substitute t = exp(u): Γ(y) = ∫_{-∞}^{∞} exp(y*u - exp(u)) du.
    # The integrand is entire (no algebraic branch point at t = 0) and decays
    # exponentially as u → -∞ and doubly-exponentially as u → +∞.
    rt = eps(T)^(4//5)
    L = -log(eps(T)) + T(10)
    u_lo = -L / y
    u_hi = log(L)
    ord = T === Float64 ? 7 : clamp(Int(cld(precision(T), 8)), 15, 61)
    g, _ = quadgk(u -> exp(y * u - exp(u)), u_lo, u_hi; rtol = rt, order = ord)
    # upward recurrence Γ(x) = (x-1)(x-2)⋯(y)·Γ(y), downward for x < 1
    z = y
    while z < float(x) - 1//2
        g *= z
        z += 1
    end
    while z > float(x) + 1//2
        z -= 1
        g /= z
    end
    g
end

_real_float_type(ħ::Number) = typeof(float(real(ħ)))

# poles that lie on the ray arg(ζ) = θ (within an angular tolerance)
function _pole_on_ray(ζs, θ, tol)
    for ζ in ζs
        iszero(ζ) && continue
        T = promote_type(typeof(float(real(ζ))), typeof(float(θ)))
        Δ = mod(T(angle(ζ)) - T(θ) + T(pi), 2T(pi)) - T(pi)
        abs(Δ) < tol && return ζ
    end
    nothing
end

"""
    laplace_sum(B::BorelSeries, ħ; θ = 0, order = nothing, rtol = eps^(3/4),
                check_poles = true) -> Complex

Laplace integral of the Borel transform along the ray ``\\arg ζ = θ``:

```math
φ(ħ) = a_0 + \\frac{1}{Γ(β)} \\int_0^{∞ e^{iθ}} e^{-ζ/ħ}\\, ζ^{β-1}\\, r(ζ)\\, dζ ,
```

where ``r`` is the Padé approximant of the reduced Borel function (`order` is passed
to [`pade`](@ref)) and ``a_0`` the split-off constant term. The result's precision
follows the type of `ħ` (pass a `BigFloat` for high precision). Throws
[`PoleOnRay`](@ref) when a Padé pole lies on the integration ray - a Stokes ray; use
[`lateral_sum`](@ref) there. Requires ``\\Re(e^{iθ}/ħ) > 0`` for convergence.

    laplace_sum(B::BorelSeries, r::AbstractBorelApproximant, ħ; θ = 0,
                rtol = eps^(3/4), check_poles = true) -> Complex

The same integral with an explicit (possibly prebuilt or non-Padé) approximant `r`
of the reduced Borel function - the seam every [`AbstractBorelApproximant`](@ref)
plugs into, e.g. `laplace_sum(B, conformal_borel(B), ħ)`.
"""
function laplace_sum(B::BorelSeries, ħ::Number; θ::Real = 0,
                     order::Union{Nothing,Integer} = nothing,
                     reduce::Bool = false,
                     rtol::Union{Nothing,Real} = nothing,
                     atol::Real = 0,
                     maxevals::Integer = 10^7,
                     check_poles::Bool = true)
    laplace_sum(B, pade(B; order, reduce), ħ; θ, rtol, atol, maxevals, check_poles)
end

function laplace_sum(B::BorelSeries, r::AbstractBorelApproximant, ħ::Number;
                     θ::Real = 0, rtol::Union{Nothing,Real} = nothing,
                     atol::Real = 0, maxevals::Integer = 10^7,
                     check_poles::Bool = true)
    T = _real_float_type(ħ)
    if check_poles
        bad = _pole_on_ray(poles(r), θ, sqrt(eps(T)))
        bad === nothing || throw(PoleOnRay(ComplexF64(bad), Float64(θ)))
    end
    _laplace_integral(B, r, ħ, T(θ), rtol === nothing ? eps(T)^(3//4) : rtol,
                      T(atol), Int(maxevals))
end

function _laplace_integral(B::BorelSeries, r::AbstractBorelApproximant, ħ::Number,
                           θ::Real, rtol::Real, atol::Real = 0, maxevals::Int = 10^7)
    T = _real_float_type(ħ)
    isfinite(ħ) && !iszero(ħ) || throw(InvalidArgument("hbar must be finite and nonzero"))
    isfinite(θ) && isfinite(rtol) && rtol > 0 && isfinite(atol) && atol >= 0 ||
        throw(InvalidArgument("ray angle must be finite, rtol positive, and atol non-negative"))
    maxevals >= 1 || throw(InvalidArgument("maxevals must be ≥ 1"))
    θT = T(θ)
    !isinteger(B.beta) && !(-T(pi) < θT <= T(pi)) &&
        throw(InvalidArgument("fractional Borel powers require a ray on the principal branch"))
    eiθ = cis(θT)
    real(eiθ / ħ) > 0 ||
        throw(InvalidArgument("e^{-ζ/ħ} does not decay along θ = $θ for ħ = $ħ"))
    β = T(B.beta)
    # Factor e^{i β θ} outside the integral to avoid principal-branch sign flips
    # on (t e^{iθ})^{β-1} at θ = π when imag(cis(π)) rounds to -0.0 / -eps.
    phase = cis(β * θT)
    # For fractional 0 < β < 2, split [0, 1] with t = u^q (removing the origin
    # derivative singularity) and [1, Inf) in t (preserving pure exponential decay).
    ord = _quad_order(T)
    val, err = if isone(B.beta)
        quadgk(t -> begin
                   z = t * eiθ
                   exp(-z / ħ) * r(z)
               end, zero(T), T(Inf); rtol, atol, maxevals, order = ord)
    elseif !isinteger(B.beta) && β < 2
        q = max(2, ceil(Int, 2 / Float64(B.beta)))
        qT = T(q)
        pow = qT * β - one(T)
        βm1 = β - one(T)
        half_evals = max(Int(cld(maxevals, 2)), 100)
        v1, e1 = quadgk(u -> begin
                            t = u^q
                            z = t * eiθ
                            qT * exp(-z / ħ) * u^pow * r(z)
                        end, zero(T), one(T); rtol, atol = T(atol) / 2,
                        maxevals = half_evals, order = ord)
        v2, e2 = quadgk(t -> begin
                            z = t * eiθ
                            exp(-z / ħ) * t^βm1 * r(z)
                        end, one(T), T(Inf); rtol, atol = T(atol) / 2,
                        maxevals = half_evals, order = ord)
        v1 + v2, e1 + e2
    else
        βm1 = β - one(T)
        quadgk(t -> begin
                   z = t * eiθ
                   exp(-z / ħ) * t^βm1 * r(z)
               end, zero(T), T(Inf); rtol, atol, maxevals, order = ord)
    end
    tol_bound = max(T(atol), T(rtol) * abs(val))
    err <= tol_bound || throw(InvalidArgument("Laplace quadrature did not reach its requested tolerance"))
    Complex{T}(B.constant_term) + phase * val / _gamma(β)
end

"""
    lateral_sum(B::BorelSeries, ħ; θ = 0, side = :plus, tilt = 1//100,
                order = nothing, reduce = false, rtol = eps^(3/4), atol = 0,
                maxevals = 10^7) -> Complex

Lateral Borel sum on a Stokes ray: integrates along the tilted ray
``θ ± \\mathrm{tilt}`` (`side = :plus` above, `:minus` below). Because the Padé
approximant is meromorphic, the value is independent of `tilt` as long as no pole
lies between the tilted ray and ``θ``. Known singularities in that sector are refused.
The quadrature sums the approximant, not a certified continuation of the original series. The `lateral_sum(B, r::AbstractBorelApproximant, ħ; …)`
method takes an explicit approximant, like [`laplace_sum`](@ref).
"""
function lateral_sum(B::BorelSeries, ħ::Number; θ::Real = 0, side::Symbol = :plus,
                     tilt::Real = 1//100, order::Union{Nothing,Integer} = nothing,
                     reduce::Bool = false,
                     rtol::Union{Nothing,Real} = nothing,
                     atol::Real = 0, maxevals::Integer = 10^7)
    lateral_sum(B, pade(B; order, reduce), ħ; θ, side, tilt, rtol, atol, maxevals)
end

function lateral_sum(B::BorelSeries, r::AbstractBorelApproximant, ħ::Number;
                     θ::Real = 0, side::Symbol = :plus, tilt::Real = 1//100,
                     rtol::Union{Nothing,Real} = nothing,
                     atol::Real = 0, maxevals::Integer = 10^7)
    side in (:plus, :minus) ||
        throw(InvalidArgument("side must be :plus or :minus, got :$side"))
    T = _real_float_type(ħ)
    isfinite(tilt) && 0 < T(tilt) < T(pi) / 2 ||
        throw(InvalidArgument("tilt must be finite and lie in (0, pi/2)"))
    delta = side === :plus ? T(tilt) : -T(tilt)
    θtilted = T(θ) + delta
    tolerance = min(sqrt(eps(T)), abs(delta) / 4)
    for pole in poles(r)
        iszero(pole) && throw(InvalidArgument("Borel approximant is singular at the origin"))
        phase = mod(T(angle(pole)) - T(θ) + T(pi), 2T(pi)) - T(pi)
        if abs(phase - delta) <= tolerance
            throw(PoleOnRay(ComplexF64(pole), Float64(θtilted)))
        end
        if tolerance < sign(delta) * phase < abs(delta)
            throw(InvalidArgument("a known Borel singularity lies between the base and tilted rays; decrease tilt"))
        end
    end
    _laplace_integral(B, r, ħ, θtilted, rtol === nothing ? eps(T)^(3//4) : rtol,
                      T(atol), Int(maxevals))
end

"""
    stokes_discontinuity(B::BorelSeries, ħ; θ = 0, kwargs...) -> Complex

The Stokes discontinuity across the ray ``\\arg ζ = θ``:
``\\mathrm{disc}_θ = s_θ^+(ħ) - s_θ^-(ħ)``, the difference of the two
[`lateral_sum`](@ref)s. Sign convention (pinned by the Euler oracle test): for
``Φ = Σ_n n!\\,ħ^{n+1}`` (Borel pole at ``ζ = 1``) and real ``ħ > 0``,
`stokes_discontinuity(borel(Φ), ħ) ≈ +2πi\\, e^{-1/ħ}`.
"""
function stokes_discontinuity(B::BorelSeries, ħ::Number; θ::Real = 0,
                              order::Union{Nothing,Integer} = nothing,
                              reduce::Bool = false, kwargs...)
    r = pade(B; order, reduce)
    stokes_discontinuity(B, r, ħ; θ, kwargs...)
end

function stokes_discontinuity(B::BorelSeries, r::AbstractBorelApproximant,
                              ħ::Number; θ::Real = 0, kwargs...)
    lateral_sum(B, r, ħ; θ, side = :plus, kwargs...) -
    lateral_sum(B, r, ħ; θ, side = :minus, kwargs...)
end

"""
    borel_sum(Φ::FormalSeries, ħ; beta = power_offset(Φ), θ = 0, order = nothing,
              reduce = false, rtol = eps^(3/4), atol = 0, maxevals = 10^7) -> Complex

Full Borel–Padé–Laplace pipeline convenience:
`laplace_sum(borel(Φ; beta), ħ; θ, order, reduce, rtol, atol, maxevals)`.
"""
function borel_sum(Φ::FormalSeries, ħ::Number;
                   beta::Union{Rational{Int},Integer} = power_offset(Φ),
                   kwargs...)
    laplace_sum(borel(Φ; beta), ħ; kwargs...)
end

"""
    median_sum(Φ::FormalSeries, ħ; beta = power_offset(Φ), θ = 0, kwargs...)
    median_sum(B::BorelSeries, r::AbstractBorelApproximant, ħ; θ = 0, kwargs...)

Average the two lateral sums of one supplied series.
This arithmetic average does not construct a general transseries median resummation.
"""
function median_sum(B::BorelSeries, r::AbstractBorelApproximant, ħ::Number;
                    θ::Real = 0, kwargs...)
    (lateral_sum(B, r, ħ; θ, side = :plus, kwargs...) +
     lateral_sum(B, r, ħ; θ, side = :minus, kwargs...)) / 2
end

function median_sum(Φ::FormalSeries, ħ::Number;
                    beta::Union{Rational{Int},Integer} = power_offset(Φ),
                    θ::Real = 0, order::Union{Nothing,Integer} = nothing,
                    reduce::Bool = false, kwargs...)
    B = borel(Φ; beta)
    r = pade(B; order, reduce)
    median_sum(B, r, ħ; θ, kwargs...)
end
