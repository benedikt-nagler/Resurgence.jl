# Large-order analysis: Richardson extrapolation and the factorial-growth fit
# a_n ~ S · Γ(n+b) / A^n that reads off the leading Borel singularity (|A| = its
# distance) from the coefficients alone.

"""
    richardson(seq::AbstractVector, order::Integer) -> Number

Richardson extrapolation of a sequence ``s_n = s_∞ + c_1/n + c_2/n^2 + …`` (the
element `seq[n]` is taken as ``s_n``): performs `order` elimination sweeps
``s_n ← ((n+k)\\,s_{n+1} - n\\,s_n)/k`` and returns the last surviving element,
accurate to ``O(n^{-(order+1)})``.
"""
function richardson(seq::AbstractVector, order::Integer)
    N = length(seq)
    0 ≤ order < N ||
        throw(InvalidArgument("richardson order must be in 0:$(N - 1), got $order"))
    s = float.(collect(seq))
    for k in 1:order
        for n in 1:(length(s) - 1)
            s[n] = ((n + k) * s[n + 1] - n * s[n]) / k
        end
        pop!(s)
    end
    s[end]
end

"""
    large_order_fit(Φ::FormalSeries; order = nothing, method = :richardson)

Estimate `(A, b, S)` from one dominant factorial growth law of nonzero coefficients.
`A` is the action modulus, not a complex singularity location.
Assumes a single asymptotic law; oscillatory and sparse input is unsupported.
Extrapolation is diagnostic. A small residual does not certify the fitted model.
"""
function large_order_fit(Φ::FormalSeries; order = nothing, method::Symbol = :richardson)
    order = order === nothing ? 4 : Int(order)
    N = n_terms(Φ)
    min_dρ = (method === :wynn || method === :shanks) ? 2 * order + 1 :
             (method === :levin_u || method === :levin_t) ? order + 2 : order + 1
    N ≥ min_dρ + 2 ||
        throw(InvalidArgument("large_order_fit with method=:$method and order=$order needs ≥ $(min_dρ + 2) terms, got $N"))
    m = [float(abs(c)) for c in Φ.coeffs]
    any(iszero, m) &&
        throw(InvalidArgument("large_order_fit requires nonzero coefficients"))
    T = typeof(m[1])
    p0 = T(power_offset(Φ))
    ρ = [m[n + 1] / m[n] for n in 1:(N - 1)]                 # ρ_n ≈ (p_n + b)/A
    dρ = [ρ[n + 1] - ρ[n] for n in 1:(N - 2)]                # → 1/A
    A = 1 / accelerate(dρ; method, order)
    isfinite(A) && A > 0 || throw(InvalidArgument(
        "single-law action estimate is not finite and positive; the model is unresolved"))
    bseq = [A * ρ[n] - ((n - 1) + p0) for n in 1:(N - 1)]    # → b  (p_n, 0-based n)
    b = accelerate(bseq; method, order)
    isfinite(b) || throw(InvalidArgument(
        "single-law exponent estimate b is not finite; the model is unresolved"))
    # Start Sseq at the first n where p_n + b > 0 so Γ(p_n + b) is always finite and positive.
    x1 = p0 + b
    n_start = x1 > 0 ? 0 : Int(floor(-x1)) + 1
    N - n_start ≥ min_dρ ||
        throw(InvalidArgument("too few terms beyond Γ poles for large_order_fit"))
    g = _gamma(n_start + x1)
    Sseq = Vector{T}(undef, N - n_start)
    Apow = A^(p0 + n_start)
    for idx in 1:(N - n_start)
        n = n_start + idx - 1
        Sseq[idx] = m[n + 1] * Apow / g
        g *= (n + p0 + b)                                    # Γ(p_{n+1} + b)
        Apow *= A
    end
    S = accelerate(Sseq; method, order)
    (A = A, b = b, S = S)
end
