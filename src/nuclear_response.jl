"""
    nuclear_response.jl

Base nuclear response functions for nuclere.jl.

Implements Appendix E of:
  Phys. Rev. D 102, 074018 (2020)

This layer:
  * depends ONLY on NuclearData
  * implements u-parametrisation exactly
  * contains NO hadronic or particle physics
"""

module NuclearResponse

using ..NuclearData

export nuclear_response,
       available_responses

# ============================================================
# Helper: list responses available for an isotope
# ============================================================

"""
    available_responses(isotope::String) -> Vector{Symbol}

Return all nuclear responses defined for an isotope.
"""
function available_responses(isotope::String)
    iso = get_isotope(isotope)
    return sort(filter(k -> k ∉ (:A, :Z, :J, :M), keys(iso)))
end

# ============================================================
# Appendix E base nuclear response
# ============================================================

"""
    nuclear_response(isotope, response, q2)

Compute a base nuclear response function using Appendix E:

    u = q^2 b^2 / 2
    F(q^2) = exp(-u/2) * sum_i c_i u^i

Arguments:
  * isotope  :: String
  * response :: Symbol  (e.g. :FMp, :FMn, :FPhip, ...)
  * q2       :: Real or AbstractArray (fm^{-2})

Returns:
  * same shape as q2
"""
function nuclear_response(
    isotope::String,
    response::Symbol,
    q2
)
    # Fetch response coefficients
    resp = get_response(isotope, response)
    b = resp.b
    c = resp.c

    # Appendix E variable
    u = q2 .* b^2 ./ 2

    # Polynomial in u
    poly = zero(u)
    @inbounds for (i, ci) in enumerate(c)
        poly .+= ci .* u.^(i - 1)
    end

    return exp.(-u ./ 2) .* poly
end

end # module NuclearResponses
