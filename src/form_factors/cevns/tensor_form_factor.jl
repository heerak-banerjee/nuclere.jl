"""Leading transverse and longitudinal tensor responses for CEvNS."""
module TensorFormFactor

using ..Nuclere: CEvNSTensorFormFactor, MatchMaker, TensorMatching
using ..Assembly: POIMethod, build_priors, merge_bibliographies
using ..Matchmakers: _match, _names, _reset_params
import ..SpinFactors

export configure

"""
    configure(isotope, channel; matchmaker=nothing)

Return `method(q2)(poi)` for `:transverse` or `:longitudinal` and q² in fm⁻².
Use `gT_p`, `gT_n` directly or supply a matchmaker targeting both charges.
The result includes the channel normalization but not the common mass factor
or the recoil and neutrino-energy dependence of the differential cross section.
"""
function configure(isotope::String, channel::Symbol; matchmaker::Union{Nothing,MatchMaker}=nothing)
    spin, J = SpinFactors._configure(isotope, channel, false)
    prefactor = (channel == :transverse ? 16π : 64π) / (2J + 1)
    data = copy(spin.data)
    bibs = copy(spin.bibs)
    charges = (gT_p=0.0, gT_n=0.0)
    params = merge(spin.params, charges)
    errors = merge(spin.method.errors, map(_ -> nothing, charges))
    if !isnothing(matchmaker)
        issetequal(_names(matchmaker.target), keys(charges)) ||
            throw(ArgumentError("Tensor matching must target gT_p and gT_n"))
        params, errors = _reset_params(matchmaker, params, errors)
        if matchmaker isa TensorMatching
            append!(data, matchmaker.data)
            append!(bibs, [d.bib for d in matchmaker.data])
        else
            push!(bibs, matchmaker.bib)
        end
    end
    priors = build_priors(params, errors)
    function evaluate(q2, inputs)
        p = merge(params, inputs)
        matched = isnothing(matchmaker) ? nothing : _match(matchmaker, p)
        spin_values = spin.method.evaluate(q2, inputs)
        function combine(t, S00, S01, S11)
            c = isnothing(matched) ? p : matched(t)
            return prefactor * SpinFactors._contract(c.gT_p, c.gT_n, S00, S01, S11)
        end
        return combine.(q2, spin_values.S00, spin_values.S01, spin_values.S11)
    end
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true)
    return CEvNSTensorFormFactor(data, params, priors, merge_bibliographies(bibs),
                                method, collect(Symbol, keys(priors)))
end

end # module TensorFormFactor
