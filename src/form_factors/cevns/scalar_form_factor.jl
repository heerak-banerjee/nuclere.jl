"""Coherent scalar amplitude from one- and two-body nuclear responses."""
module ScalarFormFactor

using ..Nuclere: CEvNSScalarFormFactor, MatchMaker, ScalarMatching
using ..Matchmakers: _match, _names, _reset_params
using ..NuclearResponse: _coherent_responses, _nucleon_pair
using ..Assembly: POIMethod, build_priors, merge_bibliographies

export configure

function _scalar(q2, methods, nuclear, charges)
    Mp, Mn = _nucleon_pair(methods[1], methods[2], q2, nuclear)
    one_body = charges.fp*Mp + charges.fn*Mn
    length(methods) == 2 && return one_body
    Fpi, Fb = methods[3](q2, nuclear), methods[4](q2, nuclear)
    return one_body + (charges.fpi + 2 * charges.fpi_theta)*Fpi + charges.fpi_theta*Fb
end

"""
    configure(isotope; matchmaker=nothing, include_two_body=true)

Return the unsquared scalar amplitude `method(q2)(poi)` with q² in fm⁻².
Direct `fp` and `fn` are effective charges at the evaluation momentum.
The full model additionally requires `fpi`, `fpi_theta` and both nuclear
responses `FPi` and `FEb`. Set `include_two_body=false` for one-body only.
"""
function configure(isotope::String; matchmaker::Union{Nothing,MatchMaker}=nothing,
                   include_two_body::Bool=true)
    tags = include_two_body ? ("M.plus", "M.minus", "FPi", "FEb") : ("M.plus", "M.minus")
    nuc = _coherent_responses(isotope, tags)
    data = nuc.data
    bibs = [d.bib for d in data]
    charges = include_two_body ? (fp=0.0, fn=0.0, fpi=0.0, fpi_theta=0.0) : (fp=0.0, fn=0.0)
    params = merge(nuc.params, charges)
    errors = merge(nuc.errors, map(_ -> nothing, charges))
    if !isnothing(matchmaker)
        issetequal(_names(matchmaker.target), keys(charges)) ||
            throw(ArgumentError("Scalar matchmaker must target $(keys(charges))"))
        params, errors = _reset_params(matchmaker, params, errors)
        if matchmaker isa ScalarMatching
            append!(data, matchmaker.data)
            append!(bibs, [d.bib for d in matchmaker.data])
            errors = merge(nuc.errors, matchmaker.errors)
        else
            push!(bibs, matchmaker.bib)
        end
    end
    priors = build_priors(params, errors)
    function evaluate(q2, inputs)
        p = merge(params, inputs)
        nuclear = NamedTuple{filter(k -> haskey(nuc.params, k), keys(inputs))}(inputs)
        matched = isnothing(matchmaker) ? nothing : _match(matchmaker, p)
        at(t) = _scalar(t, nuc.methods, nuclear, isnothing(matched) ? p : matched(t))
        return at.(q2)
    end
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true)
    return CEvNSScalarFormFactor(data, params, priors, merge_bibliographies(bibs),
                                method, collect(Symbol, keys(priors)))
end

end # module ScalarFormFactor
