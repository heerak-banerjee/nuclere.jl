"""Axial CEvNS form factor from transverse nuclear spin structure factors."""
module AxialFormFactor

using ..Nuclere: CEvNSAxialFormFactor, MatchMaker
using ..Assembly: POIMethod, build_priors, merge_bibliographies
using ..Matchmakers: _axial_inputs, _axial_sm, _match, _reset_params, _names
import ..SpinFactors

export configure

"""
    configure(isotope; matchmaker=nothing, include_delta=true)

Return a form factor with `ff.method(q2)(poi)` for scalar or array q² in fm⁻².
The default nucleon charges `gA_p` and `gA_n` are replaced by source inputs
when a matchmaker is supplied. Only the transverse channel enters the result.
Set `include_delta=false` to disable the axial radius correction.
"""
function configure(isotope::String; matchmaker::Union{Nothing,MatchMaker}=nothing,
                   include_delta::Bool=true)::CEvNSAxialFormFactor
    spin, J = SpinFactors._configure(isotope, :transverse, include_delta)
    data = copy(spin.data)
    bibs = copy(spin.bibs)
    targets = (:gA_p, :gA_n)
    if !isnothing(matchmaker) && issetequal(_names(matchmaker.target), targets)
        charges = charge_errors = (gA_p=nothing, gA_n=nothing)
    else
        proton, uncertainties, bib, hadronic, couplings = _axial_inputs()
        charges = _axial_sm(couplings, proton)
        u, d, s = uncertainties
        σ(e...) = any(isnothing, e) ? nothing : hypot((values(couplings) .* e)...)
        charge_errors = (gA_p=σ(u,d,s), gA_n=σ(d,u,s))
        append!(data, hadronic)
        push!(bibs, bib)
    end
    params = merge(spin.params, charges)
    errors = merge(spin.method.errors, charge_errors)
    if !isnothing(matchmaker)
        issubset(_names(matchmaker.target), targets) ||
            throw(ArgumentError("Axial matching must target gA_p or gA_n"))
        params, errors = _reset_params(matchmaker, params, errors)
        push!(bibs, matchmaker.bib)
    end
    priors = build_priors(params, errors)
    prefactor = 8π / (2J + 1)
    function evaluate(q2, inputs)
        p = merge(params, inputs)
        matched = isnothing(matchmaker) ? nothing : _match(matchmaker, p)
        # The outer POI selection already filters inputs, including newly varied multipoles.
        components = spin.method.evaluate(q2, inputs)
        function combine(t, S00, S01, S11)
            couplings = isnothing(matched) ? p : merge(p, matched(t))
            return prefactor * SpinFactors._contract(couplings.gA_p, couplings.gA_n, S00, S01, S11)
        end
        return combine.(q2, components.S00, components.S01, components.S11)
    end
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true)
    return CEvNSAxialFormFactor(data, params, priors, merge_bibliographies(bibs),
                               method, collect(keys(priors)))
end

end # module AxialFormFactor
