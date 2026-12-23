"""Nuclear electric charge amplitude, normalized to unity at zero momentum."""
module ChargeFormFactor

using ..Nuclere: CEvNSChargeFormFactor, HadronicMatching, MatchMaker, Data
using ..DataRegistry: get_isotope_info, get_hadronic_data
using ..Matchmakers: _nucleon_inputs, _match, _names, _reset_params
using ..NuclearResponse: _coherent_responses, _nucleon_pair
using ..Assembly: POIMethod, build_priors, merge_bibliographies

export configure, ChargeMatching, ProtonRadius

const ChargeMatching = HadronicMatching{:charge}

"""Match the proton rms charge radius `rp` (fm) to `r2Ep` (fm²)."""
function ProtonRadius()
    radius = get_hadronic_data(_TAGS.r2Ep)
    rp = sqrt(radius.params.value)
    uncertainty = get(radius.errors, :error, nothing)
    err = isnothing(uncertainty) ? nothing : uncertainty / (2rp)
    return ChargeMatching((:rp,), p -> (r2Ep=p.rp^2,), (:r2Ep,),
                          (; rp), (rp=err,), radius.bib, Data[radius])
end

const _TAGS = (r2Ep="radii.proton", r2En="radii.neutron",
               kappa_p="magnetic_moments.proton", kappa_n="magnetic_moments.neutron")

function _charge(q2, Z, methods, nuclear, p, hbarc)
    Mplus, Mminus, Pplus, Pminus = methods
    Mp, Mn = _nucleon_pair(Mplus, Mminus, q2, nuclear)
    Pp, Pn = _nucleon_pair(Pplus, Pminus, q2, nuclear)
    t = -q2
    recoil = t * (hbarc / p.mN)^2 / 4
    electric = (1 + p.r2Ep*t/6 + recoil/2)*Mp + p.r2En*t/6*Mn
    spin_orbit = (1 + 2 * p.kappa_p)*Pp + 2 * p.kappa_n*Pn
    return (electric - recoil*spin_orbit) / Z
end

"""
Build `method(q2)(poi)` for q² in fm⁻², radii squared in fm² and `mN` in GeV.
Use `matchmaker=ProtonRadius()` or match any subset of `r2Ep`, `r2En`,
`kappa_p`, `kappa_n` with `rules(inputs)` or `rules(q2, inputs)`.
"""
function configure(isotope::String; matchmaker::Union{Nothing,MatchMaker}=nothing)
    Z = get_isotope_info(isotope).Z
    iszero(Z) && error("Charge form factor undefined for $isotope (Z = 0)")
    had = _nucleon_inputs(_TAGS)
    nuc = _coherent_responses(isotope, ("M.plus", "M.minus", "PhiPrimePrime.plus", "PhiPrimePrime.minus"))
    data = vcat(had.data, nuc.data)
    params = merge(had.params, nuc.params)
    errors = merge(had.errors, nuc.errors)
    bibs = [d.bib for d in data]
    if !isnothing(matchmaker)
        issubset(_names(matchmaker.target), keys(_TAGS)) ||
            throw(ArgumentError("Charge matching must target electric radii or magnetic moments"))
        params, errors = _reset_params(matchmaker, params, errors)
        push!(bibs, matchmaker.bib)
        if matchmaker isa ChargeMatching
            for d in matchmaker.data
                any(existing -> existing.tag == d.tag, data) && continue
                push!(data, d)
                push!(bibs, d.bib)
            end
        end
    end
    priors = build_priors(params, errors)
    function evaluate(q2, inputs)
        p = merge(params, inputs)
        nuclear = NamedTuple{filter(k -> haskey(nuc.params, k), keys(inputs))}(inputs)
        matched = isnothing(matchmaker) ? nothing : _match(matchmaker, p)
        function at(t)
            inputs = isnothing(matched) ? p : merge(p, matched(t))
            return _charge(t, Z, nuc.methods, nuclear, inputs, had.hbarc)
        end
        return at.(q2)
    end
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true)
    return CEvNSChargeFormFactor(data, params, priors, merge_bibliographies(bibs), method, collect(Symbol, keys(priors)))
end

end # module ChargeFormFactor
