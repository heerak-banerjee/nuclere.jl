"""Weak nuclear form factor for coherent elastic neutrino-nucleus scattering."""
module WeakFormFactor

using ..Nuclere: CEvNSWeakFormFactor, MatchMaker
using ..NuclearResponse: _coherent_responses, _nucleon_pair
using ..DataRegistry: get_isotope_info
using ..Assembly: POIMethod, build_priors, merge_bibliographies
using ..Matchmakers: WeakChargeSM, _reset_params, _match, _nucleon_inputs

export configure

const _NUCLEAR_TAGS = ("M.plus", "M.minus", "PhiPrimePrime.plus", "PhiPrimePrime.minus")
const _HADRONIC_TAGS = (
    mN_p = "masses.nucleon.proton", mN_n = "masses.nucleon.neutron",
    r2Ep = "radii.proton", r2En = "radii.neutron", r2Es = "radii.strange",
    kappa_p = "magnetic_moments.proton", kappa_n = "magnetic_moments.neutron",
    kappa_s = "magnetic_moments.strange",
)

function _weak_form_factor_kernel(q2, Z, N, responses, nuclear, p, charges, hbarc)
    Mplus, Mminus, Phiplus, Phiminus = responses
    FMp, FMn = _nucleon_pair(Mplus, Mminus, q2, nuclear)
    FPhip, FPhin = _nucleon_pair(Phiplus, Phiminus, q2, nuclear)

    (; Qwp, Qwn) = charges
    (; r2Ep, r2En, r2Es) = p
    κp, κn, κs = p.kappa_p, p.kappa_n, p.kappa_s
    mN = p.mN / hbarc
    Qw = Z * Qwp + N * Qwn
    floor_val = 1e-12
    sign_Qw = ifelse(Qw >= 0, 1.0, -1.0)
    Qw_safe = ifelse(abs(Qw) < floor_val, floor_val * sign_Qw, Qw)
    t = -q2

    term_p = (Qwp * (1 + r2Ep * t / 6 + t / (8 * mN^2)) +
              Qwn * (r2En + r2Es) * t / 6) * FMp
    term_n = (Qwn * (1 + (r2Ep + r2Es) * t / 6 + t / (8 * mN^2)) +
              Qwp * r2En * t / 6) * FMn
    so_p = -((Qwp * (1 + 2κp) + 2Qwn * (κn + κs)) * t / (4 * mN^2)) * FPhip
    so_n = -((Qwn * (1 + 2κp + 2κs) + 2Qwp * κn) * t / (4 * mN^2)) * FPhin
    return (term_p + term_n + so_p + so_n) / Qw_safe
end

"""
    configure(isotope; nuclear_tags, hadronic_tags, matchmaker=nothing)

Load inputs once and return a weak form factor. `ff.method(q2)(poi)` accepts
scalar or array q² in fm⁻² and uses nominal values for omitted inputs.
Matching rules accept `rules(source)` or `rules(q2, source)` for each scalar q².
Measured inputs and free charges or matching sources form the initial POI.
Direct charge priors inherit only the SM weak mixing angle uncertainty.
`mN` is the arithmetic mean of the proton and neutron masses in GeV.
"""
function configure(
    isotope::String;
    nuclear_tags::Vector{String} = collect(_NUCLEAR_TAGS),
    hadronic_tags::Vector{String} = collect(values(_HADRONIC_TAGS)),
    matchmaker::Union{Nothing, MatchMaker} = nothing,
)::CEvNSWeakFormFactor
    (; Z, N) = get_isotope_info(isotope)
    issetequal(hadronic_tags, values(_HADRONIC_TAGS)) ||
        throw(ArgumentError("Weak form factor requires inputs $(values(_HADRONIC_TAGS))"))
    issetequal(nuclear_tags, _NUCLEAR_TAGS) ||
        throw(ArgumentError("Weak form factor requires responses $_NUCLEAR_TAGS"))
    had = _nucleon_inputs(Base.structdiff(_HADRONIC_TAGS, NamedTuple{(:mN_p, :mN_n)}))
    nuc = _coherent_responses(isotope, _NUCLEAR_TAGS)
    data = vcat(had.data, nuc.data)

    charges = (Qwp = -0.075, Qwn = 1.0)
    params = merge(had.params, nuc.params, charges)
    # Qwp = 4 sin²θ_W - 1, while Qwn is independent of the mixing angle.
    charge_errors = (Qwp = 4 * WeakChargeSM.errors.sin2theta_W, Qwn = 0.0)
    errors = merge(had.errors, nuc.errors, charge_errors)
    bibs = [d.bib for d in data]
    if !isnothing(matchmaker)
        params, errors = _reset_params(matchmaker, params, errors)
        push!(bibs, matchmaker.bib)
    end
    priors = build_priors(params, errors)
    evaluate = _create_method(Z, N, nuc.methods, params, keys(nuc.params), matchmaker, had.hbarc)
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true)
    return CEvNSWeakFormFactor(data, params, priors, merge_bibliographies(bibs), method, collect(keys(priors)))
end

function _create_method(Z, N, methods, params, nuclear_keys, matchmaker, hbarc)
    return function (q2, inputs::NamedTuple)
        p = merge(params, inputs)
        varied = filter(k -> k in nuclear_keys, keys(inputs))
        nuclear = NamedTuple{varied}(inputs)
        match = isnothing(matchmaker) ? nothing : _match(matchmaker, p)
        function at_momentum(t)
            charges = isnothing(match) ? p : merge(p, match(t))
            return _weak_form_factor_kernel(t, Z, N, methods, nuclear, p, charges, hbarc)
        end
        return at_momentum.(q2)
    end
end

end # module WeakFormFactor
