"""
Simulation-facing CEvNS components. Each component exports its own `params`
and `priors`; form-factor responses bind q^2 first and accept parameters last.

## Architecture (Refactored to use matching layer)

This module orchestrates form factor calculations with two distinct paths:

1. **Quark-level path** (new, via matching layer):
   User provides quark couplings (CVu, CVd, CAu, CAd, CAs)
   -> Matching layer converts to nucleon level (Qwp, Qwn, gAp, gAn)
   -> Form factors use nucleon couplings

2. **Nucleon-level path** (unchanged):
   User provides nucleon couplings (Qwp, Qwn, gAp, gAn) directly
   -> Form factors use nucleon couplings

The quark registry is no longer used. All quark couplings must be provided
by the user as function parameters.
"""
module CEvNSFormFactors

using Base: @kwdef
import ..Nuclere
using ..WeakFormFactor
using ..ChargeFormFactor
using ..AxialFormFactor
using ..NuclearResponses
using ..DataRegistryStore
using ..FormFactorInputs
using ..WeakChargeMatching
using ..AxialMatching

export CEvNSFormFactorModel, configure, get_params, get_priors, get_assets,
       get_weak_nucleon_charges_from_quark, get_axial_nucleon_couplings_from_quark,
       get_weak_form_factor_from_quark, get_weak_form_factor_from_nucleon,
       get_charge_form_factor, get_axial_form_factor_from_quark,
       get_axial_form_factor_from_nucleon, get_spin_structure_factors

@kwdef struct CEvNSFormFactorModel <: Nuclere.CEvNS
    params::NamedTuple
    priors::NamedTuple
    assets::NamedTuple
    components::NamedTuple
    weak_nucleon_charges_from_quark::Function
    axial_nucleon_couplings_from_quark::Function
    weak_form_factor_from_quark::Function
    weak_form_factor_from_nucleon::Function
    charge_form_factor::Function
    axial_form_factor_from_quark::Function
    axial_form_factor_from_nucleon::Function
    spin_structure_factors::Function
end

const _NUCLEAR_DATA_PATH = joinpath(@__DIR__, "..", "..", "data", "nuclear_data.toml")
const _HADRONIC_DATA_PATH = joinpath(@__DIR__, "..", "..", "data", "hadronic_data.toml")

function get_assets(; isotope::String, include_delta::Bool=true,
    nuclear_data_path::String=_NUCLEAR_DATA_PATH,
    hadronic_data_path::String=_HADRONIC_DATA_PATH)
    DataRegistryStore.load(:nuclear, nuclear_data_path)
    DataRegistryStore.load(:hadronic, hadronic_data_path)
    return (; isotope, include_delta, nuclear_data_path, hadronic_data_path)
end

"""
    _weak_charges_from_quark()

Configure weak charge matching using the matching layer.
Users provide CVu, CVd; matching converts to Qwp, Qwn.
"""
function _weak_charges_from_quark()
    return (
        params = (CVu=0.0, CVd=0.0),  # User must provide these
        priors = (CVu=nothing, CVd=nothing),
        response = params -> WeakChargeMatching.weak_charges(;
            CVu=params.CVu, CVd=params.CVd)
    )
end

"""
    _axial_couplings_from_quark()

Configure axial coupling matching using the matching layer.
Users provide CAu, CAd, CAs; matching converts to gAp, gAn.
Uses default hadronic inputs from matching module.
"""
function _axial_couplings_from_quark()
    match_config = AxialMatching.configure(; block=:SM_Weak)
    return (
        params = match_config.params,  # (CAu, CAd, CAs)
        priors = match_config.priors,
        response = match_config.response
    )
end

"""
    _weak_quark_via_matching(weak, charges)

Compose weak form factor from quark couplings via matching layer.
Flow: CVu, CVd -> (match) -> Qwp, Qwn -> (form factor) -> F_W(q^2)
"""
function _weak_quark_via_matching(weak, charges)
    return (
        params=merge(weak.params, charges.params),
        priors=merge(weak.priors, charges.priors),
        response=q2_fm2 -> params -> begin
            nucleon_charges = charges.response(params)
            weak.response(q2_fm2)(params, nucleon_charges.Qwp, nucleon_charges.Qwn)
        end,
    )
end

"""
    _weak_nucleon_direct(weak, nucleon_couplings)

Weak form factor from nucleon-level couplings (no matching).
Users provide Qwp, Qwn directly.
"""
function _weak_nucleon_direct(weak, nucleon_couplings)
    return (
        params=merge(weak.params, nucleon_couplings),
        priors=merge(weak.priors, (Qwp=nothing, Qwn=nothing)),
        response=q2_fm2 -> params -> weak.response(q2_fm2)(params, params.Qwp, params.Qwn),
    )
end

"""
    _axial_quark_via_matching(axial, couplings)

Compose axial form factor from quark couplings via matching layer.
Flow: CAu, CAd, CAs -> (match) -> gAp, gAn -> (form factor) -> F_A(q^2)
"""
function _axial_quark_via_matching(axial, couplings)
    return (
        params=merge(axial.params, couplings.params),
        priors=merge(axial.priors, couplings.priors),
        response=q2_fm2 -> params -> begin
            nucleon_couplings = couplings.response(params)
            axial.response(q2_fm2)(params, nucleon_couplings.gAp, nucleon_couplings.gAn)
        end,
    )
end

"""
    _axial_nucleon_direct(axial, nucleon_couplings)

Axial form factor from nucleon-level couplings (no matching).
Users provide gAp, gAn directly.
"""
function _axial_nucleon_direct(axial, nucleon_couplings)
    return (
        params=merge(axial.params, nucleon_couplings),
        priors=merge(axial.priors, (gAp=nothing, gAn=nothing)),
        response=q2_fm2 -> params -> axial.response(q2_fm2)(params, params.gAp, params.gAn),
    )
end

function _spin(isotope)
    if DataRegistryStore.get_isotope_raw(isotope).J == 0
        return (params=NamedTuple(), priors=NamedTuple(),
                response=q2_fm2 -> params -> error("Spin structure factors are not defined for isotope '$isotope' because it has J = 0."))
    end
    transverse = NuclearResponses.configure_spin(; isotope=isotope, channel=:transverse)
    longitudinal = NuclearResponses.configure_spin(; isotope=isotope, channel=:longitudinal)
    channels = Tuple(channel for (channel, model) in
        ((:transverse, transverse), (:longitudinal, longitudinal)) if haskey(model.params, :responses))
    models = (transverse=transverse, longitudinal=longitudinal)
    responses = NamedTuple{channels}(Tuple(getfield(models, channel).params.responses for channel in channels))
    response_priors = NamedTuple{channels}(Tuple(getfield(models, channel).priors.responses for channel in channels))
    params = isempty(channels) ? (rA2=transverse.params.rA2,) :
        (rA2=transverse.params.rA2, responses=responses)
    priors = isempty(channels) ? (rA2=transverse.priors.rA2,) :
        (rA2=transverse.priors.rA2, responses=response_priors)
    channel_params = (p, channel) -> channel in channels ?
        (rA2=p.rA2, responses=getfield(p.responses, channel)) : (rA2=p.rA2,)
    return (
        params=params,
        priors=priors,
        response=q2_fm2 -> params -> (
            transverse=transverse.response(q2_fm2)(channel_params(params, :transverse)),
            longitudinal=longitudinal.response(q2_fm2)(channel_params(params, :longitudinal))),
    )
end

"""
    _components(assets)

Configure all CEvNS components using the matching layer for quark-level paths.
"""
function _components(assets)
    # Matching layer components (quark -> nucleon)
    weak_charges = _weak_charges_from_quark()
    axial_couplings = _axial_couplings_from_quark()
    
    # Form factor components (nucleon -> observable)
    weak = WeakFormFactor.configure(assets.isotope)
    charge = ChargeFormFactor.configure(assets.isotope)
    axial = AxialFormFactor.configure(assets.isotope; include_delta=assets.include_delta)
    
    return (
        weak_nucleon_charges_from_quark=weak_charges,
        axial_nucleon_couplings_from_quark=axial_couplings,
        weak_form_factor_from_quark=_weak_quark_via_matching(weak, weak_charges),
        weak_form_factor_from_nucleon=_weak_nucleon_direct(weak, (Qwp=0.0, Qwn=0.0)),
        charge_form_factor=charge,
        axial_form_factor_from_quark=_axial_quark_via_matching(axial, axial_couplings),
        axial_form_factor_from_nucleon=_axial_nucleon_direct(axial, (gAp=0.0, gAn=0.0)),
        spin_structure_factors=_spin(assets.isotope),
    )
end

get_params(components::NamedTuple) = haskey(components, :params) ? components.params : map(component -> component.params, components)
get_priors(components::NamedTuple) = haskey(components, :priors) ? components.priors : map(component -> component.priors, components)
get_params(model::CEvNSFormFactorModel) = model.params
get_priors(model::CEvNSFormFactorModel) = model.priors

function _component(assets, name::Symbol)
    name == :weak_nucleon_charges_from_quark && return _weak_charges_from_quark()
    name == :axial_nucleon_couplings_from_quark && return _axial_couplings_from_quark()
    name == :weak_form_factor_from_quark &&
        return _weak_quark_via_matching(WeakFormFactor.configure(assets.isotope), _weak_charges_from_quark())
    name == :weak_form_factor_from_nucleon &&
        return _weak_nucleon_direct(WeakFormFactor.configure(assets.isotope), (Qwp=0.0, Qwn=0.0))
    name == :charge_form_factor && return ChargeFormFactor.configure(assets.isotope)
    name == :axial_form_factor_from_quark &&
        return _axial_quark_via_matching(AxialFormFactor.configure(assets.isotope; include_delta=assets.include_delta),
                            _axial_couplings_from_quark())
    name == :axial_form_factor_from_nucleon &&
        return _axial_nucleon_direct(AxialFormFactor.configure(assets.isotope; include_delta=assets.include_delta),
                              (gAp=0.0, gAn=0.0))
    name == :spin_structure_factors && return _spin(assets.isotope)
    error("Unknown CEvNS component '$name'.")
end

function configure(; component::Union{Symbol,Nothing}=nothing, kwargs...)
    assets = get_assets(; kwargs...)
    if !isnothing(component)
        return merge(_component(assets, component), (; assets))
    end
    components = _components(assets)
    return CEvNSFormFactorModel(
        params=get_params(components), priors=get_priors(components),
        assets=assets, components=components,
        weak_nucleon_charges_from_quark=components.weak_nucleon_charges_from_quark.response,
        axial_nucleon_couplings_from_quark=components.axial_nucleon_couplings_from_quark.response,
        weak_form_factor_from_quark=components.weak_form_factor_from_quark.response,
        weak_form_factor_from_nucleon=components.weak_form_factor_from_nucleon.response,
        charge_form_factor=components.charge_form_factor.response,
        axial_form_factor_from_quark=components.axial_form_factor_from_quark.response,
        axial_form_factor_from_nucleon=components.axial_form_factor_from_nucleon.response,
        spin_structure_factors=components.spin_structure_factors.response,
    )
end

get_weak_nucleon_charges_from_quark(assets::NamedTuple) = _weak_charges_from_quark().response
get_axial_nucleon_couplings_from_quark(assets::NamedTuple) = _axial_couplings_from_quark().response
get_weak_form_factor_from_quark(assets::NamedTuple) =
    _weak_quark_via_matching(WeakFormFactor.configure(assets.isotope), _weak_charges_from_quark()).response
get_weak_form_factor_from_nucleon(assets::NamedTuple) =
    _weak_nucleon_direct(WeakFormFactor.configure(assets.isotope), (Qwp=0.0, Qwn=0.0)).response
get_charge_form_factor(assets::NamedTuple) = ChargeFormFactor.configure(assets.isotope).response
get_axial_form_factor_from_quark(assets::NamedTuple) =
    _axial_quark_via_matching(AxialFormFactor.configure(assets.isotope; include_delta=assets.include_delta), _axial_couplings_from_quark()).response
get_axial_form_factor_from_nucleon(assets::NamedTuple) =
    _axial_nucleon_direct(AxialFormFactor.configure(assets.isotope; include_delta=assets.include_delta), (gAp=0.0, gAn=0.0)).response
get_spin_structure_factors(assets::NamedTuple) = _spin(assets.isotope).response

end # module CEvNSFormFactors
