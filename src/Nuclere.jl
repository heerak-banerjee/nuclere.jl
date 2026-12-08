module Nuclere
using TOML

# ============================================================================
# Phase 1: New Abstract Type Hierarchy
# ============================================================================

include("types.jl")  # Data, MatchMaker, FormFactor abstract types

# ============================================================================
# Phase 1-2: New Core Modules
# ============================================================================

include("DataRegistry.jl")
include("Bibliography.jl")
include("Assembly.jl")

# ============================================================================
# Legacy Abstract Types (to be deprecated)
# ============================================================================

abstract type DataRegistry end
abstract type NuclearResponse end
abstract type CEvNS end
abstract type WIMP_NREFT end

struct NuclearData <: DataRegistry end
struct HadronicData <: DataRegistry end
struct NuclearResponseLayer <: NuclearResponse end

struct CEvNSQuarks <: CEvNS end
struct CEvNSFormFactorLayer <: CEvNS end

include("data_registry.jl")
include("runtime_logs.jl")
include("parameterisations/nuclear_response.jl")
include("form_factors/spin_factors.jl")
include("form_factors/form_factor_inputs.jl")
include("form_factors/cevns/matching/weak_charge_matching.jl")
include("form_factors/cevns/matching/axial_matching.jl")
include("form_factors/cevns/quark_registry.jl")
include("form_factors/cevns/charge_form_factor.jl")
include("form_factors/cevns/axial_form_factor.jl")
include("form_factors/cevns/weak_form_factor.jl")
include("form_factors/cevns/cevns_form_factors.jl")
include("form_factors/wimp_nreft/matching/wimp_matching.jl")
include("form_factors/wimp_nreft/wimp_w_tensors.jl")
include("form_factors/wimp_nreft/wimp_nreft_form_factors.jl")

export # ============================================================================
       # Phase 1: New Abstract Types
       # ============================================================================
       Data,
       Nuclear,
       Hadronic,
       MatchMaker,
       NuclearResponseParameterization,
       WeakChargeMatching,
       AxialMatching,
       QuarkToNucleonMatching,
       FormFactor,
       CEvNSWeakFormFactor,
       CEvNSAxialFormFactor,
       WIMPNREFTResponseMatrix,
       
       # Phase 1-2: New Core Modules
       DataRegistry,
       Bibliography,
       Assembly,
       
       # ============================================================================
       # Legacy Exports (Deprecated, for backward compatibility)
       # ============================================================================
       DataRegistry,
       NuclearResponse,
       CEvNS,
       WIMP_NREFT,
       NuclearData,
       HadronicData,
    NuclearResponseLayer,
       CEvNSQuarks,
       CEvNSFormFactorLayer,
       load,
       unload,
       add,
       edit,
       remove,
       list,
       fetch,
    fetch_list,
       set,
       set_range,
       set_rule,
       configure,
       NuclearResponses,
       SpinFactors,
       CEvNSQuarkRegistry,
       ChargeFormFactor,
       AxialFormFactor,
       WeakFormFactor,
       CEvNSFormFactors,
       RuntimeLogs,
       WIMPNREFTMatching,
       WIMPNuclearTensors,
       WIMPNREFTFormFactors,
       WeakChargeMatching,
       AxialMatching,
       response_matrix_from_couplings,
       list_isotopes,
       list_nuclear_responses,
       list_hadronic_entries,
       list_data_versions,
       cevns_form_factors,
       wimp_nreft_responses,
       wimp_nreft_scan,
       wimp_nreft_match_couplings,
       wimp_v_transverse_squared,
       wimp_w_tensors,
       get_runtime_log,
       get_activity_log,
       get_test_log,
       reset_test_log!

const _DEFAULT_NUCLEAR_DATA_PATH = joinpath(@__DIR__, "data", "nuclear_data.toml")
const _DEFAULT_HADRONIC_DATA_PATH = joinpath(@__DIR__, "data", "hadronic_data.toml")
const _DEFAULT_VERSIONS_CATALOG_PATH = joinpath(@__DIR__, "data", "data_versions_catalog.toml")
const _GEV_TO_FM_INV = 5.067730716156395
const _GEV2_TO_FM2_INV = _GEV_TO_FM_INV^2

load(::NuclearData, path::String) = DataRegistryStore.load(:nuclear, path)
load(::HadronicData, path::String) = DataRegistryStore.load(:hadronic, path)

unload(::NuclearData) = DataRegistryStore.unload(:nuclear)
unload(::HadronicData) = DataRegistryStore.unload(:hadronic)

add(::NuclearData, args...; kwargs...) = DataRegistryStore.add(:nuclear, args...; kwargs...)
add(::HadronicData, args...; kwargs...) = DataRegistryStore.add(:hadronic, args...; kwargs...)

edit(::NuclearData, args...; kwargs...) = DataRegistryStore.edit(:nuclear, args...; kwargs...)
edit(::HadronicData, args...; kwargs...) = DataRegistryStore.edit(:hadronic, args...; kwargs...)

remove(::NuclearData, args...) = DataRegistryStore.remove(:nuclear, args...)
remove(::HadronicData, args...) = DataRegistryStore.remove(:hadronic, args...)

list(::NuclearData, args...) = DataRegistryStore.list(:nuclear, args...)
list(::HadronicData, args...) = DataRegistryStore.list(:hadronic, args...)

fetch(::NuclearData, args...) = DataRegistryStore.fetch(:nuclear, args...)
fetch(::HadronicData, args...) = DataRegistryStore.fetch(:hadronic, args...)
fetch_list(::NuclearData, args...) = DataRegistryStore.fetch_list(:nuclear, args...)
fetch_list(::HadronicData, args...) = DataRegistryStore.fetch_list(:hadronic, args...)

function configure(::NuclearResponseLayer; isotope::String, response::Union{Symbol,Nothing}=nothing,
    channel::Union{Symbol,Nothing}=nothing, source=nothing)
    (isnothing(response) != isnothing(channel)) ||
        error("Specify exactly one of response or channel.")
    if !isnothing(channel)
        isnothing(source) || error("source is only supported for individual responses.")
        return NuclearResponses.configure_spin(; isotope=isotope, channel=channel)
    end
    dataset = DataRegistryStore.get_response_raw(isotope, response)
    !isnothing(source) && dataset.source != source && error("Requested source '$source' does not match stored source '$(dataset.source)' for isotope '$isotope' and response '$response'.")
    b = DataRegistryStore.get_isotope_raw(isotope).b
    return NuclearResponses.configure(; dataset=dataset, b=b)
end

load(::CEvNSQuarks, path::String) = CEvNSQuarkRegistry.load(path)
unload(::CEvNSQuarks) = CEvNSQuarkRegistry.unload()
add(::CEvNSQuarks, args...; kwargs...) = CEvNSQuarkRegistry.add(args...; kwargs...)
set(::CEvNSQuarks, args...; kwargs...) = CEvNSQuarkRegistry.set(args...; kwargs...)
set_range(::CEvNSQuarks, args...) = CEvNSQuarkRegistry.set_range(args...)
fetch(::CEvNSQuarks, args...) = CEvNSQuarkRegistry.fetch(args...)
fetch_list(::CEvNSQuarks, args...) = CEvNSQuarkRegistry.fetch_list(args...)
remove(::CEvNSQuarks, args...) = CEvNSQuarkRegistry.remove(args...)
set_rule(::CEvNSQuarks, args...) = CEvNSQuarkRegistry.set_rule(args...)

configure(::CEvNSFormFactorLayer; kwargs...) = CEvNSFormFactors.configure(; kwargs...)

function list_isotopes(; nuclear_data_path::String=_DEFAULT_NUCLEAR_DATA_PATH)
    DataRegistryStore.load(:nuclear, nuclear_data_path)
    return DataRegistryStore.list(:nuclear)
end

function list_nuclear_responses(isotope::String; nuclear_data_path::String=_DEFAULT_NUCLEAR_DATA_PATH)
    DataRegistryStore.load(:nuclear, nuclear_data_path)
    return DataRegistryStore.list(:nuclear, isotope)
end

function list_hadronic_entries(; hadronic_data_path::String=_DEFAULT_HADRONIC_DATA_PATH)
    DataRegistryStore.load(:hadronic, hadronic_data_path)
    return DataRegistryStore.list_hadronic_entries()
end

function list_data_versions(; section::Symbol=:all,
    catalog_path::String=_DEFAULT_VERSIONS_CATALOG_PATH)
    catalog = TOML.parsefile(catalog_path)
    section == :all && return (
        meta = get(catalog, "meta", Dict{String,Any}()),
        nuclear = get(catalog, "nuclear", Dict{String,Any}()),
        hadronic = get(catalog, "hadronic", Dict{String,Any}()),
    )
    section == :nuclear && return get(catalog, "nuclear", Dict{String,Any}())
    section == :hadronic && return get(catalog, "hadronic", Dict{String,Any}())
    error("Unknown catalog section '$section'. Supported sections: :all, :nuclear, :hadronic.")
end

function cevns_form_factors(; isotope::String, q2_gev2,
    quark_couplings::NamedTuple=(CVu=0.193, CVd=-0.346),
    axial_quark_couplings::NamedTuple=(CAu=0.5, CAd=-0.5, CAs=0.0),
    include_delta::Bool=true,
    nuclear_data_path::String=_DEFAULT_NUCLEAR_DATA_PATH,
    hadronic_data_path::String=_DEFAULT_HADRONIC_DATA_PATH)
    model = CEvNSFormFactors.configure(;
        isotope=isotope,
        include_delta=include_delta,
        nuclear_data_path=nuclear_data_path,
        hadronic_data_path=hadronic_data_path,
    )
    weak_params = merge(model.params.weak_form_factor_from_quark, quark_couplings)
    axial_match_params = merge(model.params.axial_nucleon_couplings_from_quark, axial_quark_couplings)
    axial_params = merge(model.params.axial_form_factor_from_quark, axial_match_params)

    weak_nucleon = model.weak_nucleon_charges_from_quark(weak_params)
    axial_nucleon = model.axial_nucleon_couplings_from_quark(axial_match_params)
    q2_fm2 = q2_gev2 .* _GEV2_TO_FM2_INV

    return (
        weak = model.weak_form_factor_from_quark(q2_fm2)(weak_params),
        charge = model.charge_form_factor(q2_fm2)(model.params.charge_form_factor),
        axial = model.axial_form_factor_from_quark(q2_fm2)(axial_params),
        q2_gev2 = q2_gev2,
        q2_fm2 = q2_fm2,
        weak_nucleon_charges = weak_nucleon,
        axial_nucleon_couplings = axial_nucleon,
        params = (weak=weak_params, axial=axial_params),
    )
end

function wimp_nreft_responses(; isotope::String, q2_gev2,
    couplings=NamedTuple(),
    nuclear_data_path::String=_DEFAULT_NUCLEAR_DATA_PATH)
    model = WIMPNREFTFormFactors.configure(; isotope=isotope, nuclear_data_path=nuclear_data_path)
    active_couplings = couplings isa NamedTuple ? merge(model.params, couplings) : couplings
    q2_fm2 = q2_gev2 * _GEV2_TO_FM2_INV
    matrix = model.response_matrices(q2_fm2)(active_couplings)
    w_tensors = WIMPNuclearTensors.w_tensors_at_q2(isotope, q2_fm2)
    r_tensors = WIMPNREFTFormFactors.r_tensors_from_couplings(active_couplings)
    return (
        matrix = matrix,
        diagonal = [matrix[i, i] for i in 1:6],
        w_tensors = w_tensors,
        r_tensors = r_tensors,
        q2_gev2 = q2_gev2,
        q2_fm2 = q2_fm2,
        couplings = active_couplings,
    )
end

function wimp_nreft_scan(; isotope::String, q2_gev2::AbstractVector,
    couplings=NamedTuple(),
    nuclear_data_path::String=_DEFAULT_NUCLEAR_DATA_PATH)
    model = WIMPNREFTFormFactors.configure(; isotope=isotope, nuclear_data_path=nuclear_data_path)
    active_couplings = couplings isa NamedTuple ? merge(model.params, couplings) : couplings
    q2_fm2 = q2_gev2 .* _GEV2_TO_FM2_INV
    matrices = WIMPNREFTFormFactors.response_matrix_from_couplings_vector(isotope, q2_fm2, active_couplings)
    diagonals = hcat([matrices[i, i, :] for i in 1:6]...)
    w_tensors = [WIMPNuclearTensors.w_tensors_at_q2(isotope, q2) for q2 in q2_fm2]
    r_tensors = WIMPNREFTFormFactors.r_tensors_from_couplings(active_couplings)
    return (
        q2_gev2 = q2_gev2,
        q2_fm2 = q2_fm2,
        matrices = matrices,
        diagonals = diagonals,
        w_tensors = w_tensors,
        r_tensors = r_tensors,
        couplings = active_couplings,
    )
end

function wimp_w_tensors(; isotope::String, q2_gev2,
    nuclear_data_path::String=_DEFAULT_NUCLEAR_DATA_PATH)
    DataRegistryStore.load(:nuclear, nuclear_data_path)
    q2_fm2 = q2_gev2 .* _GEV2_TO_FM2_INV
    if q2_fm2 isa AbstractVector
        tensors = [WIMPNuclearTensors.w_tensors_at_q2(isotope, q2) for q2 in q2_fm2]
        return (q2_gev2=q2_gev2, q2_fm2=q2_fm2, tensors=tensors)
    end
    return (q2_gev2=q2_gev2, q2_fm2=q2_fm2, tensors=WIMPNuclearTensors.w_tensors_at_q2(isotope, q2_fm2))
end

get_runtime_log() = RuntimeLogs.get_runtime_log()
get_activity_log() = RuntimeLogs.get_activity_log()
get_test_log() = RuntimeLogs.get_test_log()
reset_test_log!() = RuntimeLogs.reset_test_log!()

function wimp_nreft_match_couplings(; wimp_spin=1//2, mediator_charge::Symbol=:uncharged,
    hadronic_mode::Symbol=:universal,
    params::NamedTuple,
    hadronic_data_path::String=_DEFAULT_HADRONIC_DATA_PATH)
    return WIMPNREFTMatching.match_couplings(;
        wimp_spin=wimp_spin,
        mediator_charge=mediator_charge,
        hadronic_mode=hadronic_mode,
        hadronic_data_path=hadronic_data_path,
        params=params,
    )
end

function wimp_v_transverse_squared(v_rel::Real, q2_gev2::Real, reduced_mass_gev::Real)
    return WIMPNREFTFormFactors.v_transverse_squared(v_rel, q2_gev2, reduced_mass_gev)
end

end # module Nuclere
