module Nuclere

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
include("form_factors/wimp_nreft/wimp_nreft_form_factors.jl")

export DataRegistry,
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
       WIMPNREFTFormFactors,
       WeakChargeMatching,
       AxialMatching,
       response_matrix_from_couplings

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

end # module Nuclere
