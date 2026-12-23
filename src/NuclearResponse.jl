"""
    NuclearResponse.jl

Nuclear response methods for direct integration into form factors.

This module fetches Nuclear Data from DataRegistry and returns a comprehensive
response structure that form factors can directly use for composition.

Parameterization strategy (param0, param_y, param_2y) is encoded in the Nuclear data
via its attached MatchMaker instance. The MatchMaker's rules function defines how
to evaluate the response given polynomial coefficients.

**Usage Pattern:**
```julia
response = get_nuclear_response("129Xe", "M.plus")

# Access components
data_metadata = response.data               # Vector{DataMetadata} with tag+bib
params = response.params                    # NamedTuple with namespaced param names
errors = response.errors                    # Reported coefficient errors
bibs = response.bibs                        # Vector{String} for merged bibliography
method = response.method                    # Function: (q2, params) -> value
```

**How it works:**
1. get_nuclear_response() fetches data from DataRegistry
2. Nuclear data includes parameterization MatchMaker
3. Parameterization.rules is called with coefficients
4. This returns a curried evaluator: q2 -> (params) -> response_value
5. The complete response struct is returned with all components
"""
module NuclearResponse

using ..Nuclere: Nuclear, Data
using ..DataRegistry: get_nuclear_data

export get_nuclear_response, NuclearResponseData, DataMetadata

"""
    struct DataMetadata

Lightweight metadata about a data source (tag and bibliography).

Used in NuclearResponseData.data to avoid bloating the response with full Data objects.

Fields:
- `tag::String` — Identifier for the data source (e.g., "133Cs.M.plus")
- `bib::String` — Bibliography/citation for this data
"""
struct DataMetadata
    tag::String
    bib::String
end

"""
    struct NuclearResponseData

Complete nuclear response data for form factor composition.

This structure provides everything downstream form factors need to integrate
nuclear responses into their own calculations.

Fields:
- `data::Vector{DataMetadata}` — Lightweight metadata (tag + bib) for each data source
- `params::NamedTuple` — Merged parameters with namespaced names (source_identifier_paramname)
- `errors::NamedTuple` — Raw measurement uncertainties (not yet converted to priors)
- `bibs::Vector{String}` — Bibliography for attribution
- `method::Function` — Evaluable response: (q2, params) → value

Design: This struct mirrors Data and FormFactor structure to allow seamless composition.
Downstream form factors can collect multiple NuclearResponseData and merge them
with their own hadronic data into a single coherent FormFactor.

Errors vs Priors: This struct returns raw `errors` (measurement uncertainties).
Assembly module converts errors → priors (Distributions), allowing user customization.

Parameter naming: Parameters are namespaced to avoid conflicts when composing.
Example: `term_0` from "133Cs.M.plus" becomes `M_plus_133Cs_term_0`
"""
struct NuclearResponseData
    data::Vector{DataMetadata}
    params::NamedTuple
    errors::NamedTuple
    bibs::Vector{String}
    method::Function
end

"""
    get_nuclear_response(isotope::String, response_type::String)
    
Fetch nuclear response data and return a comprehensive response structure.

**Arguments:**
  - isotope: Isotope symbol (e.g., "129Xe")
  - response_type: Response identifier (e.g., "M.plus", "M.minus")

**Returns:** NuclearResponseData
  - data: Vector containing metadata (tag, bib) for data sources
  - params: Merged parameters with namespaced names
  - errors: Raw measurement uncertainties (NOT priors; priors built by Assembly)
  - bibs: Vector containing the bibliography string
  - method: Evaluable response function (q2, params) → value

**How the response method works:**
  - Parameterization is encoded in data.parameterization (MatchMaker instance)
  - data.parameterization.rules is a function: coeffs -> q2 -> params -> response
  - We call: data.parameterization.rules(data.params) to get q2 -> params -> response
  - The method is wrapped as: response_method(q2, params)

**Form factor integration:**
Downstream form factors use Assembly module to merge multiple nuclear responses 
with hadronic data:

```julia
response = NuclearResponse.get_nuclear_response("136Xe", "FPi")

# In form factor construction (using Assembly):
all_data = [response, hadronic_data, ...]
merged_params = merge(response.params, hadronic_params, ...)
merged_errors = merge(response.errors, hadronic_errors, ...)
merged_priors = Assembly.build_priors(merged_errors, user_overrides)
merged_bibs = vcat(response.bibs, hadronic_bibs, ...)

ff = CEvNSWeakFormFactor(
    data = all_data,
    params = merged_params,
    priors = merged_priors,  # Built from errors, customizable
    bibs = merged_bibs,
    method = compose_responses(...),
    poi = ...
)
```

**Key design:** errors ≠ priors
  - `errors` are raw measurement uncertainties from this module
  - `priors` are built by Assembly from errors (user can customize)
  - This separates data from inference strategy
"""
function get_nuclear_response(isotope::String, response_type::String)
    return get_nuclear_response(get_nuclear_data("$isotope.$response_type"))
end

function _coherent_responses(isotope, tags)
    data = get_nuclear_data(["$isotope.$tag" for tag in tags])
    responses = map(get_nuclear_response, Tuple(data))
    params = merge(map(r -> r.params, responses)...)
    errors = merge(map(r -> r.errors, responses)...)
    measured = filter(k -> !isnothing(errors[k]), keys(errors))
    return (; data, params, errors=NamedTuple{measured}(errors), methods=map(r -> r.method, responses))
end

function _nucleon_pair(plus, minus, q2, inputs)
    a, b = plus(q2, inputs), minus(q2, inputs)
    return (a + b) / 2, (a - b) / 2
end

"""Build a response from an already fetched registry entry without reading the table again."""
function get_nuclear_response(nuclear_data::Nuclear)
    identifier = nuclear_data.tag
    isotope, response_type = split(identifier, "."; limit=2)
    
    # Extract parameterization MatchMaker
    parameterization = nuclear_data.parameterization
    if parameterization === nothing
        error("Nuclear data for '$identifier' has no parameterization MatchMaker attached")
    end
    
    # Namespace parameter names: "133Cs.M.plus" -> "M_plus_133Cs" 
    # Put response type first so symbol starts with letter (avoids var"..." wrapper)
    # Format: ResponseType_Isotope_term_N (e.g., M_plus_133Cs_term_0)
    response_safe = replace(replace(response_type, "." => "_"), "-" => "_")
    param_prefix = "$(response_safe)_$(isotope)"
    
    # Create namespaced params NamedTuple (order preserved from nuclear_data)
    namespaced_param_names = Symbol.("$(param_prefix)_", string.(keys(nuclear_data.params)))
    namespaced_param_values = collect(values(nuclear_data.params))
    namespaced_params = NamedTuple(zip(namespaced_param_names, namespaced_param_values))
    
    # Similarly handle errors - also already in matching order
    if !isempty(nuclear_data.errors)
        namespaced_error_names = Symbol.("$(param_prefix)_", string.(keys(nuclear_data.errors)))
        namespaced_error_values = collect(values(nuclear_data.errors))
        namespaced_errors = NamedTuple(zip(namespaced_error_names, namespaced_error_values))
    else
        namespaced_errors = NamedTuple()
    end
    
    # Call parameterization.rules with data coefficients (original param names)
    # This returns: q2 -> (params) -> response_value
    evaluator = parameterization.rules(nuclear_data.params)
    
    # Create a mapping from namespaced names back to original names
    # e.g., M_plus_129Xe_term_0 -> term_0
    namespaced_to_original = Dict()
    for (name, value) in pairs(nuclear_data.params)
        namespaced_name = Symbol("$(param_prefix)_$(name)")
        namespaced_to_original[namespaced_name] = name
    end
    
    # Wrap in a user-friendly response_method(q2, params)
    # Type-generic for AD compatibility (no forced Float64)
    function response_method(q2, params::NamedTuple = NamedTuple())
        # Remap namespaced parameter names back to original names
        # This allows users to pass params with namespaced names, and we convert them
        # to what the evaluator expects (original names)
        remapped_params = NamedTuple()
        if !isempty(params)
            remapped_dict = Dict()
            for (namespaced_name, value) in pairs(params)
                # Check if this is a namespaced name we know about
                if haskey(namespaced_to_original, namespaced_name)
                    original_name = namespaced_to_original[namespaced_name]
                    remapped_dict[original_name] = value
                else
                    # Unknown name, include it as-is (might be for other responses)
                    remapped_dict[namespaced_name] = value
                end
            end
            remapped_params = NamedTuple(remapped_dict)
        end
        
        # Get the params evaluator for this q2
        params_evaluator = evaluator(q2)
        # Evaluate at remapped params
        return params_evaluator(remapped_params)
    end
    
    # Return DataMetadata (lightweight) instead of full Data objects
    data_metadata = [DataMetadata(nuclear_data.tag, nuclear_data.bib)]
    
    # Return comprehensive structure for form factor composition
    return NuclearResponseData(
        data_metadata,                                           # Lightweight metadata
        namespaced_params,                                       # Namespaced parameters
        namespaced_errors,                                       # Raw errors (not priors)
        isempty(nuclear_data.bib) ? String[] : [nuclear_data.bib],  # Bibliography
        response_method                                          # Evaluable method
    )
end

end  # module NuclearResponse

