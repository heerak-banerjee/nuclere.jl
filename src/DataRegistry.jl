"""
    DataRegistry.jl

Centralized, query-based data access with environment-aware paths.

Design:
- Paths configured via environment (not user code)
- On-demand queries (lazy evaluation, no block loading)
- Caching to avoid redundant file reads
- Returns Data instances (Nuclear, Hadronic)

User flow:
  set_data_path(:nuclear, "path/to/nuclear_data.toml")
  set_data_path(:hadronic, "path/to/hadronic_data.toml")
  
  xe_data = get_nuclear_data("129Xe")  # Returns Nuclear instance
  had_data = get_hadronic_data()       # Returns Hadronic instance
"""

module DataRegistry

using TOML
using Distributions: Normal

export set_data_path,
       get_nuclear_data,
       get_hadronic_data,
       clear_cache

# ============================================================================
# Global State
# ============================================================================

const _DATA_PATHS = Dict{Symbol, String}()
const _NUCLEAR_CACHE = Dict{String, Any}()
const _HADRONIC_CACHE = Dict{String, Any}()

# ============================================================================
# Public API
# ============================================================================

"""
    set_data_path(data_type::Symbol, path::String)

Configure data path for a data type.

Arguments:
- `data_type::Symbol` — `:nuclear` or `:hadronic`
- `path::String` — Full path to TOML file

Call once per session, typically in startup.

Example:
```julia
set_data_path(:nuclear, "/path/to/nuclear_data.toml")
set_data_path(:hadronic, "/path/to/hadronic_data.toml")
```
"""
function set_data_path(data_type::Symbol, path::String)
    data_type in (:nuclear, :hadronic) || 
        error("data_type must be :nuclear or :hadronic, got :$data_type")
    
    isfile(path) || error("Path does not exist: $path")
    
    _DATA_PATHS[data_type] = path
    
    # Clear relevant cache when path changes
    if data_type == :nuclear
        empty!(_NUCLEAR_CACHE)
    else
        empty!(_HADRONIC_CACHE)
    end
    
    return nothing
end

"""
    get_nuclear_data(isotope::String)::Any

Query nuclear data for a specific isotope.

Loads from cached data or file (lazy evaluation). Returns a Nuclear instance
(from parent module Nuclere) with all provenance information (params, errors, bibliography).

Arguments:
- `isotope::String` — Isotope name (e.g., "129Xe", "133Cs")

Returns:
- Nuclear instance with params, errors, bib, method, and parameterization

Throws:
- Error if data path not configured (call `set_data_path(:nuclear, path)` first)
- Error if isotope not found in data file
"""
function get_nuclear_data(isotope::String)
    haskey(_DATA_PATHS, :nuclear) || 
        error("Nuclear data path not configured. Call set_data_path(:nuclear, path) first.")
    
    # Return from cache if available
    if haskey(_NUCLEAR_CACHE, isotope)
        return _NUCLEAR_CACHE[isotope]
    end
    
    # Load from file
    path = _DATA_PATHS[:nuclear]
    data = TOML.parsefile(path)
    
    isotope_key = _find_isotope_key(data, isotope)
    isotope_data = data["isotopes"][isotope_key]
    
    # Extract fields
    params = _extract_params(isotope_data, "terms")
    errors = _extract_errors(isotope_data, "terms")
    bib = get(isotope_data, "bibliography", String[])
    method_str = get(isotope_data, "parameterisation", "param0")
    method = Symbol(method_str)
    
    # Create parameterization stub (actual impl in Phase 2)
    # Using a dict to avoid circular dependency
    parameterization = Dict(
        :source => :raw_nuclear_response_dataset,
        :rules => identity,
        :target => nothing,
        :method => method
    )
    
    # Create Nuclear instance using parent module's constructor
    # Since we can't import, we create a tuple that parent will wrap
    nuclear_data = (
        :Nuclear,
        params,
        errors,
        bib,
        method,
        parameterization
    )
    
    _NUCLEAR_CACHE[isotope] = nuclear_data
    return nuclear_data
end

"""
    get_hadronic_data()::Any

Query hadronic matrix element data.

Loads from cached data or file (lazy evaluation). Returns a Hadronic instance
(from parent module Nuclere) with all provenance information (params, errors, bibliography).

Returns:
- Hadronic instance with params, errors, bib

Throws:
- Error if data path not configured (call `set_data_path(:hadronic, path)` first)
"""
function get_hadronic_data()
    haskey(_DATA_PATHS, :hadronic) || 
        error("Hadronic data path not configured. Call set_data_path(:hadronic, path) first.")
    
    # Return from cache if available (use empty string as cache key)
    cache_key = "__global__"
    if haskey(_HADRONIC_CACHE, cache_key)
        return _HADRONIC_CACHE[cache_key]
    end
    
    # Load from file
    path = _DATA_PATHS[:hadronic]
    data = TOML.parsefile(path)
    
    # Extract all hadronic parameters
    params = _extract_hadronic_params(data)
    errors = _extract_hadronic_errors(data)
    bib = get(data, "bibliography", String[])
    
    # Create Hadronic instance as tuple (Phase 2 will wrap properly)
    hadronic_data = (
        :Hadronic,
        params,
        errors,
        bib
    )
    
    _HADRONIC_CACHE[cache_key] = hadronic_data
    return hadronic_data
end

"""
    clear_cache()

Clear all cached data instances.

Useful for testing or when data files have been modified externally.
Data will be reloaded from file on next query.
"""
function clear_cache()
    empty!(_NUCLEAR_CACHE)
    empty!(_HADRONIC_CACHE)
    return nothing
end

# ============================================================================
# Internal Helper Functions
# ============================================================================

"""
    _find_isotope_key(data::Dict, isotope::String)::String

Find the isotope key in TOML data structure.

Handles various naming conventions (e.g., "129Xe", "xe129", "Xe-129").
"""
function _find_isotope_key(data::Dict, isotope::String)
    isotopes = get(data, "isotopes", Dict())
    
    # Try exact match first
    haskey(isotopes, isotope) && return isotope
    
    # Try case-insensitive variants
    for key in keys(isotopes)
        lowercase(key) == lowercase(isotope) && return key
    end
    
    # Try stripping common separators and re-matching
    normalized = replace(isotope, r"[-_]" => "")
    for key in keys(isotopes)
        norm_key = replace(key, r"[-_]" => "")
        lowercase(norm_key) == lowercase(normalized) && return key
    end
    
    error("Isotope '$isotope' not found in nuclear data. Available: $(join(keys(isotopes), ", "))")
end

"""
    _extract_params(data::Dict, field::String)::NamedTuple

Extract parameters from TOML data structure.

Builds a NamedTuple from the specified field, extracting nominal values.
"""
function _extract_params(data::Dict, field::String)
    if !haskey(data, field)
        return NamedTuple()
    end
    
    field_data = data[field]
    
    if field_data isa Vector
        # Array of terms (e.g., nuclear response coefficients)
        values = Pair{Symbol, Any}[]
        for (i, term) in enumerate(field_data)
            if term isa Dict && haskey(term, "coeff")
                # For Phase 1, flatten into indexed symbols
                # e.g., terms[1] → term_1
                push!(values, Symbol("term_$i") => term["coeff"])
            end
        end
        return isempty(values) ? NamedTuple() : NamedTuple(values)
    elseif field_data isa Dict
        # Nested parameters (e.g., hadronic matrix elements)
        values = Pair{Symbol, Any}[]
        for (key, value) in field_data
            if value isa Dict && haskey(value, "coeff")
                push!(values, Symbol(key) => value["coeff"])
            elseif value isa Real
                push!(values, Symbol(key) => value)
            end
        end
        return isempty(values) ? NamedTuple() : NamedTuple(values)
    end
    
    return NamedTuple()
end

"""
    _extract_errors(data::Dict, field::String)::NamedTuple

Extract error/uncertainty information from TOML data structure.

Builds a NamedTuple from the specified field, extracting error values.
Returns `nothing` for parameters without errors.
"""
function _extract_errors(data::Dict, field::String)
    if !haskey(data, field)
        return NamedTuple()
    end
    
    field_data = data[field]
    
    if field_data isa Vector
        # Array of terms
        values = Pair{Symbol, Any}[]
        for (i, term) in enumerate(field_data)
            if term isa Dict
                err = get(term, "err", nothing)
                push!(values, Symbol("term_$i") => err)
            else
                push!(values, Symbol("term_$i") => nothing)
            end
        end
        return isempty(values) ? NamedTuple() : NamedTuple(values)
    elseif field_data isa Dict
        # Nested parameters
        values = Pair{Symbol, Any}[]
        for (key, value) in field_data
            if value isa Dict
                err = get(value, "err", nothing)
                push!(values, Symbol(key) => err)
            else
                push!(values, Symbol(key) => nothing)
            end
        end
        return isempty(values) ? NamedTuple() : NamedTuple(values)
    end
    
    return NamedTuple()
end

"""
    _extract_hadronic_params(data::Dict)::NamedTuple

Extract all hadronic matrix element parameters from TOML.
"""
function _extract_hadronic_params(data::Dict)
    # Flatten hadronic data structure into a single NamedTuple
    values = Pair{Symbol, Any}[]
    
    for (category, cat_data) in data
        category in ("bibliography", "metadata") && continue
        
        if cat_data isa Dict
            for (key, value) in cat_data
                if value isa Real
                    push!(values, Symbol("$(category)_$key") => value)
                elseif value isa Dict && haskey(value, "coeff")
                    push!(values, Symbol("$(category)_$key") => value["coeff"])
                end
            end
        end
    end
    
    return isempty(values) ? NamedTuple() : NamedTuple(values)
end

"""
    _extract_hadronic_errors(data::Dict)::NamedTuple

Extract all hadronic matrix element errors from TOML.
"""
function _extract_hadronic_errors(data::Dict)
    # Flatten hadronic error structure into a single NamedTuple
    values = Pair{Symbol, Any}[]
    
    for (category, cat_data) in data
        category in ("bibliography", "metadata") && continue
        
        if cat_data isa Dict
            for (key, value) in cat_data
                if value isa Dict
                    err = get(value, "err", nothing)
                    push!(values, Symbol("$(category)_$key") => err)
                else
                    push!(values, Symbol("$(category)_$key") => nothing)
                end
            end
        end
    end
    
    return isempty(values) ? NamedTuple() : NamedTuple(values)
end

end  # module DataRegistry
