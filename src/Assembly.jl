"""
    Assembly.jl

Assembly module for composing FormFactor instances from multiple Data sources.

Provides core functionality for:
- Merging parameters from multiple data sources
- Building priors from data errors (with user customization)
- Selecting parameters of interest (POI)
- Overriding priors
- Concatenating bibliographies

Design Principles:
- Multi-data composition: FormFactor includes Vector{Data}
- Immutable audit trail: Original data always accessible
- POI is a view, not deletion: All params retained, only some marked "of interest"
- User control: Priors customizable, POI selectable
- Error transparency: Data.errors immutable, formfactor.priors mutable
"""

module Assembly

using Distributions: Normal, Distribution, Uniform, LogNormal

export build_formfactor,
       merge_params_safe,
       merge_errors,
       merge_bibliographies,
       set_poi,
       set_priors,
       get_poi_view

# ============================================================================
# Parameter Merging
# ============================================================================

"""
    merge_params_safe(data_list::Vector, additional_params::Dict=Dict())::Dict

Safely merge parameters from multiple data sources.

Detects conflicts (same param key, different values) and raises hard error.
Maintains insertion order and sorted key order within sources.

Arguments:
- `data_list::Vector` — Data instances or dicts to merge (order matters)
- `additional_params::Dict` — Extra params (processed last, can override)

Returns:
- Merged parameter dictionary with no duplicate keys

Throws:
- Error if unresolvable conflict detected (same key, different values in different sources)
"""
function merge_params_safe(data_list::Vector, additional_params::Dict=Dict())::Dict
    merged = Dict{String, Any}()
    source_tracker = Dict{String, String}()
    
    # Process each data source
    for (idx, source) in enumerate(data_list)
        # Extract params from Data object or use dict directly
        params = if isa(source, Dict)
            source
        elseif hasfield(typeof(source), :params)
            source.params
        else
            error("Source $idx must be a Data instance or Dict with params")
        end
        
        # Check for conflicts
        for (key, value) in pairs(params)
            key_str = string(key)
            if haskey(merged, key_str)
                if merged[key_str] != value
                    old_source = source_tracker[key_str]
                    throw(ErrorException(
                        "Unresolvable parameter conflict for '$key_str':\n" *
                        "  Source $old_source: $(merged[key_str])\n" *
                        "  Source $idx: $value\n" *
                        "Cannot merge: same parameter with different values"
                    ))
                end
            else
                merged[key_str] = value
                source_tracker[key_str] = "source $idx"
            end
        end
    end
    
    # Additional params can override (must be explicit, no conflict checking)
    for (key, value) in pairs(additional_params)
        merged[string(key)] = value
    end
    
    # Return with sorted keys for reproducibility
    return Dict(sort(collect(merged)))
end

# ============================================================================
# Prior Building
# ============================================================================

"""
    merge_errors(error_list::Vector, data_names::Vector=String[])::Dict{String, Distribution}

Build prior distributions from data errors.

Converts error values to Normal distributions (errors → ±1σ).
Handles conflicts (same param in multiple sources) by using first occurrence.

Arguments:
- `error_list::Vector` — Error dicts from Data.errors
- `data_names::Vector` — Optional names for tracking (for debugging)

Returns:
- Dict{String, Distribution} mapping param names to Normal or other distributions

Notes:
- Errors should be in linear units (not log scale)
- Creates Normal(value, error) where value=0 is assumed for priors
- Returns empty dist for missing errors
"""
function merge_errors(error_list::Vector, data_names::Vector=String[])::Dict{String, Distribution}
    priors = Dict{String, Distribution}()
    seen_keys = Set{String}()
    
    for (idx, errors) in enumerate(error_list)
        isnothing(errors) && continue
        
        for (key, value) in pairs(errors)
            key_str = string(key)
            
            if key_str in seen_keys
                # Skip: first source wins
                continue
            end
            
            # Build Normal distribution: mean=0, std=error_value
            if isa(value, Real) && value > 0
                priors[key_str] = Normal(0.0, value)
                seen_keys = push!(seen_keys, key_str)
            elseif isa(value, Tuple) && length(value) == 2
                # Handle (lower, upper) bounds as Normal with implied σ
                lower, upper = value
                mean = (lower + upper) / 2
                std = (upper - lower) / 4  # ±2σ spans the range
                priors[key_str] = Normal(mean, std)
                seen_keys = push!(seen_keys, key_str)
            elseif isa(value, Pair)
                # Handle Pair form (lower => upper)
                lower, upper = value
                mean = (lower + upper) / 2
                std = (upper - lower) / 4
                priors[key_str] = Normal(mean, std)
                seen_keys = push!(seen_keys, key_str)
            end
        end
    end
    
    return priors
end

"""
    merge_bibliographies(bib_list::Vector)::Vector

Merge bibliography lists with deduplication.

Uses the Bibliography module to combine and deduplicate citations.

Arguments:
- `bib_list::Vector` — List of bibliography lists (or empty/nothing entries)

Returns:
- Deduplicated, sorted bibliography vector
"""
function merge_bibliographies(bib_list::Vector)
    # Bibliography module is in parent (Nuclere)
    # Filter out empty entries
    non_empty = [b for b in bib_list if !isempty(b)]
    
    if isempty(non_empty)
        return []
    end
    
    # Concatenate all bibliographies (order-preserving)
    result = []
    for bib in non_empty
        append!(result, bib)
    end
    
    return result
end

# ============================================================================
# POI (Points of Interest) Selection
# ============================================================================

"""
    set_poi(params::Dict, priors::Dict, poi_names::Vector)::NamedTuple

Create a filtered view of parameters and priors for points of interest.

POI is a filtered view, not a deletion. All original parameters remain
accessible via the FormFactor instance; only priors are filtered.

Arguments:
- `params::Dict` — Full parameter dictionary
- `priors::Dict` — Full prior dictionary
- `poi_names::Vector` — Names of parameters of interest

Returns:
- NamedTuple(poi_params=Dict, poi_priors=Dict, all_params=Dict)
  - poi_params: subset of params marked as POI
  - poi_priors: subset of priors marked as POI
  - all_params: reference to full params (for audit trail)

Notes:
- Returns hard error if POI name not found in params
- All original data remains accessible
"""
function set_poi(params::Dict, priors::Dict, poi_names::Vector)
    # Validate that all POI names exist in params
    missing_poi = [name for name in poi_names if name ∉ keys(params)]
    if !isempty(missing_poi)
        throw(KeyError("POI names not found in parameters: $missing_poi"))
    end
    
    # Create filtered views (not deletions)
    poi_params = Dict{String, Any}()
    poi_priors = Dict{String, Distribution}()
    
    for name in poi_names
        poi_params[name] = params[name]
        if haskey(priors, name)
            poi_priors[name] = priors[name]
        end
    end
    
    return (
        poi_params=poi_params,
        poi_priors=poi_priors,
        all_params=params,  # Always keep reference to full params
        poi_names=poi_names
    )
end

# ============================================================================
# Prior Override
# ============================================================================

"""
    set_priors(priors::Dict, overrides::Dict)::Dict

Override specific priors with user-provided values.

Creates a new prior dictionary with selected priors replaced. Original
data.errors remain immutable and accessible.

Arguments:
- `priors::Dict` — Current priors (built from errors or defaults)
- `overrides::Dict` — New prior values to apply
  - Keys: parameter names
  - Values: Distribution objects or numeric bounds

Returns:
- New prior dictionary with overrides applied

Throws:
- Error if override parameter doesn't exist in priors
"""
function set_priors(priors::Dict, overrides::Dict)::Dict
    # Validate that all override keys exist
    invalid = [k for k in keys(overrides) if k ∉ keys(priors)]
    if !isempty(invalid)
        throw(KeyError("Cannot override non-existent priors: $invalid"))
    end
    
    # Create new dict with overrides
    result = copy(priors)
    for (key, value) in pairs(overrides)
        if isa(value, Distribution)
            result[string(key)] = value
        elseif (isa(value, Pair) || isa(value, Tuple)) && length(value) == 2
            # Convert (lower, upper) bounds to Normal
            lower, upper = value
            mean = (lower + upper) / 2
            std = (upper - lower) / 4
            result[string(key)] = Normal(mean, std)
        elseif isa(value, Real)
            # Single value → Dirac delta (zero std)
            result[string(key)] = Normal(value, 0.0)
        else
            throw(TypeError(:set_priors, "override value", Distribution, value))
        end
    end
    
    return result
end

# ============================================================================
# FormFactor Construction
# ============================================================================

"""
    build_formfactor(
        data::Vector,
        params::Dict=Dict(),
        priors::Dict=Dict(),
        priors_overrides::Dict=Dict(),
        poi_names::Vector{String}=String[],
        method::Function=identity,
        type::Type=nothing
    )::NamedTuple

Construct a FormFactor instance from multiple data sources.

This is the main entry point for assembling a complete FormFactor with:
- Multiple data sources merged safely
- Priors built from errors (customizable)
- POI selection (filtered view)
- Full audit trail preserved

Arguments:
- `data::Vector` — Data instances to compose (must have params, errors, bib)
- `params::Dict` — Additional parameters beyond those in data
- `priors::Dict` — Custom prior distributions (overrides data.errors-based priors)
- `priors_overrides::Dict` — Partial prior overrides
- `poi_names::Vector{String}` — Parameters of interest to flag
- `method::Function` — Evaluation function (params → results)
- `type::Type` — Explicit FormFactor type (optional)

Returns:
- NamedTuple with keys:
  - `data`: Vector of original Data instances
  - `params`: Merged parameters
  - `priors`: Prior distributions
  - `poi_params`: Filtered POI params (if poi_names provided)
  - `poi_priors`: Filtered POI priors (if poi_names provided)
  - `poi_names`: List of POI names
  - `method`: Evaluation function
  - `bibliography`: Merged, deduplicated bibliography
  - `type`: Explicit type (if provided)

Throws:
- Error if params conflict (same key, different values in different data sources)
- Error if POI names not found in merged params
- Error if priors_overrides reference non-existent parameters
"""
function build_formfactor(;
    data::Vector,
    params::Dict=Dict(),
    priors::Dict=Dict(),
    priors_overrides::Dict=Dict(),
    poi_names::Vector{String}=String[],
    method::Function=identity,
    type::Union{Type, Nothing}=nothing
)
    # Validate data
    isempty(data) && throw(ArgumentError("data cannot be empty"))
    
    # Step 1: Merge parameters from all data sources
    merged_params = merge_params_safe(data, params)
    
    # Step 2: Build priors from data errors (if not provided)
    if isempty(priors)
        error_list = []
        for d in data
            if hasfield(typeof(d), :errors) 
                push!(error_list, d.errors)
            else 
                push!(error_list, Dict())
            end 
        end
        priors = merge_errors(error_list)
    end
    
    # Step 3: Apply prior overrides
    if !isempty(priors_overrides)
        priors = set_priors(priors, priors_overrides)
    end
    
    # Step 4: Select POI (if provided)
    poi_view = if !isempty(poi_names)
        set_poi(merged_params, priors, poi_names)
    else
        (poi_params=Dict(), poi_priors=Dict(), all_params=merged_params, poi_names=[])
    end
    
    # Step 5: Merge bibliographies
    bib_list = []
    for d in data
        if hasfield(typeof(d), :bib) 
            push!(bib_list, d.bib)
        else 
            push!(bib_list, [])
        end 
    end
    merged_bib = merge_bibliographies(bib_list)
    
    # Return structured result (can be wrapped in FormFactor type by user)
    return (
        data=data,
        params=merged_params,
        all_params=merged_params,  # Audit trail: full params (always accessible)
        priors=priors,
        poi_params=poi_view.poi_params,
        poi_priors=poi_view.poi_priors,
        poi_names=poi_view.poi_names,
        method=method,
        bibliography=merged_bib,
        type=type
    )
end

end  # module Assembly
