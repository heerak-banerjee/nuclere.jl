"""
    DataRegistry

Lazy fetching of data types (Nuclear, Hadronic) from TOML files.
Provides search, query, and list APIs. No caching — TOML files read on-demand.

Design:
- Single responsibility: data discovery and loading
- No caching: each read request triggers fresh TOML parse
- Batch queries: can fetch multiple data products in single pass
- Downstream modules (NuclearResponse, FormFactors) construct methods from returned Data

Workflow:
1. User calls list_* to discover available data
2. User calls get_* to fetch specific data products
3. User passes Data instances to NuclearResponse or other modules
4. Those modules construct evaluable methods that close over the data
"""
module DataRegistry

using TOML
using ..Helpers: AnandDensity
using ..Nuclere: Data, Nuclear, Hadronic, MatchMaker, NuclearResponseParameterization

export set_data_path,
       list_isotopes,
       list_responses,
       get_nuclear_data,
       get_hadronic_data,
       get_data_versions,
       get_isotope_info,
       ResponseMetadata


# ============================================================================
# Response Metadata
# ============================================================================

"""
    ResponseMetadata

Metadata about an available nuclear response.

Fields:
- tag: Full identifier (e.g., "133Cs.M.plus")
- bib: Bibliography/DOI reference (e.g., "10.1103/PhysRevD.102.074018")
"""
struct ResponseMetadata
    tag::String
    bib::String
end

function Base.show(io::IO, rm::ResponseMetadata)
    print(io, rm.tag, " → ", rm.bib)
end


# ============================================================================
# Data Path Management
# ============================================================================

"""
    DataPath

Mutable reference to the current data directory.
"""
mutable struct DataPath
    path::String
end

const DATA_PATH = DataPath(joinpath(@__DIR__, "data"))


"""
    set_data_path(path::String)

Set the directory where TOML data files are stored.

Arguments:
- path: Directory containing TOML data files

Raises:
- Error if path does not exist

Note: Call this once at session start, typically from environment variable.
"""
function set_data_path(path::String)
    if !isdir(path)
        error("Data path does not exist: $path")
    end
    DATA_PATH.path = path
end


"""
    _ensure_data_path()

Verify data path is set, raise error if not.
"""
function _ensure_data_path()
    if isempty(DATA_PATH.path)
        error("Data path not set. Call set_data_path() first.")
    end
end


# ============================================================================
# File Loading (No Caching — Fresh TOML Read Each Time)
# ============================================================================

"""
    _load_toml(filename::String) -> Dict

Load TOML file from data directory.
No caching — file is parsed fresh on each call.

Arguments:
- filename: Name of TOML file (e.g., "nuclear_response.toml")

Returns:
- Parsed TOML data as Dict

Raises:
- Error if file not found
"""
function _load_toml(filename::String)::Dict
    _ensure_data_path()

    filepath = joinpath(DATA_PATH.path, filename)
    if !isfile(filepath)
        error("Data file not found: $filepath")
    end

    # Fresh parse, no caching
    return TOML.parsefile(filepath)
end

"""Read the dataset version and citation catalog from the active data directory."""
get_data_versions() = _load_toml("data_versions_catalog.toml")


# ============================================================================
# Discovery APIs (Search and List)
# ============================================================================

"""
    list_isotopes() -> Vector{String}

List all available isotopes in nuclear data database.

Returns:
- Vector of unique isotope names (e.g., ["129Xe", "131Xe", "127I", ...])

Raises:
- Error if data path not set
- Error if nuclear_data.toml not found

Note: Extracts isotope part from keys like "129Xe.M.plus"
"""
function list_isotopes()::Vector{String}
    toml_data = _load_toml("nuclear_data.toml")

    isotopes = Set{String}()
    for key in keys(toml_data)
        # Key format: "ISOTOPE.RESPONSE" or "ISOTOPE.RESPONSE.VARIANT"
        # Extract ISOTOPE part (before first dot)
        parts = split(string(key), ".")
        if length(parts) >= 1
            push!(isotopes, parts[1])
        end
    end

    return sort(collect(isotopes))
end


"""
    list_responses(isotope::String) -> Vector{ResponseMetadata}

List all available responses for an isotope with their metadata.

Arguments:
- isotope: Isotope name (e.g., "129Xe", "136Xe", "133Cs")

Returns:
- Vector of ResponseMetadata structs, each containing:
  * tag: Full identifier (e.g., "133Cs.M.plus")
  * bib: Bibliography reference (e.g., "10.1103/PhysRevD.102.074018")
  Sorted alphabetically by tag.

This allows users to see if the same response has multiple entries
corresponding to different sources/DOIs.

Raises:
- Error if data path not set
- Error if isotope not found in data

Example:
  julia> list_responses("133Cs")
  3-element Vector{ResponseMetadata}:
   133Cs.M.minus → 10.1103/PhysRevD.102.074018
   133Cs.M.plus → 10.1103/PhysRevD.102.074018
   133Cs.PhiPrimePrime.minus → 10.1103/PhysRevD.102.074018
   ...
"""
function list_responses(isotope::String)::Vector{ResponseMetadata}
    toml_data = _load_toml("nuclear_data.toml")

    isotope = strip(isotope)
    responses = ResponseMetadata[]

    for key in keys(toml_data)
        key_str = string(key)
        # Check if key starts with this isotope
        if startswith(key_str, isotope * ".")
            bib = _extract_bibliography(toml_data[key])
            isempty(bib) && error("No bibliography found for $key_str")
            push!(responses, ResponseMetadata(key_str, bib))
        end
    end

    if isempty(responses)
        error("Isotope not found in data: $isotope")
    end

    # Sort by tag
    sort!(responses, by = r -> r.tag)
    return responses
end


"""
    list_responses(isotope::String, response_type::String) -> Vector{ResponseMetadata}

List responses for an isotope filtered by response type.

Arguments:
- isotope: Isotope name (e.g., "129Xe")
- response_type: Response type to filter (e.g., "M" matches "M.plus" and "M.minus")

Returns:
- Vector of ResponseMetadata structs matching the filter, sorted by tag.
- If response_type is part of a multi-level identifier, returns all matching responses.

Example:
  julia> list_responses("129Xe", "M")  # Get all M responses (M.plus, M.minus, etc.)
  2-element Vector{ResponseMetadata}:
   129Xe.M.minus → 10.1103/PhysRevD.94.063505
   129Xe.M.plus → 10.1103/PhysRevD.94.063505

  julia> list_responses("129Xe", "M.plus")  # Get specific response
  1-element Vector{ResponseMetadata}:
   129Xe.M.plus → 10.1103/PhysRevD.94.063505
"""
function list_responses(isotope::String, response_type::String)::Vector{ResponseMetadata}
    all_responses = list_responses(isotope)  # Get all responses for isotope

    # Filter by response_type
    # Pattern: "ISOTOPE.TYPE" should match "ISOTOPE.TYPE..." etc.
    response_type = strip(response_type)
    target_prefix = isotope * "." * response_type

    filtered = filter(r -> startswith(r.tag, target_prefix), all_responses)

    if isempty(filtered)
        error("No responses found for isotope=$isotope and type=$response_type")
    end

    return filtered
end


# ============================================================================
# Parameter Extraction
# ============================================================================

"""
    _parse_spin(spin_str::String) -> Tuple{Float64, String}

Parse spin annotation from string like "1/2+", "0", "3/2-".
Returns (spin_value, parity).
"""
function _parse_spin(spin_str::String)::Tuple{Float64, String}
    spin_str = strip(spin_str)

    parity = "+"
    if endswith(spin_str, "+") || endswith(spin_str, "-")
        parity = spin_str[end:end]
        spin_str = strip(spin_str[1:end-1])
    end

    if contains(spin_str, "/")
        parts = split(spin_str, "/")
        spin_value = parse(Float64, parts[1]) / parse(Float64, parts[2])
    else
        spin_value = parse(Float64, spin_str)
    end

    return (spin_value, parity)
end


"""
    _extract_bibliography(entry::Dict) -> String

Extract bibliography string from TOML entry.
Keep the adopted source and all supporting DOIs together on the data record.
"""
function _extract_bibliography(entry::Dict)::String
    if haskey(entry, "doi")
        return join([entry["doi"]; get(entry, "references", String[])], "\n")
    end
    if haskey(entry, "bibliography") && !isnothing(entry["bibliography"])
        return entry["bibliography"]
    end

    source = get(entry, "source", "")
    year = get(entry, "year", "")

    if !isempty(source) && year != ""
        return "$source ($year)"
    elseif !isempty(source)
        return source
    else
        return ""
    end
end


# ============================================================================
# Query APIs (List-based Batch Interface)
# ============================================================================

"""
    get_nuclear_data(identifiers::Union{String, Vector{String}})::Union{Nuclear, Vector{Nuclear}}

Fetch nuclear response data for one or more identifiers.
Performs batch fetch in single TOML pass, regardless of count.

Arguments:
- identifiers: Single identifier string or list of identifiers
  Format: "ISOTOPE.RESPONSE" or "ISOTOPE.RESPONSE.VARIANT"
  Examples:
    - Single: "129Xe.M"
    - List: ["136Xe.M.plus", "136Xe.M.minus", "136Xe.PhiPrimePrime.plus"]

Returns:
- If identifiers is String: Single Nuclear Data instance
- If identifiers is Vector: Vector of Nuclear Data instances (one per identifier, in order)

Raises:
- Error if data path not set
- Error if any identifier not found
- Error if any identifier has invalid format

Note: All fetches for a request happen in single TOML read pass for efficiency.
"""

"""
    get_isotope_info(isotope::String) -> NamedTuple

Fetch isotope-specific metadata from nuclear_data.toml.

Arguments:
- isotope: Isotope symbol (e.g., "129Xe", "133Cs")

Returns:
- NamedTuple with fields: (A::Int, Z::Int, N::Int, J::Union{Float64, String}, M::Float64, b::Float64)
  where:
    - A: Mass number
    - Z: Proton number
    - N: Neutron number (computed as A - Z)
    - J: Nuclear spin
    - M: Atomic mass (u)
    - b: Harmonic oscillator length (fm)

Raises:
- Error if isotope not found in data
"""
function get_isotope_info(isotope::String)::NamedTuple
    toml_data = _load_toml("nuclear_data.toml")
    isotope = strip(isotope)

    if !haskey(toml_data, isotope)
        error("Isotope not found: $isotope")
    end

    entry = toml_data[isotope]
    if !isa(entry, Dict)
        error("Invalid TOML entry for isotope $isotope")
    end

    # Extract required fields
    A = Int(entry["A"])
    Z = Int(entry["Z"])
    N = A - Z
    J = get(entry, "J", missing)
    M = Float64(entry["M"])
    b = Float64(entry["b"])

    return (A=A, Z=Z, N=N, J=J, M=M, b=b)
end

function get_nuclear_data(identifiers::Union{String, Vector{String}})
    # Normalize to list
    id_list = isa(identifiers, String) ? [identifiers] : identifiers
    return_single = isa(identifiers, String)

    # Single TOML read
    toml_data = _load_toml("nuclear_data.toml")

    results = Data[]
    for identifier in id_list
        data = _extract_nuclear_by_identifier(toml_data, identifier)
        push!(results, data)
    end

    # Return single or list based on input type
    return return_single ? results[1] : results
end


"""
    get_hadronic_data(identifiers::Union{String, Vector{String}})::Union{Hadronic, Vector{Hadronic}}

Fetch hadronic (nucleon-level) data for one or more elements.
Performs batch fetch in single TOML pass, regardless of count.

Arguments:
- identifiers: Single identifier string or list of identifiers
  Format: "ELEMENT" or "ELEMENT.PROPERTY"
  Examples:
    - Single: "u_quark"
    - List: ["u_quark", "d_quark", "s_quark"]

Returns:
- If identifiers is String: Single Hadronic Data instance
- If identifiers is Vector: Vector of Hadronic Data instances (one per identifier, in order)

Raises:
- Error if data path not set
- Error if any identifier not found
- Error if any identifier has invalid format

Note: All fetches for a request happen in single TOML read pass for efficiency.
"""
function get_hadronic_data(identifiers::Union{String, Vector{String}})
    # Normalize to list
    id_list = isa(identifiers, String) ? [identifiers] : identifiers
    return_single = isa(identifiers, String)

    # Single TOML read
    toml_data = _load_toml("hadronic_data.toml")

    results = Data[]
    for identifier in id_list
        data = _extract_hadronic_by_identifier(toml_data, identifier)
        push!(results, data)
    end

    # Return single or list based on input type
    return return_single ? results[1] : results
end


# ============================================================================
# Response Extraction (Helpers)
# ============================================================================

# ============================================================================
# Data Extraction by Identifier
# ============================================================================

"""
    _extract_nuclear_by_identifier(toml_data::Dict, identifier::String)::Nuclear

Extract nuclear response data from TOML using full identifier.

Arguments:
- toml_data: Parsed TOML Dict
- identifier: Full identifier (e.g., "136Xe.M.plus" or "129Xe.FPi")

Returns:
- Nuclear Data instance with params, errors, bib, parameterization

Raises:
- Error if identifier not found in TOML
- Error if identifier format invalid
"""
function _extract_nuclear_by_identifier(toml_data::Dict, identifier::String)::Nuclear
    identifier = strip(identifier)

    if !haskey(toml_data, identifier)
        error("Nuclear data not found: $identifier")
    end

    entry = toml_data[identifier]
    if !isa(entry, Dict)
        error("Invalid TOML entry for $identifier")
    end

    # Extract bibliography
    bib = _extract_bibliography(entry)
    if isempty(bib)
        error("No bibliography found for $identifier")
    end

    # Extract isotope name from identifier (e.g., "129Xe" from "129Xe.M.plus")
    isotope_name = split(identifier, ".")[1]

    # Fetch isotope info (includes b, Z, N, etc.)
    isotope_info = get(toml_data, isotope_name, nothing)
    if isotope_info === nothing || !isa(isotope_info, Dict)
        error("Isotope data not found for $identifier: missing $isotope_name")
    end

    b_value = get(entry, "b", get(isotope_info, "b", nothing))
    if b_value === nothing
        error("Harmonic oscillator length 'b' not found for isotope $isotope_name")
    end

    if get(entry, "parameterisation", "") == "anand_obdm"
        rows = entry["terms"]
        isempty(rows) && error("Empty density matrix for $identifier")
        orbits = [(L=Int(r["L"]), tau=Int(r["tau"]), Np=Int(r["Np"]), jp2=Int(r["jp2"]),
                   N=Int(r["N"]), j2=Int(r["j2"])) for r in rows]
        spin = isotope_info["J"]
        J = spin isa String ? first(_parse_spin(spin)) : spin
        allunique(orbits) || error("Duplicate density indices for $identifier")
        valid_state(N,j2) = N >= 0 && isodd(j2) && 1 <= j2 <= 2N+1
        for r in orbits
            valid_state(r.Np,r.jp2) && valid_state(r.N,r.j2) && iseven(r.Np+r.N) &&
                r.tau in (0,1) && abs(r.jp2-r.j2) <= 2r.L <= r.jp2+r.j2 && r.L <= 2J ||
                error("Invalid density indices for $identifier: $r")
        end
        ranks = setdiff(0:Int(2J), (r.L for r in orbits))
        isempty(ranks) || error("$identifier: missing density multipoles $ranks")
        T = abs(isotope_info["A"]/2 - isotope_info["Z"])
        matcher = AnandDensity(orbits, J, T)
        params = (; (Symbol(:rho_, i) => Float64(r["coeff"]) for (i,r) in enumerate(rows))...,
                  b=Float64(entry["b"]))
        return Nuclear(identifier, params, (;), bib, matcher)
    end

    # Extract parameters from terms array
    # Each term is {pow::Int, coeff::Float64}
    # Store as ordered pairs: (name_symbol, value)
    param_pairs = []
    error_params = Dict{Symbol, Union{Float64, Nothing}}()

    if haskey(entry, "terms") && isa(entry["terms"], Vector)
        # Build coefficients dict: pow -> coeff
        coeffs = Dict{Int, Float64}()
        for term in entry["terms"]
            if isa(term, Dict) && haskey(term, "pow") && haskey(term, "coeff")
                pow = Int(term["pow"])
                coeff = Float64(term["coeff"])
                coeffs[pow] = coeff
                if haskey(term, "err")
                    error_params[Symbol("term_$pow")] = term["err"]
                end
            end
        end

        # Create named parameters: term_0, term_1, ... for powers in sorted order
        sorted_pairs = sort(collect(coeffs))
        for (pow, coeff) in sorted_pairs
            push!(param_pairs, (Symbol("term_$pow"), coeff))
        end
    end

    # Add b parameter last (the harmonic oscillator length from nuclear data)
    # This is used by the parameterization evaluators
    push!(param_pairs, (:b, Float64(b_value)))

    # Build NamedTuple with ordered pairs
    params = NamedTuple(param_pairs)

    # Extract errors (if present)
    if haskey(entry, "errors") && isa(entry["errors"], Dict)
        error_dict = entry["errors"]
        for (key, val) in error_dict
            error_params[Symbol("term_$key")] = val
        end
    end
    errors = (; (k => error_params[k] for k in keys(params) if haskey(error_params, k))...)

    # Get parameterization method from metadata (for reference only, not constructing MatchMaker)
    param_method = get(entry, "parameterisation", "param0")

    # Parameterization MatchMaker comes from Matchmakers module, not here
    # For now, use appropriate instance based on param_method
    # This should be passed in or determined downstream
    param_matcher = _get_parameterization_for_method(param_method)

    return Nuclear(
        identifier,  # tag
        params,
        errors,
        bib,
        param_matcher
    )
end

"""
    _get_parameterization_for_method(method::String)::MatchMaker

Get the appropriate parameterization MatchMaker instance for the given method.

This bridges DataRegistry with Matchmakers module.
"""
function _get_parameterization_for_method(method::String)::MatchMaker
    # Import from Matchmakers
    mm = getfield(parentmodule(@__MODULE__), :Matchmakers)

    if method == "param0"
        return mm.NuclearResponseParam0
    elseif method == "param_y"
        return mm.NuclearResponseParamY
    elseif method == "param_2y"
        return mm.NuclearResponseParam2Y
    else
        error("Unknown nuclear response parameterization method: '$method'")
    end
end


"""
    _extract_hadronic_by_identifier(toml_data::Dict, identifier::String)::Hadronic

Extract hadronic (nucleon-level) data from TOML using dot-separated identifier.

Arguments:
- toml_data: Parsed TOML Dict
- identifier: Dot-separated identifier path (e.g., "axial.quark.u", "masses.nucleon.proton")
  Can navigate nested TOML structure using dots.

Returns:
- Hadronic Data instance with params, errors, bib

Raises:
- Error if identifier path not found in TOML
- Error if identifier format invalid or no value found
"""
function _extract_hadronic_by_identifier(toml_data::Dict, identifier::String)::Hadronic
    identifier = strip(identifier)

    # Navigate nested TOML structure using dot-separated path
    parts = split(identifier, ".")
    entry = toml_data

    for (i,part) in enumerate(parts)
        if i == length(parts) && !haskey(entry,part) && haskey(entry,"terms")
            matches = filter(t -> get(t,"name",nothing) == part, entry["terms"])
            length(matches) == 1 || error("Expected one named hadronic term: $identifier")
            entry = merge(entry, only(matches))
        elseif !haskey(entry, part)
            error("Hadronic data not found: $identifier (missing part: $part)")
        else
            entry = entry[part]
        end
    end

    if !isa(entry, Dict)
        error("Invalid TOML entry for $identifier: expected Dict, got $(typeof(entry))")
    end

    bib = _extract_bibliography(entry)
    if isempty(bib) && haskey(toml_data, "meta")
        bib = _extract_bibliography(toml_data["meta"])
    end
    isempty(bib) && error("No bibliography found for $identifier")
    if startswith(identifier, "derived.")
        return Hadronic(identifier, (;), (;), bib)
    end

    # Extract parameter value
    # Custom tables may use a single unnamed coefficient instead of a scalar leaf.
    param_value = nothing
    error_value = nothing

    if haskey(entry, "coeff")
        param_value = Float64(entry["coeff"])
        if haskey(entry, "err")
            error_value = Float64(entry["err"])
        end
    elseif haskey(entry, "value")
        param_value = Float64(entry["value"])
        if haskey(entry, "error")
            error_value = Float64(entry["error"])
        end
    elseif haskey(entry, "terms") && isa(entry["terms"], Vector)
        # Extract first term's coefficient
        if length(entry["terms"]) == 1
            term = only(entry["terms"])
            if isa(term, Dict) && haskey(term, "coeff")
                param_value = Float64(term["coeff"])
                if haskey(term, "err")
                    error_value = Float64(term["err"])
                end
            end
        end
    end

    if isnothing(param_value)
        error("No value found for hadronic parameter $identifier")
    end

    params = (value=param_value,)

    # Build errors dict
    errors = NamedTuple()
    if !isnothing(error_value)
        errors = (error=error_value,)
    end

    return Hadronic(
        identifier,  # tag
        params,
        errors,
        bib
    )
end

end  # module DataRegistry
