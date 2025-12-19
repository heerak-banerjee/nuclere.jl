"""
    nuclear_data.jl

Nuclear structure interface for nuclere.jl

Loads isotope data from TOML and provides:
  * validated accessors
  * add/edit APIs
  * no physics logic
"""

module NuclearData

using TOML

export load_nuclear_data,
       isotope_exists,
       list_isotopes,
       get_isotope,
       get_response,
       add_isotope!,
       edit_isotope!

# ============================================================
# Internal storage
# ============================================================

const _ISOTOPES = Dict{String,Dict{Symbol,Any}}()

# ============================================================
# Loading and parsing
# ============================================================

function _parse_spin(Jstr::String)
    occursin("/", Jstr) && return parse(Int, split(Jstr, "/")[1]) //
                            parse(Int, split(Jstr, "/")[2])
    return parse(Int, Jstr) // 1
end


"""
    load_nuclear_data(path::String)

Load nuclear data from a TOML file.
"""
function load_nuclear_data(path::String)

    empty!(_ISOTOPES)
    raw = TOML.parsefile(path)

    for (key, block) in raw
        if occursin(".", key)
            iso, resp = split(key, ".")
            _ISOTOPES[iso][Symbol(resp)] =
                (b = block["b"], c = Vector{Float64}(block["c"]))
        else
            _ISOTOPES[key] = Dict(
                :A => block["A"],
                :Z => block["Z"],
                :J => _parse_spin(block["J"]),
                :M => block["M"]
            )
        end
    end

    return nothing
end

# ============================================================
# Public accessors
# ============================================================

isotope_exists(name::String) = haskey(_ISOTOPES, name)

list_isotopes() = sort(collect(keys(_ISOTOPES)))

function get_isotope(name::String)
    haskey(_ISOTOPES, name) || error("Isotope '$name' not found.")
    return _ISOTOPES[name]
end

function get_response(name::String, response::Symbol)
    iso = get_isotope(name)
    haskey(iso, response) || error("Response '$response' not defined for '$name'.")
    return iso[response]
end

# ============================================================
# Mutation API (explicitly opt-in)
# ============================================================

"""
    add_isotope!(name; A, Z, J, M)

Add a new isotope.
"""
function add_isotope!(name::String; A, Z, J, M)
    isotope_exists(name) && error("Isotope '$name' already exists.")
    _ISOTOPES[name] = Dict(
        :A => A,
        :Z => Z,
        :J => J,
        :M => M
    )
end


"""
    edit_isotope!(name; kwargs...)

Edit fields of an existing isotope.
"""
function edit_isotope!(name::String; kwargs...)
    iso = get_isotope(name)
    for (k, v) in kwargs
        iso[k] = v
    end
end

end # module