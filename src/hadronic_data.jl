"""
    hadronic_data.jl

Hadronic matrix element interface for nuclere.jl.

Contains:
  * hadronic constants
  * nucleon matrix elements
  * controlled mutation APIs
  * NO nuclear structure
  * NO particle physics couplings
"""

module HadronicData

using TOML

export load_hadronic_data,
       get_constant,
       get_radius,
       get_magnetic_moment,
       get_axial_charge,
       get_scalar_element,
       get_tensor_charge,
       set_hadronic_value!

# ============================================================
# Internal storage (read-only by default)
# ============================================================

const _DATA = Dict{Symbol,Dict{Symbol,Float64}}()

# ============================================================
# Loading
# ============================================================

"""
    load_hadronic_data(path::String)

Load hadronic data from TOML file.
"""
function load_hadronic_data(path::String)

    empty!(_DATA)
    raw = TOML.parsefile(path)

    for (blockname, block) in raw
        sym = Symbol(blockname)
        _DATA[sym] = Dict{Symbol,Float64}()
        for (k, v) in block
            _DATA[sym][Symbol(k)] = Float64(v)
        end
    end

    return nothing
end

# ============================================================
# Accessors
# ============================================================

function _get(block::Symbol, key::Symbol)
    haskey(_DATA, block) || error("Hadronic block '$block' not loaded.")
    haskey(_DATA[block], key) || error("Key '$key' not found in block '$block'.")
    return _DATA[block][key]
end

get_constant(key::Symbol) = _get(:constants, key)
get_radius(key::Symbol) = _get(:radii, key)
get_magnetic_moment(key::Symbol) = _get(:magnetic_moments, key)
get_axial_charge(key::Symbol) = _get(:axial, key)
get_scalar_element(key::Symbol) = _get(:scalar, key)
get_tensor_charge(key::Symbol) = _get(:tensor, key)

# ============================================================
# Explicit mutation API
# ============================================================

"""
    set_hadronic_value!(block::Symbol, key::Symbol, value::Real)

Explicitly override a hadronic parameter.
"""
function set_hadronic_value!(block::Symbol, key::Symbol, value::Real)
    haskey(_DATA, block) || error("Block '$block' not defined.")
    _DATA[block][key] = Float64(value)
end

end # module
