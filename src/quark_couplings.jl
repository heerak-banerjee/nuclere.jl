"""
    quark_couplings.jl

Block-based quark-level coupling registry for nuclere.jl.

Designed for:
  * Monte Carlo scans
  * Bayesian inference
  * EFT combinations

Features:
  * atomic block replacement
  * vectorised block updates
  * block algebra (addition)
"""

module QuarkCouplings

using TOML

export load_couplings,
       list_blocks,
       block_exists,
       get_block,
       get_coupling,
       set_block!,
       set_couplings!,
       combine_blocks!,
       reset_block!

# ============================================================
# Internal storage
# ============================================================

# Immutable reference blocks loaded from file
const _REFERENCE = Dict{Symbol,Dict{Symbol,Float64}}()

# Mutable working blocks used in calculations
const _ACTIVE = Dict{Symbol,Dict{Symbol,Float64}}()

# ============================================================
# Loading
# ============================================================

"""
    load_couplings(path::String)

Load coupling blocks from TOML file.
Creates:
  * reference blocks (immutable)
  * active blocks (mutable copies)
"""
function load_couplings(path::String)

    empty!(_REFERENCE)
    empty!(_ACTIVE)

    raw = TOML.parsefile(path)

    for (blockname, block) in raw
        b = Symbol(blockname)
        vals = Dict{Symbol,Float64}()
        for (k, v) in block
            vals[Symbol(k)] = Float64(v)
        end
        _REFERENCE[b] = vals
        _ACTIVE[b]    = deepcopy(vals)
    end

    return nothing
end

# ============================================================
# Block inspection
# ============================================================

list_blocks() = sort(collect(keys(_ACTIVE)))

block_exists(block::Symbol) = haskey(_ACTIVE, block)

function get_block(block::Symbol)
    block_exists(block) || error("Block '$block' not defined.")
    return _ACTIVE[block]
end

# ============================================================
# Coupling access
# ============================================================

function get_coupling(block::Symbol, name::Symbol)
    block_exists(block) || error("Block '$block' not defined.")
    haskey(_ACTIVE[block], name) ||
        error("Coupling '$name' not found in block '$block'.")
    return _ACTIVE[block][name]
end

# ============================================================
# Atomic block replacement (MC-friendly)
# ============================================================

"""
    set_block!(block::Symbol, values::Dict)

Replace *entire* coupling block atomically.
Intended for MC samplers.
"""
function set_block!(block::Symbol, values::Dict{Symbol,<:Real})
    block_exists(block) || error("Block '$block' not defined.")
    _ACTIVE[block] = Dict(k => Float64(v) for (k, v) in values)
end

"""
    set_block!(block::Symbol, values::AbstractVector, names::Vector{Symbol})

Vectorised block replacement.
"""
function set_block!(
    block::Symbol,
    values::AbstractVector{<:Real},
    names::AbstractVector{Symbol}
)
    length(values) == length(names) ||
        error("Length mismatch in set_block!")
    dict = Dict(names[i] => Float64(values[i]) for i in eachindex(names))
    set_block!(block, dict)
end

# ============================================================
# Partial updates (still vectorised)
# ============================================================

"""
    set_couplings!(block::Symbol, values::Dict)

Set a subset of couplings within a block.
"""
function set_couplings!(block::Symbol, values::Dict{Symbol,<:Real})
    block_exists(block) || error("Block '$block' not defined.")
    for (k, v) in values
        _ACTIVE[block][k] = Float64(v)
    end
end

# ============================================================
# Block algebra
# ============================================================

"""
    combine_blocks!(newblock, blocks...)

Create a new block by summing couplings from existing blocks.

Missing couplings are treated as zero.
"""
function combine_blocks!(newblock::Symbol, blocks::Symbol...)
    haskey(_ACTIVE, newblock) &&
        error("Block '$newblock' already exists.")

    combined = Dict{Symbol,Float64}()

    for b in blocks
        block_exists(b) || error("Block '$b' not defined.")
        for (k, v) in _ACTIVE[b]
            combined[k] = get(combined, k, 0.0) + v
        end
    end

    _ACTIVE[newblock] = combined
end

# ============================================================
# Reset helpers
# ============================================================

"""
    reset_block!(block::Symbol)

Reset active block to reference (TOML) values.
"""
function reset_block!(block::Symbol)
    block_exists(block) || error("Block '$block' not defined.")
    _ACTIVE[block] = deepcopy(_REFERENCE[block])
end

end # module
