module CEvNSQuarkRegistry

using TOML
using Distributions: Normal, Uniform, truncated

export load,
       unload,
       add,
       set,
       set_range,
    fetch,
    fetch_list,
       remove,
       set_rule,
       get_nominal

const _BLOCKS = Dict{String,Dict{Symbol,Any}}()
const _RULES = Dict{Tuple{String,String},NamedTuple{(:name, :rule),Tuple{Symbol,Function}}}()

_default_rule() = (name = :add, rule = +)

function load(path::String)
    empty!(_BLOCKS)
    empty!(_RULES)
    raw = TOML.parsefile(path)

    for (block_name, block) in raw
        meta = Dict{Symbol,Any}()
        couplings = Dict{Symbol,NamedTuple}()
        ranges = haskey(block, "ranges") ? block["ranges"] : Dict{String,Any}()

        for (key, value) in block
            symbol_key = Symbol(key)
            if symbol_key == :ranges
                continue
            elseif startswith(String(symbol_key), "C")
                if value isa Dict
                    couplings[symbol_key] = (
                        nominal = Float64(value["coeff"]),
                        err = Base.get(value, "err", nothing),
                        range = Base.get(ranges, key, nothing),
                    )
                else
                    couplings[symbol_key] = (
                        nominal = Float64(value),
                        err = nothing,
                        range = Base.get(ranges, key, nothing),
                    )
                end
            else
                meta[symbol_key] = value
            end
        end

        _BLOCKS[block_name] = Dict(:meta => meta, :couplings => couplings)
    end

    return nothing
end

function unload()
    empty!(_BLOCKS)
    empty!(_RULES)
    return nothing
end

function add(block::String; couplings::Dict{Symbol,<:Real}, metadata::Dict{Symbol,Any} = Dict{Symbol,Any}())
    haskey(_BLOCKS, block) && error("Block '$block' already exists")
    parsed = Dict{Symbol,NamedTuple}()
    for (name, nominal) in couplings
        parsed[name] = (nominal = Float64(nominal), err = nothing, range = nothing)
    end
    _BLOCKS[block] = Dict(:meta => copy(metadata), :couplings => parsed)
    return nothing
end

function add(block::String, name::Symbol, nominal::Real; err = nothing, range = nothing)
    if !haskey(_BLOCKS, block)
        _BLOCKS[block] = Dict(:meta => Dict{Symbol,Any}(), :couplings => Dict{Symbol,NamedTuple}())
    end
    haskey(_BLOCKS[block][:couplings], name) && error("Coupling '$name' already exists in block '$block'")
    _BLOCKS[block][:couplings][name] = (nominal = Float64(nominal), err = err, range = range)
    return nothing
end

function set(block::String, name::Symbol; nominal = nothing, err = nothing)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    haskey(_BLOCKS[block][:couplings], name) || error("Coupling '$name' not found in block '$block'")
    current = _BLOCKS[block][:couplings][name]
    _BLOCKS[block][:couplings][name] = (
        nominal = isnothing(nominal) ? current.nominal : Float64(nominal),
        err = isnothing(err) ? current.err : err,
        range = current.range,
    )
    return nothing
end

function set_range(block::String, name::Symbol, range)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    haskey(_BLOCKS[block][:couplings], name) || error("Coupling '$name' not found in block '$block'")
    current = _BLOCKS[block][:couplings][name]
    _BLOCKS[block][:couplings][name] = (nominal = current.nominal, err = current.err, range = range)
    return nothing
end

function remove(block::String)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    delete!(_BLOCKS, block)
    for key in collect(keys(_RULES))
        if block in key
            delete!(_RULES, key)
        end
    end
    return nothing
end

function remove(block::String, name::Symbol)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    haskey(_BLOCKS[block][:couplings], name) || error("Coupling '$name' not found in block '$block'")
    delete!(_BLOCKS[block][:couplings], name)
    return nothing
end

function set_rule(block1::String, block2::String, name::Symbol, rule::Function)
    _RULES[(block1, block2)] = (name = name, rule = rule)
    return nothing
end

function _get_rule(block1::String, block2::String)
    if haskey(_RULES, (block1, block2))
        return _RULES[(block1, block2)]
    elseif haskey(_RULES, (block2, block1))
        return _RULES[(block2, block1)]
    end
    return _default_rule()
end

function _decorate(entry)
    dist = if entry.range isa Tuple && length(entry.range) == 2
        lower, upper = entry.range
        if isnothing(entry.err)
            Uniform(lower, upper)
        else
            truncated(Normal(entry.nominal, entry.err), lower, upper)
        end
    elseif isnothing(entry.err)
        nothing
    else
        Normal(entry.nominal, entry.err)
    end

    return (nominal = entry.nominal, dist = dist)
end

function _combine_entries(left, right, rule)
    nominal = rule.rule(left.nominal, right.nominal)

    err = if rule.name == :add
        left_sigma = isnothing(left.err) ? 0.0 : left.err
        right_sigma = isnothing(right.err) ? 0.0 : right.err
        sigma = sqrt(left_sigma^2 + right_sigma^2)
        sigma == 0.0 ? nothing : sigma
    else
        nothing
    end

    range = if rule.name == :add && left.range isa Tuple && right.range isa Tuple && length(left.range) == 2 && length(right.range) == 2
        (left.range[1] + right.range[1], left.range[2] + right.range[2])
    else
        nothing
    end

    return (nominal = nominal, err = err, range = range)
end

function _to_namedtuple(data::Dict{Symbol,NamedTuple})
    names = Tuple(sort(collect(keys(data))))
    values = Tuple(_decorate(data[name]) for name in names)
    return NamedTuple{names}(values)
end

function _to_list(data::Dict{Symbol,NamedTuple})
    output = NamedTuple[]
    for name in sort(collect(keys(data)))
        entry = _decorate(data[name])
        push!(output, (name = name, nominal = entry.nominal, dist = entry.dist))
    end
    return output
end

function fetch(block::String)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    return _to_namedtuple(_BLOCKS[block][:couplings])
end

function fetch(block1::String, block2::String)
    haskey(_BLOCKS, block1) || error("Block '$block1' not found")
    haskey(_BLOCKS, block2) || error("Block '$block2' not found")
    rule = _get_rule(block1, block2)
    combined = Dict{Symbol,NamedTuple}()

    keys_all = union(keys(_BLOCKS[block1][:couplings]), keys(_BLOCKS[block2][:couplings]))
    for key in keys_all
        if haskey(_BLOCKS[block1][:couplings], key) && haskey(_BLOCKS[block2][:couplings], key)
            combined[key] = _combine_entries(_BLOCKS[block1][:couplings][key], _BLOCKS[block2][:couplings][key], rule)
        elseif haskey(_BLOCKS[block1][:couplings], key)
            combined[key] = _BLOCKS[block1][:couplings][key]
        else
            combined[key] = _BLOCKS[block2][:couplings][key]
        end
    end

    return _to_namedtuple(combined)
end

function fetch_list(block::String)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    return _to_list(_BLOCKS[block][:couplings])
end

function fetch_list(block1::String, block2::String)
    haskey(_BLOCKS, block1) || error("Block '$block1' not found")
    haskey(_BLOCKS, block2) || error("Block '$block2' not found")
    rule = _get_rule(block1, block2)
    combined = Dict{Symbol,NamedTuple}()

    keys_all = union(keys(_BLOCKS[block1][:couplings]), keys(_BLOCKS[block2][:couplings]))
    for key in keys_all
        if haskey(_BLOCKS[block1][:couplings], key) && haskey(_BLOCKS[block2][:couplings], key)
            combined[key] = _combine_entries(_BLOCKS[block1][:couplings][key], _BLOCKS[block2][:couplings][key], rule)
        elseif haskey(_BLOCKS[block1][:couplings], key)
            combined[key] = _BLOCKS[block1][:couplings][key]
        else
            combined[key] = _BLOCKS[block2][:couplings][key]
        end
    end

    return _to_list(combined)
end

function get_nominal(block::String, name::Symbol)
    haskey(_BLOCKS, block) || error("Block '$block' not found")
    haskey(_BLOCKS[block][:couplings], name) || error("Coupling '$name' not found in block '$block'")
    return _BLOCKS[block][:couplings][name].nominal
end

end # module CEvNSQuarkRegistry
