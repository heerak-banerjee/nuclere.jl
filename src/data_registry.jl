module DataRegistryStore

using TOML
using Distributions: Normal

export load,
       unload,
       add,
       edit,
       remove,
       list,
    fetch,
    fetch_list,
       get_isotope_raw,
       get_response_raw,
       list_responses,
       list_hadronic_entries,
       get_term_raw

const _NUCLEAR = Dict{String,Dict{Symbol,Any}}()
const _HADRONIC = Dict{Symbol,Any}()

_parse_spin(value::Rational) = value
_parse_spin(value::Real) = value // 1
function _parse_spin(value::AbstractString)  # TOML can't store fractions natively, so J is quoted e.g. "7/2"
    parts = split(value, "/")
    return length(parts) == 2 ? parse(Int, parts[1]) // parse(Int, parts[2]) : parse(Int, parts[1]) // 1
end

function _validate_isotope(; A, Z, J, M, b)
    A isa Integer && A > 0 || error("A must be a positive integer")
    Z isa Integer && 0 ≤ Z ≤ A || error("Z must satisfy 0 ≤ Z ≤ A")
    J isa Rational && J ≥ 0 || error("J must be a non-negative Rational")
    M isa Real && M > 0 || error("M must be positive")
    b isa Real && b > 0 || error("b must be positive")
    return nothing
end

function _validate_response(; source, year, parameterisation, terms)
    source isa AbstractString && !isempty(source) || error("source must be a non-empty string")
    year isa Integer && year ≥ 1900 || error("year must be an integer ≥ 1900")
    parameterisation isa AbstractString && !isempty(parameterisation) || error("parameterisation must be a non-empty string")
    terms isa Vector || error("terms must be a vector")

    seen = Set{Int}()
    for (index, term) in enumerate(terms)
        haskey(term, :pow) || error("Term $index missing :pow")
        haskey(term, :coeff) || error("Term $index missing :coeff")
        term.pow isa Integer && term.pow ≥ 0 || error("Term $index has invalid pow")
        term.coeff isa Real || error("Term $index has invalid coeff")
        if haskey(term, :err)
            term.err isa Real && term.err ≥ 0 || error("Term $index has invalid err")
        end
        term.pow ∈ seen && error("Duplicate pow = $(term.pow) in response terms")
        push!(seen, term.pow)
    end

    return nothing
end

function _validate_terms(terms)
    terms isa Vector || error("terms must be a vector")
    for term in terms
        haskey(term, :coeff) || error("each term must contain :coeff")
    end
    return nothing
end

function _parse_terms(raw_terms)
    parsed = NamedTuple[]
    for term in raw_terms
        values = Pair{Symbol,Any}[]
        for (key, value) in term
            push!(values, Symbol(key) => value)
        end
        names = Tuple(first(pair) for pair in values)
        vals = Tuple(last(pair) for pair in values)
        push!(parsed, NamedTuple{names}(vals))
    end
    return parsed
end

function _nested_get(data::Dict{Symbol,Any}, path::Symbol...)
    current = data
    for part in path
        haskey(current, part) || error("Entry '$(join(path, '.'))' not found")
        current = current[part]
    end
    return current
end

function _ensure_nested!(data::Dict{Symbol,Any}, path::Symbol...)
    current = data
    for part in path
        if !haskey(current, part)
            current[part] = Dict{Symbol,Any}()
        elseif !(current[part] isa Dict{Symbol,Any})
            error("Cannot create sub-block under non-dict entry at $(join(path, '.'))")
        end
        current = current[part]
    end
    return current
end

function _decorate(value)
    if value isa Vector
        return [_decorate(item) for item in value]
    elseif value isa NamedTuple
        pairs = Pair{Symbol,Any}[]
        err = haskey(value, :err) ? value.err : nothing
        for key in keys(value)
            key == :err && continue
            field = getfield(value, key)
            if key == :coeff
                dist = isnothing(err) ? nothing : Normal(field, err)
                push!(pairs, :coeff => (nominal = field, dist = dist))
            else
                push!(pairs, key => _decorate(field))
            end
        end
        names = Tuple(first(pair) for pair in pairs)
        vals = Tuple(last(pair) for pair in pairs)
        return NamedTuple{names}(vals)
    elseif value isa Dict
        pairs = Pair{Symbol,Any}[]
        for key in sort!(collect(keys(value)))
            push!(pairs, key => _decorate(value[key]))
        end
        names = Tuple(first(pair) for pair in pairs)
        vals = Tuple(last(pair) for pair in pairs)
        return NamedTuple{names}(vals)
    end
    return value
end

function _term_list(terms::Vector)
    output = NamedTuple[]
    for term in terms
        pairs = Pair{Symbol,Any}[]
        err = haskey(term, :err) ? term.err : nothing
        for key in keys(term)
            key == :err && continue
            field = getfield(term, key)
            if key == :coeff
                dist = isnothing(err) ? nothing : Normal(field, err)
                push!(pairs, :nominal => field)
                push!(pairs, :dist => dist)
            else
                push!(pairs, key => field)
            end
        end
        names = Tuple(first(pair) for pair in pairs)
        vals = Tuple(last(pair) for pair in pairs)
        push!(output, NamedTuple{names}(vals))
    end
    return output
end

function _load_hadronic(path::String)
    empty!(_HADRONIC)
    raw = TOML.parsefile(path)

    function recurse!(dst::Dict{Symbol,Any}, src)
        for (key, value) in src
            symbol_key = Symbol(key)
            if value isa Dict && haskey(value, "terms")
                _validate_terms(_parse_terms(value["terms"]))
                dst[symbol_key] = Dict(
                    :terms => _parse_terms(value["terms"]),
                    :source => Base.get(value, "source", nothing),
                    :year => Base.get(value, "year", nothing),
                    :units => Base.get(value, "units", nothing),
                )
            elseif value isa Dict
                dst[symbol_key] = Dict{Symbol,Any}()
                recurse!(dst[symbol_key], value)
            else
                dst[symbol_key] = value
            end
        end
    end

    recurse!(_HADRONIC, raw)
    return nothing
end

function _load_nuclear(path::String)
    empty!(_NUCLEAR)
    raw = TOML.parsefile(path)

    for (key, block) in raw
        occursin(".", key) && continue
        _validate_isotope(A=block["A"], Z=block["Z"], J=_parse_spin(block["J"]), M=block["M"], b=block["b"])
        _NUCLEAR[key] = Dict(
            :A => block["A"],
            :Z => block["Z"],
            :J => _parse_spin(block["J"]),
            :M => block["M"],
            :b => block["b"],
            :responses => Dict{Symbol,Any}(),
        )
    end

    for (key, block) in raw
        occursin(".", key) || continue
        parts = split(key, ".")
        isotope = parts[1]
        response = Symbol(join(parts[2:end], "."))
        haskey(_NUCLEAR, isotope) || error("Orphan response '$key' refers to unknown isotope '$isotope'")
        terms = _parse_terms(block["terms"])
        _validate_response(source=block["source"], year=block["year"], parameterisation=block["parameterisation"], terms=terms)
        _NUCLEAR[isotope][:responses][response] = (
            source = block["source"],
            year = block["year"],
            parameterisation = block["parameterisation"],
            terms = terms,
        )
    end

    return nothing
end

function load(kind::Symbol, path::String)
    kind == :hadronic && return _load_hadronic(path)
    kind == :nuclear && return _load_nuclear(path)
    error("Unknown data kind '$kind'")
end

function unload(kind::Symbol)
    kind == :hadronic && return (empty!(_HADRONIC); nothing)
    kind == :nuclear && return (empty!(_NUCLEAR); nothing)
    error("Unknown data kind '$kind'")
end

function add(kind::Symbol, isotope::String; A, Z, J, M, b)
    kind == :nuclear || error("Isotope metadata only applies to :nuclear data")
    haskey(_NUCLEAR, isotope) && error("Isotope '$isotope' already exists")
    _validate_isotope(A=A, Z=Z, J=J, M=M, b=b)
    _NUCLEAR[isotope] = Dict(:A => A, :Z => Z, :J => J, :M => M, :b => b, :responses => Dict{Symbol,Any}())
    return nothing
end

function add(kind::Symbol, isotope::String, response::Symbol; source, year, parameterisation, terms)
    kind == :nuclear || error("Nuclear responses only apply to :nuclear data")
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    _validate_response(source=source, year=year, parameterisation=parameterisation, terms=terms)
    _NUCLEAR[isotope][:responses][response] = (
        source = source,
        year = year,
        parameterisation = parameterisation,
        terms = terms,
    )
    return nothing
end

function add(kind::Symbol, path::Symbol...; terms, source=nothing, year=nothing, units=nothing)
    kind == :hadronic || error("Hierarchical path additions only apply to :hadronic data")
    parent = _ensure_nested!(_HADRONIC, path[1:end-1]...)
    key = path[end]
    haskey(parent, key) && error("Entry '$(join(path, '.'))' already exists")
    _validate_terms(terms)
    parent[key] = Dict(:terms => terms, :source => source, :year => year, :units => units)
    return nothing
end

function edit(kind::Symbol, isotope::String; A=nothing, Z=nothing, J=nothing, M=nothing, b=nothing)
    kind == :nuclear || error("Isotope edits only apply to :nuclear data")
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    current = _NUCLEAR[isotope]
    new_A = isnothing(A) ? current[:A] : A
    new_Z = isnothing(Z) ? current[:Z] : Z
    new_J = isnothing(J) ? current[:J] : J
    new_M = isnothing(M) ? current[:M] : M
    new_b = isnothing(b) ? current[:b] : b
    _validate_isotope(A=new_A, Z=new_Z, J=new_J, M=new_M, b=new_b)
    current[:A] = new_A
    current[:Z] = new_Z
    current[:J] = new_J
    current[:M] = new_M
    current[:b] = new_b
    return nothing
end

function edit(kind::Symbol, isotope::String, response::Symbol; source=nothing, year=nothing, parameterisation=nothing, terms=nothing)
    kind == :nuclear || error("Response edits only apply to :nuclear data")
    dataset = get_response_raw(isotope, response)
    new_source = isnothing(source) ? dataset.source : source
    new_year = isnothing(year) ? dataset.year : year
    new_parameterisation = isnothing(parameterisation) ? dataset.parameterisation : parameterisation
    new_terms = isnothing(terms) ? dataset.terms : terms
    _validate_response(source=new_source, year=new_year, parameterisation=new_parameterisation, terms=new_terms)
    _NUCLEAR[isotope][:responses][response] = (
        source = new_source,
        year = new_year,
        parameterisation = new_parameterisation,
        terms = new_terms,
    )
    return nothing
end

function edit(kind::Symbol, path::Symbol...; kwargs...)
    kind == :hadronic || error("Hierarchical path edits only apply to :hadronic data")
    entry = _nested_get(_HADRONIC, path...)
    for (key, value) in kwargs
        if key == :terms
            _validate_terms(value)
            entry[:terms] = value
        elseif key in (:source, :year, :units)
            entry[key] = value
        else
            error("Invalid field '$key' for hadronic entry")
        end
    end
    return nothing
end

function remove(kind::Symbol, isotope::String)
    kind == :nuclear || error("Isotope removal only applies to :nuclear data")
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    delete!(_NUCLEAR, isotope)
    return nothing
end

function remove(kind::Symbol, isotope::String, response::Symbol)
    kind == :nuclear || error("Response removal only applies to :nuclear data")
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    haskey(_NUCLEAR[isotope][:responses], response) || error("Unknown response '$response' for isotope '$isotope'")
    delete!(_NUCLEAR[isotope][:responses], response)
    return nothing
end

function remove(kind::Symbol, path::Symbol...)
    kind == :hadronic || error("Hierarchical path removal only applies to :hadronic data")
    parent = _nested_get(_HADRONIC, path[1:end-1]...)
    key = path[end]
    haskey(parent, key) || error("Entry '$(join(path, '.'))' does not exist")
    delete!(parent, key)
    return nothing
end

function list(kind::Symbol)
    kind == :nuclear && return sort(collect(keys(_NUCLEAR)))
    kind == :hadronic && return sort(collect(keys(_HADRONIC)))
    error("Unknown data kind '$kind'")
end

function list(kind::Symbol, isotope::String)
    kind == :nuclear || error("Nested list only applies to :nuclear data")
    return list_responses(isotope)
end

function _collect_hadronic_entries!(entries::Vector{Symbol}, prefix::Vector{Symbol}, node)
    if node isa Dict{Symbol,Any} && haskey(node, :terms)
        push!(entries, Symbol(join(string.(prefix), ".")))
        return nothing
    end
    node isa Dict{Symbol,Any} || return nothing
    for key in sort!(collect(keys(node)); by=string)
        child = node[key]
        child isa Dict{Symbol,Any} || continue
        _collect_hadronic_entries!(entries, [prefix; key], child)
    end
    return nothing
end

function list_hadronic_entries()
    entries = Symbol[]
    for key in sort!(collect(keys(_HADRONIC)); by=string)
        _collect_hadronic_entries!(entries, [key], _HADRONIC[key])
    end
    return entries
end

function fetch(kind::Symbol, isotope::String)
    kind == :nuclear || error("String-key get only applies to :nuclear data")
    return _decorate(get_isotope_raw(isotope))
end

function fetch(kind::Symbol, isotope::String, response::Symbol)
    kind == :nuclear || error("Response get only applies to :nuclear data")
    return _decorate(get_response_raw(isotope, response))
end

function fetch(kind::Symbol, path::Symbol...)
    kind == :hadronic || error("Hierarchical get only applies to :hadronic data")
    return _decorate(_nested_get(_HADRONIC, path...))
end

function fetch_list(kind::Symbol, isotope::String, response::Symbol)
    kind == :nuclear || error("Response term list only applies to :nuclear data")
    return _term_list(get_response_raw(isotope, response).terms)
end

function fetch_list(kind::Symbol, path::Symbol...)
    kind == :hadronic || error("Hierarchical term list only applies to :hadronic data")
    entry = _nested_get(_HADRONIC, path...)
    haskey(entry, :terms) || error("Entry '$(join(path, '.'))' has no terms")
    return _term_list(entry[:terms])
end

function get_isotope_raw(isotope::String)
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    entry = _NUCLEAR[isotope]
    return (A = entry[:A], Z = entry[:Z], J = entry[:J], M = entry[:M], b = entry[:b])
end

function list_responses(isotope::String)
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    return sort(collect(keys(_NUCLEAR[isotope][:responses])))
end

function get_response_raw(isotope::String, response::Symbol)
    haskey(_NUCLEAR, isotope) || error("Unknown isotope '$isotope'")
    haskey(_NUCLEAR[isotope][:responses], response) || error("Response '$response' not defined for isotope '$isotope'")
    return _NUCLEAR[isotope][:responses][response]
end

function get_term_raw(path::Symbol...; index::Int = 1)
    entry = _nested_get(_HADRONIC, path...)
    index ≤ length(entry[:terms]) || error("Term index out of range for $(join(path, '.'))")
    return entry[:terms][index]
end

end # module DataRegistryStore
