"""
    NuclearResponses

Appendix-E-style nuclear response parameterisation: F(u) = exp(-u/2) * Σ c_i u^i,
with u = q²b²/2.

Units (all dimensionful quantities):
  * `q2` : fm⁻² (NOT GeV²; convert via `q2_fm = (q_GeV * 5.0677)^2`)
  * `b`  : fm (harmonic oscillator length, from `nuclear_data.toml`)
"""
module NuclearResponses

using Base: @kwdef
using Distributions: Normal

import ..Nuclere  # needed to resolve the parent module's own name from a submodule
using ..DataRegistryStore

export NuclearResponseModel,
    configure,
    configure_spin

const _DEFAULT_PARAMETERISATION = "param0"

@kwdef struct NuclearResponseModel <: Nuclere.NuclearResponse
    params::NamedTuple
    priors::NamedTuple
    response::Function
end

function _term_coefficients(dataset, params::NamedTuple = NamedTuple())
    if !haskey(params, :terms)
        any(term -> haskey(term, :err), dataset.terms) &&
            error("Missing nuclear response parameters :terms.")
        return [term.coeff for term in dataset.terms]
    end

    length(params.terms) == count(term -> haskey(term, :err), dataset.terms) ||
        error("Nuclear response parameter :terms has the wrong length.")
    coeffs = Number[]
    index = 1
    for term in dataset.terms
        if haskey(term, :err)
            push!(coeffs, params.terms[index])
            index += 1
        else
            push!(coeffs, term.coeff)
        end
    end
    return coeffs
end

function _evaluate_param0(dataset, b, q2, params::NamedTuple = NamedTuple())
    coeffs = _term_coefficients(dataset, params)
    u = q2 .* b^2 ./ 2
    poly = zero(u)

    @inbounds for (term, coeff) in zip(dataset.terms, coeffs)
        poly = poly .+ coeff .* u .^ term.pow  # non-mutating: works for scalar or array q2, and AD-safe
    end

    return exp.(-u ./ 2) .* poly
end

function _response_function(dataset, b)
    parameterisation = Base.get(dataset, :parameterisation, _DEFAULT_PARAMETERISATION)
    parameterisation == "param0" || error("Unsupported nuclear response parameterisation '$parameterisation'.")
    return q2 -> (params -> _evaluate_param0(dataset, b, q2, params))
end

function _build_params(dataset)
    terms = [term.coeff for term in dataset.terms if haskey(term, :err)]
    isempty(terms) && return NamedTuple()
    return (terms = terms,)
end

function _build_priors(dataset)
    priors = [Normal(term.coeff, term.err) for term in dataset.terms if haskey(term, :err)]
    isempty(priors) && return NamedTuple()
    return (terms = priors,)
end

function configure(; dataset, b)
    return NuclearResponseModel(
        params = _build_params(dataset),
        priors = _build_priors(dataset),
        response = _response_function(dataset, b),
    )
end

function configure_responses(isotope::String, symbols)
    b = DataRegistryStore.get_isotope_raw(isotope).b
    names = Tuple(unique(collect(symbols)))
    models = NamedTuple{names}(Tuple(
        configure(; dataset=DataRegistryStore.get_response_raw(isotope, symbol), b=b)
        for symbol in names
    ))
    variable = Tuple(name for name in names if !isempty(getfield(models, name).params))
    params = NamedTuple{variable}(Tuple(getfield(models, name).params for name in variable))
    priors = NamedTuple{variable}(Tuple(getfield(models, name).priors for name in variable))
    response = q2 -> params -> symbol -> begin
        model = getfield(models, symbol)
        model.response(q2)(isempty(model.params) ? model.params : getfield(params, symbol))
    end
    return (params=params, priors=priors, response=response)
end

function _channel_prefix(channel::Symbol)
    channel == :transverse && return "SigmaPrime"
    channel == :longitudinal && return "SigmaPrimePrime"
    error("channel must be :transverse or :longitudinal")
end

function _spin_pairs(isotope::String, channel::Symbol)
    prefix = _channel_prefix(channel)
    responses = DataRegistryStore.list_responses(isotope)
    proton = Set{Int}()
    neutron = Set{Int}()

    for response in responses
        label = String(response)
        if startswith(label, prefix * ".p.L")
            match_obj = match(r"\.L(\d+)$", label)
            match_obj === nothing || push!(proton, parse(Int, match_obj.captures[1]))
        elseif startswith(label, prefix * ".n.L")
            match_obj = match(r"\.L(\d+)$", label)
            match_obj === nothing || push!(neutron, parse(Int, match_obj.captures[1]))
        end
    end

    common = sort!(collect(intersect(proton, neutron)))
    return [(p = Symbol(prefix * ".p.L" * string(L)), n = Symbol(prefix * ".n.L" * string(L))) for L in common]
end

function _spin_response_models(isotope::String, channel::Symbol)
    b = DataRegistryStore.get_isotope_raw(isotope).b
    pairs = _spin_pairs(isotope, channel)
    models = Dict{Symbol,NuclearResponseModel}()

    for pair in pairs
        for symbol in (pair.p, pair.n)
            haskey(models, symbol) && continue
            dataset = DataRegistryStore.get_response_raw(isotope, symbol)
            models[symbol] = configure(; dataset=dataset, b=b)
        end
    end

    return pairs, models
end

function _spin_radius_entry()
    entries = DataRegistryStore.fetch_list(:hadronic, :axial, :radius)
    isempty(entries) && error("Hadronic axial radius entry is missing")
    return entries[1]
end

function _spin_params(models::Dict{Symbol,NuclearResponseModel}, radius_entry)
    symbols = Tuple(sort!([symbol for symbol in keys(models) if !isempty(models[symbol].params)]; by=string))
    responses = NamedTuple{symbols}(Tuple(models[symbol].params for symbol in symbols))
    return isempty(symbols) ? (rA2 = radius_entry.nominal,) :
        (rA2 = radius_entry.nominal, responses = responses)
end

function _spin_priors(models::Dict{Symbol,NuclearResponseModel}, radius_entry)
    symbols = Tuple(sort!([symbol for symbol in keys(models) if !isempty(models[symbol].params)]; by=string))
    responses = NamedTuple{symbols}(Tuple(models[symbol].priors for symbol in symbols))
    return isempty(symbols) ? (rA2 = radius_entry.dist,) :
        (rA2 = radius_entry.dist, responses = responses)
end

function _response_params_for(params::NamedTuple, symbol::Symbol, model::NuclearResponseModel)
    isempty(model.params) && return model.params
    return getfield(params.responses, symbol)
end

function _spin_components(channel::Symbol, pairs, models, params::NamedTuple, q2)
    isempty(pairs) && error("No paired nuclear spin responses found for channel '$channel'.")
    correction = 1 .- q2 .* params.rA2 ./ 6
    S00 = zero(q2)
    S01 = zero(q2)
    S11 = zero(q2)

    for pair in pairs
        proton_model = models[pair.p]
        neutron_model = models[pair.n]
        proton = proton_model.response(q2)(_response_params_for(params, pair.p, proton_model))
        neutron = neutron_model.response(q2)(_response_params_for(params, pair.n, neutron_model))

        plus = proton .+ neutron
        minus = correction .* (proton .- neutron)

        S00 = S00 .+ plus .^ 2
        S11 = S11 .+ minus .^ 2
        S01 = S01 .+ 2 .* plus .* minus
    end

    return (S00 = S00, S01 = S01, S11 = S11)
end

function configure_spin(; isotope::String, channel::Symbol)
    iso = DataRegistryStore.get_isotope_raw(isotope)
    iso.J == 0 && error("Spin structure factors are not defined for isotope '$isotope' because it has J = 0.")

    pairs, models = _spin_response_models(isotope, channel)
    radius_entry = _spin_radius_entry()
    params = _spin_params(models, radius_entry)
    priors = _spin_priors(models, radius_entry)

    return NuclearResponseModel(
        params = params,
        priors = priors,
        response = q2 -> params -> _spin_components(channel, pairs, models, params, q2),
    )
end

end # module NuclearResponses
