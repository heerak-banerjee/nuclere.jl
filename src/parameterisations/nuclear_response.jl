"""
    NuclearResponses

Nuclear response parameterisation:
F(u) = exp(-u/2) * Σ c_i u^i, with u = q²b²/2.

Units (all dimensionful quantities):
  * `q2_fm2` : fm⁻² (NOT GeV²; convert via `q2_fm = (q_GeV * 5.0677)^2`)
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

function _evaluate_param0(dataset, b, q2_fm2, params::NamedTuple = NamedTuple())
    coeffs = _term_coefficients(dataset, params)
    u = q2_fm2 .* b^2 ./ 2
    poly = zero(u)

    @inbounds for (term, coeff) in zip(dataset.terms, coeffs)
        poly = poly .+ coeff .* u .^ term.pow  # non-mutating: works for scalar or array q2_fm2, and AD-safe
    end

    return exp.(-u ./ 2) .* poly
end

function _evaluate_param_y(dataset, b, q2_fm2, params::NamedTuple = NamedTuple())
    coeffs = _term_coefficients(dataset, params)
    y = q2_fm2 .* b^2 ./ 4
    poly = zero(y)

    @inbounds for (term, coeff) in zip(dataset.terms, coeffs)
        poly = poly .+ coeff .* y .^ term.pow
    end

    return exp.(-y) .* poly
end

function _evaluate_param_2y(dataset, b, q2_fm2, params::NamedTuple = NamedTuple())
    coeffs = _term_coefficients(dataset, params)
    y = q2_fm2 .* b^2 ./ 4
    poly = zero(y)

    @inbounds for (term, coeff) in zip(dataset.terms, coeffs)
        poly = poly .+ coeff .* y .^ term.pow
    end

    return exp.(-2 .* y) .* poly
end

function _response_function(dataset, b)
    parameterisation = Base.get(dataset, :parameterisation, _DEFAULT_PARAMETERISATION)
    parameterisation == "param0" && return q2_fm2 -> (params -> _evaluate_param0(dataset, b, q2_fm2, params))
    parameterisation == "param_y" && return q2_fm2 -> (params -> _evaluate_param_y(dataset, b, q2_fm2, params))
    parameterisation == "param_2y" && return q2_fm2 -> (params -> _evaluate_param_2y(dataset, b, q2_fm2, params))
    error("Unsupported nuclear response parameterisation '$parameterisation'. Supported values: param0, param_y, param_2y.")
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
    response = q2_fm2 -> params -> symbol -> begin
        model = getfield(models, symbol)
        model.response(q2_fm2)(isempty(model.params) ? model.params : getfield(params, symbol))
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

    common_set = intersect(proton, neutron)
    missing_proton = sort!(collect(setdiff(neutron, common_set)))
    missing_neutron = sort!(collect(setdiff(proton, common_set)))
    isempty(missing_proton) || error("Missing proton spin responses for channel '$channel' at multipoles L=$(join(missing_proton, ", ")) for isotope '$isotope'.")
    isempty(missing_neutron) || error("Missing neutron spin responses for channel '$channel' at multipoles L=$(join(missing_neutron, ", ")) for isotope '$isotope'.")

    common = sort!(collect(common_set))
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

function _spin_components(channel::Symbol, pairs, models, params::NamedTuple, q2_fm2)
    isempty(pairs) && error("No paired nuclear spin responses found for channel '$channel'.")
    correction = 1 .- q2_fm2 .* params.rA2 ./ 6
    S00 = zero(q2_fm2)
    S01 = zero(q2_fm2)
    S11 = zero(q2_fm2)

    for pair in pairs
        proton_model = models[pair.p]
        neutron_model = models[pair.n]
        proton = proton_model.response(q2_fm2)(_response_params_for(params, pair.p, proton_model))
        neutron = neutron_model.response(q2_fm2)(_response_params_for(params, pair.n, neutron_model))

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
        response = q2_fm2 -> params -> _spin_components(channel, pairs, models, params, q2_fm2),
    )
end

end # module NuclearResponses
