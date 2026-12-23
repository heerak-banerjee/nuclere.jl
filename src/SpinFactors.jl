"""Transverse and longitudinal nuclear spin structure factors."""
module SpinFactors

using ..Nuclere: Data, FormFactor
using ..Assembly: POIMethod, build_priors, merge_bibliographies
using ..DataRegistry: get_hadronic_data, get_isotope_info, get_nuclear_data, list_responses, _parse_spin
using ..NuclearResponse: get_nuclear_response

export SpinFactorModel, configure, nucleon_basis, spin_structure_factor, spin_structure_factors

struct SpinFactorModel <: FormFactor
    data::Vector{Data}
    params::NamedTuple
    priors::NamedTuple
    bibs::Vector{String}
    method::Function
    poi::Vector{Symbol}
end

function _spin_data(isotope, channel)
    prefix = if channel == :transverse
        "SigmaPrime"
    elseif channel == :longitudinal
        "SigmaPrimePrime"
    else
        throw(ArgumentError("Expected :transverse or :longitudinal, got $channel"))
    end
    J = get_isotope_info(isotope).J
    ismissing(J) && error("Missing spin for $isotope")
    spin = J isa AbstractString ? first(_parse_spin(String(J))) : J
    iszero(spin) && error("Spin factors are undefined for $isotope (J = 0)")

    # Discover both species so the batch lookup also detects an unpaired multipole.
    multipoles = Int[]
    for entry in list_responses(isotope, "$prefix.")
        m = match(r"\.[pn]\.L(\d+)$", entry.tag)
        isnothing(m) || push!(multipoles, parse(Int, only(m.captures)))
    end
    isempty(multipoles) && error("No $channel spin multipoles for $isotope")
    tags = ["$isotope.$prefix.$species.L$L" for L in sort!(unique!(multipoles))
            for species in ("p", "n")]
    return get_nuclear_data(tags), spin
end

function _evaluate(response, q2, inputs)
    active = filter(k -> haskey(response.params, k), keys(inputs))
    isempty(active) && return response.method.(q2)
    return response.method.(q2, Ref(NamedTuple{active}(inputs)))
end

function _components(q2, inputs, responses, radius)
    correction = 1 .- q2 .* get(inputs, :rA2, radius) ./ 6
    S00 = S01 = S11 = zero(q2)
    for (proton, neutron) in Iterators.partition(responses, 2)
        p = _evaluate(proton, q2, inputs)
        n = _evaluate(neutron, q2, inputs)
        plus = p .+ n
        minus = correction .* (p .- n)
        S00 = S00 .+ plus .^ 2
        S01 = S01 .+ 2 .* plus .* minus
        S11 = S11 .+ minus .^ 2
    end
    return (; S00, S01, S11)
end

"""
    configure(isotope, channel; include_delta=true)
    configure(; isotope, channel, include_delta=true)

Build a spin form factor from paired proton and neutron multipoles. Use
`:transverse` for SigmaPrime and `:longitudinal` for SigmaPrimePrime.
`ff.method(q2)(poi)` returns `(S00, S01, S11)` for scalar or array
momentum transfer squared in fm⁻². The axial radius squared `rA2` is in fm².
Set `include_delta=false` to omit the radius correction and its input.
"""
function configure(isotope::String, channel::Symbol; include_delta::Bool=true)
    return first(_configure(isotope, channel, include_delta))
end

function _configure(isotope, channel, include_delta)
    nuclear, J = _spin_data(isotope, channel)
    responses = map(get_nuclear_response, nuclear)
    data = Data[nuclear...]
    params = merge((r.params for r in responses)...)
    errors = merge((r.errors for r in responses)...)
    if include_delta
        radius = get_hadronic_data("axial.radius")
        pushfirst!(data, radius)
        params = merge((rA2=radius.params.value,), params)
        if !isnothing(get(radius.errors, :error, nothing))
            errors = merge((rA2=radius.errors.error,), errors)
        end
    end
    measured = filter(k -> !isnothing(errors[k]), keys(errors))
    errors = NamedTuple{measured}(errors)
    priors = build_priors(params, errors)
    rA2 = include_delta ? params.rA2 : 0.0
    evaluate(q2, inputs) = _components(q2, inputs, responses, rA2)
    method = POIMethod(evaluate, errors, NamedTuple{measured}(params); curried=true)
    bibs = merge_bibliographies([d.bib for d in data])
    return SpinFactorModel(data, params, priors, bibs, method, collect(Symbol, measured)), J
end

configure(; isotope::String, channel::Symbol, include_delta::Bool=true) =
    configure(isotope, channel; include_delta)

_isospin(gp, gn) = ((gp + gn) / 2, (gp - gn) / 2)

function _contract(gp, gn, S00, S01, S11)
    g0, g1 = _isospin(gp, gn)
    return g0^2 * S00 + g0 * g1 * S01 + g1^2 * S11
end

"""Convert isospin spin factors to the pure proton and neutron structure factors."""
function nucleon_basis(spin)
    total = spin.S00 .+ spin.S11
    return (Sp=total .+ spin.S01, Sn=total .- spin.S01)
end

function spin_structure_factor(isotope::String, channel::Symbol, component::Symbol)
    component in (:S00, :S01, :S11) || throw(ArgumentError("Unknown spin component $component"))
    ff = configure(isotope, channel)
    return q2 -> ff.method(q2)((;))[component]
end

function spin_structure_factors(isotope::String)
    function components(channel)
        ff = configure(isotope, channel)
        return (S00=q2 -> ff.method(q2)((;)).S00, S01=q2 -> ff.method(q2)((;)).S01,
                S11=q2 -> ff.method(q2)((;)).S11)
    end
    return (transverse=components(:transverse), longitudinal=components(:longitudinal))
end

end # module SpinFactors
