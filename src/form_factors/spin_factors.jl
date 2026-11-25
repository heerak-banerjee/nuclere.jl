module SpinFactors

using Base: @kwdef

using ..NuclearResponses

export SpinFactorModel,
       configure,
       spin_structure_factor,
       spin_structure_factors

@kwdef struct SpinFactorModel
    params::NamedTuple
    priors::NamedTuple
    response::Function
end

function spin_structure_factor(isotope::String, channel::Symbol, component::Symbol)
    model = NuclearResponses.configure_spin(; isotope=isotope, channel=channel)
    return q2_fm2 -> getfield(model.response(q2_fm2)(model.params), component)
end

function spin_structure_factors(isotope::String)
    transverse = NuclearResponses.configure_spin(; isotope=isotope, channel=:transverse)
    longitudinal = NuclearResponses.configure_spin(; isotope=isotope, channel=:longitudinal)

    return (
        transverse = (S00 = q2_fm2 -> transverse.response(q2_fm2)(transverse.params).S00,
                      S01 = q2_fm2 -> transverse.response(q2_fm2)(transverse.params).S01,
                      S11 = q2_fm2 -> transverse.response(q2_fm2)(transverse.params).S11),
        longitudinal = (S00 = q2_fm2 -> longitudinal.response(q2_fm2)(longitudinal.params).S00,
                        S01 = q2_fm2 -> longitudinal.response(q2_fm2)(longitudinal.params).S01,
                        S11 = q2_fm2 -> longitudinal.response(q2_fm2)(longitudinal.params).S11),
    )
end

function configure(; isotope::String, channel::Symbol)
    model = NuclearResponses.configure_spin(; isotope=isotope, channel=channel)
    return SpinFactorModel(
        params = model.params,
        priors = model.priors,
        response = model.response,
    )
end

end # module SpinFactors
