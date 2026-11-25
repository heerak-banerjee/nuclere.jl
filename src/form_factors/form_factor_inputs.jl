module FormFactorInputs

using ..NuclearResponses

function inputs(entries::NamedTuple)
    names = keys(entries)
    params = NamedTuple{names}(Tuple(entry.value for entry in values(entries)))
    priors = NamedTuple{names}(Tuple(
        entry.err === nothing ? nothing :
        (distribution=:normal, mean=entry.value, sigma=entry.err)
        for entry in values(entries)
    ))
    return (params=params, priors=priors)
end

function responses(isotope::String, symbols)
    component = NuclearResponses.configure_responses(isotope, symbols)
    if isempty(component.params)
        return (params=NamedTuple(), priors=NamedTuple(),
                response=q2_fm2 -> _ -> component.response(q2_fm2)(component.params))
    end
    return (params=(responses=component.params,), priors=(responses=component.priors,),
            response=q2_fm2 -> params -> component.response(q2_fm2)(params.responses))
end

end
