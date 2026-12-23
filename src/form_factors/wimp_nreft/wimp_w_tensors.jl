"""Reduced elastic nuclear response matrices in proton, neutron order."""
module WIMPNuclearTensors

using ..Nuclere: WIMPNREFTResponseMatrix
using ..DataRegistry: get_isotope_info, list_responses, _parse_spin
using ..NuclearResponse: _coherent_responses, _nucleon_pair
using ..Assembly: POIMethod, build_priors, merge_bibliographies
using ..RuntimeLogs: log_runtime!

export configure, w_tensors_at_q2

function _domain(value, message)
    throw(DomainError(value, message))
end

function _sample(f, isotope, q2)
    try
        return f(q2)
    catch err
        err isa DomainError || rethrow()
        message = "Rejected WIMP sample: $(err.msg)"
        log_runtime!(:warn, message; context=(; isotope, q2, value=err.val))
        @warn message isotope q2 value=err.val
        return missing
    end
end

function _check_q2(q2::Real)
    isfinite(q2) && q2 >= 0 || _domain(q2, "Unphysical momentum transfer q2_fm2: expected finite q² ≥ 0")
end

function _target(isotope)
    info = get_isotope_info(isotope)
    J = info.J isa AbstractString ? first(_parse_spin(info.J)) : info.J
    J isa Real && isfinite(J) && J >= 0 && isinteger(2J) || error("Invalid spin for $isotope")
    return merge(info, (; J))
end

const _requirements = (
    M=(1,5,8,11,17), PhiPrimePrime=(3,12,15), SigmaPrime=(3,4,7,9,12,14,15,18),
    SigmaPrimePrime=(4,6,10,12,13,18), Delta=(5,8,17), PhiTildePrime=(12,13))

function _selection(isotope, J, prescription; warn=true)
    prescription in (:auto,:fitzpatrick,:hoferichter) ||
        throw(ArgumentError("Expected :auto, :fitzpatrick or :hoferichter, got $prescription"))
    tags = Set(r.tag for r in list_responses(isotope))
    density = "Anand.OBDM"
    found = "$isotope.$density" in tags
    if prescription == :auto
        prescription = found ? :fitzpatrick : :hoferichter
        if !found && warn
            @warn "$isotope: Anand.OBDM unavailable; using :hoferichter for all WIMP responses"
        end
    end
    missing = Dict{Symbol,String}()
    if prescription == :fitzpatrick
        found || (missing[:OBDM] = density)
        return (; prescription, tags=[density], missing)
    end
    selected = String[]
    for channel in (:M,:PhiPrimePrime,:SigmaPrime,:SigmaPrimePrime)
        group = channel in (:M,:PhiPrimePrime) ? ["$channel.plus","$channel.minus"] :
            ["$channel.$n.L$L" for L in 1:2:Int(2J) for n in ("p","n")]
        absent = filter(tag -> "$isotope.$tag" ∉ tags, group)
        isempty(absent) ? append!(selected,group) : (missing[channel] = join(absent,", "))
    end
    J > 0 && (missing[:Delta] = "Delta (and DeltaSigmaPrime for O4-O5/O8-O9)")
    J >= 1 && (missing[:PhiTildePrime] = "PhiTildePrime")
    return (; prescription, tags=selected, missing)
end

_needs(i, channel) = channel == :OBDM || i in _requirements[channel]

function _require(isotope, selection, ops)
    for (channel, tag) in selection.missing
        affected = filter(i -> _needs(i,channel),ops)
        isempty(affected) && continue
        labels = join(("O$i" for i in affected),", ")
        error("$isotope :$(selection.prescription): unavailable $tag required by $labels")
    end
end

function _configure(isotope, J, selection)
    tags = selection.tags
    nuc = _coherent_responses(isotope, tags)
    methods = NamedTuple{Tuple(Symbol.(tags))}(nuc.methods)
    scale = (2J + 1) / (4π)
    function at(q2, inputs)
        _check_q2(q2)
        if selection.prescription == :fitzpatrick
            return only(methods)(q2, inputs)
        end
        response(tag) = methods[Symbol(tag)](q2, inputs)
        pair(tag) = collect(_nucleon_pair(methods[Symbol(tag, ".plus")],
            methods[Symbol(tag, ".minus")], q2, inputs))
        W = (;)
        if !haskey(selection.missing,:M)
            M = pair("M")
            W = (; M=scale * (M*M'))
        end
        if !haskey(selection.missing,:PhiPrimePrime)
            P = pair("PhiPrimePrime")
            W = merge(W,(PhiPrimePrime=scale * (P*P'),))
            haskey(W,:M) && (W = merge(W,(PhiPrimePrimeM=scale * (P*M'),)))
        end
        if J > 0
            function spin(tag)
                # The tabulated spin amplitudes contain half the standard operator.
                return sum(1:2:Int(2J)) do L
                    v = [response("$tag.p.L$L"), response("$tag.n.L$L")]
                    4 * (v*v')
                end
            end
            for channel in (:SigmaPrime,:SigmaPrimePrime)
                haskey(selection.missing,channel) && continue
                W = merge(W,NamedTuple{(channel,)}((spin(channel),)))
            end
        end
        return W
    end
    function checked(q2, inputs)
        W = at(q2, inputs)
        all(A -> all(isfinite, A), W) || _domain(q2, "Non-finite nuclear response for $isotope")
        return W
    end
    evaluate(q2, inputs) = broadcast(t -> _sample(x -> checked(x, inputs), isotope, t), q2)
    priors = build_priors(nuc.params, nuc.errors)
    method = POIMethod(evaluate, nuc.errors, NamedTuple{keys(priors)}(nuc.params);
                       curried=true, allowed=keys(nuc.params))
    bibs = merge_bibliographies([d.bib for d in nuc.data])
    return WIMPNREFTResponseMatrix(nuc.data, nuc.params, priors, bibs, method, collect(Symbol, keys(priors)))
end

"""Configure the available nuclear W channels without WIMP kinematics or couplings."""
function configure(isotope::String; prescription=:auto)
    J = _target(isotope).J
    selection = _selection(isotope,J,prescription)
    if isempty(selection.tags) || haskey(selection.missing,:OBDM)
        _require(isotope,selection,1:15)
    end
    return _configure(isotope,J,selection)
end
w_tensors_at_q2(isotope::String, q2; kwargs...) = configure(isotope; kwargs...).method(q2)((;))

end # module WIMPNuclearTensors
