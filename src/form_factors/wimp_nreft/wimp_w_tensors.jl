module WIMPNuclearTensors

using ..DataRegistryStore
using ..NuclearResponses
using ..RuntimeLogs

export w_tensors_at_q2

const _CHANNELS = (
    (name=:M, response_prefix="M", response_pm=true),
    (name=:PhiPrimePrime, response_prefix="PhiPrimePrime", response_pm=true),
    (name=:SigmaPrimeL1, response_prefix="SigmaPrime", L=1, response_pm=false),
    (name=:SigmaPrimeL3, response_prefix="SigmaPrime", L=3, response_pm=false),
    (name=:SigmaPrimePrimeL1, response_prefix="SigmaPrimePrime", L=1, response_pm=false),
    (name=:SigmaPrimePrimeL3, response_prefix="SigmaPrimePrime", L=3, response_pm=false),
)

function _fail_with_runtime_log(message::String; context::NamedTuple=NamedTuple())
    RuntimeLogs.log_runtime!(:error, message; context=context)
    throw(DomainError(context, message))
end

function _validate_q2_fm2(q2_fm2::Real, isotope::String)
    isfinite(q2_fm2) || _fail_with_runtime_log(
        "Unphysical momentum transfer q2_fm2 for W tensors: value must be finite.";
        context=(isotope=isotope, q2_fm2=q2_fm2)
    )
    q2_fm2 >= 0 || _fail_with_runtime_log(
        "Unphysical momentum transfer q2_fm2 for W tensors: value must be non-negative.";
        context=(isotope=isotope, q2_fm2=q2_fm2)
    )
    return nothing
end

function _validate_tensor_finite(tensor::NamedTuple, isotope::String, channel::Symbol, q2_fm2::Real)
    values = (tensor.pp, tensor.pn, tensor.np, tensor.nn)
    all(isfinite, values) || _fail_with_runtime_log(
        "Non-finite value encountered in W tensor channel.";
        context=(isotope=isotope, channel=channel, q2_fm2=q2_fm2)
    )
    return nothing
end

function _eval_response(isotope::String, key::Symbol, q2_fm2::Real)
    dataset = DataRegistryStore.get_response_raw(isotope, key)
    b = DataRegistryStore.get_isotope_raw(isotope).b
    model = NuclearResponses.configure(; dataset=dataset, b=b)
    return model.response(q2_fm2)(model.params)
end

function _maybe_eval_response(isotope::String, key::Symbol, q2_fm2::Real)
    key in DataRegistryStore.list_responses(isotope) || return nothing
    return _eval_response(isotope, key, q2_fm2)
end

function _approximate_cross(pp, nn)
    s = sign(pp * nn)
    return s * sqrt(abs(pp * nn))
end

function _warn_approximation(isotope::String, channel::Symbol, reason::String)
    key = "w_tensor_approx:$isotope:$channel:$reason"
    message = "Using approximated W-tensor cross terms for isotope '$isotope', channel '$channel': $reason"
    RuntimeLogs.warn_once!(key, message; context=(isotope=isotope, channel=channel, reason=reason))
end

function _pm_channel_tensor(isotope::String, prefix::String, q2_fm2::Real)
    plus = _eval_response(isotope, Symbol("$prefix.plus"), q2_fm2)
    minus = _eval_response(isotope, Symbol("$prefix.minus"), q2_fm2)
    pp = plus - minus
    nn = plus + minus

    pn_direct = _maybe_eval_response(isotope, Symbol("$prefix.pn"), q2_fm2)
    np_direct = _maybe_eval_response(isotope, Symbol("$prefix.np"), q2_fm2)
    if !isnothing(pn_direct) && !isnothing(np_direct)
        return (pp=pp, pn=pn_direct, np=np_direct, nn=nn, source=:direct_mixed)
    end

    _warn_approximation(isotope, Symbol(prefix), "mixed pn/np not available; geometric-mean approximation used")
    pn = _approximate_cross(pp, nn)
    np = pn
    return (pp=pp, pn=pn, np=np, nn=nn, source=:pm_with_approx_mixed)
end

function _single_nucleon_channel_tensor(isotope::String, prefix::String, L::Int, q2_fm2::Real)
    p = _eval_response(isotope, Symbol("$prefix.p.L$L"), q2_fm2)
    n = _eval_response(isotope, Symbol("$prefix.n.L$L"), q2_fm2)
    _warn_approximation(isotope, Symbol("$(prefix)L$L"), "constructed bilinears from single-nucleon responses")
    return (pp=p * p, pn=p * n, np=n * p, nn=n * n, source=:single_nucleon_reconstruction)
end

"""
    w_tensors_at_q2(isotope::String, q2_fm2::Real) -> NamedTuple

Return base nuclear W tensors (independent of WIMP couplings) for the six supported channels.
Each channel contains `(pp, pn, np, nn)` nucleon-index bilinears.
"""
function w_tensors_at_q2(isotope::String, q2_fm2::Real)
    _validate_q2_fm2(q2_fm2, isotope)
    RuntimeLogs.log_activity!("Building base W tensors"; context=(isotope=isotope, q2_fm2=q2_fm2))
    channels = Pair{Symbol,NamedTuple}[]
    for channel in _CHANNELS
        tensor = channel.response_pm ?
            _pm_channel_tensor(isotope, channel.response_prefix, q2_fm2) :
            _single_nucleon_channel_tensor(isotope, channel.response_prefix, channel.L, q2_fm2)
        _validate_tensor_finite(tensor, isotope, channel.name, q2_fm2)
        push!(channels, channel.name => tensor)
    end
    return NamedTuple(channels)
end

end # module WIMPNuclearTensors
