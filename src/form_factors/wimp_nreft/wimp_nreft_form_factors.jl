module WIMPNREFTFormFactors

using Base: @kwdef
using LinearAlgebra

import ..Nuclere
using ..DataRegistryStore
using ..RuntimeLogs
using ..WIMPNuclearTensors

export WIMPNREFTFormFactorModel,
       configure,
       get_params,
       get_priors,
       get_assets,
       get_response_matrices,
       response_matrix_from_couplings,
       response_matrix_from_couplings_vector,
       response_matrix_flat,
       response_matrix_elements,
       couplings_to_vector,
       vector_to_couplings,
       matrix_norm,
       r_tensors_from_couplings,
       v_transverse_squared

@kwdef struct WIMPNREFTFormFactorModel <: Nuclere.WIMP_NREFT
    params::NamedTuple
    priors::NamedTuple
    assets::NamedTuple
    response_matrices::Function
end

const _NUCLEAR_DATA_PATH = joinpath(@__DIR__, "..", "..", "data", "nuclear_data.toml")
const _SUPPORTED_COUPLING_ORDER = (
    :c1_p, :c1_n, :c3_p, :c3_n, :c4_p, :c4_n, :c5_p, :c5_n,
    :c6_p, :c6_n, :c7_p, :c7_n, :c8_p, :c8_n, :c9_p, :c9_n,
    :c10_p, :c10_n, :c11_p, :c11_n, :c12_p, :c12_n, :c13_p, :c13_n,
    :c14_p, :c14_n, :c15_p, :c15_n
)
const _ACTIVE_RESPONSE_COUPLINGS = (:c1_p, :c1_n, :c3_p, :c3_n, :c4_p, :c4_n, :c5_p, :c5_n, :c6_p, :c6_n, :c7_p, :c7_n)
const _UNSUPPORTED_RESPONSE_COUPLINGS = setdiff(_SUPPORTED_COUPLING_ORDER, _ACTIVE_RESPONSE_COUPLINGS)
const _OPERATOR_KEYS = (:c1, :c3, :c4, :c5, :c6, :c7)
const _CHANNEL_KEYS = (:M, :PhiPrimePrime, :SigmaPrimeL1, :SigmaPrimeL3, :SigmaPrimePrimeL1, :SigmaPrimePrimeL3)

function _fail_with_runtime_log(message::String; context::NamedTuple=NamedTuple())
    RuntimeLogs.log_runtime!(:error, message; context=context)
    throw(DomainError(context, message))
end

function _validate_q2_fm2(q2_fm2::Real; context::NamedTuple=NamedTuple())
    isfinite(q2_fm2) || _fail_with_runtime_log(
        "Unphysical momentum transfer q2_fm2: value must be finite.";
        context=merge(context, (q2_fm2=q2_fm2,))
    )
    q2_fm2 >= 0 || _fail_with_runtime_log(
        "Unphysical momentum transfer q2_fm2: value must be non-negative.";
        context=merge(context, (q2_fm2=q2_fm2,))
    )
    return nothing
end

function _validate_coupling_values(couplings::NamedTuple)
    for key in _SUPPORTED_COUPLING_ORDER
        value = getfield(couplings, key)
        isfinite(value) || _fail_with_runtime_log(
            "Invalid WIMP coupling value: coefficient must be finite.";
            context=(coefficient=key, value=value)
        )
    end
    return nothing
end

function _validate_matrix_finite(W::AbstractMatrix, isotope::String, q2_fm2::Real)
    all(isfinite, W) || _fail_with_runtime_log(
        "Non-finite value encountered in WIMP response matrix.";
        context=(isotope=isotope, q2_fm2=q2_fm2)
    )
    return nothing
end

function _ensure_nuclear_loaded(isotope::String)
    try
        DataRegistryStore.get_isotope_raw(isotope)
    catch
        DataRegistryStore.load(:nuclear, _NUCLEAR_DATA_PATH)
        DataRegistryStore.get_isotope_raw(isotope)
    end
    return nothing
end

function get_assets(; isotope::String, nuclear_data_path::String=_NUCLEAR_DATA_PATH)
    DataRegistryStore.load(:nuclear, nuclear_data_path)
    return (; isotope, nuclear_data_path)
end

function get_params()
    return (
        c1_p=0.0, c1_n=0.0,
        c3_p=0.0, c3_n=0.0,
        c4_p=0.0, c4_n=0.0,
        c5_p=0.0, c5_n=0.0,
        c6_p=0.0, c6_n=0.0,
        c7_p=0.0, c7_n=0.0,
        c8_p=0.0, c8_n=0.0,
        c9_p=0.0, c9_n=0.0,
        c10_p=0.0, c10_n=0.0,
        c11_p=0.0, c11_n=0.0,
        c12_p=0.0, c12_n=0.0,
        c13_p=0.0, c13_n=0.0,
        c14_p=0.0, c14_n=0.0,
        c15_p=0.0, c15_n=0.0,
    )
end

function get_priors()
    return (
        c1_p=nothing, c1_n=nothing,
        c3_p=nothing, c3_n=nothing,
        c4_p=nothing, c4_n=nothing,
        c5_p=nothing, c5_n=nothing,
        c6_p=nothing, c6_n=nothing,
        c7_p=nothing, c7_n=nothing,
        c8_p=nothing, c8_n=nothing,
        c9_p=nothing, c9_n=nothing,
        c10_p=nothing, c10_n=nothing,
        c11_p=nothing, c11_n=nothing,
        c12_p=nothing, c12_n=nothing,
        c13_p=nothing, c13_n=nothing,
        c14_p=nothing, c14_n=nothing,
        c15_p=nothing, c15_n=nothing,
    )
end

function configure(; isotope::String, kwargs...)
    assets = get_assets(; isotope=isotope, kwargs...)
    return WIMPNREFTFormFactorModel(
        params=get_params(),
        priors=get_priors(),
        assets=assets,
        response_matrices=get_response_matrices(assets),
    )
end

function get_response_matrices(assets::NamedTuple)
    isotope = assets.isotope
    return function (q2_fm2::Real)
        return function (couplings)
            return response_matrix_from_couplings(isotope, q2_fm2, couplings)
        end
    end
end

function _normalize_couplings(couplings)::NamedTuple
    if couplings isa NamedTuple
        return merge(get_params(), couplings)
    elseif couplings isa AbstractVector
        length(couplings) == length(_SUPPORTED_COUPLING_ORDER) ||
            error("Expected coupling vector of length $(length(_SUPPORTED_COUPLING_ORDER)); got $(length(couplings)).")
        return vector_to_couplings(couplings)
    else
        error("Unsupported couplings input of type $(typeof(couplings)); expected NamedTuple or AbstractVector.")
    end
end

function _validate_supported_couplings(couplings::NamedTuple)
    unsupported_nonzero = Symbol[]
    for key in _UNSUPPORTED_RESPONSE_COUPLINGS
        get(couplings, key, 0) == 0 || push!(unsupported_nonzero, key)
    end
    isempty(unsupported_nonzero) || error(
        "Unsupported nonzero WIMP couplings for response matrix construction: $(join(string.(unsupported_nonzero), ", ")). Only c1-c7 are currently supported."
    )
    return nothing
end

"""
    v_transverse_squared(v_rel::Real, q2_gev2::Real, reduced_mass_gev::Real) -> Real

Return `v_perp^2 = v_rel^2 - q^2/(4 μ^2)` with strict physical-domain checks.
Throws when inputs are non-finite, masses are non-positive, or the resulting transverse velocity squared is negative.
"""
function v_transverse_squared(v_rel::Real, q2_gev2::Real, reduced_mass_gev::Real)
    isfinite(v_rel) || _fail_with_runtime_log("Invalid relative velocity: v_rel must be finite."; context=(v_rel=v_rel,))
    v_rel >= 0 || _fail_with_runtime_log("Invalid relative velocity: v_rel must be non-negative."; context=(v_rel=v_rel,))
    isfinite(q2_gev2) || _fail_with_runtime_log("Invalid q2_gev2: value must be finite."; context=(q2_gev2=q2_gev2,))
    q2_gev2 >= 0 || _fail_with_runtime_log("Invalid q2_gev2: value must be non-negative."; context=(q2_gev2=q2_gev2,))
    isfinite(reduced_mass_gev) || _fail_with_runtime_log(
        "Invalid reduced mass: value must be finite.";
        context=(reduced_mass_gev=reduced_mass_gev,)
    )
    reduced_mass_gev > 0 || _fail_with_runtime_log(
        "Invalid reduced mass: value must be positive.";
        context=(reduced_mass_gev=reduced_mass_gev,)
    )

    v_perp_sq = v_rel^2 - q2_gev2 / (4 * reduced_mass_gev^2)
    v_perp_sq >= 0 || _fail_with_runtime_log(
        "Unphysical kinematics: v_transverse^2 is negative.";
        context=(v_rel=v_rel, q2_gev2=q2_gev2, reduced_mass_gev=reduced_mass_gev, v_transverse_squared=v_perp_sq)
    )
    return v_perp_sq
end

function r_tensors_from_couplings(couplings)
    c = _normalize_couplings(couplings)
    _validate_coupling_values(c)
    _validate_supported_couplings(c)
    entries = Pair{Symbol,NamedTuple}[]
    for op in _OPERATOR_KEYS
        cp = getfield(c, Symbol("$(op)_p"))
        cn = getfield(c, Symbol("$(op)_n"))
        push!(entries, op => (pp=cp * cp, pn=cp * cn, np=cn * cp, nn=cn * cn))
    end
    RuntimeLogs.log_activity!("Built R tensors from couplings"; context=(operators=_OPERATOR_KEYS,))
    return NamedTuple(entries)
end

function _convolve_r_w(r::NamedTuple, w::NamedTuple)
    return r.pp * w.pp + r.pn * w.pn + r.np * w.np + r.nn * w.nn
end

function _promote_channel_type(R::NamedTuple, W::NamedTuple)
    return typeof(R.pp + R.pn + R.np + R.nn + W.pp + W.pn + W.np + W.nn)
end

function response_matrix_from_couplings(isotope::String, q2_fm2::Real, couplings)
    _ensure_nuclear_loaded(isotope)
    _validate_q2_fm2(q2_fm2; context=(isotope=isotope,))
    c = _normalize_couplings(couplings)
    _validate_coupling_values(c)
    _validate_supported_couplings(c)

    W_tensors = WIMPNuclearTensors.w_tensors_at_q2(isotope, q2_fm2)
    R_tensors = r_tensors_from_couplings(c)

    T = _promote_channel_type(getfield(R_tensors, :c1), getfield(W_tensors, :M))
    F = zeros(T, 6, 6)

    F[1, 1] = _convolve_r_w(getfield(R_tensors, :c1), getfield(W_tensors, :M))
    F[2, 2] = _convolve_r_w(getfield(R_tensors, :c3), getfield(W_tensors, :PhiPrimePrime))
    F[3, 3] = _convolve_r_w(getfield(R_tensors, :c4), getfield(W_tensors, :SigmaPrimeL1))
    F[4, 4] = _convolve_r_w(getfield(R_tensors, :c5), getfield(W_tensors, :SigmaPrimeL3))
    F[5, 5] = _convolve_r_w(getfield(R_tensors, :c6), getfield(W_tensors, :SigmaPrimePrimeL1))
    F[6, 6] = _convolve_r_w(getfield(R_tensors, :c7), getfield(W_tensors, :SigmaPrimePrimeL3))

    _validate_matrix_finite(F, isotope, q2_fm2)
    RuntimeLogs.log_runtime!(:info, "Computed WIMP response matrix"; context=(isotope=isotope, q2_fm2=q2_fm2))
    return F
end

function response_matrix_from_couplings_vector(isotope::String, q2_fm2_vec::AbstractVector, couplings)
    nq = length(q2_fm2_vec)
    nq > 0 || error("q2_fm2_vec must contain at least one value.")
    for q2_fm2 in q2_fm2_vec
        _validate_q2_fm2(q2_fm2; context=(isotope=isotope,))
    end
    W_first = response_matrix_from_couplings(isotope, q2_fm2_vec[1], couplings)
    T = eltype(W_first)
    W_stack = zeros(T, 6, 6, nq)
    W_stack[:, :, 1] = W_first
    for i in 2:nq
        W_stack[:, :, i] = response_matrix_from_couplings(isotope, q2_fm2_vec[i], couplings)
    end
    return W_stack
end

function response_matrix_flat(isotope::String, q2_fm2::Real, couplings_vec::AbstractVector)
    return vec(response_matrix_from_couplings(isotope, q2_fm2, couplings_vec))
end

function response_matrix_elements(isotope::String, q2_fm2::Real, couplings_vec::AbstractVector)
    W_matrix = reshape(response_matrix_flat(isotope, q2_fm2, couplings_vec), 6, 6)
    return diag(W_matrix)
end

function couplings_to_vector(couplings::NamedTuple)
    return [get(couplings, key, 0.0) for key in _SUPPORTED_COUPLING_ORDER]
end

function vector_to_couplings(c_vec::AbstractVector)::NamedTuple
    length(c_vec) == length(_SUPPORTED_COUPLING_ORDER) ||
        error("Expected coupling vector of length $(length(_SUPPORTED_COUPLING_ORDER)); got $(length(c_vec)).")
    return NamedTuple{_SUPPORTED_COUPLING_ORDER}(Tuple(c_vec))
end

function matrix_norm(W::AbstractMatrix; p=2)
    if p == 1
        return sum(abs.(W))
    elseif p == 2
        return sqrt(sum(abs2, W))
    elseif p == Inf
        return maximum(abs.(W))
    end
    throw(ArgumentError("Unsupported norm type p=$p"))
end

end # module WIMPNREFTFormFactors
