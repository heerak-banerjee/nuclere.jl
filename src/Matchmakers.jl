"""
    Matchmakers.jl

Standard MatchMaker instances representing physical constraint equations.

A MatchMaker connects parameters across different parameterizations via rules.

**Instances:**
- `WeakChargeSM` — sin²θ_W → (Qwp, Qwn)
- `WeakChargeDirect` — (CVu, CVd) → (Qwp, Qwn)
- `AxialChargeSM()` — Hadronic elements → (gA_p, gA_n)
- `AxialChargeDirect()` — Quark couplings + hadronic elements → (gA_p, gA_n)
- `ScalarChargeDirect()` — Scalar Wilson coefficients → momentum-dependent charges
- `TensorChargeDirect()` — Tensor Wilson coefficients → (gT_p, gT_n)

Construct axial matchmakers after selecting the registry path. Each constructor
reads the current table once. Evaluating the resulting rules needs no file access.
"""

module Matchmakers

using ..Nuclere: MatchMaker, WeakChargeMatching, AxialMatching, ScalarMatching, TensorMatching, NuclearResponseParameterization
using ..DataRegistry: get_hadronic_data
using ..Assembly: merge_bibliographies

export WeakChargeMatcher,
       AxialChargeMatcher,
       WeakChargeSM,
       WeakChargeDirect,
       AxialChargeSM,
       AxialChargeDirect,
       ScalarChargeDirect,
       TensorChargeDirect,
       NuclearResponseParam0,
       NuclearResponseParamY,
       NuclearResponseParam2Y

# ============================================================================
# Weak Charge: SM Weak Mixing Angle → Nucleon Weak Charges
# ============================================================================

const WeakChargeMatcher = WeakChargeMatching
const AxialChargeMatcher = AxialMatching

_names(name::Symbol) = (name,)
_names(names::Tuple) = names

"""Replace targets with source nominals and errors, leaving unrelated inputs intact."""
function _reset_params(mm::MatchMaker, params::NamedTuple, errors::NamedTuple)
    sources, targets = _names(mm.source), _names(mm.target)
    all(k -> haskey(params, k), targets) ||
        throw(ArgumentError("Unknown matching target in $targets"))
    all(k -> haskey(mm.params, k), sources) ||
        throw(ArgumentError("Missing nominal for matching sources $sources"))
    remaining = Base.structdiff(params, NamedTuple{targets})
    any(k -> haskey(remaining, k), sources) &&
        throw(ArgumentError("Matching source conflicts with an existing parameter"))
    source_errors = NamedTuple{sources}(map(k -> get(mm.errors, k, nothing), sources))
    return merge(remaining, NamedTuple{sources}(mm.params)),
           merge(Base.structdiff(errors, NamedTuple{targets}), source_errors)
end

"""Bind source inputs once per draw, evaluating momentum-dependent rules pointwise."""
function _match(mm::MatchMaker, params::NamedTuple)
    source = NamedTuple{_names(mm.source)}(params)
    if applicable(mm.rules, source)
        matched = mm.rules(source)
        return _ -> matched
    end
    return q2 -> mm.rules(q2, source)
end

_vector_couplings(s) = (CVu = -(1 - 8/3 * s), CVd = 1 - 4/3 * s)
_weak_charges(cv) = (Qwp = 2 * cv.CVu + cv.CVd, Qwn = cv.CVu + 2 * cv.CVd)

const WeakChargeSM = WeakChargeMatching(
    (:sin2theta_W,),
    sw2 -> _weak_charges(_vector_couplings(sw2.sin2theta_W)),
    (:Qwp, :Qwn),
    (sin2theta_W = 0.2223,),
    (sin2theta_W = 0.0005,),
    ""
)

# ============================================================================
# Weak Charge: Quark Couplings → Nucleon Weak Charges
# ============================================================================

const WeakChargeDirect = WeakChargeMatching(
    (:CVu, :CVd),
    _weak_charges,
    (:Qwp, :Qwn),
    _vector_couplings(WeakChargeSM.params.sin2theta_W),
    NamedTuple(),
    ""
)

# ============================================================================
# Axial Charge: Hadronic Elements → Nucleon Axial Charges (3 DOF via isospin)
# ============================================================================

const _AXIAL_TAGS = (Delta_u_p="axial.quark.u", Delta_d_p="axial.quark.d", Delta_s_p="axial.quark.s")
const _TENSOR_TAGS = (Tu_p="tensor.proton.u.1", Td_p="tensor.proton.d.1", Ts="tensor.strange.1")
const _FRACTION_TAGS = (fu_p="scalar.proton.u", fd_p="scalar.proton.d",
                        fu_n="scalar.neutron.u", fd_n="scalar.neutron.d", fs="scalar.strange")

function _axial_inputs()
    data = get_hadronic_data([values(_AXIAL_TAGS)..., "axial.sm.u", "axial.sm.d", "axial.sm.s"])
    proton = NamedTuple{keys(_AXIAL_TAGS)}(Tuple(data[1:3]))
    couplings = NamedTuple{(:CAu, :CAd, :CAs)}(Tuple(d.params.value for d in data[4:6]))
    params = map(d -> d.params.value, proton)
    errors = map(d -> get(d.errors, :error, nothing), proton)
    bib = join(merge_bibliographies([d.bib for d in data]), "\n")
    return params, errors, bib, data, couplings
end

function _axial_sm(c, p)
    return (
        gA_p = c.CAu * p.Delta_u_p + c.CAd * p.Delta_d_p + c.CAs * p.Delta_s_p,
        gA_n = c.CAu * p.Delta_d_p + c.CAd * p.Delta_u_p + c.CAs * p.Delta_s_p
    )
end

"""Construct an axial matchmaker using the current proton matrix elements."""
function AxialChargeSM()
    params, errors, bib, _, couplings = _axial_inputs()
    rules(p) = _axial_sm(couplings, p)
    return AxialChargeMatcher(keys(params), rules, (:gA_p, :gA_n), params, errors, bib)
end

# ============================================================================
# Axial Charge: Quark Couplings + Hadronic Elements → Nucleon Axial Charges
# ============================================================================

"""Construct a quark-coupling matchmaker with neutron inputs derived by isospin."""
function AxialChargeDirect()
    proton, errors, bib, _, couplings = _axial_inputs()
    rules(input) = _axial_sm(input, merge(proton, input))
    params = merge(couplings, proton)
    return AxialChargeMatcher(keys(params), rules, (:gA_p, :gA_n), params, errors, bib)
end

"""Match tensor Wilson coefficients to leading nucleon charges at zero momentum."""
function TensorChargeDirect()
    data = get_hadronic_data(collect(values(_TENSOR_TAGS)))
    entries = NamedTuple{keys(_TENSOR_TAGS)}(Tuple(data))
    wilson = (CTu=0.0, CTd=0.0, CTs=0.0)
    params = merge(wilson, map(d -> d.params.value, entries))
    errors = merge(map(_ -> nothing, wilson), map(d -> get(d.errors, :error, nothing), entries))
    function rules(inputs)
        (; CTu, CTd, CTs, Tu_p, Td_p, Ts) = merge(params, inputs)
        return (gT_p=CTu*Tu_p + CTd*Td_p + CTs*Ts,
                gT_n=CTu*Td_p + CTd*Tu_p + CTs*Ts)
    end
    bib = join(merge_bibliographies([d.bib for d in data]), "\n")
    return TensorMatching(keys(params), rules, (:gT_p, :gT_n), params, errors, bib, data)
end

function _nucleon_inputs(tags; derived=String[])
    paths = merge((mp="masses.nucleon.proton", mn="masses.nucleon.neutron",
                   hbarc="constants.hbarc"), tags)
    data = get_hadronic_data([values(paths)..., derived...])
    entries = NamedTuple{keys(paths)}(Tuple(data[1:length(paths)]))
    mN = (entries.mp.params.value + entries.mn.params.value) / 2
    fields = NamedTuple{keys(tags)}(entries)
    params = merge((; mN), map(d -> d.params.value, fields))
    errors = (; (k => d.errors.error for (k,d) in pairs(fields)
                 if !isnothing(get(d.errors, :error, nothing)))...)
    mp_err, mn_err = map(d -> get(d.errors, :error, nothing), (entries.mp, entries.mn))
    if !isnothing(mp_err) || !isnothing(mn_err)
        errors = merge((mN=hypot(something(mp_err, 0), something(mn_err, 0))/2,), errors)
    end
    return (; data, params, errors, hbarc=entries.hbarc.params.value)
end

const _SCALAR_TAGS = (; _FRACTION_TAGS..., xi_ud="scalar.xi_ud", sigma_dot="sigma.dot",
    sigma_s_dot="sigma.dot_strange")
const _PION_TAGS = (charged="masses.pion.charged", neutral="masses.pion.neutral")

_heavy_fraction(u, d, s) = (2/27) * (1 - u - d - s)

function _scalar_charges(q2, p, hbarc, two_body)
    (; CSu, CSd, CSs, CSg_prime, mN) = p
    t = -q2 * hbarc^2
    light = ((1 - p.xi_ud)*CSu + (1 + p.xi_ud)*CSd) / 2
    slope = light*p.sigma_dot + CSs*p.sigma_s_dot
    charge(u, d) = mN * (CSu*u + CSd*d + CSs*p.fs -
                          12π*_heavy_fraction(u, d, p.fs)*CSg_prime) + t*slope
    nucleons = (fp=charge(p.fu_p, p.fd_p), fn=charge(p.fu_n, p.fd_n))
    two_body || return nucleons
    gluon = (8π/9)*CSg_prime
    fpi = p.mPi * (light + gluon)
    return merge(nucleons, (; fpi, fpi_theta=-p.mPi*gluon))
end

"""
    ScalarChargeDirect(; include_two_body=true)

Map `CSu`, `CSd`, `CSs` and the heavy-quark-subtracted `CSg_prime` to
effective nucleon and pion charges at scalar q² in fm⁻². Masses are in GeV.
"""
function ScalarChargeDirect(; include_two_body::Bool=true)
    tags = include_two_body ? merge(_SCALAR_TAGS, _PION_TAGS) : _SCALAR_TAGS
    (; data, params, errors, hbarc) = _nucleon_inputs(tags; derived=["derived.scalar.heavy"])
    if include_two_body
        masses = NamedTuple{(:charged, :neutral)}
        mPi = (2 * params.charged + params.neutral) / 3
        params = merge(Base.structdiff(params, masses), (; mPi))
        if haskey(errors, :charged) && haskey(errors, :neutral)
            errors = merge(errors, (mPi=hypot(2 * errors.charged, errors.neutral)/3,))
        end
        errors = Base.structdiff(errors, masses)
    end
    wilson = (CSu=0.0, CSd=0.0, CSs=0.0, CSg_prime=0.0)
    params = merge(wilson, params)
    errors = merge(map(_ -> nothing, wilson), errors)
    targets = include_two_body ? (:fp, :fn, :fpi, :fpi_theta) : (:fp, :fn)
    rules(q2, inputs) = _scalar_charges(q2, merge(params, inputs), hbarc, include_two_body)
    bib = join(merge_bibliographies([d.bib for d in data]), "\n")
    return ScalarMatching(keys(params), rules, targets, params, errors, bib, data)
end

# ============================================================================
# Nuclear Response Parameterizations (no target, source only)
# ============================================================================

"""
    _evaluate_param0(q2::Real, coeffs::NamedTuple) -> Function

Evaluate param0 parameterization: F(u) = exp(-u/2) * Σ c_i u^i, with u = q²b²/2.

Returns a closure that takes params and returns evaluation function.
The closure structure matches the usage pattern in NuclearResponse.

**Parameters:**
- q2: momentum transfer squared (fm⁻²)
- coeffs: NamedTuple of polynomial coefficients (term_0, term_1, ...) and b (harmonic oscillator length in fm)

**Returns:** Function(params::NamedTuple) -> response_value
"""
function _evaluate_param0(q2::Real, coeffs::NamedTuple)
    # Closure captures q2 and coeffs
    return function(params::NamedTuple = NamedTuple())
        # Merge input params with defaults from data
        effective = merge(coeffs, params)
        
        # Extract b value (harmonic oscillator length in fm)
        b_val = get(effective, :b, nothing)
        if b_val === nothing
            error("Harmonic oscillator length 'b' not found in parameters")
        end
        
        # Compute u = q² b² / 2
        u = q2 * b_val * b_val / 2
        
        # Evaluate polynomial: Σ c_i u^i
        response = zero(u)  # Type-generic for AD compatibility
        for (name, coeff) in pairs(effective)
            name_str = String(name)
            if startswith(name_str, "term_")
                try
                    power = parse(Int, name_str[6:end])
                    response = response + coeff * (u ^ power)
                catch
                    # Not a polynomial term, skip
                end
            end
        end
        
        # Apply damping: exp(-u/2)
        return exp(-u / 2) * response
    end
end

"""
    _evaluate_param_y(q2::Real, coeffs::NamedTuple) -> Function

Evaluate param_y parameterization: F(y) = exp(-y) * Σ c_i y^i, with y = q²b²/4.

**Parameters:**
- q2: momentum transfer squared (fm⁻²)
- coeffs: NamedTuple of polynomial coefficients (term_0, term_1, ...) and b

**Returns:** Function(params::NamedTuple) -> response_value
"""
function _evaluate_param_y(q2::Real, coeffs::NamedTuple)
    return function(params::NamedTuple = NamedTuple())
        effective = merge(coeffs, params)
        
        b_val = get(effective, :b, nothing)
        if b_val === nothing
            error("Harmonic oscillator length 'b' not found in parameters")
        end
        
        y = q2 * b_val * b_val / 4
        
        response = zero(y)
        for (name, coeff) in pairs(effective)
            name_str = String(name)
            if startswith(name_str, "term_")
                try
                    power = parse(Int, name_str[6:end])
                    response = response + coeff * (y ^ power)
                catch
                    # Not a polynomial term, skip
                end
            end
        end
        
        return exp(-y) * response
    end
end

"""
    _evaluate_param_2y(q2::Real, coeffs::NamedTuple) -> Function

Evaluate param_2y parameterization: F(2y) = exp(-2y) * Σ c_i y^i, with y = q²b²/4.

**Parameters:**
- q2: momentum transfer squared (fm⁻²)
- coeffs: NamedTuple of polynomial coefficients (term_0, term_1, ...) and b

**Returns:** Function(params::NamedTuple) -> response_value
"""
function _evaluate_param_2y(q2::Real, coeffs::NamedTuple)
    return function(params::NamedTuple = NamedTuple())
        effective = merge(coeffs, params)
        
        b_val = get(effective, :b, nothing)
        if b_val === nothing
            error("Harmonic oscillator length 'b' not found in parameters")
        end
        
        y = q2 * b_val * b_val / 4
        
        response = zero(y)
        for (name, coeff) in pairs(effective)
            name_str = String(name)
            if startswith(name_str, "term_")
                try
                    power = parse(Int, name_str[6:end])
                    response = response + coeff * (y ^ power)
                catch
                    # Not a polynomial term, skip
                end
            end
        end
        
        return exp(-2 * y) * response
    end
end

"""
    NuclearResponseParam0

Nuclear response parameterization: F(u) = exp(-u/2) * Σ c_i u^i, with u = q²b²/2.

**Source:** (:coefficients,) — polynomial coefficients from data
**Target:** nothing — no parameter transformation (parameterization method only)
**Rules:** Returns evaluable function(q2) -> (params) -> response_value
"""
const NuclearResponseParam0 = NuclearResponseParameterization(
    (:coefficients,),
    function(coeffs::NamedTuple)
        # Rules function: takes coefficients, returns dispatcher
        # q2 -> (params) -> response_value
        return q2 -> _evaluate_param0(q2, coeffs)
    end,
    nothing,  # target
    (method = :param0,),  # metadata
    (method = nothing,),  # errors
    ""
)

"""
    NuclearResponseParamY

Nuclear response with y-parameterization: F(y) = exp(-y) * Σ c_i y^i, with y = q²b²/4.

**Source:** (:coefficients,) — polynomial coefficients
**Target:** nothing
**Rules:** Returns evaluable function(q2) -> (params) -> response_value
"""
const NuclearResponseParamY = NuclearResponseParameterization(
    (:coefficients,),
    function(coeffs::NamedTuple)
        return q2 -> _evaluate_param_y(q2, coeffs)
    end,
    nothing,
    (method = :param_y,),
    (method = nothing,),
    ""
)

"""
    NuclearResponseParam2Y

Nuclear response with 2y-parameterization: F(2y) = exp(-2y) * Σ c_i y^i, with y = q²b²/4.

**Source:** (:coefficients,) — polynomial coefficients
**Target:** nothing
**Rules:** Returns evaluable function(q2) -> (params) -> response_value
"""
const NuclearResponseParam2Y = NuclearResponseParameterization(
    (:coefficients,),
    function(coeffs::NamedTuple)
        return q2 -> _evaluate_param_2y(q2, coeffs)
    end,
    nothing,
    (method = :param_2y,),
    (method = nothing,),
    ""
)

end  # module Matchmakers
