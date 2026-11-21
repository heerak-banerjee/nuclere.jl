"""
    axial_form_factor.jl

Axial nuclear form factor / spin response combination for nuclere.jl.

Implements the expression:

    F_A(q²) = (8π)/(2J + 1) * [ (gA0)^2 * S^T_00(q²)
                               + gA0*gA1 * S^T_01(q²)
                               + (gA1)^2 * S^T_11(q²) ]

where J is the nuclear spin, and we *only* evaluate the transverse spin
structure functions S^T_ij, built from the `SigmaPrime` nuclear responses.

Data / symbol mapping:
  * Transverse spin responses are taken from `nuclear_data.toml` entries
    `SigmaPrime.p.L*` and `SigmaPrime.n.L*`.
  * These are combined into isoscalar/isovector amplitudes:
      F0_L = (F_p,L + F_n,L)/2
      F1_L = (F_p,L - F_n,L)/2
  * We then form (purely transverse) structure functions:
      S^T_00 = Σ_L (F0_L)^2
      S^T_11 = Σ_L (F1_L)^2
      S^T_01 = 2 Σ_L (F0_L * F1_L)

Optional δ0(q²):
  This implementation can include the -q²<r_A^2>/6 term (default), while ignoring δ_a(q²).

Couplings:
  * Quark-level axial couplings are read from a `QuarkRegistry` block (CAu,CAd,CAs).
  * Hadronic axial charges are read from `hadronic_data.toml` as
    `axial.quark.{u,d,s}` and treated as proton charges Δq^p.
  * Neutron charges are taken by isospin symmetry: Δu^n = Δd^p, Δd^n = Δu^p, Δs^n = Δs^p.
  * Nucleon-level axial couplings:
      gA^p = Σ_q C_A^q * Δq^p
      gA^n = Σ_q C_A^q * Δq^n
    and then
      gA0 = (gA^p + gA^n)/2,
      gA1 = (gA^p - gA^n)/2.

BAT.jl forward-model notes:
  * Use the pure overloads that accept explicit (CAu,CAd,CAs) and/or explicit
    hadronic Δq inputs to make them nuisance parameters with priors.
  * No global mutable state is used.

Units (all dimensionful inputs/outputs):
  * `q2` : fm⁻² (NOT GeV²; convert via `q2_fm = (q_GeV * 5.0677)^2`)
  * `CAu`, `CAd`, `CAs`, `Δu_p`, `Δd_p`, `Δs_p`, `gAp`, `gAn`, `gA0`, `gA1` : dimensionless
"""

module AxialFormFactor

using ..NuclearResponses
using ..DataRegistryStore
using ..FormFactorInputs

export axial_form_factor_quark,
       axial_form_factor_nucleon,
       axial_nucleon_couplings,
       axial_isospin_couplings,
       axial_quark_charges,
       transverse_spin_structure_functions,
       ST00_T,
       ST01_T,
       ST11_T

# ============================================================
# Internal helpers
# ============================================================

function _had_coeff_err(path::Symbol...; index::Int = 1)
    term = DataRegistryStore.get_term_raw(path...; index=index)
    coeff = term.coeff
    err = haskey(term, :err) ? term.err : nothing
    return coeff, err
end

_resp(sym::AbstractString) = Symbol(sym)

function _nominal_response(isotope::String, response::Symbol, q2)
    dataset = DataRegistryStore.get_response_raw(isotope, response)
    b = DataRegistryStore.get_isotope_raw(isotope).b
    model = NuclearResponses.configure(; dataset=dataset, b=b)
    return model.response(q2)(model.params)
end

function _sigma_prime_responses(isotope::String)
    # Find all SigmaPrime response symbols available.
    # Expected forms: Symbol("SigmaPrime.p.L1"), Symbol("SigmaPrime.n.L1"), ...
    resps = DataRegistryStore.list_responses(isotope)
    sp = String[]
    sn = String[]

    for r in resps
        s = String(r)
        if startswith(s, "SigmaPrime.p.L")
            push!(sp, s)
        elseif startswith(s, "SigmaPrime.n.L")
            push!(sn, s)
        end
    end

    # Only keep multipoles present for both p and n.
    Lp = Set(replace.(sp, "SigmaPrime.p." => ""))
    Ln = Set(replace.(sn, "SigmaPrime.n." => ""))
    common = sort!(collect(intersect(Lp, Ln)))

    return [(_resp("SigmaPrime.p.$L"), _resp("SigmaPrime.n.$L")) for L in common]
end

# ============================================================
# Hadronic axial inputs
# ============================================================

"""
    axial_quark_charges(; with_errors=false)

Return the hadronic axial charges Δq^p from `hadronic_data.toml`.

If `with_errors=true`, returns `(value, err)` for each.

The neutron charges are obtained by isospin symmetry in the coupling helper.
"""
function axial_quark_charges(; with_errors::Bool = false)
    Δu, eΔu = _had_coeff_err(:axial, :quark, :u)
    Δd, eΔd = _had_coeff_err(:axial, :quark, :d)
    Δs, eΔs = _had_coeff_err(:axial, :quark, :s)

    if with_errors
        return (
            Δu_p = (value = Δu, err = eΔu),
            Δd_p = (value = Δd, err = eΔd),
            Δs_p = (value = Δs, err = eΔs)
        )
    end

    return (Δu_p = Δu, Δd_p = Δd, Δs_p = Δs)
end

"""
    axial_nucleon_couplings(; CAu, CAd, CAs, Δu_p, Δd_p, Δs_p) -> (gAp, gAn)

Compute nucleon-level axial couplings from quark-level axial couplings and
hadronic axial charges (proton Δq^p).

Neutron charges are set via isospin symmetry:
  Δu^n = Δd^p, Δd^n = Δu^p, Δs^n = Δs^p.
"""
function axial_nucleon_couplings(; CAu, CAd, CAs, Δu_p, Δd_p, Δs_p)
    gAp = CAu * Δu_p + CAd * Δd_p + CAs * Δs_p
    gAn = CAu * Δd_p + CAd * Δu_p + CAs * Δs_p
    return (gAp = gAp, gAn = gAn)
end

"""
    axial_isospin_couplings(; gAp, gAn) -> (gA0, gA1)

Convert nucleon p/n couplings to isoscalar/isovector:
  gA0 = (gAp + gAn)/2
  gA1 = (gAp - gAn)/2
"""
axial_isospin_couplings(; gAp, gAn) = (gA0 = 0.5*(gAp + gAn), gA1 = 0.5*(gAp - gAn))

# ============================================================
# Transverse spin structure functions S^T_ij(q²)
# ============================================================

function _delta0(q2; include_delta::Bool)
    include_delta || return zero(q2)
    r2A, _ = _had_coeff_err(:axial, :radius)
    return -q2 .* r2A ./ 6
end

"""
    transverse_spin_structure_functions(isotope, q2; include_delta=true)

Compute the transverse spin structure functions (S^T_00, S^T_01, S^T_11)
from `SigmaPrime` nuclear responses.

If `include_delta=true`, applies (1 + δ0(q²)) to the isovector amplitude F1_L,
with δ0(q²) = -q² <r_A^2>/6 (δ_a ignored as requested).
"""
function transverse_spin_structure_functions(isotope::String, q2;
    include_delta::Bool = true,
    r2A = include_delta ? _had_coeff_err(:axial, :radius)[1] : nothing,
    pairs = _sigma_prime_responses(isotope),
    response = symbol -> _nominal_response(isotope, symbol, q2),
)

    isempty(pairs) && error("No SigmaPrime.(p/n).L* responses found for isotope '$isotope'.")

    δ0 = include_delta ? -q2 .* r2A ./ 6 : zero(q2)

    ST00 = zero(q2)
    ST01 = zero(q2)
    ST11 = zero(q2)

    for (sp, sn) in pairs
        Fp = response(sp)
        Fn = response(sn)

        F0 = 0.5 .* (Fp .+ Fn)
        F1 = 0.5 .* (Fp .- Fn)

        F1eff = (1 .+ δ0) .* F1

        # non-mutating accumulation: works for scalar or array q2, and AD-safe
        ST00 = ST00 .+ F0 .^ 2
        ST11 = ST11 .+ F1eff .^ 2
        ST01 = ST01 .+ 2 .* (F0 .* F1eff)
    end

    return (ST00 = ST00, ST01 = ST01, ST11 = ST11)
end

ST00_T(isotope::String, q2; include_delta::Bool = true) =
    transverse_spin_structure_functions(isotope, q2; include_delta=include_delta).ST00

ST01_T(isotope::String, q2; include_delta::Bool = true) =
    transverse_spin_structure_functions(isotope, q2; include_delta=include_delta).ST01

ST11_T(isotope::String, q2; include_delta::Bool = true) =
    transverse_spin_structure_functions(isotope, q2; include_delta=include_delta).ST11

# ============================================================
# Axial form factor
# ============================================================

function _axial_form_factor_core(isotope::String, q2, gA0::Real, gA1::Real;
    include_delta::Bool = true, J=DataRegistryStore.get_isotope_raw(isotope).J, kwargs...)
    ST = transverse_spin_structure_functions(isotope, q2; include_delta=include_delta, kwargs...)
    pref = 8π / (2J + 1)
    return pref .* ( (gA0^2) .* ST.ST00 .+ (gA0 * gA1) .* ST.ST01 .+ (gA1^2) .* ST.ST11 )
end

function configure(isotope::String; include_delta::Bool=true)
    pairs = _sigma_prime_responses(isotope)
    J = DataRegistryStore.get_isotope_raw(isotope).J
    nuclear = FormFactorInputs.responses(isotope, [symbol for pair in pairs for symbol in pair])
    radius = if include_delta
        value, err = _had_coeff_err(:axial, :radius)
        FormFactorInputs.inputs((r2A=(value=value, err=err),))
    else
        (params=NamedTuple(), priors=NamedTuple())
    end
    return (
        params=merge(radius.params, nuclear.params),
        priors=merge(radius.priors, nuclear.priors),
        response=q2 -> (params, gAp, gAn) -> begin
            gI = axial_isospin_couplings(; gAp=gAp, gAn=gAn)
            _axial_form_factor_core(isotope, q2, gI.gA0, gI.gA1;
                include_delta=include_delta, J=J, r2A=include_delta ? params.r2A : nothing,
                pairs=pairs, response=nuclear.response(q2)(params))
        end,
    )
end

"""
    axial_form_factor_quark(isotope, q2; CAu, CAd, CAs, Δu_p, Δd_p, Δs_p, include_delta=true)

Compute F_A(q²) from quark-level axial couplings (CAu,CAd,CAs) and hadronic
proton axial charges (Δu_p,Δd_p,Δs_p).
"""
function axial_form_factor_quark(
    isotope::String,
    q2;
    CAu::Real,
    CAd::Real,
    CAs::Real,
    Δu_p::Real,
    Δd_p::Real,
    Δs_p::Real,
    include_delta::Bool = true,
)
    gN = axial_nucleon_couplings(; CAu=CAu, CAd=CAd, CAs=CAs, Δu_p=Δu_p, Δd_p=Δd_p, Δs_p=Δs_p)
    gI = axial_isospin_couplings(; gAp=gN.gAp, gAn=gN.gAn)
    return _axial_form_factor_core(isotope, q2, gI.gA0, gI.gA1; include_delta=include_delta)
end

"""
    axial_form_factor_nucleon(isotope, q2; gAp, gAn, include_delta=true)

Compute F_A(q²) directly from nucleon-level axial couplings (gAp,gAn).
"""
function axial_form_factor_nucleon(isotope::String, q2; gAp::Real, gAn::Real, include_delta::Bool = true)
    gI = axial_isospin_couplings(; gAp=gAp, gAn=gAn)
    return _axial_form_factor_core(isotope, q2, gI.gA0, gI.gA1; include_delta=include_delta)
end

end # module AxialFormFactor
