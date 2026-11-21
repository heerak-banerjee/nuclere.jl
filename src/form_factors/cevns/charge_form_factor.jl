"""
    charge_form_factor.jl

Nuclear charge form factor F_ch(q²) for nuclere.jl.

Implements the expression you provided:

    Fch(q²) = 1/Z * [ (1 + <r_E^2>_p * t/6) F_M^p(q²)
                      + (<r_E^2>_n * t/6)   F_M^n(q²)
                      - (1 + 2 κ_p) * t/(4 m_N^2) * F_{Φ''}^p(q²)
                      -                t/(4 m_N^2) * F_{Φ''}^n(q²) ]

with t = -q² (paper convention).

Conventions / data mapping:
  * `nuclear_data.toml` stores `M` and `PhiPrimePrime` in the isospin ± basis.
  * We convert to proton/neutron basis using Eq. (44):
      F^p = (F^+ + F^-)/2,
      F^n = (F^+ - F^-)/2.

Registry keys used:
  * Nuclear responses: `Symbol("M.plus")`, `Symbol("M.minus")`,
    `Symbol("PhiPrimePrime.plus")`, `Symbol("PhiPrimePrime.minus")`.
  * Hadronic inputs from hadronic_data.toml:
      radii.proton/neutron  -> <r_E^2>_{p,n}
      magnetic_moments.proton -> κ_p
      masses.nucleon.{proton,neutron} -> m_N (averaged), converted to fm⁻¹.

BAT.jl forward-model notes:
  * Use the overload that passes hadronic inputs explicitly if you want them as
    nuisance parameters with priors derived from the TOML `err` fields.
  * This module does not rely on global mutable override state.

Units (all dimensionful inputs/outputs):
  * `q2` : fm⁻² (NOT GeV²; convert via `q2_fm = (q_GeV * 5.0677)^2`)
  * `mN` : fm⁻¹
  * `r2Ep`, `r2En` : fm²
  * `κp` : dimensionless
"""

module ChargeFormFactor

using ..NuclearResponses
using ..DataRegistryStore
using ..FormFactorInputs

export charge_form_factor,
       charge_inputs

# ============================================================
# Internal helpers
# ============================================================

const _GEV_TO_FM_INV = 5.067730716156395  # 1 GeV = 5.0677... fm^{-1}

_resp(sym::AbstractString) = Symbol(sym)

function _nominal_response(isotope::String, response::Symbol, q2)
    dataset = DataRegistryStore.get_response_raw(isotope, response)
    b = DataRegistryStore.get_isotope_raw(isotope).b
    model = NuclearResponses.configure(; dataset=dataset, b=b)
    return model.response(q2)(model.params)
end

"""Convert isospin ± responses to proton/neutron basis."""
_pn_from_pm(Fplus, Fminus) = (0.5 .* (Fplus .+ Fminus), 0.5 .* (Fplus .- Fminus))

function _had_coeff_err(path::Symbol...; index::Int = 1)
    term = DataRegistryStore.get_term_raw(path...; index=index)
    coeff = term.coeff
    err = haskey(term, :err) ? term.err : nothing
    return coeff, err
end

function _mN_fm_inv()
    mp, _ = _had_coeff_err(:masses, :nucleon, :proton)
    mn, _ = _had_coeff_err(:masses, :nucleon, :neutron)
    mN_GeV = 0.5 * (mp + mn)
    return mN_GeV * _GEV_TO_FM_INV
end

# ============================================================
# Public: hadronic inputs (+ errors)
# ============================================================

"""
    charge_inputs(; with_errors=false)

Return hadronic inputs used by `charge_form_factor`.

If `with_errors=true`, each entry is `(value, err)` where `err` is taken from
`hadronic_data.toml` if present.

Units/conventions:
  * `mN` is returned in fm⁻¹.
  * radii are in fm².
  * κ values are dimensionless.
"""
function charge_inputs(; with_errors::Bool = false)

    r2Ep, er2Ep = _had_coeff_err(:radii, :proton)
    r2En, er2En = _had_coeff_err(:radii, :neutron)

    κp, eκp = _had_coeff_err(:magnetic_moments, :proton)

    mN = _mN_fm_inv()

    if with_errors
        return (
            mN  = (value = mN,  err = nothing),
            r2Ep = (value = r2Ep, err = er2Ep),
            r2En = (value = r2En, err = er2En),
            κp  = (value = κp,  err = eκp)
        )
    end

    return (mN=mN, r2Ep=r2Ep, r2En=r2En, κp=κp)
end

# ============================================================
# Core implementation
# ============================================================

"""Internal pure core for Fch(q²) with explicit hadronic inputs."""
function _charge_form_factor_core(
    isotope::String,
    q2;
    mN = _mN_fm_inv(),
    r2Ep = charge_inputs().r2Ep,
    r2En = charge_inputs().r2En,
    κp = charge_inputs().κp,
    response = symbol -> _nominal_response(isotope, symbol, q2),
    iso = DataRegistryStore.get_isotope_raw(isotope)
)
    Z = iso.Z

    Z == 0 && error("Charge form factor undefined for Z = 0 (isotope '$isotope').")

    # Responses from TOML (isospin +/-), then convert to p/n via Eq. (44)
    FM_plus  = response(_resp("M.plus"))
    FM_minus = response(_resp("M.minus"))
    FMp, FMn = _pn_from_pm(FM_plus, FM_minus)

    FPhi_plus  = response(_resp("PhiPrimePrime.plus"))
    FPhi_minus = response(_resp("PhiPrimePrime.minus"))
    FPhip, FPhin = _pn_from_pm(FPhi_plus, FPhi_minus)

    t = -q2

    # Expression as provided by user
    num =
        (1 .+ r2Ep .* t ./ 6) .* FMp .+
        (r2En .* t ./ 6) .* FMn .-
        ((1 .+ 2κp) .* t ./ (4mN^2)) .* FPhip .-
        (t ./ (4mN^2)) .* FPhin

    return num ./ Z
end

function configure(isotope::String)
    hadronic = FormFactorInputs.inputs(charge_inputs(; with_errors=true))
    nuclear = FormFactorInputs.responses(isotope, Symbol.(
        ("M.plus", "M.minus", "PhiPrimePrime.plus", "PhiPrimePrime.minus")))
    iso = DataRegistryStore.get_isotope_raw(isotope)
    return (
        params=merge(hadronic.params, nuclear.params),
        priors=merge(hadronic.priors, nuclear.priors),
        response=q2 -> params -> _charge_form_factor_core(
            isotope, q2; mN=params.mN, r2Ep=params.r2Ep, r2En=params.r2En,
            κp=params.κp, response=nuclear.response(q2)(params), iso=iso),
    )
end

"""
    charge_form_factor(isotope, q2; mN, r2Ep, r2En, κp)

Compute the nuclear charge form factor Fch(q²). Hadronic inputs default to the
loaded `hadronic_data.toml` values, and can be overridden explicitly (e.g. as
BAT.jl nuisance parameters).

Arguments:
  * `isotope::String`
  * `q2` :: Real or AbstractArray (fm⁻²)

Returns the same shape as `q2`.
"""
function charge_form_factor(
    isotope::String,
    q2;
    mN::Real = _mN_fm_inv(),
    r2Ep::Real = charge_inputs().r2Ep,
    r2En::Real = charge_inputs().r2En,
    κp::Real = charge_inputs().κp,
)
    return _charge_form_factor_core(isotope, q2; mN=mN, r2Ep=r2Ep, r2En=r2En, κp=κp)
end

end # module ChargeFormFactor
