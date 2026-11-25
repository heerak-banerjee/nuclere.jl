"""
    weak_form_factor.jl

Weak nuclear form factor F_W(q²) for nuclere.jl.

Two public implementations, mirroring `axial_form_factor.jl`:
  * `weak_form_factor_quark`   — takes quark-level couplings (CVu, CVd).
  * `weak_form_factor_nucleon` — takes nucleon-level weak charges (Qwp, Qwn) directly.

Both delegate to a shared, pure core that fetches hadronic inputs and nuclear
responses per call (no cached "assets" state).

Units (all dimensionful inputs/outputs):
  * `q2_fm2` : fm⁻² (NOT GeV²; convert via `q2_fm = (q_GeV * 5.0677)^2`)
  * `mN` : fm⁻¹
  * `r2Ep`, `r2En`, `r2Es` : fm²
  * `κp`, `κn`, `κs`, `CVu`, `CVd`, `Qwp`, `Qwn` : dimensionless
"""

module WeakFormFactor

using ..NuclearResponses
using ..DataRegistryStore
using ..FormFactorInputs

const _GEV_TO_FM_INV = 5.067730716156395

function _had_coeff_err(path::Symbol...; index::Int = 1)
    term = DataRegistryStore.get_term_raw(path...; index=index)
    coeff = term.coeff
    err = haskey(term, :err) ? term.err : nothing
    return coeff, err
end

_resp(sym::AbstractString) = Symbol(sym)
_pn_from_pm(Fplus, Fminus) = (0.5 .* (Fplus .+ Fminus), 0.5 .* (Fplus .- Fminus))

function _nominal_response(isotope::String, response::Symbol, q2_fm2)
    dataset = DataRegistryStore.get_response_raw(isotope, response)
    b = DataRegistryStore.get_isotope_raw(isotope).b
    model = NuclearResponses.configure(; dataset=dataset, b=b)
    return model.response(q2_fm2)(model.params)
end

function _mN_fm_inv()
    mp, _ = _had_coeff_err(:masses, :nucleon, :proton)
    mn, _ = _had_coeff_err(:masses, :nucleon, :neutron)
    return 0.5 * (mp + mn) * _GEV_TO_FM_INV
end

"""
    hadronic_inputs(; with_errors=false)

Hadronic inputs needed by the weak form factor: `mN` (fm⁻¹), the p/n/strange
electric radii (fm²), and the p/n/strange magnetic moments.
"""
function hadronic_inputs(; with_errors::Bool = false)
    r2Ep, er2Ep = _had_coeff_err(:radii, :proton)
    r2En, er2En = _had_coeff_err(:radii, :neutron)
    r2Es, er2Es = _had_coeff_err(:radii, :strange)
    κp, eκp = _had_coeff_err(:magnetic_moments, :proton)
    κn, eκn = _had_coeff_err(:magnetic_moments, :neutron)
    κs, eκs = _had_coeff_err(:magnetic_moments, :strange)
    mN = _mN_fm_inv()

    if with_errors
        return (
            mN = (value = mN, err = nothing),
            r2Ep = (value = r2Ep, err = er2Ep),
            r2En = (value = r2En, err = er2En),
            r2Es = (value = r2Es, err = er2Es),
            κp = (value = κp, err = eκp),
            κn = (value = κn, err = eκn),
            κs = (value = κs, err = eκs),
        )
    end

    return (mN = mN, r2Ep = r2Ep, r2En = r2En, r2Es = r2Es, κp = κp, κn = κn, κs = κs)
end

"""
    weak_nucleon_charges(; CVu, CVd) -> (Qwp, Qwn)

Convert quark-level vector couplings to nucleon-level weak charges.
"""
weak_nucleon_charges(; CVu, CVd) = (2CVu + CVd, CVu + 2CVd)
weak_charges(args...; kwargs...) = weak_nucleon_charges(args...; kwargs...)

function _weak_form_factor_core(
    isotope::String,
    q2_fm2,
    Qwp::Real,
    Qwn::Real;
    mN::Real,
    r2Ep::Real,
    r2En::Real,
    r2Es::Real,
    κp::Real,
    κn::Real,
    κs::Real,
    response = symbol -> _nominal_response(isotope, symbol, q2_fm2),
    iso = DataRegistryStore.get_isotope_raw(isotope),
)
    Z = iso.Z
    N = iso.A - Z
    Qw = Z * Qwp + N * Qwn

    FMp, FMn = _pn_from_pm(
        response(_resp("M.plus")),
        response(_resp("M.minus")),
    )
    FPhip, FPhin = _pn_from_pm(
        response(_resp("PhiPrimePrime.plus")),
        response(_resp("PhiPrimePrime.minus")),
    )

    t = -q2_fm2

    term_p =
        (Qwp .* (1 .+ r2Ep .* t ./ 6 .+ t ./ (8mN^2)) .+
         Qwn .* (r2En .+ r2Es) .* t ./ 6) .* FMp

    term_n =
        (Qwn .* (1 .+ (r2Ep .+ r2Es) .* t ./ 6 .+ t ./ (8mN^2)) .+
         Qwp .* r2En .* t ./ 6) .* FMn

    so_p = -((Qwp .* (1 .+ 2κp) .+ 2Qwn .* (κn .+ κs)) .* t ./ (4mN^2)) .* FPhip
    so_n = -((Qwn .* (1 .+ 2κp .+ 2κs) .+ 2Qwp .* κn) .* t ./ (4mN^2)) .* FPhin

    return (term_p .+ term_n .+ so_p .+ so_n) ./ Qw
end

function configure(isotope::String)
    hadronic = FormFactorInputs.inputs(hadronic_inputs(; with_errors=true))
    nuclear = FormFactorInputs.responses(isotope, Symbol.(
        ("M.plus", "M.minus", "PhiPrimePrime.plus", "PhiPrimePrime.minus")))
    iso = DataRegistryStore.get_isotope_raw(isotope)
    return (
        params=merge(hadronic.params, nuclear.params),
        priors=merge(hadronic.priors, nuclear.priors),
        response=q2_fm2 -> (params, Qwp, Qwn) -> _weak_form_factor_core(
            isotope, q2_fm2, Qwp, Qwn;
            mN=params.mN, r2Ep=params.r2Ep, r2En=params.r2En, r2Es=params.r2Es,
            κp=params.κp, κn=params.κn, κs=params.κs,
            response=nuclear.response(q2_fm2)(params), iso=iso),
    )
end

"""
    weak_form_factor_quark(isotope, q2_fm2; CVu, CVd, mN, r2Ep, r2En, r2Es, κp, κn, κs)

Compute F_W(q²) from quark-level vector couplings (CVu,CVd).
"""
function weak_form_factor_quark(
    isotope::String,
    q2_fm2;
    CVu::Real,
    CVd::Real,
    mN::Real = hadronic_inputs().mN,
    r2Ep::Real = hadronic_inputs().r2Ep,
    r2En::Real = hadronic_inputs().r2En,
    r2Es::Real = hadronic_inputs().r2Es,
    κp::Real = hadronic_inputs().κp,
    κn::Real = hadronic_inputs().κn,
    κs::Real = hadronic_inputs().κs,
)
    Qwp, Qwn = weak_nucleon_charges(; CVu=CVu, CVd=CVd)
    return _weak_form_factor_core(isotope, q2_fm2, Qwp, Qwn; mN=mN, r2Ep=r2Ep, r2En=r2En, r2Es=r2Es, κp=κp, κn=κn, κs=κs)
end

"""
    weak_form_factor_nucleon(isotope, q2_fm2; Qwp, Qwn, mN, r2Ep, r2En, r2Es, κp, κn, κs)

Compute F_W(q²) directly from nucleon-level weak charges (Qwp,Qwn).
"""
function weak_form_factor_nucleon(
    isotope::String,
    q2_fm2;
    Qwp::Real,
    Qwn::Real,
    mN::Real = hadronic_inputs().mN,
    r2Ep::Real = hadronic_inputs().r2Ep,
    r2En::Real = hadronic_inputs().r2En,
    r2Es::Real = hadronic_inputs().r2Es,
    κp::Real = hadronic_inputs().κp,
    κn::Real = hadronic_inputs().κn,
    κs::Real = hadronic_inputs().κs,
)
    return _weak_form_factor_core(isotope, q2_fm2, Qwp, Qwn; mN=mN, r2Ep=r2Ep, r2En=r2En, r2Es=r2Es, κp=κp, κn=κn, κs=κs)
end

end # module WeakFormFactor
