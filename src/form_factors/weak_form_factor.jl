"""
    weak_form_factor.jl

Weak nuclear form factor F_W(q^2) for nuclere.jl.

Implements Eq. (52) of:
  Phys. Rev. D 102, 074018 (2020)

Depends on:
  * NuclearData
  * NuclearResponse
  * HadronicData
  * QuarkCouplings

Contains NO numerical tables.
"""

module WeakFormFactor

using ..NuclearData
using ..NuclearResponse
using ..HadronicData
using ..QuarkCouplings

export weak_form_factor,
       weak_charges,
       impose_weak_charges!,
       clear_weak_charges!
# ============================================================
# Optional weak-charge overrides (per block)
# ============================================================

const _WEAK_CHARGE_OVERRIDE = Dict{Symbol,Tuple{Float64,Float64}}()

"""
    impose_weak_charges!(block; Qwp, Qwn)

Explicitly override proton and neutron weak charges
for a given coupling block.

This bypasses quark-level couplings.
"""
function impose_weak_charges!(
    block::Symbol;
    Qwp::Real,
    Qwn::Real
)
    _WEAK_CHARGE_OVERRIDE[block] = (Float64(Qwp), Float64(Qwn))
end


"""
    clear_weak_charges!(block)

Remove weak-charge override for a block.
"""
function clear_weak_charges!(block::Symbol)
    pop!(_WEAK_CHARGE_OVERRIDE, block, nothing)
end

"""
    weak_charges(block::Symbol)

Return (Qwp, Qwn).

Uses imposed weak charges if present,
otherwise derives them from quark couplings.
"""
function weak_charges(block::Symbol)

    if haskey(_WEAK_CHARGE_OVERRIDE, block)
        return _WEAK_CHARGE_OVERRIDE[block]
    end

    CVu = get_coupling(block, :CVu)
    CVd = get_coupling(block, :CVd)

    Qwp = 2CVu + CVd
    Qwn = CVu + 2CVd

    return Qwp, Qwn
end

"""
    weak_form_factor(isotope, q2; block = :SM_Weak)

Compute the weak nuclear form factor F_W(q^2).

Arguments:
  * isotope :: String
  * q2      :: Real or AbstractArray (fm^{-2})

Keyword:
  * block   :: Symbol
      Coupling block (default: :SM_Weak)

Returns:
  * same shape as q2
"""
function weak_form_factor(
    isotope::String,
    q2;
    block::Symbol = :SM_Weak
)

    # -----------------------------
    # Nuclear bookkeeping
    # -----------------------------
    iso = get_isotope(isotope)
    Z   = iso[:Z]
    N   = iso[:A] - Z

    Qwp, Qwn = weak_charges(block)
    Qw = Z*Qwp + N*Qwn

    # -----------------------------
    # Base nuclear responses
    # -----------------------------
    FMp   = nuclear_response(isotope, :FMp,   q2)
    FMn   = nuclear_response(isotope, :FMn,   q2)
    FPhip = nuclear_response(isotope, :FPhip, q2)
    FPhin = nuclear_response(isotope, :FPhin, q2)

    # -----------------------------
    # Hadronic inputs
    # -----------------------------
    mN  = get_constant(:mN)
    fmG = get_constant(:fm_to_GeV)

    r2Ep = get_radius(:r2Ep)
    r2En = get_radius(:r2En)
    r2Es = get_radius(:r2Es)

    κp = get_magnetic_moment(:kappa_p)
    κn = get_magnetic_moment(:kappa_n)
    κs = get_magnetic_moment(:kappa_s)

    t = -q2   # paper convention

    # -----------------------------
    # Eq. (52): charge-radius terms
    # -----------------------------
    term_p =
        Qwp .* (1 .+ r2Ep .* t ./ 6 .+ t ./ (8mN^2*fmG^2)) .* FMp .+
        Qwn .* (r2En .+ r2Es) .* t ./ 6 .* FMp

    term_n =
        Qwn .* (1 .+ (r2Ep + r2Es) .* t ./ 6 .+ t ./ (8mN^2*fmG^2)) .* FMn .+
        Qwp .* r2En .* t ./ 6 .* FMn

    # -----------------------------
    # Spin–orbit terms
    # -----------------------------
    so_p =
        -((Qwp*(1 + 2κp) + 2Qwn*(κn + κs))
          .* t ./ (4mN^2*fmG^2)) .* FPhip

    so_n =
        -((Qwn*(1 + 2κp + 2κs) + 2Qwp*κn)
          .* t ./ (4mN^2*fmG^2)) .* FPhin

    return (term_p .+ term_n .+ so_p .+ so_n) ./ Qw
end

end # module WeakFormFactor
