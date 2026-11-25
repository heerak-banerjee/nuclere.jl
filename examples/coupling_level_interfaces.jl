"""
    coupling_level_interfaces.jl

Example: method-style interfaces for response functions/matrices at different
coupling levels.

- CEvNS response functions from quark-level and nucleon-level couplings
- WIMP NREFT response matrix from nucleon-level couplings
"""

include("../src/Nuclere.jl")
using .Nuclere

println(repeat("=", 72))
println("Coupling-level interfaces example")
println(repeat("=", 72))

isotope = "133Cs"
q2_gev2 = 1.0
q2_fm2 = q2_gev2 * (5.067730716156395^2)

cevns = Nuclere.configure(CEvNSFormFactorLayer(); isotope=isotope)

println("\nCEvNS methods configured for isotope = $isotope at q² = $q2_gev2 GeV²")

# Weak form factor: quark-level input -> matching -> nucleon-level weak charges
weak_quark_params = merge(cevns.params.weak_form_factor_from_quark, (CVu=0.5, CVd=-0.3))
FW_from_quark = cevns.weak_form_factor_from_quark(q2_fm2)(weak_quark_params)

# Weak form factor: direct nucleon-level input
weak_nucleon_params = merge(cevns.params.weak_form_factor_from_nucleon, (Qwp=0.7, Qwn=-0.1))
FW_from_nucleon = cevns.weak_form_factor_from_nucleon(q2_fm2)(weak_nucleon_params)

println("\nWeak form factor:")
println("  quark-level couplings   -> F_W = $FW_from_quark")
println("  nucleon-level couplings -> F_W = $FW_from_nucleon")

# Axial form factor: quark-level input -> matching -> nucleon-level axial couplings
axial_quark_params = merge(cevns.params.axial_form_factor_from_quark, (CAu=1.0, CAd=1.0, CAs=0.0))
FA_from_quark = cevns.axial_form_factor_from_quark(q2_fm2)(axial_quark_params)

# Axial form factor: direct nucleon-level input
axial_nucleon_params = merge(cevns.params.axial_form_factor_from_nucleon, (gAp=0.4, gAn=-0.2))
FA_from_nucleon = cevns.axial_form_factor_from_nucleon(q2_fm2)(axial_nucleon_params)

println("\nAxial form factor:")
println("  quark-level couplings   -> F_A = $FA_from_quark")
println("  nucleon-level couplings -> F_A = $FA_from_nucleon")

# Expose matching-only methods as well
weak_charges = cevns.weak_nucleon_charges_from_quark((CVu=0.5, CVd=-0.3))
axial_couplings = cevns.axial_nucleon_couplings_from_quark((CAu=1.0, CAd=1.0, CAs=0.0))

println("\nMatched nucleon-level couplings from quark-level input:")
println("  weak charges: Qwp=$(weak_charges.Qwp), Qwn=$(weak_charges.Qwn)")
println("  axial couplings: gAp=$(axial_couplings.gAp), gAn=$(axial_couplings.gAn)")

# WIMP response matrix (nucleon-level couplings)
wimp = WIMPNREFTFormFactors.configure(isotope=isotope)
wimp_couplings = (
    c1_p=1.0, c1_n=1.0,
    c3_p=0.5, c3_n=0.5,
    c4_p=0.2, c4_n=0.2,
    c5_p=0.1, c5_n=0.1,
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

W = wimp.response_matrices(q2_fm2)(wimp_couplings)

println("\nWIMP NREFT response matrix (nucleon-level couplings):")
println("  matrix size = $(size(W))")
println("  W[1,1] = $(W[1,1])")
println("  W[2,2] = $(W[2,2])")

println("\nDone.")
