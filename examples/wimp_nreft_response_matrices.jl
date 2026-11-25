"""
    wimp_nreft_response_matrices.jl

Example: Computing WIMP NREFT response matrices from nucleon-level couplings.

CRITICAL: Each NREFT operator has SEPARATE coupling constants for protons and neutrons!
This allows isospin-violating interactions (e.g., coupling only to neutrons).

This example demonstrates how to:
1. Configure the WIMP NREFT module for a target nucleus
2. Compute nuclear response matrices W from separate proton/neutron WIMP coupling coefficients
3. Examine isoscalar, isovector, and mixed couplings
4. Study the momentum (q²) dependence of the responses
"""

include("../src/Nuclere.jl")
using Printf, LinearAlgebra
const GEV2_TO_FM2_INV = 5.067730716156395^2

# Step 1: Load nuclear data
println(repeat("=", 70))
println("WIMP NREFT Response Matrix Example (Proton/Neutron-Separated)")
println(repeat("=", 70))

Nuclere.DataRegistryStore.load(:nuclear, joinpath(@__DIR__, "../src/data/nuclear_data.toml"))
println("\n✓ Nuclear data loaded from nuclere.jl")

# Step 2: Configure for a specific nucleus
isotope = "133Cs"
model = Nuclere.WIMPNREFTFormFactors.configure(isotope=isotope)
println("✓ Configured for $isotope (55 protons, 78 neutrons)")

# Step 3: Access model components
println("\nModel structure:")
println("  • Params: 28 coupling coefficients (c_i^p and c_i^n for i=1,3-15)")
println("  • Priors: 28 prior specifications")
println("  • Assets: Loaded nuclear data for $isotope")

# Step 4: Define WIMP coupling strengths
# CRITICAL: Each operator has SEPARATE proton and neutron couplings!
println("\n" * repeat("=", 70))
println("Example 1: Isoscalar Coupling (c_p = c_n)")
println("Same coupling to protons and neutrons")
println(repeat("=", 70))

isoscalar_couplings = (
    c1_p=1.0, c1_n=1.0,        # O1: spin-independent (monopole)
    c3_p=0.5, c3_n=0.5,        # O3: momentum-dependent SI (dipole)
    c4_p=0.2, c4_n=0.2,        # O4: spin-dependent, transverse
    c5_p=0.1, c5_n=0.1,        # O5: spin-dependent, mixed
    c6_p=0.0, c6_n=0.0,        # O6: quadrupole + q²
    c7_p=0.0, c7_n=0.0,        # O7: ∇²σ, transverse
    c8_p=0.0, c8_n=0.0,        # O8: ∇²σ, transverse alt
    c9_p=0.0, c9_n=0.0,        # O9: v⊥·∇, velocity-dependent
    c10_p=0.0, c10_n=0.0,      # O10: tensor
    c11_p=0.0, c11_n=0.0,      # O11: tensor alt
    c12_p=0.0, c12_n=0.0,      # O12: axial
    c13_p=0.0, c13_n=0.0,      # O13: anapole/flux
    c14_p=0.0, c14_n=0.0,      # O14: contact
    c15_p=0.0, c15_n=0.0,      # O15: contact alt
)

println("\nIsoscalar coupling strengths (c_p = c_n):")
for key in [:c1_p, :c3_p, :c4_p, :c5_p]
    p_val = getfield(isoscalar_couplings, key)
    if p_val != 0.0
        println("  • $key = $p_val")
    end
end

# Compute and display response matrix
q2_test = 0.04  # momentum transfer squared [GeV²]
q2_test_fm2 = q2_test * GEV2_TO_FM2_INV
compute_W = model.response_matrices
W_iso = compute_W(q2_test_fm2)(isoscalar_couplings)

println("\nResponse Matrix at q² = $q2_test GeV² (isoscalar)")
println("Matrix rows/cols correspond to:")
println("  1 = M      (monopole/spin-independent)")
println("  2 = Φ''    (dipole/momentum-dependent)")
println("  3 = Σ'_L1  (spin dipole)")
println("  4 = Σ'_L3  (spin octupole)")
println("  5 = Σ''_L1 (longitudinal spin dipole)")
println("  6 = Σ''_L3 (longitudinal spin octupole)")

println("\nNonzero isoscalar matrix elements:")
for i in 1:6, j in 1:6
    val = W_iso[i, j]
    if abs(val) > 1e-10
        @printf("  W[%d,%d] = % 9.4f\n", i, j, val)
    end
end

# Step 5: Isovector coupling example
println("\n" * repeat("=", 70))
println("Example 2: Isovector Coupling (c_p = -c_n)")
println("Opposite couplings to protons and neutrons")
println(repeat("=", 70))

isovector_couplings = (
    c1_p=1.0, c1_n=-1.0,       # Proton-neutron asymmetry
    c3_p=0.5, c3_n=-0.5,
    c4_p=0.2, c4_n=-0.2,
    c5_p=0.1, c5_n=-0.1,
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

W_iso_v = compute_W(q2_test_fm2)(isovector_couplings)

println("\nMonopole response (W[1,1]):")
println("  Isoscalar (c_p=c_n): ", W_iso[1,1])
println("  Isovector (c_p=-c_n): ", W_iso_v[1,1])
println("  Difference: ", W_iso[1,1] - W_iso_v[1,1], " (reflects proton/neutron asymmetry)")

# Step 6: Neutron-only coupling (isospin-violating)
println("\n" * repeat("=", 70))
println("Example 3: Neutron-Only Coupling (c_p = 0, c_n ≠ 0)")
println("Couple WIMP only to neutrons (isospin-violating scenario)")
println(repeat("=", 70))

neutron_only_couplings = (
    c1_p=0.0, c1_n=1.0,        # Only neutrons
    c3_p=0.0, c3_n=0.5,
    c4_p=0.0, c4_n=0.2,
    c5_p=0.0, c5_n=0.1,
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

W_n_only = compute_W(q2_test_fm2)(neutron_only_couplings)

println("\nMonopole response (W[1,1]):")
println("  Isoscalar (c_p=c_n): ", W_iso[1,1])
println("  Neutron-only: ", W_n_only[1,1])
println("  Pure proton contribution: ", W_iso[1,1] - W_n_only[1,1])

# Step 7: Examine q² dependence
println("\n" * repeat("=", 70))
println("Momentum Dependence: Diagonal Elements vs q²")
println(repeat("=", 70))

q2_values = [0.004, 0.02, 0.04, 0.08, 0.2, 0.4]
println("\n  q² (GeV²)   W[1,1] (M)    W[2,2] (Φ'')   W[3,3] (Σ'_L1)")
println("  " * repeat("─", 50))

for q2 in q2_values
    W_q2 = compute_W(q2 * GEV2_TO_FM2_INV)(isoscalar_couplings)
    @printf("     %6.2f      % 9.4f      % 9.4f      % 9.4f\n", 
            q2, W_q2[1,1], W_q2[2,2], W_q2[3,3])
end

# Step 8: Cross-nucleus comparison
println("\n" * repeat("=", 70))
println("Cross-Nucleus Comparison (Different Z, N)")
println(repeat("=", 70))

test_isotopes = ["19F", "133Cs"]
q2_compare = 0.04

println("\nIsoscalar response matrix norm at q² = $q2_compare GeV²:")
println("  Isotope    Z   N   |W| (isoscalar)   |W| (isovector)")
println("  " * repeat("─", 50))

for iso in test_isotopes
    iso_data = Nuclere.DataRegistryStore.get_isotope_raw(iso)
    model_iso = Nuclere.WIMPNREFTFormFactors.configure(isotope=iso)
    W_iso_tmp = model_iso.response_matrices(q2_compare * GEV2_TO_FM2_INV)(isoscalar_couplings)
    W_isov_tmp = model_iso.response_matrices(q2_compare * GEV2_TO_FM2_INV)(isovector_couplings)
    Z = iso_data.Z
    N = iso_data.A - Z
    @printf("  %8s  %2d  %2d    % 8.3f      % 8.3f\n", 
            iso, Z, N, norm(W_iso_tmp), norm(W_isov_tmp))
end

println("\n" * repeat("=", 70))
println("Summary")
println(repeat("=", 70))
println("""
Key takeaways:
1. Each NREFT operator O_i has separate proton (c_i^p) and neutron (c_i^n) couplings
2. Isoscalar (c_p = c_n) couples equally to protons and neutrons
3. Isovector (c_p = -c_n) couples asymmetrically, exploiting Z/N differences
4. Neutron-only coupling (c_p=0, c_n≠0) is an isospin-violating scenario
5. Nuclear responses vary with q² (especially momentum-dependent operators)
6. Different isotopes have different response magnitudes due to Z/N ratios

Response matrices can now be used in:
  • WIMP-nucleus cross-section calculations
  • Event rate predictions for direct detection experiments
  • Mapping between high-energy UV and low-energy EFT couplings
  • Isospin-violating interaction scenarios
""")
println(repeat("=", 70))

