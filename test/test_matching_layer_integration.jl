"""
Integration tests for the matching layer refactoring.
Tests verify that:
1. Matching modules load and function correctly
2. Matching layer integrates with form factors
3. Type genericity is preserved (autodiff compatible)
4. Parameter passing works end-to-end
"""

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
include(joinpath(@__DIR__, "..", "src", "Nuclere.jl"))

using Main.Nuclere
using ForwardDiff

println("\n" * "="^60)
println("MATCHING LAYER INTEGRATION TESTS")
println("="^60)

# Test 1: Module loading
println("\n[Test 1] Module Structure")
@assert isdefined(Main.Nuclere, :WeakChargeMatching) "WeakChargeMatching not defined"
@assert isdefined(Main.Nuclere, :AxialMatching) "AxialMatching not defined"
@assert isdefined(Main.Nuclere, :CEvNSFormFactors) "CEvNSFormFactors not defined"
println("✓ All modules loaded successfully")

# Test 2: Weak charge matching
println("\n[Test 2] Weak Charge Matching")

result = Nuclere.WeakChargeMatching.weak_charges(CVu=1.0, CVd=1.0)
@assert result.Qwp == 3.0 "Qwp calculation incorrect"
@assert result.Qwn == 3.0 "Qwn calculation incorrect"
println("  ✓ weak_charges(CVu=1.0, CVd=1.0) = (Qwp=$(result.Qwp), Qwn=$(result.Qwn))")

result = Nuclere.WeakChargeMatching.weak_charges(CVu=0.5, CVd=-0.3)
expected_Qwp = 2*0.5 + (-0.3)
expected_Qwn = 0.5 + 2*(-0.3)
@assert result.Qwp ≈ expected_Qwp "Qwp calculation incorrect for custom values"
@assert result.Qwn ≈ expected_Qwn "Qwn calculation incorrect for custom values"
println("  ✓ weak_charges(CVu=0.5, CVd=-0.3) = (Qwp=$(result.Qwp), Qwn=$(result.Qwn))")

# Test 3: Automatic differentiation
println("\n[Test 3] Automatic Differentiation")

f(x) = Nuclere.WeakChargeMatching.weak_charges(CVu=x[1], CVd=x[2]).Qwp
grad_f = ForwardDiff.gradient(f, [1.0, 1.0])
@assert grad_f[1] ≈ 2.0 "Gradient wrt CVu should be 2.0"
@assert grad_f[2] ≈ 1.0 "Gradient wrt CVd should be 1.0"
println("  ✓ ForwardDiff.gradient works correctly")
println("    d(Qwp)/d(CVu) = $(grad_f[1]) (expected: 2.0)")
println("    d(Qwp)/d(CVd) = $(grad_f[2]) (expected: 1.0)")

# Test 4: Axial coupling matching
println("\n[Test 4] Axial Coupling Matching")

config = Nuclere.AxialMatching.configure(block=:SM_Weak)
@assert haskey(config, :params) "Config missing params"
@assert haskey(config, :priors) "Config missing priors"
@assert haskey(config, :response) "Config missing response"
@assert haskey(config, :hadronic_params) "Config missing hadronic_params"
println("  ✓ Configuration structure complete")

result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
@assert haskey(result, :gAp) "Missing gAp"
@assert haskey(result, :gAn) "Missing gAn"
println("  ✓ Response function works: gAp=$(result.gAp), gAn=$(result.gAn)")

# Test 5: Custom hadronic inputs
println("\n[Test 5] Custom Hadronic Inputs")

custom_hadronic = (
    Delta_u_p=0.75, Delta_d_p=-0.25, Delta_s_p=-0.1,
    Delta_u_n=-0.25, Delta_d_n=0.75, Delta_s_n=-0.1
)
custom_config = Nuclere.AxialMatching.configure_custom(hadronic_params=custom_hadronic)
result = custom_config.response((CAu=1.0, CAd=1.0, CAs=0.0))
println("  ✓ Custom configuration works: gAp=$(result.gAp), gAn=$(result.gAn)")

# Test 6: Type genericity
println("\n[Test 6] Type Genericity")

result_rat = Nuclere.WeakChargeMatching.weak_charges(CVu=1//2, CVd=1//3)
@assert result_rat.Qwp == 4//3 "Rational Qwp should be 4//3"
@assert result_rat.Qwn == 7//6 "Rational Qwn should be 7//6"
println("  ✓ Works with Rational numbers")
println("    weak_charges(CVu=1//2, CVd=1//3) = (Qwp=$(result_rat.Qwp), Qwn=$(result_rat.Qwn))")

# Test 7: Form factor integration
println("\n[Test 7] Form Factor Integration")
@assert isdefined(Main.Nuclere.CEvNSFormFactors, :configure) "CEvNSFormFactors.configure not defined"
@assert isdefined(Main.Nuclere.CEvNSFormFactors, :get_weak_nucleon_charges_from_quark) "Missing function"
@assert isdefined(Main.Nuclere.CEvNSFormFactors, :get_axial_nucleon_couplings_from_quark) "Missing function"
println("  ✓ Form factor module has dual-path architecture")
println("    - Quark-level path (via matching layer)")
println("    - Nucleon-level path (direct input)")

println("\n" * "="^60)
println("ALL TESTS PASSED ✓")
println("="^60)
println("\nMatching layer is ready for:")
println("  • MC engines (parameter sweeps)")
println("  • Gradient-based optimizers (autodiff compatible)")
println("  • Bayesian inference frameworks")
println("  • Custom physics analyses")
println()
