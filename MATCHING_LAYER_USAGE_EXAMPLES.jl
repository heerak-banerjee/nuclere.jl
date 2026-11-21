"""
MATCHING_LAYER_USAGE_EXAMPLES.jl

Demonstrates how the new matching layer is designed to be used by physicists
and developers. These examples show:

1. Basic usage of matching functions
2. Integration with form factors
3. Parameter propagation through the pipeline
4. How to add custom matching prescriptions
5. Backward compatibility with existing code
"""

# =============================================================================
# EXAMPLE 1: Basic Weak Charge Matching
# =============================================================================

"""
Example 1a: Direct weak charge conversion
"""
function example_1a_weak_basic()
    # Import the matching module
    # using nuclere.CEvNSMatching
    
    # Option 1: Use core function directly
    Qwp, Qwn = WeakChargeMatching.weak_charges(; CVu=1.0, CVd=1.0)
    
    println("Direct weak charge computation:")
    println("  CVu=1.0, CVd=1.0")
    println("  Qwp = 2*CVu + CVd = $Qwp")
    println("  Qwn = CVu + 2*CVd = $Qwn")
    println()
    
    # Option 2: Use configure() for integration with form factors
    config = WeakChargeMatching.configure(; block=:SM_Weak)
    result = config.response((CVu=1.0, CVd=1.0))
    
    println("Via configure() interface:")
    println("  config.params: $(config.params)")
    println("  config.priors: $(config.priors)")
    println("  response result: $(result)")
    println()
end

"""
Example 1b: Type-generic usage (preserves AD)
"""
function example_1b_weak_ad_compatible()
    # This works with scalar floats
    result1 = WeakChargeMatching.weak_charges(; CVu=1.0, CVd=1.0)
    
    # This would also work with ForwardDiff.Dual, arrays, etc.
    # (Requires ForwardDiff.jl imported)
    # using ForwardDiff
    # result2 = WeakChargeMatching.weak_charges(;
    #     CVu=ForwardDiff.Dual(1.0, 1.0),
    #     CVd=ForwardDiff.Dual(1.0, 0.0)
    # )
    
    println("Type-generic weak charges (AD-compatible):")
    println("  Scalar float input: $(result1)")
    # println("  Dual number input: $(result2)")
    println()
end


# =============================================================================
# EXAMPLE 2: Basic Axial Coupling Matching
# =============================================================================

"""
Example 2a: Direct axial coupling conversion
"""
function example_2a_axial_basic()
    # Option 1: Use core function directly
    result = AxialMatching.axial_couplings(;
        CAu=1.0, CAd=1.0, CAs=0.0,
        Δu_p=0.75, Δd_p=-0.25, Δs_p=-0.1,
        Δu_n=-0.25, Δd_n=0.75, Δs_n=-0.1
    )
    
    println("Direct axial coupling computation:")
    println("  CAu=1.0, CAd=1.0, CAs=0.0")
    println("  Δu_p=0.75, Δd_p=-0.25, Δs_p=-0.1 (proton)")
    println("  Δu_n=-0.25, Δd_n=0.75, Δs_n=-0.1 (neutron)")
    println("  gAp = CAu*Δu_p + CAd*Δd_p + CAs*Δs_p = $(result.gAp)")
    println("  gAn = CAu*Δu_n + CAd*Δd_n + CAs*Δs_n = $(result.gAn)")
    println()
    
    # Option 2: Use configure() for integration
    config = AxialMatching.configure(; block=:SM_Weak)
    result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
    
    println("Via configure() interface:")
    println("  config.params: $(config.params)")
    println("  config.hadronic_params: $(config.hadronic_params)")
    println("  response result: $(result)")
    println()
end

"""
Example 2b: Custom hadronic inputs
"""
function example_2b_axial_custom_hadronic()
    # Sometimes you want to use different hadronic inputs
    # (e.g., from lattice QCD, different isospin assumptions, etc.)
    
    custom_had = (
        Δu_p=0.78,   # Custom proton u-quark axial charge
        Δd_p=-0.22,  # Custom proton d-quark axial charge
        Δs_p=-0.1,
        Δu_n=-0.22,  # Custom neutron u-quark axial charge
        Δd_n=0.78,   # Custom neutron d-quark axial charge
        Δs_n=-0.1
    )
    
    config = AxialMatching.configure_custom(; hadronic_params=custom_had)
    result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
    
    println("Custom hadronic inputs:")
    println("  Custom Δu_p=$(custom_had.Δu_p), Δd_p=$(custom_had.Δd_p)")
    println("  Custom Δu_n=$(custom_had.Δu_n), Δd_n=$(custom_had.Δd_n)")
    println("  Result with CAu=1.0, CAd=1.0: $(result)")
    println()
end


# =============================================================================
# EXAMPLE 3: Integration with Form Factors (Conceptual)
# =============================================================================

"""
Example 3: Parameter flow through matching → form factors

This demonstrates the intended usage pattern once matching is fully integrated
with form factors. Currently, this is pseudocode showing the design intent.
"""
function example_3_form_factor_integration()
    println("CONCEPTUAL: Matching → Form Factors Integration")
    println()
    println("Step 1: Configure matching")
    println("  config_match = AxialMatching.configure(; block=:SM_Weak)")
    println()
    
    println("Step 2: User provides quark-level couplings")
    println("  quark_params = (CAu=1.05, CAd=1.00, CAs=-0.1)")
    println()
    
    println("Step 3: Matching converts to nucleon level")
    println("  nucleon_couplings = config_match.response(quark_params)")
    println("  # nucleon_couplings.gAp, nucleon_couplings.gAn")
    println()
    
    println("Step 4: Form factor uses nucleon couplings")
    println("  config_ff = AxialFormFactor.configure(\"Xe-131\")")
    println("  FW = config_ff.response(q2=0.01)")
    println("  observable = FW((params, gAp=gAp, gAn=gAn))")
    println()
    
    println("Step 5: MC engine scans over quark parameters")
    println("  for CAu in CAu_samples, CAd in CAd_samples:")
    println("    nucleon_couplings = config_match.response((CAu, CAd, ...))")
    println("    observable = form_factor(..., nucleon_couplings...)")
    println()
end


# =============================================================================
# EXAMPLE 4: Adding Custom Matching Prescriptions
# =============================================================================

"""
Example 4: How users can add their own matching prescriptions

To add a custom matching prescription, users:
1. Create a new module in src/form_factors/cevns/matching/
2. Implement the standard configure() interface
3. Export from matching.jl
"""
function example_4_custom_matching_template()
    println("TEMPLATE: Creating a Custom Matching Prescription")
    println()
    println("File: src/form_factors/cevns/matching/my_custom_matching.jl")
    println()
    println("module MyCustomMatching")
    println("export configure")
    println()
    println("function configure(; custom_param::String)")
    println("    # Load your custom hadronic inputs or use special logic")
    println("    hadronic = load_my_custom_data(custom_param)")
    println()
    println("    return (")
    println("        params = ...,")
    println("        priors = ...,")
    println("        response = params -> my_matching_logic(params, hadronic),")
    println("        hadronic_params = hadronic")
    println("    )")
    println("end")
    println("end # module MyCustomMatching")
    println()
    println("Then export from matching.jl:")
    println("  include(\"my_custom_matching.jl\")")
    println("  export MyCustomMatching")
    println()
    println("Usage:")
    println("  config = CEvNSMatching.MyCustomMatching.configure(;")
    println("      custom_param=\\\"my_data.dat\\\")")
    println()
end


# =============================================================================
# EXAMPLE 5: Backward Compatibility
# =============================================================================

"""
Example 5: Existing code continues to work without changes
"""
function example_5_backward_compatibility()
    println("BACKWARD COMPATIBILITY")
    println()
    println("Existing form factor APIs remain unchanged:")
    println()
    println("# Old code (still works)")
    println("using nuclere")
    println("ff = AxialFormFactor.axial_form_factor_quark(")
    println("  \\\"Xe-131\\\", 0.01;")
    println("  CAu=1.0, CAd=1.0, CAs=0.0,")
    println("  Δu_p=0.75, Δd_p=-0.25, Δs_p=-0.1")
    println(")")
    println()
    println("New matching layer is available as opt-in:")
    println()
    println("# New code (uses matching layer)")
    println("using nuclere.CEvNSMatching")
    println("config = AxialMatching.configure(; block=:SM_Weak)")
    println("nucleon_couplings = config.response((CAu=1.0, CAd=1.0, CAs=0.0))")
    println("ff = AxialFormFactor.axial_form_factor_nucleon(")
    println("  \\\"Xe-131\\\", 0.01; gAp=nucleon_couplings.gAp, gAn=nucleon_couplings.gAn")
    println(")")
    println()
    println("Phase 2 (future): Optional parameter to choose routing:")
    println()
    println("# use_matching=false (default): legacy path via quark registry")
    println("# use_matching=true: new path via matching layer")
    println()
end


# =============================================================================
# EXAMPLE 6: AD Compatibility with Optimization
# =============================================================================

"""
Example 6: Matching layer with gradient-based optimization

The type-generic implementation preserves AD, enabling use with optimizers.
"""
function example_6_ad_optimization()
    println("AD COMPATIBILITY: Gradient-based Optimization")
    println()
    println("using ForwardDiff, Optimization")
    println()
    println("# Define loss function")
    println("function loss(params)")
    println("    nucleon_couplings = config_match.response(params)")
    println("    ff = form_factor_model(nucleon_couplings)")
    println("    return sum((ff .- data).^2)")
    println("end")
    println()
    println("# Compute gradient")
    println("g = ForwardDiff.gradient(loss, initial_params)")
    println()
    println("# Use with optimizer")
    println("result = Optimization.solve(opt_problem, optimizer, g=g)")
    println()
end


# =============================================================================
# EXAMPLE 7: MC Engine Scanning
# =============================================================================

"""
Example 7: Integration with Monte Carlo engines

The matching layer is designed for use with BAT.jl and other MC engines
that perform MCMC or other sampling over parameter space.
"""
function example_7_mc_scanning()
    println("MC ENGINE INTEGRATION: Parameter Space Scanning")
    println()
    println("using BAT, IntervalSets")
    println()
    println("# Define prior distributions")
    println("prior = NamedTupleDist(")
    println("    CAu = Normal(1.0, 0.1),")
    println("    CAd = Normal(1.0, 0.1),")
    println("    CAs = Normal(0.0, 0.05)")
    println(")")
    println()
    println("# Define forward model")
    println("function forward_model(params)")
    println("    nucleon_couplings = config_match.response(params)")
    println("    ff = form_factor_model(nucleon_couplings)")
    println("    return ff")
    println("end")
    println()
    println("# Forward model automatically uses matching at each step")
    println("# BAT.jl calls forward_model() thousands of times")
    println("# Each call: params → matching → form factors → observable")
    println()
end


# =============================================================================
# MAIN
# =============================================================================

println("=" ^ 80)
println("CEvNS MATCHING LAYER: USAGE EXAMPLES")
println("=" ^ 80)
println()

println("--- EXAMPLE 1: Weak Charge Matching ---")
# example_1a_weak_basic()
# example_1b_weak_ad_compatible()
println("(See function definitions for details)")
println()

println("--- EXAMPLE 2: Axial Coupling Matching ---")
# example_2a_axial_basic()
# example_2b_axial_custom_hadronic()
println("(See function definitions for details)")
println()

println("--- EXAMPLE 3: Form Factor Integration ---")
example_3_form_factor_integration()

println("--- EXAMPLE 4: Custom Matching Prescriptions ---")
example_4_custom_matching_template()

println("--- EXAMPLE 5: Backward Compatibility ---")
example_5_backward_compatibility()

println("--- EXAMPLE 6: AD Compatibility ---")
example_6_ad_optimization()

println("--- EXAMPLE 7: MC Engine Scanning ---")
example_7_mc_scanning()

println("=" ^ 80)
println("USAGE GUIDE COMPLETE")
println("=" ^ 80)
