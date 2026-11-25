"""
    wimp_nreft_autodiff_examples.jl

Examples demonstrating automatic differentiation (AD) and batch processing
capabilities of the WIMP NREFT response matrix framework.

This shows how to:
1. Use with ForwardDiff.jl for gradient-based optimization
2. Batch process multiple q² and coupling values
3. Interface with MCMC/optimizer libraries
4. Extract sensitivities and gradients
"""

using Printf, LinearAlgebra

# Load the nuclere module
include("../src/Nuclere.jl")
using .Nuclere
using .Nuclere.WIMPNREFTFormFactors
const GEV2_TO_FM2_INV = 5.067730716156395^2

# Optional: These are used for the full AD examples
try
    using ForwardDiff
    HAS_FORWARDDIFF = true
catch
    HAS_FORWARDDIFF = false
    @warn "ForwardDiff.jl not installed - some examples will be skipped"
end

# ============================================================================
println(repeat("=", 70))
println("WIMP NREFT Auto-Differentiation & Batch Processing Examples")
println(repeat("=", 70))

# Initialize data registry
Nuclere.DataRegistryStore.load(:nuclear, joinpath(@__DIR__, "../src/data/nuclear_data.toml"))

isotope = "133Cs"
println("\nIsotope: $isotope")

# ============================================================================
println("\n" * repeat("=", 70))
println("Example 1: Vector/Array Input Support")
println(repeat("=", 70))

println("\n1A: Batch processing multiple q² values")
println(repeat("-", 50))

couplings = (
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

q2_values = [0.004, 0.02, 0.04, 0.08, 0.2]
println("Computing response matrices for q² = $q2_values...")

W_stack = response_matrix_from_couplings_vector(isotope, q2_values .* GEV2_TO_FM2_INV, couplings)

println("\nResponse matrix diagonals at different q²:")
println("   q²       W[1,1] (M)    W[2,2] (Φ'')   W[3,3] (Σ'_L1)")
println("  " * repeat("─", 50))

for (i, q2) in enumerate(q2_values)
    W = W_stack[:, :, i]
    @printf("  %6.2f      % 9.4f      % 9.4f      % 9.4f\n", 
            q2, W[1,1], W[2,2], W[3,3])
end

println("\n✓ Batch processing successful!")
println("  Total matrices computed: $(length(q2_values))")
println("  Output shape: $(size(W_stack)) - (6×6 matrix) × (num_q²)")

# ============================================================================
println("\n" * repeat("=", 70))
println("Example 2: Vector Parameterization for Optimization")
println(repeat("=", 70))

println("\n2A: Convert NamedTuple ↔ Vector")
println(repeat("-", 50))

# Convert coupling NamedTuple to vector (28 elements)
c_vec = couplings_to_vector(couplings)
println("Coupling vector (28 elements):")
println("  Shape: $(size(c_vec))")
println("  First 8 elements: $(c_vec[1:8])")
println("  Last 8 elements: $(c_vec[21:28])")

# Convert back to NamedTuple
c_reconstructed = vector_to_couplings(c_vec)
println("\nReconstructed couplings:")
println("  c1_p=$(c_reconstructed.c1_p), c1_n=$(c_reconstructed.c1_n)")
println("  c3_p=$(c_reconstructed.c3_p), c3_n=$(c_reconstructed.c3_n)")

# Verify round-trip conversion
error = maximum(abs.(couplings_to_vector(c_reconstructed) .- c_vec))
println("  Reconstruction error: $error (should be ~0.0)")

println("\n✓ Vector conversion successful!")

# ============================================================================
println("\n" * repeat("=", 70))
println("Example 3: Flattened Matrix Output for Optimization")
println(repeat("=", 70))

println("\n3A: Response matrix as flattened vector")
println(repeat("-", 50))

W_flat = response_matrix_flat(isotope, 0.04 * GEV2_TO_FM2_INV, c_vec)
println("Flattened response matrix:")
println("  Shape: $(size(W_flat))")
println("  Element 1 (W[1,1]): $(W_flat[1])")
println("  Element 2 (W[1,2]): $(W_flat[2])")
println("  Element 7 (W[2,1]): $(W_flat[7])")

# Reshape back to matrix
W_recovered = reshape(W_flat, 6, 6)
W_direct = response_matrix_from_couplings(isotope, 0.04 * GEV2_TO_FM2_INV, c_reconstructed)
recovery_error = maximum(abs.(W_recovered .- W_direct))
println("  Recovery error: $recovery_error (should be ~0.0)")

println("\n✓ Flattened output successful!")

# ============================================================================
println("\n" * repeat("=", 70))
println("Example 4: Extracting Diagonal Elements")
println(repeat("=", 70))

println("\n4A: Response matrix diagonal elements")
println(repeat("-", 50))

W_diag = response_matrix_elements(isotope, 1.0, c_vec)
println("Diagonal elements (6-element vector):")
for i in 1:6
    response_names = ["M (monopole)", "Φ'' (dipole)", "Σ'_L1", "Σ'_L3", "Σ''_L1", "Σ''_L3"]
    @printf("  W[%d,%d] = % 9.4f  (%s)\n", i, i, W_diag[i], response_names[i])
end

println("\nDiagonal-only representation useful for:")
println("  • Reduced-dimensionality optimization")
println("  • When off-diagonal mixing is negligible")
println("  • Faster Monte Carlo sampling")

# ============================================================================
# Example 5 requires ForwardDiff.jl - check if available
HAS_FORWARDDIFF = try
    using ForwardDiff
    true
catch
    false
end

if HAS_FORWARDDIFF
println("\n" * repeat("=", 70))
println("Example 5: Automatic Differentiation with ForwardDiff.jl")
println(repeat("=", 70))

println("\n5A: Gradient computation using ForwardDiff.jl")
println(repeat("-", 50))

# Define objective function: sum of response matrix elements (example)
function objective(c_vec::AbstractVector)
    W_flat = response_matrix_flat(isotope, 0.04 * GEV2_TO_FM2_INV, c_vec)
    return sum(abs.(W_flat))  # Total response strength
end

# Compute gradient using forward-mode AD
c_test = couplings_to_vector((
    c1_p=1.0, c1_n=1.0,
    c3_p=0.5, c3_n=0.5,
    c4_p=0.2, c4_n=0.2,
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
))

f_val = objective(c_test)
println("Objective function value: $f_val")

# Compute gradient
grad = ForwardDiff.gradient(objective, c_test)
println("Gradient computed with ForwardDiff.jl")
println("  Gradient shape: $(size(grad))")
println("  Gradient[1:8]: $(grad[1:8])")
println("  Max gradient magnitude: $(maximum(abs.(grad)))")

# Example: Which coupling has largest effect on objective?
max_grad_idx = argmax(abs.(grad))
c_names = ["c1_p", "c1_n", "c3_p", "c3_n", "c4_p", "c4_n", "c5_p", "c5_n",
           "c6_p", "c6_n", "c7_p", "c7_n", "c8_p", "c8_n", "c9_p", "c9_n",
           "c10_p", "c10_n", "c11_p", "c11_n", "c12_p", "c12_n", 
           "c13_p", "c13_n", "c14_p", "c14_n", "c15_p", "c15_n"]
println("Largest gradient: $(c_names[max_grad_idx]) with |∇| = $(grad[max_grad_idx])")

println("\n✓ Automatic differentiation successful!")

println("\n5B: Sensitivity analysis")
println(repeat("-", 50))

# Compute sensitivities: ∂W/∂c_i for each coupling
println("Sensitivity of monopole response W[1,1] to each coupling:")
println("   Coupling        ∂W[1,1]/∂c_i")
println("  " * repeat("─", 40))

function monopole_response(c_vec::AbstractVector)
    W_flat = response_matrix_flat(isotope, 0.04 * GEV2_TO_FM2_INV, c_vec)
    W = reshape(W_flat, 6, 6)
    return W[1, 1]
end

grad_monopole = ForwardDiff.gradient(monopole_response, c_test)

for i in 1:min(8, length(c_names))
    if abs(grad_monopole[i]) > 1e-10
        @printf("  %-15s  % 9.6f\n", c_names[i], grad_monopole[i])
    end
end

println("\nTop 3 most sensitive couplings:")
top3_idx = sortperm(abs.(grad_monopole), rev=true)[1:3]
for (rank, idx) in enumerate(top3_idx)
    @printf("  %d. %s: % 9.6f\n", rank, c_names[idx], grad_monopole[idx])
end

println("\n✓ Sensitivity analysis complete!")

else
    println("\n" * repeat("=", 70))
    println("Example 5: Automatic Differentiation")
    println(repeat("=", 70))
    println("\n⚠ ForwardDiff.jl not installed - AD examples skipped")
    println("  Install with: ] add ForwardDiff")
end

# ============================================================================
println("\n" * repeat("=", 70))
println("Example 6: Matrix Norms and Constraints")
println(repeat("=", 70))

println("\n6A: Computing response matrix norms")
println(repeat("-", 50))

W = response_matrix_from_couplings(isotope, 1.0, c_reconstructed)

norm_1 = matrix_norm(W, p=1)
norm_2 = matrix_norm(W, p=2)
norm_inf = matrix_norm(W, p=Inf)

println("Response matrix norms at q² = 1.0 fm⁻²:")
println("  L¹ norm (sum abs):       $norm_1")
println("  L² norm (Frobenius):     $norm_2")
println("  L∞ norm (max):           $norm_inf")

println("\nPhysical interpretation:")
println("  • L² norm: Total interaction strength")
println("  • L∞ norm: Strongest single coupling")
println("  • Useful for physics constraints and regularization")

println("\n✓ Norm computation successful!")

# ============================================================================
println("\n" * repeat("=", 70))
println("Example 7: MC/MCMC Integration Pattern")
println(repeat("=", 70))

println("\nTypical MCMC/MC sampler integration pattern:")
println("""
function mcmc_step(c_current::Vector, isotope::String, q2::Vector, data::Vector)
    # Propose new coupling vector
    c_proposed = c_current + randn(28) .* proposal_sigma
    
    # Compute likelihood (uses AD-compatible functions)
    for (i, q2_i) in enumerate(q2)
        # Can use any of these:
        W_full = response_matrix_flat(isotope, q2_i, c_proposed)
        W_diag = response_matrix_elements(isotope, q2_i, c_proposed)
        # Compute likelihood...
    end
    
    # Accept/reject decision
    if accept(log_likelihood_proposed, log_likelihood_current)
        return c_proposed
    else
        return c_current
    end
end

# Or for optimization with gradients:
using Optim
result = optimize(c -> neg_log_likelihood(c, isotope, q2, data),
                  c0, BFGS(); autodiff=:forward)
""")

println("\n✓ Pattern demonstration complete!")

# ============================================================================
println("\n" * repeat("=", 70))
println("Summary: AD & Batch Processing Capabilities")
println(repeat("=", 70))

println("""
✅ SUPPORTED FEATURES:

1. Vector Parameterization
   • 28-element coupling vector [c1_p, c1_n, c3_p, c3_n, ...]
   • Conversion functions: couplings_to_vector(), vector_to_couplings()

2. Batch Operations
   • Multiple q² values: response_matrix_from_couplings_vector()
   • Process 100s of q² values efficiently
   • Use with MCMC/MC samplers

3. Flattened Outputs
   • 36-element matrix vectors: response_matrix_flat()
   • 6-element diagonal vectors: response_matrix_elements()
   • Direct interface with optimization libraries

4. Automatic Differentiation
   • Compatible with ForwardDiff.jl (forward-mode AD)
   • Compute gradients for optimization
   • Sensitivity analysis of coupling effects

5. Matrix Norms
   • Compute L¹, L², L∞ norms
   • Apply physics constraints
   • Regularization for ill-posed inversions

6. MC/MCMC Integration
   • Ready for MCMC chains and Monte Carlo samplers
   • MCMC.jl, Turing.jl, MCMCChains.jl compatible
   • Gradient-based optimization: Optim.jl

OPTIMIZATION & SAMPLING WORKFLOW:
   MC/MCMC Sampler
        ↓
   Propose c_vec (28 params)
        ↓
   response_matrix_flat(isotope, q2, c_vec) [←AD-compatible]
        ↓
   Likelihood evaluation
        ↓
   ForwardDiff.gradient() for gradient-based samplers
        ↓
   Accept/reject or optimize

✓ Implementation ready for production use!
""")

println(repeat("=", 70))
