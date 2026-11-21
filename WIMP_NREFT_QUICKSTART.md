# WIMP NREFT Quick Start Guide

## 🚀 Getting Started in 5 Minutes

### 1. Load the Module

```julia
using Nuclere

# Load nuclear data (required for response functions)
Nuclere.DataRegistryStore.load(:nuclear, "src/data/nuclear_data.toml")
```

### 2. Configure for Your Nucleus

```julia
# Choose your target nucleus
model = Nuclere.WIMPNREFTFormFactors.configure(isotope="133Cs")

# Access key components
params = model.params           # Default coupling values (all 0.0)
priors = model.priors           # Prior distributions
compute_W = model.response_matrices  # Function to compute matrices
```

### 3. Compute a Response Matrix

```julia
# Define WIMP couplings (28 parameters total)
# Each NREFT operator has SEPARATE proton (p) and neutron (n) couplings!

couplings = (
    # Spin-independent
    c1_p = 0.1,   c1_n = 0.1,
    # Momentum-dependent
    c3_p = 0.0,   c3_n = 0.0,
    # Spin-dependent (more operators)
    c4_p = 0.0,   c4_n = 0.0,
    c5_p = 0.0,   c5_n = 0.0,
    c6_p = 0.0,   c6_n = 0.0,
    c7_p = 0.0,   c7_n = 0.0,
    c8_p = 0.0,   c8_n = 0.0,
    c9_p = 0.0,   c9_n = 0.0,
    c10_p = 0.0,  c10_n = 0.0,
    c11_p = 0.0,  c11_n = 0.0,
    c12_p = 0.0,  c12_n = 0.0,
    c13_p = 0.0,  c13_n = 0.0,
    c14_p = 0.0,  c14_n = 0.0,
    c15_p = 0.0,  c15_n = 0.0,
)

# Compute at momentum transfer q² = 1.0 fm⁻²
q2 = 1.0
W = compute_W(q2)(couplings)

# W is a 6×6 matrix!
# Rows/columns correspond to: M, Φ'', Σ'_L1, Σ'_L3, Σ''_L1, Σ''_L3
println("Response matrix shape: $(size(W))")
println("Response matrix:\n$W")
```

### 4. Work with Vectors (for Optimization)

```julia
# Convert to flat vector (useful for optimizers)
c_vec = Nuclere.WIMPNREFTFormFactors.couplings_to_vector(couplings)
println("Coupling vector length: $(length(c_vec))")  # Should be 28

# Compute response matrix from vector
W_flat_vec = Nuclere.WIMPNREFTFormFactors.response_matrix_flat("133Cs", q2, c_vec)
println("Flattened response matrix: $(size(W_flat_vec))")  # 36 elements

# Get just diagonal elements
W_diag = Nuclere.WIMPNREFTFormFactors.response_matrix_elements("133Cs", q2, c_vec)
println("Diagonal elements: $W_diag")  # 6 elements
```

### 5. Compute with Multiple q² Values (Batch)

```julia
# Compute response matrices at multiple momentum transfers at once
q2_values = [0.5, 1.0, 1.5, 2.0]
W_stack = Nuclere.WIMPNREFTFormFactors.response_matrix_from_couplings_vector(
    "133Cs", q2_values, couplings
)

println("Response matrix stack shape: $(size(W_stack))")  # (6, 6, 4)

# Access individual matrices
W_at_q2_1 = W_stack[:, :, 1]  # First q² value
W_at_q2_2 = W_stack[:, :, 2]  # Second q² value
```

## 🧮 Common Patterns

### Pattern 1: Isoscalar Coupling (Equal p & n)

```julia
# WIMP couples equally to protons and neutrons
couplings = (
    c1_p = 1.0,  c1_n = 1.0,     # Same coupling
    c3_p = 0.5,  c3_n = 0.5,
    # ... rest zero
    c4_p = 0.0, c4_n = 0.0,
    c5_p = 0.0, c5_n = 0.0,
    c6_p = 0.0, c6_n = 0.0,
    c7_p = 0.0, c7_n = 0.0,
    c8_p = 0.0, c8_n = 0.0,
    c9_p = 0.0, c9_n = 0.0,
    c10_p = 0.0, c10_n = 0.0,
    c11_p = 0.0, c11_n = 0.0,
    c12_p = 0.0, c12_n = 0.0,
    c13_p = 0.0, c13_n = 0.0,
    c14_p = 0.0, c14_n = 0.0,
    c15_p = 0.0, c15_n = 0.0,
)

# Note: Both c1_p and c1_n have the SAME value
```

### Pattern 2: Isovector Coupling (Opposite p & n)

```julia
# WIMP couples with OPPOSITE signs to protons and neutrons
couplings = (
    c1_p = 1.0,   c1_n = -1.0,    # Opposite signs!
    c3_p = 0.5,   c3_n = -0.5,
    # ... rest zero
    c4_p = 0.0, c4_n = 0.0,
    c5_p = 0.0, c5_n = 0.0,
    c6_p = 0.0, c6_n = 0.0,
    c7_p = 0.0, c7_n = 0.0,
    c8_p = 0.0, c8_n = 0.0,
    c9_p = 0.0, c9_n = 0.0,
    c10_p = 0.0, c10_n = 0.0,
    c11_p = 0.0, c11_n = 0.0,
    c12_p = 0.0, c12_n = 0.0,
    c13_p = 0.0, c13_n = 0.0,
    c14_p = 0.0, c14_n = 0.0,
    c15_p = 0.0, c15_n = 0.0,
)

# Note: c_p = -c_n (isovector structure)
```

### Pattern 3: Neutron-Only Coupling

```julia
# WIMP couples ONLY to neutrons (not protons)
couplings = (
    c1_p = 0.0,   c1_n = 1.0,     # Only neutrons!
    c3_p = 0.0,   c3_n = 0.5,
    # ... all c_i^p = 0.0
    c4_p = 0.0, c4_n = 0.0,
    c5_p = 0.0, c5_n = 0.0,
    c6_p = 0.0, c6_n = 0.0,
    c7_p = 0.0, c7_n = 0.0,
    c8_p = 0.0, c8_n = 0.0,
    c9_p = 0.0, c9_n = 0.0,
    c10_p = 0.0, c10_n = 0.0,
    c11_p = 0.0, c11_n = 0.0,
    c12_p = 0.0, c12_n = 0.0,
    c13_p = 0.0, c13_n = 0.0,
    c14_p = 0.0, c14_n = 0.0,
    c15_p = 0.0, c15_n = 0.0,
)

# Note: All c_i^p = 0.0 for isovector interaction
```

## 🔄 Using with Optimization

```julia
using ForwardDiff, Optim

isotope = "133Cs"
q2 = 1.0

# Define loss function for optimization
function my_loss(c_vec)
    # c_vec is a 28-element vector [c1_p, c1_n, c3_p, c3_n, ...]
    
    # Compute response matrix
    W_flat = Nuclere.WIMPNREFTFormFactors.response_matrix_flat(isotope, q2, c_vec)
    
    # Your physics-motivated objective
    # Example: minimize some combination of matrix elements
    return sum(W_flat .^ 2)
end

# Initial guess
c_init = randn(28) * 0.1

# Optimize using gradient descent
result = optimize(my_loss, ForwardDiff.gradient, c_init)
c_optimal = result.minimizer

# Get optimized response matrix
W_optimal = Nuclere.WIMPNREFTFormFactors.response_matrix_flat(isotope, q2, c_optimal)
```

## 📊 Using with Monte Carlo

```julia
using Random

isotope = "133Cs"
q2 = 1.0
N_samples = 1000

# Generate random coupling vectors
c_samples = randn(N_samples, 28) * 0.5

# Compute all response matrices
all_responses = []
for i in 1:N_samples
    c = vector_to_couplings(c_samples[i, :])
    W = Nuclere.WIMPNREFTFormFactors.response_matrix_from_couplings(isotope, q2, c)
    push!(all_responses, W)
end

# Now compute statistics on response matrices
mean_response = mean(all_responses)
std_response = std(all_responses)

println("Mean response matrix:\n$mean_response")
println("Std of response matrix:\n$std_response")
```

## 🧪 Available Isotopes

The package includes nuclear data for:
- **133Cs** (Cesium-133) ← primary test nucleus

Additional isotopes can be added to `src/data/nuclear_data.toml` by:
1. Computing nuclear response functions for the target nucleus
2. Adding entries in TOML format with isotope data
3. Including response function parametrizations

## 📖 Data Structure

Each response matrix is **6×6** with rows/columns corresponding to:

| Index | Response | Description |
|-------|----------|-------------|
| 1 | M | Monopole (spin-independent) |
| 2 | Φ'' | Dipole (momentum-dependent) |
| 3 | Σ'_L1 | Transverse spin L=1 |
| 4 | Σ'_L3 | Transverse spin L=3 |
| 5 | Σ''_L1 | Longitudinal spin L=1 |
| 6 | Σ''_L3 | Longitudinal spin L=3 |

**Important**: The current implementation fills the diagonal (W[i,i]) with appropriate coupling strengths. Off-diagonal mixing (W[i,j] for i≠j) captures corrections and can be added in future versions.

## ⚙️ Advanced: Custom Nuclear Prescriptions

To use a different nuclear prescription:

```julia
# Option 1: Modify nuclear response data in src/data/nuclear_data.toml
# Option 2: Create a new script in src/form_factors/wimp_nreft/
# Option 3: Pass custom response functions to the module

# Example structure for custom nuclear response module:
# 
# function my_custom_response(isotope, q2, response_name)
#     # Return nuclear response value
# end
```

## 🚦 Troubleshooting

**Q: "Unknown isotope 'Xe129'"**
- A: Check the exact format. Try "Xe129" or see `src/data/nuclear_data.toml` for available isotopes

**Q: "Missing source file for nuclere"**
- A: Make sure you're in the correct directory and have run `using Nuclere` properly

**Q: "My gradient is zero"**
- A: Check that your loss function actually depends on the coupling parameters

**Q: "Jacobian computation is slow"**
- A: This is normal for 36×28 Jacobians. Use `response_matrix_elements()` if you only need 6 diagonal values

## 🔗 Next Steps

1. **Explore examples**: See `examples/wimp_nreft_response_matrices.jl`
2. **Read the full docs**: `WIMP_NREFT_IMPLEMENTATION.md`
3. **Check the tests**: `test/test_wimp_nreft_proton_neutron.jl`
4. **Extend for your nucleus**: Add data to `src/data/nuclear_data.toml`
5. **Integrate with cross-sections**: Connect to full WIMP-nucleus cross-section

## 📞 Getting Help

- **Documentation**: Read `*.md` files in repository root
- **Code examples**: Check `examples/` and `test/` directories
- **API reference**: Check docstrings in `src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl`

---

**Happy WIMP hunting! 🔍**
