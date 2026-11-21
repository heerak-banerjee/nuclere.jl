# WIMP NREFT API Quick Reference

## Critical: Separate Proton/Neutron Couplings

Each NREFT operator **O_i** has **two independent coupling constants**:
- **c_i^p** = coupling to protons
- **c_i^n** = coupling to neutrons

This allows isospin-violating interactions.

## Basic Usage

```julia
using Nuclere.WIMPNREFTFormFactors

# Configure for a nucleus
model = configure(isotope="133Cs")

# Access parameters (28 total: 14 operators × 2 nucleon types)
params = get_params()

# Define coupling coefficients
couplings = (
    c1_p=1.0, c1_n=1.0,        # Operator O1
    c3_p=0.5, c3_n=0.5,        # Operator O3
    c4_p=0.2, c4_n=0.2,        # Operator O4
    # ... fill in all 28 parameters
)

# Compute 6×6 response matrix at momentum transfer q²
q2 = 1.0  # fm⁻²
compute_W = model.response_matrices
W = compute_W(q2)(couplings)
```

## The 6×6 Response Matrix

Output: **W[i, j]** where i,j ∈ {1,2,3,4,5,6}

| Index | Response Type | Description |
|-------|---------------|-------------|
| 1 | M | Monopole (spin-independent) |
| 2 | Φ'' | Dipole (momentum-dependent SI) |
| 3 | Σ'_L1 | Transverse spin L=1 |
| 4 | Σ'_L3 | Transverse spin L=3 |
| 5 | Σ''_L1 | Longitudinal spin L=1 |
| 6 | Σ''_L3 | Longitudinal spin L=3 |

## 14 NREFT Operators

Each has separate p and n couplings:

| Op | Type | Description | Typical Magnitude |
|----|------|-------------|-------------------|
| O₁ | SI | Spin-independent (monopole) | Largest |
| O₃ | SI | Momentum-dependent (dipole) | Large |
| O₄,O₅ | SD | Spin-dependent (transverse) | Medium |
| O₆,O₇ | SD | Spin-dependent (longitudinal) | Medium |
| O₈,O₉ | Mixed | Velocity-dependent | Small |
| O₁₀,O₁₁ | Tensor | Tensor operators | Small |
| O₁₂,O₁₃ | Mixed | Anapole/flux | Tiny |
| O₁₄,O₁₅ | Contact | Contact terms | Small |

## Common Parameterizations

### 1. Isoscalar Coupling (Most Common)
```julia
# Same coupling to p and n
couplings_iso = (
    c1_p=1.0, c1_n=1.0,
    c3_p=0.5, c3_n=0.5,
    # ... rest with p=n
)
```

### 2. Isovector Coupling (Isospin Violation)
```julia
# Opposite signs for p and n
couplings_isov = (
    c1_p=1.0, c1_n=-1.0,
    c3_p=0.5, c3_n=-0.5,
    # ... rest with p=-n
)
```

### 3. Neutron-Only Coupling (Extreme Isospin Violation)
```julia
# Only neutrons couple
couplings_n_only = (
    c1_p=0.0, c1_n=1.0,
    c3_p=0.0, c3_n=0.5,
    # ... rest with p=0
)
```

## q² Dependence

Momentum transfer affects response strength:

- **q² ≪ 1 fm⁻²**: Large responses, potential divergences
- **q² ~ 1 fm⁻²**: Typical nuclear scattering regime
- **q² ≫ 1 fm⁻²**: Responses → 0 (high-energy limit)

Example:
```julia
q2_values = [0.1, 0.5, 1.0, 2.0, 5.0]
for q2 in q2_values
    W = compute_W(q2)(couplings)
    println("q²=$q2: M-response = $(W[1,1])")
end
```

## Physical Interpretation

The matrix element **W[i,j]** tells you:
- How strongly operator **O_i** couples to nuclear response **j**
- Mostly diagonal (each operator → specific response)
- Some off-diagonal mixing (small effects)

**Example:** If c₁_p = 1.0 and c₁_n = 0.5, then:
- Proton monopole response = 1.0 × M_proton
- Neutron monopole response = 0.5 × M_neutron
- Total monopole contribution = W[1,1]

## Extracting Results

```julia
# View specific matrix elements
monopole = W[1,1]
dipole = W[2,2]
spin_response = W[3,3]

# Full matrix norm
total_strength = norm(W)

# Which responses are active?
active_responses = [i for i in 1:6 if norm(W[i,:]) > 1e-10]
```

## From WIMP Interaction to Response Matrix

**Flow:**
1. **UV theory** (EW scale): WIMP couplings to quarks/gluons
2. **Matching** (EW → GeV): Map to nucleon-level NREFT coefficients
3. **This module**: NREFT c_i → nuclear response matrix W
4. **Further work**: W + detector specifics → event rates

## Common Mistakes to Avoid

❌ **Wrong:** Using single coupling c1 instead of separate c1_p, c1_n
```julia
bad = (c1=1.0, ...)  # This won't work!
```

✅ **Right:** Always specify proton and neutron couplings
```julia
good = (c1_p=1.0, c1_n=1.0, ...)
```

❌ **Wrong:** Forgetting to initialize all 28 parameters
```julia
incomplete = (c1_p=1.0, c1_n=1.0, c3_p=0.5)  # Missing c3_n and others!
```

✅ **Right:** Provide all 28, using 0.0 for unused operators
```julia
complete = (
    c1_p=1.0, c1_n=1.0,
    c3_p=0.5, c3_n=0.5,
    # ... all way to c15_p=0.0, c15_n=0.0
)
```

## Documentation & References

- **Full example:** `examples/wimp_nreft_response_matrices.jl`
- **Test suite:** `test/test_wimp_nreft_proton_neutron.jl`
- **Physics papers:**
  - Fitzpatrick et al. (1203.3542v3)
  - Anand et al. (1308.6288)
  - Hoferichter et al. (PhysRevD.102.074018, PhysRevD.99.055031)

## Questions?

Refer to the comprehensive documentation in:
- `WIMP_NREFT_PROTON_NEUTRON_COUPLING.md`
- Module docstrings in `src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl`
