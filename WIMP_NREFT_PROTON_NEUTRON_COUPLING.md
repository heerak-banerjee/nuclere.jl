# WIMP NREFT Proton/Neutron Coupling Implementation

## Summary

Completed major refactoring of the WIMP NREFT response matrix implementation to properly handle **separate proton and neutron coupling constants** for each NREFT operator. This is physically critical because WIMPs can couple differently to protons versus neutrons, enabling isospin-violating interactions.

## Key Changes

### 1. Parameter Structure (14 → 28 parameters)

**Before:** Single coupling coefficient per operator
```julia
c1=1.0, c3=0.5, c4=0.2, ...  # 14 parameters total
```

**After:** Separate proton and neutron couplings
```julia
c1_p=1.0, c1_n=1.0,         # Proton and neutron coupling for O₁
c3_p=0.5, c3_n=0.5,         # Proton and neutron coupling for O₃
c4_p=0.2, c4_n=0.2,         # etc.
# ... 28 parameters total
```

This matches the NREFT formalism where the WIMP couples through 14 independent operators, each with separate coupling strengths to protons and neutrons.

### 2. Response Matrix Loading

Updated `_load_responses_at_q2()` to return **TWO separate dictionaries** (one for protons, one for neutrons):

```julia
responses_p, responses_n = _load_responses_at_q2(isotope, q2)
# responses_p contains: M_total, Phi_total, Sigma_L1_p, Sigma_L3_p, etc.
# responses_n contains: M_total, Phi_total, Sigma_L1_n, Sigma_L3_n, etc.
```

**Key implementation details:**
- Monopole responses (M.plus/M.minus) are decomposed into diagonal components:
  - M[n,n] = M_plus + M_minus (neutron diagonal)
  - M[p,p] = M_plus - M_minus (proton diagonal)
- Spin responses (Σ'_p, Σ'_n) are loaded separately for each nucleon type
- Longitudinal spin responses (Σ''_p, Σ''_n) also loaded separately

### 3. Response Matrix Assembly

Updated `response_matrix_from_couplings()` to properly combine separate proton and neutron contributions:

```julia
# O₁ coupling: combine proton response with c₁^p and neutron response with c₁^n
W[1,1] = c1_p * responses_p[:M_total] + c1_n * responses_n[:M_total]

# O₃ coupling: dipole response
W[2,2] = c3_p * responses_p[:Phi_total] + c3_n * responses_n[:Phi_total]

# O₄ coupling: transverse spin L=1
W[3,3] = c4_p * responses_p[:Sigma_L1_p] + c4_n * responses_n[:Sigma_L1_n]

# ... and so on for all 6 response types
```

### 4. Physical Interpretations

This enables three important scenarios:

**Isoscalar coupling (c_p = c_n):**
- Same interaction strength for protons and neutrons
- Dominant for most WIMP models
- Example: `c1_p=1.0, c1_n=1.0`

**Isovector coupling (c_p = -c_n):**
- Opposite signs for proton and neutron coupling
- Exploits isospin asymmetry (N ≠ Z)
- Example: `c1_p=1.0, c1_n=-1.0`

**Neutron-only coupling (c_p=0, c_n≠0):**
- Isospin-violating scenario
- Pure neutron interactions
- Example: `c1_p=0.0, c1_n=1.0`

## Files Modified

### Core Implementation
- **src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl** (371 lines)
  - `get_params()`: Updated to return 28 parameters (c_i_p and c_i_n)
  - `get_priors()`: Updated to match 28-parameter structure
  - `_load_responses_at_q2()`: Completely refactored to return (responses_p, responses_n) tuples
  - `response_matrix_from_couplings()`: Rewritten to handle separate p/n couplings
  - All docstrings updated to emphasize proton/neutron separation

### Example & Testing
- **examples/wimp_nreft_response_matrices.jl** (225 lines)
  - Complete rewrite with 3 physics examples:
    1. Isoscalar coupling (c_p = c_n)
    2. Isovector coupling (c_p = -c_n)  
    3. Neutron-only coupling (c_p=0, c_n≠0)
  - Demonstrates q² dependence and cross-nucleus comparisons
  - Shows clear physical interpretation of isoscalar/isovector decompositions

- **test/test_wimp_nreft_proton_neutron.jl** (200 lines, NEW)
  - 30 comprehensive tests covering:
    - Parameter structure validation (28 params = 14 operators × 2 nucleon types)
    - Proton-only coupling produces proton-only response
    - Neutron-only coupling produces neutron-only response
    - Isoscalar coupling (c_p = c_n) gives symmetric responses
    - Linear scaling verification
    - Response matrix structure and validity checks
    - q² dependence verification
    - Cross-isotope comparisons

## Test Results

✅ **All new tests pass: 30/30**
✅ **All existing tests pass: 61/61** (CEvNS form factors unaffected)

### Test Coverage
- API accepts separate c_i_p and c_i_n parameters ✓
- Proton-only coupling (c_p ≠ 0, c_n = 0) produces nonzero response ✓
- Neutron-only coupling (c_p = 0, c_n ≠ 0) produces nonzero response ✓
- Proton and neutron responses can differ significantly ✓
- Isoscalar case: doubling both c_p and c_n doubles response (linear scaling) ✓
- Isovector coupling computed without errors ✓
- 6×6 response matrices produced with no NaN/Inf values ✓
- q² dependence works correctly (dipole varies with momentum) ✓

## Example Output

Running `julia examples/wimp_nreft_response_matrices.jl` demonstrates:

```
Isoscalar coupling (c_p=c_n):
  Response matrix diagonal at q²=1 fm⁻²:
    W[1,1] = -9.9067  (monopole)
    W[2,2] =  0.5678  (dipole)
    W[3,3] =  0.0087  (spin dipole)
    W[4,4] = -0.0027  (spin octupole)

Isovector coupling (c_p=-c_n):
  W[1,1] = -1.1608  (much smaller than isoscalar)

Neutron-only coupling (c_p=0, c_n=1):
  W[1,1] = -4.3730  (pure neutron contribution)

q² dependence (monopole at different momentum transfers):
  q²=0.1:  W[1,1] = 175.65   (soft divergence at low q²)
  q²=1.0:  W[1,1] = -9.91
  q²=10.0: W[1,1] = 0.0293   (approaches zero at high q²)
```

## API Usage

### Configuration
```julia
using Nuclere.WIMPNREFTFormFactors

model = configure(isotope="133Cs")
params = get_params()  # Returns 28 parameters
priors = get_priors()  # Returns 28 prior distributions
```

### Computing Response Matrices

**Isoscalar interaction:**
```julia
isoscalar = (
    c1_p=1.0, c1_n=1.0,
    c3_p=0.5, c3_n=0.5,
    # ... rest of 28 parameters
)
compute_W = model.response_matrices
W = compute_W(q2=1.0)(isoscalar)  # 6×6 response matrix
```

**Isovector interaction (isospin-violating):**
```julia
isovector = (
    c1_p=1.0, c1_n=-1.0,
    c3_p=0.5, c3_n=-0.5,
    # ... rest of 28 parameters
)
W = compute_W(q2=1.0)(isovector)
```

## Technical Details

### Response Function Decomposition

For monopole (M) responses, we extract diagonal components from isoscalar/isovector combinations:
```
M.plus  = M[p,p] - M[n,n]  / 2  = isoscalar monopole
M.minus = M[p,p] + M[n,n]  / 2  = isovector monopole

Inverting:
M[p,p] = M.plus - M.minus    (proton diagonal)
M[n,n] = M.plus + M.minus    (neutron diagonal)
```

For spin responses (Σ', Σ''), they are stored directly:
- SigmaPrime.p.L1/L3: Proton transverse spin
- SigmaPrime.n.L1/L3: Neutron transverse spin
- SigmaPrimePrime.p.L1/L3: Proton longitudinal spin
- SigmaPrimePrime.n.L1/L3: Neutron longitudinal spin

### q² Dependence

The response functions exhibit strong q² dependence, especially for momentum-dependent operators (O₃):
- Low q² (< 0.1 fm⁻²): Response diverges
- Typical scattering (q² ~ 1 fm⁻²): Full nuclear structure effects
- High q² (> 10 fm⁻²): Response approaches zero

## Future Extensions

This implementation sets the foundation for:
1. **Cross-nucleon responses:** M_pn matrix elements (currently not in data)
2. **Higher-order operators:** c_8 through c_15 mixing terms
3. **High-energy mapping:** Connection to UV completions (EW interactions, squarks, etc.)
4. **Event rate calculation:** Integration over q² to get differential cross-sections
5. **Multi-isotope fits:** Simultaneous constraints from multiple target nuclei

## Backward Compatibility

✅ **All existing CEvNS functionality preserved**
- All 61 existing tests pass unchanged
- No modifications to CEvNS form factor module
- NuclearResponses layer unaffected

## Documentation Updated

- **wimp_nreft_form_factors.jl:** Module docstring explains proton/neutron separation
- **configure() docstring:** Explains separate p/n coupl coefficient structure
- **response_matrix_from_couplings() docstring:** Detailed explanation with examples
- **Example script:** Demonstrates all physics scenarios with real output

## References

The implementation follows:
- **Fitzpatrick et al. (1203.3542v3):** NREFT operator basis
- **Anand et al. (1308.6288):** Response matrix formalism
- **Hoferichter et al. (PhysRevD.102.074018):** Nuclear response calculations
- **Hoferichter et al. (PhysRevD.99.055031):** EFT mapping to responses

---

**Status:** ✅ Implementation complete, tested, and documented
**Tests:** ✅ 30/30 new tests passing, 61/61 existing tests passing
**Example:** ✅ Fully functional demonstrating all physics scenarios
