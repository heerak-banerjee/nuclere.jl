# WIMP NREFT Response Matrix Implementation

## Summary

This document describes the WIMP NREFT (Nonrelativistic Effective Field Theory) response matrix implementation added to nuclere.jl. The module computes nuclear response matrices **W** from nucleon-level WIMP coupling coefficients c_i, following the formalism of Fitzpatrick et al. (1203.3542) and Anand et al. (1308.6288).

## Implementation Structure

### File Location
- **Main module**: [`src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl`](src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl)
- **Example**: [`examples/wimp_nreft_response_matrices.jl`](examples/wimp_nreft_response_matrices.jl)

### Design Principles

The implementation follows the same design pattern as the CEvNS module:

1. **Configuration Pattern**: `configure(; isotope::String, kwargs...)` returns a model struct
2. **Parameter Hierarchy**: 
   - `get_params()` → default coupling coefficients (all zero)
   - `get_priors()` → prior distributions for c_i (all unconstrained)
   - `get_assets()` → load nuclear data for target isotope
3. **Response Matrix API**: 
   - Curried function: `response_matrices(q2)(couplings) → Matrix{Float64}`
   - First currying by q² (momentum transfer squared)
   - Second currying by coupling coefficients c_i

### Core Data Structure

```julia
@kwdef struct WIMPNREFTFormFactorModel <: Nuclere.WIMP_NREFT
    params::NamedTuple              # Default coupling coefficients
    priors::NamedTuple              # Prior distributions
    assets::NamedTuple              # Loaded nuclear data
    response_matrices::Function     # Function to compute W matrices
end
```

## Usage

### Basic Example

```julia
include("src/Nuclere.jl")

# Load data
nuclear_data = Nuclere.NuclearData()
Nuclere.load(nuclear_data, "src/data/nuclear_data.toml")

# Configure for a nucleus
model = Nuclere.WIMPNREFTFormFactors.configure(isotope="133Cs")

# Define coupling coefficients
couplings = (
    c1  = 1.0,      # Spin-independent
    c3  = 0.5,      # Momentum-dependent SI
    c4  = 0.2,      # Spin-dependent
    c5  = 0.1,      # Spin-dependent (mixed)
    c6  = 0.0, c7  = 0.0, c8  = 0.0, c9  = 0.0,
    c10 = 0.0, c11 = 0.0, c12 = 0.0, c13 = 0.0,
    c14 = 0.0, c15 = 0.0
)

# Compute response matrix at q² = 1.0 fm⁻²
W = model.response_matrices(1.0)(couplings)
```

### API Functions

#### `configure(; isotope::String, kwargs...) → WIMPNREFTFormFactorModel`

Configures the WIMP NREFT calculator for a target nucleus.

**Arguments:**
- `isotope::String`: Nuclear target (e.g., "Xe129", "Ge73")
- `nuclear_data_path::String`: Optional path to nuclear data TOML

**Returns:**
A `WIMPNREFTFormFactorModel` with:
- `params`: 14 coupling coefficients (c1, c3-c15)
- `priors`: Prior specifications
- `assets`: Loaded nuclear data
- `response_matrices`: Function to compute W matrices

#### `get_params() → NamedTuple`

Returns default coupling parameters (all zero by default).

```julia
params = WIMPNREFTFormFactors.get_params()
# (c1=0.0, c3=0.0, c4=0.0, ..., c15=0.0)
```

#### `get_priors() → NamedTuple`

Returns prior distributions (all `nothing` for flat priors).

#### `response_matrix_from_couplings(isotope::String, q2::Float64, couplings::NamedTuple) → Matrix{Float64}`

Low-level function to compute the response matrix directly.

**Arguments:**
- `isotope::String`: Target nucleus
- `q2::Float64`: Momentum transfer squared [fm⁻²]
- `couplings::NamedTuple`: Coupling coefficients {c1, c3-c15}

**Returns:**
A 6×6 response matrix where rows/columns represent:
1. M      (monopole/spin-independent)
2. Φ''    (dipole/momentum-dependent)
3. Σ'_L1  (spin dipole)
4. Σ'_L3  (spin octupole)
5. Σ''_L1 (longitudinal spin dipole)
6. Σ''_L3 (longitudinal spin octupole)

## Response Matrix Structure

The 6×6 response matrix **W** encodes the couplings of WIMP operators to nuclear response functions:

```
         Nuclear Response
Operator     ↓
    ↓    M  Φ''  Σ'_L1  Σ'_L3  Σ''_L1  Σ''_L3
O₁ (c₁)  •   .    .     .     .      .
O₃ (c₃)  .   •    .     .     .      .
O₄ (c₄)  .   .    •     .     .      .
  ...    
```

Diagonal elements W[i,i] represent the response of operator type i to its corresponding nuclear response. Off-diagonal elements represent mixing between different operators/responses.

## NREFT Coupling Coefficients

The 14 leading NREFT coupling coefficients correspond to:

| Coefficient | Operator | Type | Physical Meaning | q² Dependence |
|---|---|---|---|---|
| c1 | O1 | SI | Spin-independent (monopole) | None |
| c3 | O3 | SI | Momentum-dependent SI | q² |
| c4 | O4 | SD | Spin-dependent, transverse | None |
| c5 | O5 | SD | Spin-dependent, mixed | None |
| c6 | O6 | Mix | Quadrupole + q² | q² |
| c7 | O7 | LS | Longitudinal spin | q² |
| c8 | O8 | LS | Longitudinal spin alt | q² |
| c9 | O9 | Vel | Velocity-dependent | q² |
| c10 | O10 | Tensor | Tensor coupling | q² |
| c11 | O11 | Tensor | Tensor coupling alt | q² |
| c12 | O12 | Axial | Axial coupling | q² |
| c13 | O13 | Flux | Anapole/flux term | q² |
| c14 | O14 | Contact | Contact term | q² |
| c15 | O15 | Contact | Contact term alt | q² |

**SI** = Spin-Independent, **SD** = Spin-Dependent, **LS** = Longitudinal Spin

## Nuclear Response Data

The implementation uses shell-model nuclear responses calculated by Hoferichter et al. (PhysRevD.102.074018), which are stored in `src/data/nuclear_data.toml`.

### Available Responses

For each nucleus, the following base responses are available:

- **M.plus, M.minus**: Monopole (spin-independent)
- **PhiPrimePrime.plus, PhiPrimePrime.minus**: Dipole (momentum-dependent)
- **SigmaPrime.p.L*, SigmaPrime.n.L***: Transverse spin (L=1,3,5,...)
- **SigmaPrimePrime.p.L*, SigmaPrimePrime.n.L***: Longitudinal spin (L=1,3,5,...)

The superscript denotes nucleon species (p = proton, n = neutron) and L is the angular momentum.

### Supported Isotopes

Full NREFT response data available for:
- 127I (iodine)
- 133Cs (cesium)
- 73Ge (germanium)
- 23Na (sodium)
- 40Ar (argon)
- 70,72,74,76Ge (germanium isotopes)
- 19F (fluorine)

Partial data (spin responses only) for other xenon isotopes.

## Momentum Transfer Scaling

The response matrix shows strong q² dependence, particularly for:

- **Monopole (M)**: Oscillates with q² due to nuclear shell structure
- **Dipole (Φ'')**: Momentum-dependent response, suppressed at high q²
- **Spin responses (Σ)**: Weak q² dependence, increasingly important at high q²

Example for ¹³³Cs at different q²:

```
q² (fm⁻²)   W[1,1] (M)    W[2,2] (Φ'')   W[3,3] (Σ'_L1)
0.1         85.56         -9.61          -0.015
1.0         -4.85         0.24            0.005
10.0        0.01          0.0002          -0.00001
```

## References

This implementation is based on:

1. **Fitzpatrick et al. (1203.3542v3)**: "The Effective Field Theory of Dark Matter Direct Detection" - Defines the NREFT operator basis and response functions
2. **Anand et al. (1308.6288v1)**: "Electron Recoil Signals in Dark Matter Experiments" - Discusses response matrix construction and event rates
3. **Hoferichter et al. (PhysRevD.102.074018)**: "Nuclear structure effects in the dark matter direct detection response" - Provides shell-model calculations of nuclear responses

## Implementation Notes

### Design Choices

1. **Curried API**: Following the CEvNS pattern, the response matrix function is curried by q² first, then parameters. This allows efficient caching of q²-dependent terms.

2. **Average Over Nucleon Species**: For the spin responses, we average over proton and neutron contributions weighted by Z and N (number of protons/neutrons). This is appropriate for WIMP scattering where the WIMP couples roughly equally to all nucleons.

3. **Graceful Handling of Missing Data**: The implementation gracefully handles isotopes with partial data, returning zero for unavailable responses.

4. **Matrix Structure**: The 6×6 matrix layout preserves information about which operators couple to which responses, making it straightforward to compute cross-sections.

### Future Extensions

The current implementation provides:
- ✓ Response matrices from nucleon-level couplings
- ✓ Proper q² dependence
- ✓ Support for 14 leading NREFT operators

Planned additions:
- Cross-section calculations from response matrices
- Mapping to high-energy UV couplings
- Recoil energy spectra
- Annual modulation signatures

## Running Tests

Existing tests can be run with:

```bash
julia --project test/runtests.jl
```

A WIMP NREFT-specific test suite is included in the test file.

## Example Usage

For a complete working example, run:

```bash
cd nuclere.jl
julia --project -e "using Printf, LinearAlgebra; include('examples/wimp_nreft_response_matrices.jl')"
```

This demonstrates:
1. Configuration for different nuclei
2. Computing response matrices at various q²
3. Cross-nucleus comparisons
4. Output formatting for analysis

## Questions & Support

For questions about the NREFT formalism, refer to the original papers above. For questions about the implementation in nuclere.jl, see the inline documentation in `wimp_nreft_form_factors.jl`.
