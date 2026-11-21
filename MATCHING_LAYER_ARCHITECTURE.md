# CEvNS Matching Layer Architecture

**Status**: Initial implementation ✓ | Integration pending

## Overview

The `/cevns/matching/` module provides a **separation of concerns** between:
1. **Quark-to-nucleon conversion** (matching layer) — handled here
2. **Nucleon-to-observable** (form factors) — handled in parent directory

This refactoring achieves several goals:
- **Modularity**: Users can plug in different matching prescriptions without modifying form factors
- **Extensibility**: New matching methods can be added as separate modules
- **Clarity**: Physics of quark→nucleon conversion is explicit and isolated
- **Future-proof**: Enables eventual removal of quark registry/TOML global state

## Current Architecture

### Directory Structure

```
src/form_factors/cevns/
├── matching/
│   ├── matching.jl              # Main module (coordinates matching prescriptions)
│   ├── weak_charge_matching.jl  # Quark CVu,CVd → Nucleon Qwp,Qwn
│   └── axial_matching.jl        # Quark CAu,CAd,CAs → Nucleon gAp,gAn
├── axial_form_factor.jl         # Form factor (nucleon-level only, eventually)
├── weak_form_factor.jl          # Form factor (nucleon-level only, eventually)
├── charge_form_factor.jl        # Form factor (no quark coupling involved)
└── cevns_form_factors.jl        # Orchestration (needs updating for matching)
```

### Module Hierarchy

```
CEvNSMatching                   [NEW: Top-level coordination]
├── WeakChargeMatching          [NEW: CVu,CVd → Qwp,Qwn]
└── AxialMatching               [NEW: CAu,CAd,CAs → gAp,gAn]

CEvNSFormFactors                [EXISTING: Orchestration layer]
├── WeakFormFactor              [EXISTING: Accepts Qwp,Qwn]
├── AxialFormFactor             [EXISTING: Accepts gAp,gAn]
├── ChargeFormFactor            [EXISTING: No quark coupling]
└── CEvNSQuarkRegistry          [TO BE DEPRECATED: Global quark state]
```

## Matching Layer API

### WeakChargeMatching

**Purpose**: Convert quark vector couplings to nucleon weak charges

```julia
# Core function (type-generic for AD compatibility)
Qwp, Qwn = WeakChargeMatching.weak_charges(; CVu=1.0, CVd=1.0)

# Configuration for use with existing infrastructure
config = WeakChargeMatching.configure(; block=:SM_Weak)
# Returns: (params, priors, response)
# response(params) → (Qwp, Qwn)
```

**Physics**: Assumes isospin symmetry in Standard Model
- Proton (u,u,d): Qwp = 2×CVu + CVd
- Neutron (u,d,d): Qwn = CVu + 2×CVd

### AxialMatching

**Purpose**: Convert quark axial couplings to nucleon axial couplings

```julia
# Core function (type-generic)
gAp, gAn = AxialMatching.axial_couplings(;
    CAu=1.0, CAd=1.0, CAs=0.0,
    Δu_p=0.75, Δd_p=-0.25, Δs_p=-0.1,
    Δu_n=-0.25, Δd_n=0.75, Δs_n=-0.1
)

# Standard configuration (loads default hadronic inputs)
config = AxialMatching.configure(; block=:SM_Weak)

# Custom configuration (user-provided hadronic inputs)
custom_had = (Δu_p=0.78, Δd_p=-0.22, Δs_p=-0.1,
              Δu_n=-0.22, Δd_n=0.78, Δs_n=-0.1)
config = AxialMatching.configure_custom(; hadronic_params=custom_had)
```

**Physics**: Combines quark axial couplings with nucleon spin content
- gAp = CAu×Δu_p + CAd×Δd_p + CAs×Δs_p
- gAn = CAu×Δu_n + CAd×Δd_n + CAs×Δs_n

Hadronic parameters (Δq) represent quark spin contributions to nucleon spin,
obtained from experiments or lattice QCD.

## Integration Path (Phased Approach)

### Phase 1: Initial Setup ✓ DONE
- Create `/cevns/matching/` directory
- Implement `WeakChargeMatching` and `AxialMatching` modules
- Design `configure()` API compatible with existing infrastructure
- Document extension points for user-defined matching

### Phase 2: Gradual Integration (NEXT)
- Update `CEvNSFormFactors` to optionally use matching layer
- Keep existing quark registry paths for backward compatibility
- Allow users to choose: `use_matching=true/false`
- Verify parameter propagation and AD compatibility

### Phase 3: User Extensibility (FUTURE)
- Document how to add custom matching prescriptions
- Create template/example for new matching modules
- Support user-specific hadronic input conventions

### Phase 4: Cleanup (FUTURE)
- Deprecate quark registry when matching layer is fully integrated
- Remove `quark_couplings.toml` and `quark_registry.jl`
- Simplify `cevns_form_factors.jl`

## Design Decisions

### 1. Separate Matching Functions vs. Integrated Approach

**Decision**: Separate matching into own module

**Rationale**:
- Form factors concern how couplings produce observables
- Matching concerns how to get couplings from theory
- These are orthogonal concerns with different user customization points

### 2. Configuration Tuple Pattern

**Decision**: Follow existing `configure() → (params, priors, response)` pattern

**Rationale**:
- Consistent with form factors and nuclear responses
- Composable: form factors call matching directly
- Supports BAT.jl forward models with explicit priors

### 3. Type-Generic Implementation

**Decision**: Use `::Real` without specializing on Float64

**Rationale**:
- Preserves automatic differentiation (ForwardDiff, Zygote)
- Works with scalar floats, arrays, dual numbers
- Required for use with MC engines and optimizers

### 4. Explicit Parameter Passing

**Decision**: No global state; all parameters explicit

**Rationale**:
- Thread-safe: multiple independent calculations in parallel
- Testable: pure functions with no hidden dependencies
- Debuggable: data flow is visible in call signature

### 5. Baked-in Hadronic Inputs

**Decision**: Hadronic inputs baked into response function closure

**Rationale**:
- Separates quark (user-tunable) from hadronic (fixed for given experiment)
- Reduces parameter explosion in BAT.jl priors
- Enables `configure_custom()` for alternative prescriptions

## Usage Example: Integration with Form Factors

```julia
using nuclere

# Configure matching
axial_config = CEvNSMatching.AxialMatching.configure(; block=:SM_Weak)

# User provides quark-level couplings
quark_params = (CAu=1.05, CAd=1.00, CAs=-0.1)

# Match to nucleon level
nucleon_couplings = axial_config.response(quark_params)
# nucleon_couplings.gAp ≈ 0.75*1.05 - 0.25*1.00 - 0.1*(-0.1) = ...

# Use nucleon couplings in form factor
form_factor_config = AxialFormFactor.configure("Xe-131")
form_factor = form_factor_config.response(q2=0.01)

# Call form factor with nucleon couplings
FW = form_factor((q2=0.01, params=..., gAp=nucleon_couplings.gAp, gAn=nucleon_couplings.gAn))
```

## Extension Points for Users

### Adding Custom Matching Prescriptions

Users can create new matching modules by:

1. **Create file** `src/form_factors/cevns/matching/custom_matching.jl`:
   ```julia
   module CustomMatching
   export configure
   
   function configure(; hadronic_input_source::String)
       # Load custom hadronic inputs
       hadronic = load_custom_data(hadronic_input_source)
       
       return (
           params = ...,
           priors = ...,
           response = params -> custom_matching_logic(params, hadronic),
           hadronic_params = hadronic
       )
   end
   end # module CustomMatching
   ```

2. **Export from `matching.jl`**:
   ```julia
   include("custom_matching.jl")
   export CustomMatching
   ```

3. **Use**:
   ```julia
   config = CEvNSMatching.CustomMatching.configure(; hadronic_input_source="file.dat")
   ```

## Placeholder TODOs

The matching layer currently has three integration points pending:

1. **Quark Registry Loading** (all matching modules)
   - Currently: `quark_params = (CAu=1.0, CAd=1.0, CAs=0.0)`
   - TODO: Load from `CEvNSQuarkRegistry.fetch(String(block))`

2. **Hadronic Data Loading** (AxialMatching)
   - Currently: Hardcoded placeholder values
   - TODO: Load from `FormFactorInputs.hadronic_data(:axial_charges)`

3. **CEvNSFormFactors Integration**
   - Currently: `cevns_form_factors.jl` still uses quark registry directly
   - TODO: Optional parameter `use_matching=true` to route through matching layer

## Backward Compatibility

The current implementation is **non-breaking**:
- Existing form factor APIs unchanged
- Matching layer available as opt-in functionality
- Quark registry still functional (not removed)
- Full integration will follow phased approach with deprecation warnings

## Related Issues & PRs

- Implements: Separation of quark→nucleon matching from form factor calculations
- Enables: User-defined matching prescriptions
- Prepares for: Eventual removal of quark registry global state
- Part of: Broader CEvNS module refactoring

## Testing Strategy

(To be implemented in Phase 2)

1. **Unit tests**: Each matching function with known inputs/outputs
2. **Integration tests**: Matching → form factors → observables
3. **AD tests**: Verify gradient compatibility with ForwardDiff, Zygote
4. **Performance tests**: MC engine scanning over parameter space
5. **Comparison tests**: Against legacy form factor APIs

## Documentation

Each matching module includes:
- **Module docstring**: Overall purpose and philosophy
- **Function docstrings**: Detailed parameter descriptions and physics
- **Example code**: Basic usage patterns
- **Physics notes**: Background theory and assumptions
