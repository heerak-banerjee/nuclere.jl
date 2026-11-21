# CEvNS Matching Layer

Quark-to-nucleon coupling matching for CEvNS calculations in nuclere.jl.

## Overview

This module separates quark-to-nucleon conversion from form factor calculations:
- **Matching**: Converts quark-level couplings to nucleon level (this module)
- **Form Factors**: Converts nucleon couplings to observables (parent directory)

This separation enables:
- Customizable matching physics independent of form factor implementation
- Use of different matching prescriptions with identical observables
- User-defined matching models without code modification

## Quick Start

### Standard Weak Charge Matching

```julia
using nuclere.CEvNSMatching

# Configure matching
config = WeakChargeMatching.configure(; block=:SM_Weak)

# User provides quark couplings
params = (CVu=1.0, CVd=1.0)

# Convert to nucleon weak charges
charges = config.response(params)
# charges.Qwp = 2*CVu + CVd = 3.0
# charges.Qwn = CVu + 2*CVd = 3.0
```

### Standard Axial Matching

```julia
# Configure matching with default hadronic inputs
config = AxialMatching.configure(; block=:SM_Weak)

# User provides quark axial couplings
params = (CAu=1.0, CAd=1.0, CAs=0.0)

# Convert to nucleon axial couplings
couplings = config.response(params)
# couplings.gAp = CAu*Δu_p + CAd*Δd_p + CAs*Δs_p
# couplings.gAn = CAu*Δu_n + CAd*Δd_n + CAs*Δs_n
```

### Custom Hadronic Inputs

```julia
# Use different hadronic matrix elements
custom_had = (
    Δu_p=0.78, Δd_p=-0.22, Δs_p=-0.1,
    Δu_n=-0.22, Δd_n=0.78, Δs_n=-0.1
)

config = AxialMatching.configure_custom(; hadronic_params=custom_had)
result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
```

## Module Structure

### matching.jl (Coordinator)

Main module that imports and exports matching prescriptions.

```julia
module CEvNSMatching
  - WeakChargeMatching
  - AxialMatching
end
```

### weak_charge_matching.jl

Converts quark vector couplings to nucleon-level weak charges.

**Core function**: `weak_charges(; CVu, CVd) → (Qwp, Qwn)`

**Physics**: Isospin symmetry in Standard Model
- Proton (u,u,d): Qwp = 2×CVu + CVd
- Neutron (u,d,d): Qwn = CVu + 2×CVd

**APIs**:
- `weak_charges()` — Core function
- `configure()` — Integration with form factors
- `configure_with_errors()` — With uncertainty propagation

### axial_matching.jl

Converts quark axial couplings to nucleon axial couplings.

**Core function**: `axial_couplings(; CAu, CAd, CAs, Δu_p, Δd_p, Δs_p, Δu_n, Δd_n, Δs_n) → (gAp, gAn)`

**Physics**: Combines quark couplings with nucleon spin content
- gAp = CAu×Δu_p + CAd×Δd_p + CAs×Δs_p
- gAn = CAu×Δu_n + CAd×Δd_n + CAs×Δs_n

**APIs**:
- `axial_couplings()` — Core function
- `configure()` — Standard with default hadronic inputs
- `configure_custom()` — With user-provided hadronic inputs
- `configure_with_errors()` — With uncertainty propagation

## Design Principles

### 1. Type-Generic Implementation

All functions use `::Real` to preserve automatic differentiation:

```julia
function weak_charges(; CVu::Real, CVd::Real)
    # Works with Float64, ForwardDiff.Dual, arrays, etc.
    return (Qwp=2*CVu + CVd, Qwn=CVu + 2*CVd)
end
```

Compatible with:
- **ForwardDiff.jl**: Gradient computation
- **Zygote.jl**: Reverse-mode AD
- **Enzyme.jl**: LLVM-based AD
- **MC engines**: BAT.jl parameter scanning
- **Optimizers**: Optimization.jl gradient methods

### 2. No Global State

All parameters passed explicitly:

```julia
# ✓ Good: Explicit parameters
result = axial_couplings(; CAu, CAd, CAs, Δu_p, Δd_p, Δs_p, Δu_n, Δd_n, Δs_n)

# ✗ Bad (not done): Global registry
# result = axial_couplings(CAu, CAd, CAs)  # Loads Δq from global state
```

Benefits:
- Thread-safe: Multiple independent calculations
- Testable: Pure functions
- Debuggable: Data flow visible in signatures

### 3. Composable Configuration Pattern

```julia
config = SomeMatching.configure(; params...)
# Returns: (params, priors, response)
# response(user_params) → converted_params
```

Compatible with:
- Form factors: `form_factor.response(q2)(config.response(params))`
- BAT.jl: Priors automatically extracted
- Bayesian updates: Parameters easily extended

### 4. Separation of Concerns

Matching ≠ Form Factors:
- **Matching**: Quark → Nucleon (this module)
- **Form Factors**: Nucleon → Observables (parent directory)

Users can:
- Change matching without changing form factors
- Use same form factor with different matching prescriptions
- Extend matching without understanding form factor internals

## Adding Custom Matching Prescriptions

Users can add new matching models by creating a module following the standard pattern:

### Step 1: Create Module

File: `src/form_factors/cevns/matching/my_matching.jl`

```julia
module MyMatching
export configure

function configure(; custom_param::String)
    # Load your custom data or implement custom logic
    
    return (
        params = ...,
        priors = ...,
        response = params -> my_matching_function(params),
        hadronic_params = ...  # Optional
    )
end
end # module MyMatching
```

### Step 2: Export from Main Module

File: `src/form_factors/cevns/matching/matching.jl`

```julia
include("my_matching.jl")
export MyMatching
```

### Step 3: Use

```julia
using nuclere.CEvNSMatching
config = MyMatching.configure(; custom_param="data.dat")
result = config.response((param1=1.0, param2=2.0))
```

## Integration with Form Factors

The matching layer is designed to work seamlessly with form factors:

```julia
# Step 1: Configure matching
match_config = AxialMatching.configure(; block=:SM_Weak)

# Step 2: Configure form factor
ff_config = AxialFormFactor.configure("Xe-131"; include_delta=true)

# Step 3: Compute observable
q2 = 0.01  # fm^-2
quark_params = (CAu=1.0, CAd=1.0, CAs=0.0)

nucleon_couplings = match_config.response(quark_params)
ff = ff_config.response(q2)
observable = ff((params=ff_config.params, 
                 gAp=nucleon_couplings.gAp, 
                 gAn=nucleon_couplings.gAn))
```

## Backward Compatibility

The matching layer is **opt-in** and **non-breaking**:
- Existing form factor APIs unchanged
- Quark registry still available (not deprecated yet)
- Matching layer available for those who want it

Future phase: Optional parameter `use_matching=true/false` in form factor configuration.

## Current State

### Implemented ✓
- `WeakChargeMatching.weak_charges()` core function
- `AxialMatching.axial_couplings()` core function
- Configuration APIs for both
- Support for custom hadronic inputs
- Type-generic AD-compatible implementations
- Complete documentation

### Next Steps
- Load quark couplings from registry
- Load hadronic inputs from registry  
- Integration with `cevns_form_factors.jl`
- Unit and integration testing

## References

- **Physics Documentation**: See `wiki/physics-guide.md` for nuclear physics background
- **Architecture and Design**: See `wiki/architecture.md` for overall design principles
- **Matching Prescription Details**: See docstrings in module source files
- **Hadronic Matrix Elements**: Data files in `data/hadronic/nucleon/`
- **Form Factors**: See parent directory `../` for form factor implementations
- **User Guide**: See `wiki/user-guide.md` for integration examples

## Questions?

For detailed architecture decisions:
- Module docstrings contain high-level overview
- Function docstrings describe parameters and physics
- See `wiki/architecture.md` for design principles
- See `wiki/physics-guide.md` for physics background

## License

Same as nuclere.jl
