# Architecture Guide

This document describes the design principles, data flow, and extension mechanisms in Nuclere.jl.

## Design Philosophy

### 1. Separation of Concerns

The library is organized into three distinct layers:

```
Quark-Level Physics
       ↓
   MATCHING LAYER (quark → nucleon)
       ↓
Nucleon-Level Physics
       ↓
 FORM FACTORS (nucleon → observable)
       ↓
  RESPONSE MATRICES (observable → cross-section)
       ↓
Experimentally Measurable Observables
```

Each layer:
- Has well-defined inputs and outputs
- Can be tested independently
- Can be extended or replaced without affecting others

### 2. Type Genericity

All functions use `::Real` type constraints instead of `::Float64`:

```julia
# This works with Float64, ForwardDiff.Dual, Zygote.TracedReal, etc.
function response(q::Real)::Real
    return q^2
end
```

**Benefits**:
- Automatic differentiation compatible
- No separate AD-aware versions needed
- Gradients computed transparently
- Works with optimizers and samplers

### 3. Stateless Computation

All parameters passed explicitly; no global state:

```julia
# GOOD: Parameters explicit
result = config.response(q)(params)

# BAD: Hidden global state (not done in this library)
# set_global_params(params)
# result = compute(q)
```

**Benefits**:
- Thread-safe
- Reproducible
- Composable
- Testable

### 4. Configuration-Based API

All public modules use a consistent configuration pattern:

```julia
config = Module.configure(; isotope=..., kwargs...)
# Returns: (params, priors, response) or (params, priors, assets, response_matrices)

result = config.response(q)(params)  # Curried for flexibility
```

**Benefits**:
- Uniform API across modules
- Easy to integrate with BAT.jl samplers
- Enables functional composition
- Type information preserved

## Data Flow

### CEvNS Form Factors

```
Quark-level couplings (CVu, CVd, CAu, CAd, CAs)
            ↓
    [MATCHING LAYER]
    WeakChargeMatching → (Qwp, Qwn)
    AxialMatching → (gAp, gAn)
            ↓
Nucleon-level couplings (Qwp, Qwn, gAp, gAn)
            ↓
    [FORM FACTORS]
    ChargeFormFactor
    AxialFormFactor
    WeakFormFactor
            ↓
CEvNS form factors F(q)
```

### WIMP NREFT Response Matrices

```
Nucleon-level couplings (c1_p, c1_n, c3_p, c3_n, ...)
            ↓
    [RESPONSE MATRICES]
    WIMPNREFTFormFactors.configure
            ↓
Nuclear response functions W(q²)
(M00, M01, M11, Phi00, Sigma00, ...)
            ↓
WIMP-nucleus scattering cross-sections
```

## Module Organization

### Core Modules

#### `Nuclere.jl` (Main Module)

- Entry point for the library
- Exports all public APIs
- Dispatches to submodules based on data type (registry pattern)
- Maintains backward compatibility

```julia
# High-level API
load(::NuclearData, path)
configure(::CEvNSFormFactorLayer; kwargs...)
configure(::WIMPNREFTFormFactors; kwargs...)
```

#### `data_registry.jl` (Data Management)

Provides registry system for nuclear and hadronic data:

```
DataRegistry (abstract)
├── NuclearData
└── HadronicData

Operations: load, unload, add, edit, remove, list, fetch, fetch_list
Backend: TOML files in data/ directory
```

#### `form_factors/` (Form Factor Computation)

Organized by physics process:

```
form_factors/
├── spin_factors.jl              # Spin structure utilities
├── form_factor_inputs.jl        # Shared utilities and data loading
├── cevns/                       # CEvNS module
│   ├── matching/               # Quark-to-nucleon conversion
│   │   ├── weak_charge_matching.jl
│   │   ├── axial_matching.jl
│   │   └── README.md
│   ├── charge_form_factor.jl
│   ├── axial_form_factor.jl
│   ├── weak_form_factor.jl
│   ├── cevns_form_factors.jl
│   └── quark_registry.jl
└── wimp_nreft/
    └── wimp_nreft_form_factors.jl
```

**CEvNS Submodule**:
- **ChargeFormFactor**: Vector form factor from nucleon charge
- **AxialFormFactor**: Spin form factor from nucleon axial charge
- **WeakFormFactor**: Combined charge+axial weak form factor
- **CEvNSFormFactors**: Top-level orchestration
- **Matching Layer**: Quark→nucleon conversion
  - **WeakChargeMatching**: CVu,CVd → Qwp,Qwn
  - **AxialMatching**: CAu,CAd,CAs → gAp,gAn

**WIMP NREFT Submodule**:
- **WIMPNREFTFormFactors**: Nuclear response matrices for 28 NREFT operators

#### `parameterisations/` (Nuclear Response)

```
parameterisations/
└── nuclear_response.jl    # Low-energy response parameterization
```

Encodes momentum transfer dependence of nuclear responses.

## Matching Layer

### Purpose

Converts physics at high energies (quark-level) to low energies (nucleon-level) using hadronic matrix elements.

### Design

```
configure() API
    ↓
(params, priors, response)
    ↓
response function closes over hadronic matrix elements
    ↓
Quark couplings → Nucleon couplings
```

### Extension Mechanism

Add new matching prescriptions by creating new modules in `src/form_factors/cevns/matching/`:

**File**: `src/form_factors/cevns/matching/my_matching.jl`

```julia
module MyMatching

function configure(; block=:SM_Weak, custom_param=1.0)
    # Hadronic inputs
    hadronic_params = get_hadronic_data()
    
    # Configuration API
    params = (c1=1.0, c2=0.5)
    priors = (c1=Normal(0, 1), c2=Normal(0, 1))
    
    function response(input)
        # Conversion logic
        return convert_to_nucleon_level(input, hadronic_params)
    end
    
    return (params=params, priors=priors, response=response)
end

export configure

end
```

Then add to `src/form_factors/cevns/matching/matching.jl`:

```julia
include("my_matching.jl")
export MyMatching
```

And export from `src/Nuclere.jl`:

```julia
export MyMatching
```

## Form Factor Architecture

### Configuration Pattern

All form factor modules follow:

```julia
config = Module.configure(; isotope="133Cs", kwargs...)
# Returns:
# (
#     params = (...),              # Default coupling values
#     priors = (...),              # Prior distributions
#     response = function(q)(couplings) → value
# )
```

### Type-Generic Implementation

Example from `axial_form_factor.jl`:

```julia
function axial_form_factor(
    q::Real,
    gA::Real,
    nuclear_data::NamedTuple
)::Real
    # Type preserved through computation
    q2 = q^2
    return gA * nuclear_response(q2, nuclear_data)
end
```

**Why `::Real`?**
- Works with Float64 (direct computation)
- Works with ForwardDiff.Dual (automatic differentiation)
- Works with Zygote TracedReal (reverse AD)
- No special handling needed

## Data Storage

### TOML Format

Data stored in human-readable TOML files:

```toml
[isotope.133Cs]
Z = 55
A = 133
N = 78
b = 5.0
source = "Anand et al. 2014"

[isotope.133Cs.nuclear_response]
M00 = [params...]
M11 = [params...]
# etc.
```

### Registry Access

```julia
# Load data
nuclear_data = NuclearData()
load(nuclear_data, "data/nuclear/isotopes.toml")

# Fetch specific isotope
cs133 = fetch(nuclear_data, "133Cs")

# Access fields
println(cs133.Z)  # 55
println(cs133.A)  # 133
```

### Adding New Data

1. Create TOML file in `data/nuclear/` or `data/hadronic/`
2. Load via registry API
3. Use in form factors or matching

## Testing Strategy

### Unit Tests

Test individual functions in isolation:

```julia
# Test: weak charges conversion
Qwp, Qwn = WeakChargeMatching.weak_charges(CVu=0.5, CVd=-0.3)
@test Qwp ≈ 0.7
@test Qwn ≈ -0.1
```

### Integration Tests

Test multiple modules together:

```julia
# Test: quark to form factor pipeline
config = CEvNSFormFactors.configure(isotope="133Cs")
FF = config.response(0.1)((CVu=0.5, CVd=-0.3))
@test 0 < FF < 1  # Physical bounds
```

### AD Tests

Verify automatic differentiation works:

```julia
using ForwardDiff

config = CEvNSFormFactors.configure(isotope="133Cs")

# Check gradient computation
grad = ForwardDiff.gradient(
    p -> config.response(0.1)(p),
    [0.5, -0.3]
)
@test all(isfinite.(grad))
```

## Performance Considerations

### Caching

Configuration includes all nuclear data:

```julia
# EFFICIENT: Configure once
config = CEvNSFormFactors.configure(isotope="133Cs")

# Then use many times with different q and couplings
for q in q_values
    for params in param_grid
        FF = config.response(q)(params)
    end
end
```

### Type Stability

All functions are type-stable:

```julia
# Type preserved: Float64 → Float64
result = response(1.0::Float64)::Float64

# Type preserved: Dual → Dual
result = response(Dual(1.0, 1.0))::Dual
```

### Vectorization

For batch operations, use Julia's broadcasting:

```julia
using Statistics

# Vectorized computation
FF_values = [config.response(q)(params) for q in qs]
mean_FF = mean(FF_values)
```

## Integration with Existing Tools

### BAT.jl (Bayesian Analysis)

```julia
config = WIMPNREFTFormFactors.configure(isotope="Xe129")

# Use built-in priors
posterior = PosteriorMeasure(config.priors, likelihood_function)

# Sample
samples, info = bat_sample(posterior, MCMCSampleGenerator())
```

### ForwardDiff.jl (AD)

```julia
using ForwardDiff

config = CEvNSFormFactors.configure(isotope="133Cs")

# Automatic gradients
grad = ForwardDiff.gradient(
    p -> config.response(0.1)(p),
    initial_params
)
```

### Optim.jl (Optimization)

```julia
using Optim

result = optimize(
    p -> negative_loglike(config, p),
    initial_params,
    LBFGS()
)
```

## Extension Points

### 1. Custom Matching Prescriptions

Add new module in `src/form_factors/cevns/matching/`.

**When**: New model for quark→nucleon conversion

### 2. Custom Form Factors

Extend `form_factors/cevns/` with new form factor type.

**When**: New form factor beyond charge/axial/weak

### 3. Custom Hadronic Data

Add TOML files in `data/hadronic/`.

**When**: Updated hadronic matrix elements from lattice or experiment

### 4. Custom Nuclear Data

Add TOML files in `data/nuclear/`.

**When**: New isotopes or updated response functions

## Backward Compatibility

The design maintains full backward compatibility:

- **Old APIs unchanged**: Existing code continues to work
- **New features opt-in**: Matching layer is optional
- **Data updates non-breaking**: New data loaded via registry
- **Extension non-invasive**: New modules added without modifying core

## Performance Profiling

For performance-critical code:

```julia
using BenchmarkTools

config = CEvNSFormFactors.configure(isotope="133Cs")

@time FF = config.response(0.1)((CVu=0.5, CVd=-0.3))

@benchmark config.response($q)($params) setup=(q=rand(); params=(CVu=rand(), CVd=rand()))
```

## References

- [User Guide](user-guide.md) - Common workflows
- [API Reference](api-reference.md) - Function signatures
- [Physics Guide](physics-guide.md) - Physics background
