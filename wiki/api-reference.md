# API Reference

Complete reference documentation for all public APIs in Nuclere.jl.

## Module: CEvNSFormFactors

**Location**: `src/form_factors/cevns/cevns_form_factors.jl`

**Purpose**: Coherent elastic neutrino-nucleus scattering form factors from quark-level and nucleon-level couplings.

### configure

Configures the form factor calculator for a target nucleus.

**Signature**:
```julia
configure(; isotope::String, interaction::Symbol=:charge, kwargs...) → NamedTuple
```

**Arguments**:
- `isotope::String` - Target nucleus identifier (e.g., "133Cs", "Xe129", "Pb207")
- `interaction::Symbol` - Type of interaction: `:charge`, `:axial`, `:weak_charge`
- Additional kwargs passed to form factor implementation

**Returns**: Configuration tuple `(params, priors, response)`
- `params::NamedTuple` - Default coupling values
- `priors::NamedTuple` - Prior distributions for Bayesian analysis
- `response::Function` - Curried function: `(q) → (couplings) → form_factor::Real`

**Example**:
```julia
config = CEvNSFormFactors.configure(isotope="133Cs", interaction=:charge)
q = 0.1  # GeV
FF = config.response(q)((CVu=0.5, CVd=-0.3))
```

**Type-Generic**: Returns preserve type through entire pipeline, enabling AD compatibility.

---

## Module: WIMPNREFTFormFactors

**Location**: `src/form_factors/wimp_nreft/wimp_nreft_form_factors.jl`

**Purpose**: WIMP nonrelativistic effective field theory (NREFT) nuclear response matrices.

### configure

Configures the WIMP NREFT calculator for a target nucleus.

**Signature**:
```julia
configure(; isotope::String, kwargs...) → NamedTuple
```

**Arguments**:
- `isotope::String` - Target nucleus identifier (e.g., "Xe129", "Xe131", "Ge73")

**Returns**: Configuration tuple `(params, priors, assets, response_matrices)`
- `params::NamedTuple` - Default coupling coefficients (28 NREFT operators)
- `priors::NamedTuple` - Prior distributions
- `assets::NamedTuple` - Loaded nuclear data and response parameterizations
- `response_matrices::Function` - Curried function: `(q2) → (couplings) → W::NamedTuple`

**Example**:
```julia
config = WIMPNREFTFormFactors.configure(isotope="Xe129")
q2 = 0.01  # GeV²
W = config.response_matrices(q2)((c1_p=1.0, c1_n=1.0, ...))
# W.M00, W.M01, W.M11, W.Phi00, W.Sigma00, ...
```

### Response Matrix Components

The response matrix `W` is a named tuple containing:

| Component | Type | Description |
|-----------|------|-------------|
| `M00` | `Real` | Spin-independent isoscalar response (c1) |
| `M01` | `Real` | Interference between c1 and c3 responses |
| `M11` | `Real` | Spin-independent isovector response (c3) |
| `Phi00` | `Real` | Spin-dependent isoscalar response (c5, c8, c11) |
| `Sigma00` | `Real` | Spin-dependent isoscalar response (c4, c6) |
| `Sigma01` | `Real` | Interference in spin-dependent |
| `Sigma11` | `Real` | Spin-dependent isovector response (c7, c9, c10) |
| Plus 2-nucleon (n,p) contributions | - | Cross-nucleon matrix elements |

**Physics**: Each component couples to different NREFT operators. See [Physics Guide](physics-guide.md) for details.

---

## Module: WeakChargeMatching

**Location**: `src/form_factors/cevns/matching/weak_charge_matching.jl`

**Purpose**: Convert quark-level vector couplings to nucleon-level weak charges.

### weak_charges

Direct conversion from quark to nucleon level.

**Signature**:
```julia
weak_charges(; CVu::Real, CVd::Real) → (Qwp::Real, Qwn::Real)
```

**Arguments**:
- `CVu::Real` - Quark-level up-quark vector coupling
- `CVd::Real` - Quark-level down-quark vector coupling

**Returns**: Nucleon-level weak charges
- `Qwp::Real` - Proton weak charge = `2*CVu + CVd`
- `Qwn::Real` - Neutron weak charge = `CVu + 2*CVd`

**Physics**: Neutrino coupling to quarks proceeds through Z boson exchange. The weak charges represent the coherent sum over all quarks in the nucleus.

**Example**:
```julia
Qwp, Qwn = WeakChargeMatching.weak_charges(CVu=0.5, CVd=-0.3)
# Qwp = 0.7, Qwn = -0.1
```

**Type-Generic**: Works with `Float64`, `ForwardDiff.Dual`, or any `Real` subtype.

### configure

Configuration API matching form factor pattern.

**Signature**:
```julia
configure(; block::Symbol=:SM_Weak) → NamedTuple
```

**Returns**: Configuration tuple `(params, priors, response)`
- `params::NamedTuple` - Default quark couplings
- `priors::NamedTuple` - Prior distributions
- `response::Function` - Quark to nucleon conversion

**Example**:
```julia
config = WeakChargeMatching.configure(block=:SM_Weak)
params = config.params  # (CVu=..., CVd=...)
Qwp, Qwn = config.response((CVu=0.5, CVd=-0.3))
```

---

## Module: AxialMatching

**Location**: `src/form_factors/cevns/matching/axial_matching.jl`

**Purpose**: Convert quark-level axial couplings to nucleon-level axial charges using hadronic matrix elements.

### axial_couplings

Direct conversion using provided hadronic matrix elements.

**Signature**:
```julia
axial_couplings(;
    CAu::Real, CAd::Real, CAs::Real,
    Δu_p::Real, Δd_p::Real, Δs_p::Real,
    Δu_n::Real, Δd_n::Real, Δs_n::Real
) → (gAp::Real, gAn::Real)
```

**Arguments**:
- `CAu, CAd, CAs` - Quark-level axial couplings
- `Δu_p, Δd_p, Δs_p` - Proton hadronic matrix elements (nucleon structure)
- `Δu_n, Δd_n, Δs_n` - Neutron hadronic matrix elements

**Returns**: Nucleon-level axial charges
- `gAp::Real` = `CAu*Δu_p + CAd*Δd_p + CAs*Δs_p`
- `gAn::Real` = `CAu*Δu_n + CAd*Δd_n + CAs*Δs_n`

**Physics**: The hadronic matrix elements encode nucleon spin structure from lattice QCD or other calculations. Default values from nucleon structure data.

**Example**:
```julia
gAp, gAn = AxialMatching.axial_couplings(
    CAu=1.0, CAd=1.0, CAs=0.0,
    Δu_p=0.84, Δd_p=-0.43, Δs_p=-0.08,
    Δu_n=-0.43, Δd_n=0.84, Δs_n=-0.08
)
```

### configure

Configuration API with default hadronic matrix elements.

**Signature**:
```julia
configure(; block::Symbol=:SM_Weak) → NamedTuple
```

**Returns**: Configuration tuple with default hadronic inputs baked in.

**Example**:
```julia
config = AxialMatching.configure(block=:SM_Weak)
gAp, gAn = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
```

### configure_custom

Configuration API with custom hadronic matrix elements.

**Signature**:
```julia
configure_custom(; hadronic_params::NamedTuple) → NamedTuple
```

**Arguments**:
- `hadronic_params::NamedTuple` - Custom hadronic matrix elements:
  ```julia
  (Δu_p=0.84, Δd_p=-0.43, Δs_p=-0.08,
   Δu_n=-0.43, Δd_n=0.84, Δs_n=-0.08)
  ```

**Returns**: Configuration tuple with custom hadronic inputs.

**Example**:
```julia
config = AxialMatching.configure_custom(
    hadronic_params=(Δu_p=0.84, Δd_p=-0.43, Δs_p=-0.08,
                     Δu_n=-0.43, Δd_n=0.84, Δs_n=-0.08)
)
gAp, gAn = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
```

---

## Module: NuclearResponses

**Location**: `src/parameterisations/nuclear_response.jl`

**Purpose**: Low-energy nuclear response parameterizations and form factors.

### configure

Configures nuclear response from nuclear data or spin channel.

**Signature**:
```julia
configure(;
    dataset::Union{Nothing, DataSet}=nothing,
    isotope::String="",
    response::Symbol=:M00,
    channel::Symbol=:SI,
    b::Real=5.0  # nuclear radius
) → response_function
```

**Arguments**:
- `dataset` or (`isotope`, `response`) - Nuclear response dataset
- `channel` - Spin configuration when constructing from parameterization
- `b` - Nuclear radius (fm) for form factor calculations

**Returns**: Response function `(q2::Real) → response_value::Real`

**Physics**: Encodes nuclear structure effects through momentum-transfer dependence.

---

## Module: DataRegistry

**Location**: `src/data_registry.jl`

**Purpose**: Management system for nuclear and hadronic data stored in TOML format.

### NuclearData

Manage nuclear structure data (isotopes, response functions).

**API**:
```julia
load(::NuclearData, path::String)              # Load data from TOML
unload(::NuclearData)                           # Clear from memory
add(::NuclearData, args...; kwargs...)          # Add new data
edit(::NuclearData, args...; kwargs...)         # Modify existing
remove(::NuclearData, args...)                  # Delete data
list(::NuclearData, [filter])                   # List available data
fetch(::NuclearData, isotope, response)         # Get specific data
fetch_list(::NuclearData, [filter])             # Get list of data
```

**Example**:
```julia
nuclear_data = NuclearData()
load(nuclear_data, "data/nuclear/isotopes.toml")
isotope_data = fetch(nuclear_data, "133Cs")
```

### HadronicData

Manage hadronic matrix elements (nucleon structure).

**API**: Same as `NuclearData`

**Example**:
```julia
hadronic_data = HadronicData()
load(hadronic_data, "data/hadronic/nucleon.toml")
axial_charges = fetch(hadronic_data, "axial_charges")
```

---

## Module: FormFactorInputs

**Location**: `src/form_factors/form_factor_inputs.jl`

**Purpose**: Shared utilities for form factor configuration and nuclear data loading.

### hadronic_data

Retrieve hadronic matrix elements.

**Signature**:
```julia
hadronic_data(type::Symbol; source::String="default") → NamedTuple
```

**Arguments**:
- `type` - Type of hadronic data: `:axial_charges`, `:gA`, etc.
- `source` - Which dataset to use

**Returns**: Named tuple with hadronic parameters

**Example**:
```julia
params = hadronic_data(:axial_charges, source="default")
# params.Δu_p, params.Δd_p, params.Δs_p, ...
```

---

## Configuration Pattern

All public APIs follow a consistent configuration pattern:

```julia
config = SomeModule.configure(; isotope="133Cs", kwargs...)

# Returns named tuple with structure:
# config = (
#     params = (...),           # Default parameter values
#     priors = (...),           # Prior distributions (BAT.jl compatible)
#     response = function       # Curried response function (optional: assets)
# )

# Usage pattern:
result = config.response(q)(params)  # or config.response_matrices(q2)(params)
```

This enables:
- **Uniform API** across all modules
- **Easy integration** with Bayesian samplers (via `priors`)
- **Functional composition** (curried response functions)
- **Type genericity** for AD compatibility

---

## Type Conventions

All functions use `::Real` type constraints to enable automatic differentiation:

```julia
# AD-compatible signature
function my_response(q::Real)::Real
    return q^2
end

# Works with:
my_response(0.1)                              # Float64
my_response(ForwardDiff.Dual(0.1, 1.0))       # ForwardDiff.Dual
# etc.
```

---

## References

- [User Guide](user-guide.md) - Common workflows and examples
- [Physics Guide](physics-guide.md) - Physics background and equations
- [Architecture Guide](architecture.md) - Design and extension points
