# User Guide

## Table of Contents

1. [Installation](#installation)
2. [Core Workflows](#core-workflows)
3. [CEvNS Form Factors](#cevns-form-factors)
4. [WIMP NREFT Response Matrices](#wimp-nreft-response-matrices)
5. [Matching Layer: Quark to Nucleon](#matching-layer-quark-to-nucleon)
6. [Optimization and Sampling](#optimization-and-sampling)
7. [Custom Extensions](#custom-extensions)

## Installation

### From GitHub

```julia
using Pkg
Pkg.add(url="https://github.com/heerak-banerjee/nuclere.jl.git")
```

### Local Development

```bash
git clone https://github.com/heerak-banerjee/nuclere.jl.git
cd nuclere.jl
julia --project="."
```

Then in Julia:

```julia
using Pkg
Pkg.instantiate()
using nuclere
```

## Core Workflows

### 1. Compute CEvNS Form Factor at Single Point

```julia
using nuclere

# Configure for target nucleus
config = nuclere.CEvNSFormFactorLayer.configure(
    isotope="133Cs",
    interaction=:charge
)

# Define momentum transfer
q = 0.1  # GeV

# Provide quark-level couplings
couplings = (CVu=0.5, CVd=-0.3)

# Compute form factor
FF = config.response(q)(couplings)
println("Form factor: $FF")
```

### 2. Scan Over Parameter Range

Useful for Monte Carlo engines or parameter space exploration:

```julia
using nuclere

config = nuclere.CEvNSFormFactorLayer.configure(
    isotope="Xe131",
    interaction=:axial
)

# Define parameter grid
CVu_values = collect(-1:0.2:1)
CVd_values = collect(-1:0.2:1)
q_values = collect(0.05:0.05:0.5)

results = []

for q in q_values
    ff_q = config.response(q)
    
    for CVu in CVu_values
        for CVd in CVd_values
            couplings = (CVu=CVu, CVd=CVd)
            ff = ff_q(couplings)
            push!(results, (q=q, CVu=CVu, CVd=CVd, ff=ff))
        end
    end
end
```

### 3. Automatic Differentiation for Optimization

```julia
using nuclere
using ForwardDiff

config = nuclere.CEvNSFormFactorLayer.configure(isotope="133Cs")

q = 0.1
function objective(params)
    couplings = (CVu=params[1], CVd=params[2])
    ff = config.response(q)(couplings)
    return ff^2  # Arbitrary objective
end

# Compute gradient
grad = ForwardDiff.gradient(objective, [0.5, -0.3])
println("Gradient: $grad")
```

## CEvNS Form Factors

### Form Factor Types

CEvNS interactions occur through three channels:

#### Charge (Vector) Form Factor

Neutrino coupling to quark electric charge via Z boson:

```julia
config = nuclere.CEvNSFormFactorLayer.configure(
    isotope="133Cs",
    interaction=:charge
)

q = 0.1
FF_charge = config.response(q)((CVu=0.5, CVd=-0.3))
```

**Nucleon-level parameter**: `Qwp`, `Qwn` (weak charges)

**Quark-level to nucleon-level**: 
- Proton: `Qwp = 2*CVu + CVd`
- Neutron: `Qwn = CVu + 2*CVd`

#### Axial Form Factor

Neutrino coupling to quark spin:

```julia
config = nuclere.CEvNSFormFactorLayer.configure(
    isotope="Xe129",
    interaction=:axial
)

q = 0.1
FF_axial = config.response(q)((CAu=1.0, CAd=1.0, CAs=0.0))
```

**Nucleon-level parameter**: `gAp`, `gAn` (nucleon axial charges)

**Quark-level to nucleon-level**:
- Proton: `gAp = CAu*Δu_p + CAd*Δd_p + CAs*Δs_p`
- Neutron: `gAn = CAu*Δu_n + CAd*Δd_n + CAs*Δs_n`

Default hadronic matrix elements (Δq) from nucleon structure data.

#### Weak Charge (Electroweak)

Combined charge and axial contributions:

```julia
config = nuclere.CEvNSFormFactorLayer.configure(
    isotope="Pb207",
    interaction=:weak_charge
)

q = 0.08
FF_weak = config.response(q)((CVu=0.5, CVd=-0.3, CAu=1.0, CAd=1.0, CAs=0.0))
```

### Accessing Different Nuclei

```julia
# Common targets
isotopes = ["133Cs", "Xe129", "Xe131", "Pb207", "F19"]

for isotope in isotopes
    config = nuclere.CEvNSFormFactorLayer.configure(isotope=isotope)
    ff = config.response(0.1)((CVu=0.5, CVd=-0.3))
    println("$isotope: FF = $ff")
end
```

Supported isotopes defined in `data/nuclear/isotopes/`.

## WIMP NREFT Response Matrices

### Configuration

```julia
using nuclere

# Configure for target nucleus
config = nuclere.WIMPNREFTFormFactors.configure(isotope="Xe129")

# Access nuclear data and default parameters
params = config.params           # Default coupling coefficients
priors = config.priors          # Prior distributions (BAT.jl compatible)
assets = config.assets          # Loaded nuclear data
response_fn = config.response_matrices  # Curried response function
```

### Response Matrix Computation

WIMP NREFT has 28 independent operators:

```julia
# Define nucleon-level couplings (28 coefficients)
couplings = (
    # Nucleon-level SI and SD response
    c1_p=1.0, c1_n=1.0,
    c3_p=0.0, c3_n=0.0,
    
    # 24 more coefficients...
    # See API reference for complete list
)

# Compute response matrix at momentum transfer q²
q2 = 0.01  # GeV²

W = config.response_matrices(q2)(couplings)

# W is a named tuple of nuclear response functions
# W.M00, W.M01, W.M11, W.Phi00, W.Sigma00, ...
```

### Response Matrix Components

The response matrix encodes nuclear structure through 8 independent components:

- **M₁₁**: Spin-independent response (isoscalar)
- **M₃₃**: Spin-independent response (isovector)
- **M₁₃**: Interference between M₁₁ and M₃₃
- **Φ''₃₃**: Spin-dependent response (isovector)
- **Σ''₁₁**: Spin-dependent response (isoscalar)
- **Σ''₃₃**: Spin-dependent response (isovector)
- **Σ''₁₃**: Interference
- **Additional**: Cross-nucleon (n,p) contributions

### Batch Computation

```julia
# Scan over q² range (typical usage in MC engines)
config = nuclere.WIMPNREFTFormFactors.configure(isotope="Xe129")

q2_values = collect(0.001:0.001:0.1)
couplings = (c1_p=1.0, c1_n=1.0, c3_p=0.0, c3_n=0.0)

results = []
for q2 in q2_values
    W = config.response_matrices(q2)(couplings)
    push!(results, (q2=q2, response=W))
end
```

## Matching Layer: Quark to Nucleon

### Manual Conversion

#### Weak Charges

Convert quark-level vector couplings (CVu, CVd) to nucleon weak charges (Qwp, Qwn):

```julia
using nuclere

Qwp, Qwn = nuclere.WeakChargeMatching.weak_charges(
    CVu=0.5,
    CVd=-0.3
)
# Qwp = 2*0.5 + (-0.3) = 0.7
# Qwn = 0.5 + 2*(-0.3) = -0.1
```

#### Axial Charges

Convert quark-level axial couplings (CAu, CAd, CAs) to nucleon axial charges (gAp, gAn):

```julia
gAp, gAn = nuclere.AxialMatching.axial_couplings(
    CAu=1.0,
    CAd=1.0,
    CAs=0.0,
    Δu_p=0.84,
    Δd_p=-0.43,
    Δs_p=-0.08,
    Δu_n=-0.43,
    Δd_n=0.84,
    Δs_n=-0.08
)
# Uses default hadronic matrix elements
```

### Configuration API

Matching modules return a configuration tuple `(params, priors, response)`:

```julia
# Standard configuration with default hadronic inputs
config = nuclere.AxialMatching.configure(block=:SM_Weak)

params = config.params      # (CAu=1.0, CAd=1.0, CAs=0.0)
priors = config.priors      # Prior distributions
response = config.response  # Function: params → (gAp, gAn)

# Use in computation
gAp, gAn = response((CAu=1.0, CAd=1.0, CAs=0.0))
```

### Custom Hadronic Matrix Elements

```julia
# Use non-default hadronic inputs
custom_config = nuclere.AxialMatching.configure_custom(
    hadronic_params=(
        Δu_p=0.84,
        Δd_p=-0.43,
        Δs_p=-0.08,
        Δu_n=-0.43,
        Δd_n=0.84,
        Δs_n=-0.08
    )
)

gAp, gAn = custom_config.response((CAu=1.0, CAd=1.0, CAs=0.0))
```

## Optimization and Sampling

### With Optim.jl

```julia
using nuclere
using Optim

config = nuclere.CEvNSFormFactorLayer.configure(isotope="133Cs")

function negative_loglike(params)
    # params = [CVu, CVd]
    q = 0.1
    ff = config.response(q)((CVu=params[1], CVd=params[2]))
    # Return negative log-likelihood or chi-squared
    return (ff - 0.5)^2
end

result = optimize(negative_loglike, [0.0, 0.0])
best_params = Optim.minimizer(result)
```

### With BAT.jl (Bayesian Analysis Toolkit)

```julia
using nuclere
using BAT

config = nuclere.WIMPNREFTFormFactors.configure(isotope="Xe129")

# Use built-in priors
params_prior = config.priors

# Define likelihood
likelihood = PosteriorMeasure(params_prior, your_likelihood_function)

# Sample posterior
samples, info = bat_sample(likelihood, MCMCSampleGenerator())
```

### Automatic Differentiation Loop

```julia
using nuclere
using ForwardDiff
using Optim

config = nuclere.CEvNSFormFactorLayer.configure(isotope="Xe131")
q = 0.1

function objective(params)
    couplings = (CVu=params[1], CVd=params[2])
    ff = config.response(q)(couplings)
    return (ff - 0.5)^2
end

# Automatic differentiation through entire pipeline
result = optimize(objective, [0.0, 0.0], LBFGS())
```

## Custom Extensions

### Adding Custom Matching Prescriptions

Create a new module in `src/form_factors/cevns/matching/`:

**File**: `src/form_factors/cevns/matching/custom_matching.jl`

```julia
module CustomMatching

using ..FormFactorInputs

# Define your matching function
function my_matching(; custom_param1, custom_param2)
    # Matching prescription logic
    return nucleon_couplings
end

# Configure API: return (params, priors, response)
function configure(; block=:SM_Weak)
    params = (custom_param1=1.0, custom_param2=0.5)
    
    priors = (
        custom_param1 = Uniform(-2, 2),
        custom_param2 = Uniform(0, 1)
    )
    
    response(input) = my_matching(;
        custom_param1=input.custom_param1,
        custom_param2=input.custom_param2
    )
    
    return (params=params, priors=priors, response=response)
end

export configure

end # module CustomMatching
```

Then export from `src/form_factors/cevns/matching/matching.jl`:

```julia
include("custom_matching.jl")
export CustomMatching
```

### Adding Custom Hadronic Data

Add a TOML file in `data/hadronic/nucleon/`:

**File**: `data/hadronic/nucleon/my_dataset.toml`

```toml
[axial_charges]
source = "My Reference 2024"
Δu_p = 0.84
Δd_p = -0.43
Δs_p = -0.08
Δu_n = -0.43
Δd_n = 0.84
Δs_n = -0.08
```

Then use in matching:

```julia
using nuclere

config = nuclere.AxialMatching.configure_custom(
    hadronic_params=nuclere.FormFactorInputs.hadronic_data(:axial_charges, source="my_dataset")
)
```

### Adding New Form Factor Type

1. Create module in `src/form_factors/cevns/my_form_factor.jl`
2. Implement `configure()` function
3. Export from `src/Nuclere.jl`
4. Document in API reference

Pattern:

```julia
module MyFormFactor

function configure(; isotope::String, kwargs...)
    # Load nuclear data
    nuclear_data = nuclere.NuclearData() |> x -> nuclere.load(x, path)
    
    # Define response function
    function response(q)
        function(params)
            # Compute form factor
            return form_factor_value
        end
    end
    
    return (params=params, priors=priors, response=response)
end

end
```

## Troubleshooting

### No matching isotope error

```julia
julia> config = nuclere.CEvNSFormFactorLayer.configure(isotope="U238")
ERROR: No nuclear data for isotope U238
```

**Solution**: Check available isotopes with:

```julia
isotopes = nuclere.list(nuclere.NuclearData())
println(isotopes)
```

Add data for new isotopes in `data/nuclear/isotopes/`.

### AD compatibility issues

If using automatic differentiation, ensure all function parameters use `::Real` or generic types:

```julia
# GOOD: Type-generic
function my_response(q::Real)::Real
    return q^2
end

# BAD: Restricts AD
function my_response(q::Float64)::Float64
    return q^2
end
```

### Performance optimization

For batch computations:

```julia
# SLOW: Recompile for each q
for q in q_values
    config = nuclere.CEvNSFormFactorLayer.configure(isotope="Xe129")
    ff = config.response(q)(couplings)
end

# FAST: Configure once
config = nuclere.CEvNSFormFactorLayer.configure(isotope="Xe129")
for q in q_values
    ff = config.response(q)(couplings)
end
```

## References

For detailed physics background, see the [Physics Guide](physics-guide.md).

For API reference, see [API Reference](api-reference.md).
