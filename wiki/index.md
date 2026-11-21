# Nuclere.jl Wiki

Documentation and guides for the Nuclere.jl nuclear physics library.

## Documentation Structure

### Quick Start
- **[README](../README.md)**: Project overview and installation

### For Users

1. **[User Guide](user-guide.md)**: Introduction and common workflows
   - Installation
   - Core workflows for CEvNS and WIMP calculations
   - Automatic differentiation for optimization
   - Custom extensions

2. **[API Reference](api-reference.md)**: Complete function signatures and usage
   - All public modules and their functions
   - Parameter descriptions and return types
   - Type conventions and patterns
   - Integration with standard Julia packages

### For Understanding Physics

3. **[Physics Guide](physics-guide.md)**: Detailed physics background
   - CEvNS physics (neutrino scattering)
   - WIMP NREFT formalism (dark matter)
   - Nuclear response functions
   - Quark-to-nucleon matching
   - Form factors and momentum transfer dependence

### For Contributors

4. **[Architecture Guide](architecture.md)**: Design and extension mechanisms
   - Design philosophy (separation of concerns, type genericity, statelessness)
   - Data flow diagrams
   - Module organization
   - Extension points for custom code
   - Performance considerations
   - Testing strategy

### Module-Specific Documentation

- **[Matching Layer](../src/form_factors/cevns/matching/README.md)**: Detailed reference for quark-to-nucleon conversion modules

## Quick Links

| Task | Location |
|------|----------|
| Compute form factor | [User Guide](user-guide.md#cevns-form-factors) |
| Compute WIMP response matrix | [User Guide](user-guide.md#wimp-nreft-response-matrices) |
| Find API signature | [API Reference](api-reference.md) |
| Understand nuclear physics | [Physics Guide](physics-guide.md) |
| Extend with custom matching | [Architecture Guide](architecture.md#extension-points) or [Matching Layer Docs](../src/form_factors/cevns/matching/README.md) |
| Understand code organization | [Architecture Guide](architecture.md#module-organization) |

## Key Concepts

### Type-Generic Implementation

All functions use `::Real` constraints to work seamlessly with:
- Direct computation (Float64)
- Automatic differentiation (ForwardDiff, Zygote, Enzyme)
- Optimization algorithms
- Monte Carlo samplers

No special AD versions needed.

### Configuration Pattern

Uniform API across all modules:

```julia
config = Module.configure(; isotope="...", kwargs...)
# Returns (params, priors, response)

result = config.response(q)(params)  # Curried for flexibility
```

### Separation of Concerns

```
Quark-Level Physics
       ↓
   MATCHING LAYER
       ↓
Nucleon-Level Physics
       ↓
  FORM FACTORS
       ↓
  RESPONSE MATRICES
       ↓
Observables
```

Each layer independent and extensible.

## Common Workflows

### Single Computation

```julia
using nuclere

config = CEvNSFormFactors.configure(isotope="133Cs")
FF = config.response(0.1)((CVu=0.5, CVd=-0.3))
```

### Parameter Scan

```julia
config = CEvNSFormFactors.configure(isotope="Xe129")

for q in q_values
    ff_q = config.response(q)
    for params in param_grid
        FF = ff_q(params)
    end
end
```

### Optimization with AD

```julia
using ForwardDiff, Optim

config = CEvNSFormFactors.configure(isotope="Xe131")

result = optimize(
    p -> objective(config, p),
    initial_params,
    LBFGS()
)
```

### Bayesian Sampling

```julia
using BAT

config = WIMPNREFTFormFactors.configure(isotope="Xe129")

posterior = PosteriorMeasure(config.priors, likelihood)
samples, info = bat_sample(posterior, MCMCSampleGenerator())
```

## References

The library implements physics from:

**CEvNS**:
- Anand et al. (2014) arXiv:1405.5908
- Hoferichter et al. (2016) arXiv:1605.08043

**WIMP NREFT**:
- Fitzpatrick et al. (2013) arXiv:1203.3542
- Anand et al. (2014) arXiv:1308.6288
- Hoferichter et al. (2015) arXiv:1507.08928
- Hoferichter et al. (2015) PRD 99, 055031

**Data**:
- Nucleon structure constants from deep inelastic scattering
- Nuclear responses from shell model and lattice QCD
- Hadronic matrix elements from various sources

## Getting Help

1. **API not clear?** → See [API Reference](api-reference.md)
2. **How do I...?** → See [User Guide](user-guide.md)
3. **Why is code organized this way?** → See [Architecture Guide](architecture.md)
4. **What's the physics?** → See [Physics Guide](physics-guide.md)
5. **How do I add X?** → See [Architecture Guide - Extension Points](architecture.md#extension-points)
