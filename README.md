# Nuclere.jl

A Julia library for computing nuclear response functions and form factors for WIMP and coherent elastic neutrino-nucleus scattering (CEvNS) interactions.

## Overview

**Nuclere.jl** provides a comprehensive framework for calculating nuclear physics observables used in dark matter and neutrino scattering experiments. The library implements:

- **CEvNS Form Factors**: Coherent neutrino-nucleus scattering form factors from quark-level and nucleon-level couplings
- **WIMP NREFT Response Matrices**: Nuclear response matrices for nonrelativistic effective field theory (NREFT) WIMP-nucleus interactions
- **Nuclear Response Functions**: Low-energy nuclear response parameterizations and data management
- **Matching Layer**: Automated conversion from quark-level to nucleon-level couplings with customizable hadronic matrix elements

## Key Features

- **Type-Generic Implementation**: Automatic differentiation compatible via `ForwardDiff.jl`, `Zygote.jl`, and other AD libraries
- **Batch Processing**: Support for scanning over parameter ranges in MC engines and optimization algorithms
- **Modular Architecture**: Clean separation of concerns between matching physics, form factors, and nuclear responses
- **Extensible Design**: User-defined matching prescriptions and hadronic matrix elements without code modification
- **Comprehensive Data Management**: Built-in registry system for nuclear and hadronic data with TOML support

## Installation

Add the package to your Julia environment:

```julia
using Pkg
Pkg.add(url="https://github.com/heerak-banerjee/nuclere.jl.git")
```

## Quick Start

### CEvNS Form Factors

```julia
using nuclere

# Compute CEvNS form factors with q² input in GeV²
q2_gev2 = [1e-4, 5e-4, 1e-3]
result = cevns_form_factors(
    isotope="133Cs",
    q2_gev2=q2_gev2,
    quark_couplings=(CVu=0.5, CVd=-0.3),
)
```

## Examples

All examples are under [examples/](./examples/):

- [CEvNS_FormFactors_133Cs.ipynb](./examples/CEvNS_FormFactors_133Cs.ipynb): CEvNS weak/charge/axial workflow with plots
- [WIMP_NREFT_Xe.ipynb](./examples/WIMP_NREFT_Xe.ipynb): 129Xe NREFT response channels vs q² (GeV² axis)
- [WIMP_NREFT_Autodiff.ipynb](./examples/WIMP_NREFT_Autodiff.ipynb): gradient and optimization visualization
- [Data_Registry_and_Versions.ipynb](./examples/Data_Registry_and_Versions.ipynb): simple registry and catalog discovery APIs
- [coupling_level_interfaces.jl](./examples/coupling_level_interfaces.jl): method-level script reference
- [data_registry_introspection.jl](./examples/data_registry_introspection.jl): detailed script-level data introspection
- [data_versions_catalog_overview.jl](./examples/data_versions_catalog_overview.jl): detailed script-level catalog inspection
- [wimp_nreft_response_matrices.jl](./examples/wimp_nreft_response_matrices.jl): script response-matrix construction
- [wimp_nreft_autodiff_examples.jl](./examples/wimp_nreft_autodiff_examples.jl): script AD/batch workflows

Notebook vs scripts:
- Use notebooks for interactive exploration and plotting.
- Use scripts for reproducible runs, CI checks, and version-controlled examples.
- Keeping both is useful: notebook for onboarding, scripts for stable pipelines.

Notebook precompile warnings:
- If you see `cache misses: wrong dep version loaded` in IJulia, restart the notebook kernel and run:
  ```julia
  using Pkg
  Pkg.instantiate()
  Pkg.resolve()
  ```
- This is an environment/precompile cache mismatch and does not indicate a Nuclere model error.

### WIMP NREFT Response Matrices

```julia
# Define nucleon-level couplings (28 NREFT coefficients)
nucleon_couplings = (
    c1_p=1.0, c1_n=1.0,
    c3_p=0.0, c3_n=0.0,
    # ... (24 more coefficients)
)

# Compute response matrices with q² provided in GeV²
q2_gev2 = collect(range(1e-4, 3.6e-3; length=50))
scan = wimp_nreft_scan(
    isotope="129Xe",
    q2_gev2=q2_gev2,
    couplings=nucleon_couplings,
)
W_first = scan.matrices[:, :, 1]

# Base nuclear W tensors are available independently of WIMP couplings.
W_nuclear = wimp_w_tensors(isotope="129Xe", q2_gev2=1e-3).tensors

# Couplings can also be passed as a 28-element vector for MC/optimizer pipelines.
couplings_vec = zeros(28); couplings_vec[1] = 1.0; couplings_vec[2] = 1.0
single = wimp_nreft_responses(isotope="129Xe", q2_gev2=1e-3, couplings=couplings_vec)
R = single.r_tensors
```

Missing required nuclear response channels now raise an error when the corresponding couplings are nonzero. Nonzero `c8`-`c15` couplings also raise an error because current matrix construction supports `c1`-`c7` only.

Kinematic inputs are fail-fast validated in the WIMP pipeline: non-finite or negative `q2_gev2` values and unphysical transverse-velocity evaluations throw explicit errors and are recorded in runtime logs.

### WIMP high-energy matching (arXiv:1505.03117)

```julia
uv_params = (
    h1=0.4, h2=0.0, h3=0.1, h4=0.0,
    lambda1=1.1, lambda2=0.0, lambda3=0.2, lambda4=0.0,
    mphi=3.0, mG=7.0, mchi=50.0,
)

couplings = wimp_nreft_match_couplings(
    wimp_spin=1//2,
    mediator_charge=:uncharged,
    hadronic_mode=:universal,
    params=uv_params,
)

matched = wimp_nreft_responses(
    isotope="129Xe",
    q2_gev2=1e-3,
    couplings=couplings,
)
```

The matching API supports both universal and quark-resolved hadronic paths and preserves
the 1505.03117 coupling-name conventions (`h_i`, `g_i`, `lambda_i`, `b_i`, `y_i`, `l_i`, `d_i`).

### Matching Layer: Quark to Nucleon

```julia
# Convert quark couplings to nucleon couplings automatically
nucleon_weak_charges = WeakChargeMatching.weak_charges(
    CVu=0.5,
    CVd=-0.3
)

# Or use custom hadronic matrix elements
axial_config = AxialMatching.configure_custom(
    hadronic_params=(Δu_p=0.84, Δd_p=-0.43, Δs_p=-0.08)
)
nucleon_axial = axial_config.response(
    (CAu=1.0, CAd=1.0, CAs=0.0)
)
```

## Architecture

The library is organized into functional modules:

```
src/
├── Nuclere.jl                    # Main module and exports
├── data_registry.jl              # Nuclear and hadronic data management
├── parameterisations/
│   └── nuclear_response.jl       # Low-energy nuclear response functions
└── form_factors/
    ├── spin_factors.jl           # Spin-structure form factors
    ├── form_factor_inputs.jl     # Form factor configuration and utilities
    ├── cevns/                    # CEvNS module
    │   ├── matching/             # Quark-to-nucleon conversion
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

### Design Principles

1. **Separation of Concerns**: Matching (quark→nucleon), form factors (nucleon→observable), and response calculations are independent and composable

2. **Type Genericity**: All functions use `::Real` type constraints, enabling automatic differentiation without special AD versions

3. **Stateless Computation**: Parameters passed explicitly; no global state enables thread safety and functional composition

4. **Configuration-Based API**: Consistent `configure()` interface returning `(params, priors, response)` tuples for composability

5. **Extensibility Without Modification**: Users add custom matching or hadronic models in new modules without changing existing code

## Documentation

- **Website (GitHub Pages)**: Generated by Documenter.jl from [`docs/`](/Users/heerakbanerjee/Documents/nuclere.jl/docs)
- **Quick Start**: [`docs/src/quickstart.md`](/Users/heerakbanerjee/Documents/nuclere.jl/docs/src/quickstart.md)
- **Examples (Literate)**: Scripts from [`examples/`](/Users/heerakbanerjee/Documents/nuclere.jl/examples) converted into docs pages
- **API Reference**: [`docs/src/api.md`](/Users/heerakbanerjee/Documents/nuclere.jl/docs/src/api.md)
- **[Matching Layer](src/form_factors/cevns/matching/README.md)**: Quark-to-nucleon coupling conversion

Build docs locally:

```bash
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

## Physics Background

### CEvNS (Coherent Elastic Neutrino-Nucleus Scattering)

Neutrino scattering off nuclei proceeds through Standard Model neutral current interactions. The scattering is elastic and coherent at low energy, allowing the entire nucleus to participate. Form factors depend on:

- **Vector (Charge) Interactions**: From Z boson coupling to quarks
- **Axial Interactions**: From Z boson coupling to quark spin
- **Weak Charge**: Combination of vector and axial contributions

### WIMP NREFT (Nonrelativistic Effective Field Theory)

WIMP-nucleus scattering in the nonrelativistic limit is described by an effective Hamiltonian with 28 independent operators. Nuclear response matrices encode the nuclear structure contribution to scattering rates for each operator.

Response matrices depend on:

- **Nuclear spin structure**: Spin-dependent and spin-independent responses
- **Momentum transfer**: Q² dependence of nuclear form factors
- **Nucleon type**: Separate proton (p) and neutron (n) contributions

## Data Files

Nuclear and hadronic data are stored in TOML format and loaded via the data registry:

```
data/
├── nuclear/              # Nuclear structure data
│   ├── responses/       # Nuclear response functions (Anand et al., Hoferichter et al.)
│   └── isotopes/        # Isotope-specific parameters
└── hadronic/            # Hadronic matrix elements
    └── nucleon/         # Nucleon structure constants
```

Repository-level dataset version metadata is tracked in
[data_versions_catalog.toml](./src/data/data_versions_catalog.toml),
including source/version coverage for nuclear and hadronic entries plus
direct attribution of PRD99.055031-ingested table entries and metadata-only
literature versions with author/year/DOI provenance. The
[ChiralEFT4DM/](/Users/heerakbanerjee/Documents/nuclere.jl/ChiralEFT4DM)
notebook is treated as auxiliary material, not a distinct data source.

## References

- **CEvNS Theory**: 
  - Anand et al. (2014) [arXiv:1405.5908](https://arxiv.org/abs/1405.5908) - CEvNS form factors
  - Hoferichter et al. (2016) [arXiv:1605.08043](https://arxiv.org/abs/1605.08043) - Response functions

- **WIMP NREFT**:
  - Fitzpatrick et al. (2013) [arXiv:1203.3542](https://arxiv.org/abs/1203.3542) - NREFT formalism
  - Anand et al. (2014) [arXiv:1308.6288](https://arxiv.org/abs/1308.6288) - Response matrices
  - Hoferichter et al. (2015) [arXiv:1507.08928](https://arxiv.org/abs/1507.08928) - Updated responses
  - Hoferichter et al. (2015) [PRD 99, 055031](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.99.055031) - EFT mapping

- **Hadronic Matrix Elements**:
  - Extracted from nucleon structure data and lattice QCD

## Contributing

Contributions are welcome. To add new features:

1. **Custom Matching Prescriptions**: Add a new module in `src/form_factors/cevns/matching/`
2. **New Form Factor Types**: Extend `form_factor_inputs.jl` and create new module in `src/form_factors/`
3. **Additional Nuclear Data**: Add TOML files to `data/` and update registry configuration

See documentation for extension patterns and testing requirements.

## License

MIT License

## Authors

- Heerak Banerjee
- With contributions from Copilot (Copilot-assisted development)
