# nuclere.jl

nuclere.jl is a Julia package for computing nuclear response functions and
compounded nuclear form factors relevant for coherent elastic neutrino–nucleus
scattering (CEνNS) and related low-energy electroweak processes.

The package implements, exactly and transparently, the formalism of:

Phys. Rev. D 102, 074018 (2020)

with strict symbol-level fidelity to the paper and a clean separation between:
- nuclear structure,
- hadronic matrix elements,
- quark-level couplings,
- observable-level form factors.

This repository represents the beta release.

---

## Scope and philosophy

- No reparametrisations: symbols and conventions match the paper.
- All numerical inputs are stored in external data files.
- All physics assumptions are explicit and overridable.
- The code is scan-safe and suitable for MC/posterior sampling.
- Defaults reproduce the Standard Model.
- Extensions (EFTs, BSM, NREFT) are additive and modular.

If a number appears in a result, it should be traceable to a single line.

---

## Loading

The current source requires Julia and `Distributions.jl`. Load it from the
repository root:

```julia
include("src/Nuclere.jl")
using .Nuclere
```

---

## Core concepts

### Nuclear responses (Appendix E)

All nuclear responses use the exact parametrisation of Appendix E:

u = q^2 b^2 / 2  
F(q^2) = exp(-u/2) * sum_i c_i u^i

No alternative normalisations or hidden conventions are used.

### Coupling blocks

Quark-level couplings are organised into named blocks, for example:
- :SM_Weak
- :CEvNS_EFT
- user-defined blocks

Blocks can be modified, replaced, or combined algebraically.

### Observable form factors

Observable form factors (weak, axial, scalar, etc.) are built by combining:
- nuclear responses,
- hadronic matrix elements,
- quark-level couplings.

No observable stores numerical data internally.

---

## Fit-ready form factors

Each component has its own parameter set and corresponding priors. Bind a
scalar or array of q² values first; the resulting function accepts that
component's parameters. q² is in fm⁻².

```julia
model = configure(CEvNSFormFactorLayer(); isotope="133Cs", block=:SM_Weak)
q2 = range(0.0, 2.0; length=200)

weak = model.weak_form_factor_from_quark(q2)
params = model.params.weak_form_factor_from_quark
values = weak(params)
varied = weak(merge(params, (CVu=params.CVu + 0.01,)))
priors = model.priors.weak_form_factor_from_quark
```

The other form-factor fields are `weak_form_factor_from_nucleon`,
`charge_form_factor`, `axial_form_factor_from_quark`, and
`axial_form_factor_from_nucleon`; use the matching field in `model.params`
and `model.priors` with each. Quark and nucleon alternatives have independent
parameters: derived nucleon couplings are not extra quark-fit parameters.
The axial radius appears only when `include_delta=true`.

`model.components` exposes each component's `params`, `priors`, and
`response` for downstream composition. Nuclear response coefficients with
uncertainties appear under `responses` and propagate into the form factor;
coefficients without uncertainties remain fixed. Hadronic priors are normal
specifications or `nothing`; nuclear and quark priors are distributions or
`nothing`. The conversion components accept parameters directly, without q².
`spin_structure_factors(q2)(model.params.spin_structure_factors)` returns
the transverse and longitudinal S00, S01 and S11 values.

Nuclear response models use the same call order:
`response_model.response(q2)(response_model.params)`. This replaces the
previous parameter-first form-factor and response API.

To configure just one component, without requiring the inputs of unrelated
components, pass its name as `component`:

```julia
weak_model = configure(CEvNSFormFactorLayer(); isotope="133Cs",
                       component=:weak_form_factor_from_quark)
values = weak_model.response(q2)(weak_model.params)
```

---

## WIMP NREFT Response Matrices

The package includes a complete WIMP Nonrelativistic Effective Field Theory (NREFT) implementation for computing nuclear response matrices. This follows the formalism of Fitzpatrick et al. (1203.3542) and Anand et al. (1308.6288).

### Quick Start

```julia
# Configure for a target nucleus
model = Nuclere.WIMPNREFTFormFactors.configure(isotope="133Cs")

# Define WIMP couplings (separate proton and neutron couplings!)
couplings = (
    c1_p=0.1, c1_n=0.1,    # Spin-independent
    c3_p=0.0, c3_n=0.0,    # Momentum-dependent
    c4_p=0.0, c4_n=0.0,    # Spin-dependent
    # ... c5-c15 (all zero by default)
)

# Compute 6×6 response matrix at q² = 1.0 fm⁻²
W = model.response_matrices(1.0)(couplings)

# Or work with vectors for optimization
c_vec = Nuclere.WIMPNREFTFormFactors.couplings_to_vector(couplings)
W_flat = Nuclere.WIMPNREFTFormFactors.response_matrix_flat("133Cs", 1.0, c_vec)
```

### Key Features

- **28 independent coupling parameters**: 14 NREFT operators × 2 nucleon types (protons & neutrons)
- **Full auto-differentiation support**: Compatible with ForwardDiff.jl for gradient-based optimization
- **Batch processing**: Compute multiple q² values efficiently
- **Isospin physics**: Proper handling of isoscalar, isovector, and isospin-violating interactions
- **MC-ready**: Vector operations for Monte Carlo parameter scanning

### Documentation

- **Quick start**: See [`WIMP_NREFT_QUICKSTART.md`](WIMP_NREFT_QUICKSTART.md)
- **Full reference**: See [`WIMP_NREFT_IMPLEMENTATION.md`](WIMP_NREFT_IMPLEMENTATION.md)
- **Physics background**: See [`WIMP_NREFT_PROTON_NEUTRON_COUPLING.md`](WIMP_NREFT_PROTON_NEUTRON_COUPLING.md)
- **Implementation summary**: See [`IMPLEMENTATION_SUMMARY_COMPLETE.md`](IMPLEMENTATION_SUMMARY_COMPLETE.md)
- **Verification report**: See [`FINAL_VERIFICATION_REPORT.md`](FINAL_VERIFICATION_REPORT.md)
- **Examples**: See [`examples/wimp_nreft_response_matrices.jl`](examples/wimp_nreft_response_matrices.jl)

### Integration

The WIMP NREFT implementation integrates seamlessly with:
- **Optimization**: Optim.jl, NLopt.jl (via ForwardDiff gradients)
- **Bayesian inference**: Turing.jl, DynamicHMC.jl (autodiff-enabled)
- **Machine learning**: Flux.jl, MLJ.jl (differentiable loss computation)
- **High-performance computing**: Threads.jl, Distributed.jl, CuArrays.jl

---

## Matching Layer Architecture

The package now features a **refactored matching layer** that cleanly separates:

1. **High-energy physics**: Quark-level couplings (from UV models)
2. **Hadronic physics**: Matrix elements (nucleon structure)
3. **Low-energy form factors**: Nucleon-level observables

This separation allows:
- Users to add custom matching prescriptions
- Easy integration of new high-energy models
- Clear physics transparency at each level

See [`src/form_factors/cevns/matching/`](src/form_factors/cevns/matching/) for implementation.

---

## Citation

If you use this package, please cite:

Phys. Rev. D 102, 074018 (2020)

and for WIMP NREFT, cite:

- Fitzpatrick et al., JCAP 1302 (2013) 004 [1203.3542v3]
- Anand et al., JCAP 1310 (2013) 061 [1308.6288]

For the nuclere.jl repository, see: https://github.com/heerak-banerjee/nuclere.jl
