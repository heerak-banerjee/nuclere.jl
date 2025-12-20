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

## Package structure

```text
nuclere/
├── src/
│   ├── nuclear_data.jl
│   ├── hadronic_data.jl
│   ├── quark_couplings.jl
│   ├── nuclear_response.jl
│   └── form_factors/
│       ├── pure_SM.jl
│       ├── CEvNS_EFT.jl
│       ├── WIMP_EFT.jl
│       └── approx_templates.jl
│
├── src/data/
│   ├── nuclear_data.toml
│   ├── hadronic_data.toml
│   └── quark_couplings.toml
│
├── Project.toml
├── README.md
└── LICENSE
```

---

## Installation

Local development:

    ] activate .
    ] instantiate

Registered package (future):

    ] add nuclere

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

## Public API — Nuclear data

    load_nuclear_data(path::String)

    get_isotope(name::String) -> Dict
    add_isotope!(name::String, data::Dict)
    edit_isotope!(name::String, key::Symbol, value)

    get_response(name::String, response::Symbol)
    available_responses(name::String) -> Vector{Symbol}

---

## Public API — Hadronic data

    load_hadronic_data(path::String)

    get_constant(name::Symbol)
    get_radius(name::Symbol)
    get_magnetic_moment(name::Symbol)

---

## Public API — Quark-level couplings

    load_couplings(path::String)

    get_coupling(block::Symbol, name::Symbol)

    set_couplings!(block::Symbol, values::Dict)

    replace_block!(block::Symbol, values::Dict)

    combine_blocks!(
        newblock::Symbol,
        block1::Symbol,
        block2::Symbol
    )

Coupling blocks are mutable by design to support MC scans.

---

## Public API — Nuclear response functions

    nuclear_response(
        isotope::String,
        response::Symbol,
        q2
    ) -> Real or AbstractArray

- response must correspond to a response defined for the isotope
  (e.g. :FMp, :FMn, :FPhip, :FPhin).
- q2 may be a scalar or array.
- Units follow the paper (typically fm^-2).

---

## Public API — Form factors

### Weak form factor

    weak_form_factor(
        isotope::String,
        q2;
        block::Symbol = :SM_Weak
    )

Implements Eq. (52) of Phys. Rev. D 102, 074018.

By default, weak charges are derived from quark-level couplings.

---

### Weak-charge override (optional)

For explicit control or exploratory studies:

    impose_weak_charges!(
        block::Symbol;
        Qwp::Real,
        Qwn::Real
    )

    clear_weak_charges!(block::Symbol)

If imposed, these values override all quark-level coupling logic
for the specified block.

---

## Minimal usage example

    using nuclere
    using nuclere.QuarkCouplings
    using nuclere.WeakFormFactor

    q2 = range(0.0, 2.0, length=200)

    FW_SM = weak_form_factor("133Cs", q2)

    combine_blocks!(:SM_plus_EFT, :SM_Weak, :CEvNS_EFT)
    FW_EFT = weak_form_factor("133Cs", q2; block = :SM_plus_EFT)

---

## Status

This is a beta release.

The API is stable for:
- nuclear responses,
- weak form factor calculations,
- EFT coupling scans.

Future releases will add:
- axial, scalar, tensor form factors,
- spin-dependent responses,
- regression tests reproducing published figures.

---

## Citation

If you use this package, please cite:

Phys. Rev. D 102, 074018 (2020)

and reference the nuclere.jl repository.
