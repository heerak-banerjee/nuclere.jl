# nuclere.jl

**nuclere.jl** is a Julia package for computing nuclear response functions and
compounded nuclear form factors for coherent elastic neutrino–nucleus scattering
(CEνNS) and related processes.

The package implements, *exactly and transparently*, the formalism of:

> Phys. Rev. D **102**, 074018 (2020)

with a strict separation between:
- nuclear structure (Appendix E),
- hadronic matrix elements,
- quark-level couplings,
- observable-level form factors.

This repository represents the **beta release**.

---

## Features

- Exact Appendix-E nuclear response parametrisation  
  \[
    u = \frac{q^2 b^2}{2}, \quad
    F(q^2) = e^{-u/2} \sum_i c_i u^i
  \]
- Modular, auditable data storage via TOML files
- Block-structured quark-level couplings (SM, EFT, etc.)
- MC- and posterior-scan–friendly coupling updates
- Support for combining EFT blocks algebraically
- Explicit (opt-in) weak-charge overrides
- No hard-coded SM assumptions

---

## Package structure

nuclere/
├── src/
│ ├── NuclearData.jl # nuclear structure (Appendix E)
│ ├── HadronicData.jl # hadronic matrix elements
│ ├── QuarkCouplings.jl # quark-level coupling blocks
│ ├── NuclearResponse.jl # base nuclear responses
│ └── form_factors/
│ └── weak_form_factor.jl
│
├── src/data/
│ ├── nuclear_data.toml
│ ├── hadronic_data.toml
│ └── quark_couplings.toml

---

## Usage (local)

using nuclere
using nuclere.QuarkCouplings
using nuclere.WeakFormFactor

q2 = range(0.0, 2.0, length=200)

# Standard Model weak form factor
FW_SM = weak_form_factor("133Cs", q2)

# Add EFT corrections
combine_blocks!(:SM_plus_EFT, :SM_Weak, :CEvNS_EFT)
FW_EFT = weak_form_factor("133Cs", q2; block = :SM_plus_EFT)
