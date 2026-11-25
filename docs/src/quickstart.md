# Quick Start

```@meta
CurrentModule = Nuclere
```

## Install

```julia
using Pkg
Pkg.add(url="https://github.com/heerak-banerjee/nuclere.jl.git")
```

## CEvNS Form Factors

```julia
using Nuclere

q2_gev2 = [1e-4, 5e-4, 1e-3]
result = cevns_form_factors(
    isotope="133Cs",
    q2_gev2=q2_gev2,
    quark_couplings=(CVu=0.5, CVd=-0.3),
)
```

## WIMP NREFT Response Matrices

```julia
using Nuclere

wimp_config = WIMPNREFTFormFactors.configure(isotope="129Xe")

nucleon_couplings = (
    c1_p=1.0, c1_n=1.0,
    c3_p=0.0, c3_n=0.0,
    c4_p=0.0, c4_n=0.0,
    c5_p=0.0, c5_n=0.0,
    c6_p=0.0, c6_n=0.0,
    c7_p=0.0, c7_n=0.0,
    c8_p=0.0, c8_n=0.0,
    c9_p=0.0, c9_n=0.0,
    c10_p=0.0, c10_n=0.0,
    c11_p=0.0, c11_n=0.0,
    c12_p=0.0, c12_n=0.0,
    c13_p=0.0, c13_n=0.0,
    c14_p=0.0, c14_n=0.0,
    c15_p=0.0, c15_n=0.0,
)

q2_gev2 = 0.01
result = wimp_nreft_responses(
    isotope="129Xe",
    q2_gev2=q2_gev2,
    couplings=nucleon_couplings,
)
W = result.matrix
R = result.r_tensors

# For optimizer/MC engines, pass couplings as a 28-element vector.
couplings_vec = zeros(28)
couplings_vec[1] = 1.0  # c1_p
couplings_vec[2] = 1.0  # c1_n
W_from_vec = wimp_nreft_responses(
    isotope="129Xe",
    q2_gev2=q2_gev2,
    couplings=couplings_vec,
).matrix

# Base nuclear W tensors are available independently of WIMP couplings.
W_nuclear = wimp_w_tensors(isotope="129Xe", q2_gev2=q2_gev2).tensors
```

If a nonzero coupling requires a nuclear response channel that is unavailable for the selected isotope, the call throws an error (no silent zero fallback). Nonzero `c8`-`c15` couplings also throw, because the current matrix implementation supports `c1`-`c7` only.

Kinematic inputs are fail-fast validated: non-finite or negative `q2_gev2` values throw explicit errors and are logged in runtime logs (no silent zeros/NaNs). You can also validate transverse-velocity kinematics directly:

```julia
v_perp2 = wimp_v_transverse_squared(1e-3, 1e-6, 10.0)
```

This throws when `v_perp2 < 0`, `q2_gev2 < 0`, or masses are non-physical.

## WIMP High-Energy to NREFT Matching (1505.03117)

```julia
using Nuclere

# Spin-1/2 WIMP with uncharged mediator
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

# Feed matched c_i^N directly into the response pipeline
matched = wimp_nreft_responses(
    isotope="129Xe",
    q2_gev2=1e-3,
    couplings=couplings,
)
```

`wimp_nreft_match_couplings` supports both:
- `hadronic_mode=:universal` (Appendix-C universal-coupling shorthand),
- `hadronic_mode=:quark` (explicit quark-to-nucleon convolution via hadronic inputs).

See [Examples](examples.md) for full scripts.
