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

config = CEvNSFormFactorLayer.configure(
    isotope="133Cs",
    interaction=:charge,
)

q = 0.1
quark_couplings = (CVu=0.5, CVd=-0.3)
form_factor = config.response(q)(quark_couplings)
```

## WIMP NREFT Response Matrices

```julia
using Nuclere

wimp_config = WIMPNREFTFormFactors.configure(isotope="Xe129")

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

q2 = 0.01
W = wimp_config.response_matrices(q2)(nucleon_couplings)
```

See [Examples](examples.md) for full scripts.
