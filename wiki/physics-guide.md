# Physics Guide

Detailed explanation of the nuclear physics implemented in Nuclere.jl.

## Table of Contents

1. [CEvNS Physics](#cevns-physics)
2. [WIMP NREFT Formalism](#wimp-nreft-formalism)
3. [Nuclear Response Functions](#nuclear-response-functions)
4. [Quark-to-Nucleon Matching](#quark-to-nucleon-matching)
5. [Form Factors](#form-factors)

## CEvNS Physics

### Overview

Coherent Elastic Neutrino-Nucleus Scattering (CEvNS) is a process where neutrinos scatter elastically off atomic nuclei through neutral current weak interactions. The scattering is "coherent" because all nucleons participate coherently, allowing the interaction to be described using nuclear form factors rather than individual nucleon cross-sections.

### Interaction Hamiltonian

The effective Hamiltonian for CEvNS in the nonrelativistic limit is:

```
H_eff = (GF / √2) × [CV × J_EM^ν + CA × J_A^ν]
```

where:
- **GF**: Fermi coupling constant
- **CV, CA**: Vector and axial couplings of Z boson to quarks
- **J_EM^ν, J_A^ν**: Electromagnetic and axial weak currents of the nucleus

### Quark-Level Couplings

The Z boson couples to quarks with flavor-dependent vector and axial couplings:

| Quark | Vector (CV) | Axial (CA) |
|-------|-------------|-----------|
| u | 1 - 4/3 sin²θ_W | 1 |
| d | -1 + 2/3 sin²θ_W | -1 |
| s | -1 + 2/3 sin²θ_W | -1 |

For Standard Model: sin²θ_W ≈ 0.23, giving:
- CVu ≈ 0.37, CVd ≈ -0.63
- CAu = 1, CAd = -1, CAs = 0 (tree level)

**Free parameters in dark matter searches**: Can treat CV and CA as free parameters to search for beyond-Standard-Model interactions.

### Nucleon-Level Couplings

Convert quark couplings to nucleon level using nucleon quark composition:

**Proton (uud)**:
- Weak charge: Qwp = 2×CVu + CVd
- Axial charge: gAp = 2×CAu + CAd

**Neutron (udd)**:
- Weak charge: Qwn = CVu + 2×CVd
- Axial charge: gAn = CAu + 2×CAd

### Form Factors

The nuclear form factors are defined as:

```
F_i(q) = ∫ ρ_i(r) exp(i q·r) d³r
```

where ρ_i(r) is the spatial distribution of charge i (protons or axial spin density).

**Three types in CEvNS**:

1. **Charge Form Factor**: From proton distribution
   ```
   F_ch(q) = Σ_p exp(i q·r_p)
   ```
   - Oscillates with momentum transfer q
   - Suppressed at high q (above nuclear scale ~1/R)

2. **Axial Form Factor**: From nucleon spin
   ```
   F_ax(q) = Σ_N (gA_N) × (spin distribution)
   ```
   - Smaller than charge due to shorter range of spin-spin interaction

3. **Weak Charge Form Factor**: Combined charge + axial

### Response Functions

Nuclear response encodes momentum transfer dependence:

```
dσ/dE_R ∝ |F(q)|² × (response functions) × |M|²
```

where **M** contains quark-level couplings and **F** is the nuclear form factor.

**Parameterization**: Form factors parameterized as:

```
F(q²) = [1 + q² b² / A_n]^(-n)
```

with nuclear radius b and power n determined from nuclear model.

## WIMP NREFT Formalism

### Overview

Dark matter (WIMP) scattering off nuclei in the nonrelativistic limit is described by an effective Hamiltonian with 28 independent operators (at leading order).

### Operator Basis

The NREFT Hamiltonian:

```
H_NREFT = Σ_i c_i O_i
```

**Four leading operators** (most important for direct detection):

| Operator | Description | Response |
|----------|-------------|----------|
| O1 | Vector (SI) | M00, M01, M11 |
| O3 | Vector (isovector SI) | M01, M11 |
| O4 | Spin-dependent (SD) | Σ00 |
| O5 | Spin-dependent (SD) | Σ11 |

**Higher-order operators**: O6-O28 include momentum-dependent, velocity-dependent, and two-nucleon interactions.

### Response Matrices

The differential scattering rate:

```
dσ/dq² ∝ Σ_i Σ_j c_i c_j M_ij(q²)
```

where **M_ij** are nuclear response matrices.

**Eight independent response matrix components**:

1. **M00**: Spin-independent isoscalar (couples to O1)
2. **M01**: Interference between SI isoscalar and isovector
3. **M11**: Spin-independent isovector (couples to O3)
4. **Φ''00**: Spin-dependent isoscalar (velocity-dependent)
5. **Σ''00**: Spin-dependent isoscalar (couples to O4)
6. **Σ''01**: Interference in spin-dependent
7. **Σ''11**: Spin-dependent isovector (couples to O5)
8. **Cross-nucleon (n,p)**: Two-nucleon contributions

### Momentum Transfer Dependence

Response matrices have momentum transfer dependence:

```
M_ij(q²) = Σ_k ⟨N | O_k | N ⟩_q² × (nuclear structure factor)
```

**Parameterization**: Fit to nuclear shell model or ab-initio calculations:

```
M(q²) ∝ [F(q²)]² × (1 + q² corrections + ...)
```

### Nucleon vs Cross-Nucleon Contributions

**Single nucleon (n,n) or (p,p)**: Both neutrons in neutron, both protons in proton.

**Cross-nucleon (n,p)**: One neutron and one proton interacting with WIMP.

The full response matrix is:

```
W = (W_pp, W_pn, W_nn)
```

where:
- **W_pp**: Two-proton contribution
- **W_pn**: One proton, one neutron
- **W_nn**: Two-neutron contribution

**Magnitude**: Cross-nucleon contributions are typically smaller (~10-20%) than diagonal terms.

## Nuclear Response Functions

### Definition

Nuclear response functions quantify how nuclei respond to external probes. For WIMP/CEvNS:

```
R_i(q²) = ⟨nucleus | Σ_i (probe operator)_i | nucleus ⟩
```

### Response Types

**Spin-independent (SI)**: Couples to scalar density

```
S_SI(q²) = Σ_N |F(q²)|²
```

- Largest cross-section
- Coherent sum over all nucleons
- Scales with A² (mass number squared)

**Spin-dependent (SD)**: Couples to spin density

```
S_SD(q²) = Σ_N (gA_N)² |F_SD(q²)|²
```

- Much smaller than SI
- Depends on unpaired nucleons
- Sensitive to nuclear spin structure

**Interference**: Between SI and SD

```
S_SI×SD(q²) = Σ_N (Qw_N)(gA_N) × (form factor products)
```

### Parameterization

Stored as power-law or polynomial fits in momentum transfer:

**Fermi-based model**:
```
F(q) = [1 + (qa)²]^(-n)
```

with nuclear radius scale a and power n.

**Helm model** (monopole):
```
F(q) = 3j₁(qR) / (qR)
```

where j₁ is spherical Bessel function and R is nuclear radius.

### Data Sources

Response functions in Nuclere.jl from:

1. **Anand et al. (2014)**: Detailed calculations for many isotopes
   - Spin-dependent and spin-independent
   - Momentum transfer ranges
   - Different parameterizations

2. **Hoferichter et al. (2015-2016)**: Updated calculations
   - Chiral EFT matching
   - Improved axial couplings
   - Better treatment of isovector

3. **Lattice QCD**: Hadronic matrix elements

## Quark-to-Nucleon Matching

### Purpose

Convert physics at high energies (quark-level couplings in EFT at weak scale) to low energies (nucleon-level couplings in NREFT).

### Weak Charge Matching

**Quark-level**: Z boson couples to individual quarks

```
Interaction ∝ CVu × (ū u) + CVd × (d̄ d)
```

**Nucleon-level**: Compose into nucleon bilinears

```
Qwp = 2×CVu + CVd    (proton has 2u + 1d)
Qwn = CVu + 2×CVd   (neutron has 1u + 2d)
```

**Physics**: Each quark in nucleon carries the same coupling strength.

### Axial Matching

**Quark-level**: Z couples to quark spin

```
Interaction ∝ CAu × (ū γ5 u) + CAd × (d̄ γ5 d) + CAs × (s̄ γ5 s)
```

**Nucleon-level**: Average over nucleon wave function

```
gAp = CAu × Δu_p + CAd × Δd_p + CAs × Δs_p
gAn = CAu × Δu_n + CAd × Δd_n + CAs × Δs_n
```

where **Δq_N** are **hadronic matrix elements** (nucleon structure constants).

### Hadronic Matrix Elements

**Definition**: Spin fraction of nucleon carried by quark flavor:

```
Δq_N = ⟨N | (q̄ γ5 q) | N ⟩
```

**Standard values** (from deep inelastic scattering):

| Quark | Proton | Neutron |
|-------|--------|---------|
| Δu_p | +0.84 | -0.43 |
| Δd_p | -0.43 | +0.84 |
| Δs_p | -0.08 | -0.08 |

Sum rule: Δu + Δd + Δs ≈ 1/2 (quark contribution to spin)

Remaining ~1/2 from orbital angular momentum and gluons.

### Higher-Energy Running

Matching also involves running quark couplings from high scale (weak scale ~100 GeV) to low scale (nuclear ~1 GeV):

```
CVu(μ_weak) → running → CVu(μ_nuclear)
```

Can affect magnitude by ~10-20% depending on scale difference.

## Form Factors

### Definitions

Form factors parameterize spatial distribution of charge/magnetism/spin:

**Charge form factor**:
```
F_ch(q²) = ∫ ρ(r) exp(i q·r) d³r / Z
```

where ρ(r) is proton charge density.

**Axial form factor**:
```
F_ax(q²) = ∫ ρ_ax(r) exp(i q·r) d³r / (gA)
```

where ρ_ax(r) is axial-vector density.

### Q² Dependence

Momentum transfer q² defined from kinematics:

```
q² = (k_in - k_out)²
```

Typical ranges:
- **Low energy** (CEvNS): q² ≈ 10⁻⁵ - 10⁻² GeV²
- **Direct detection** (WIMP): q² ≈ 0.001 - 1 GeV²

**Form factor suppression**: At high q², oscillations suppress scattering.

### Implementation

Stored as parameterized functions:

```julia
# Single Gaussian
F(q²) = exp(-q² / Q₀²)

# Helm model
F(q²) = 3j₁(qR) / (qR) × exp(-(qa)²/2)

# Fermi form
F(q²) = [1 + (qa)²]^(-n)
```

## References

**CEvNS Theory**:
- Anand et al. (2014) [1405.5908](https://arxiv.org/abs/1405.5908)
- Hoferichter et al. (2016) [1605.08043](https://arxiv.org/abs/1605.08043)

**WIMP NREFT**:
- Fitzpatrick et al. (2013) [1203.3542](https://arxiv.org/abs/1203.3542)
- Anand et al. (2014) [1308.6288](https://arxiv.org/abs/1308.6288)
- Hoferichter et al. (2015) [1507.08928](https://arxiv.org/abs/1507.08928)
- Hoferichter et al. (2015) [PRD 99, 055031](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.99.055031)

**Hadronic Matrix Elements**:
- Nucleon structure from deep inelastic scattering
- Lattice QCD calculations
- Chiral perturbation theory

**Nuclear Models**:
- Shell model calculations
- Mean-field approaches
- Random phase approximation (RPA)
