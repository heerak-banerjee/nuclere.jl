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
using Nuclere

weak = WeakFormFactor.configure("133Cs"; matchmaker=WeakChargeSM)
q2 = [0.0, 0.05, 0.1] # fm⁻²
result = weak.method(q2)((sin2theta_W=0.23,))
```

## Tutorials

Instantiate the repository project and use a Julia kernel with `Plots` available
on its load path for the graphical notebooks. Start in `examples/` or the
repository root. Run the cells in order; each notebook is self-contained.

1. [DataRegistry](./examples/Tutorial_DataRegistry.ipynb): search by element,
   isotope, response and citation; fetch individual records and batches.
2. [Nuclear responses, spin and W](./examples/Tutorial_NuclearResponses.ipynb):
   distinguish amplitudes from matrices and propagate priors. Missing errors
   give nominal curves only unless you explicitly supply a prior.
3. CEvNS: [weak](./examples/Tutorial_CEvNS_Weak.ipynb),
   [charge](./examples/Tutorial_CEvNS_Charge.ipynb),
   [axial](./examples/Tutorial_CEvNS_Axial.ipynb),
   [scalar](./examples/Tutorial_CEvNS_Scalar.ipynb) and
   [tensor](./examples/Tutorial_CEvNS_Tensor.ipynb). Each compares direct
   inputs, a built-in matcher, a custom rule and a momentum-dependent rule.
4. [WIMP scattering](./examples/Tutorial_WIMP.ipynb): reproduce a direct
   contraction with quark matching, introduce a finite-range mediator,
   compare nuclear prescriptions and recognize rejected samples.

### Reproduce the response benchmarks

Run the full package suite from the repository root. To run only the reference
and smoke tests, make `ForwardDiff` available on the load path and use the
second command.

```sh
julia --project -e 'using Pkg; Pkg.test()'
julia --project --startup-file=no -e 'include("test/test_setup.jl"); include("test/response_tests.jl")'
```

The [CEvNS tests](./test/cevns_reference_tests.jl) use published fits and
radii from [Hoferichter et al.](https://doi.org/10.1103/PhysRevD.102.074018),
not digitized figures. The [WIMP tests](./test/wimp_reference_tests.jl)
use the [PRD 99 auxiliary fits](https://doi.org/10.1103/PhysRevD.99.055031)
for argon-40 and an independent closed-form reduction of the fluorine-19
densities in [DMFormFactor v6](https://www.ocf.berkeley.edu/~nanand/software/dmformfactor/v6.zip).
Neither Mathematica nor a network connection is required to run these tests.

## Examples

All examples are under [examples/](./examples/):

- [Response_Bands.ipynb](./examples/Response_Bands.ipynb): bare, weak, spin and axial bands with fixed-input sidebars
- [WIMP_NREFT_Xe.ipynb](./examples/WIMP_NREFT_Xe.ipynb): xenon nuclear response channels vs q in GeV
- [WIMP_NREFT_Autodiff.ipynb](./examples/WIMP_NREFT_Autodiff.ipynb): gradient and optimization visualization
- [WIMP_NREFT_Matching_1505.ipynb](./examples/WIMP_NREFT_Matching_1505.ipynb): indexed WIMP matching
- [example_matchmaker_workflow.jl](./examples/example_matchmaker_workflow.jl): propagate a fitted coefficient into a scalar amplitude
- [coupling_level_interfaces.jl](./examples/coupling_level_interfaces.jl): method-level script reference
- [data_registry_introspection.jl](./examples/data_registry_introspection.jl): detailed script-level data introspection
- [data_versions_catalog_overview.jl](./examples/data_versions_catalog_overview.jl): detailed script-level catalog inspection
- [wimp_nreft_response_matrices.jl](./examples/wimp_nreft_response_matrices.jl): script response-matrix construction
- [wimp_nreft_autodiff_examples.jl](./examples/wimp_nreft_autodiff_examples.jl): script AD/batch workflows

`Helpers.prior_band` computes pointwise quantiles without a plotting dependency.
Loading `Plots` activates the optional plotting extension. The specialized
helpers accept **q in GeV**, not the q² in fm⁻² used by `method`.

```julia
using Nuclere, Plots
using Nuclere.Helpers
q = range(0.01, 0.2; length=100)
response = NuclearResponse.get_nuclear_response("133Cs", "M.plus")
plot_response_band(response, q, "133Cs M.plus")
plot_ff_band(WeakFormFactor.configure("133Cs"), q, "Weak"; draws=500, coverage=90)
```

### WIMP NREFT Response Matrices

```julia
using Nuclere

iso = "129Xe"
q2 = [0.0, 0.01, 0.05]  # fm⁻²
W = WIMPNuclearTensors.configure(iso).method(q2)((;))
W[1].M  # 2×2 reduced nuclear matrix, no WIMP inputs

nr = WIMPNREFTFormFactors
ops = nr.available_operators(iso)
settings = (m_chi=50.0, v_rel=0.001, wimp_spin=1//2, operators=ops)
ff = nr.configure(iso; settings...)
F = ff.method(q2)((;))  # 28×28×3 for this target
nr.coupling_order(ops)   # c1_p, c1_n, c3_p, c3_n, ...

amp = nr.configure_amplitude(iso; settings...)
sample = Assembly.set_poi(amp, [:c1_p, :c1_n, :m_chi, :v_rel])
results = sample.method(q2)((c1_p=1.0, c1_n=1.0))
```

`F` replaces the coupling-weighted 6×6 diagonal with a symmetric operator-pair
matrix. `configure_amplitude` evaluates the spin-averaged `c† F c` and accepts
a `matchmaker` with static or q²-dependent rules targeting selected coefficients.

Use `m_chi` in GeV and nonrelativistic `v_rel` in units of c. The target mass
uses the atomic mass in u less the electrons, neglecting electronic binding.
The elastic bound is `0 ≤ q ≤ 2μT v_rel`, with `μT` the WIMP–target reduced
mass. A rejected evaluation warns and returns `missing` for that point (an
all-missing matrix slice for a grid). In a sampler reject that draw; do not
replace it with zero. Invalid configurations and missing required data are errors.

**Conventions and coverage.** The matrix uses the dimensionless `q/mN`
operators and particle responses of [Anand et al., Eqs. 37–41](https://arxiv.org/abs/1308.6288v1).
The factor `4π/(2J+1)` is in `F`, not `W`. The normalized nuclear products
correspond to [Fitzpatrick et al., Eqs. 73–74](https://doi.org/10.1088/1475-7516/2013/02/004).
Do not mix the older dimensionful operator coefficients of Eq. 77 with this
basis: the transverse O3 coefficient and O4–O5 and O8–O9 signs here follow
Eq. 38 of 1308.6288v1.

**Nuclear inputs.** `prescription=:auto` selects one response list for the
whole configuration. `WIMPNuclearTensors.configure`, `nr.configure`,
`nr.configure_amplitude` and `nr.available_operators` accept the same keyword.

- `:fitzpatrick` selects the [Anand, Fitzpatrick & Haxton](https://doi.org/10.1103/PhysRevC.89.065501)
  one-body density matrices from [DMFormFactor v6](https://www.ocf.berkeley.edu/~nanand/software/dmformfactor/).
  These are the default for 19F, 23Na, 28–30Si, 70/72/73/74/76Ge, 127I and
  128/129/130/131/132/134/136Xe. The registry stores the original signed
  densities, not fitted W curves. For example,
  `NuclearResponse.get_nuclear_response("129Xe","Anand.OBDM").method(0.05)`
  returns the reduced W matrices. The `anand_obdm` MatchMaker converts each
  row (multipole rank, isospin rank, bra and ket oscillator shells and doubled
  angular momenta) into single-particle polynomials at configuration. It sums
  densities separately for each multipole and nucleon before forming products
  at `y = q²b²/4`. Varying `Anand_OBDM_129Xe_rho_1`, for example, changes
  all channels that depend on that row.
- `:hoferichter` selects only M and Φ″ monopoles and the available signed spin
  multipoles, restoring the conventional spin normalization. It does not
  borrow Δ or Δ–Σ′ from the older Appendix A.3 fits. O5/O8 require Δ for
  nonzero target spin; O12/O13 require Φ̃′ for J ≥ 1. Forbidden multipoles
  vanish by selection rules. CEvNS continues to use its original tags.

When the isotope has no Anand table (currently 40Ar and 133Cs), `:auto`
warns at configuration and selects `:hoferichter`. Explicit selections never
fall back. The default operator list includes only supported operators;
requesting an unsupported one is an error. A missing or malformed component
of an existing table is not filled from another calculation.

### Quark-to-NREFT matching

Use the individual reductions in [Dent et al., Tables VII–X](https://doi.org/10.1103/PhysRevD.92.063515).
Rows are numbered from 1 across mediator sections within each table, including
zero reductions. Table X rows 13 and 14 are split by nucleon current into
`X_13S`, `X_13T`, `X_14P`, `X_14T` (scalar, tensor and pseudoscalar).

```julia
using Nuclere
uv = WIMPNREFTMatching
uv.term_index(wimp_spin=1, mediator_spin=1, mediator_charge=:uncharged)
mm = uv.configure(terms=(:X_5, :X_7, :X_8), params=(mG=200.0,))
inputs = (b6=0.2+0.1im, h3_u=0.4, h4_d=-0.3)
charges = mm.rules(0.03, merge(inputs, (m_chi=50.0,)))

settings = (matchmaker=mm, m_chi=50.0, v_rel=0.001)
kernel = WIMPNREFTFormFactors.configure("129Xe"; settings...)
amp = WIMPNREFTFormFactors.configure_amplitude("129Xe"; settings...)
c = WIMPNREFTFormFactors.couplings_to_vector(charges, mm.operators)
@assert amp.method(0.03)(inputs) ≈ real(c' * kernel.method(0.03)((;)) * c)
```

Alternatively, pass the same three quantum-number filters to `uv.configure`
instead of `terms` to select all rows for one model. Supply the heavy mediator
mass in GeV: `mphi`/`mG` for neutral scalar/vector, `mPhi`/`mV` for charged
scalar/vector, `mQ` for a charged spinor. The contact reduction assumes a
heavy mediator; it does not model a propagator near resonance. The WIMP
spin and required operators propagate to the kernel, not to nuclear W.
The amplitude shares `m_chi`, `mN` and q² (fm⁻²) between matching and
kinematics. Mediator masses are fixed unless selected with `Assembly.set_poi`.

The default `:quark` mode uses flavor suffixes on `h` for neutral mediators
and on both vertices for charged ones. Scalar and pseudoscalar currents
include u,d,s,c,b,t; vector uses u,d and axial/tensor use u,d,s.
`hadronic_mode=:universal` ties flavors before summing the same registry
inputs, rather than substituting the paper's rounded universal constants.
Pseudoscalar and gluon inputs come from [Dienes et al., Table II](https://doi.org/10.1103/PhysRevD.90.015012).
The two matching schemes share the axial spin fractions `Delta_u_p`,
`Delta_d_p`, `Delta_s_p` and leading tensor charges `Tu_p`, `Td_p`, `Ts`.
Neutrons exchange u and d for these charges; the strange inputs are common.
The measured isovector axial charge and pseudoscalar densities are distinct
inputs, not aliases of the spin fractions.

The scalar fractions `fu_p`, `fd_p`, `fu_n`, `fd_n`, `fs` are also shared.
Dent's `f_Tq` is the zero-momentum `f_q` of the CEvNS convention, **not**
the matched coupling `h1_N`. Dent weights each light fraction by
`h1_q * mN / mq`, whereas CEvNS uses `CSq * mN`. The neutron light
fractions include isospin breaking and are not obtained by exchange.

For standalone evaluations use `mm.rules(q2, inputs)` with `m_chi` in GeV
and the same q² in fm⁻² as the kernel.

**Spin one.** The accepted paper's B1/B5 (preprint A1/A5) describe neutral
mediators only. O12 is present for charged spinor exchange. In Table X the
momentum-dependent O4 terms cancel against `(q²/mN²)c6` in the longitudinal
combination, not in O4 alone. We retain O6 and O12. For the common operators
we use Anand's spin trace; for O17, O18 and O10–O18 interference we use
[Catena, Fridell & Krauss, Eq. 4.7](https://arxiv.org/abs/1907.02910).
This does not introduce O19 or O20 into the Dent matching basis.

### Matching Layer: Quark to Nucleon

```julia
using Nuclere
nucleon_weak_charges = WeakChargeDirect.rules((CVu=0.5, CVd=-0.3))
axial = AxialChargeDirect()
nucleon_axial = axial.rules(merge(axial.params, (CAu=1.0, CAd=1.0, CAs=0.0)))
```

## Weak form factor

Configure the isotope once. Bind any scalar or array of q² in fm⁻², then
reuse the returned function across parameter draws. Omitted inputs use their
nominal values.

```julia
using Nuclere

ff = WeakFormFactor.configure("133Cs"; matchmaker=WeakChargeSM)
at_grid = ff.method([0.0, 0.05, 0.1])
at_grid((sin2theta_W=0.23,))
ff.method(0.1)((;))
```

Matching rules can accept `source` alone or `(q2, source)`. The latter are
evaluated at each scalar momentum transfer, including in the normalization:

```julia
running = Matchmakers.WeakChargeMatcher(
    :slope, (q2, p) -> (Qwp=-0.075 + p.slope * q2, Qwn=1.0),
    (:Qwp, :Qwn), (slope=0.2,), (;), "")
ff = WeakFormFactor.configure("133Cs"; matchmaker=running)
ff.method([0.0, 0.1])((slope=0.3,))
```

## Spin structure factors

Configure each channel once, then pass momentum transfer squared in fm⁻²
and optionally a named tuple of parameters. The three results `S00`, `S01`
and `S11` each have the shape of the input grid, or are scalars for scalar input.

```julia
using Nuclere

transverse = SpinFactors.configure("133Cs", :transverse)     # SigmaPrime
longitudinal = SpinFactors.configure("133Cs", :longitudinal) # SigmaPrimePrime
q2 = [0.0, 0.05, 0.1]
spin = transverse.method(q2)((;))
SpinFactors.nucleon_basis(spin)     # Sp = S00 + S11 + S01, Sn = S00 + S11 - S01
longitudinal.method(q2)((rA2=0.5,))  # axial radius squared in fm²
```

Each multipole requires both proton and neutron responses. The axial radius
correction applies only to the isovector amplitude. Use `Assembly.set_poi`
to change which inputs can vary without reloading the tables.

## Axial form factor

```julia
using Nuclere

q2 = [0.0, 0.05, 0.1]  # fm⁻²
axial = AxialFormFactor.configure("133Cs")
axial.method(q2)((gA_p=1.2, gA_n=-1.1))
sm = AxialFormFactor.configure("133Cs"; matchmaker=AxialChargeSM())
sm.method(q2)((;))
quark = AxialFormFactor.configure("133Cs"; matchmaker=AxialChargeDirect())
quark.method(q2)((CAu=1.0, CAd=-1.0, CAs=-1.0))
```

The axial result is `8π/(2J+1)` times `gA0² S00 + gA0 gA1 S01 + gA1² S11`
using **transverse** spin factors. Only the couplings take half-sums and
half-differences. This removes the extra factor of 1/4 in the previous axial
implementation. Use `include_delta=false` to omit the axial radius correction.
Both axial matchmakers load the nominal quark weights from `axial.sm` in
the hadronic table. The notebook uses `constants.hbarc` from the same table
to convert momentum in GeV to inverse femtometres.

## Charge and scalar amplitudes

```julia
using Nuclere

q2 = [0.0, 0.05, 0.1]  # fm⁻²
charge = ChargeFormFactor.configure("133Cs")
charge.method(q2)((;))  # F_ch(0) = 1

direct = ScalarFormFactor.configure("129Xe")
direct.method(q2)((fp=1.0, fn=0.5, fpi=0.2, fpi_theta=0.1))

mm = ScalarChargeDirect()
scalar = ScalarFormFactor.configure("129Xe"; matchmaker=mm)
scalar.method(q2)((CSu=1.0, CSd=-0.5, CSs=0.1, CSg_prime=0.01))

one_body = ScalarFormFactor.configure("133Cs"; include_two_body=false,
    matchmaker=ScalarChargeDirect(; include_two_body=false))
```

Both methods return amplitudes, not their squares. The charge calculation
includes proton recoil and both nucleon magnetic moments. Configured `mN`
is the average nucleon mass in GeV. `ChargeFormFactor.ProtonRadius()` maps
the rms radius in fm to its squared value in fm².

Direct scalar inputs `fp` and `fn` are effective charges at the evaluation
momentum. Matching replaces the charges with Wilson coefficients and
hadronic inputs. `CSg_prime` is the gluon coefficient after heavy-quark
matching. Free coefficients default to zero. The matchmaker uses
`t = -q² (ℏc)²` in GeV² times the slope combination in Eq. (23) of
[the CEvNS reference](https://doi.org/10.1103/PhysRevD.102.074018).
Both matchers derive the leading heavy fraction separately for each nucleon
as `2(1 - fu - fd - fs)/27`. Table I's effective `0.068(1)` is retained
only for reference, not as an independent prior.

The scalar slope and pion coupling use the same `xi_ud = 0.370(28)`,
inferred from Table I rather than the `0.35(2)` in Eq. (25).
The pion fractions `(1 - xi_ud)/2` and `(1 + xi_ud)/2` are therefore
`0.315(14)` and `0.685(14)` and sum to one under variation.

The full scalar amplitude requires `FPi` and `FEb` for the pion and binding
terms. Missing channels raise an error. Use the explicit one-body option
above for isotopes without these tables. The default pion mass `mPi` is
`(2M_charged + M_neutral)/3` in GeV. Override it in the input tuple, e.g.
`mPi=DataRegistry.get_hadronic_data("masses.pion.charged").params.value`.
The neutral mass is available as `masses.pion.neutral`.

## Tensor form factors

```julia
using Nuclere

q2 = [0.0, 0.05, 0.1]  # fm⁻²
mm = TensorChargeDirect()
transverse = TensorFormFactor.configure("129Xe", :transverse; matchmaker=mm)
longitudinal = TensorFormFactor.configure("129Xe", :longitudinal; matchmaker=mm)
c = (CTu=0.4, CTd=-0.3, CTs=0.1)
FT = transverse.method(q2)(c)
FL = longitudinal.method(q2)(c)

direct = TensorFormFactor.configure("129Xe", :transverse)
direct.method(q2)((gT_p=1.0, gT_n=0.0))
```

`TensorChargeDirect()` uses the tabulated zero-momentum tensor charges,
exchanging up and down for the neutron. Both channels use uncorrected spin
factors. The isoscalar and isovector couplings are the half-sum and
half-difference of `gT_p` and `gT_n`. The returned responses are already
quadratic and include `16π/(2J+1)` and `64π/(2J+1)`, respectively. With
recoil energy `T` and neutrino energy `E`, the tensor cross section is
`dσ/dT = mA/(2π) × [(2 - mA*T/E² - 2T/E) FT + (1 - T/E) FL]`.

## Architecture

The library is organized into functional modules:

```
src/
├── Nuclere.jl                    # Main module and exports
├── Matchmakers.jl                # Matching rules and nuclear response parameterizations
├── NuclearResponse.jl            # Bare nuclear responses
├── SpinFactors.jl                # Transverse and longitudinal spin structure factors
├── DataRegistry.jl               # On-demand data and catalog queries
├── Assembly.jl                   # Parameter and prior selection
├── Helpers.jl                    # Density reduction and band helpers
├── helpers/
│   ├── anand_density.jl
│   └── plot_bands.jl             # Loaded by the optional Plots extension
└── form_factors/
    ├── cevns/
    │   ├── charge_form_factor.jl
    │   ├── scalar_form_factor.jl
    │   ├── tensor_form_factor.jl
    │   ├── axial_form_factor.jl
    │   └── weak_form_factor.jl
    └── wimp_nreft/
        ├── wimp_matching.jl
        ├── wimp_w_tensors.jl
        └── wimp_nreft_form_factors.jl
```

### Design Principles

1. **Separation of Concerns**: Matching (quark→nucleon), form factors (nucleon→observable), and response calculations are independent and composable

2. **Type Genericity**: All functions use `::Real` type constraints, enabling automatic differentiation without special AD versions

3. **Stateless Computation**: Parameters passed explicitly; no global state enables thread safety and functional composition

4. **Configuration-Based API**: Configure individual form factors and call `ff.method(q2)(inputs)`.

5. **Extensibility Without Modification**: Users add custom matching or hadronic models in new modules without changing existing code

## Documentation

- [Documentation](https://heerak-banerjee.github.io/nuclere.jl/) · [Overview](./docs/src/index.md) · [Tutorial notebooks](./examples)
- Documenter generates the data catalog, notebook previews and Codemap from the checkout. Keep the saved PNG outputs in the notebooks. Document new exports in [the Codemap](./docs/codemap.jl).
- Select **GitHub Actions** as the repository's Pages source. Pull requests check the build; successful CI pushes on `main` and manual runs on `main` publish `docs/build`.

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

The elastic basis contains O1 and O3–O15, plus O17 and O18 for spin one,
each with separate proton and neutron coefficients.

Response matrices depend on:

- **Nuclear spin structure**: Spin-dependent and spin-independent responses
- **Momentum transfer**: Q² dependence of nuclear form factors
- **Nucleon type**: Separate proton (p) and neutron (n) contributions

## Data Files

Nuclear and hadronic data are stored in TOML format and loaded via the data registry:

```
src/data/
├── nuclear_data.toml
├── hadronic_data.toml
└── data_versions_catalog.toml
```

Repository-level dataset version metadata is tracked in
[data_versions_catalog.toml](./src/data/data_versions_catalog.toml),
including source/version coverage for nuclear and hadronic entries plus
direct attribution of PRD99.055031-ingested table entries and metadata-only
literature versions with author/year/DOI provenance. Use
`DataRegistry.get_data_versions()` to read the catalog. Counts refer to
the adopted DOI, not supporting papers or derived quantities. A data
record's `bib` lists the adopted DOI first, then any supporting DOIs on
separate lines. Form factors merge these into `bibs`. Export offline:

```julia
using Nuclere
ff = AxialFormFactor.configure("133Cs"; matchmaker=AxialChargeDirect())
println(Bibliography.format_bibliography(ff.bibs, :bibtex))
```

Unknown DOIs raise `KeyError` rather than producing placeholder citations.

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

1. **Custom Matching Prescriptions**: Construct a `MatchMaker` and pass it to the channel's `configure` method.
2. **New Form Factor Types**: Implement `FormFactor` and add a channel module in `src/form_factors/`.
3. **Additional Nuclear Data**: Add cited entries to `src/data/nuclear_data.toml` and update the catalog.

See documentation for extension patterns and testing requirements.

## License

MIT License

## Authors

- Heerak Banerjee
- With contributions from Copilot (Copilot-assisted development)
