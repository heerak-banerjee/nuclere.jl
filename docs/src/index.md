# Nuclere.jl

Compute nuclear responses for coherent elastic neutrino–nucleus scattering
(CEνNS) and nonrelativistic WIMP scattering. Start with a target and a
momentum grid, or work backwards from a prediction to the coefficients
and papers behind it.

```@raw html
<div class="nu-flow">
<div><b>01 · Discover</b>Isotope, channel, version and DOI</div>
<div><b>02 · Bind</b>Multipoles, densities and hadronic inputs</div>
<div><b>03 · Match</b>Direct charges or a rule at each q²</div>
<div><b>04 · Evaluate</b>Amplitudes, spin factors or matrices</div>
</div>
```

## A prediction in three lines

From a Julia environment, install the package with
`import Pkg; Pkg.add(url="https://github.com/heerak-banerjee/nuclere.jl")`.
For development use `Pkg.develop(path="/path/to/nuclere.jl")` instead.

```@example start
using Nuclere
weak = WeakFormFactor.configure("133Cs"; matchmaker=WeakChargeSM)
weak.method([0.0, 0.05, 0.1])((sin2theta_W=0.23,))
```

![Direct and matched weak amplitudes for caesium](generated/Tutorial_CEvNS_Weak-1.png)

Read the curve from left to right: at zero momentum the normalized weak
amplitude is one for nonzero total weak charge. As the wavelength shrinks,
the spatial distribution of the nucleons matters. This is an **amplitude**,
not a recoil spectrum.

## Choose how much to control

| I need… | Start here |
|:--|:--|
| A table of coefficients or a DOI | [Data Catalog](generated/catalog.md) |
| A new coupling or light mediator | [MatchMakers](matching.md) |
| A CEνNS observable, nuclear W or operator matrix F | [Form Factors](factors.md) |
| A worked analysis and saved plots | [Tutorials](generated/tutorials.md) |
| Exact argument types, result fields and source | [Codemap](generated/codemap.md) |
| A reproducible reference list | [Citation](citation.md) |
| Independent numerical checks | [Tests and Verifications](checks.md) |

Configuration reads the selected records once for use by the evaluator.
`method(q2)` binds the **positive squared three-momentum in fm⁻²**.
Call the result with `(; )` for nominal values, or a named tuple of active
parameters. With momenta in GeV, use `q2 = (q ./ hbarc).^2`, where
`hbarc = DataRegistry.get_hadronic_data("constants.hbarc").params.value`.

```@example start
q2 = [0., 0.05, 0.1]
fit = Assembly.set_poi(weak, [:sin2theta_W])
predict = fit.method(q2)
draws = [(sin2theta_W=s,) for s in (0.22, 0.23)]
@assert predict(first(draws)) ≈ [fit.method(t)(first(draws)) for t in q2]
predict.(draws)
```

The grid and the draws are separate axes. Scalar form factors broadcast
over the grid; matrix kernels keep the operator axes first. For gradients,
differentiate the evaluation, not registry I/O or a discrete choice of
operator. Install ForwardDiff in the calling environment for this example.

```@example start
using ForwardDiff
ForwardDiff.derivative(s -> fit.method(0.1)((sin2theta_W=s,)), 0.23)
```

## Audit a prediction

`params` retains nominal values even for fixed inputs. `poi` and `priors`
describe the active fit, **not** the published errors. Pass replacement
distributions with `Assembly.set_poi(weak, names; priors=...)`. A missing
measurement does not establish a zero uncertainty.

```@example start
record = only(filter(d -> d.tag == "radii.proton", fit.data))
(record.params, record.errors, record.bib, fit.poi, fit.priors, keys(fit.params))
```

Inspect a bare response's `errors` and `bibs`, or a matching rule's
`params`, `errors` and `bib`. For individual flavor inputs bound by a
matcher, query their registry tags directly. Export the collected references
with `Bibliography.format_bibliography(fit.bibs, :bibtex)`.
