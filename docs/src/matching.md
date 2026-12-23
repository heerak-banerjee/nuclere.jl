# MatchMakers

A `MatchMaker` changes **which parameters you supply**, without changing
the nuclear response. For example, a weak form factor normally consumes
two charges. A rule can instead expose one weak mixing angle and calculate
both charges from it. The original model is not mutated: configure a new
one to swap the rule, and vary its inputs at evaluation time.

```@raw html
<div class="nu-flow">
<div><b>source</b>sin²θ<sub>W</sub></div>
<div><b>rules(p)</b>4 sin²θ<sub>W</sub> − 1, &nbsp;1</div>
<div><b>target</b>Qwp, Qwn</div>
<div><b>observable</b>F<sub>W</sub>(q²)</div>
</div>
```

## Fixed rule

The source and target are symbols or tuples of symbols. `params` provides
source defaults, `errors` specifies widths where appropriate and `bib`
records provenance. The returned keys must match the declared targets.
This example uses the package's charge sign convention.

```@example rules
using Nuclere
fixed = WeakChargeMatching(:s, p -> (Qwp=4p.s - 1, Qwn=1.0),
    (:Qwp, :Qwn), (s=0.23,), (s=0.001,), "")
direct = WeakFormFactor.configure("133Cs")
mapped = WeakFormFactor.configure("133Cs"; matchmaker=fixed)
q2 = [0., 0.03, 0.1]
p = (s=0.22,)
@assert mapped.method(q2)(p) ≈ direct.method(q2)(fixed.rules(p))
(mapped.poi, mapped.method(q2)(p))
```

The width is illustrative. A custom citation may be empty for an original
example; scientific rules should carry the appropriate publication DOI.

## Running coupling

Here a new interaction shifts the proton charge by
``\epsilon\,m_X^2/(m_X^2+|\mathbf q|^2)``. This illustrative propagator
is not a prediction for Standard Model running. We keep the mediator mass
fixed in GeV and vary only its strength. The evaluator passes a scalar
grid point to `rules(q2, p)` and assembles the results.

```@example rules
hc = DataRegistry.get_hadronic_data("constants.hbarc").params.value
base = WeakChargeSM.rules(WeakChargeSM.params)
running = let mass = 0.03, hc = hc, base = base
    rule(t, p) = (Qwp=base.Qwp + p.eps*mass^2/(mass^2 + t*hc^2), Qwn=base.Qwn)
    WeakChargeMatching(:eps, rule, (:Qwp, :Qwn), (eps=0.,), (;), "")
end
light = WeakFormFactor.configure("133Cs"; matchmaker=running)
draw = (eps=0.02,)
@assert light.method(q2)(draw) ≈ [direct.method(t)(running.rules(t, draw)) for t in q2]
[running.rules(t, draw).Qwp for t in q2]
```

![Four axial parameterizations compared on a common momentum grid](generated/Tutorial_CEvNS_Axial-1.png)

The [axial lesson](generated/Tutorial_CEvNS_Axial.md) repeats the comparison
for spin-dependent scattering. A constant rule can be tested once per draw;
a running rule must agree point by point, not just at zero.

## Matching across layers

| Layer | Independent inputs | Rule output |
|:--|:--|:--|
| Nuclear fit | oscillator length and polynomial coefficients | `rules(params)(q2)(overrides)`; no named target |
| Density reduction | shell quantum numbers and signed one-body densities | nuclear W matrices, including interference |
| Weak and axial | weak angle, quark couplings or spin fractions | proton and neutron charges |
| Scalar | Wilson coefficients, scalar fractions and slopes | momentum-dependent one- and optionally two-body charges |
| WIMP | vertices, mediator masses and hadronic elements | ordered nucleon coefficients for selected operators |

For example, inspect an indexed reduction before choosing a mediator. The
amplitude supplies the same mass and momentum to the rule and the kernel.

```@example rules
U = WIMPNREFTMatching
row = U.term_index(wimp_spin=1//2, mediator_charge=:uncharged).VIII_5
uv = U.configure(terms=:VIII_5, params=(mG=100., lambda3=1., h3_u=1.))
(row, uv.operators, uv.rules(0.02, (m_chi=50.,)))
```

See [matching constructors](generated/Matchmakers.md) and the
[WIMP index](generated/WIMPNREFTMatching.md) for field types and alternatives.
