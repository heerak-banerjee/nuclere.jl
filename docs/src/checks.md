# Tests and Verifications

## Reproduce a published fit

Compare an independent evaluation of the caesium isoscalar monopole
([Hoferichter et al., Table VI](https://doi.org/10.1103/PhysRevD.102.074018))
with the registry evaluator. The coefficients here are intentionally
independent of the getter. The arXiv figure sources contain plots rather
than numerical curve tables; these checks do not digitize the plots.

```@example verify
using Nuclere
response = NuclearResponse.get_nuclear_response("133Cs", "M.plus")
coeffs = (133., -134.2, 38.9577, -4.12938, 0.151119, -0.00103353)
for t in (0., 0.0625, 0.25)
    u = t * 2.2976^2 / 2
    expected = exp(-u/2) * evalpoly(u, coeffs)
    actual = response.method(t)
    @assert isapprox(actual, expected; rtol=1e-12)
    println((q2=t, published_fit=expected, computed=actual, residual=actual-expected))
end
```

## Benchmark coverage

| Reference | Independent calculation | Quantity compared |
|:--|:--|:--|
| [CEνNS tables](https://doi.org/10.1103/PhysRevD.102.074018) | Reconstruct caesium electric, mirror and strange currents and differentiate at zero | charge and weak radii 4.78 and 5.08 fm, absolute tolerance 0.005 fm |
| Same publication and xenon fits | Combine signed spin multipoles and evaluate scalar and binding terms separately | axial and tensor contractions, scalar amplitude including two-body currents |
| [PRD 99 auxiliary notebook](https://doi.org/10.1103/PhysRevD.99.055031) | Evaluate argon-40 fit coefficients with the original oscillator prescription | M, Φ″, mixed blocks, pion and binding fits; monopole relative tolerance 2×10⁻⁵ allows for rounded oscillator length |
| [DMFormFactor v6](https://www.ocf.berkeley.edu/~nanand/software/dmformfactor/v6.zip) | Reduce fluorine-19 rank-zero occupations analytically, bypassing the general angular recoupling | nuclear and operator blocks at 0, 0.01 and 0.04 fm⁻², relative tolerance 10⁻¹¹ |
| [Dent Tables VII–X](https://doi.org/10.1103/PhysRevD.92.063515) | Compare explicit flavor sums and selected operator reductions | matching weights, kinematic cancellations and interference |

These are regression tests against published inputs, **not** live executions
of the external packages. The [data checks](https://github.com/heerak-banerjee/nuclere.jl/blob/main/test/database_sanity_tests.jl)
also reconcile counts, values, units, errors and DOI links with the catalog.

## Check a nuclear matrix before matching

For xenon-129, ``J=1/2``. At zero momentum the coherent block, after
multiplication by ``4\pi/(2J+1)``, must reproduce the outer product
of the proton and neutron numbers within density precision.

```@example verify
W = WIMPNuclearTensors.w_tensors_at_q2("129Xe", 0.)
counts = [54, 75]
@assert isapprox(2π * W.M, counts * counts'; rtol=2e-4)
2π * W.M
```

![Coherent proton response from the nuclear response tutorial](generated/Tutorial_NuclearResponses-3.png)

## Run the suite

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

Inspect the [CEνNS oracles](https://github.com/heerak-banerjee/nuclere.jl/blob/main/test/cevns_reference_tests.jl)
and [WIMP oracles](https://github.com/heerak-banerjee/nuclere.jl/blob/main/test/wimp_reference_tests.jl).
The suite also checks derivatives, signed interference, unavailable channels
and invalid draws. A missing channel must stop configuration. A rejected
WIMP sample must not prevent evaluation of the next physical point.
