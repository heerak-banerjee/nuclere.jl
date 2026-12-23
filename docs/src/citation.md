# Citation

Credit the **software**, the **numerical inputs** actually used and the
**physics prescription**. A DOI list from a data record is not a claim
that its authors implemented the entire calculation.

```@raw html
<div class="nu-flow">
<div><b>Record · bib</b>Adopted value + supporting studies</div>
<div><b>Model · bibs</b>Unique inputs and attached matching references</div>
<div><b>Publication</b>Export BibTeX + credit methods and software</div>
</div>
```

## Export from each layer

| Object | Citation input |
|:--|:--|
| `Nuclear`, `Hadronic`, `ResponseMetadata`, `DataMetadata` | `[record.bib]`; the first line identifies the adopted source |
| `MatchMaker` | `[m.bib]`; also collect `d.bib` for each element of `m.data` when present |
| `NuclearResponseData`, spin models, CEνNS form factors, W, F and amplitudes | `model.bibs` |
| Dictionary-based `Assembly.build_formfactor` result | `result.bibliography` |
| Evaluated numbers, closures, arrays or plots | keep the parent object; numerical results alone carry no citation metadata |

```@example refs
using Nuclere
d = DataRegistry.get_hadronic_data("axial.quark.u")
r = NuclearResponse.get_nuclear_response("129Xe", "M.plus")
m = AxialChargeSM()
ff = AxialFormFactor.configure("129Xe"; matchmaker=m)
ids = Assembly.merge_bibliographies([d.bib, r.bibs, m.bib, ff.bibs])
println(Bibliography.format_bibliography(ids, :plain))
```

For a WIMP reduction, the rule's `bib` names the reduction paper.
The configured amplitude also collects the underlying hadronic inputs.
To cite a matcher on its own:

```@example refs
uv = WIMPNREFTMatching.configure(terms=:VII_1, params=(mphi=100.,))
sources = Assembly.merge_bibliographies([uv.bib, [d.bib for d in uv.data]])
println(Bibliography.format_bibliography(sources, :markdown))
```

Use the offline [catalog](generated/catalog.md) for full entries. Unknown
keys fail BibTeX export; add a record to your local catalog or cite custom
work separately rather than inventing an identifier.

```@example refs
method_refs = ["10.1103/PhysRevD.102.074018"]
text = Bibliography.format_bibliography(vcat(ff.bibs, method_refs), :bibtex)
write("nuclere-inputs.bib", text)
println(first(split(text, "\n\n")))
```

## Method references

Include the relevant papers even when a rule has no citation string.
Use the DOI strings below with `format_bibliography`; cite the spin-one
preprint separately if using that extension.

| Calculation | Additional references |
|:--|:--|
| CEνNS currents, charges and spin conventions | Hoferichter, Menéndez & Schwenk [10.1103/PhysRevD.102.074018](https://doi.org/10.1103/PhysRevD.102.074018) |
| Xenon coherent and pion fits; binding responses | Hoferichter et al. [10.1103/PhysRevD.94.063505](https://doi.org/10.1103/PhysRevD.94.063505) and [10.1103/PhysRevD.99.055031](https://doi.org/10.1103/PhysRevD.99.055031) as applicable |
| WIMP operator basis and response factorization | Fitzpatrick et al. [10.1088/1475-7516/2013/02/004](https://doi.org/10.1088/1475-7516/2013/02/004); Anand, Fitzpatrick & Haxton [10.1103/PhysRevC.89.065501](https://doi.org/10.1103/PhysRevC.89.065501) |
| Indexed UV matching | Dent et al. [10.1103/PhysRevD.92.063515](https://doi.org/10.1103/PhysRevD.92.063515) |
| Spin-one extensions | Catena, Fridell & Krauss [arXiv:1907.02910](https://arxiv.org/abs/1907.02910) |

## Cite Nuclere.jl

Until an archival DOI is assigned, cite **Heerak Banerjee, Nuclere.jl**,
the version you used and the [repository](https://github.com/heerak-banerjee/nuclere.jl).
For a development checkout, include the exact commit and archive any
modified input tables. This example uses the version loaded for this build.

```@example refs
println("""@misc{Nuclere,
  author = {Banerjee, Heerak},
  title = {{Nuclere.jl}},
  note = {Version $(pkgversion(Nuclere))},
  url = {https://github.com/heerak-banerjee/nuclere.jl}
}""")
```
