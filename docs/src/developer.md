# Developer Workflow

## Build docs locally

From the repository root:

```julia
using Pkg
Pkg.develop(PackageSpec(path=pwd()))
Pkg.instantiate()
```

Then:

```bash
julia --project=docs docs/make.jl
```

The generated site is written to `docs/build/`.

## Live reload while writing docs

```julia
julia --project=docs -e 'using LiveServer; servedocs()'
```

## Notes

- Documenter.jl provides page navigation, module/function indices, cross references, and source links.
- Literate.jl converts script examples under `examples/` into documentation pages.
