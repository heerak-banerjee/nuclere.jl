"""
    types.jl

Abstract type hierarchy for Nuclere.jl refactoring.

Defines three core abstract types:
1. Data — Encapsulates a single data source (nuclear, hadronic, etc.)
2. MatchMaker — Transforms parameters from source to target via rules
3. FormFactor — Complete specification of a physical form factor calculation

All are type-generic for automatic differentiation compatibility.
"""

# ============================================================================
# Data (Abstract)
# ============================================================================

"""
    abstract type Data

Encapsulate a single data source with complete provenance.

Fields (concrete subtypes must implement):
- `params::NamedTuple` — Extracted/computed parameters from this data source
- `errors::NamedTuple` — Uncertainty specifications (per-parameter, can be `nothing`)
- `bib::Vector{String}` — Citation/bibliography information

Design: errors ≠ priors; errors are raw data uncertainties. Priors are built
from errors (or overridden) by user during FormFactor instantiation.
"""
abstract type Data end

"""
    struct Nuclear <: Data

Nuclear response data with parameterization method.

Fields:
- `params::NamedTuple` — Nuclear response parameters
- `errors::NamedTuple` — Uncertainties on those parameters
- `bib::Vector{String}` — Bibliography for this nuclear data
- `method::Symbol` — Parameterization method used (`:param0`, `:param_y`, `:param_2y`)
- `parameterization::MatchMaker` — Converter from raw dataset to response function

Example:
```julia
nuclear_data = Nuclear(
    params = (terms = [0.5, 0.2, ...]),
    errors = (terms = [0.05, 0.02, ...]),
    bib = ["PhysRevD.99.055031"],
    method = :param0,
    parameterization = NuclearResponseParameterization(...)
)
```
"""
struct Nuclear <: Data
    params::NamedTuple
    errors::NamedTuple
    bib::Vector{String}
    method::Symbol
    parameterization::Any  # Will be a MatchMaker instance; Any to avoid circular dep
end

"""
    struct Hadronic <: Data

Hadronic matrix elements data (scalar, axial, quark masses, etc.).

Fields:
- `params::NamedTuple` — Hadronic matrix element parameters
- `errors::NamedTuple` — Uncertainties on those parameters
- `bib::Vector{String}` — Bibliography for this hadronic data

Example:
```julia
hadronic_data = Hadronic(
    params = (mN_p = 0.938, fTp_u = 0.023, ...),
    errors = (mN_p = 0.001, fTp_u = 0.0005, ...),
    bib = ["PhysRevD.99.055031"]
)
```
"""
struct Hadronic <: Data
    params::NamedTuple
    errors::NamedTuple
    bib::Vector{String}
end


# ============================================================================
# MatchMaker (Abstract)
# ============================================================================

"""
    abstract type MatchMaker

Generic parameter transformation (source → target via rules).

Purpose: Decouple parameter transformations (e.g., quark → nucleon couplings,
raw dataset → response function) from form factor calculations.

Fields (concrete subtypes must implement):
- `source::Symbol` — Source parameterization name
- `rules::Function` — Transformation logic: `rules(params, aux_data) -> result`
- `target::Union{Symbol, Nothing}` — Target parameterization name (can be `nothing`)

Design: rules function is type-generic for AD compatibility. Can be composed
with other MatchMakers (output of one feeds another).

Example matching flow:
  quark couplings → WeakChargeMatching → nucleon weak charges
  raw response dataset → NuclearResponseParameterization → response function
"""
abstract type MatchMaker end

"""
    struct NuclearResponseParameterization <: MatchMaker

Parameterization converter for nuclear response functions.

Converts raw nuclear response dataset to response function and coefficients.

Fields:
- `source::Symbol` — `:raw_nuclear_response_dataset`
- `rules::Function` — `_evaluate_param0` or `_evaluate_param_y` or `_evaluate_param_2y`
- `target::Nothing` — This transformation produces a function, not a parameter set
- `method::Symbol` — Which parameterization (`:param0`, `:param_y`, `:param_2y`)

Used by: `Nuclear` data type during response function evaluation.
"""
struct NuclearResponseParameterization <: MatchMaker
    source::Symbol
    rules::Function
    target::Nothing
    method::Symbol
end

"""
    struct WeakChargeMatching <: MatchMaker

Quark-level weak charge matching (CEvNS).

Converts quark-level vector couplings to nucleon-level weak charges.

Fields:
- `source::Symbol` — `:weak_quark_couplings`
- `rules::Function` — Matching rules, type-generic for AD
- `target::Symbol` — `:nucleon_weak_charges`

Standard isospin symmetry:
  Qwp = 2*CVu + CVd
  Qwn = CVu + 2*CVd
"""
struct WeakChargeMatching <: MatchMaker
    source::Symbol
    rules::Function
    target::Symbol
end

"""
    struct AxialMatching <: MatchMaker

Quark-level axial matching (CEvNS).

Converts quark-level axial couplings to nucleon-level axial couplings.

Fields:
- `source::Symbol` — `:axial_quark_couplings`
- `rules::Function` — Matching rules, type-generic for AD
- `target::Symbol` — `:nucleon_axial_couplings`
"""
struct AxialMatching <: MatchMaker
    source::Symbol
    rules::Function
    target::Symbol
end

"""
    struct QuarkToNucleonMatching <: MatchMaker

High-energy WIMP quark coupling to NREFT nucleon coupling matching.

Converts high-energy WIMP couplings (gVqq, gAqq, λ, etc.) to nucleon-level
NREFT coefficients c_i^N per arXiv:1505.03117 conventions.

Fields:
- `source::Symbol` — `:quark_couplings` or `:high_energy_wimp_couplings`
- `rules::Function` — Matching rules (spin-aware), type-generic for AD
- `target::Symbol` — `:nucleon_nreft_couplings`
"""
struct QuarkToNucleonMatching <: MatchMaker
    source::Symbol
    rules::Function
    target::Symbol
end


# ============================================================================
# FormFactor (Abstract)
# ============================================================================

"""
    abstract type FormFactor

Complete specification of a physical form factor calculation.

Purpose: Unify all form factor types under a consistent interface that
supports multi-data composition, user control of parameters/priors, and
full auditability.

Fields (concrete subtypes must implement):
- `data::Vector{Data}` — ALL data sources used (can be multiple!)
- `params::NamedTuple` — MERGED params from all data sources + form factor's own
- `priors::NamedTuple` — MERGED priors (from data.errors + user customization)
- `bibs::Vector{String}` — MERGED, deduplicated, sorted bibliography
- `method::Function` — Calculation: `method(params, data_dict) -> form_factor_value`
- `poi::Union{Vector{Symbol}, Nothing}` — Parameters of interest (filtered view)

Design highlights:
1. All original `data` sources retained → audit trail preserved
2. `params` and `priors` pre-merged during instantiation (safe merging)
3. `poi` is a filtered view, not a deletion (all data accessible)
4. User can override priors for selected params without losing original data

Example flow:
  data_sources = [Nuclear(...), Hadronic(...)]
  Assembly.merge_params(data_sources, form_factor_params)
  Assembly.build_priors(data_sources, form_factor_params, overrides)
  ff = CEvNSFormFactor(data=data_sources, params=merged, priors=merged, ...)
"""
abstract type FormFactor end

"""
    struct CEvNSWeakFormFactor <: FormFactor

Coherent elastic neutrino-nucleus scattering weak form factor.

Calculates weak form factor from nucleon weak charges (Qwp, Qwn)
or quark-level couplings (CVu, CVd) with automatic matching.

Fields:
- `data::Vector{Data}` — Hadronic data sources (and optionally nuclear)
- `params::NamedTuple` — Merged hadronic params + (CVu, CVd) or (Qwp, Qwn)
- `priors::NamedTuple` — Merged priors for all params
- `bibs::Vector{String}` — Merged bibliography
- `method::Function` — Weak form factor calculation
- `poi::Union{Vector{Symbol}, Nothing}` — Params of interest
"""
struct CEvNSWeakFormFactor <: FormFactor
    data::Vector{Data}
    params::NamedTuple
    priors::NamedTuple
    bibs::Vector{String}
    method::Function
    poi::Union{Vector{Symbol}, Nothing}
end

"""
    struct CEvNSAxialFormFactor <: FormFactor

Coherent elastic neutrino-nucleus scattering axial form factor.

Calculates axial form factor from nucleon axial couplings (gAp, gAn)
or quark-level couplings (CAu, CAd, CAs) with automatic matching.

Fields:
- `data::Vector{Data}` — Hadronic data sources (and optionally nuclear)
- `params::NamedTuple` — Merged hadronic params + (gAp, gAn) or (CAu, CAd, CAs)
- `priors::NamedTuple` — Merged priors for all params
- `bibs::Vector{String}` — Merged bibliography
- `method::Function` — Axial form factor calculation
- `poi::Union{Vector{Symbol}, Nothing}` — Params of interest
"""
struct CEvNSAxialFormFactor <: FormFactor
    data::Vector{Data}
    params::NamedTuple
    priors::NamedTuple
    bibs::Vector{String}
    method::Function
    poi::Union{Vector{Symbol}, Nothing}
end

"""
    struct WIMPNREFTResponseMatrix <: FormFactor

WIMP non-relativistic effective field theory response matrix.

Calculates nuclear response matrices W from WIMP couplings at NREFT level.
Supports separate proton/neutron couplings and isospin violation.

Fields:
- `data::Vector{Data}` — Nuclear data (isotope) + optional hadronic data
- `params::NamedTuple` — Merged nuclear/hadronic params + WIMP couplings (c_i^p, c_i^n)
- `priors::NamedTuple` — Merged priors for all params
- `bibs::Vector{String}` — Merged bibliography
- `method::Function` — Response matrix calculation (q² → (params → matrix))
- `poi::Union{Vector{Symbol}, Nothing}` — Params of interest
"""
struct WIMPNREFTResponseMatrix <: FormFactor
    data::Vector{Data}
    params::NamedTuple
    priors::NamedTuple
    bibs::Vector{String}
    method::Function
    poi::Union{Vector{Symbol}, Nothing}
end
