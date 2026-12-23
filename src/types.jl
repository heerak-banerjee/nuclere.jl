"""
    types.jl

Abstract type hierarchy for Nuclere.jl.

Defines three core abstract types:
1. Data — Encapsulates a single data source (nuclear, hadronic, etc.)
2. MatchMaker — Transforms parameters from source to target via rules
3. FormFactor — Complete specification of a physical form factor calculation

All are type-generic for automatic differentiation compatibility.
"""

# ============================================================================
# MatchMaker (Abstract) — Define first because Data and FormFactor reference it
# ============================================================================

"""
    abstract type MatchMaker

Equation of constraint connecting source parameters to target parameters via physical rules.

MatchMakers represent conservation laws, symmetry constraints, and phenomenological
relationships that connect different parameterizations. They are NOT simple value transformations;
they are physical equations that may map many-to-one or one-to-many.

Fields (concrete subtypes must implement):
- `source::Union{Tuple{Vararg{Symbol}}, Symbol}` — Source parameter(s). Can be:
  - Single Symbol: single source parameter
  - Tuple of Symbols: multiple source parameters
- `target::Union{Tuple{Vararg{Symbol}}, Symbol, Nothing}` — Target parameter(s). Can be:
  - Single Symbol: replaces source(s) with single parameter
  - Tuple of Symbols: replaces source(s) with multiple parameters
  - Nothing: produces a method/function instead of param replacement
- `rules::Function` — Physical constraint equation, type-generic for AD.
  Accepts a NamedTuple of source params and returns a NamedTuple of target params.
  Weak and axial charge rules may also accept `(q2, source)` with scalar q² in fm⁻².
- `params::NamedTuple` — Auxiliary data baked in at construction (e.g., hadronic matrix elements,
  fundamental constants). No live fetching during sampling.
- `errors::NamedTuple` — Uncertainties on auxiliary data
- `bib::String` — Bibliography/provenance

Key insight: source/target may not be equinumeric. Example:
  source = (:sin2theta_W,)
  target = (:CVu, :CVd)
  rules = sw2 -> (CVu = -(1 - 8/3*sw2), CVd = 1 - 4/3*sw2)

This represents the SM constraint that two quark couplings are determined by one weak mixing angle.

Design: Auxiliary data frozen at construction (no live DataRegistry calls during sampling).
Can be composed: output of one MatchMaker can feed into another.
"""
abstract type MatchMaker end


# ============================================================================
# Data (Abstract)
# ============================================================================

"""
    abstract type Data

Encapsulate a single data source with complete provenance.

One Data instance represents ONE data product (one isotope, one hadronic dataset, etc.).

Fields (concrete subtypes must implement):
- `tag::String` — Identifier for this data source (e.g., "133Cs.M.plus")
- `params::NamedTuple` — Extracted/computed parameters from this data source
- `errors::NamedTuple` — Uncertainty specifications (per-parameter, can be `nothing` for missing uncertainties)
- `bib::String` — Citation/bibliography in BibTeX or similar format

Design: errors ≠ priors; errors are raw data uncertainties. Priors are built
from errors (or overridden) by user during FormFactor instantiation.
"""
abstract type Data end

"""
    struct Nuclear <: Data

Nuclear response data for a single isotope.

Fields:
- `params::NamedTuple` — Nuclear response parameters (auto-generated names for unnamed terms)
- `errors::NamedTuple` — Uncertainties on those parameters (entries are `nothing` if not available)
- `bib::String` — Bibliography for this nuclear data (BibTeX entry)
- `parameterization::MatchMaker` — Parameterization metadata (method and rules for converting raw data to response)

Design: This Data instance holds raw parameters and provenance. Converting to an evaluable
method is done downstream in NuclearResponse module (not here). NuclearResponse will bake
the data values into a method closure for use during sampling.

Example:
```julia
nuclear_data = Nuclear(
    params = (term_1 = 0.5, term_2 = 0.2, ...),
    errors = (term_1 = 0.05, term_2 = 0.02, ...),
    bib = "@article{...}",
    parameterization = NuclearResponseParameterization(method=:param0, ...)
)
```
"""
struct Nuclear <: Data
    tag::String
    params::NamedTuple
    errors::NamedTuple
    bib::String
    parameterization::MatchMaker
end

"""
    struct Hadronic <: Data

Hadronic matrix elements data (single entry: scalar, axial, quark mass, etc.).

One Hadronic instance represents ONE hadronic parameter (e.g., one nucleon mass,
one scalar coupling constant, one axial coupling).

Fields:
- `tag::String` — Identifier for this hadronic element (e.g., "g_A^(u,p)")
- `params::NamedTuple` — Hadronic matrix element (single entry, e.g., (mN = 0.938))
- `errors::NamedTuple` — Uncertainty (single entry, e.g., (mN = 0.001) or (mN = nothing))
- `bib::String` — Bibliography for this hadronic data (BibTeX entry)

Example:
```julia
hadronic_data = Hadronic(
    tag = "g_A^(u,p)",
    params = (mN_p = 0.938,),
    errors = (mN_p = 0.001,),
    bib = "@article{...}"
)
```
"""
struct Hadronic <: Data
    tag::String
    params::NamedTuple
    errors::NamedTuple
    bib::String
end
# ============================================================================
# MatchMaker Concrete Types
# ============================================================================

"""
    struct NuclearResponseParameterization <: MatchMaker

Parameterization of nuclear response (terms → evaluable method).

Target is `nothing` because output is a method/function, not parameter replacement.

Fields:
- `source::Union{Tuple{Vararg{Symbol}}, Symbol}` — Source response term(s)
- `rules::Function` — Parameterization rules
- `target::Nothing` — Not a parameter replacement
- `params::NamedTuple` — Parameterization metadata and constants
- `errors::NamedTuple` — Uncertainties
- `bib::String` — Bibliography
"""
struct NuclearResponseParameterization <: MatchMaker
    source::Union{Tuple{Vararg{Symbol}}, Symbol}
    rules::Function
    target::Nothing
    params::NamedTuple
    errors::NamedTuple
    bib::String
end

"""
    struct WeakChargeMatching <: MatchMaker

Equation of constraint for weak charges (CEvNS).

**Standard Model:**
  source: (:sin2theta_W,) — single SM weak mixing angle
  target: (:Qwp, :Qwn) — nucleon weak charges

  C_V^u = -(1 - 8/3 sin²θ_W)
  C_V^d = (1 - 4/3 sin²θ_W)

  Then these feed into nucleon weak charges:
  Qwp = 2*C_V^u + C_V^d
  Qwn = C_V^u + 2*C_V^d

**Alternative (direct C's to nucleon charges):**
  source: (:CVu, :CVd) — quark vector couplings directly
  target: (:Qwp, :Qwn) — nucleon weak charges

Fields:
- `source::Union{Tuple{Vararg{Symbol}}, Symbol}` — Source param(s)
- `rules::Function` — Constraint equation
- `target::Union{Tuple{Vararg{Symbol}}, Symbol}` — Target param(s)
- `params::NamedTuple` — Nominal source values
- `errors::NamedTuple` — Uncertainties
- `bib::String` — Bibliography for matching prescription
"""
struct WeakChargeMatching <: MatchMaker
    source::Union{Tuple{Vararg{Symbol}}, Symbol}
    rules::Function
    target::Union{Tuple{Vararg{Symbol}}, Symbol}
    params::NamedTuple
    errors::NamedTuple
    bib::String
end

"""
    struct AxialMatching <: MatchMaker

Equation of constraint for axial charges (CEvNS).

**Standard Model (direct C_A's replaced by hadronic matrix elements):**
  source: (:Delta_u_p, :Delta_d_p, :Delta_s_p) with C_A^u = -C_A^d = -C_A^s = 1
  target: (:gA_p, :gA_n) — nucleon axial charges

  Parameterized by hadronic inputs g_A^(q,N):
  g_A^p = g_A^(u,p) - g_A^(d,p) - g_A^(s,p)
  g_A^n = g_A^(u,n) - g_A^(d,n) - g_A^(s,n)

**Alternative (C_A's passed through):**
  source: (:CAu, :CAd, :CAs) — quark axial couplings
  target: (:gA_p, :gA_n) — nucleon axial charges

  g_A^p = C_A^u * g_A^(u,p) + C_A^d * g_A^(d,p) + C_A^s * g_A^(s,p)
  g_A^n = C_A^u * g_A^(u,n) + C_A^d * g_A^(d,n) + C_A^s * g_A^(s,n)

Fields:
- `source::Union{Tuple{Vararg{Symbol}}, Symbol}` — Source param(s)
- `rules::Function` — Constraint equation
- `target::Union{Tuple{Vararg{Symbol}}, Symbol}` — Target param(s)
- `params::NamedTuple` — Hadronic matrix elements (g_A^(q,N), etc.)
- `errors::NamedTuple` — Uncertainties on hadronic data
- `bib::String` — Bibliography
"""
struct AxialMatching <: MatchMaker
    source::Union{Tuple{Vararg{Symbol}}, Symbol}
    rules::Function
    target::Union{Tuple{Vararg{Symbol}}, Symbol}
    params::NamedTuple
    errors::NamedTuple
    bib::String
end

"""Matching prescription retaining its original hadronic inputs."""
struct HadronicMatching{Channel} <: MatchMaker
    source::Tuple{Vararg{Symbol}}
    rules::Function
    target::Tuple{Vararg{Symbol}}
    params::NamedTuple
    errors::NamedTuple
    bib::String
    data::Vector{Data}
end

const ScalarMatching = HadronicMatching{:scalar}
const TensorMatching = HadronicMatching{:tensor}

"""
    struct QuarkToNucleonMatching <: MatchMaker

High-energy WIMP quark coupling to NREFT nucleon coupling matching.

Converts high-energy WIMP couplings to nucleon-level NREFT coefficients.

Fields:
- `source::Union{Tuple{Vararg{Symbol}}, Symbol}` — High-energy quark couplings
- `rules::Function` — Matching equation
- `target::Union{Tuple{Vararg{Symbol}}, Symbol}` — Nucleon NREFT coefficients
- `params::NamedTuple` — Matching coefficients, masses, hadronic inputs
- `errors::NamedTuple` — Uncertainties
- `bib::String` — Bibliography (reference for matching)
"""
struct QuarkToNucleonMatching <: MatchMaker
    source::Union{Tuple{Vararg{Symbol}}, Symbol}
    rules::Function
    target::Union{Tuple{Vararg{Symbol}}, Symbol}
    params::NamedTuple
    errors::NamedTuple
    bib::String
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
- `method::Function` — Calculation method: `(q²) -> (poi) -> form_factor_value`
  Takes momentum transfer squared, then parameters of interest, returns scalar result.
  Internally closes over params, errors, and other data via closure.
- `poi::Union{Vector{Symbol}, Nothing}` — Parameters of interest (filtered view)

Design highlights:
1. All original `data` sources retained → audit trail preserved
2. `params` and `priors` pre-merged during instantiation (safe merging)
3. `poi` is a filtered view, not a deletion (all data accessible)
4. User can override priors for selected params without losing original data
5. `method` is a curried function: call with momentum first, then with param values

Example flow:
  data_sources = [Nuclear(...), Hadronic(...)]
  Assembly.merge_params(data_sources, form_factor_params)
  Assembly.build_priors(data_sources, form_factor_params, overrides)
  ff = CEvNSFormFactor(data=data_sources, params=merged, priors=merged, ...)

  # Usage: ff.method(q_squared)(param_values) or ff.method(q_squared)(; name=value, ...)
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

Calculates axial form factor from nucleon axial couplings (gA_p, gA_n)
or quark-level couplings (CAu, CAd, CAs) with automatic matching.

Fields:
- `data::Vector{Data}` — Hadronic data sources (and optionally nuclear)
- `params::NamedTuple` — Transverse spin parameters and nucleon charges or matching sources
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

"""Nuclear form factor evaluated as `method(q2)(poi)`."""
struct CoherentFormFactor{Channel} <: FormFactor
    data::Vector{Data}
    params::NamedTuple
    priors::NamedTuple
    bibs::Vector{String}
    method::Function
    poi::Vector{Symbol}
end

const CEvNSChargeFormFactor = CoherentFormFactor{:charge}
const CEvNSScalarFormFactor = CoherentFormFactor{:scalar}
const CEvNSTensorFormFactor = CoherentFormFactor{:tensor}

"""
    struct WIMPNREFTResponseMatrix <: FormFactor

WIMP non-relativistic effective field theory response matrix.

Nuclear tensors and operator-pair matrices are independent of the Wilson
coefficients. Only the separately configured contraction takes couplings.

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
