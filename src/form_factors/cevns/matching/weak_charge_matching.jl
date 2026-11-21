"""
    weak_charge_matching.jl

Standard weak charge matching: quark-level CV couplings -> nucleon-level weak charges.

The weak charge of a nucleon is obtained by combining quark vector couplings
with isospin symmetry:

    Qw^p = Sum_q C_V^q * q_p
    Qw^n = Sum_q C_V^q * q_n

where q_p, q_n are quark vector charge differences in proton/neutron,
typically decomposed into isoscalar and isovector parts.

This module separates the quark-to-nucleon conversion from form factor 
calculation, allowing users to modify the quark registry or add custom 
matching prescriptions without touching form factor code.

## Usage

For use with the existing form factor infrastructure:

```julia
# Get the matching config
config = WeakChargeMatching.configure(; block=:SM_Weak)

# Use the response function
Qwp, Qwn = config.response((CVu=1.0, CVd=1.0))
```

For custom prescriptions, users can call the core functions directly:

```julia
Qwp, Qwn = WeakChargeMatching.weak_charges(CVu=1.0, CVd=1.0)
```
"""

module WeakChargeMatching

export configure, weak_charges

"""
    weak_charges(; CVu, CVd) -> (Qwp, Qwn)

Compute nucleon weak charges from quark-level vector couplings.

Assumes isospin symmetry in the Standard Model:
  - Proton: 2 u-quarks + 1 d-quark -> Qwp = 2*CVu + CVd
  - Neutron: 1 u-quark + 2 d-quarks -> Qwn = CVu + 2*CVd

This is the most basic matching prescription and is type-generic for 
automatic differentiation compatibility.

# Arguments
- `CVu::Real`: Vector coupling to u-quark
- `CVd::Real`: Vector coupling to d-quark

# Returns
- Tuple of nucleon weak charges (Qwp, Qwn)

# Example
```julia
Qwp, Qwn = weak_charges(CVu=1.0, CVd=1.0)
# (Qwp=3.0, Qwn=3.0)
```
"""
function weak_charges(; CVu::Real, CVd::Real)
    Qwp = 2*CVu + CVd
    Qwn = CVu + 2*CVd
    return (Qwp=Qwp, Qwn=Qwn)
end

"""
    configure(; block::Symbol) -> (params, priors, response)

Configure weak charge matching for use with the existing form factor infrastructure.

Returns a configuration tuple containing:
- `params`: NamedTuple of coupling parameters (CVu, CVd)
- `priors`: NamedTuple of prior distributions
- `response`: Function converting params to nucleon charges (Qwp, Qwn)

# Arguments
- `block::Symbol`: Quark coupling block (e.g., :SM_Weak, :BSM_Weak)

# Returns
Tuple of:
- `params::NamedTuple`: (CVu, CVd)
- `priors::NamedTuple`: Prior distributions from quark registry
- `response::Function`: params -> (Qwp, Qwn)

# Note
Currently returns placeholder values. When the quark registry integration is 
complete, this will load actual values via CEvNSQuarkRegistry.fetch().

# Example
```julia
config = configure(; block=:SM_Weak)
result = config.response((CVu=1.0, CVd=1.0))
# result.Qwp = 3.0, result.Qwn = 3.0
```
"""
function configure(; block::Symbol)
    # TODO: Load from CEvNSQuarkRegistry once matching layer is integrated
    # For now, return structure compatible with existing form factors:
    # quark_data = CEvNSQuarkRegistry.fetch(String(block))
    # params = (CVu=quark_data.CVu.nominal, CVd=quark_data.CVd.nominal)
    # priors = (CVu=quark_data.CVu.dist, CVd=quark_data.CVd.dist)
    
    return (
        params = (CVu=1.0, CVd=1.0),
        priors = (CVu=nothing, CVd=nothing),
        response = params -> weak_charges(; CVu=params.CVu, CVd=params.CVd)
    )
end

"""
    configure_with_errors(; block::Symbol) -> (params_with_errors, priors)

Configure weak charge matching including uncertainties from quark couplings.

Returns parameters as `(value=..., err=...)` tuples along with priors.

Useful for uncertainty propagation in Bayesian analyses or forward model checks.
"""
function configure_with_errors(; block::Symbol)
    # TODO: Implement when quark registry structure supports error propagation
    return (
        params = (CVu=(value=1.0, err=0.1), CVd=(value=1.0, err=0.1)),
        priors = (CVu=nothing, CVd=nothing),
        response = params -> weak_charges(; 
            CVu=params.CVu.value, 
            CVd=params.CVd.value
        )
    )
end

end # module WeakChargeMatching
