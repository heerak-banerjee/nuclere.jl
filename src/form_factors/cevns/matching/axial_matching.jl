"""
    axial_matching.jl

Standard axial coupling matching: quark-level CA couplings -> nucleon-level axial couplings.

The axial coupling of a nucleon combines quark axial couplings with nucleon
parton distributions via:

    gA^p = Sum_q CA^q * Delta_q_p
    gA^n = Sum_q CA^q * Delta_q_n

where Delta_q_p, Delta_q_n are the nucleon axial charge (spin content) of quark flavor q.

This module handles the conversion from quark to nucleon level, separating it from
form factor calculations to allow flexible matching prescriptions and user extensions.

## Usage with existing infrastructure

```julia
# Get the matching config
config = AxialMatching.configure(; block=:SM_Weak)

# Use the response function
result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
# result = (gAp=..., gAn=...)
```

For custom prescriptions with user-provided hadronic inputs:

```julia
hadronic = (Delta_u_p=0.78, Delta_d_p=-0.22, Delta_s_p=-0.1,
            Delta_u_n=-0.22, Delta_d_n=0.78, Delta_s_n=-0.1)
config = AxialMatching.configure_custom(hadronic)
result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
```

## Standard Matching Prescriptions

1. **Isoscalar-Isovector Decomposition** (default):
   Assumes CA^u != CA^d and uses experimental nucleon axial charges

2. **Flavor-Specific**:
   Uses CA^u, CA^d, CA^s separately with Delta_U, Delta_D, Delta_S from nucleon structure

3. **Custom**:
   Users can provide their own hadronic inputs (Delta_Q values)
"""

module AxialMatching

export configure,
       configure_custom,
       axial_couplings,
       axial_couplings_with_errors

"""
    axial_couplings(; CAu, CAd, CAs=0.0, 
                     Delta_u_p, Delta_d_p, Delta_s_p,
                     Delta_u_n, Delta_d_n, Delta_s_n) -> (gAp, gAn)

Compute nucleon axial couplings from quark-level axial couplings and hadronic inputs.

Combines quark couplings with nucleon axial charges (parton distributions) via:

    gA^p = CA^u * Delta_u_p + CA^d * Delta_d_p + CA^s * Delta_s_p
    gA^n = CA^u * Delta_u_n + CA^d * Delta_d_n + CA^s * Delta_s_n

Type-generic implementation preserves automatic differentiation.

# Arguments
- `CAu::Real`: Axial coupling to u-quark
- `CAd::Real`: Axial coupling to d-quark  
- `CAs::Real`: Axial coupling to s-quark (default: 0.0)
- `Delta_u_p::Real`: Proton u-quark axial charge
- `Delta_d_p::Real`: Proton d-quark axial charge
- `Delta_s_p::Real`: Proton s-quark axial charge
- `Delta_u_n::Real`: Neutron u-quark axial charge
- `Delta_d_n::Real`: Neutron d-quark axial charge
- `Delta_s_n::Real`: Neutron s-quark axial charge

# Returns
Tuple of nucleon axial couplings (gAp, gAn)

# Physics Note
The axial charges Delta_q represent the net spin contribution of quark flavor q
to nucleon spin. For proton: Delta_u approx 0.75, Delta_d approx -0.25, Delta_s approx -0.1 (approximate).
Values should come from nucleon structure experiments or lattice QCD.

# Example
```julia
gAp, gAn = axial_couplings(;
    CAu=1.0, CAd=1.0, CAs=0.0,
    Delta_u_p=0.75, Delta_d_p=-0.25, Delta_s_p=-0.1,
    Delta_u_n=-0.25, Delta_d_n=0.75, Delta_s_n=-0.1
)
```
"""
function axial_couplings(;
    CAu::Real, 
    CAd::Real, 
    CAs::Real=0.0,
    Delta_u_p::Real, 
    Delta_d_p::Real, 
    Delta_s_p::Real,
    Delta_u_n::Real, 
    Delta_d_n::Real, 
    Delta_s_n::Real
)
    gAp = CAu*Delta_u_p + CAd*Delta_d_p + CAs*Delta_s_p
    gAn = CAu*Delta_u_n + CAd*Delta_d_n + CAs*Delta_s_n
    return (gAp=gAp, gAn=gAn)
end

"""
    configure(; block::Symbol) -> (params, priors, response)

Configure axial coupling matching for use with existing form factor infrastructure.

Returns a configuration tuple containing:
- `params`: NamedTuple of coupling parameters (CAu, CAd, CAs)
- `priors`: NamedTuple of prior distributions
- `response`: Function converting params to nucleon couplings (gAp, gAn)

The hadronic inputs (Delta_u, Delta_d, Delta_s for proton and neutron) are loaded from
the hadronic data registry and baked into the response function.

# Arguments
- `block::Symbol`: Quark coupling block (e.g., :SM_Weak, :BSM_Weak)

# Returns
Tuple of:
- `params::NamedTuple`: (CAu, CAd, CAs)
- `priors::NamedTuple`: Prior distributions from quark registry
- `response::Function`: params -> (gAp, gAn)
- `hadronic_params::NamedTuple`: (Delta_u_p, Delta_d_p, Delta_s_p, Delta_u_n, Delta_d_n, Delta_s_n) for introspection

# Note
Currently uses placeholder hadronic values. When quark registry integration is
complete, will load actual values from CEvNSQuarkRegistry.fetch().

# Example
```julia
config = configure(; block=:SM_Weak)
result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
# result = (gAp=..., gAn=...)
```
"""
function configure(; block::Symbol)
    # Load hadronic inputs (nucleon axial charges)
    # TODO: When registry integration is complete:
    # axial_data = FormFactorInputs.hadronic_data(:axial_charges)
    
    hadronic_params = (
        Delta_u_p=0.75,
        Delta_d_p=-0.25,
        Delta_s_p=-0.1,
        Delta_u_n=-0.25,
        Delta_d_n=0.75,
        Delta_s_n=-0.1,
    )
    
    # TODO: Load from CEvNSQuarkRegistry once matching layer is integrated
    quark_params = (CAu=1.0, CAd=1.0, CAs=0.0)
    quark_priors = (CAu=nothing, CAd=nothing, CAs=nothing)
    
    function response(params)
        return axial_couplings(;
            CAu=params.CAu,
            CAd=params.CAd,
            CAs=get(params, :CAs, 0.0),
            Delta_u_p=hadronic_params.Delta_u_p,
            Delta_d_p=hadronic_params.Delta_d_p,
            Delta_s_p=hadronic_params.Delta_s_p,
            Delta_u_n=hadronic_params.Delta_u_n,
            Delta_d_n=hadronic_params.Delta_d_n,
            Delta_s_n=hadronic_params.Delta_s_n,
        )
    end
    
    return (
        params = quark_params,
        priors = quark_priors,
        response = response,
        hadronic_params = hadronic_params
    )
end

"""
    configure_custom(; hadronic_params::NamedTuple) -> (params, priors, response)

Configure axial coupling matching with custom hadronic inputs.

Allows users to provide their own Delta_q values for nucleon axial charges,
enabling flexible matching prescriptions without modifying form factor code.

# Arguments
- `hadronic_params::NamedTuple`: Contains Delta_u_p, Delta_d_p, Delta_s_p, 
                                  Delta_u_n, Delta_d_n, Delta_s_n

# Returns
Tuple of:
- `params::NamedTuple`: (CAu, CAd, CAs)
- `priors::NamedTuple`: Prior distributions
- `response::Function`: params -> (gAp, gAn)

# Example
```julia
hadronic = (
    Delta_u_p=0.78, Delta_d_p=-0.22, Delta_s_p=-0.1,
    Delta_u_n=-0.22, Delta_d_n=0.78, Delta_s_n=-0.1
)
config = configure_custom(; hadronic_params=hadronic)
result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
```
"""
function configure_custom(; hadronic_params::NamedTuple)
    quark_params = (CAu=1.0, CAd=1.0, CAs=0.0)
    quark_priors = (CAu=nothing, CAd=nothing, CAs=nothing)
    
    function response(params)
        return axial_couplings(;
            CAu=params.CAu,
            CAd=params.CAd,
            CAs=get(params, :CAs, 0.0),
            Delta_u_p=hadronic_params.Delta_u_p,
            Delta_d_p=hadronic_params.Delta_d_p,
            Delta_s_p=hadronic_params.Delta_s_p,
            Delta_u_n=hadronic_params.Delta_u_n,
            Delta_d_n=hadronic_params.Delta_d_n,
            Delta_s_n=hadronic_params.Delta_s_n,
        )
    end
    
    return (
        params = quark_params,
        priors = quark_priors,
        response = response,
        hadronic_params = hadronic_params
    )
end

"""
    configure_with_errors(; block::Symbol) -> (params_with_errors, priors)

Configure axial coupling matching including uncertainties.

Returns parameters as `(value=..., err=...)` tuples along with priors and
hadronic input uncertainties.

Useful for uncertainty propagation in Bayesian analyses or forward model checks.
"""
function configure_with_errors(; block::Symbol)
    config = configure(; block=block)
    
    function response_with_errors(params)
        return axial_couplings(;
            CAu=params.CAu.value,
            CAd=params.CAd.value,
            CAs=get(params, :CAs, (value=0.0, err=0.0)).value,
            Delta_u_p=config.hadronic_params.Delta_u_p,
            Delta_d_p=config.hadronic_params.Delta_d_p,
            Delta_s_p=config.hadronic_params.Delta_s_p,
            Delta_u_n=config.hadronic_params.Delta_u_n,
            Delta_d_n=config.hadronic_params.Delta_d_n,
            Delta_s_n=config.hadronic_params.Delta_s_n,
        )
    end
    
    return (
        params = (
            CAu=(value=1.0, err=0.1),
            CAd=(value=1.0, err=0.1),
            CAs=(value=0.0, err=0.05)
        ),
        priors = (CAu=nothing, CAd=nothing, CAs=nothing),
        response = response_with_errors,
        hadronic_params = config.hadronic_params
    )
end

end # module AxialMatching
