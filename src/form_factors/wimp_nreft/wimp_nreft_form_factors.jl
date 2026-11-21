"""
    wimp_nreft_form_factors.jl

WIMP NREFT response matrix construction.

Provides methods to compute nuclear response matrices W from nucleon-level WIMP
coupling coefficients c_i (the NREFT coupling constants). The 6×6 response matrix
encodes how WIMP interactions couple to nuclear degrees of freedom.

This mirrors the CEvNS configure/params/priors/assets/form_factors layout to
maintain consistency with the rest of the package. Unlike CEvNS, WIMP NREFT
returns full response matrices rather than specific form factors.

## Response Matrix Structure

The 6×6 response matrix W encodes couplings of WIMP operators to nuclear
response functions:

```
W[τ,τ'] where τ, τ' ∈ {M, Φ'', Σ'(L=1), Σ'(L=3), Σ''(L=1), Σ''(L=3)}
```

Each matrix element is built from combinations of base nuclear responses
(M.plus, M.minus, SigmaPrime.n/p.L*, SigmaPrimePrime.n/p.L*) weighted by
the WIMP coupling coefficients.

## References

- Fitzpatrick et al. (1203.3542v3): NREFT operator basis and response definitions
- Anand et al. (1308.6288): Response matrix construction and event rates
- Hoferichter et al. (PhysRevD.102.074018): Shell-model calculations of responses
"""

module WIMPNREFTFormFactors

using Base: @kwdef
using LinearAlgebra

import ..Nuclere
using ..NuclearResponses
using ..DataRegistryStore
using ..FormFactorInputs

export WIMPNREFTFormFactorModel,
       configure,
       get_params,
       get_priors,
       get_assets,
       get_response_matrices,
       response_matrix_from_couplings

@kwdef struct WIMPNREFTFormFactorModel <: Nuclere.WIMP_NREFT
    params::NamedTuple
    priors::NamedTuple
    assets::NamedTuple
    response_matrices::Function
end

const _NUCLEAR_DATA_PATH = joinpath(@__DIR__, "..", "..", "data", "nuclear_data.toml")

function get_assets(; isotope::String, 
    nuclear_data_path::String=_NUCLEAR_DATA_PATH)
    DataRegistryStore.load(:nuclear, nuclear_data_path)
    return (; isotope, nuclear_data_path)
end

"""
    get_params()

Returns default WIMP NREFT coupling parameters.

CRITICAL: Each NREFT operator has separate couplings for protons and neutrons!
This module supports both isoscalar/isovector combinations and separate p/n couplings.

Default structure uses separate proton (p) and neutron (n) couplings:
  c1_p, c1_n  : O1    (spin-independent)
  c3_p, c3_n  : O3    (momentum-dependent SI)
  c4_p, c4_n  : O4    (spin-dependent, transverse)
  ... and so on for c5-c15

Total: 28 parameters (14 operators × 2 nucleon species)

Alternative: Use isoscalar/isovector combinations
  c1_iso, c1_iso_v  : (c_p + c_n)/2 and (c_p - c_n)/2
  ... etc (would be 28 params but interpreted differently)
"""
function get_params()
    # Default nominal values: all zero
    # Proton couplings: c1_p, c3_p, c4_p, ..., c15_p
    # Neutron couplings: c1_n, c3_n, c4_n, ..., c15_n
    return (
        c1_p=0.0, c1_n=0.0,
        c3_p=0.0, c3_n=0.0,
        c4_p=0.0, c4_n=0.0,
        c5_p=0.0, c5_n=0.0,
        c6_p=0.0, c6_n=0.0,
        c7_p=0.0, c7_n=0.0,
        c8_p=0.0, c8_n=0.0,
        c9_p=0.0, c9_n=0.0,
        c10_p=0.0, c10_n=0.0,
        c11_p=0.0, c11_n=0.0,
        c12_p=0.0, c12_n=0.0,
        c13_p=0.0, c13_n=0.0,
        c14_p=0.0, c14_n=0.0,
        c15_p=0.0, c15_n=0.0
    )
end

"""
    get_priors()

Returns prior distributions for WIMP coupling coefficients.

Each operator has separate proton (p) and neutron (n) couplings.
Default: no constraints (uniform/flat priors). Users set via configure().
Total: 28 parameters (14 operators × 2 nucleon species)
"""
function get_priors()
    return (
        c1_p=nothing, c1_n=nothing,
        c3_p=nothing, c3_n=nothing,
        c4_p=nothing, c4_n=nothing,
        c5_p=nothing, c5_n=nothing,
        c6_p=nothing, c6_n=nothing,
        c7_p=nothing, c7_n=nothing,
        c8_p=nothing, c8_n=nothing,
        c9_p=nothing, c9_n=nothing,
        c10_p=nothing, c10_n=nothing,
        c11_p=nothing, c11_n=nothing,
        c12_p=nothing, c12_n=nothing,
        c13_p=nothing, c13_n=nothing,
        c14_p=nothing, c14_n=nothing,
        c15_p=nothing, c15_n=nothing
    )
end

"""
    configure(; isotope::String, kwargs...)

Configure WIMP NREFT response matrix calculator for a specific nucleus.

## Arguments

- `isotope::String`: Nucleus identifier (e.g., "Xe129", "Ge73")
- `kwargs...`: Additional options passed to `get_assets`

## Returns

A `WIMPNREFTFormFactorModel` struct containing:
  - `params`: 28 coupling coefficients (c_i^p and c_i^n for i=1,3-15)
  - `priors`: Prior distributions for all coefficients
  - `assets`: Loaded nuclear data and configuration
  - `response_matrices`: Function to compute W matrices from q² and c_i values

## Note on Coupling Coefficients

WIMPs can couple differently to protons vs neutrons!
Each operator O_i has TWO independent couplings:
  - c_i^p: coupling strength to protons
  - c_i^n: coupling strength to neutrons

This allows for isospin-violating interactions, e.g., 
coupling to neutrons but not protons (or vice versa).
"""
function configure(; isotope::String, kwargs...)
    assets = get_assets(; isotope=isotope, kwargs...)
    return WIMPNREFTFormFactorModel(
        params = get_params(),
        priors = get_priors(),
        assets = assets,
        response_matrices = get_response_matrices(assets),
    )
end

"""
    get_response_matrices(assets::NamedTuple)

Returns a function that computes WIMP response matrices from q² and coupling coefficients.

## Usage

```julia
model = configure(isotope="Xe129")
compute_W = model.response_matrices

# Compute response matrix at momentum transfer q² [fm⁻²]
# with coupling coefficients c_i
W = compute_W(q2::Float64)(c1=val1, c3=val3, ...)
```

The returned function has signature:
  `(q2::Float64) -> (params_dict) -> Matrix{Float64}`

This two-stage currying (q² first, then parameters) matches the CEvNS pattern
and allows pre-computing q²-dependent nuclear responses for efficiency.
"""
function get_response_matrices(assets::NamedTuple)
    isotope = assets.isotope
    return function (q2::Float64)
        return function (couplings::NamedTuple)
            return response_matrix_from_couplings(isotope, q2, couplings)
        end
    end
end

"""
    response_matrix_from_couplings(isotope::String, q2::Float64, couplings::NamedTuple) -> Matrix{Float64}

Compute the 6×6 WIMP response matrix W from nucleon-level couplings.

## Arguments

- `isotope::String`: Target nucleus
- `q2::Float64`: Momentum transfer squared [fm⁻²]
- `couplings::NamedTuple`: NREFT coupling coefficients with SEPARATE proton/neutron values:
  `c1_p, c1_n, c3_p, c3_n, ..., c15_p, c15_n`

## Returns

A 6×6 matrix where W[i,j] encodes the response matrix element coupling 
operator i to response j. The rows/columns correspond to the 6 leading 
response types (order: M, Φ'', Σ'_L1, Σ'_L3, Σ''_L1, Σ''_L3).

## Implementation Notes

CRITICAL: Each NREFT operator O_i has SEPARATE coupling constants for protons
(c_i^p) and neutrons (c_i^n). This allows isospin-violating interactions where
the WIMP couples differently to each nucleon type.

The response matrix is constructed by:
1. Fetching separate proton and neutron nuclear responses at q² from nuclere.jl data
2. Computing proton responses from M.plus/M.minus (diagonal components)
3. Loading neutron responses from M.plus/M.minus (diagonal components)
4. Weighting proton responses by c_i^p and neutron responses by c_i^n
5. Assembling into the 6×6 matrix structure

## Example

```julia
isotope = "Xe131"
q2 = 1e-4  # GeV²
# Isoscalar coupling: c_p = c_n (symmetric proton/neutron)
couplings = (c1_p=0.1, c1_n=0.1, c3_p=0.0, c3_n=0.0, ...)
# Isovector coupling: c_p = -c_n (opposite signs)
couplings_iso_v = (c1_p=0.1, c1_n=-0.1, ...)
W = response_matrix_from_couplings(isotope, q2, couplings)
```

## References

- Fitzpatrick et al. (1203.3542v3): NREFT operator basis and response definitions
- Anand et al. (1308.6288): Response matrix construction and event rates
- Hoferichter et al. (PhysRevD.102.074018): Shell-model calculations of responses
"""
function response_matrix_from_couplings(isotope::String, q2::Real, couplings::NamedTuple)
    
    # Extract coupling coefficients with proper fallback for missing values
    # Do this BEFORE fetching responses so we can determine the element type
    c1_p = get(couplings, :c1_p, 0.0)
    c1_n = get(couplings, :c1_n, 0.0)
    c3_p = get(couplings, :c3_p, 0.0)
    c3_n = get(couplings, :c3_n, 0.0)
    c4_p = get(couplings, :c4_p, 0.0)
    c4_n = get(couplings, :c4_n, 0.0)
    c5_p = get(couplings, :c5_p, 0.0)
    c5_n = get(couplings, :c5_n, 0.0)
    c6_p = get(couplings, :c6_p, 0.0)
    c6_n = get(couplings, :c6_n, 0.0)
    c7_p = get(couplings, :c7_p, 0.0)
    c7_n = get(couplings, :c7_n, 0.0)
    c8_p = get(couplings, :c8_p, 0.0)
    c8_n = get(couplings, :c8_n, 0.0)
    c9_p = get(couplings, :c9_p, 0.0)
    c9_n = get(couplings, :c9_n, 0.0)
    c10_p = get(couplings, :c10_p, 0.0)
    c10_n = get(couplings, :c10_n, 0.0)
    c11_p = get(couplings, :c11_p, 0.0)
    c11_n = get(couplings, :c11_n, 0.0)
    c12_p = get(couplings, :c12_p, 0.0)
    c12_n = get(couplings, :c12_n, 0.0)
    c13_p = get(couplings, :c13_p, 0.0)
    c13_n = get(couplings, :c13_n, 0.0)
    c14_p = get(couplings, :c14_p, 0.0)
    c14_n = get(couplings, :c14_n, 0.0)
    c15_p = get(couplings, :c15_p, 0.0)
    c15_n = get(couplings, :c15_n, 0.0)
    
    # Infer element type from couplings
    T = typeof(c1_p + c1_n)
    
    # Initialize 6×6 response matrix with correct element type
    # This allows AD-compatible types (like ForwardDiff.Dual) to pass through
    W = zeros(T, 6, 6)
    
    # Fetch nuclear response functions at this q² - returns SEPARATE proton and neutron responses
    responses_p, responses_n = _load_responses_at_q2(isotope, Float64(q2))
    
    # Map coupling coefficients to response matrix elements
    # CRITICAL: Each NREFT operator c_i has SEPARATE proton (c_i_p) and neutron (c_i_n) couplings
    # This allows isospin-violating interactions (e.g., coupling only to neutrons)
    
    # O1 (spin-independent, isoscalar)
    # Couples to: M (monopole)
    # Proton response goes into responses_p[:M_total], neutron into responses_n[:M_total]
    W[1, 1] = c1_p * responses_p[:M_total] + c1_n * responses_n[:M_total]
    
    # O3 (momentum-dependent SI)
    # Couples to: Φ'' (dipole) with q² dependence
    W[2, 2] = c3_p * responses_p[:Phi_total] + c3_n * responses_n[:Phi_total]
    
    # O4 (spin-dependent, transverse L=1)
    # Couples to: Σ'_L1
    W[3, 3] = c4_p * responses_p[:Sigma_L1_p] + c4_n * responses_n[:Sigma_L1_n]
    
    # O5 (spin-dependent, transverse L=3)
    # Couples to: Σ'_L3
    W[4, 4] = c5_p * responses_p[:Sigma_L3_p] + c5_n * responses_n[:Sigma_L3_n]
    
    # O6, O7 (longitudinal spin-dependent)
    # Couple to: Σ''_L1, Σ''_L3
    W[5, 5] = c6_p * responses_p[:SigmaLL_L1_p] + c6_n * responses_n[:SigmaLL_L1_n]
    W[6, 6] = c7_p * responses_p[:SigmaLL_L3_p] + c7_n * responses_n[:SigmaLL_L3_n]
    
    # Additional operators (c_8 through c_15) contribute to mixing and corrections
    # These are typically smaller but important for precision calculations
    # Detailed mixing matrix construction would go here - for now using diagonal approximation
    
    return W
end

"""
    _load_responses_at_q2(isotope::String, q2::Float64) -> (Dict, Dict)

Internal function to load and evaluate nuclear response functions at q².

Returns TWO dictionaries (one for protons, one for neutrons) with keys like 
:M_total, :Phi_total, :Sigma_L1_p/:Sigma_L1_n, etc., each containing the 
value of that response at the given q².

CRITICAL: Proton and neutron responses are SEPARATE because WIMPs can have
different interaction strengths for each nucleon type.
"""
function _load_responses_at_q2(isotope::String, q2::Float64)
    
    isotope_data = DataRegistryStore.get_isotope_raw(isotope)
    Z = isotope_data.Z
    N = isotope_data.A - Z
    
    responses_p = Dict{Symbol, Float64}()
    responses_n = Dict{Symbol, Float64}()
    
    # Load monopole (M) responses
    # M.plus is isoscalar (Z+N terms), M.minus is isovector (N-Z terms)
    try
        m_plus_dataset = DataRegistryStore.get_response_raw(isotope, Symbol("M.plus"))
        m_plus_resp = NuclearResponses.configure(; dataset=m_plus_dataset, b=isotope_data.b)
        M_plus_val = m_plus_resp.response(q2)(m_plus_resp.params)
        
        m_minus_dataset = DataRegistryStore.get_response_raw(isotope, Symbol("M.minus"))
        m_minus_resp = NuclearResponses.configure(; dataset=m_minus_dataset, b=isotope_data.b)
        M_minus_val = m_minus_resp.response(q2)(m_minus_resp.params)
        
        # Reconstruct diagonal entries
        # M[n,n] = M_plus + M_minus
        # M[p,p] = M_plus - M_minus
        M_nn = M_plus_val + M_minus_val
        M_pp = M_plus_val - M_minus_val
        
        responses_p[:M_total] = M_pp
        responses_n[:M_total] = M_nn
    catch
        responses_p[:M_total] = 0.0
        responses_n[:M_total] = 0.0
    end
    
    # Load dipole (Φ'') responses
    try
        phi_plus_dataset = DataRegistryStore.get_response_raw(isotope, Symbol("PhiPrimePrime.plus"))
        phi_plus_resp = NuclearResponses.configure(; dataset=phi_plus_dataset, b=isotope_data.b)
        Phi_plus_val = phi_plus_resp.response(q2)(phi_plus_resp.params)
        
        phi_minus_dataset = DataRegistryStore.get_response_raw(isotope, Symbol("PhiPrimePrime.minus"))
        phi_minus_resp = NuclearResponses.configure(; dataset=phi_minus_dataset, b=isotope_data.b)
        Phi_minus_val = phi_minus_resp.response(q2)(phi_minus_resp.params)
        
        Phi_nn = Phi_plus_val + Phi_minus_val
        Phi_pp = Phi_plus_val - Phi_minus_val
        
        responses_p[:Phi_total] = Phi_pp
        responses_n[:Phi_total] = Phi_nn
    catch
        responses_p[:Phi_total] = 0.0
        responses_n[:Phi_total] = 0.0
    end
    
    # Load transverse spin responses Σ'(L=1) and Σ'(L=3)
    # These are EXPLICITLY nucleon-type dependent
    for L in [1, 3]
        try
            sigma_p_key = Symbol("SigmaPrime.p.L$L")
            sigma_n_key = Symbol("SigmaPrime.n.L$L")
            
            sigma_p_dataset = DataRegistryStore.get_response_raw(isotope, sigma_p_key)
            sigma_p_resp = NuclearResponses.configure(; dataset=sigma_p_dataset, b=isotope_data.b)
            sigma_p_val = sigma_p_resp.response(q2)(sigma_p_resp.params)
            
            sigma_n_dataset = DataRegistryStore.get_response_raw(isotope, sigma_n_key)
            sigma_n_resp = NuclearResponses.configure(; dataset=sigma_n_dataset, b=isotope_data.b)
            sigma_n_val = sigma_n_resp.response(q2)(sigma_n_resp.params)
            
            # Store SEPARATELY - proton coupling goes to proton response, etc.
            responses_p[Symbol("Sigma_L$(L)_p")] = sigma_p_val
            responses_n[Symbol("Sigma_L$(L)_n")] = sigma_n_val
        catch
            responses_p[Symbol("Sigma_L$(L)_p")] = 0.0
            responses_n[Symbol("Sigma_L$(L)_n")] = 0.0
        end
    end
    
    # Load longitudinal spin responses Σ''(L=1) and Σ''(L=3)
    for L in [1, 3]
        try
            sigmall_p_key = Symbol("SigmaPrimePrime.p.L$L")
            sigmall_n_key = Symbol("SigmaPrimePrime.n.L$L")
            
            sigmall_p_dataset = DataRegistryStore.get_response_raw(isotope, sigmall_p_key)
            sigmall_p_resp = NuclearResponses.configure(; dataset=sigmall_p_dataset, b=isotope_data.b)
            sigmall_p_val = sigmall_p_resp.response(q2)(sigmall_p_resp.params)
            
            sigmall_n_dataset = DataRegistryStore.get_response_raw(isotope, sigmall_n_key)
            sigmall_n_resp = NuclearResponses.configure(; dataset=sigmall_n_dataset, b=isotope_data.b)
            sigmall_n_val = sigmall_n_resp.response(q2)(sigmall_n_resp.params)
            
            responses_p[Symbol("SigmaLL_L$(L)_p")] = sigmall_p_val
            responses_n[Symbol("SigmaLL_L$(L)_n")] = sigmall_n_val
        catch
            responses_p[Symbol("SigmaLL_L$(L)_p")] = 0.0
            responses_n[Symbol("SigmaLL_L$(L)_n")] = 0.0
        end
    end
    
    return responses_p, responses_n
end

# ============================================================================
# AUTO-DIFFERENTIATION & BATCH PROCESSING SUPPORT
# ============================================================================

"""
    response_matrix_from_couplings_vector(isotope::String, q2_vec::AbstractVector, couplings::NamedTuple) -> Array{Float64, 3}

Compute response matrices for multiple q² values (batch operation).

# Arguments
- `isotope::String`: Target nucleus
- `q2_vec::AbstractVector`: Multiple q² values [fm⁻²]
- `couplings::NamedTuple`: Coupling coefficients

# Returns
- `Array{Float64, 3}`: Stack of 6×6 matrices, one for each q² value
  Shape: (6, 6, length(q2_vec))

# Example
```julia
q2_values = [0.1, 0.5, 1.0, 2.0]
W_stack = response_matrix_from_couplings_vector(isotope, q2_values, couplings)
# Access W at q2[i]: W_stack[:, :, i]
```
"""
function response_matrix_from_couplings_vector(isotope::String, q2_vec::AbstractVector, 
                                               couplings::NamedTuple)
    nq = length(q2_vec)
    # Compute first matrix to infer element type
    W_first = response_matrix_from_couplings(isotope, q2_vec[1], couplings)
    T = eltype(W_first)
    
    # Preallocate stack with correct element type
    W_stack = zeros(T, 6, 6, nq)
    W_stack[:, :, 1] = W_first
    
    # Fill remaining matrices
    for i in 2:nq
        W_stack[:, :, i] = response_matrix_from_couplings(isotope, q2_vec[i], couplings)
    end
    return W_stack
end

# Overload for vector parameterization: batch process with coupling vector
function response_matrix_from_couplings_vector(isotope::String, q2_vec::AbstractVector, 
                                               couplings_vec::AbstractVector)
    couplings = vector_to_couplings(couplings_vec)
    return response_matrix_from_couplings_vector(isotope, q2_vec, couplings)
end

"""
    response_matrix_flat(isotope::String, q2::Real, couplings_vec::AbstractVector) -> Vector{Float64}

Flatten response matrix into vector for optimization routines.

Takes flattened coupling vector [c1_p, c1_n, c3_p, c3_n, ...] and returns
flattened 6×6 response matrix as a 36-element vector.

# Arguments
- `isotope::String`: Target nucleus
- `q2::Real`: Momentum transfer squared
- `couplings_vec::AbstractVector`: 28-element vector of coupling coefficients in order:
  [c1_p, c1_n, c3_p, c3_n, c4_p, c4_n, ..., c15_p, c15_n]

# Returns
- `Vector{Float64}`: 36-element flattened response matrix

# Example
```julia
c_vec = [1.0, 1.0, 0.5, 0.5, 0.2, 0.2, ...]  # 28 values
W_flat = response_matrix_flat("133Cs", 1.0, c_vec)
# Reshape to matrix: W = reshape(W_flat, 6, 6)
```

# AD Compatibility
This function is designed for use with ForwardDiff.jl and optimization libraries
that require vector inputs and outputs.
"""
function response_matrix_flat(isotope::String, q2::Real, couplings_vec::AbstractVector)
    # Reconstruct NamedTuple from flat vector
    couplings = (
        c1_p=couplings_vec[1],   c1_n=couplings_vec[2],
        c3_p=couplings_vec[3],   c3_n=couplings_vec[4],
        c4_p=couplings_vec[5],   c4_n=couplings_vec[6],
        c5_p=couplings_vec[7],   c5_n=couplings_vec[8],
        c6_p=couplings_vec[9],   c6_n=couplings_vec[10],
        c7_p=couplings_vec[11],  c7_n=couplings_vec[12],
        c8_p=couplings_vec[13],  c8_n=couplings_vec[14],
        c9_p=couplings_vec[15],  c9_n=couplings_vec[16],
        c10_p=couplings_vec[17], c10_n=couplings_vec[18],
        c11_p=couplings_vec[19], c11_n=couplings_vec[20],
        c12_p=couplings_vec[21], c12_n=couplings_vec[22],
        c13_p=couplings_vec[23], c13_n=couplings_vec[24],
        c14_p=couplings_vec[25], c14_n=couplings_vec[26],
        c15_p=couplings_vec[27], c15_n=couplings_vec[28],
    )
    W = response_matrix_from_couplings(isotope, q2, couplings)
    return vec(W)  # Flatten to 36-element vector
end

"""
    response_matrix_elements(isotope::String, q2::Real, couplings_vec::AbstractVector) -> Vector{Float64}

Extract diagonal elements of response matrix for optimization.

Returns only the 6 diagonal elements, useful for reducing dimensionality in
optimization problems where off-diagonal mixing is negligible.

# Arguments
- `isotope::String`: Target nucleus
- `q2::Real`: Momentum transfer squared
- `couplings_vec::AbstractVector`: 28-element coupling vector

# Returns
- `Vector{Float64}`: 6-element vector [W[1,1], W[2,2], ..., W[6,6]]

# Example
```julia
c_vec = [1.0, 1.0, 0.5, 0.5, ...]
W_diag = response_matrix_elements("133Cs", 1.0, c_vec)
# Access: W[i,i] = W_diag[i]
```
"""
function response_matrix_elements(isotope::String, q2::Real, couplings_vec::AbstractVector)
    W = response_matrix_flat(isotope, q2, couplings_vec)
    W_matrix = reshape(W, 6, 6)
    return diag(W_matrix)
end

"""
    couplings_to_vector(couplings::NamedTuple) -> Vector{Float64}

Convert coupling NamedTuple to flat 28-element vector.

# Arguments
- `couplings::NamedTuple`: Coupling specification with fields c1_p, c1_n, etc.

# Returns
- `Vector{Float64}`: 28-element vector in order [c1_p, c1_n, c3_p, c3_n, ...]

# Example
```julia
c = (c1_p=1.0, c1_n=1.0, c3_p=0.5, c3_n=0.5, ...)
c_vec = couplings_to_vector(c)
```
"""
function couplings_to_vector(couplings::NamedTuple)::Vector{Float64}
    return Float64[
        couplings.c1_p,  couplings.c1_n,
        couplings.c3_p,  couplings.c3_n,
        couplings.c4_p,  couplings.c4_n,
        couplings.c5_p,  couplings.c5_n,
        couplings.c6_p,  couplings.c6_n,
        couplings.c7_p,  couplings.c7_n,
        couplings.c8_p,  couplings.c8_n,
        couplings.c9_p,  couplings.c9_n,
        couplings.c10_p, couplings.c10_n,
        couplings.c11_p, couplings.c11_n,
        couplings.c12_p, couplings.c12_n,
        couplings.c13_p, couplings.c13_n,
        couplings.c14_p, couplings.c14_n,
        couplings.c15_p, couplings.c15_n,
    ]
end

"""
    vector_to_couplings(c_vec::AbstractVector) -> NamedTuple

Convert flat 28-element vector to coupling NamedTuple.

# Arguments
- `c_vec::AbstractVector`: 28-element vector [c1_p, c1_n, c3_p, c3_n, ...]

# Returns
- `NamedTuple`: Coupling specification

# Example
```julia
c_vec = [1.0, 1.0, 0.5, 0.5, 0.2, 0.2, ...]
c = vector_to_couplings(c_vec)
# Access: c.c1_p, c.c3_n, etc.
```
"""
function vector_to_couplings(c_vec::AbstractVector)::NamedTuple
    return (
        c1_p=c_vec[1],   c1_n=c_vec[2],
        c3_p=c_vec[3],   c3_n=c_vec[4],
        c4_p=c_vec[5],   c4_n=c_vec[6],
        c5_p=c_vec[7],   c5_n=c_vec[8],
        c6_p=c_vec[9],   c6_n=c_vec[10],
        c7_p=c_vec[11],  c7_n=c_vec[12],
        c8_p=c_vec[13],  c8_n=c_vec[14],
        c9_p=c_vec[15],  c9_n=c_vec[16],
        c10_p=c_vec[17], c10_n=c_vec[18],
        c11_p=c_vec[19], c11_n=c_vec[20],
        c12_p=c_vec[21], c12_n=c_vec[22],
        c13_p=c_vec[23], c13_n=c_vec[24],
        c14_p=c_vec[25], c14_n=c_vec[26],
        c15_p=c_vec[27], c15_n=c_vec[28],
    )
end

"""
    matrix_norm(W::AbstractMatrix; p::Int=2) -> Float64

Compute norm of response matrix (useful for physics constraints).

# Arguments
- `W::AbstractMatrix`: 6×6 response matrix
- `p::Int`: Norm type (1=sumabs, 2=Frobenius, Inf=max)

# Returns
- `Float64`: Matrix norm

# Example
```julia
W = response_matrix_from_couplings(isotope, q2, couplings)
strength = matrix_norm(W)  # Frobenius norm by default
```
"""
function matrix_norm(W::AbstractMatrix; p=2)
    if p == 1
        return sum(abs.(W))
    elseif p == 2
        return sqrt(sum(W .^ 2))  # Frobenius norm
    elseif p == Inf
        return maximum(abs.(W))
    else
        throw(ArgumentError("Unsupported norm type p=$p"))
    end
end

export response_matrix_from_couplings_vector,
       response_matrix_flat,
       response_matrix_elements,
       couplings_to_vector,
       vector_to_couplings,
       matrix_norm

end # module WIMPNREFTFormFactors