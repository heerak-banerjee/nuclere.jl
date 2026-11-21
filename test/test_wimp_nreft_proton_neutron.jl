"""
Test suite for WIMP NREFT response matrices with separate proton/neutron couplings.
"""

using Test
using Statistics

# Load the nuclere module
include("../src/Nuclere.jl")
using .Nuclere
using .Nuclere.WIMPNREFTFormFactors

# Initialize the data registry with nuclear data
# This must be done before calling response_matrix_from_couplings
Nuclere.DataRegistryStore.load(:nuclear, joinpath(@__DIR__, "../src/data/nuclear_data.toml"))

@testset "WIMP NREFT Response Matrices - Proton/Neutron Separation" begin
    
    # Test configuration - use 133Cs which we know exists from the runtests
    # (avoid Xe131 which may not have all required response data)
    isotope = "133Cs"
    q2 = 1e-4  # GeV²
    
    @testset "API accepts separate proton/neutron couplings" begin
        params = get_params()
        
        # Check that we have 28 parameters (14 operators × 2 nucleon species)
        param_keys = keys(params)
        proton_keys = [k for k in param_keys if endswith(string(k), "_p")]
        neutron_keys = [k for k in param_keys if endswith(string(k), "_n")]
        
        @test length(proton_keys) == 14
        @test length(neutron_keys) == 14
        @test Set(proton_keys) == Set([
            :c1_p, :c3_p, :c4_p, :c5_p, :c6_p, :c7_p, :c8_p, :c9_p, 
            :c10_p, :c11_p, :c12_p, :c13_p, :c14_p, :c15_p
        ])
    end
    
    @testset "Proton-only coupling produces proton response" begin
        couplings = (
            c1_p=1.0, c1_n=0.0,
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
        
        W_proton_only = response_matrix_from_couplings(isotope, q2, couplings)
        
        @test W_proton_only[1, 1] ≠ 0
        @test abs(W_proton_only[1, 1]) > 0
        @test W_proton_only[2, 2] == 0
        @test W_proton_only[3, 3] == 0
    end
    
    @testset "Neutron-only coupling produces neutron response" begin
        couplings = (
            c1_p=0.0, c1_n=1.0,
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
        
        W_neutron_only = response_matrix_from_couplings(isotope, q2, couplings)
        
        @test W_neutron_only[1, 1] ≠ 0
        @test abs(W_neutron_only[1, 1]) > 0
        @test W_neutron_only[2, 2] == 0
    end
    
    @testset "Isoscalar coupling (c_p = c_n)" begin
        c_iso = (
            c1_p=0.5, c1_n=0.5,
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
        
        W_iso = response_matrix_from_couplings(isotope, q2, c_iso)
        
        @test W_iso[1, 1] ≠ 0
        
        c_double = (
            c1_p=1.0, c1_n=1.0,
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
        
        W_double = response_matrix_from_couplings(isotope, q2, c_double)
        
        @test W_double[1, 1] ≈ 2 * W_iso[1, 1] rtol=1e-10
    end
    
    @testset "Response matrix structure" begin
        c_full = (
            c1_p=0.1, c1_n=0.1,
            c3_p=0.05, c3_n=0.05,
            c4_p=0.02, c4_n=0.02,
            c5_p=0.02, c5_n=0.02,
            c6_p=0.01, c6_n=0.01,
            c7_p=0.01, c7_n=0.01,
            c8_p=0.005, c8_n=0.005,
            c9_p=0.005, c9_n=0.005,
            c10_p=0.005, c10_n=0.005,
            c11_p=0.005, c11_n=0.005,
            c12_p=0.01, c12_n=0.01,
            c13_p=0.001, c13_n=0.001,
            c14_p=0.01, c14_n=0.01,
            c15_p=0.01, c15_n=0.01
        )
        
        W = response_matrix_from_couplings(isotope, q2, c_full)
        
        @test size(W) == (6, 6)
        @test !any(isnan, W)
        @test !any(isinf, W)
        @test W[1, 1] ≠ 0
        @test W[2, 2] ≠ 0
        @test W[3, 3] ≠ 0
        
        max_val = maximum(abs.(W))
        @test max_val < 100
        @test max_val > 0
    end
    
    @testset "Different q² values" begin
        c_test = (
            c1_p=0.1, c1_n=0.1,
            c3_p=0.05, c3_n=0.05,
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
        
        q2_values = [1e-5, 1e-4, 1e-3]
        W_values = [response_matrix_from_couplings(isotope, q2, c_test) for q2 in q2_values]
        
        for W in W_values
            @test size(W) == (6, 6)
            @test !any(isnan, W)
            @test !any(isinf, W)
        end
        
        dipole_responses = [W[2, 2] for W in W_values]
        @test length(unique(dipole_responses)) > 1
    end
end

println("✓ All WIMP NREFT proton/neutron coupling tests passed!")
