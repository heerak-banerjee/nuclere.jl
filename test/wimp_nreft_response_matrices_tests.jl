@testset "WIMP NREFT response matrices" begin
    WN = Nuclere.WIMPNREFTFormFactors
    isotope = "133Cs"
    q2 = 1e-4
    q2_values = [1e-5, 1e-4, 1e-3]

    couplings = (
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

    @testset "parameter interface and matrix shape" begin
        params = WN.get_params()
        proton_keys = [k for k in keys(params) if endswith(string(k), "_p")]
        neutron_keys = [k for k in keys(params) if endswith(string(k), "_n")]
        @test length(proton_keys) == 14
        @test length(neutron_keys) == 14

        W = WN.response_matrix_from_couplings(isotope, q2, couplings)
        @test size(W) == (6, 6)
        @test all(isfinite, W)
    end

    @testset "vectorization consistency" begin
        W_stack = WN.response_matrix_from_couplings_vector(isotope, q2_values, couplings)
        @test size(W_stack) == (6, 6, length(q2_values))
        @test W_stack[:, :, 1] ≈ WN.response_matrix_from_couplings(isotope, q2_values[1], couplings)

        couplings_vec = [
            couplings.c1_p, couplings.c1_n,
            couplings.c3_p, couplings.c3_n,
            couplings.c4_p, couplings.c4_n,
            couplings.c5_p, couplings.c5_n,
            couplings.c6_p, couplings.c6_n,
            couplings.c7_p, couplings.c7_n,
            couplings.c8_p, couplings.c8_n,
            couplings.c9_p, couplings.c9_n,
            couplings.c10_p, couplings.c10_n,
            couplings.c11_p, couplings.c11_n,
            couplings.c12_p, couplings.c12_n,
            couplings.c13_p, couplings.c13_n,
            couplings.c14_p, couplings.c14_n,
            couplings.c15_p, couplings.c15_n
        ]
        W_stack_vec = WN.response_matrix_from_couplings_vector(isotope, q2_values, couplings_vec)
        @test W_stack_vec ≈ W_stack
    end

    @testset "AD support for optimizer-style flattened interface" begin
        couplings_vec = [
            0.1, 0.1, 0.05, 0.05, 0.02, 0.02, 0.02, 0.02,
            0.01, 0.01, 0.01, 0.01, 0.005, 0.005, 0.005, 0.005,
            0.005, 0.005, 0.005, 0.005, 0.01, 0.01, 0.001, 0.001,
            0.01, 0.01, 0.01, 0.01
        ]
        f(v) = WN.response_matrix_flat(isotope, q2, v)[1]
        grad = ForwardDiff.gradient(f, couplings_vec)
        @test length(grad) == 28
        @test all(isfinite, grad)
    end

    @testset "merge-based updates are stable and non-mutating" begin
        W_base = WN.response_matrix_from_couplings(isotope, q2, couplings)
        merged = merge(couplings, (c1_p=couplings.c1_p + 0.2,))
        W_changed = WN.response_matrix_from_couplings(isotope, q2, merged)
        @test couplings.c1_p == 0.1
        @test W_changed != W_base
        @test W_base == WN.response_matrix_from_couplings(isotope, q2, couplings)
    end
end
