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
        c8_p=0.0, c8_n=0.0,
        c9_p=0.0, c9_n=0.0,
        c10_p=0.0, c10_n=0.0,
        c11_p=0.0, c11_n=0.0,
        c12_p=0.0, c12_n=0.0,
        c13_p=0.0, c13_n=0.0,
        c14_p=0.0, c14_n=0.0,
        c15_p=0.0, c15_n=0.0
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

        wimp_single_vec = Nuclere.wimp_nreft_responses(; isotope=isotope, q2_gev2=0.002, couplings=couplings_vec)
        wimp_single_nt = Nuclere.wimp_nreft_responses(; isotope=isotope, q2_gev2=0.002, couplings=couplings)
        @test wimp_single_vec.matrix ≈ wimp_single_nt.matrix
    end

    @testset "AD support for optimizer-style flattened interface" begin
        supported_vec = [
            0.1, 0.1, 0.05, 0.05, 0.02, 0.02, 0.02, 0.02,
            0.01, 0.01, 0.01, 0.01
        ]
        function f(v)
            full = vcat(collect(v), zeros(16))
            return WN.response_matrix_flat(isotope, q2, full)[1]
        end
        grad = ForwardDiff.gradient(f, supported_vec)
        @test length(grad) == 12
        @test all(isfinite, grad)
    end

    @testset "unsupported couplings hard-fail" begin
        bad = merge(couplings, (c8_p=0.01,))
        @test_throws ErrorException WN.response_matrix_from_couplings(isotope, q2, bad)
    end

    @testset "invalid kinematics hard-fail with runtime logs" begin
        Nuclere.RuntimeLogs.reset_runtime_log!()
        @test_throws DomainError WN.response_matrix_from_couplings(isotope, -1e-4, couplings)
        log_entries = Nuclere.get_runtime_log()
        @test any(entry -> entry.level == :error && occursin("Unphysical momentum transfer q2_fm2", entry.message), log_entries)

        Nuclere.RuntimeLogs.reset_runtime_log!()
        bad_nan = merge(couplings, (c1_p=NaN,))
        @test_throws DomainError WN.response_matrix_from_couplings(isotope, q2, bad_nan)
        log_entries = Nuclere.get_runtime_log()
        @test any(entry -> entry.level == :error && occursin("Invalid WIMP coupling value", entry.message), log_entries)
    end

    @testset "v_transverse kinematic checks" begin
        Nuclere.RuntimeLogs.reset_runtime_log!()
        v2 = Nuclere.wimp_v_transverse_squared(1e-3, 1e-6, 10.0)
        @test v2 > 0
        @test isfinite(v2)

        @test_throws DomainError Nuclere.wimp_v_transverse_squared(1e-3, 1.0, 0.1)
        log_entries = Nuclere.get_runtime_log()
        @test any(entry -> entry.level == :error && occursin("v_transverse^2 is negative", entry.message), log_entries)
    end

    @testset "merge-based updates are stable and non-mutating" begin
        W_base = WN.response_matrix_from_couplings(isotope, q2, couplings)
        merged = merge(couplings, (c1_p=couplings.c1_p + 0.2,))
        W_changed = WN.response_matrix_from_couplings(isotope, q2, merged)
        @test couplings.c1_p == 0.1
        @test W_changed != W_base
        @test W_base == WN.response_matrix_from_couplings(isotope, q2, couplings)
    end

    @testset "R/W tensor exposure and warning suppression" begin
        Nuclere.RuntimeLogs.reset_runtime_log!()
        c_vec = [
            couplings.c1_p, couplings.c1_n, couplings.c3_p, couplings.c3_n, couplings.c4_p, couplings.c4_n,
            couplings.c5_p, couplings.c5_n, couplings.c6_p, couplings.c6_n, couplings.c7_p, couplings.c7_n,
            couplings.c8_p, couplings.c8_n, couplings.c9_p, couplings.c9_n, couplings.c10_p, couplings.c10_n,
            couplings.c11_p, couplings.c11_n, couplings.c12_p, couplings.c12_n, couplings.c13_p, couplings.c13_n,
            couplings.c14_p, couplings.c14_n, couplings.c15_p, couplings.c15_n
        ]

        result = Nuclere.wimp_nreft_responses(; isotope=isotope, q2_gev2=0.002, couplings=c_vec)
        @test haskey(result, :w_tensors)
        @test haskey(result, :r_tensors)
        @test haskey(result.r_tensors, :c1)
        @test haskey(result.w_tensors, :M)

        _ = Nuclere.wimp_w_tensors(; isotope=isotope, q2_gev2=0.002)
        _ = Nuclere.wimp_w_tensors(; isotope=isotope, q2_gev2=0.002)
        runtime_log = Nuclere.get_runtime_log()
        suppression_messages = filter(entry -> occursin("Further warnings suppressed", entry.message), runtime_log)
        @test 1 <= length(suppression_messages) <= 6
    end

    @testset "approximation path emits warnings and logs them" begin
        Nuclere.RuntimeLogs.reset_runtime_log!()
        _ = Nuclere.wimp_w_tensors(; isotope=isotope, q2_gev2=0.002)
        runtime_log = Nuclere.get_runtime_log()
        warning_entries = filter(entry -> entry.level == :warn && occursin("Using approximated W-tensor cross terms", entry.message), runtime_log)
        @test !isempty(warning_entries)
    end
end
