@testset "WIMP NREFT high-energy matching" begin
    @test isdefined(Main.Nuclere, :WIMPNREFTMatching)

    @testset "spin-0 uncharged universal mapping" begin
        params = (
            h1=1.0, h2=0.0, h3=0.0, h4=0.0,
            g1=2.0, g4=0.0, mphi=4.0, mG=3.0, mS=1.0,
        )
        c = Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=0,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=params,
        )
        @test isapprox(c.c1_p, 12.31 * 2.0 / 16.0; rtol=1e-12, atol=1e-12)
        @test isapprox(c.c1_n, 11.93 * 2.0 / 16.0; rtol=1e-12, atol=1e-12)
        @test c.c10_p == 0
        @test c.c10_n == 0
    end

    @testset "spin-0 charged complex phase mapping" begin
        params = (
            h1=0.0, h2=0.0, h3=0.0, h4=0.0,
            y1=1.0 + 0.0im, y2=0.0 + 1.0im,
            mQ=2.0, mS=5.0,
        )
        c = Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=0,
            mediator_charge=:charged,
            hadronic_mode=:universal,
            params=params,
        )
        @test c.c1_p == 0
        @test c.c1_n == 0
        @test c.c10_p != 0
        @test c.c10_n != 0
    end

    @testset "spin-1/2 uncharged and response integration" begin
        params = (
            h1=0.4, h2=0.0, h3=0.1, h4=0.0,
            lambda1=1.1, lambda2=0.0, lambda3=0.2, lambda4=0.0,
            mphi=3.0, mG=7.0, mchi=50.0,
        )
        c = Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=1//2,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=params,
        )
        @test c.c1_p != 0
        @test c.c1_n != 0
        @test c.c10_p == 0
        @test c.c10_n == 0

        # Integration with WIMP response matrix pipeline.
        q2_gev2 = 1e-3
        result = Nuclere.wimp_nreft_responses(; isotope="131Xe", q2_gev2=q2_gev2, couplings=c)
        @test size(result.matrix) == (6, 6)
        @test all(isfinite, result.matrix)
    end

    @testset "spin-1 uncharged includes c17/c18" begin
        params = (
            h1=0.0, h2=0.0, h3=0.2, h4=0.3,
            b1=0.0, b5=0.0, b6=0.1 + 0.2im, b7=0.3 + 0.4im,
            mphi=4.0, mG=6.0, mX=30.0, q2_gev2=0.02,
        )
        c = Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=1,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=params,
        )
        @test c.c17_p != 0
        @test c.c17_n != 0
        @test c.c18_p != 0
        @test c.c18_n != 0
    end

    @testset "quark-level hadronic convolution path works" begin
        params = (
            h1_u=1.0, h1_d=0.0, h1_s=0.0, h1_c=0.0, h1_b=0.0, h1_t=0.0,
            h2_u=0.0, h2_d=0.0, h2_s=0.0, h2_c=0.0, h2_b=0.0, h2_t=0.0,
            h3_u=0.0, h3_d=0.0, h4_u=0.0, h4_d=0.0, h4_s=0.0,
            g1=1.0, g4=0.0, mphi=10.0, mG=1.0, mS=1.0,
            h1=0.0, h2=0.0, h3=0.0, h4=0.0,
        )
        c = Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=0,
            mediator_charge=:uncharged,
            hadronic_mode=:quark,
            params=params,
        )
        @test c.c1_p != 0
        @test c.c1_n != 0
    end

    @testset "matching kinematics hard-fail with explicit logging" begin
        Nuclere.RuntimeLogs.reset_runtime_log!()
        bad_mass = (h1=1.0, g1=1.0, mphi=0.0)
        @test_throws DomainError Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=0,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=bad_mass,
        )
        runtime_log = Nuclere.get_runtime_log()
        @test any(entry -> entry.level == :error && occursin("mass scale must be positive", entry.message), runtime_log)

        Nuclere.RuntimeLogs.reset_runtime_log!()
        bad_q2 = (h1=0.0, h3=0.2, h4=0.3, b6=0.1 + 0.2im, b7=0.3 + 0.4im, q2_gev2=-1e-6)
        @test_throws DomainError Nuclere.wimp_nreft_match_couplings(;
            wimp_spin=1,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=bad_q2,
        )
        runtime_log = Nuclere.get_runtime_log()
        @test any(entry -> entry.level == :error && occursin("q2_gev2 must be non-negative", entry.message), runtime_log)
    end
end
