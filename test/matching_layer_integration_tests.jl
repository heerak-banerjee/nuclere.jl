@testset "matching layer integration" begin
    @test isdefined(Main.Nuclere, :WeakChargeMatching)
    @test isdefined(Main.Nuclere, :AxialMatching)
    @test isdefined(Main.Nuclere, :CEvNSFormFactors)

    @testset "weak charge matching" begin
        result = Nuclere.WeakChargeMatching.weak_charges(CVu=1.0, CVd=1.0)
        @test result.Qwp == 3.0
        @test result.Qwn == 3.0

        result = Nuclere.WeakChargeMatching.weak_charges(CVu=0.5, CVd=-0.3)
        @test result.Qwp ≈ 2 * 0.5 + (-0.3)
        @test result.Qwn ≈ 0.5 + 2 * (-0.3)
    end

    @testset "AD support and merge stability" begin
        f(x) = Nuclere.WeakChargeMatching.weak_charges(CVu=x[1], CVd=x[2]).Qwp
        grad_f = ForwardDiff.gradient(f, [1.0, 1.0])
        @test grad_f[1] ≈ 2.0
        @test grad_f[2] ≈ 1.0

        base = (CVu=0.2, CVd=-0.1)
        merged = merge(base, (CVu=0.4,))
        @test base.CVu == 0.2
        @test Nuclere.WeakChargeMatching.weak_charges(; base...).Qwp != Nuclere.WeakChargeMatching.weak_charges(; merged...).Qwp
    end

    @testset "axial coupling matching" begin
        config = Nuclere.AxialMatching.configure(block=:SM_Weak)
        @test haskey(config, :params)
        @test haskey(config, :priors)
        @test haskey(config, :response)
        @test haskey(config, :hadronic_params)

        result = config.response((CAu=1.0, CAd=1.0, CAs=0.0))
        @test haskey(result, :gAp)
        @test haskey(result, :gAn)
    end

    @testset "custom hadronic inputs and rational types" begin
        custom_hadronic = (
            Delta_u_p=0.75, Delta_d_p=-0.25, Delta_s_p=-0.1,
            Delta_u_n=-0.25, Delta_d_n=0.75, Delta_s_n=-0.1,
        )
        custom_config = Nuclere.AxialMatching.configure_custom(hadronic_params=custom_hadronic)
        result = custom_config.response((CAu=1.0, CAd=1.0, CAs=0.0))
        @test haskey(result, :gAp)
        @test haskey(result, :gAn)

        result_rat = Nuclere.WeakChargeMatching.weak_charges(CVu=1//2, CVd=1//3)
        @test result_rat.Qwp == 4//3
        @test result_rat.Qwn == 7//6
    end
end
