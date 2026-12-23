@testset "Spin form factors" begin
    for (channel, reference) in (
        (:transverse, (0.01477382159500442, 0.029211251441938858, 0.014443671594900863)),
        (:longitudinal, (0.022271282572341115, 0.04444811057359876, 0.022179667938677698)),
    )
        ff = SpinFactors.configure(; isotope="133Cs", channel)
        @test ff isa FormFactor
        @test ff.poi == [:rA2]
        @test length(ff.data) == 9
        scalar = ff.method(0.1)((;))
        @test all(isapprox.(values(scalar), reference))
        grid = [0.0 0.1; 0.2 0.3]
        result = ff.method(grid)((;))
        for key in (:S00, :S01, :S11)
            @test size(result[key]) == size(grid)
            @test result[key][1, 2] ≈ scalar[key]
        end
        bare = ff.method(0.1)((rA2=0.0,))
        correction = 1 - 0.1 * ff.params.rA2 / 6
        @test scalar.S00 ≈ bare.S00
        @test scalar.S01 ≈ correction * bare.S01
        @test scalar.S11 ≈ correction^2 * bare.S11
        @test !iszero(ForwardDiff.derivative(q2 -> ff.method(q2)((;)).S00, 0.1))
        @test !iszero(ForwardDiff.derivative(r -> ff.method(0.1)((rA2=r,)).S11, 0.46))
    end

    ff = SpinFactors.configure("129Xe", :transverse)
    key = :SigmaPrime_p_L1_129Xe_term_0
    varied = Assembly.set_poi(ff, [key])
    @test varied.method(0.0)(NamedTuple{(key,)}((1.0,))).S00 != ff.method(0.0)((;)).S00
    @test varied.method(0.1)((rA2=0.0,)) == ff.method(0.1)((;))
    pn = SpinFactors.nucleon_basis(ff.method(0.0)((;)))
    @test pn.Sp ≈ 4 * ff.params.SigmaPrime_p_L1_129Xe_term_0^2
    @test pn.Sn ≈ 4 * ff.params.SigmaPrime_n_L1_129Xe_term_0^2
    @test_throws ArgumentError SpinFactors.configure("133Cs", :unknown)
    @test_throws ErrorException SpinFactors.configure("136Xe", :transverse)
end

@testset "Spin response pairing and table errors" begin
    original = DataRegistry.DATA_PATH.path
    mktempdir() do dir
        try
            DataRegistry.set_data_path(dir)
            path = joinpath(dir, "nuclear_data.toml")
            table = """
                ["129Xe"]
                A = 129
                Z = 54
                M = 128.9
                J = "1/2"
                b = 2.0
                ["129Xe.SigmaPrime.p.L1"]
                source = "test"
                terms = [{pow=0, coeff=2.0, err=0.1}]
                """
            write(path, table)
            write(joinpath(dir, "hadronic_data.toml"), "[axial.radius]\nsource = \"test\"\nvalue = 0.5\n")
            @test_throws ErrorException SpinFactors.configure("129Xe", :transverse)
            write(path, table * """
                ["129Xe.SigmaPrime.n.L1"]
                source = "test"
                terms = [{pow=0, coeff=1.0}]
                """)
            ff = SpinFactors.configure("129Xe", :transverse)
            @test ff.priors.SigmaPrime_p_L1_129Xe_term_0 == Normal(2.0, 0.1)
            rm(path)
            @test ff.method(0.0)((SigmaPrime_p_L1_129Xe_term_0=3.0,)) ==
                  (S00=16.0, S01=16.0, S11=4.0)
        finally
            DataRegistry.set_data_path(original)
        end
    end
end
