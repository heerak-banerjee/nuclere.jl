@testset "independent component inputs" begin
    hadronic = TOML.parsefile(joinpath(@__DIR__, "../src/data/hadronic_data.toml"))
    delete!(hadronic, "axial")
    mktemp() do hadronic_path, hadronic_io
        TOML.print(hadronic_io, hadronic)
        flush(hadronic_io)
        weak = CF.configure(isotope="133Cs", component=:weak_form_factor_from_quark,
            hadronic_data_path=hadronic_path)
        weak_params = merge(weak.params, (CVu=0.193, CVd=-0.346))
        @test isfinite(weak.response(0.1)(weak_params))
        @test Set(keys(weak.params)) == Set((:CVu, :CVd, :mN, :r2Ep, :r2En, :r2Es, :κp, :κn, :κs))
        @test keys(weak.params) == keys(weak.priors)
        @test weak.priors.CVu === nothing
        @test_throws ErrorException CF.configure(isotope="133Cs",
            component=:axial_form_factor_from_quark, hadronic_data_path=hadronic_path)
    end
end
