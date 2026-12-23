@testset "Registry isolation and uncertainty propagation" begin
    root = DataRegistry.DATA_PATH.path
    mktempdir() do dir
        nuclear = TOML.parsefile(joinpath(root, "nuclear_data.toml"))
        hadronic = TOML.parsefile(joinpath(root, "hadronic_data.toml"))
        for tag in ("133Cs.M.plus", "133Cs.SigmaPrime.p.L1")
            term = only(t for t in nuclear[tag]["terms"] if t["pow"] == 0)
            term["err"] = 0.1
        end
        save(file, data) = open(io -> TOML.print(io, data), joinpath(dir, file), "w")
        save("nuclear_data.toml", nuclear)
        save("hadronic_data.toml", hadronic)
        try
            DataRegistry.set_data_path(dir)
            for (ff, key) in ((WF.configure("133Cs"), :M_plus_133Cs_term_0),
                              (ChF.configure("133Cs"), :M_plus_133Cs_term_0),
                              (AF.configure("133Cs"), :SigmaPrime_p_L1_133Cs_term_0))
                @test ff.priors[key] isa Normal
                @test ff.method(0.1)((; key => ff.params[key] + 0.1)) != ff.method(0.1)((;))
            end
            spin = SpinFactors.configure("133Cs", :transverse)
            before = spin.method(0.1)((;))
            @test spin.method(0.1)((SigmaPrime_p_L1_133Cs_term_0=0.0,)).S00 != before.S00
            delete!(hadronic, "axial")
            save("hadronic_data.toml", hadronic)
            @test isfinite(WF.configure("133Cs").method(0.1)((;)))
            @test_throws ErrorException AF.configure("133Cs")
            @test spin.method(0.1)((;)) == before
            delete!(hadronic["constants"]["hbarc"], "doi")
            save("hadronic_data.toml", hadronic)
            @test_throws "No bibliography found for constants.hbarc" WF.configure("133Cs")
        finally
            DataRegistry.set_data_path(root)
        end
    end
end

@testset "Equivalent oscillator conventions" begin
    t = 0.37
    p = (term_0=3.0, term_1=5.0, b=2.0)
    y = t * p.b^2 / 4
    ufit = Matchmakers.NuclearResponseParam0.rules(p)
    yfit = Matchmakers.NuclearResponseParamY.rules(merge(p, (term_1=10.0,)))
    product = Matchmakers.NuclearResponseParam2Y.rules(p)
    @test ufit(t)((;)) ≈ yfit(t)((;)) ≈ exp(-y) * (3 + 10y)
    @test product(t)((;)) ≈ exp(-2y) * (3 + 5y)
end

@testset "Matching and grid stability" begin
    @test WeakChargeDirect.rules((CVu=1//2, CVd=1//3)) == (Qwp=4//3, Qwn=7//6)
    f(x) = WeakChargeDirect.rules((CVu=x[1], CVd=x[2])).Qwp
    @test ForwardDiff.gradient(f, ones(2)) ≈ [2, 1]
    grid = reshape([1e-10, 1e-6, 0.1, 1.0, 10.0, 50.0], 2, 3)
    for (ff, p) in ((WF.configure("133Cs"; matchmaker=WeakChargeDirect), (CVu=0.193, CVd=-0.346)),
                    (AF.configure("133Cs"; matchmaker=AxialChargeDirect()), (CAu=1.0, CAd=1.0, CAs=0.0)),
                    (ChF.configure("133Cs"), (;)))
        values = ff.method(grid)(p)
        @test all(isfinite, values)
        @test values ≈ map(t -> ff.method(t)(p), grid)
        @test vec(values) ≈ ff.method(vec(grid))(p)
    end
end

@testset "Bibliography" begin
    refs = Bibliography.merge_bibs([["PaperB", "paperA"], ["PaperB", "papera"]])
    @test lowercase.(refs) == ["papera", "paperb"]
    @test occursin("- PaperB", Bibliography.format_bibliography(refs, :markdown))
    @test_throws KeyError Bibliography.format_bibliography(refs, :bibtex)
    doi = DataRegistry.get_nuclear_data("132Xe.FPi").bib
    @test doi == "10.1103/PhysRevD.99.055031"
    @test Bibliography.format_bibliography([doi, lowercase(doi)], :bibtex) ==
          DataRegistry.get_data_versions()["bibliography"][doi]
    @test count("@article", Bibliography.format_bibliography(
        [DataRegistry.get_hadronic_data("axial.quark.u").bib], :bibtex)) == 3
    @test isempty(Bibliography.format_bibliography(String[], :plain))
    @test_throws ErrorException Bibliography.format_bibliography(refs, :invalid)
end
