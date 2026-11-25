@testset "second unit error and edge tests" begin
    @testset "nuclear response layer argument validation" begin
        err = try
            Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope="133Cs")
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("Specify exactly one of response or channel", sprint(showerror, err))

        err = try
            Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope="133Cs", response=Symbol("M.plus"), channel=:transverse)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("Specify exactly one of response or channel", sprint(showerror, err))

        err = try
            Nuclere.configure(
                Nuclere.NuclearResponseLayer();
                isotope="133Cs",
                channel=:transverse,
                source="PhysRevD.102.074018",
            )
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("source is only supported for individual responses", sprint(showerror, err))
    end

    @testset "data registry isotope validation errors" begin
        Nuclere.load(Nuclere.NuclearData(), joinpath(@__DIR__, "../src/data/nuclear_data.toml"))
        temp_iso = "EdgeIso_$(Base.getpid())"
        temp_iso in Nuclere.list(Nuclere.NuclearData()) && Nuclere.remove(Nuclere.NuclearData(), temp_iso)

        @test_throws ErrorException Nuclere.add(Nuclere.NuclearData(), temp_iso; A=0, Z=0, J=1//2, M=1.0, b=1.0)
        @test_throws ErrorException Nuclere.add(Nuclere.NuclearData(), temp_iso; A=10, Z=11, J=1//2, M=1.0, b=1.0)
        @test_throws ErrorException Nuclere.add(Nuclere.NuclearData(), temp_iso; A=10, Z=5, J=-1//2, M=1.0, b=1.0)
        @test_throws ErrorException Nuclere.add(Nuclere.NuclearData(), temp_iso; A=10, Z=5, J=1//2, M=-1.0, b=1.0)
        @test_throws ErrorException Nuclere.add(Nuclere.NuclearData(), temp_iso; A=10, Z=5, J=1//2, M=1.0, b=0.0)
    end

    @testset "data registry response validation errors" begin
        Nuclere.load(Nuclere.NuclearData(), joinpath(@__DIR__, "../src/data/nuclear_data.toml"))
        temp_iso = "EdgeRespIso_$(Base.getpid())"
        temp_iso in Nuclere.list(Nuclere.NuclearData()) && Nuclere.remove(Nuclere.NuclearData(), temp_iso)
        Nuclere.add(Nuclere.NuclearData(), temp_iso; A=21, Z=10, J=1//2, M=20.0, b=1.9)

        @test_throws ErrorException Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("M.plus");
            source="",
            year=2020,
            parameterisation="param0",
            terms=[(pow=0, coeff=1.0)],
        )
        @test_throws ErrorException Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("M.plus");
            source="x",
            year=1899,
            parameterisation="param0",
            terms=[(pow=0, coeff=1.0)],
        )
        @test_throws ErrorException Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("M.plus");
            source="x",
            year=2020,
            parameterisation="",
            terms=[(pow=0, coeff=1.0)],
        )
        @test_throws ErrorException Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("M.plus");
            source="x",
            year=2020,
            parameterisation="param0",
            terms=[(pow=0, coeff=1.0), (pow=0, coeff=2.0)],
        )

        Nuclere.remove(Nuclere.NuclearData(), temp_iso)
    end

    @testset "missing and unknown entry errors are explicit" begin
        Nuclere.load(Nuclere.NuclearData(), joinpath(@__DIR__, "../src/data/nuclear_data.toml"))

        err = try
            Nuclere.fetch(Nuclere.NuclearData(), "not-an-isotope")
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("Unknown isotope", sprint(showerror, err))

        err = try
            Nuclere.fetch(Nuclere.NuclearData(), "133Cs", Symbol("not.a.response"))
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("Response 'not.a.response' not defined", sprint(showerror, err))
    end

    @testset "spin channel validation" begin
        @test_throws ErrorException NR.configure_spin(isotope="133Cs", channel=:bad_channel)

        Nuclere.load(Nuclere.NuclearData(), joinpath(@__DIR__, "../src/data/nuclear_data.toml"))
        temp_iso = "EdgeSpinIso_$(Base.getpid())"
        temp_iso in Nuclere.list(Nuclere.NuclearData()) && Nuclere.remove(Nuclere.NuclearData(), temp_iso)
        Nuclere.add(Nuclere.NuclearData(), temp_iso; A=21, Z=10, J=1//2, M=20.0, b=1.9)
        Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("SigmaPrime.p.L1");
            source="x",
            year=2020,
            parameterisation="param0",
            terms=[(pow=0, coeff=1.0)],
        )
        @test_throws ErrorException NR.configure_spin(isotope=temp_iso, channel=:transverse)
        Nuclere.remove(Nuclere.NuclearData(), temp_iso)
    end

    @testset "y-based parameterisation compatibility" begin
        Nuclere.load(Nuclere.NuclearData(), joinpath(@__DIR__, "../src/data/nuclear_data.toml"))
        temp_iso = "EdgeParamIso_$(Base.getpid())"
        temp_iso in Nuclere.list(Nuclere.NuclearData()) && Nuclere.remove(Nuclere.NuclearData(), temp_iso)
        Nuclere.add(Nuclere.NuclearData(), temp_iso; A=21, Z=10, J=1//2, M=20.0, b=2.0)

        # f(q2) = exp(-u/2) * (3 + 5u), u=q2*b^2/2
        Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("M.plus");
            source="x",
            year=2020,
            parameterisation="param0",
            terms=[(pow=0, coeff=3.0), (pow=1, coeff=5.0)],
        )
        # Same function in y form: y=u/2 => coeffs [3,10]
        Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("M.minus");
            source="x",
            year=2020,
            parameterisation="param_y",
            terms=[(pow=0, coeff=3.0), (pow=1, coeff=10.0)],
        )
        # f(q2) = exp(-u) * (7 + 2y), y=u/2
        Nuclere.add(
            Nuclere.NuclearData(),
            temp_iso,
            Symbol("PhiPrimePrime.plus");
            source="x",
            year=2020,
            parameterisation="param_2y",
            terms=[(pow=0, coeff=7.0), (pow=1, coeff=2.0)],
        )

        q2 = 0.37
        m_plus = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=temp_iso, response=Symbol("M.plus"))
        m_minus = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=temp_iso, response=Symbol("M.minus"))
        phi_plus = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=temp_iso, response=Symbol("PhiPrimePrime.plus"))

        @test isapprox(m_plus.response(q2)(m_plus.params), m_minus.response(q2)(m_minus.params); rtol=1e-12, atol=1e-12)
        u = q2 * (2.0^2) / 2
        y = u / 2
        @test isapprox(phi_plus.response(q2)(phi_plus.params), exp(-u) * (7 + 2y); rtol=1e-12, atol=1e-12)

        Nuclere.remove(Nuclere.NuclearData(), temp_iso)
    end
end
