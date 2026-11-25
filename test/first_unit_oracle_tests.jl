@testset "first unit oracle tests" begin
    @testset "data registry CRUD invariants" begin
        nuclear_data_path = joinpath(@__DIR__, "../src/data/nuclear_data.toml")
        Nuclere.load(Nuclere.NuclearData(), nuclear_data_path)

        isotope = "UnitTestIso_$(Base.getpid())"
        isotope in Nuclere.list(Nuclere.NuclearData()) && Nuclere.remove(Nuclere.NuclearData(), isotope)

        Nuclere.add(Nuclere.NuclearData(), isotope; A=17, Z=8, J=1//2, M=15.8, b=1.7)
        @test isotope in Nuclere.list(Nuclere.NuclearData())

        terms = [(pow=0, coeff=1.0), (pow=2, coeff=-0.25)]
        Nuclere.add(
            Nuclere.NuclearData(),
            isotope,
            Symbol("M.plus");
            source="unit-test-source",
            year=2024,
            parameterisation="param0",
            terms=terms,
        )
        @test Symbol("M.plus") in Nuclere.list(Nuclere.NuclearData(), isotope)

        dataset = Nuclere.fetch(Nuclere.NuclearData(), isotope, Symbol("M.plus"))
        @test dataset.source == "unit-test-source"
        @test dataset.year == 2024
        @test dataset.terms[1].pow == 0
        @test dataset.terms[2].coeff.nominal == -0.25

        Nuclere.edit(Nuclere.NuclearData(), isotope, Symbol("M.plus"); year=2025)
        @test Nuclere.fetch(Nuclere.NuclearData(), isotope, Symbol("M.plus")).year == 2025

        Nuclere.remove(Nuclere.NuclearData(), isotope, Symbol("M.plus"))
        @test !(Symbol("M.plus") in Nuclere.list(Nuclere.NuclearData(), isotope))

        Nuclere.remove(Nuclere.NuclearData(), isotope)
        @test !(isotope in Nuclere.list(Nuclere.NuclearData()))
    end

    @testset "nuclear response closed-form oracle" begin
        isotope = "133Cs"
        response_symbol = Symbol("M.plus")
        q2 = [0.0, 0.2, 0.5]

        model = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=isotope, response=response_symbol)
        dataset = Nuclere.DataRegistryStore.get_response_raw(isotope, response_symbol)
        b = Nuclere.DataRegistryStore.get_isotope_raw(isotope).b

        u = q2 .* b^2 ./ 2
        poly = zero(u)
        for term in dataset.terms
            poly = poly .+ term.coeff .* u .^ term.pow
        end
        expected = exp.(-u ./ 2) .* poly

        @test model.response(q2)(model.params) ≈ expected
    end

    @testset "charge form factor independent oracle" begin
        isotope = "133Cs"
        q2 = [0.1, 0.3]
        had = ChF.charge_inputs()
        Z = Nuclere.DataRegistryStore.get_isotope_raw(isotope).Z

        response_values = Dict{Symbol,Vector{Float64}}()
        for sym in (Symbol("M.plus"), Symbol("M.minus"), Symbol("PhiPrimePrime.plus"), Symbol("PhiPrimePrime.minus"))
            response_model = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=isotope, response=sym)
            response_values[sym] = response_model.response(q2)(response_model.params)
        end

        FMp = 0.5 .* (response_values[Symbol("M.plus")] .+ response_values[Symbol("M.minus")])
        FMn = 0.5 .* (response_values[Symbol("M.plus")] .- response_values[Symbol("M.minus")])
        FPhip = 0.5 .* (response_values[Symbol("PhiPrimePrime.plus")] .+ response_values[Symbol("PhiPrimePrime.minus")])
        FPhin = 0.5 .* (response_values[Symbol("PhiPrimePrime.plus")] .- response_values[Symbol("PhiPrimePrime.minus")])

        t = -q2
        expected = (
            (1 .+ had.r2Ep .* t ./ 6) .* FMp .+
            (had.r2En .* t ./ 6) .* FMn .-
            ((1 .+ 2 .* had.κp) .* t ./ (4 .* had.mN^2)) .* FPhip .-
            (t ./ (4 .* had.mN^2)) .* FPhin
        ) ./ Z

        observed = ChF.charge_form_factor(
            isotope,
            q2;
            mN=had.mN,
            r2Ep=had.r2Ep,
            r2En=had.r2En,
            κp=had.κp,
        )

        @test observed ≈ expected
    end

    @testset "WIMP AD gradient vs finite differences" begin
        WN = Nuclere.WIMPNREFTFormFactors
        isotope = "133Cs"
        q2 = 1e-3

        couplings_vec = [
            0.1, 0.1, 0.05, 0.05, 0.02, 0.02, 0.02, 0.02,
            0.01, 0.01, 0.01, 0.01
        ]

        f(v) = WN.response_matrix_flat(isotope, q2, vcat(collect(v), zeros(16)))[1]
        grad_ad = ForwardDiff.gradient(f, couplings_vec)
        h = 1e-6

        function finite_difference_component(v, i, step)
            v_plus = copy(v)
            v_minus = copy(v)
            v_plus[i] += step
            v_minus[i] -= step
            return (f(v_plus) - f(v_minus)) / (2 * step)
        end

        for i in (1, 2, 5, 6)
            grad_fd = finite_difference_component(couplings_vec, i, h)
            @test isapprox(grad_ad[i], grad_fd; rtol=1e-5, atol=1e-7)
        end
    end

    @testset "source filter correctness" begin
        response_symbol = Symbol("M.plus")
        config = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope="133Cs", response=response_symbol)
        dataset = Nuclere.DataRegistryStore.get_response_raw("133Cs", response_symbol)
        q2 = 0.2

        source_matched = Nuclere.configure(
            Nuclere.NuclearResponseLayer();
            isotope="133Cs",
            response=response_symbol,
            source=dataset.source,
        )
        @test source_matched.response(q2)(source_matched.params) == config.response(q2)(config.params)

        @test_throws ErrorException Nuclere.configure(
            Nuclere.NuclearResponseLayer();
            isotope="133Cs",
            response=response_symbol,
            source="definitely-not-a-valid-source",
        )
    end

    @testset "two-nucleon response reconstruction identifiability" begin
        # If proton/neutron reduced multipole amplitudes are known, cross terms are reconstructible.
        Rp = [1.2, -0.4, 0.9]
        Rn = [-0.7, 0.3, 0.5]

        Wpp = sum(abs2, Rp)
        Wnn = sum(abs2, Rn)
        Wpn = sum(Rp .* Rn)
        Wnp = sum(Rn .* Rp)

        @test Wpn ≈ Wnp
        @test Wpn ≈ sum(Rp .* Rn)

        # But if only diagonal bilinears are known, cross terms are not identifiable:
        # different (Rp, Rn) choices can produce same Wpp/Wnn with different Wpn.
        Rp_a = [1.0, 0.0]
        Rn_a = [1.0, 0.0]
        Rp_b = [1.0, 0.0]
        Rn_b = [0.0, 1.0]

        Wpp_a = sum(abs2, Rp_a)
        Wnn_a = sum(abs2, Rn_a)
        Wpn_a = sum(Rp_a .* Rn_a)

        Wpp_b = sum(abs2, Rp_b)
        Wnn_b = sum(abs2, Rn_b)
        Wpn_b = sum(Rp_b .* Rn_b)

        @test Wpp_a == Wpp_b
        @test Wnn_a == Wnn_b
        @test Wpn_a != Wpn_b
    end
end
