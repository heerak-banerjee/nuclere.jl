@testset "Nuclear responses and form factors" begin
    @testset "Public API smoke tests" begin
        iso = "129Xe"
        grid = [0.0, 0.02]
        data = DataRegistry.get_nuclear_data(["$iso.M.plus", "$iso.M.minus"])
        plus, minus = map(NuclearResponse.get_nuclear_response, data)
        info = DataRegistry.get_isotope_info(iso)
        @test plus.method(0.0) == info.A
        @test minus.method(0.0) == info.Z - info.N
        @test plus.method.(grid) == NuclearResponse.get_nuclear_response(iso, "M.plus").method.(grid)

        for (ff, inputs) in (
            (WeakFormFactor.configure(iso; matchmaker=WeakChargeSM), (;)),
            (ChargeFormFactor.configure(iso; matchmaker=ChargeFormFactor.ProtonRadius()), (;)),
            (AxialFormFactor.configure(iso), (gA_p=0.5, gA_n=-0.5)),
            (ScalarFormFactor.configure(iso), (fp=1.0,)),
            (TensorFormFactor.configure(iso, :transverse), (gT_n=1.0,)),
            (TensorFormFactor.configure(iso, :longitudinal), (gT_n=1.0,)),
        )
            values = ff.method(grid)(inputs)
            @test size(values) == size(grid)
            @test all(isfinite, values) && !iszero(first(values))
            @test values ≈ map(t -> ff.method(t)(inputs), grid)
        end

        mm = WIMPNREFTMatching.configure(terms=:VIII_5, params=(mG=100.0,))
        for prescription in (:fitzpatrick, :hoferichter)
            args = (; prescription, m_chi=50.0, v_rel=0.001)
            kernel = WIMPNREFTFormFactors.configure(iso; args..., matchmaker=mm)
            amp = WIMPNREFTFormFactors.configure_amplitude(iso; args..., matchmaker=mm)
            F = kernel.method(grid)((;))
            @test size(F) == (2, 2, length(grid))
            c = [-2.0, -1.0] / mm.params.mG^2
            @test amp.method(grid)((lambda3=1.0, h3_u=1.0)) ≈ [c' * f * c for f in eachslice(F; dims=3)]
        end
    end

    @testset "Invalid configuration versus rejected samples" begin
        @test_throws "129Xe.not_a_channel" DataRegistry.get_nuclear_data(["129Xe.M.plus", "129Xe.not_a_channel"])
        @test_throws "masses.quark.unknown" DataRegistry.get_hadronic_data("masses.quark.unknown")
        @test_throws "J = 0" SpinFactors.configure("40Ar", :transverse)
        @test_throws ArgumentError Assembly.set_poi(ChargeFormFactor.configure("129Xe"), [:r2Ep, :r2Ep])

        args = (m_chi=50.0, v_rel=0.001, operators=(1,))
        model = WIMPNREFTFormFactors.configure_amplitude
        bad = QuarkToNucleonMatching(:g, p -> (c1_n=p.g,), :c1_p, (g=1.0,), (;), "")
        invalid = model("129Xe"; args..., matchmaker=bad)
        @test_throws ArgumentError invalid.method(0.01)((;))

        # A failure inside a running rule rejects only the affected momentum.
        function rule(t, p)
            t == p.pole && throw(DomainError(t, "singular matching rule"))
            return (c1_p=inv(t - p.pole),)
        end
        running = QuarkToNucleonMatching(:pole, rule, :c1_p, (pole=0.02,), (;), "")
        amp = model("129Xe"; args..., matchmaker=running)
        result = @test_logs (:warn, r"singular matching rule") amp.method([0.01, 0.02, 0.03])((;))
        @test ismissing(result[2])
        @test all(isfinite, result[[1,3]])
        @test result[3] == amp.method(0.03)((;))
        @test isfinite(amp.method(0.02)((pole=0.04,)))
    end

    include("cevns_reference_tests.jl")
    include("wimp_reference_tests.jl")
end
