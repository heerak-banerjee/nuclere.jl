@testset "third unit numeric stability tests" begin
    @testset "CEvNS numerical stability across q2 scales" begin
        model = CF.configure(isotope="133Cs")
        weak_params = merge(model.params.weak_form_factor_from_quark, (CVu=0.193, CVd=-0.346))
        axial_params = merge(model.params.axial_form_factor_from_quark, (CAu=1.0, CAd=1.0, CAs=0.0))
        charge_params = model.params.charge_form_factor

        q2_values = [1e-10, 1e-6, 0.1, 1.0, 10.0, 50.0]

        weak_values = model.weak_form_factor_from_quark(q2_values)(weak_params)
        axial_values = model.axial_form_factor_from_quark(q2_values)(axial_params)
        charge_values = model.charge_form_factor(q2_values)(charge_params)

        @test all(isfinite, weak_values)
        @test all(isfinite, axial_values)
        @test all(isfinite, charge_values)
    end

    @testset "shape preservation for scalar/vector/matrix q2" begin
        model = CF.configure(isotope="133Cs")
        weak_params = merge(model.params.weak_form_factor_from_quark, (CVu=0.193, CVd=-0.346))
        axial_params = merge(model.params.axial_form_factor_from_quark, (CAu=1.0, CAd=1.0, CAs=0.0))
        charge_params = model.params.charge_form_factor

        q2_scalar = 0.1
        q2_vector = [0.0, 0.1, 0.3]
        q2_matrix = reshape([0.0, 0.1, 0.3, 0.5, 1.0, 2.0], 2, 3)

        @test model.weak_form_factor_from_quark(q2_scalar)(weak_params) isa Real
        @test size(model.weak_form_factor_from_quark(q2_vector)(weak_params)) == size(q2_vector)
        @test size(model.weak_form_factor_from_quark(q2_matrix)(weak_params)) == size(q2_matrix)

        @test model.axial_form_factor_from_quark(q2_scalar)(axial_params) isa Real
        @test size(model.axial_form_factor_from_quark(q2_vector)(axial_params)) == size(q2_vector)
        @test size(model.axial_form_factor_from_quark(q2_matrix)(axial_params)) == size(q2_matrix)

        @test model.charge_form_factor(q2_scalar)(charge_params) isa Real
        @test size(model.charge_form_factor(q2_vector)(charge_params)) == size(q2_vector)
        @test size(model.charge_form_factor(q2_matrix)(charge_params)) == size(q2_matrix)
    end

    @testset "pinned regression snapshot values" begin
        model = CF.configure(isotope="133Cs")
        q2 = 0.1
        weak_params = merge(model.params.weak_form_factor_from_quark, (CVu=0.193, CVd=-0.346))
        axial_params = merge(model.params.axial_form_factor_from_quark, (CAu=1.0, CAd=1.0, CAs=0.0))
        charge_params = model.params.charge_form_factor

        weak_val = model.weak_form_factor_from_quark(q2)(weak_params)
        charge_val = model.charge_form_factor(q2)(charge_params)
        axial_val = model.axial_form_factor_from_quark(q2)(axial_params)

        @test isapprox(weak_val, 0.6376979776527456; atol=1e-12, rtol=1e-12)
        @test isapprox(charge_val, 0.6719797468375502; atol=1e-12, rtol=1e-12)
        @test isapprox(axial_val, 0.002900833086769508; atol=1e-12, rtol=1e-12)

        WN = Nuclere.WIMPNREFTFormFactors
        wimp = WN.configure(isotope="133Cs")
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
            c15_p=0.01, c15_n=0.01,
        )
        W = wimp.response_matrices(q2)(couplings)
        @test isapprox(W[1, 1], 17.565319407488452; atol=1e-12, rtol=1e-12)
        @test isapprox(W[2, 2], -2.0266222965816354; atol=1e-12, rtol=1e-12)
        @test isapprox(W[3, 3], -0.0024031789657359905; atol=1e-12, rtol=1e-12)
    end
end
