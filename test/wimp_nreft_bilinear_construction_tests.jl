using Statistics
using LinearAlgebra

@testset "WIMP bilinear construction and 1203 overlap" begin
    GEV2_TO_FM2_INV = 5.067730716156395^2
    Nuclere.load(Nuclere.NuclearData(), joinpath(@__DIR__, "../src/data/nuclear_data.toml"))

    eval_response(isotope, response, q2_fm2; source=nothing) = begin
        model = isnothing(source) ?
            Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=isotope, response=response) :
            Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope=isotope, response=response, source=source)
        return model.response(q2_fm2)(model.params)
    end

    eval_1203_poly(coeffs, y) = exp(-2y) * sum(coeffs[i] * y^(i - 1) for i in eachindex(coeffs))

    @testset "single-nucleon to bilinear construction identities" begin
        q_grid_gev = collect(range(0.01, 0.3; length=64))
        q2_grid_fm2 = (q_grid_gev .^ 2) .* GEV2_TO_FM2_INV

        multipoles = Dict("129Xe" => (1,), "131Xe" => (1, 3))
        for isotope in ("129Xe", "131Xe"), L in multipoles[isotope]
            p = [eval_response(isotope, Symbol("SigmaPrime.p.L$L"), q2; source="PhysRevD.102.074018") for q2 in q2_grid_fm2]
            n = [eval_response(isotope, Symbol("SigmaPrime.n.L$L"), q2; source="PhysRevD.102.074018") for q2 in q2_grid_fm2]

            Wpp = p .^ 2
            Wpn = p .* n
            Wnp = n .* p
            Wnn = n .^ 2

            @test Wpn ≈ Wnp
            @test all(Wpp .>= 0)
            @test all(Wnn .>= 0)
        end
    end

    @testset "Xe M/Phi bilinears overlap with 1203 direct entries" begin
        reference_1203 = Dict(
            "129Xe" => (
                Mpp = [2900.0, -11000.0, 15000.0, -10000.0, 3900.0, -840.0, 98.0, -5.6, 0.12],
                Mnn = [5600.0, -24000.0, 39000.0, -34000.0, 17000.0, -4900.0, 850.0, -82.0, 3.9, -0.065, 0.00034],
                Phipp = [130.0, -300.0, 280.0, -130.0, 30.0, -3.5, 0.16],
                Phinn = [120.0, -360.0, 440.0, -270.0, 93.0, -18.0, 1.9, -0.10, 0.0021],
            ),
            "131Xe" => (
                Mpp = [2900.0, -11000.0, 15000.0, -10000.0, 3800.0, -810.0, 92.0, -5.1, 0.11],
                Mnn = [5900.0, -25000.0, 43000.0, -37000.0, 19000.0, -5500.0, 980.0, -97.0, 4.9, -0.096, 0.00061],
                Phipp = [100.0, -250.0, 230.0, -100.0, 24.0, -2.7, 0.12],
                Phinn = [200.0, -640.0, 780.0, -480.0, 160.0, -31.0, 3.3, -0.18, 0.0038],
            ),
        )

        q_grid_gev = collect(range(0.01, 0.3; length=120))
        q2_grid_fm2 = (q_grid_gev .^ 2) .* GEV2_TO_FM2_INV

        for isotope in ("129Xe", "131Xe")
            b = Nuclere.DataRegistryStore.get_isotope_raw(isotope).b
            y_grid = q2_grid_fm2 .* b^2 ./ 4

            M_plus = [eval_response(isotope, Symbol("M.plus"), q2; source="PhysRevD.94.063505") for q2 in q2_grid_fm2]
            M_minus = [eval_response(isotope, Symbol("M.minus"), q2; source="PhysRevD.94.063505") for q2 in q2_grid_fm2]
            Phi_plus = [eval_response(isotope, Symbol("PhiPrimePrime.plus"), q2; source="PhysRevD.94.063505") for q2 in q2_grid_fm2]
            Phi_minus = [eval_response(isotope, Symbol("PhiPrimePrime.minus"), q2; source="PhysRevD.94.063505") for q2 in q2_grid_fm2]

            reconstructed = Dict(
                :Mpp => M_plus .- M_minus,
                :Mnn => M_plus .+ M_minus,
                :Phipp => Phi_plus .- Phi_minus,
                :Phinn => Phi_plus .+ Phi_minus,
            )

            for (key, expected_sign) in ((:Mpp, 1.0), (:Mnn, 1.0), (:Phipp, -1.0), (:Phinn, -1.0))
                reference = [eval_1203_poly(getfield(reference_1203[isotope], key), y) for y in y_grid]
                built = reconstructed[key]

                corr = cor(built, reference)
                α = dot(built, reference) / dot(built, built)
                rel_rms = norm(α .* built .- reference) / norm(reference)

                @test isfinite(corr)
                @test isfinite(α)
                @test abs(corr) > 0.93
                @test rel_rms < 0.35
                @test sign(α) == expected_sign
            end
        end
    end
end
