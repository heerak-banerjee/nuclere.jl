using Test
using Distributions: Normal
using ForwardDiff
using TOML

include("../src/Nuclere.jl")
using .Nuclere

const CF = Nuclere.CEvNSFormFactors
const WF = Nuclere.WeakFormFactor
const AF = Nuclere.AxialFormFactor
const ChF = Nuclere.ChargeFormFactor
const NR = Nuclere.NuclearResponses

@testset "fit-ready CEvNS components" begin
    model = CF.configure(isotope="133Cs")
    q2 = [0.0, 0.1, 0.3]
    wp = model.params.weak_form_factor_from_quark
    ap = model.params.axial_form_factor_from_quark
    cp = model.params.charge_form_factor
    wn = model.params.weak_form_factor_from_nucleon
    an = model.params.axial_form_factor_from_nucleon
    wp_eval = merge(wp, (CVu=0.193, CVd=-0.346))
    wn_eval = merge(wn, model.weak_nucleon_charges_from_quark(merge(model.params.weak_nucleon_charges_from_quark,
        (CVu=wp_eval.CVu, CVd=wp_eval.CVd))))
    an_eval = merge(an, model.axial_nucleon_couplings_from_quark(merge(model.params.axial_nucleon_couplings_from_quark,
        (CAu=ap.CAu, CAd=ap.CAd, CAs=ap.CAs))))

    @test Set(keys(wp)) == Set((:CVu, :CVd, :mN, :r2Ep, :r2En, :r2Es, :κp, :κn, :κs))
    @test Set(keys(cp)) == Set((:mN, :r2Ep, :r2En, :κp))
    @test Set(keys(ap)) == Set((:CAu, :CAd, :CAs, :r2A))
    @test Set(keys(wn)) == Set((:Qwp, :Qwn, :mN, :r2Ep, :r2En, :r2Es, :κp, :κn, :κs))
    @test Set(keys(an)) == Set((:gAp, :gAn, :r2A))
    @test keys(model.params) == keys(model.priors) == keys(model.components)
    for name in keys(model.components)
        @test keys(getfield(model.params, name)) == keys(getfield(model.priors, name))
        @test CF.get_params(getfield(model.components, name)) == getfield(model.params, name)
    end

    @test CF.get_params(model) == model.params

    weak = model.weak_form_factor_from_quark(q2)
    axial = model.axial_form_factor_from_quark(q2)
    charge = model.charge_form_factor(q2)
    @test weak(wp_eval) ≈ WF.weak_form_factor_quark("133Cs", q2; CVu=wp_eval.CVu, CVd=wp_eval.CVd)
    @test axial(ap) ≈ AF.axial_form_factor_nucleon("133Cs", q2; gAp=an_eval.gAp, gAn=an_eval.gAn)
    @test charge(cp) ≈ ChF.charge_form_factor("133Cs", q2)
    @test model.weak_form_factor_from_nucleon(q2)(wn_eval) ≈ weak(wp_eval)
    @test model.axial_form_factor_from_nucleon(q2)(an_eval) ≈ axial(ap)
    @test model.weak_form_factor_from_quark(0.1)(wp_eval) ≈ weak(wp_eval)[2]
    @test size(model.charge_form_factor(reshape(q2, 1, 3))(cp)) == (1, 3)
    @test weak(merge(wp_eval, (CVu=wp_eval.CVu + 0.1,))) != weak(wp_eval)
    @test charge(merge(cp, (r2Ep=cp.r2Ep + 0.1,))) != charge(cp)
    @test axial(merge(ap, (CAu=ap.CAu + 0.1,))) != axial(ap)
    notebook_q2 = (2 .* 10.0 .^ range(-2, -1, length=200) .* 5.067730716156395) .^ 2
    @test all(isfinite, model.weak_form_factor_from_quark(notebook_q2)(wp_eval))
    @test all(isfinite, model.axial_form_factor_from_quark(notebook_q2)(ap))
    @test model.weak_nucleon_charges_from_quark(merge(model.params.weak_nucleon_charges_from_quark,
        (CVu=wp_eval.CVu, CVd=wp_eval.CVd))) == (Qwp=wn_eval.Qwp, Qwn=wn_eval.Qwn)
    @test model.axial_nucleon_couplings_from_quark(merge(model.params.axial_nucleon_couplings_from_quark,
        (CAu=ap.CAu, CAd=ap.CAd, CAs=ap.CAs))) == (gAp=an_eval.gAp, gAn=an_eval.gAn)

    spin = model.spin_structure_factors(q2)
    sp = model.params.spin_structure_factors
    values = spin(sp)
    transverse = NR.configure_spin(isotope="133Cs", channel=:transverse)
    @test values.transverse == transverse.response(q2)(transverse.params)
    @test spin(merge(sp, (rA2=sp.rA2 + 0.1,))).transverse.S11 != values.transverse.S11
    @test CF.configure(isotope="133Cs", include_delta=false).params.axial_form_factor_from_quark |> p -> !haskey(p, :r2A)
    @test Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope="133Cs", channel=:transverse).response(0.1)(transverse.params) ==
        transverse.response(0.1)(transverse.params)

    zero_spin = CF.configure(isotope="40Ar")
    zero_wp = merge(zero_spin.params.weak_form_factor_from_quark, (CVu=0.193, CVd=-0.346))
    @test isfinite(zero_spin.weak_form_factor_from_quark(0.1)(zero_wp))
    @test_throws ErrorException zero_spin.spin_structure_factors(q2)(zero_spin.params.spin_structure_factors)
end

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

@testset "WIMP NREFT response matrices" begin
    WN = Nuclere.WIMPNREFTFormFactors
    isotope = "133Cs"
    q2 = 1e-4
    q2_values = [1e-5, 1e-4, 1e-3]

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
        c15_p=0.01, c15_n=0.01
    )

    @testset "parameter interface and matrix shape" begin
        params = WN.get_params()
        proton_keys = [k for k in keys(params) if endswith(string(k), "_p")]
        neutron_keys = [k for k in keys(params) if endswith(string(k), "_n")]
        @test length(proton_keys) == 14
        @test length(neutron_keys) == 14

        W = WN.response_matrix_from_couplings(isotope, q2, couplings)
        @test size(W) == (6, 6)
        @test all(isfinite, W)
    end

    @testset "vectorization consistency" begin
        W_stack = WN.response_matrix_from_couplings_vector(isotope, q2_values, couplings)
        @test size(W_stack) == (6, 6, length(q2_values))
        @test W_stack[:, :, 1] ≈ WN.response_matrix_from_couplings(isotope, q2_values[1], couplings)

        couplings_vec = [
            couplings.c1_p, couplings.c1_n,
            couplings.c3_p, couplings.c3_n,
            couplings.c4_p, couplings.c4_n,
            couplings.c5_p, couplings.c5_n,
            couplings.c6_p, couplings.c6_n,
            couplings.c7_p, couplings.c7_n,
            couplings.c8_p, couplings.c8_n,
            couplings.c9_p, couplings.c9_n,
            couplings.c10_p, couplings.c10_n,
            couplings.c11_p, couplings.c11_n,
            couplings.c12_p, couplings.c12_n,
            couplings.c13_p, couplings.c13_n,
            couplings.c14_p, couplings.c14_n,
            couplings.c15_p, couplings.c15_n
        ]
        W_stack_vec = WN.response_matrix_from_couplings_vector(isotope, q2_values, couplings_vec)
        @test W_stack_vec ≈ W_stack
    end

    @testset "AD support for optimizer-style flattened interface" begin
        couplings_vec = [
            0.1, 0.1, 0.05, 0.05, 0.02, 0.02, 0.02, 0.02,
            0.01, 0.01, 0.01, 0.01, 0.005, 0.005, 0.005, 0.005,
            0.005, 0.005, 0.005, 0.005, 0.01, 0.01, 0.001, 0.001,
            0.01, 0.01, 0.01, 0.01
        ]
        f(v) = WN.response_matrix_flat(isotope, q2, v)[1]
        grad = ForwardDiff.gradient(f, couplings_vec)
        @test length(grad) == 28
        @test all(isfinite, grad)
    end

    @testset "merge-based updates are stable and non-mutating" begin
        W_base = WN.response_matrix_from_couplings(isotope, q2, couplings)
        merged = merge(couplings, (c1_p=couplings.c1_p + 0.2,))
        W_changed = WN.response_matrix_from_couplings(isotope, q2, merged)
        @test couplings.c1_p == 0.1
        @test W_changed != W_base
        @test W_base == WN.response_matrix_from_couplings(isotope, q2, couplings)
    end
end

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

@testset "nuclear response parameters propagate" begin
    source = read(joinpath(@__DIR__, "../src/data/nuclear_data.toml"), String)
    source = replace(source, "{ pow = 0, coeff = 133.0 }" => "{ pow = 0, coeff = 133.0, err = 1.0 }"; count=1)
    source = replace(source, "{ pow = 0, coeff = -0.253012 }" => "{ pow = 0, coeff = -0.253012, err = 0.1 }"; count=1)
    mktemp() do path, io
        write(io, source)
        flush(io)
        model = CF.configure(isotope="133Cs", nuclear_data_path=path)
        q2 = [0.1, 0.2]
        wp = model.params.weak_form_factor_from_quark
        cp = model.params.charge_form_factor
        ap = model.params.axial_form_factor_from_quark
        name = Symbol("M.plus")
        spin_name = Symbol("SigmaPrime.p.L1")
        @test keys(wp.responses) == (name,)
        @test keys(cp.responses) == (name,)
        @test keys(ap.responses) == (spin_name,)
        @test model.priors.weak_form_factor_from_quark.responses[name].terms[1] isa Normal

        updated_response = merge(wp.responses[name], (terms=[140.0],))
        changed = merge(wp, (responses=merge(wp.responses, NamedTuple{(name,)}((updated_response,))),))
        @test model.weak_form_factor_from_quark(q2)(changed) != model.weak_form_factor_from_quark(q2)(wp)
        changed_charge = merge(cp, (responses=changed.responses,))
        @test model.charge_form_factor(q2)(changed_charge) != model.charge_form_factor(q2)(cp)
        changed_axial = merge(ap, (responses=merge(ap.responses,
            NamedTuple{(spin_name,)}(((terms=[-0.1],),))),))
        @test model.axial_form_factor_from_quark(q2)(changed_axial) != model.axial_form_factor_from_quark(q2)(ap)
        spin = model.params.spin_structure_factors
        changed_spin = merge(spin, (responses=(transverse=changed_axial.responses,),))
        @test model.spin_structure_factors(q2)(changed_spin).transverse.S00 != model.spin_structure_factors(q2)(spin).transverse.S00
        @test_throws FieldError model.weak_form_factor_from_quark(q2)(merge(wp, (responses=(;),)))
        @test_throws ErrorException model.weak_form_factor_from_quark(q2)(merge(wp,
            (responses=NamedTuple{(name,)}(((terms=Float64[],),)),)))

        response_model = Nuclere.configure(Nuclere.NuclearResponseLayer(); isotope="133Cs", response=name)
        @test response_model.response(q2)(response_model.params) != response_model.response(q2)((terms=[140.0],))
        @test_throws ErrorException response_model.response(q2)(NamedTuple())
        before = model.weak_form_factor_from_quark(q2)(wp)
        CF.configure(isotope="40Ar")
        @test isequal(model.weak_form_factor_from_quark(q2)(wp), before)
    end
end
