using Test
using Distributions: Normal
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

    @test Set(keys(wp)) == Set((:CVu, :CVd, :mN, :r2Ep, :r2En, :r2Es, :κp, :κn, :κs))
    @test Set(keys(cp)) == Set((:mN, :r2Ep, :r2En, :κp))
    @test Set(keys(ap)) == Set((:CAu, :CAd, :CAs, :Δu_p, :Δd_p, :Δs_p, :r2A))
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
    @test weak(wp) ≈ WF.weak_form_factor_quark("133Cs", q2; CVu=wp.CVu, CVd=wp.CVd)
    @test axial(ap) ≈ AF.axial_form_factor_quark("133Cs", q2;
        CAu=ap.CAu, CAd=ap.CAd, CAs=ap.CAs, Δu_p=ap.Δu_p, Δd_p=ap.Δd_p, Δs_p=ap.Δs_p)
    @test charge(cp) ≈ ChF.charge_form_factor("133Cs", q2)
    @test model.weak_form_factor_from_nucleon(q2)(wn) ≈ weak(wp)
    @test model.axial_form_factor_from_nucleon(q2)(an) ≈ axial(ap)
    @test model.weak_form_factor_from_quark(0.1)(wp) ≈ weak(wp)[2]
    @test size(model.charge_form_factor(reshape(q2, 1, 3))(cp)) == (1, 3)
    @test weak(merge(wp, (CVu=wp.CVu + 0.1,))) != weak(wp)
    @test charge(merge(cp, (r2Ep=cp.r2Ep + 0.1,))) != charge(cp)
    @test axial(merge(ap, (r2A=ap.r2A + 0.1,))) != axial(ap)
    notebook_q2 = (2 .* 10.0 .^ range(-2, -1, length=200) .* 5.067730716156395) .^ 2
    @test model.weak_form_factor_from_quark(notebook_q2)(wp)[1] ≈ 0.9565378918021867
    @test model.axial_form_factor_from_quark(notebook_q2)(ap)[1] ≈ 0.017789033135711195
    @test model.weak_nucleon_charges_from_quark(model.params.weak_nucleon_charges_from_quark) == (wn.Qwp, wn.Qwn)
    @test model.axial_nucleon_couplings_from_quark(model.params.axial_nucleon_couplings_from_quark) == (gAp=an.gAp, gAn=an.gAn)

    spin = model.spin_structure_factors(q2)
    sp = model.params.spin_structure_factors
    values = spin(sp)
    transverse = NR.configure_spin(isotope="133Cs", channel=:transverse)
    @test values.transverse == transverse.response(q2)(transverse.params)
    @test spin(merge(sp, (rA2=sp.rA2 + 0.1,))).transverse.S11 != values.transverse.S11
    @test CF.configure(isotope="133Cs", include_delta=false).params.axial_form_factor_from_quark |> p -> !haskey(p, :r2A)
    @test configure(NuclearResponseLayer(); isotope="133Cs", channel=:transverse).response(0.1)(transverse.params) ==
        transverse.response(0.1)(transverse.params)

    zero_spin = CF.configure(isotope="40Ar")
    @test isfinite(zero_spin.weak_form_factor_from_quark(0.1)(zero_spin.params.weak_form_factor_from_quark))
    @test_throws ErrorException zero_spin.spin_structure_factors(q2)(zero_spin.params.spin_structure_factors)
end

@testset "independent component inputs" begin
    mktemp() do quark_path, quark_io
        write(quark_io, "[vector_only]\nCVu = { coeff = 0.193, err = 0.01 }\nCVd = -0.346\n")
        flush(quark_io)
        hadronic = TOML.parsefile(joinpath(@__DIR__, "../src/data/hadronic_data.toml"))
        delete!(hadronic, "axial")
        mktemp() do hadronic_path, hadronic_io
            TOML.print(hadronic_io, hadronic)
            flush(hadronic_io)
            weak = CF.configure(isotope="133Cs", block=:vector_only,
                component=:weak_form_factor_from_quark, quark_couplings_path=quark_path,
                hadronic_data_path=hadronic_path)
            @test isfinite(weak.response(0.1)(weak.params))
            @test Set(keys(weak.params)) == Set((:CVu, :CVd, :mN, :r2Ep, :r2En, :r2Es, :κp, :κn, :κs))
            @test keys(weak.params) == keys(weak.priors)
            @test weak.priors.CVu isa Normal
            @test_throws ErrorException CF.configure(isotope="133Cs", block=:vector_only,
                component=:axial_form_factor_from_quark, quark_couplings_path=quark_path)
        end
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
        @test_throws ErrorException model.weak_form_factor_from_quark(q2)(merge(wp, (responses=(;),)))
        @test_throws ErrorException model.weak_form_factor_from_quark(q2)(merge(wp,
            (responses=NamedTuple{(name,)}(((terms=Float64[],),)),)))

        response_model = configure(NuclearResponseLayer(); isotope="133Cs", response=name)
        @test response_model.response(q2)(response_model.params) != response_model.response(q2)((terms=[140.0],))
        @test_throws ErrorException response_model.response(q2)(NamedTuple())
        before = model.weak_form_factor_from_quark(q2)(wp)
        CF.configure(isotope="40Ar")
        @test model.weak_form_factor_from_quark(q2)(wp) == before
    end
end
