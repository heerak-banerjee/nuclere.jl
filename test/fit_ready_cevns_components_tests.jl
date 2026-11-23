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
