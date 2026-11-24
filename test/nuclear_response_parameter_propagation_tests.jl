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
        missing_response_error = try
            model.weak_form_factor_from_quark(q2)(merge(wp, (responses=(;),)))
            nothing
        catch err
            err
        end
        @test missing_response_error !== nothing
        @test occursin("no field", sprint(showerror, missing_response_error))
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
