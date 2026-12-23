@testset "Transverse axial form factor" begin
    q2 = [0.0 0.1; 0.2 0.3]
    ff = AF.configure("133Cs")
    @test ff isa FormFactor
    spin = SpinFactors.configure("133Cs", :transverse).method(q2)((;))
    F = ff.method(q2)
    @test F((gA_p=1.0, gA_n=1.0)) ≈ π .* spin.S00
    @test F((gA_p=1.0, gA_n=-1.0)) ≈ π .* spin.S11
    @test F((gA_p=2.0, gA_n=0.0)) ≈ π .* SpinFactors.nucleon_basis(spin).Sp
    @test F((gA_p=0.0, gA_n=2.0)) ≈ π .* SpinFactors.nucleon_basis(spin).Sn
    @test F((gA_p=0.0, gA_n=0.0)) == zeros(size(q2))
    @test F((gA_p=1.2, gA_n=-1.1))[1, 2] ≈ 0.06540273519539688
    @test !iszero(ForwardDiff.derivative(t -> ff.method(t)((;)), 0.1))
    @test !iszero(ForwardDiff.derivative(r -> F((rA2=r,))[1, 2], ff.params.rA2))
    bare = AF.configure("133Cs"; include_delta=false)
    @test !haskey(bare.params, :rA2)
    @test bare.method(q2)((;)) ≈ F((rA2=0.0,))
    nuclear = Assembly.set_poi(ff, [:SigmaPrime_p_L1_133Cs_term_0])
    @test nuclear.method(q2)((SigmaPrime_p_L1_133Cs_term_0=0.0,)) != F((;))
    @test_throws ErrorException AF.configure("136Xe")
    @test isfinite(WF.configure("40Ar").method(0.1)((Qwp=0.1, Qwn=1.0)))
    @test_throws "J = 0" AF.configure("40Ar")

    for mm in (AxialChargeSM(), AxialChargeDirect())
        matched = AF.configure("133Cs"; matchmaker=mm)
        @test matched.method(q2)((;)) ≈ F((;))
        @test all(k -> !haskey(matched.params, k), mm.target)
        @test all(k -> k in matched.poi, mm.source)
        if :CAu in mm.source
            @test extrema(matched.priors.CAu) == (-1.0, 1.0)
            draw = (Delta_u_p=0.9,)
            @test matched.method(q2)(draw) ≈ F(mm.rules(merge(mm.params, draw)))
        end
        inputs = merge(mm.params, NamedTuple{(first(mm.source),)}((0.5,)))
        @test matched.method(q2)(inputs) ≈ F(mm.rules(inputs))
    end
    running = Matchmakers.AxialChargeMatcher(:a, (t, p) -> (gA_p=p.a*t, gA_n=-1.0),
        (:gA_p, :gA_n), (a=1.0,), (;), "")
    dynamic = AF.configure("133Cs"; matchmaker=running)
    @test dynamic.method(q2)((a=0.4,)) ≈ map(t -> ff.method(t)((gA_p=0.4*t, gA_n=-1.0)), q2)
end
