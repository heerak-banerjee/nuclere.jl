using Distributions: Uniform, Dirac

@testset "Weak form factor matching" begin
    grid = [0.0, 0.1, 0.3]
    direct = WF.configure("133Cs")
    sm = WF.configure("133Cs"; matchmaker=Nuclere.WeakChargeSM)
    cv = WF.configure("133Cs"; matchmaker=Nuclere.WeakChargeDirect)
    F = direct.method(grid)
    Fsm = sm.method(grid)
    @test Fsm((;)) ≈ cv.method(grid)((;))
    @test Fsm((;))[2] ≈ 0.6368735143157921
    @test direct.priors.Qwp == Normal(direct.params.Qwp, 4 * Nuclere.WeakChargeSM.errors.sin2theta_W)
    @test direct.priors.Qwn == Dirac(direct.params.Qwn)
    @test sm.priors.sin2theta_W == Normal(sm.params.sin2theta_W, Nuclere.WeakChargeSM.errors.sin2theta_W)
    @test cv.priors.CVu isa Uniform && cv.priors.CVd isa Uniform
    @test F((Qwp=0.0, Qwn=0.0)) == zeros(length(grid))
    @test !haskey(direct.params, :mN_p) && !haskey(direct.params, :mN_n)
    @test direct.params.mN == (direct.data[1].params.value + direct.data[2].params.value) / 2
    @test F((mN=2.0,)) == F((;))
    mass_prior = Assembly.build_priors(direct.params, (mN=1e-6,))
    mass = Assembly.set_poi(direct, [:mN]; priors=mass_prior)
    @test mass.priors == mass_prior
    @test mass.method(grid)((mN=mass.params.mN + 1e-6,))[2] != F((;))[2]
    @test Assembly.set_poi(mass, [:mN]).priors.mN == Uniform(-1, 1)
    @test_throws KeyError Assembly.set_poi(direct, [:mN_p]; priors=(mN_p=Normal(),))
    restored = Assembly.set_poi(mass, [:Qwp, :Qwn, :r2Ep])
    @test restored.priors == NamedTuple{(:Qwp, :Qwn, :r2Ep)}(direct.priors)
    @test restored.method(grid)((Qwp=0.2,)) == F((Qwp=0.2,))
    nuclear = Assembly.set_poi(restored, [:M_plus_133Cs_term_1])
    @test nuclear.method(grid)((M_plus_133Cs_term_1=0.0,))[2] != F((;))[2]
    @test !iszero(ForwardDiff.derivative(s -> Fsm((sin2theta_W=s,))[2], 0.23))

    wider = Assembly.build_priors(sm.params, (sin2theta_W=0.00075,))
    angle = Assembly.set_poi(sm, [:sin2theta_W]; priors=wider)
    @test angle.priors == wider
    @test angle.method(grid)((sin2theta_W=0.23, r2Ep=0.0)) ≈ Fsm((sin2theta_W=0.23,))
    @test angle.method(grid)((;)) ≈ Fsm((;))
    @test Assembly.set_poi(angle, [:sin2theta_W]).priors.sin2theta_W == sm.priors.sin2theta_W
    @test Assembly.set_poi(angle, [:mN]).method(grid)((;)) ≈ Fsm((;))
    @test_throws KeyError Assembly.set_poi(sm, [:Qwp])

    custom = Nuclere.Matchmakers.WeakChargeMatcher(:x, p -> (Qwp=p.x, Qwn=1.0),
        (:Qwp, :Qwn), (x=0.3,), (;), "custom")
    ff = WF.configure("133Cs"; matchmaker=custom)
    @test ff.priors.x isa Uniform
    @test ff.method(grid)((;)) ≈ F((Qwp=0.3, Qwn=1.0))
    @test ff.method(grid)((x=0.4,)) ≈ F((Qwp=0.4, Qwn=1.0))
    @test all(k -> !(k in ff.poi || haskey(ff.params, k) || haskey(ff.priors, k)), (:Qwp, :Qwn))

    @test ff.method(0.0)((;)) ≈ 1.0

    running = Nuclere.Matchmakers.WeakChargeMatcher(:slope,
        (q2, p) -> (Qwp=-0.075 + p.slope * q2, Qwn=1.0),
        (:Qwp, :Qwn), (slope=0.2,), (;), "")
    dynamic = Assembly.set_poi(WF.configure("133Cs"; matchmaker=running), [:slope])
    points = [0.0 0.1; 0.2 0.3]
    at_grid = dynamic.method(points)
    for slope in (0.2, 0.5)
        expected = map(t -> direct.method(t)((Qwp=-0.075 + slope * t,)), points)
        @test at_grid((; slope)) ≈ expected
    end
    @test dynamic.method(0.1)((;)) ≈ at_grid((slope=0.2,))[1, 2]
    @test !iszero(ForwardDiff.derivative(t -> dynamic.method(t)((;)), 0.1))
    @test !iszero(ForwardDiff.derivative(s -> at_grid((slope=s,))[1, 2], 0.2))
end
