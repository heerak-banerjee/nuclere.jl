@testset "Charge amplitude" begin
    ff = ChF.configure("133Cs")
    q2 = [0.0 0.1; 0.2 0.3]
    @test ff isa FormFactor
    @test ff.method(0.0)((;)) ≈ 1
    @test ff.method(q2)((;)) ≈ map(t -> ff.method(t)((;)), q2)
    @test !iszero(ForwardDiff.derivative(t -> ff.method(t)((;)), 0.1))
    @test !iszero(ForwardDiff.derivative(k -> ff.method(0.1)((kappa_n=k,)), ff.params.kappa_n))
    varied = Assembly.set_poi(ff, [:M_plus_133Cs_term_0])
    @test varied.method(0.0)((M_plus_133Cs_term_0=135.0,)) ≈ 56/55
end

@testset "Charge radius matching" begin
    direct = ChF.configure("133Cs")
    q2 = [0.0 0.1; 0.2 0.3]
    ff = ChF.configure("133Cs"; matchmaker=ChF.ProtonRadius())
    @test count(d -> d.tag == "radii.proton", ff.data) == 1
    @test !haskey(ff.params, :r2Ep) && :rp in ff.poi
    @test ff.method(q2)((;)) ≈ direct.method(q2)((;))
    @test ff.method(q2)((rp=0.9,)) ≈ direct.method(q2)((r2Ep=0.9^2,))
    running = ChF.ChargeMatching((:slope,), (t, p) -> (r2Ep=0.7 + p.slope*t,),
                                 (:r2Ep,), (slope=0.1,), (;), "", Nuclere.Data[])
    matched = ChF.configure("133Cs"; matchmaker=running)
    @test matched.method(q2)((slope=0.3,)) ≈ map(t -> direct.method(t)((r2Ep=0.7 + 0.3*t,)), q2)
    @test_throws ArgumentError ChF.configure("133Cs"; matchmaker=WeakChargeSM)
end

@testset "Scalar charges and matching" begin
    iso = "129Xe"
    ff = ScalarFormFactor.configure(iso)
    mm = ScalarChargeDirect()
    matched = ScalarFormFactor.configure(iso; matchmaker=mm)
    @test matched isa FormFactor
    @test all(k -> !haskey(matched.params, k), mm.target)
    @test matched.method(0.0)((;)) == 0
    @test ff.method(0.0)((fp=1.0, fn=2.0)) ≈ 54 + 2*75
    response(tag, t) = NuclearResponse.get_nuclear_response(iso, tag).method(t)
    @test ff.method(0.1)((fpi_theta=1.0,)) ≈ 2 * response("FPi", 0.1) + response("FEb", 0.1)
    p = mm.params
    value(tag) = DataRegistry.get_hadronic_data(tag).params.value
    @test p.mPi ≈ (2 * value("masses.pion.charged") + value("masses.pion.neutral"))/3
    c = (CSu=0.6, CSd=-0.2, CSs=0.7, CSg_prime=0.03)
    g = mm.rules(0.2, c)
    t = -0.2 * value("constants.hbarc")^2
    shift = t * ((0.2 - 0.4 * p.xi_ud)*p.sigma_dot + 0.7 * p.sigma_s_dot)
    for (charge, u, d) in ((g.fp, p.fu_p, p.fd_p), (g.fn, p.fu_n, p.fd_n))
        @test charge ≈ p.mN*(0.6u - 0.2d + 0.7p.fs - (8π/9)*0.03*(1-u-d-p.fs)) + shift
    end
    @test g.fpi ≈ p.mPi*(0.6 * 0.315 - 0.2 * 0.685 + 8π/9*0.03)
    @test mm.errors.xi_ud / 2 == 0.014
    varied_xi = mm.rules(0.2, (CSu=1.0, xi_ud=0.4))
    @test varied_xi.fpi ≈ 0.3p.mPi
    @test varied_xi.fp ≈ p.mN*p.fu_p + 0.3t*p.sigma_dot
    @test g.fpi_theta ≈ -p.mPi*8π/9*0.03
    q2 = [0.0 0.1; 0.2 0.3]
    @test matched.method(q2)(c) ≈ map(x -> ff.method(x)(mm.rules(x,c)), q2)
    @test !iszero(ForwardDiff.derivative(x -> matched.method(x)(c), 0.1))
    @test !iszero(ForwardDiff.derivative(x -> matched.method(0.1)((CSu=x,)), 0.0))
    varied = Assembly.set_poi(matched, [:CSu, :mPi])
    @test varied.method(0.1)((CSu=1.0, mPi=2 * p.mPi,)) != varied.method(0.1)((CSu=1.0,))
    @test_throws ErrorException ScalarFormFactor.configure("133Cs")
    one = ScalarFormFactor.configure("133Cs"; include_two_body=false,
        matchmaker=ScalarChargeDirect(; include_two_body=false))
    @test !haskey(one.params, :mPi)
    @test one.method(0.0)(c) ≈ 55 * mm.rules(0.0,c).fp + 78 * mm.rules(0.0,c).fn
end
