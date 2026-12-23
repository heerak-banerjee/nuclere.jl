using LinearAlgebra: dot

@testset "WIMP NREFT high-energy matching" begin
    @test isdefined(Main.Nuclere, :WIMPNREFTMatching)

    @testset "spin-0 uncharged universal mapping" begin
        params = (
            h1=1.0, h2=0.0, h3=0.0, h4=0.0,
            g1=2.0, g4=0.0, mphi=4.0, mG=3.0,
        )
        mm = WIMPNREFTMatching.configure(;
            wimp_spin=0,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=params,
        )
        c = mm.rules(0.0, (m_chi=1.0,))
        value(tag) = DataRegistry.get_hadronic_data(tag).params.value
        mN = (value("masses.nucleon.proton")+value("masses.nucleon.neutron"))/2
        for (n,actual) in (("proton",c.c1_p),("neutron",c.c1_n))
            f = [value("scalar.$n.u"),value("scalar.$n.d"),value("scalar.strange")]
            light = sum(f ./ [value("masses.quark.$q") for q in ("u","d","s")])
            heavy = sum(1/value("masses.quark.$q") for q in ("c","b","t"))
            @test actual ≈ mN*(light+2/27*(1-sum(f))*heavy)*2/16
        end
        @test c.c10_p == 0
        @test c.c10_n == 0
        scalar = ScalarChargeDirect()
        quark = WIMPNREFTMatching.configure(terms=:VII_1, params=(g1=2., mphi=4.))
        mu, mc = value("masses.quark.u"), value("masses.quark.c")
        for u in (scalar.params.fu_p, 0.03)
            w = quark.rules(0., (m_chi=1., h1_u=mu, h1_c=mc, fu_p=u))
            s = scalar.rules(0., (CSu=1., CSg_prime=-1/(12π), fu_p=u))
            @test w.c1_p * 16/2 ≈ s.fp
            @test w.c1_n * 16/2 ≈ s.fn
        end
    end

    @testset "Indexed quark reductions" begin
        U, N = WIMPNREFTMatching, WIMPNREFTFormFactors
        @test_throws ArgumentError U.configure(terms=(:VII_1,:VIII_1),params=(mphi=5.,))
        @test_throws ArgumentError U.configure(wimp_spin=0,mediator_spin=1,mediator_charge=:charged)
        @test_throws ArgumentError U.configure(terms=(:VIII_5,:VIII_5),params=(mG=10.,))
        ps = U.configure(terms=:VII_2,params=(mphi=4.,g1=1.))
        charges = ps.rules(0.,(m_chi=50.,h2_u=1.,h2_c=1.))
        @test charges.c10_p ≈ (110.55-0.3952/1.273)/16
        @test charges.c10_n ≈ (-108.03-0.0357/1.273)/16
        charged = U.configure(terms=(:IX_6,:IX_7,:IX_10),params=(mPhi=2.,))
        c = charged.rules(0.,(m_chi=50.,l1_u=1.,l2_u=1+im))
        @test c.c12_p ≈ -2im*charged.params.Tu_p
        @test c.c7_p ≈ charged.params.Delta_u_p/4
        @test c.c8_n ≈ 1/4
        @test c.c9_p ≈ c.c8_p - c.c7_p*0.5*(DataRegistry.get_hadronic_data("masses.nucleon.proton").params.value +
            DataRegistry.get_hadronic_data("masses.nucleon.neutron").params.value)/50
        vm = U.configure(terms=(:IX_16,:IX_17,:IX_18),params=(mV=2.,))
        v = vm.rules(0.,(m_chi=50.,d1_d=1.,d2_d=1.))
        @test v.c8_p ≈ -1/8
        @test v.c7_p ≈ vm.params.Delta_d_p/8
        @test v.c4_p ≈ -vm.params.Delta_d_p/4
    end

    @testset "Spin-one matching and particle responses" begin
        U, N = WIMPNREFTMatching, WIMPNREFTFormFactors
        args = (m_chi=50.,v_rel=0.001)
        t = 0.03
        mm = U.configure(terms=(:X_5,:X_7,:X_8,:X_10),params=(mG=10.,))
        @test mm isa MatchMaker
        @test mm.operators == (4,5,6,14,17,18)
        @test_throws ArgumentError N.configure("129Xe";args...,matchmaker=mm,wimp_spin=1//2)
        @test_throws ArgumentError N.configure("129Xe";args...,operators=(17,))
        @test_throws ArgumentError N.configure_amplitude("129Xe";args...,matchmaker=mm,operators=(4,5,6))
        @test_throws "required by O17" N.configure("133Cs";args...,wimp_spin=1,operators=(17,),prescription=:hoferichter)
        amp = N.configure_amplitude("129Xe";args...,matchmaker=mm)
        @test !haskey(amp.params,:c4_p) && !haskey(amp.params,:mX)
        @test allunique(d.tag for d in amp.data)
        @test any(d -> d.tag == "axial.quark.u",amp.data)
        uv = (b6=1+2im,b7=0.5,h3_u=1.,h4_u=1.)
        mN = amp.params.mN
        qsq = t*DataRegistry.get_hadronic_data("constants.hbarc").params.value^2
        x = qsq/mN^2
        c = mm.rules(t,merge(uv,(m_chi=50.,)))
        @test abs(c.c4_p+x*c.c6_p) < 1e-18
        @test c.c17_p ≈ -16*mN/5000
        @test c.c18_p ≈ 8*mN*mm.params.Delta_u_p/5000
        F = N.configure("129Xe";args...,matchmaker=mm).method(t)((;))
        z = N.couplings_to_vector(c,mm.operators)
        @test amp.method(t)(uv) ≈ real(dot(z,F,z))
        varied = Assembly.set_poi(amp,[:m_chi,:mG,:b6,:b7,:h3_u,:h4_u])
        @test_logs (:warn,r"mG mass") @test ismissing(varied.method(t)(merge(uv,(mG=0.,))))
        @test varied.method(t)(merge(uv,(m_chi=100.,))) != amp.method(t)(uv)
        @test isfinite(ForwardDiff.derivative(a -> amp.method(t)(merge(uv,(h3_u=a,))),1.))
        W = WIMPNuclearTensors.w_tensors_at_q2("129Xe",t)
        matrix = N.configure("129Xe";args...,wimp_spin=1,operators=(10,14,17,18))
        A = matrix.method(t)((;))/(2π)
        mu = inv(1/50+1/matrix.params.mT)
        v2 = args.v_rel^2-qsq/(4mu^2)
        @test A[3:4,3:4] ≈ x*v2/12*W.SigmaPrime
        @test A[5:6,5:6] ≈ x/6*(v2*W.M+x*W.Delta)
        @test A[7:8,7:8] ≈ x/24*(W.SigmaPrime+2W.SigmaPrimePrime)
        @test A[1:2,7:8] ≈ x/12*W.SigmaPrimePrime
        charged = U.configure(wimp_spin=1,mediator_spin=1//2,mediator_charge=:charged,params=(mQ=5.,))
        y = (y3_u=1.,y4_u=im)
        d = charged.rules(t,merge(y,(m_chi=50.,)))
        @test d.c12_p == d.c18_p == -2d.c11_p != 0
        @test N.configure_amplitude("129Xe";args...,matchmaker=charged).method(t)(y) > 0
    end

    @testset "spin-0 charged complex phase mapping" begin
        params = (
            y1=1.0 + 0.0im, y2=0.0 + 1.0im,
            mQ=2.0,
        )
        mm = WIMPNREFTMatching.configure(;
            wimp_spin=0,
            mediator_charge=:charged,
            hadronic_mode=:universal,
            params=params,
        )
        c = mm.rules(0.0, (m_chi=5.0,))
        @test c.c1_p == 0
        @test c.c1_n == 0
        @test c.c10_p != 0
        @test c.c10_n != 0
    end

    @testset "spin-1/2 uncharged and response integration" begin
        params = (
            h1=0.4, h2=0.0, h3=0.1, h4=0.0,
            lambda1=1.1, lambda2=0.0, lambda3=0.2, lambda4=0.0,
            mphi=3.0, mG=7.0,
        )
        mm = WIMPNREFTMatching.configure(;
            wimp_spin=1//2,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=params,
        )
        q2 = 1e-3 / DataRegistry.get_hadronic_data("constants.hbarc").params.value^2
        c = mm.rules(q2, (m_chi=50.0,))
        @test c.c1_p != 0
        @test c.c1_n != 0
        @test c.c10_p == 0
        @test c.c10_n == 0

        # Integration with WIMP response matrix pipeline.
        ff = WIMPNREFTFormFactors.configure("131Xe"; matchmaker=mm, m_chi=50.0, v_rel=0.001)
        v = WIMPNREFTFormFactors.couplings_to_vector(c, mm.operators)
        @test dot(v, ff.method(q2)((;)), v) > 0
    end

    @testset "spin-1 uncharged includes c17/c18" begin
        params = (
            h1=0.0, h2=0.0, h3=0.2, h4=0.3,
            b1=0.0, b5=0.0, b6=0.1 + 0.2im, b7=0.3 + 0.4im,
            mphi=4.0, mG=6.0,
        )
        mm = WIMPNREFTMatching.configure(;
            wimp_spin=1,
            mediator_charge=:uncharged,
            hadronic_mode=:universal,
            params=params,
        )
        q2 = 0.02 / DataRegistry.get_hadronic_data("constants.hbarc").params.value^2
        c = mm.rules(q2, (m_chi=30.0,))
        @test c.c17_p != 0
        @test c.c17_n != 0
        @test c.c18_p != 0
        @test c.c18_n != 0
    end

    @testset "quark-level hadronic convolution path works" begin
        params = (
            h1_u=1.0, h1_d=0.0, h1_s=0.0, h1_c=0.0, h1_b=0.0, h1_t=0.0,
            h2_u=0.0, h2_d=0.0, h2_s=0.0, h2_c=0.0, h2_b=0.0, h2_t=0.0,
            h3_u=0.0, h3_d=0.0, h4_u=0.0, h4_d=0.0, h4_s=0.0,
            g1=1.0, g4=0.0, mphi=10.0, mG=1.0,
        )
        mm = WIMPNREFTMatching.configure(;
            wimp_spin=0,
            mediator_charge=:uncharged,
            hadronic_mode=:quark,
            params=params,
        )
        c = mm.rules(0.0, (m_chi=1.0,))
        @test c.c1_p != 0
        @test c.c1_n != 0
    end

    @testset "matching kinematics and rejection logging" begin
        @test_throws DomainError WIMPNREFTMatching.configure(terms=:VII_1, params=(mphi=0.0,))
        mm = WIMPNREFTMatching.configure(terms=:X_5, params=(mG=10.0,))
        @test_throws DomainError mm.rules(-1e-6, (m_chi=50.0,))
        @test_throws DomainError mm.rules(0.0, (m_chi=0.0,))
        amp = WIMPNREFTFormFactors.configure_amplitude("129Xe"; matchmaker=mm, m_chi=50.0, v_rel=0.001)
        @test_logs (:warn, r"Rejected WIMP sample") @test ismissing(amp.method(-1e-6)((;)))
        @test occursin("q2_fm2", last(Nuclere.get_runtime_log()).message)
    end
end
