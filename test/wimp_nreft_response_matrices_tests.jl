using LinearAlgebra

@testset "WIMP AD gradient vs finite differences" begin
    ops = (1, 3, 4, 6, 7, 9)
    settings = (m_chi=50.0, v_rel=0.001, operators=ops, prescription=:hoferichter)
    amp = WIMPNREFTFormFactors.configure_amplitude("133Cs"; settings...)
    f(v) = amp.method(0.001)(WIMPNREFTFormFactors.vector_to_couplings(v, ops))
    c = repeat([0.1, 0.05, 0.02, 0.02, 0.01, 0.01]; inner=2)
    gradient = ForwardDiff.gradient(f, c)
    for i in (1, 2, 5, 6)
        step = zeros(length(c))
        step[i] = 1e-6
        @test gradient[i] ≈ (f(c + step) - f(c - step)) / (2step[i]) rtol=1e-5 atol=1e-7
    end
end

@testset "WIMP operator-pair matrices" begin
    NRFF = WIMPNREFTFormFactors
    iso = "129Xe"
    args = (m_chi=50.0, v_rel=0.001)
    ff = NRFF.configure(iso; args...)
    order = NRFF.coupling_order(NRFF.available_operators(iso))
    @test length(order) == 28
    @test isempty(intersect(order, keys(ff.params)))
    @test_throws ArgumentError ff.method(0.0)((c1_p=1.0,))
    q2 = 0.03
    F = ff.method(q2)((;))
    @test issymmetric(F)
    grid = ff.method([0.0 q2; 0.05 0.1])((;))
    @test size(grid) == (28,28,2,2)
    @test grid[:,:,1,2] == F
    @test grid[1:2,1:2,1,1] ≈ [2916 4050; 4050 5625] rtol=2e-4
    W = WIMPNuclearTensors.w_tensors_at_q2(iso, q2)
    qsq = q2 * DataRegistry.get_hadronic_data("constants.hbarc").params.value^2
    x = qsq / ff.params.mN^2
    μ = args.m_chi * ff.params.mT / (args.m_chi + ff.params.mT)
    v2 = args.v_rel^2 - qsq/(4μ^2)
    @test F[3:4,1:2] ≈ 2π * x/2 * W.PhiPrimePrimeM
    @test F[3:4,3:4] ≈ 2π * (x^2/4 * W.PhiPrimePrime + x*v2/8 * W.SigmaPrime)
    @test F[5:6,5:6] ≈ 2π/16 * (W.SigmaPrime + W.SigmaPrimePrime)
    @test F[7:8,5:6] ≈ 2π*x/8 * W.DeltaSigmaPrime
    @test F[13:14,15:16] ≈ -F[7:8,5:6]
    @test F[5:6,9:10] ≈ 2π*x/16 * W.SigmaPrimePrime
    @test F[27:28,19:20] ≈ -x * F[21:22,19:20]
    @test F[7:8,7:8] ≈ x * F[13:14,13:14]
    @test !iszero(ForwardDiff.derivative(t -> ff.method(t)((;))[1,1], q2))
    @test_throws "133Cs :hoferichter: unavailable Delta" NRFF.configure("133Cs"; args..., operators=(1,5))
    @test_throws "131Xe :hoferichter: unavailable PhiTildePrime required by O12" NRFF.configure(
        "131Xe"; args..., operators=(12,), prescription=:hoferichter)
    @test_throws "133Cs :fitzpatrick: unavailable Anand.OBDM required by O1" NRFF.configure(
        "133Cs"; args..., operators=(1,), prescription=:fitzpatrick)
    @test_throws "29Si :hoferichter: unavailable M.plus, M.minus required by O1" NRFF.configure(
        "29Si"; args..., operators=(1,), prescription=:hoferichter)
    @test_throws ArgumentError NRFF.configure(iso; args..., prescription=:mixed)
    @test 12 in NRFF.available_operators("131Xe")
    @test 5 ∉ NRFF.available_operators(iso; prescription=:hoferichter)
    @test_throws ArgumentError NRFF.configure(iso; args..., operators=(2,))
    @test_throws DomainError NRFF.configure(iso; args..., wimp_spin=0.3)
    @test_throws DomainError NRFF.configure(iso; args..., m_chi=0.0)
    @test_throws DomainError NRFF.configure(iso; args..., v_rel=Inf)
    mixed = @test_logs (:warn, r"v_transverse") ff.method([q2,1.0,q2])((;))
    @test all(ismissing, mixed[:,:,2])
    @test mixed[:,:,1] == mixed[:,:,3] == F
    @test_logs (:warn, r"Rejected WIMP sample") @test ismissing(ff.method(-q2)((;)))
    sampled = Assembly.set_poi(ff, [:m_chi, :v_rel])
    @test_logs (:warn, r"WIMP mass") @test ismissing(sampled.method(q2)((m_chi=-1.0,)))
    @test_logs (:warn, r"v_rel") @test ismissing(sampled.method(q2)((v_rel=NaN,)))
    @test sampled.method(q2)((;)) == F
    @test NRFF.v_transverse_squared(0.001, 0.0004, 10.0) == 0
    @test_throws DomainError NRFF.v_transverse_squared(0.001, nextfloat(0.0004), 10.0)
    @test_throws DomainError NRFF.v_transverse_squared(-0.001, 0.0, 10.0)
    @test_throws DomainError NRFF.v_transverse_squared(0.001, 0.0, 0.0)
    argon = @test_logs (:warn, r"40Ar.*hoferichter") NRFF.configure("40Ar"; args..., operators=(1,4,5))
    @test iszero(argon.method(q2)((;))[3:4,:])
    @test argon.method(q2)((;))[5,5] > 0

    amp = NRFF.configure_amplitude(iso; args..., operators=(1,3))
    c = (c1_p=1.0, c1_n=-0.2, c3_n=0.4)
    v = NRFF.couplings_to_vector(c,(1,3))
    @test amp.method(q2)(c) ≈ dot(v, F[1:4,1:4], v)
    @test_logs (:warn, r"Invalid WIMP coupling") @test ismissing(amp.method(q2)((c1_p=NaN,)))
    orbital = NRFF.configure_amplitude(iso; args..., operators=(4,5))
    sub = F[5:8,5:8]
    @test eigmin(Symmetric(sub)) >= -eps()
    @test orbital.method(q2)((c4_n=1.0,c5_p=-1.0)) >= 0
    @test orbital.method(q2)((c4_n=1.0,)) > 0
    @test_throws ArgumentError amp.method(q2)((c5_p=1.0,))
    @test ForwardDiff.gradient(z -> amp.method(q2)(NRFF.vector_to_couplings(z,(1,3))), v) ≈ 2 * F[1:4,1:4]*v
    mm = QuarkToNucleonMatching(:g, (t,p) -> (c1_p=t*p.g, c1_n=-p.g),
        (:c1_p,:c1_n), (g=0.1,), (;), "test")
    matched = NRFF.configure_amplitude(iso; args..., operators=(1,3), matchmaker=mm)
    varied = Assembly.set_poi(matched, [:g, :Anand_OBDM_129Xe_rho_1])
    @test varied.method(q2)((g=0.5,)) ≈ amp.method(q2)((c1_p=q2/2, c1_n=-0.5))
    @test varied.method(q2)((Anand_OBDM_129Xe_rho_1=0.0,)) != matched.method(q2)((;))
end
