using LinearAlgebra

@testset "Nuclear W and normalized bilinears" begin
    w = WIMPNuclearTensors.configure("129Xe")
    @test w isa FormFactor
    @test !any(k -> k in keys(w.params), (:v_rel, :m_chi, :c1_p))
    W = w.method(0.0)((;))
    norm_factor = 2π
    @test norm_factor * W.M ≈ [54^2 54*75; 54*75 75^2] rtol=2e-4
    @test only(w.data).tag == "129Xe.Anand.OBDM"
    @test sum(W.M)/4 ≈ 662.0513124596586
    @test sum(W.PhiPrimePrimeM)/4 ≈ -112.79562567981989
    @test sum(W.SigmaPrime)/4 ≈ 0.020808872289191243
    @test sum(W.Delta)/4 ≈ 0.0011820311074370736
    @test sum(W.DeltaSigmaPrime)/4 ≈ -0.004959509487490609
    @test W.DeltaSigmaPrime[1,2] ≈ -0.0216622 rtol=1e-5
    @test W.SigmaPrime ≈ 2 * W.SigmaPrimePrime rtol=2e-5
    @test_logs (:warn, r"Rejected WIMP sample") @test ismissing(w.method(-0.01)((;)))
    @test_logs (:warn, r"Rejected WIMP sample") @test ismissing(w.method(NaN)((;)))
    @test haskey(WIMPNuclearTensors.w_tensors_at_q2("29Si",0.0),:Delta)
    q2 = 0.1
    xe = NuclearResponse.get_nuclear_response("131Xe","Anand.OBDM")
    y = q2 * xe.params.Anand_OBDM_131Xe_b^2 / 4
    fit = evalpoly(y, (0.047689697659013076,-0.1474884515100577,0.17477880693068024,
        -0.10279016453142593,0.03326116166119734,-0.005982810234444755,
        0.0005520304993181702,-0.000020526606880820276,2.561332445831225e-7))
    @test sum(xe.method(q2).PhiTildePrime)/4 ≈ exp(-2y) * fit
    ho = WIMPNuclearTensors.configure("129Xe"; prescription=:hoferichter)
    @test all(d -> occursin("PhysRevD",d.bib),ho.data)
    @test !haskey(ho.method(q2)((;)),:Delta)
    @test norm_factor * ho.method(0.0)((;)).PhiPrimePrimeM ≈ [-10.32809, -15.79831] * [54 75]
    cs = @test_logs (:warn, r"133Cs.*hoferichter") WIMPNuclearTensors.configure("133Cs").method(q2)((;))
    response(n, L) = NuclearResponse.get_nuclear_response("133Cs", "SigmaPrime.$n.L$L").method(q2)
    @test cs.SigmaPrime[1,2] ≈ 4sum(response("p", L)*response("n", L) for L in 1:2:7)
    @test !haskey(cs, :Delta)
end
