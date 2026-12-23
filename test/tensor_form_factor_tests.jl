@testset "Tensor form factors" begin
    iso = "129Xe"
    grid = [0.0 0.1; 0.2 0.3]
    mm = TensorChargeDirect()
    value(tag) = DataRegistry.get_hadronic_data(tag).params.value
    u, d = value("tensor.proton.u.1"), value("tensor.proton.d.1")
    @test mm.rules((CTu=1.0,)) == (gT_p=u, gT_n=d)
    @test mm.rules((CTd=1.0,)) == (gT_p=d, gT_n=u)
    strange = value("tensor.strange.1")
    @test mm.rules((CTs=1.0,)) == (gT_p=strange, gT_n=strange)
    @test mm.rules((CTs=1.0, Ts=0.01)) == (gT_p=0.01, gT_n=0.01)
    c = (CTu=0.4, CTd=-0.3, CTs=0.1)
    for (channel, tag, norm) in ((:transverse, "SigmaPrime", 8π),
                                 (:longitudinal, "SigmaPrimePrime", 32π))
        direct = TensorFormFactor.configure(iso, channel)
        matched = TensorFormFactor.configure(iso, channel; matchmaker=mm)
        @test direct isa FormFactor
        @test !haskey(matched.params, :rA2)
        @test all(k -> !haskey(matched.params, k), mm.target)
        @test all(d -> d in matched.data, mm.data)
        @test matched.method(grid)((;)) == zeros(size(grid))
        # For J = 1/2 the only multipole is L = 1.
        p = NuclearResponse.get_nuclear_response(iso, "$tag.p.L1").method.(grid)
        n = NuclearResponse.get_nuclear_response(iso, "$tag.n.L1").method.(grid)
        @test direct.method(grid)((gT_p=1.2, gT_n=-0.3)) ≈ norm .* (1.2 .* p .- 0.3 .* n).^2
        @test matched.method(grid)(c) ≈ direct.method(grid)(mm.rules(c))
        @test !iszero(ForwardDiff.derivative(t -> matched.method(t)(c), 0.1))
        restricted = Assembly.set_poi(matched, [:CTu])
        @test restricted.method(grid)(c) ≈ matched.method(grid)((CTu=c.CTu,))
        @test !iszero(ForwardDiff.derivative(x -> restricted.method(0.1)((CTu=x,)), 1.0))
    end
    @test_throws ErrorException TensorFormFactor.configure("40Ar", :transverse)
    @test_throws ArgumentError TensorFormFactor.configure(iso, :longitudinal; matchmaker=AxialChargeSM())
end
