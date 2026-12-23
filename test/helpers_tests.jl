using Distributions: Dirac

@testset "Prior bands" begin
    curve(p) = [1.0, get(p, :slope, 0.0)]
    @test isnothing(Helpers.prior_band(curve, (;)).band)
    @test isnothing(Helpers.prior_band(curve, (slope=Dirac(0.0),)).band)
    priors = (slope=Normal(0, 1),)
    result = Helpers.prior_band(curve, priors; draws=100)
    @test result.nominal == [1.0, 0.0]
    @test result.band.lower[1] == result.band.upper[1] == 1
    @test result.band.lower[2] < 0 < result.band.upper[2]
    @test Helpers.prior_band(curve, priors; draws=100) == result
    @test_throws ArgumentError Helpers.prior_band(curve, priors; draws=0)
    @test_throws ArgumentError Helpers.prior_band(curve, priors; coverage=101)
    @test_throws DomainError Helpers.prior_band(_ -> [missing], priors)
end
