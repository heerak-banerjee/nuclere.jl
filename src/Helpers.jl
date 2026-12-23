"""Density reduction and prior bands. Load `Plots` to enable rendering."""
module Helpers

using ..Nuclere: NuclearResponseParameterization
using Distributions: Dirac
using Random: Xoshiro
using Statistics: quantile

export AnandDensity, prior_band, plot_prior_band, plot_response_band,
       plot_ff_band, plot_spin_bands, plot_axial_band

include("helpers/anand_density.jl")

"""
    prior_band(evaluate, priors; draws=1000, coverage=90, rng=Xoshiro(42))

Evaluate one vector per prior draw. Return the nominal curve and pointwise
central interval and median, or `nothing` for the band if all inputs are fixed.
"""
function prior_band(evaluate, priors::NamedTuple; draws::Integer=1000, coverage=90, rng=Xoshiro(42))
    draws > 0 || throw(ArgumentError("draws must be positive"))
    0 < coverage < 100 || throw(ArgumentError("coverage must be a percentage between 0 and 100"))
    function curve(inputs)
        values = evaluate(inputs)
        all(x -> !ismissing(x) && isfinite(x), values) ||
            throw(DomainError(inputs, "Cannot plot missing or non-finite samples"))
        return values
    end
    nominal = curve((;))
    all(d -> d isa Dirac, priors) && return (; nominal, band=nothing)
    samples = stack(curve(map(d -> rand(rng, d), priors)) for _ in 1:draws)
    tail = (1 - coverage / 100) / 2
    bounds = stack(quantile(row, [tail, 0.5, 1-tail]) for row in eachrow(samples))
    lower, median, upper = eachrow(bounds)
    return (; nominal, band=(; lower, median, upper))
end

"""Plot a vector-valued evaluator against an explicit grid with pointwise prior bands."""
function plot_prior_band end
"""Plot a bare scalar nuclear response at momenta `q` in GeV."""
function plot_response_band end
"""Plot the squared magnitude of a form factor at momenta `q` in GeV."""
function plot_ff_band end
"""Plot S00, S01 and S11 at momenta `q` in GeV."""
function plot_spin_bands end
"""Plot the axial form factor without squaring it again, for `q` in GeV."""
function plot_axial_band end

end
