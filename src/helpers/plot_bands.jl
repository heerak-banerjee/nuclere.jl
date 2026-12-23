function momentum_squared(q)
    hbarc = get_hadronic_data("constants.hbarc").params.value
    return (q ./ hbarc).^2
end

function prior_panel(evaluate, priors, q, title; draws=1000, coverage=90,
                     xlabel="Momentum transfer q (GeV)", ylabel="", yscale=:identity)
    (; nominal, band) = prior_band(evaluate, priors; draws, coverage)
    p = plot(; xlabel, ylabel, yscale, title, legend=:topright, minorgrid=true,
             bottom_margin=6Plots.mm, top_margin=3Plots.mm)
    if isnothing(band)
        return plot!(p, q, nominal; color=:darkblue, linewidth=2.5, label="Nominal")
    end
    plot!(p, q, band.lower; fillrange=band.upper, fillalpha=0.3, color=:steelblue,
          linewidth=0, label="$coverage% prior band")
    plot!(p, q, band.median; color=:darkblue, linewidth=2.5, label="Prior median")
    plot!(p, q, nominal; color=:red, linewidth=2, linestyle=:dash, label="Nominal")
end

function with_fixed_inputs(p, params, priors; height=550)
    fixed = [k for k in keys(params) if !haskey(priors, k) || priors[k] isa Dirac]
    isempty(fixed) && return p
    steel = Plots.RGBA(0.27, 0.34, 0.40, 0.55)
    listing = plot(; framestyle=:none, grid=false, legend=false,
                   xlims=(0, 1), ylims=(0, length(fixed) + 2))
    annotate!(listing, 0.02, length(fixed) + 1, text("Fixed parameters", 10, :left, steel))
    for (i, key) in enumerate(fixed)
        label = "$key = $(params[key])"
        annotate!(listing, 0.02, length(fixed) + 1 - i, text(label, 8, :left, steel))
    end
    plot(listing, p; layout=grid(1, 2, widths=[0.32, 0.68]),
         size=(1320, max(height, 18 * (length(fixed) + 2))))
end

function plot_prior_band(evaluate, params, priors, q, title; show_fixed=true, kwargs...)
    p = prior_panel(evaluate, priors, q, title; kwargs...)
    return show_fixed ? with_fixed_inputs(p, params, priors) : p
end

function plot_response_band(response, q, title; kwargs...)
    q2 = momentum_squared(q)
    errors = (; (k => e for (k, e) in pairs(response.errors) if !isnothing(e) && !iszero(e))...)
    priors = build_priors(response.params, errors)
    evaluate(inputs) = response.method.(q2, Ref(inputs))
    plot_prior_band(evaluate, response.params, priors, q, title; ylabel="Bare nuclear response", kwargs...)
end

function plot_ff_band(ff, q, title; kwargs...)
    at_grid = ff.method(momentum_squared(q))
    plot_prior_band(p -> abs2.(at_grid(p)), ff.params, ff.priors, q, title;
                    ylabel="|F_W(q²)|²", yscale=:log10, kwargs...)
end

function plot_spin_bands(spin, q, title; draws=1000, coverage=90)
    at_grid = spin.method(momentum_squared(q))
    panels = map((:S00, :S01, :S11)) do component
        priors = component == :S00 ? Base.structdiff(spin.priors, NamedTuple{(:rA2,)}) : spin.priors
        prior_panel(p -> at_grid(p)[component], priors, q, "$title — $component";
                    draws, coverage, ylabel=String(component), yscale=component == :S01 ? :identity : :log10)
    end
    with_fixed_inputs(plot(panels...; layout=(3, 1)), spin.params, spin.priors; height=1100)
end

function plot_axial_band(ff, q, title; kwargs...)
    plot_prior_band(ff.method(momentum_squared(q)), ff.params, ff.priors, q, title;
                    ylabel="F_A(q²)", yscale=:log10, kwargs...)
end
