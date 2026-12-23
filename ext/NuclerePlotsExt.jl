module NuclerePlotsExt

using Plots
using Nuclere.Assembly: build_priors
using Nuclere.DataRegistry: get_hadronic_data
using Nuclere.Helpers: prior_band, Dirac
import Nuclere.Helpers: plot_prior_band, plot_response_band, plot_ff_band,
                        plot_spin_bands, plot_axial_band

include("../src/helpers/plot_bands.jl")

end
