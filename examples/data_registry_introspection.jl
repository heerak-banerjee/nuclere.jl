"""
    data_registry_introspection.jl

Example: pure data-reading operations from the built-in registries.

Shows how to:
1. List available isotopes
2. List available nuclear responses for an isotope
3. Inspect available source/version entries (e.g., DOI/source tags)
4. Read hadronic entries and their source metadata
"""

include("../src/Nuclere.jl")
using .Nuclere

const ROOT = normpath(joinpath(@__DIR__, ".."))
const NUCLEAR_DATA_PATH = joinpath(ROOT, "src", "data", "nuclear_data.toml")
const HADRONIC_DATA_PATH = joinpath(ROOT, "src", "data", "hadronic_data.toml")

Nuclere.load(NuclearData(), NUCLEAR_DATA_PATH)
Nuclere.load(HadronicData(), HADRONIC_DATA_PATH)

println(repeat("=", 72))
println("Nuclere data registry introspection example")
println(repeat("=", 72))

# 1) Isotopes
isotopes = Nuclere.list(NuclearData())
println("\nAvailable isotopes: $(length(isotopes))")
println("First 12 isotopes: ", join(isotopes[1:min(end, 12)], ", "))

# 2) Responses for one isotope
isotope = "133Cs"
responses = Nuclere.list(NuclearData(), isotope)
println("\nResponses available for $isotope: $(length(responses))")
println(join(string.(responses), ", "))

# 3) Source/version entries for this isotope and globally
isotope_versions = Set{Tuple{String,Int}}()
for response in responses
    dataset = Nuclere.fetch(NuclearData(), isotope, response)
    push!(isotope_versions, (dataset.source, dataset.year))
end

println("\nSource/version entries for $isotope:")
for (source, year) in sort!(collect(isotope_versions); by=x -> (x[2], x[1]))
    println("  - $source ($year)")
end

global_versions = Dict{Tuple{String,Int}, Int}()
for iso in isotopes
    for response in Nuclere.list(NuclearData(), iso)
        dataset = Nuclere.fetch(NuclearData(), iso, response)
        key = (dataset.source, dataset.year)
        global_versions[key] = get(global_versions, key, 0) + 1
    end
end

println("\nDistinct nuclear source/version entries across all isotopes:")
for ((source, year), n) in sort!(collect(global_versions); by=x -> (x[1][2], x[1][1]))
    println("  - $source ($year): $n response entries")
end

# 4) Hadronic examples + metadata
u_axial = Nuclere.fetch(HadronicData(), :axial, :quark, :u)
d_axial = Nuclere.fetch(HadronicData(), :axial, :quark, :d)
s_axial = Nuclere.fetch(HadronicData(), :axial, :quark, :s)

println("\nHadronic axial quark entries:")
println("  axial.quark.u -> source=$(u_axial.source), year=$(u_axial.year), coeff=$(u_axial.terms[1].coeff.nominal)")
println("  axial.quark.d -> source=$(d_axial.source), year=$(d_axial.year), coeff=$(d_axial.terms[1].coeff.nominal)")
println("  axial.quark.s -> source=$(s_axial.source), year=$(s_axial.year), coeff=$(s_axial.terms[1].coeff.nominal)")

println("\nDone.")
