"""
    data_versions_catalog_overview.jl

Example: inspect the version catalog for available nuclear, hadronic, and
fit-table datasets tracked in the repository.
"""

using TOML

catalog_path = joinpath(@__DIR__, "..", "src", "data", "data_versions_catalog.toml")
catalog = TOML.parsefile(catalog_path)

println(repeat("=", 72))
println("Nuclere data versions catalog overview")
println(repeat("=", 72))

println("\nCatalog schema: ", catalog["meta"]["schema"])

nuclear = catalog["nuclear"]
println("\nNuclear data")
println("  file: ", nuclear["data_file"])
println("  isotopes: ", nuclear["isotope_count"])
println("  response entries: ", nuclear["response_entry_count"])
for v in nuclear["versions"]
    ingestion = get(v, "ingestion", "repository")
    println("  - ", v["id"], " | ", v["source"], " (", v["year"], "), entries=", v["entry_count"], ", ingestion=", ingestion)
end

hadronic = catalog["hadronic"]
println("\nHadronic data")
println("  file: ", hadronic["data_file"])
println("  entries: ", hadronic["entry_count"])
for v in hadronic["versions"]
    ingestion = get(v, "ingestion", "repository")
    println("  - ", v["id"], " | ", v["source"], ", entries=", v["entry_count"], ", ingestion=", ingestion)
end

prd99 = only(filter(v -> v["source"] == "PhysRevD.99.055031", nuclear["versions"]))
println("\nPRD99.055031 ingestion")
println("  source: ", prd99["source"])
println("  doi: ", prd99["doi"])
println("  response entries in registry: ", prd99["entry_count"])
println("  helper notebook: ", get(prd99, "auxiliary_material", "none"))
println("  helper role: ", get(prd99, "auxiliary_material_role", "none"))

source_counts = Dict{String,Int}()
for (k, block) in TOML.parsefile(joinpath(@__DIR__, "..", "src", "data", "nuclear_data.toml"))
    occursin(".", k) || continue
    src = get(block, "source", "unknown")
    source_counts[src] = get(source_counts, src, 0) + 1
end
println("  source entry counts from nuclear_data.toml:")
for src in sort(collect(keys(source_counts)))
    println("    ", src, " => ", source_counts[src])
end

println("\nDone.")
