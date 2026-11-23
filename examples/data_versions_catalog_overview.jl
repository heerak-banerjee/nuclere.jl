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

chiral = catalog["chiral_eft4dm"]
println("\nChiral EFT fit tables")
println("  version: ", chiral["version_id"])
println("  directory: ", chiral["data_dir"])
println("  datasets: ", chiral["dataset_count"])

counts = Dict{String,Int}()
for d in chiral["datasets"]
    tag = d["channel_tag"]
    counts[tag] = get(counts, tag, 0) + 1
end
println("  channel counts:")
for tag in sort(collect(keys(counts)))
    println("    ", tag, " => ", counts[tag])
end

println("\nDone.")
