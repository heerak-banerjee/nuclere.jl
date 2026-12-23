@testset "Database and catalog integrity" begin
    catalog = DataRegistry.get_data_versions()
    refs = catalog["bibliography"]
    @test allunique(lowercase.(collect(keys(refs))))
    @test allunique(first(split(record, ',')) for record in values(refs))
    for (doi, record) in refs
        @test startswith(doi, "10.") && occursin("doi = {$doi}", record)
        @test startswith(record, "@article{") && endswith(record, "}")
        @test all(field -> occursin("$field = {", record),
                  ("author", "title", "journal", "year", "volume", "pages"))
    end

    table(label) = TOML.parsefile(joinpath(@__DIR__, "..", catalog[label]["data_file"]))
    nuclear = table("nuclear")
    nuclear_dois = String[]
    for (key, block) in nuclear
        if occursin('.', key)
            @test !isempty(block["parameterisation"]) && !isempty(block["terms"])
            push!(nuclear_dois, block["doi"])
        else
            @test all(k -> haskey(block, k), ("A", "Z", "J", "M", "b"))
        end
    end
    @test length(nuclear) - length(nuclear_dois) == catalog["nuclear"]["isotope_count"] > 0
    @test length(nuclear_dois) == catalog["nuclear"]["response_entry_count"] > 0

    hadronic_dois = String[]
    function scan_hadronic(obj, path)
        if !haskey(obj, "doi")
            for (name, child) in obj
                scan_hadronic(child, isempty(path) ? name : "$path.$name")
            end
            return
        end
        sources = [obj["doi"]; get(obj, "references", String[])]
        @test all(doi -> haskey(refs, doi), sources)
        data = DataRegistry.get_hadronic_data(path)
        @test split(data.bib, '\n') == sources
        if startswith(path, "derived.")
            @test isempty(data.params) && !haskey(obj, "coeff")
            return
        end
        push!(hadronic_dois, obj["doi"])
        @test !isempty(obj["units"]) && isfinite(obj["coeff"])
        @test data.params.value == obj["coeff"]
        @test get(data.errors, :error, nothing) == get(obj, "err", nothing)
        @test 0 <= get(obj, "err", 0) < Inf
    end
    scan_hadronic(table("hadronic"), "")
    @test length(hadronic_dois) == catalog["hadronic"]["entry_count"] > 0

    for (label, dois) in (("nuclear", nuclear_dois), ("hadronic", hadronic_dois))
        blocks = catalog[label]["versions"]
        @test allunique(v["id"] for v in blocks)
        @test allunique(v["doi"] for v in blocks)
        @test issubset(dois, [v["doi"] for v in blocks])
        for v in blocks
            @test all(k -> !isempty(v[k]), ("id", "authors", "source", "method", "assumptions"))
            @test occursin("year = {$(v["year"])}", refs[v["doi"]])
            @test count(==(v["doi"]), dois) == v["entry_count"]
        end
    end
end
