@testset "database sanity" begin
    nuclear_path = joinpath(@__DIR__, "../src/data/nuclear_data.toml")
    hadronic_path = joinpath(@__DIR__, "../src/data/hadronic_data.toml")
    catalog_path = joinpath(@__DIR__, "../src/data/data_versions_catalog.toml")

    nuclear = TOML.parsefile(nuclear_path)
    hadronic = TOML.parsefile(hadronic_path)
    catalog = TOML.parsefile(catalog_path)

    @test haskey(catalog, "nuclear")
    @test haskey(catalog, "hadronic")

    isotope_keys = [k for k in keys(nuclear) if !occursin(".", k)]
    response_keys = [k for k in keys(nuclear) if occursin(".", k)]

    @test !isempty(isotope_keys)
    @test !isempty(response_keys)

    for key in isotope_keys
        block = nuclear[key]
        @test haskey(block, "A")
        @test haskey(block, "Z")
        @test haskey(block, "J")
        @test haskey(block, "M")
        @test haskey(block, "b")
    end

    uncited_nuclear = String[]
    for key in response_keys
        block = nuclear[key]
        @test haskey(block, "parameterisation")
        @test haskey(block, "terms")
        if !haskey(block, "source") || !haskey(block, "year")
            push!(uncited_nuclear, key)
        end
    end
    @test isempty(uncited_nuclear)

    uncited_hadronic = String[]
    function scan_hadronic(obj, path::Vector{String})
        if obj isa Dict
            if haskey(obj, "terms")
                has_source = haskey(obj, "source")
                has_year = haskey(obj, "year")
                if !(has_source && has_year)
                    push!(uncited_hadronic, join(path, "."))
                end
            end
            for (k, v) in obj
                if v isa Dict
                    scan_hadronic(v, vcat(path, [String(k)]))
                end
            end
        end
    end
    scan_hadronic(hadronic, String[])

    if !isempty(uncited_hadronic)
        @warn "Uncited hadronic entries found (missing source/year)." count=length(uncited_hadronic) entries=uncited_hadronic
    end

    @test haskey(catalog["nuclear"], "versions")
    @test haskey(catalog["hadronic"], "versions")

    function check_version_block(blocks, label)
        for v in blocks
            @test haskey(v, "id")
            @test haskey(v, "authors")
            @test haskey(v, "source")
            @test haskey(v, "doi")
            @test haskey(v, "year")
            @test haskey(v, "method")
            @test haskey(v, "assumptions")
            @test v["year"] isa Integer
            @test v["authors"] isa Vector

            if v["doi"] == "unknown" || v["year"] == 0
                @warn "Catalog version has incomplete citation metadata." dataset=label id=v["id"] source=v["source"] doi=v["doi"] year=v["year"]
            end
        end
    end

    check_version_block(catalog["nuclear"]["versions"], "nuclear")
    check_version_block(catalog["hadronic"]["versions"], "hadronic")
end
