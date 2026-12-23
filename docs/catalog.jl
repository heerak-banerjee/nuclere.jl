doi_link(d) = "[$d](https://doi.org/$d)"

function catalog_page()
    catalog = DataRegistry.get_data_versions()
    nuclear, hadronic = catalog["nuclear"], catalog["hadronic"]
    io = IOBuffer()
    print(io, """
    # Data Catalog

    **$(nuclear["isotope_count"]) isotopes · $(nuclear["response_entry_count"]) responses · $(hadronic["entry_count"]) independent inputs · $(length(catalog["bibliography"])) publications**

    This page is built from the [version catalog]($BLOB/src/data/data_versions_catalog.toml)
    and the two numerical tables in the same checkout. Counts use the primary
    DOI. A zero means metadata only; supporting papers are not extra samples.

    ## Find a response

    ```@example registry
    using Nuclere
    D = DataRegistry
    filter(iso -> endswith(iso, "Xe"), D.list_isotopes())
    ```

    ```@example registry
    D.get_isotope_info("129Xe")
    D.list_responses("129Xe", "M.")
    ```

    Batch requests read a table once and keep input order. Use a full tag
    to retrieve coefficients, not the short channel name used for browsing.

    ```@example registry
    a, b = D.get_nuclear_data(["129Xe.M.plus", "129Xe.M.minus"])
    u = D.get_hadronic_data("axial.quark.u")
    (a.params, b.params, u.params, u.errors, split(u.bib, '\\n'))
    ```

    ## Nuclear coverage

    Each row lists the available families, not a guarantee of every
    multipole or operator. Use `list_responses` to check individual tags.

    Isotope | Z | J | b (fm) | Entries | Response families
    :-- | --: | --: | --: | --: | :--
    """)
    for iso in DataRegistry.list_isotopes()
        info = DataRegistry.get_isotope_info(iso)
        records = DataRegistry.list_responses(iso)
        families = unique(split(r.tag, '.')[2] for r in records)
        println(io, "$iso | $(info.Z) | $(info.J) | $(info.b) | $(length(records)) | $(join(families, ", "))")
    end
    for (label, group) in (("Nuclear", nuclear), ("Hadronic", hadronic))
        println(io, "\n## $label versions\n")
        total = sum(v["entry_count"] for v in group["versions"])
        println(io, "Share of ingested entries by publication:\n\n```@raw html\n<div class=\"nu-sources\">")
        for v in sort(group["versions"]; by=v -> v["entry_count"], rev=true)
            n = v["entry_count"]
            iszero(n) && continue
            source = replace(v["source"], "&"=>"&amp;", "<"=>"&lt;", ">"=>"&gt;")
            println(io, "<label>$source <progress value=\"$n\" max=\"$total\"></progress> $n</label>")
        end
        println(io, "</div>\n```\n")
        for v in group["versions"]
            n = v["entry_count"]
            println(io, "### $(v["source"]) · $n entries\n")
            println(io, "$(join(v["authors"], ", ")) ($(v["year"])) · $(doi_link(v["doi"]))\n")
            println(io, "**Method:** `$(v["method"])`")
            if haskey(v, "response_families")
                println(io, " · `$(v["parameterisation"])` · $(join(v["response_families"], ", "))")
            end
            println(io, "\n$(join(v["assumptions"], "; ")).\n")
            haskey(v, "data_location") && println(io, "$(v["data_location"])\n")
        end
    end
    println(io, "\n## Hadronic inputs\n\nA dash means no reported width. Follow the first DOI for the adopted value and subsequent links for supporting work.\n")
    println(io, "Registry tag | Value | Error | Units | Provenance\n:-- | --: | --: | :-- | :--")
    function visit(block, prefix)
        for key in sort(collect(keys(block)))
            tag = isempty(prefix) ? key : "$prefix.$key"
            entry = block[key]
            if haskey(entry, "doi")
                sources = [entry["doi"]; get(entry, "references", String[])]
                links = join(doi_link.(sources), " · ")
                println(io, "`$tag` | $(get(entry, "coeff", "derived")) | $(get(entry,"err","—")) | $(get(entry,"units","—")) | $links")
            else
                visit(entry, tag)
            end
        end
    end
    visit(TOML.parsefile(joinpath(ROOT, hadronic["data_file"])), "")
    println(io, "\n## Conventions\n\nNumbered references here refer to the [CEνNS paper](https://doi.org/10.1103/PhysRevD.102.074018).\n")
    for (name, description) in sort(collect(hadronic["conventions"]); by=first)
        println(io, "- **$(replace(name, '_' => ' '))**: $description")
    end
    return page("catalog", String(take!(io)))
end
