using Base64
using Documenter
using JSON
using Nuclere
using TOML

const ROOT = dirname(@__DIR__)
const GENERATED = joinpath(@__DIR__, "src", "generated")
const REPO = "https://github.com/heerak-banerjee/nuclere.jl"
const REF = get(ENV, "DOCS_REF", "main")
const BLOB = "$REPO/blob/$REF"

function page(name, text)
    path = joinpath(GENERATED, "$name.md")
    mkpath(dirname(path))
    write(path, "```@meta\nEditURL = nothing\n```\n\n", text, "\n")
    return "generated/$name.md"
end

include(joinpath(@__DIR__, "catalog.jl"))
include(joinpath(@__DIR__, "tutorials.jl"))
include(joinpath(@__DIR__, "codemap.jl"))

makedocs(;
    sitename="Nuclere.jl",
    authors="Heerak Banerjee",
    pagesonly=true,
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://heerak-banerjee.github.io/nuclere.jl/",
        edit_link="main",
        collapselevel=1,
        assets=["assets/site.css"],
    ),
    pages=[
        "Overview" => "index.md",
        "Data Catalog" => catalog_page(),
        "MatchMakers" => "matching.md",
        "Form Factors" => "factors.md",
        "Tutorials" => tutorial_pages(),
        "Codemap" => codemap(),
        "Citation" => "citation.md",
        "Tests and Verifications" => "checks.md",
    ],
)

# Pages publishes one site at the repository root, not a deploydocs version tree.
for (dir, _, files) in walkdir(joinpath(@__DIR__, "build"))
    for file in files
        endswith(file, ".html") || continue
        path = joinpath(dir, file)
        html = read(path, String)
        write(path, replace(html, r"""<script src="(?:\.\./)*(?:versions|siteinfo)\.js"></script>""" => ""))
    end
end
