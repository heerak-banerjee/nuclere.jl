using Documenter
using Literate
using Nuclere

const DOCS_DIR = @__DIR__
const SRC_DIR = joinpath(DOCS_DIR, "src")
const GENERATED_EXAMPLES_DIR = joinpath(SRC_DIR, "generated", "examples")

const EXAMPLE_SCRIPTS = [
    "coupling_level_interfaces.jl",
    "data_registry_introspection.jl",
    "data_versions_catalog_overview.jl",
    "wimp_nreft_response_matrices.jl",
    "wimp_nreft_autodiff_examples.jl",
]

mkpath(GENERATED_EXAMPLES_DIR)

for script in EXAMPLE_SCRIPTS
    input_path = joinpath(DOCS_DIR, "..", "examples", script)
    Literate.markdown(input_path, GENERATED_EXAMPLES_DIR; documenter=false, execute=false, credit=false)
end

makedocs(;
    modules=[Nuclere],
    sitename="Nuclere.jl",
    authors="Heerak Banerjee",
    clean=true,
    checkdocs=:none,
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://heerak-banerjee.github.io/nuclere.jl/",
        edit_link="main",
    ),
    pages=[
        "Home" => "index.md",
        "Quick Start" => "quickstart.md",
        "Examples" => [
            "Overview" => "examples.md",
            "Coupling-level interfaces" => "generated/examples/coupling_level_interfaces.md",
            "Data registry introspection" => "generated/examples/data_registry_introspection.md",
            "Data version catalog overview" => "generated/examples/data_versions_catalog_overview.md",
            "WIMP NREFT response matrices" => "generated/examples/wimp_nreft_response_matrices.md",
            "WIMP NREFT autodiff workflows" => "generated/examples/wimp_nreft_autodiff_examples.md",
        ],
        "API" => "api.md",
        "Developer Workflow" => "developer.md",
    ],
)
