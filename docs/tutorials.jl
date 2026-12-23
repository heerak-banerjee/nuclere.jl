const LESSONS = [
    "Data and responses" => [
        ("Tutorial_DataRegistry", "Registry and provenance", "Find xenon by element or atomic number, select multipoles by prefix, then resolve a batch of nuclear and hadronic citations."),
        ("Tutorial_NuclearResponses", "Signed responses and spin", "Follow a signed multipole into the transverse and longitudinal spin projections and inspect the proton block of W. Compare a fixed input with an illustrative slope prior."),
        ("Response_Bands", "Prior bands", "Compare direct and matched bands. Look for the difference between a fixed curve, a reported uncertainty and a distribution you chose."),
    ],
    "CEνNS" => [
        ("Tutorial_CEvNS_Weak", "Weak", "Start with caesium weak charges. Replace them with a mixing angle and compare a constant interaction with a momentum-dependent one."),
        ("Tutorial_CEvNS_Charge", "Charge", "Compare a mean-square charge radius with an rms input on caesium. Check the normalization before changing the radius rule."),
        ("Tutorial_CEvNS_Axial", "Axial", "Move from caesium nucleon charges to quark couplings and check the transverse spin contraction against direct evaluation."),
        ("Tutorial_CEvNS_Scalar", "Scalar", "Trace xenon one- and two-body terms from Wilson coefficients to the unsquared amplitude. Compare the scalar slope with custom matching."),
        ("Tutorial_CEvNS_Tensor", "Tensor", "Compare fixed and running tensor couplings for caesium and distinguish the two spin projections from a linear amplitude."),
    ],
    "WIMP" => [
        ("Tutorial_WIMP", "From operators to quarks", "Start with proton and neutron coefficients, select a reduction and build a custom rule. Compare whole nuclear prescriptions, not mixed channels."),
        ("WIMP_NREFT_Xe", "Xenon matrices", "Inspect the operator ordering and momentum dependence of xenon response matrices before contracting a coefficient vector."),
        ("WIMP_NREFT_Matching_1505", "Mediator reductions", "Filter the matching index by quantum numbers and compare an explicit matrix contraction with the configured amplitude."),
        ("WIMP_NREFT_Autodiff", "Automatic differentiation", "Differentiate a coefficient-level objective and follow the optimization trace. Compare derivatives only within the physical momentum domain."),
    ],
]

function tutorial_pages()
    examples = joinpath(ROOT, "examples")
    files = ["$id.ipynb" for (_, lessons) in LESSONS for (id, _, _) in lessons]
    issetequal(files, filter(f -> endswith(f, ".ipynb"), readdir(examples))) ||
        error("Update LESSONS to match the notebooks in examples/")
    intro = """
    # Tutorial guide

    Start with [the registry](Tutorial_DataRegistry.md), then choose a scattering
    process. The CEνNS lessons compare direct inputs, a built-in matcher, a
    custom fixed rule and a momentum-dependent rule on the same grid.

    Open a notebook on GitHub or download the raw file and run it with IJulia
    from the checkout's `examples` directory. Use an environment with Nuclere
    developed locally, Plots and (for gradients) ForwardDiff. The previews below
    are saved outputs, not recalculated confidence intervals.

    """
    groups = Any[]
    for (group, lessons) in LESSONS
        intro *= "## $group\n\n"
        children = Pair{String,String}[]
        for (id, title, description) in lessons
            intro *= "- [$title]($id.md) — $description\n"
            notebook = JSON.parsefile(joinpath(examples, "$id.ipynb"))
            body = """
            # $title

            $description

            [Open notebook]($BLOB/examples/$id.ipynb) · [Download notebook](https://raw.githubusercontent.com/heerak-banerjee/nuclere.jl/$REF/examples/$id.ipynb)

            ## Notebook preview

            """
            plots = 0
            for cell in notebook["cells"]
                cell["cell_type"] == "code" || continue
                for out in cell["outputs"]
                    out["output_type"] == "error" && error("Saved error in $id")
                    data = get(out, "data", nothing)
                    isnothing(data) && continue
                    if haskey(data, "image/png")
                        plots += 1
                        name = "$id-$plots.png"
                        write(joinpath(GENERATED, name), base64decode(join(data["image/png"])))
                        body *= "![Plot $plots from $title]($name)\n\n"
                    elseif id == "Tutorial_DataRegistry" && haskey(data, "text/plain")
                        body *= "```julia\n$(join(cell["source"]))\n```\n\n```text\n$(join(data["text/plain"]))\n```\n\n"
                    end
                end
            end
            plots > 0 || id == "Tutorial_DataRegistry" || error("Missing PNG preview in $id")
            push!(children, title => page(id, body))
        end
        intro *= "\n"
        push!(groups, group => children)
    end
    return Any["Guide" => page("tutorials", intro), groups...]
end
