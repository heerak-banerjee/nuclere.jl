using Nuclere.DataRegistry

println("Available targets: ", list_isotopes())
isotope = "133Cs"
println(get_isotope_info(isotope))
foreach(println, list_responses(isotope))

tags = [entry.tag for entry in list_responses(isotope, "M.")]
for response in get_nuclear_data(tags)
    println((response.tag, response.bib, response.params))
end
for input in get_hadronic_data(["axial.quark.u", "axial.quark.d", "axial.quark.s"])
    println((input.tag, input.bib, input.params, input.errors))
end
