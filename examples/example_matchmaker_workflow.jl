using Nuclere

# Inspect the parameterization selected by the table, then bind its inputs.
data = DataRegistry.get_nuclear_data("136Xe.FPi")
matcher = data.parameterization
evaluator = matcher.rules(data.params)
response = NuclearResponse.get_nuclear_response(data)
println((data.tag, data.bib, matcher.params.method))

# The low-level evaluator accepts local names; the response namespaces them
# so the same coefficient can be varied inside a composite form factor.
q2 = 0.1
@assert evaluator(q2)((;)) == response.method(q2)
changed = response.method(q2, (FPi_136Xe_term_0=0.0,))
@assert changed == evaluator(q2)((term_0=0.0,))
println((nominal=response.method(q2), changed))

ff = ScalarFormFactor.configure("136Xe")
selected = Assembly.set_poi(ff, [:fpi, :FPi_136Xe_term_0])
@assert selected.method(q2)((fpi=1.0, FPi_136Xe_term_0=0.0)) ≈ changed
