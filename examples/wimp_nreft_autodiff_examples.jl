using Nuclere, ForwardDiff, LinearAlgebra

ops = (1, 3, 4, 6)
ff = WIMPNREFTFormFactors.configure("129Xe"; m_chi=50.0, v_rel=0.001, operators=ops)
F = ff.method(0.05)((;))
c = WIMPNREFTFormFactors.couplings_to_vector((c1_p=1.0, c1_n=1.0, c4_n=0.3), ops)
objective(v) = dot(v, F, v)
gradient = ForwardDiff.gradient(objective, c)
@assert gradient ≈ 2 * F * c
println("Coupling gradient: ", gradient)

amplitude = WIMPNREFTFormFactors.configure_amplitude("129Xe"; m_chi=50.0, v_rel=0.001, operators=ops)
inputs = WIMPNREFTFormFactors.vector_to_couplings(c, ops)
println("Momentum derivative: ", ForwardDiff.derivative(t -> amplitude.method(t)(inputs), 0.05))
println("Grid: ", amplitude.method([0.01, 0.05, 0.1])(inputs))
