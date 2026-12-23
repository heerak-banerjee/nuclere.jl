using Nuclere, LinearAlgebra

isotope = "129Xe"
q2 = [0.0, 0.01, 0.05, 0.1]  # fm^-2
W = WIMPNuclearTensors.configure(isotope).method(q2)((;))
println("Nuclear channels: ", keys(first(W)))

ops = (1, 3, 4, 6)
ff = WIMPNREFTFormFactors.configure(isotope; m_chi=50.0, v_rel=0.001, operators=ops)
F = ff.method(q2)((;))
println("Matrix axes: ", WIMPNREFTFormFactors.coupling_order(ops))
println("Stack size: ", size(F))

for charges in ((c1_p=1.0, c1_n=1.0), (c1_p=1.0, c1_n=-1.0), (c4_n=1.0, c6_n=0.5))
    c = WIMPNREFTFormFactors.couplings_to_vector(charges, ops)
    println(charges, " => ", [dot(c, A, c) for A in eachslice(F; dims=3)])
end
