using Nuclere

isotope = "133Cs"
q2 = 0.001 / DataRegistry.get_hadronic_data("constants.hbarc").params.value^2

for (channel, matcher, quarks) in (
    (WeakFormFactor, WeakChargeDirect, (CVu=0.5, CVd=-0.3)),
    (AxialFormFactor, AxialChargeDirect(), (CAu=1.0, CAd=1.0, CAs=0.0)),
)
    nucleons = matcher.rules(merge(matcher.params, quarks))
    direct = channel.configure(isotope)
    matched = channel.configure(isotope; matchmaker=matcher)
    value = matched.method(q2)(quarks)
    @assert value ≈ direct.method(q2)(nucleons)
    println((channel, nucleons, value))
end

kernel = WIMPNREFTFormFactors.configure(isotope; m_chi=50.0, v_rel=0.001,
                                       operators=(1, 3, 4), prescription=:hoferichter)
println("WIMP operator-pair matrix size: ", size(kernel.method(q2)((;))))
