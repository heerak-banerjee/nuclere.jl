# HMS: Hoferichter, Menéndez & Schwenk, "Coherent elastic neutrino-nucleus
# scattering: EFT analysis and nuclear responses", Phys. Rev. D 102, 074018
# (2020), https://doi.org/10.1103/PhysRevD.102.074018 (CC BY 4.0).
# The arXiv:2007.08529v2 source contains PDF figures, not curve tables.
# The Conclusions footnote offers text files on request. These are independent
# evaluations of the published fits, not digitized curves or registry snapshots.
@testset "CEvNS published references" begin
    fit(u, c) = exp(-u/2) * evalpoly(u, c)
    q²grid = (0.0, 0.0625, 0.25) # fm⁻²; |q| ≈ 0, 49, 99 MeV

    @testset "133Cs coherent responses and radii" begin
        # HMS Table VI, including M±(0) = Z ± N; Fig. 1.
        coeffs = (
            (133., -134.2, 38.9577, -4.12938, 0.151119, -0.00103353),
            (-23., 33.9495, -13.9502, 2.04567, -0.102733, 0.000944352),
            (-28.2527, 20.4868, -4.09303, 0.275572, -0.0051254),
            (8.98993, -8.67714, 2.21868, -0.189453, 0.00473947),
        )
        tags = ("M.plus", "M.minus", "PhiPrimePrime.plus", "PhiPrimePrime.minus")
        responses = map(tag -> NuclearResponse.get_nuclear_response("133Cs", tag).method, tags)
        charge = ChF.configure("133Cs")
        weak = WF.configure("133Cs")
        # HMS Table I and the numerical weak charges in the PVES subsection.
        wp, wn = 0.0714, -0.9900
        charges = (Qwp=wp, Qwn=wn)
        kp, kn, ks = 1.79284734462, -1.91304273, -0.017
        rp, rn, rs = 0.7071, -0.1161, -0.0048
        m = (938.2720813 + 939.5654133) / (2 * 197.32698046) # fm⁻¹
        for q² in q²grid
            expected = map(c -> fit(q² * 2.2976^2 / 2, c), coeffs)
            for (response, value) in zip(responses, expected)
                @test response(q²) ≈ value rtol=1e-12
            end
            a, b, c, d = expected
            p, n, so_p, so_n = (a+b)/2, (a-b)/2, (c+d)/2, (c-d)/2
            # HMS parity-conserving and parity-violating electron scattering:
            # decompose the weak numerator into EM, mirror and strange currents.
            x, y = q²/6, q²/(4m^2)
            em(P, N, Φp, Φn) = (1-rp*x-y/2)*P - rn*x*N + y*((1+2kp)*Φp + 2kn*Φn)
            electric = em(p, n, so_p, so_n)
            mirror = em(n, p, so_n, so_p)
            strange = -rs*x*a + 2ks*y*c
            @test charge.method(q²)((;)) ≈ electric/55 rtol=1e-11
            @test weak.method(q²)(charges) ≈ (wp*electric + wn*(mirror+strange))/(55wp+78wn) rtol=1e-11
        end
        # Table III, theoretical radii printed to 0.01 fm; R² = -6 dF/dq².
        radius(f) = sqrt(-6 * ForwardDiff.derivative(f, 0.0))
        @test radius(t -> charge.method(t)((;))) ≈ 4.78 atol=0.005
        @test radius(t -> weak.method(t)(charges)) ≈ 5.08 atol=0.005
    end

    # 129Xe b from https://arxiv.org/abs/1605.08043 (xenon fit table).
    @testset "129Xe spin, axial and tensor" begin
        # HMS Table VIII: J=1/2, hence only L=1. Use the one-body transverse
        # radius term (Table I) and bare longitudinal factors, not the plotted
        # two-body bands or a longitudinal pseudoscalar correction.
        axial = AF.configure("129Xe")
        for (channel, tag, cp, cn, norm) in (
            (:transverse, "SigmaPrime",
             (0.00576416, -0.0069211, 0.00450247, -0.000867868, 0.000038544, 9.80727e-9),
             (0.185828, -0.267263, 0.149565, -0.0274886, 0.00173304, -3.87392e-7), 8π),
            (:longitudinal, "SigmaPrimePrime",
             (0.00407586, -0.00646161, 0.00321675, -0.000582408, 0.0000294951, 3.82107e-9),
             (0.131401, -0.150054, 0.0820897, -0.0148368, 0.000990728, -1.50839e-8), 32π),
        )
            proton = NuclearResponse.get_nuclear_response("129Xe", "$tag.p.L1").method
            neutron = NuclearResponse.get_nuclear_response("129Xe", "$tag.n.L1").method
            spin = SpinFactors.configure("129Xe", channel)
            tensor = TensorFormFactor.configure("129Xe", channel)
            for q² in q²grid
                u = q² * 2.2873^2 / 2
                p, n = fit(u, cp), fit(u, cn)
                @test proton(q²) ≈ p rtol=1e-12
                @test neutron(q²) ≈ n rtol=1e-12
                δ = channel == :transverse ? -0.46*q²/6 : 0.0
                s, v = p+n, (1+δ)*(p-n)
                factors = spin.method(q²)((rA2=channel == :transverse ? 0.46 : 0.0,))
                @test factors.S00 ≈ s^2
                @test factors.S01 ≈ 2s*v
                @test factors.S11 ≈ v^2
                # HMS beyond-SM contributions with C_u=1 only (Table I).
                # Tensor uses bare multipoles and the API's m_A/(2π) prefactor.
                @test tensor.method(q²)((gT_p=0.784, gT_n=-0.204)) ≈ norm*(0.784p-0.204n)^2
                if channel == :transverse
                    a = 0.842p - 0.427n + (0.842+0.427)*δ*(p-n)/2
                    @test axial.method(q²)((gA_p=0.842, gA_n=-0.427, rA2=0.46)) ≈ 4π*a^2
                end
            end
        end
    end

    @testset "129Xe scalar including two-body currents" begin
        # Hoferichter et al., https://doi.org/10.1103/PhysRevD.99.055031,
        # ChiralEFT4DM v1.0 xe_wimps_{m+,m-,pi,eb}_fit.dat, column 129.
        coeffs = (
            (129., -128.09, 36.4367, -3.75317, 0.129553, -6.55816e-4),
            (-21., 30.6854, -12.3687, 1.77928, -0.0868754, 7.39474e-4),
            (-2.44233, 2.03693, -0.579809, 0.0775201, -0.00512894, 1.35327e-4),
            (21.4776, -2.11059, -8.00081, 2.96144, -0.41302, 0.0231753),
        )
        tags = ("M.plus", "M.minus", "FPi", "FEb")
        responses = map(tag -> NuclearResponse.get_nuclear_response("129Xe", tag).method, tags)
        scalar = ScalarFormFactor.configure("129Xe")
        # HMS F_S with illustrative effective charges, no extra slope.
        inputs = (fp=0.3, fn=-0.1, fpi=0.7, fpi_theta=-0.2)
        for q² in q²grid
            expected = map(c -> fit(q² * 2.2873^2 / 2, c), coeffs)
            for (response, value) in zip(responses, expected)
                @test response(q²) ≈ value rtol=1e-12
            end
            plus, minus, pion, binding = expected
            @test scalar.method(q²)(inputs) ≈ 0.1plus + 0.2minus + 0.3pion - 0.2binding
        end
    end
end
