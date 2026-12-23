@testset "WIMP reference responses and form factors" begin
    # Independent of the registry, including the conversion from fm⁻² to GeV².
    hbarc = 0.1973269804593025
    mN = (0.9382720813 + 0.9395654133) / 2

    function check_monopoles(reference, iso, prescription, J, rtol)
        nuclear = WIMPNuclearTensors.configure(iso; prescription)
        ff = WIMPNREFTFormFactors.configure(iso; prescription, operators=(1,3),
                                            m_chi=50.0, v_rel=0.002)
        for q2 in (0.0, 0.01, 0.04)
            M, phi = reference(q2)
            W = nuclear.method(q2)((;))
            scale = (2J + 1) / (4π)
            @test W.M ≈ scale * M * M' rtol=rtol
            @test W.PhiPrimePrime ≈ scale * phi * phi' rtol=rtol
            @test W.PhiPrimePrimeM ≈ scale * phi * M' rtol=rtol

            # For J=0,1/2 there are no higher even multipoles. O3 contributes
            # q²Φ″/(2mN²) to the coherent amplitude (Anand et al., Eq. 38).
            F = ff.method(q2)((;))
            spin_orbit = (q2 * hbarc^2 / (2mN^2)) * phi
            @test F[1:2,1:2] ≈ M * M' rtol=rtol
            @test F[3:4,1:2] ≈ spin_orbit * M' rtol=rtol
            if J == 0 # no transverse spin contribution to O3–O3
                @test F[3:4,3:4] ≈ spin_orbit * spin_orbit' rtol=rtol
            end
        end
    end

    @testset "ChiralEFT4DM v1.0 — 40Ar" begin
        # Hoferichter et al., Phys. Rev. D 99, 055031 (2019), Appendix C.
        # ChiralEFT4DM_v1_0.ipynb: fit, ufunc, bosc; column 40 of
        # ar_wimps_{m+,m-,phi+,phi-,pi,eb}_fit.dat, in that order.
        b² = (1000hbarc)^2 / (938.919 * (45 * 40^(-1/3) - 25 * 40^(-2/3)))
        pion = NuclearResponse.get_nuclear_response("40Ar", "FPi")
        binding = NuclearResponse.get_nuclear_response("40Ar", "FEb")
        # The registry rounds b = 1.93985644… fm to 1.9399 fm.
        check_monopoles("40Ar", :hoferichter, 0, 2e-5) do q2
            u = q2 * b² / 2
            fit(c...) = exp(-u/2) * evalpoly(u, c)
            mp = fit(40, -20.9778, 2.41486, -0.0368597)
            mm = fit(-4, 3.42422, -0.618209, 0.0268957)
            pp = fit(-4.79093, 1.4068, -0.0683192)
            pm = fit(0.326509, -0.452519, 0.0589909)
            @test pion.method(q2) ≈ fit(-0.706902, 0.359761, -0.0699179, 0.00535731) rtol=5e-6
            @test binding.method(q2) ≈ fit(5.82058, 0.817059, -0.923122, 0.0809796) rtol=5e-6
            return [mp+mm, mp-mm] / 2, [pp+pm, pp-pm] / 2
        end
    end

    @testset "DMFormFactor v6 — 19F" begin
        # https://www.ocf.berkeley.edu/~nanand/software/dmformfactor/v6.zip
        # dmformfactor-V6.m: SetIsotope default b and sdF[1:9] (not the
        # differently rounded example in §1.4 of documentation-standalone).
        # Reduce the diagonal rank-zero densities directly to occupations
        # for J=T=1/2, Tz=-1/2, bypassing general angular-momentum recoupling.
        # At T=1/2, FF's Response weights are (an+ap)/2 and (an-ap)/2.
        occupation(d, ρ0, ρ1=0) = sqrt(d/8) * [ρ0-ρ1, ρ0+ρ1]
        s0 = occupation(2, 4.0)
        p1 = occupation(2, 4.0)
        p3 = occupation(4, 5.6568542)
        s1 = occupation(2, 1.2252593, 0.3698483)
        d3 = occupation(4, 0.2036611, 0.0479437)
        d5 = occupation(6, 0.8583583, 0.3246722)
        b² = 41.467 / (45 * 19^(-1/3) - 25 * 19^(-2/3))
        check_monopoles("19F", :fitzpatrick, 1//2, 1e-11) do q2
            y = q2 * b² / 4
            # Closed harmonic-oscillator integrals of j₀(qr) and
            # -σ·ℓ j₁(qr)/(qr), with the common Gaussian factored out.
            M = s0 + (1-2y/3)*(p1+p3) + (1-4y/3+2y^2/3)*s1 +
                (1-4y/3+4y^2/15)*(d3+d5)
            phi = (2p1-p3 + (1-2y/5)*(3d3-2d5)) / 3
            return exp(-y)*M, exp(-y)*phi
        end
    end
end
