@testset "convenience APIs" begin
    isotopes = Nuclere.list_isotopes()
    @test !isempty(isotopes)
    @test "133Cs" in isotopes

    responses = Nuclere.list_nuclear_responses("133Cs")
    @test Symbol("M.plus") in responses

    hadronic_entries = Nuclere.list_hadronic_entries()
    @test Symbol("axial.quark.u") in hadronic_entries

    versions = Nuclere.list_data_versions()
    @test haskey(versions.nuclear, "versions")
    @test haskey(versions.hadronic, "versions")

    q2_gev2 = [0.001, 0.003, 0.006]
    cevns = Nuclere.cevns_form_factors(; isotope="133Cs", q2_gev2=q2_gev2)
    @test size(cevns.weak) == (3,)
    @test size(cevns.charge) == (3,)
    @test size(cevns.axial) == (3,)
    @test all(isapprox.(cevns.q2_gev2, q2_gev2; rtol=1e-12))
    @test all(isapprox.(cevns.q2_fm2, q2_gev2 .* (5.067730716156395^2); rtol=1e-12))
    @test haskey(cevns.weak_nucleon_charges, :Qwp)
    @test haskey(cevns.axial_nucleon_couplings, :gAp)

    wimp_single = Nuclere.wimp_nreft_responses(; isotope="129Xe", q2_gev2=0.002, couplings=(c1_p=1.0, c1_n=1.0))
    @test size(wimp_single.matrix) == (6, 6)
    @test size(wimp_single.diagonal) == (6,)
    @test isapprox(wimp_single.q2_fm2, 0.002 * (5.067730716156395^2); rtol=1e-12)

    q2_scan_gev2 = collect(range(0.0005, 0.003; length=5))
    wimp_scan = Nuclere.wimp_nreft_scan(; isotope="129Xe", q2_gev2=q2_scan_gev2,
        couplings=(c1_p=1.0, c1_n=1.0))
    @test size(wimp_scan.matrices) == (6, 6, 5)
    @test size(wimp_scan.diagonals) == (5, 6)
    @test all(isapprox.(wimp_scan.q2_gev2, q2_scan_gev2; rtol=1e-12))
    @test all(isapprox.(wimp_scan.q2_fm2, q2_scan_gev2 .* (5.067730716156395^2); rtol=1e-12))

    @test_throws Exception Nuclere.wimp_nreft_scan(; isotope="132Xe", q2_gev2=q2_scan_gev2,
        couplings=(c1_p=1.0, c1_n=1.0, c4_p=0.2, c4_n=0.2))
    @test_throws Exception Nuclere.wimp_nreft_scan(; isotope="129Xe", q2_gev2=q2_scan_gev2,
        couplings=(c1_p=1.0, c1_n=1.0, c5_p=0.1, c5_n=0.1))
    @test_throws Exception Nuclere.wimp_nreft_scan(; isotope="129Xe", q2_gev2=q2_scan_gev2,
        couplings=(c1_p=1.0, c1_n=1.0, c8_p=0.1))
end
