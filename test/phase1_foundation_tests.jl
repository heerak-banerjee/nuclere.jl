"""
    test_phase1_foundation.jl

Comprehensive tests for Phase 1: Foundation (Types, DataRegistry, Bibliography).

Tests cover:
1. Abstract type definitions
2. Data instances (Nuclear, Hadronic)
3. MatchMaker types
4. FormFactor types
5. DataRegistry query-based access
6. Bibliography management
"""

import Nuclere

# ============================================================================
# Test Configuration
# ============================================================================

const TEST_NUCLEAR_PATH = joinpath(@__DIR__, "..", "src", "data", "nuclear_data.toml")
const TEST_HADRONIC_PATH = joinpath(@__DIR__, "..", "src", "data", "hadronic_data.toml")

# ============================================================================
# Tests: Abstract Types
# ============================================================================

@testset "Abstract Types: Data" begin
    # Nuclear is a subtype of Data
    @test Nuclere.Nuclear <: Nuclere.Data
    
    # Hadronic is a subtype of Data
    @test Nuclere.Hadronic <: Nuclere.Data
    
    # Data type has expected structure (checked via field access)
    n = Nuclere.Nuclear(
        params = (term_1 = 0.5,),
        errors = (term_1 = 0.05,),
        bib = ["test"],
        method = :param0,
        parameterization = nothing
    )
    @test n.params.term_1 == 0.5
    @test n.errors.term_1 == 0.05
    @test n.bib == ["test"]
    @test n.method == :param0
end

@testset "Abstract Types: MatchMaker" begin
    # Concrete MatchMaker types
    @test Nuclere.WeakChargeMatching <: Nuclere.MatchMaker
    @test Nuclere.AxialMatching <: Nuclere.MatchMaker
    @test Nuclere.QuarkToNucleonMatching <: Nuclere.MatchMaker
    @test Nuclere.NuclearResponseParameterization <: Nuclere.MatchMaker
    
    # WeakChargeMatching structure
    wcm = Nuclere.WeakChargeMatching(
        source = :weak_quark_couplings,
        rules = identity,
        target = :nucleon_weak_charges
    )
    @test wcm.source == :weak_quark_couplings
    @test wcm.target == :nucleon_weak_charges
end

@testset "Abstract Types: FormFactor" begin
    # Concrete FormFactor types
    @test Nuclere.CEvNSWeakFormFactor <: Nuclere.FormFactor
    @test Nuclere.CEvNSAxialFormFactor <: Nuclere.FormFactor
    @test Nuclere.WIMPNREFTResponseMatrix <: Nuclere.FormFactor
    
    # FormFactor structure
    ff = Nuclere.CEvNSWeakFormFactor(
        data = [],
        params = (Qwp = 0.0,),
        priors = (Qwp = nothing,),
        bibs = [],
        method = x -> x,
        poi = nothing
    )
    @test ff.data == []
    @test ff.params.Qwp == 0.0
    @test ff.poi === nothing
end

# ============================================================================
# Tests: DataRegistry Module
# ============================================================================

@testset "DataRegistry: Configuration" begin
    # Test setting nuclear data path
    isfile(TEST_NUCLEAR_PATH) && Nuclere.DataRegistry.set_data_path(:nuclear, TEST_NUCLEAR_PATH)
    @test Nuclere.DataRegistry._DATA_PATHS[:nuclear] == TEST_NUCLEAR_PATH
    
    # Test setting hadronic data path
    isfile(TEST_HADRONIC_PATH) && Nuclere.DataRegistry.set_data_path(:hadronic, TEST_HADRONIC_PATH)
    @test Nuclere.DataRegistry._DATA_PATHS[:hadronic] == TEST_HADRONIC_PATH
end

@testset "DataRegistry: Query-Based Retrieval" begin
    if isfile(TEST_NUCLEAR_PATH) && isfile(TEST_HADRONIC_PATH)
        # Clear cache for fresh test
        Nuclere.DataRegistry.clear_cache()
        
        # Query nuclear data
        xe_data = Nuclere.DataRegistry.get_nuclear_data("129Xe")
        @test xe_data isa Nuclere.Nuclear
        @test !isempty(xe_data.params)
        @test !isempty(xe_data.bib)
        
        # Test caching (second query should use cache)
        xe_data_2 = Nuclere.DataRegistry.get_nuclear_data("129Xe")
        @test xe_data_2 === xe_data  # Same object (cached)
        
        # Query hadronic data
        had_data = Nuclere.DataRegistry.get_hadronic_data()
        @test had_data isa Nuclere.Hadronic
        @test !isempty(had_data.params)
    end
end

@testset "DataRegistry: Error Handling" begin
    # Test error when path not configured
    Nuclere.DataRegistry.clear_cache()
    empty!(Nuclere.DataRegistry._DATA_PATHS)
    
    @test_throws ErrorException Nuclere.DataRegistry.get_nuclear_data("129Xe")
    @test_throws ErrorException Nuclere.DataRegistry.get_hadronic_data()
    
    # Test error for invalid isotope
    if isfile(TEST_NUCLEAR_PATH)
        Nuclere.DataRegistry.set_data_path(:nuclear, TEST_NUCLEAR_PATH)
        @test_throws ErrorException Nuclere.DataRegistry.get_nuclear_data("InvalidIsotope")
    end
end

@testset "DataRegistry: Cache Management" begin
    if isfile(TEST_NUCLEAR_PATH) && isfile(TEST_HADRONIC_PATH)
        Nuclere.DataRegistry.set_data_path(:nuclear, TEST_NUCLEAR_PATH)
        Nuclere.DataRegistry.set_data_path(:hadronic, TEST_HADRONIC_PATH)
        
        # Populate cache
        Nuclere.DataRegistry.get_nuclear_data("129Xe")
        Nuclere.DataRegistry.get_hadronic_data()
        @test !isempty(Nuclere.DataRegistry._NUCLEAR_CACHE)
        @test !isempty(Nuclere.DataRegistry._HADRONIC_CACHE)
        
        # Clear cache
        Nuclere.DataRegistry.clear_cache()
        @test isempty(Nuclere.DataRegistry._NUCLEAR_CACHE)
        @test isempty(Nuclere.DataRegistry._HADRONIC_CACHE)
    end
end

# ============================================================================
# Tests: Bibliography Module
# ============================================================================

@testset "Bibliography: Deduplication" begin
    bibs = ["PhysRevD.99.055031", "arXiv:1505.03117", "PhysRevD.99.055031", "ARXIV:1505.03117"]
    deduped = Nuclere.Bibliography.dedup_bibs(bibs)
    
    # Should have 2 unique entries (case-insensitive comparison)
    @test length(deduped) == 2
    
    # Order should be preserved from first occurrence
    @test deduped[1] == "PhysRevD.99.055031"
end

@testset "Bibliography: Sorting" begin
    bibs = ["PhysRevD.99.055031", "arXiv:1505.03117", "1308.6288"]
    sorted = Nuclere.Bibliography.sort_bibs(bibs)
    
    # Should be sorted lexicographically (case-insensitive)
    @test sorted[1] == "1308.6288"
    @test sorted[2] == "arXiv:1505.03117"
    @test sorted[3] == "PhysRevD.99.055031"
end

@testset "Bibliography: Merging" begin
    bib1 = ["PhysRevD.99.055031"]
    bib2 = ["PhysRevD.99.055031", "arXiv:1505.03117"]
    bib3 = ["arXiv:1505.03117", "1308.6288"]
    
    merged = Nuclere.Bibliography.merge_bibs([bib1, bib2, bib3])
    
    # Should have 3 unique entries
    @test length(merged) == 3
    
    # Should be deduplicated and sorted
    @test "PhysRevD.99.055031" in merged
    @test "arXiv:1505.03117" in merged
    @test "1308.6288" in merged
    @test first(merged) == "1308.6288"
end

@testset "Bibliography: Formatting" begin
    bibs = ["PhysRevD.99.055031", "arXiv:1505.03117"]
    
    # Plain format
    plain = Nuclere.Bibliography.format_bibliography(bibs, :plain)
    @test contains(plain, "PhysRevD.99.055031")
    @test contains(plain, "arXiv:1505.03117")
    
    # Markdown format
    md = Nuclere.Bibliography.format_bibliography(bibs, :markdown)
    @test contains(md, "- PhysRevD.99.055031")
    @test contains(md, "- arXiv:1505.03117")
    
    # BibTeX format
    bibtex = Nuclere.Bibliography.format_bibliography(bibs, :bibtex)
    @test contains(bibtex, "@article")
    @test contains(bibtex, "PhysRevD.99.055031")
    
    # Empty bibliography
    empty_format = Nuclere.Bibliography.format_bibliography([], :plain)
    @test empty_format == ""
end

@testset "Bibliography: Error Handling" begin
    bibs = ["PhysRevD.99.055031"]
    
    # Invalid format
    @test_throws ErrorException Nuclere.Bibliography.format_bibliography(bibs, :invalid)
end

# ============================================================================
# Tests: Integration
# ============================================================================

@testset "Integration: Data + Bibliography" begin
    # Create Nuclear instance with bibliography
    n = Nuclere.Nuclear(
        params = (term_1 = 0.5,),
        errors = (term_1 = 0.05,),
        bib = ["PhysRevD.99.055031", "arXiv:1505.03117"],
        method = :param0,
        parameterization = nothing
    )
    
    # Merge with other bibs
    merged_bibs = Nuclere.Bibliography.merge_bibs([n.bib, ["1308.6288"]])
    @test length(merged_bibs) == 3
    @test "1308.6288" in merged_bibs
end

@testset "Integration: FormFactor + Data + Bibliography" begin
    if isfile(TEST_NUCLEAR_PATH) && isfile(TEST_HADRONIC_PATH)
        Nuclere.DataRegistry.set_data_path(:nuclear, TEST_NUCLEAR_PATH)
        Nuclere.DataRegistry.set_data_path(:hadronic, TEST_HADRONIC_PATH)
        
        # Get data instances
        had_data = Nuclere.DataRegistry.get_hadronic_data()
        
        # Create FormFactor with data
        ff = Nuclere.CEvNSWeakFormFactor(
            data = [had_data],
            params = had_data.params,
            priors = had_data.errors,
            bibs = had_data.bib,
            method = x -> x,
            poi = [:mN_p]
        )
        
        # Verify integration
        @test ff.data[1] === had_data
        @test ff.poi == [:mN_p]
        @test !isempty(ff.bibs)
    end
end

# ============================================================================
# Summary
# ============================================================================

println("\n" * repeat("=", 70))
println("Phase 1 Foundation Tests: COMPLETE")
println("=" * 70)
println("✓ Abstract types (Data, MatchMaker, FormFactor)")
println("✓ DataRegistry query-based access")
println("✓ Bibliography management")
println("✓ Integration tests")
println("=" * 70)
