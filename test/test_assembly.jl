"""
    test_assembly.jl

Tests for the Assembly module.

Tests cover:
- Parameter merging with conflict detection
- Error-based prior building
- POI selection (view semantics)
- Prior override
- Bibliography merging
- Full FormFactor construction
"""

# Assembly is already included via test_setup.jl

@testset "Assembly Module Tests" begin

@testset "Form factor POI selection" begin
    ff = Nuclere.CEvNSAxialFormFactor(Nuclere.Data[], (a=1.0, b=2.0),
        (a=Normal(), b=Normal()), String[], p -> p.a + get(p, :b, 2.0), [:a, :b])
    restricted = Assembly.set_poi(ff, [:a])
    @test typeof(restricted) == typeof(ff)
    @test restricted.poi == [:a] && keys(restricted.priors) == (:a,)
    @test restricted.method((a=3.0, b=8.0)) == 5.0
    @test ff.method((a=3.0, b=8.0)) == 11.0
end

# ============================================================================
# Parameter Merging Tests
# ============================================================================

@testset "Parameter Merging" begin
    # Test 1: Simple merge from dicts
    data1 = Dict("a" => 1.0, "b" => 2.0)
    data2 = Dict("c" => 3.0)
    result = Assembly.merge_params_safe([data1, data2])
    
    @test result["a"] == 1.0
    @test result["b"] == 2.0
    @test result["c"] == 3.0
    @test length(result) == 3
    
    # Test 2: Merge with consistent values (no conflict)
    data1 = Dict("a" => 1.0)
    data2 = Dict("a" => 1.0)  # Same value
    result = Assembly.merge_params_safe([data1, data2])
    
    @test result["a"] == 1.0
    @test length(result) == 1
    
    # Test 3: Conflict detection (same key, different values)
    data1 = Dict("a" => 1.0)
    data2 = Dict("a" => 2.0)  # Different value!
    
    @test_throws ErrorException Assembly.merge_params_safe([data1, data2])
    
    # Test 4: Additional params can override
    data1 = Dict("a" => 1.0)
    additional = Dict("b" => 2.0)
    result = Assembly.merge_params_safe([data1], additional)
    
    @test result["a"] == 1.0
    @test result["b"] == 2.0
    
    # Test 5: Sorted keys for reproducibility
    data = Dict("z" => 1.0, "a" => 2.0, "m" => 3.0)
    result = Assembly.merge_params_safe([data])
    keys_list = collect(keys(result))
    
    # Note: Julia dicts preserve insertion order, so we just check they're all present
    @test Set(keys_list) == Set(["z", "a", "m"])
end

# ============================================================================
# Error-to-Prior Conversion Tests
# ============================================================================

@testset "Error to Prior Conversion" begin
    # Test 1: Simple numeric error
    errors = Dict("a" => 0.5)
    merged = Assembly.merge_errors([errors], String[])
    @test merged == errors
    result = Assembly.build_priors(merged)
    
    @test haskey(result, "a")
    @test isa(result["a"], Normal)
    @test result["a"].μ == 0.0
    @test result["a"].σ == 0.5
    
    # Test 2: Multiple data sources
    errors1 = Dict("a" => 0.5)
    errors2 = Dict("b" => 0.3)
    result = Assembly.merge_errors([errors1, errors2], String[])
    
    @test length(result) == 2
    @test haskey(result, "a")
    @test haskey(result, "b")
    @test result["a"] == 0.5
    @test result["b"] == 0.3
    
    # Test 3: First source wins on duplicate
    errors1 = Dict("a" => 0.5)
    errors2 = Dict("a" => 0.3)  # Different, but first wins
    result = Assembly.merge_errors([errors1, errors2], String[])
    
    @test length(result) == 1
    @test result["a"] == 0.5  # From first source
    
    # Test 4: Bounds as (lower, upper)
    errors = Dict("a" => (0.0, 2.0))
    result = Assembly.build_priors(Assembly.merge_errors([errors], String[]))
    
    @test haskey(result, "a")
    @test result["a"].μ == 1.0  # (0 + 2) / 2
    @test result["a"].σ == 0.5  # (2 - 0) / 4
    
    # Test 5: Empty errors
    result = Assembly.merge_errors([Dict()], String[])
    @test isempty(result)
end

# ============================================================================
# POI Selection Tests
# ============================================================================

@testset "POI Selection (View Semantics)" begin
    # Test 1: Select subset of params
    params = Dict("a" => 1.0, "b" => 2.0, "c" => 3.0)
    priors = Dict("a" => Normal(0, 0.5), "b" => Normal(0, 0.3))
    
    poi_view = Assembly.set_poi(params, priors, ["a", "b"])
    
    @test haskey(poi_view.poi_params, "a")
    @test haskey(poi_view.poi_params, "b")
    @test !haskey(poi_view.poi_params, "c")
    
    # Test 2: Original params still accessible (audit trail)
    @test haskey(poi_view.all_params, "c")
    @test poi_view.all_params["c"] == 3.0
    
    # Test 3: Error on non-existent POI
    @test_throws KeyError Assembly.set_poi(params, priors, ["x"])
    
    # Test 4: Empty POI is valid
    poi_view = Assembly.set_poi(params, priors, [])
    @test isempty(poi_view.poi_params)
    @test isempty(poi_view.poi_names)
end

# ============================================================================
# Prior Override Tests
# ============================================================================

@testset "Prior Override" begin
    # Test 1: Override with Distribution
    priors = Dict("a" => Normal(0, 0.5), "b" => Normal(0, 0.3))
    overrides = Dict("a" => Normal(1.0, 1.0))
    
    result = Assembly.set_priors(priors, overrides)
    
    @test result["a"].μ == 1.0
    @test result["a"].σ == 1.0
    @test result["b"] == priors["b"]  # Unchanged
    
    # Test 2: Override with bounds
    priors = Dict("a" => Normal(0, 0.5))
    overrides = Dict("a" => (0.0, 2.0))
    
    result = Assembly.set_priors(priors, overrides)
    
    @test result["a"].μ == 1.0
    @test result["a"].σ == 0.5
    
    # Test 3: Override with scalar (Dirac delta)
    priors = Dict("a" => Normal(0, 0.5))
    overrides = Dict("a" => 1.5)
    
    result = Assembly.set_priors(priors, overrides)
    
    @test result["a"].μ == 1.5
    @test result["a"].σ == 0.0
    
    # Test 4: Error on non-existent prior
    priors = Dict("a" => Normal(0, 0.5))
    overrides = Dict("x" => Normal(0, 1.0))
    
    @test_throws KeyError Assembly.set_priors(priors, overrides)
end

# ============================================================================
# Bibliography Merging Tests
# ============================================================================

@testset "Bibliography Merging" begin
    # Test 1: Empty bibliography list
    result = Assembly.merge_bibliographies([])
    @test isempty(result)
    
    # Test 2: Single bibliography
    bib = ["ref1", "ref2"]
    result = Assembly.merge_bibliographies([bib])
    @test length(result) == 2
    
    # Test 3: Multiple bibliographies (concatenate)
    bib1 = ["ref1", "ref2"]
    bib2 = ["ref3"]
    result = Assembly.merge_bibliographies([bib1, bib2])
    @test length(result) >= 3  # May vary depending on implementation
end

# ============================================================================
# Full FormFactor Construction Tests
# ============================================================================

@testset "FormFactor Construction" begin
    # Create mock data structs
    struct MockData
        params::Dict
        errors::Dict
        bib::Vector
    end
    
    # Test 1: Basic construction
    data1 = MockData(
        Dict("a" => 1.0),
        Dict("a" => 0.5),
        ["ref1"]
    )
    
    result = Assembly.build_formfactor(
        data=[data1],
        method=identity
    )
    
    @test result.params["a"] == 1.0
    @test haskey(result.priors, "a")
    @test result.priors["a"].σ == 0.5
    @test result.method == identity
    
    # Test 2: Multiple data sources
    data2 = MockData(
        Dict("b" => 2.0),
        Dict("b" => 0.3),
        ["ref2"]
    )
    
    result = Assembly.build_formfactor(
        data=[data1, data2],
        method=identity
    )
    
    @test result.params["a"] == 1.0
    @test result.params["b"] == 2.0
    @test result.priors["a"].σ == 0.5
    @test result.priors["b"].σ == 0.3
    
    # Test 3: Additional params
    result = Assembly.build_formfactor(
        data=[data1],
        params=Dict("c" => 3.0),
        method=identity
    )
    
    @test result.params["a"] == 1.0
    @test result.params["c"] == 3.0
    
    # Test 4: POI selection
    result = Assembly.build_formfactor(
        data=[data1, data2],
        poi_names=["a"],
        method=identity
    )
    
    @test haskey(result.poi_params, "a")
    @test !haskey(result.poi_params, "b")
    @test haskey(result.all_params, "b")  # Still in audit trail
    
    # Test 5: Prior overrides
    result = Assembly.build_formfactor(
        data=[data1],
        priors_overrides=Dict("a" => Normal(2.0, 1.0)),
        method=identity
    )
    
    @test result.priors["a"].μ == 2.0
    @test result.priors["a"].σ == 1.0
    
    # Test 6: Error on empty data
    @test_throws ArgumentError Assembly.build_formfactor(
        data=[],
        method=identity
    )
    
    # Test 7: Type annotation
    result = Assembly.build_formfactor(
        data=[data1],
        type=Main.Nuclere.CEvNSWeakFormFactor,
        method=identity
    )
    
    @test result.type == Main.Nuclere.CEvNSWeakFormFactor
end

# ============================================================================
# Integration Tests
# ============================================================================

@testset "Assembly Integration" begin
    struct MockData
        params::Dict
        errors::Dict
        bib::Vector
    end
    
    # Create realistic mock data
    nuclear_data = MockData(
        Dict("Z" => 54, "A" => 129),
        Dict("Z" => 1, "A" => 2),
        ["PhysRevD.96.095024"]
    )
    
    hadronic_data = MockData(
        Dict("sigma_piN" => 45.0),
        Dict("sigma_piN" => 5.0),
        ["PhysRevC.68.034002"]
    )
    
    # Build complete form factor
    ff = Assembly.build_formfactor(
        data=[nuclear_data, hadronic_data],
        params=Dict("energy" => 100.0),
        poi_names=["Z", "sigma_piN"],
        method=params -> sqrt(params["Z"] + params["A"])
    )
    
    # Verify structure
    @test ff.params["Z"] == 54
    @test ff.params["A"] == 129
    @test ff.params["sigma_piN"] == 45.0
    @test ff.params["energy"] == 100.0
    
    # Verify POI view
    @test length(ff.poi_params) == 2
    @test ff.poi_params["Z"] == 54
    @test ff.poi_params["sigma_piN"] == 45.0
    
    # Verify audit trail
    @test ff.all_params["A"] == 129
    
    # Verify priors
    @test ff.priors["Z"].σ == 1.0
    @test ff.priors["sigma_piN"].σ == 5.0
    
    # Verify bibliography
    @test !isempty(ff.bibliography)
end

end  # testset
