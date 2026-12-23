"""Elastic WIMP operator-pair kernels in the dimensionless q/mN basis."""
module WIMPNREFTFormFactors

using LinearAlgebra: dot
using ..Nuclere: WIMPNREFTResponseMatrix, MatchMaker
using ..Assembly: POIMethod, build_priors, merge_bibliographies
using ..Matchmakers: _nucleon_inputs, _reset_params, _match, _names
import ..WIMPNuclearTensors as Nuclear
using ..WIMPNuclearTensors: _check_q2, _domain, _sample
using ..WIMPNREFTMatching: WIMPMatching

export configure, configure_amplitude, available_operators, coupling_order,
       couplings_to_vector, vector_to_couplings, v_transverse_squared

const OPERATORS = (1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)

_basis(spin) = spin == 1 ? (OPERATORS...,17,18) : OPERATORS
_available(selection, basis) = filter(i -> !any(k -> Nuclear._needs(i,k), keys(selection.missing)), basis)

"""Operator numbers supported by the target's tabulated elastic responses."""
function available_operators(isotope::String; prescription=:auto, wimp_spin=1//2)
    selection = Nuclear._selection(isotope,Nuclear._target(isotope).J,prescription; warn=false)
    return _available(selection,_basis(wimp_spin))
end

coupling_order(operators=OPERATORS) = Tuple(Symbol("c", i, "_", n) for i in operators for n in (:p, :n))

function couplings_to_vector(c::NamedTuple, operators=OPERATORS)
    order = coupling_order(operators)
    for (k,v) in pairs(c)
        isfinite(v) || _domain(v, "Invalid WIMP coupling value for $k")
        k in order || iszero(v) || throw(ArgumentError("Coefficient $k is outside the selected operator basis"))
    end
    return [get(c, k, 0.0) for k in order]
end

function vector_to_couplings(c::AbstractVector, operators=OPERATORS)
    order = coupling_order(operators)
    length(c) == length(order) || throw(DimensionMismatch("Expected $(length(order)) coefficients"))
    all(isfinite, c) || _domain(c, "Invalid WIMP coupling value")
    return NamedTuple{order}(Tuple(c))
end

function _positive(x, label)
    isfinite(x) && x > 0 || _domain(x, "$label must be finite and positive")
end

"""Elastic transverse speed squared, for v/c, q² in GeV² and target reduced mass in GeV."""
function v_transverse_squared(v_rel::Real, q2_gev2::Real, reduced_mass_gev::Real)
    isfinite(v_rel) && 0 <= v_rel < 1 || _domain(v_rel, "Expected finite 0 ≤ v_rel < 1")
    isfinite(q2_gev2) && q2_gev2 >= 0 || _domain(q2_gev2, "Expected finite q² ≥ 0 in GeV²")
    _positive(reduced_mass_gev, "Reduced mass")
    limit = (2 * reduced_mass_gev * v_rel)^2
    q2_gev2 <= limit || _domain(q2_gev2, "Unphysical kinematics: v_transverse^2 is negative")
    return (limit - q2_gev2) / (4 * reduced_mass_gev^2)
end

function _matrix(W, ops, J, j, x, v2)
    # Selection-rule zeros are distinct from missing allowed response data.
    T() = J == 0 ? zero(first(W)) : W.SigmaPrime
    L() = J == 0 ? zero(first(W)) : W.SigmaPrimePrime
    s = j * (j + 1) / 12
    n = 2 * length(ops)
    F = zeros(promote_type(typeof(x), typeof(v2), typeof(s), map(eltype, values(W))...), n, n)
    function block(i, k, evaluate)
        a, b = findfirst(==(i), ops), findfirst(==(k), ops)
        (isnothing(a) || isnothing(b)) && return
        rows, cols = (2a-1):2a, (2b-1):2b
        value = evaluate()
        F[rows, cols] = value
        i == k || (F[cols, rows] = transpose(value))
    end
    block(1, 1, () -> W.M)
    block(3, 3, () -> x^2/4 * W.PhiPrimePrime + x*v2/8 * T())
    block(3, 1, () -> x/2 * W.PhiPrimePrimeM)
    block(4, 4, () -> s * (T() + L()))
    block(4, 6, () -> s*x * L())
    block(6, 6, () -> s*x^2 * L())
    block(7, 7, () -> v2/8 * T())
    block(9, 9, () -> s*x * T())
    block(10, 10, () -> x/4 * L())
    block(11, 11, () -> 4s*x * W.M)
    if 5 in ops || 8 in ops || 17 in ops
        D = J == 0 ? zero(W.M) : W.Delta
        DT = J == 0 ? zero(W.M) : W.DeltaSigmaPrime
        orbital = 4s * (v2 * W.M + x * D)
        block(5, 5, () -> x * orbital)
        block(8, 8, () -> orbital)
        block(5, 4, () -> 2s*x * DT)
        block(8, 9, () -> -2s*x * DT)
        block(17, 17, () -> x/6 * (v2 * W.M + x * D))
    end
    B() = s * (x * W.PhiPrimePrime + v2/2 * T())
    if 12 in ops || 13 in ops
        H = J < 1 ? zero(first(W)) : W.PhiTildePrime
        block(12, 12, () -> B() + s * (x * H + v2 * L()))
        block(13, 13, () -> s*x * (x * H + v2 * L()))
        block(12, 11, () -> 2s*x * W.PhiPrimePrimeM)
        block(12, 15, () -> -x * B())
    end
    block(14, 14, () -> s*x*v2/2 * T())
    block(15, 15, () -> x^2 * B())
    block(15, 11, () -> -2s*x^2 * W.PhiPrimePrimeM)
    block(18, 18, () -> x/24 * (T() + 2L()))
    block(10, 18, () -> x/12 * L())
    F .*= 4π / (2J + 1)
    all(isfinite, F) || _domain(x, "Non-finite WIMP operator matrix")
    return F
end

"""
    configure(isotope; m_chi, v_rel, wimp_spin=1//2, operators=nothing, prescription=:auto, matchmaker=nothing)

Build a coupling-independent matrix in `coupling_order(operators)` order.
Masses are in GeV, speed in units of c, and `method(q2)(poi)` takes fm⁻².
With no explicit selection use `available_operators(isotope)`.
Grid dimensions follow the two matrix axes. Invalid kinematic points warn
and return `missing` (a missing matrix slice for grids).
"""
configure(isotope::String; kwargs...) = first(_configure(isotope; kwargs...))

function _configure(isotope::String; m_chi::Real, v_rel::Real, wimp_spin=nothing,
                    operators=nothing, prescription=:auto, matchmaker::Union{Nothing,WIMPMatching}=nothing)
    if !isnothing(matchmaker)
        isnothing(wimp_spin) || wimp_spin == matchmaker.wimp_spin ||
            throw(ArgumentError("WIMP spin conflicts with matching terms $(matchmaker.terms)"))
        wimp_spin = matchmaker.wimp_spin
        operators = isnothing(operators) ? matchmaker.operators : Tuple(operators)
        issubset(matchmaker.operators,operators) ||
            throw(ArgumentError("Matching terms $(matchmaker.terms) require operators $(matchmaker.operators)"))
        isempty(operators) && throw(ArgumentError("Selected matching terms have zero nonrelativistic reduction"))
    end
    wimp_spin = something(wimp_spin,1//2)
    _positive(m_chi, "WIMP mass")
    isfinite(wimp_spin) && wimp_spin >= 0 && isinteger(2wimp_spin) ||
        _domain(wimp_spin, "WIMP spin must be a nonnegative integer or half-integer")
    target = Nuclear._target(isotope)
    selection = Nuclear._selection(isotope,target.J,prescription)
    basis = _basis(wimp_spin)
    ops = isnothing(operators) ? _available(selection,basis) : Tuple(operators)
    isnothing(operators) && isempty(ops) && Nuclear._require(isotope,selection,basis)
    !isempty(ops) && allunique(ops) && all(i -> i isa Integer && i in basis, ops) ||
        throw(ArgumentError("Choose distinct operators from $basis for WIMP spin $wimp_spin"))
    Nuclear._require(isotope,selection,ops)
    w = Nuclear._configure(isotope, target.J, selection)
    had = _nucleon_inputs((amu="constants.atomic_mass_unit", me="masses.electron"))
    # Atomic masses include electrons; neglect atomic binding energies.
    mT = target.M * had.params.amu - target.Z * had.params.me
    _positive(mT, "Target mass")
    v_transverse_squared(v_rel, 0.0, mT)
    params = merge(w.params, (mN=had.params.mN, mT=mT, m_chi=m_chi, v_rel=v_rel))
    errors = merge(w.method.errors, Base.structdiff(had.errors, NamedTuple{(:amu,:me)}))
    priors = build_priors(params, errors)
    function evaluate(q2, inputs)
        p = merge(params, inputs)
        nuclear = NamedTuple{filter(k -> haskey(w.params,k), keys(inputs))}(inputs)
        function at(t)
            _check_q2(t)
            _positive(p.m_chi, "WIMP mass")
            _positive(p.mT, "Target mass")
            _positive(p.mN, "Nucleon mass")
            μ = inv(inv(p.m_chi) + inv(p.mT))
            qsq = t * had.hbarc^2
            v2 = v_transverse_squared(p.v_rel, qsq, μ)
            W = w.method.evaluate(t, nuclear)
            ismissing(W) && return missing
            return _matrix(W, ops, target.J, wimp_spin, qsq/p.mN^2, v2)
        end
        q2 isa Real && return _sample(at, isotope, q2)
        isempty(q2) && throw(ArgumentError("Momentum grid must be nonempty"))
        return stack(q2) do t
            result = _sample(at, isotope, t)
            ismissing(result) ? fill(missing, 2length(ops), 2length(ops)) : result
        end
    end
    data = vcat(w.data, had.data)
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true, allowed=keys(params))
    bibs = merge_bibliographies([d.bib for d in data])
    return WIMPNREFTResponseMatrix(data, params, priors, bibs, method, collect(Symbol, keys(priors))), ops
end

configure(; isotope::String, kwargs...) = configure(isotope; kwargs...)

"""Configure c†Fc with optional matching. Unphysical samples warn and return `missing`."""
function configure_amplitude(isotope::String; matchmaker::Union{Nothing,MatchMaker}=nothing, kwargs...)
    model = matchmaker isa WIMPMatching ? matchmaker : nothing
    ff, operators = _configure(isotope; matchmaker=model, kwargs...)
    order = coupling_order(operators)
    params = merge(ff.params, NamedTuple{order}(map(_ -> 0.0, order)))
    errors = merge(ff.method.errors, NamedTuple{order}(map(_ -> nothing, order)))
    bibs = copy(ff.bibs)
    data = copy(ff.data)
    if !isnothing(matchmaker)
        issubset(_names(matchmaker.target), order) || throw(ArgumentError("Unknown matching targets"))
        params, errors = _reset_params(matchmaker, params, errors)
        push!(bibs, matchmaker.bib)
        if !isnothing(model)
            errors = merge(Base.structdiff(errors,NamedTuple{model.source}),model.errors)
            for d in model.data
                any(existing -> existing.tag == d.tag, data) && continue
                push!(data,d)
                push!(bibs,d.bib)
            end
        end
    end
    priors = build_priors(params, errors)
    function evaluate(q2, inputs)
        p = merge(params, inputs)
        function at(t)
            F = ff.method.evaluate(t, inputs)
            ismissing(F) && return missing
            charges = if isnothing(matchmaker)
                p
            else
                targets = _match(matchmaker, p)(t)
                issetequal(keys(targets), _names(matchmaker.target)) ||
                    throw(ArgumentError("Matching output does not match the declared operator targets"))
                merge(p, targets)
            end
            c = couplings_to_vector(NamedTuple{order}(charges), operators)
            # A zero-valued dual coefficient can still carry a nonzero derivative.
            result = real(dot(c, F * c))
            isfinite(result) || _domain(t, "Non-finite WIMP contraction")
            result >= 0 || _domain(result, "Negative spin-averaged squared amplitude")
            return result
        end
        return broadcast(t -> _sample(at, isotope, t), q2)
    end
    method = POIMethod(evaluate, errors, NamedTuple{keys(priors)}(params); curried=true, allowed=keys(params))
    return WIMPNREFTResponseMatrix(data, params, priors, merge_bibliographies(bibs),
                                   method, collect(Symbol, keys(priors)))
end

end # module WIMPNREFTFormFactors
