"""Indexed heavy-mediator reductions to proton and neutron NREFT coefficients."""
module WIMPNREFTMatching

using ..Nuclere: Data, MatchMaker
using ..Matchmakers: _nucleon_inputs, _AXIAL_TAGS, _TENSOR_TAGS, _FRACTION_TAGS, _heavy_fraction
import ..Matchmakers: _match

export configure, term_index, WIMPMatching

struct WIMPMatching <: MatchMaker
    source::Tuple{Vararg{Symbol}}
    rules::Function
    target::Tuple{Vararg{Symbol}}
    params::NamedTuple
    errors::NamedTuple
    bib::String
    data::Vector{Data}
    terms::Tuple{Vararg{Symbol}}
    wimp_spin::Real
    operators::Tuple{Vararg{Int}}
end

const _mediators = (
    mphi=(0,:uncharged), mG=(1,:uncharged), mQ=(1//2,:charged),
    mPhi=(0,:charged), mV=(1,:charged))

function _row(spin, mass, a, b, current, ops, rule)
    mediator_spin, mediator_charge = _mediators[mass]
    return (; wimp_spin=spin, mediator_spin, mediator_charge, mass, a, b, current, ops, rule)
end

_diff(a,b) = abs2(a)-abs2(b)
_sum(a,b) = abs2(a)+abs2(b)
_odd(a,b) = conj(a)*b-conj(b)*a
_even(a,b) = conj(a)*b+conj(b)*a

# Each rule returns the coefficients in ops order before the common nucleon
# matrix element and mediator denominator. r = mN/m_chi and x = q²/mN².
const _rows = (
    VII_1 = _row(0,:mphi,:g1,:h1,:S,(1,), (a,b,r,x)->(a*b,)),
    VII_2 = _row(0,:mphi,:g1,:h2,:P,(10,), (a,b,r,x)->(a*b,)),
    VII_3 = _row(0,:mG,:g4,:h3,:V,(), (a,b,r,x)->()),
    VII_4 = _row(0,:mG,:g4,:h4,:A,(10,), (a,b,r,x)->(2im*a*b*r,)),
    VII_5 = _row(0,:mQ,:y1,:y2,:S,(1,), (a,b,r,x)->(_diff(a,b),)),
    VII_6 = _row(0,:mQ,:y1,:y2,:P,(10,), (a,b,r,x)->(-im*_odd(a,b),)),

    VIII_1 = _row(1//2,:mphi,:lambda1,:h1,:S,(1,), (a,b,r,x)->(a*b,)),
    VIII_2 = _row(1//2,:mphi,:lambda1,:h2,:P,(10,), (a,b,r,x)->(a*b,)),
    VIII_3 = _row(1//2,:mphi,:lambda2,:h1,:S,(11,), (a,b,r,x)->(-a*b*r,)),
    VIII_4 = _row(1//2,:mphi,:lambda2,:h2,:P,(6,), (a,b,r,x)->(a*b*r,)),
    VIII_5 = _row(1//2,:mG,:lambda3,:h3,:V,(1,), (a,b,r,x)->(-a*b,)),
    VIII_6 = _row(1//2,:mG,:lambda3,:h4,:A,(7,9), (a,b,r,x)->(2a*b,-2a*b*r)),
    VIII_7 = _row(1//2,:mG,:lambda4,:h3,:V,(8,9), (a,b,r,x)->(-2a*b,-2a*b)),
    VIII_8 = _row(1//2,:mG,:lambda4,:h4,:A,(4,), (a,b,r,x)->(4a*b,)),

    IX_1 = _row(1//2,:mPhi,:l1,:l2,:S,(1,), (a,b,r,x)->(-_diff(a,b)/4,)),
    IX_2 = _row(1//2,:mPhi,:l1,:l2,:P,(10,), (a,b,r,x)->(im*_odd(a,b)/4,)),
    IX_3 = _row(1//2,:mPhi,:l1,:l2,:S,(11,), (a,b,r,x)->(-im*_odd(a,b)*r/4,)),
    IX_4 = _row(1//2,:mPhi,:l1,:l2,:P,(6,), (a,b,r,x)->(_diff(a,b)*r/4,)),
    IX_5 = _row(1//2,:mPhi,:l1,:l2,:V,(1,), (a,b,r,x)->(-_sum(a,b)/4,)),
    IX_6 = _row(1//2,:mPhi,:l1,:l2,:V,(8,9), (a,b,r,x)->(_even(a,b)/2,_even(a,b)/2)),
    IX_7 = _row(1//2,:mPhi,:l1,:l2,:A,(7,9), (a,b,r,x)->(_even(a,b)/2,-_even(a,b)*r/2)),
    IX_8 = _row(1//2,:mPhi,:l1,:l2,:A,(4,), (a,b,r,x)->(-_sum(a,b),)),
    IX_9 = _row(1//2,:mPhi,:l1,:l2,:T,(4,), (a,b,r,x)->(-_diff(a,b),)),
    IX_10 = _row(1//2,:mPhi,:l1,:l2,:T,(10,11,12),
                 (a,b,r,x)->(-im*_odd(a,b),im*r*_odd(a,b),-4*_odd(a,b))),
    IX_11 = _row(1//2,:mV,:d1,:d2,:S,(1,), (a,b,r,x)->(-_diff(a,b)/4,)),
    IX_12 = _row(1//2,:mV,:d1,:d2,:P,(10,), (a,b,r,x)->(-im*_odd(a,b)/4,)),
    IX_13 = _row(1//2,:mV,:d1,:d2,:S,(11,), (a,b,r,x)->(-im*_odd(a,b)*r/4,)),
    IX_14 = _row(1//2,:mV,:d1,:d2,:P,(6,), (a,b,r,x)->(-_diff(a,b)*r/4,)),
    IX_15 = _row(1//2,:mV,:d1,:d2,:V,(1,), (a,b,r,x)->(_sum(a,b)/8,)),
    IX_16 = _row(1//2,:mV,:d1,:d2,:V,(8,9), (a,b,r,x)->(-_even(a,b)/4,-_even(a,b)/4)),
    IX_17 = _row(1//2,:mV,:d1,:d2,:A,(7,9), (a,b,r,x)->(_even(a,b)/4,-_even(a,b)*r/4)),
    IX_18 = _row(1//2,:mV,:d1,:d2,:A,(4,), (a,b,r,x)->(-_sum(a,b)/2,)),

    X_1 = _row(1,:mphi,:b1,:h1,:S,(1,), (a,b,r,x)->(a*b,)),
    X_2 = _row(1,:mphi,:b1,:h2,:P,(10,), (a,b,r,x)->(a*b,)),
    X_3 = _row(1,:mG,:b5,:h3,:V,(), (a,b,r,x)->()),
    X_4 = _row(1,:mG,:b5,:h4,:A,(10,), (a,b,r,x)->(-3a*b*r,)),
    X_5 = _row(1,:mG,:b6,:h3,:V,(5,6,4), (a,b,r,x)->(real(a)*b*r,real(a)*b*r,-x*real(a)*b*r)),
    X_6 = _row(1,:mG,:b6,:h4,:A,(9,), (a,b,r,x)->(-2real(a)*b*r,)),
    X_7 = _row(1,:mG,:b6,:h3,:V,(17,), (a,b,r,x)->(-4imag(a)*b*r,)),
    X_8 = _row(1,:mG,:b6,:h4,:A,(18,), (a,b,r,x)->(4imag(a)*b*r,)),
    X_9 = _row(1,:mG,:b7,:h3,:V,(11,), (a,b,r,x)->(real(a)*b*r,)),
    X_10 = _row(1,:mG,:b7,:h4,:A,(4,6,14),
                (a,b,r,x)->(im*x*r^2*real(a)*b,-im*r^2*real(a)*b,-2r*real(a)*b)),
    X_11 = _row(1,:mG,:b7,:h3,:V,(8,9), (a,b,r,x)->(2imag(a)*b,2imag(a)*b)),
    X_12 = _row(1,:mG,:b7,:h4,:A,(4,), (a,b,r,x)->(4imag(a)*b,)),
    X_13S = _row(1,:mQ,:y3,:y4,:S,(1,), (a,b,r,x)->(_diff(a,b),)),
    X_13T = _row(1,:mQ,:y3,:y4,:T,(4,), (a,b,r,x)->(2*_diff(a,b),)),
    X_14P = _row(1,:mQ,:y3,:y4,:P,(10,), (a,b,r,x)->(-im*_odd(a,b),)),
    X_14T = _row(1,:mQ,:y3,:y4,:T,(11,12,18),
                (a,b,r,x)->(-im*_odd(a,b),2im*_odd(a,b),2im*_odd(a,b)))
)

"""List reductions by table and row, optionally filtering the WIMP and mediator quantum numbers."""
function term_index(; wimp_spin=nothing, mediator_spin=nothing, mediator_charge=nothing)
    return (; (k => Base.structdiff(v,NamedTuple{(:rule,)}) for (k,v) in pairs(_rows)
        if (isnothing(wimp_spin) || wimp_spin == v.wimp_spin) &&
           (isnothing(mediator_spin) || mediator_spin == v.mediator_spin) &&
           (isnothing(mediator_charge) || mediator_charge == v.mediator_charge))...)
end

const _light = (:u,:d,:s)
const _heavy = (:c,:b,:t)
_flavors(current) = current in (:S,:P) ? (_light...,_heavy...) : current == :V ? (:u,:d) : _light

function _inputs(currents)
    tags = (;)
    :S in currents && (tags = merge(tags, _FRACTION_TAGS))
    if :P in currents
        tags = merge(tags,(; (Symbol(:P,q,:_,n) => "pseudoscalar.$nucleon.$q"
            for (n,nucleon) in ((:p,"proton"),(:n,"neutron")) for q in (_light...,:G))...))
    end
    for q in (:S in currents ? (_light...,_heavy...) : :P in currents ? _heavy : ())
        tags = merge(tags, (; Symbol(:m_,q) => "masses.quark.$q"))
    end
    :A in currents && (tags = merge(tags, _AXIAL_TAGS))
    :T in currents && (tags = merge(tags, _TENSOR_TAGS))
    return _nucleon_inputs(tags; derived=:S in currents ? ["derived.scalar.heavy"] : String[])
end

function _weight(p, current, q, n)
    flavor = n == :p || q == :s ? q : q == :u ? :d : :u
    current == :V && return flavor == :u ? 2 : 1
    current == :A && return p[Symbol(:Delta_,flavor,:_p)]
    current == :T && return q == :s ? p.Ts : p[Symbol(:T,flavor,:_p)]
    current == :P && q in _light && return p[Symbol(:P,q,:_,n)]
    mq = p[Symbol(:m_,q)]
    isfinite(mq) && mq > 0 || throw(DomainError(mq,"Invalid $q quark mass"))
    current == :P && return -p[Symbol(:PG_,n)]/mq
    fu, fd = p[Symbol(:fu_,n)], p[Symbol(:fd_,n)]
    f = q == :u ? fu : q == :d ? fd : q == :s ? p.fs : _heavy_fraction(fu, fd, p.fs)
    return p.mN*f/mq
end

_key(i,n) = Symbol(:c,i,:_,n)
_vertex(k,q,mode) = mode == :quark ? Symbol(k,:_,q) : k

function _mass(m, key)
    isfinite(m) && m > 0 || throw(DomainError(m,"$key mass scale must be positive and finite"))
    return m
end

function _reduce(rows, target, mode, qsq, p)
    isfinite(qsq) && qsq >= 0 || throw(DomainError(qsq,"q2_gev2 must be non-negative and finite"))
    haskey(p,:m_chi) || throw(ArgumentError("Matching requires the WIMP mass m_chi in GeV"))
    r = _mass(p.mN,:mN)/_mass(p.m_chi,:m_chi)
    x = qsq/p.mN^2
    result = Dict{Symbol,Number}(k => 0.0 for k in target)
    for row in rows
        mass = _mass(p[row.mass],row.mass)
        denom = row.mass == :mQ ? mass*p.m_chi : mass^2
        for q in _flavors(row.current)
            a = row.mediator_charge == :charged ? p[_vertex(row.a,q,mode)] : p[row.a]
            b = p[_vertex(row.b,q,mode)]
            coefficients = row.rule(a,b,r,x)
            for n in (:p,:n)
                factor = _weight(p,row.current,q,n)/denom
                for (i,c) in zip(row.ops,coefficients)
                    result[_key(i,n)] += c*factor
                end
            end
        end
    end
    all(isfinite,values(result)) || throw(DomainError(qsq,"Non-finite matched coefficients"))
    return NamedTuple{target}(map(k -> result[k],target))
end

"""Select compatible reductions by row or quantum numbers. Supply mediator masses in GeV."""
function configure(; terms=nothing, wimp_spin=nothing, mediator_spin=nothing,
                   mediator_charge=nothing, hadronic_mode=:quark, params::NamedTuple=(;))
    hadronic_mode in (:quark,:universal) || throw(ArgumentError("Expected :quark or :universal"))
    index = term_index(; wimp_spin, mediator_spin, mediator_charge)
    ids = isnothing(terms) ? keys(index) : terms isa Symbol ? (terms,) : Tuple(terms)
    !isempty(ids) && allunique(ids) && all(k -> haskey(index,k),ids) ||
        throw(ArgumentError("Unknown, duplicate or incompatible matching rows: $ids"))
    rows = [_rows[k] for k in ids]
    spin = first(rows).wimp_spin
    all(r -> r.wimp_spin == spin,rows) || throw(ArgumentError("Select one WIMP spin"))
    ops = Tuple(sort(unique(i for row in rows for i in row.ops)))
    target = Tuple(_key(i,n) for i in ops for n in (:p,:n))
    masses = Tuple(unique(row.mass for row in rows))
    for k in masses
        haskey(params,k) || throw(ArgumentError("Missing mediator mass $k for $ids"))
        _mass(params[k],k)
    end
    vertices = Symbol[]
    for row in rows, q in _flavors(row.current)
        push!(vertices,row.mediator_charge == :charged ? _vertex(row.a,q,hadronic_mode) : row.a,
              _vertex(row.b,q,hadronic_mode))
    end
    unique!(vertices)
    extra = setdiff(keys(params),masses,vertices)
    isempty(extra) || throw(ArgumentError("Unknown matching inputs: $extra"))
    uv = (; (k => get(params,k,0.0) for k in vertices)...)
    had = _inputs(unique(r.current for r in rows))
    nominal = merge(uv,NamedTuple{masses}(params),Base.structdiff(had.params,NamedTuple{(:mN,)}))
    errors = merge(map(_ -> nothing,uv),had.errors)
    function rules(q2,p)
        extra = setdiff(keys(p),keys(nominal),(:m_chi,:mN))
        isempty(extra) || throw(ArgumentError("Unknown matching inputs: $extra"))
        return _reduce(rows,target,hadronic_mode,q2*had.hbarc^2,merge(had.params,nominal,p))
    end
    return WIMPMatching(keys(nominal),rules,target,nominal,errors,"10.1103/PhysRevD.92.063515",
                        had.data,ids,spin,ops)
end

# Kinematic parameters belong to the enclosing amplitude, not to a second UV parameter set.
function _match(mm::WIMPMatching,p::NamedTuple)
    inputs = NamedTuple{(mm.source...,:m_chi,:mN)}(p)
    return q2 -> mm.rules(q2,inputs)
end

end
