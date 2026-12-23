using WignerSymbols: wigner3j, wigner6j

_six(a,b,c,d,e,f) = wigner6j(Float64, a,b,c,d,e,f)
_three(a,b,c) = wigner3j(Float64, a,b,c,0,0,0)
_dim(j) = 2j + 1
_phase(n) = isodd(n) ? -1 : 1

# Recouple orbital and spin tensors with the middle row (1/2, 1/2, 1).
function _spin9(lp,l,k,jp,j,L)
    h = 1//2
    return sum(abs(l-1):l+1) do g
        _dim(g) * _six(lp,l,k,1,L,g) * _six(h,h,1,l,g,j) * _six(jp,j,L,g,lp,h)
    end
end

function _orbit(N, j2)
    l = (j2+1) ÷ 2
    isodd(N-l) && (l -= 1)
    return ((N-l) ÷ 2, l, j2//2)
end

# Gamma(n+1/2), for nonnegative integer n.
_half_gamma(n) = sqrt(π) * prod(k -> k-0.5, 1:n; init=1.0)

# Accumulate the terminating 1F1(-d; K+3/2; y) after factoring out exp(-y).
function _kummer!(p, offset, d, K, a)
    for i in 0:d
        p[offset+i+1] += a
        a *= (i-d) / ((i+1)*(K+1.5+i))
    end
end

function _radial(bra, ket, K, shift, degree)
    np, lp, _ = bra
    n, l, _ = ket
    grad = !iszero(shift)
    p = zeros(degree+1)
    scale = 2.0^(K-grad) / prod(1:2:2K+1) *
        sqrt(factorial(np)*factorial(n)*_half_gamma(np+lp+1)*_half_gamma(n+l+1))
    for r in 0:n, s in 0:np
        d = (l+lp-K+grad) ÷ 2 + r+s
        a = scale * _phase(r+s) * _half_gamma(d+K+1-grad) /
            (factorial(r)*factorial(s)*factorial(n-r)*factorial(np-s)*
             _half_gamma(l+r+1)*_half_gamma(lp+s+1))
        offset = (K-grad) ÷ 2
        if grad
            _kummer!(p, offset, d, K, -a*(d+K+0.5))
            _kummer!(p, offset, d-1, K, a*(shift == 1 ? 2r : 2l+2r+1))
        else
            _kummer!(p, offset, d, K, a)
        end
    end
    return p
end

function _single_particle(row, degree)
    L = row.L
    bra, ket = _orbit(row.Np,row.jp2), _orbit(row.N,row.j2)
    _, lp, jp = bra
    _, l, j = ket
    norm = sqrt(_dim(lp)*_dim(jp)*_dim(j)/(4π))
    orbital = _phase(L+Int(j+1//2)) * norm * _six(lp,jp,1//2,j,l,L)
    function scalar(K)
        a = _three(lp,K,l)
        return iszero(a) ? zeros(degree+1) : a * _radial(bra,ket,K,0,degree)
    end
    spin(K) = _phase(lp)*norm*sqrt(6*_dim(l)*_dim(L)*_dim(K)) *
              _spin9(lp,l,K,jp,j,L) * scalar(K)
    function gradient(K, shift)
        u = l+shift
        u < 0 && return zeros(degree+1)
        a = _three(lp,K,u) * sqrt(_dim(u)*max(u,l))
        return iszero(a) ? zeros(degree+1) : a * _radial(bra,ket,K,shift,degree)
    end
    if isodd(L)
        hi, lo = spin(L+1), spin(L-1)
        T = (sqrt(L+1)*lo - sqrt(L)*hi)/sqrt(_dim(L))
        S = (sqrt(L)*lo + sqrt(L+1)*hi)/sqrt(_dim(L))
        D = orbital*_dim(L)*sum(-shift * _six(L,1,L,l,lp,l+shift) * gradient(L,shift)
                                for shift in (-1,1) if l+shift >= 0)
        return (SigmaPrime=T, SigmaPrimePrime=S, Delta=D)
    end
    function spin_orbit(K)
        K < 0 && return zeros(degree+1)
        p = zeros(degree+1)
        for shift in (-1,1)
            l+shift < 0 && continue
            radial = gradient(K,shift)
            for k in min(K,L):max(K,L)
                a = -shift * _phase(L-k) * _dim(k) * _six(K,1,k,1,L,1) *
                    _six(K,1,k,l,lp,l+shift) * _spin9(lp,l,k,jp,j,L)
                p .+= a .* radial
            end
        end
        return 6*_phase(lp+1)*norm*sqrt(_dim(K))*p
    end
    hi, lo = spin_orbit(L+1), spin_orbit(L-1)
    M = orbital*sqrt(_dim(l)*_dim(L))*scalar(L)
    P = sqrt(L+1)*hi + sqrt(L)*lo
    H = sqrt(L+1)*lo - sqrt(L)*hi + spin(L)/2
    return (M=M, PhiPrimePrime=P, PhiTildePrime=H)
end

# Each column maps one density entry to a signed multipole polynomial.
function _density_basis(rows, T)
    degree = maximum(r -> (r.Np+r.N) ÷ 2, rows)
    basis = Dict{Tuple{Symbol,Int},Array{Float64,3}}()
    for (i,r) in enumerate(rows)
        weight = r.tau == 0 ? sqrt(2/(2T+1)) : -sqrt(6T/((2T+1)*(T+1)))
        for (channel,p) in pairs(_single_particle(r,degree))
            channel == :PhiTildePrime && r.L == 0 && continue
            B = get!(basis,(channel,r.L)) do
                zeros(degree+1,2,length(rows))
            end
            B[:,1,i] = weight/2 * p
            B[:,2,i] = _phase(r.tau) * B[:,1,i]
        end
    end
    return basis
end

function _density_polynomials(basis, rho)
    return Dict(k => reshape(reshape(B,:,length(rho))*rho, :,2) for (k,B) in basis)
end

function _density_products(poly, J, y)
    function product(a,b=a)
        result = zeros(typeof(exp(-y)*first(values(poly))[1]),2,2)
        for L in (a in (:M,:PhiPrimePrime) ? 0 : a == :PhiTildePrime ? 2 : 1):2:Int(2J)
            A, B = poly[a,L], poly[b,L]
            for i in 1:2, j in 1:2
                result[i,j] += evalpoly(y,view(A,:,i))*evalpoly(y,view(B,:,j))
            end
        end
        return exp(-2y)*result
    end
    W = (M=product(:M), PhiPrimePrime=product(:PhiPrimePrime),
         PhiPrimePrimeM=product(:PhiPrimePrime,:M))
    if J > 0
        W = merge(W,(SigmaPrime=product(:SigmaPrime), SigmaPrimePrime=product(:SigmaPrimePrime),
                     Delta=product(:Delta), DeltaSigmaPrime=product(:Delta,:SigmaPrime)))
    end
    return J < 1 ? W : merge(W,(PhiTildePrime=product(:PhiTildePrime),))
end

"""Reduce oscillator one-body densities to proton/neutron W matrices, retaining signed interference."""
function AnandDensity(rows, J, T)
    names = Tuple(Symbol(:rho_, i) for i in eachindex(rows))
    function rules(params)
        basis = _density_basis(rows,T)
        reduce_density(p) = _density_polynomials(basis, collect(values(NamedTuple{names}(p))))
        nominal = reduce_density(params)
        function evaluate(q2, inputs)
            b = get(inputs,:b,params.b)
            isfinite(b) && b > 0 || throw(DomainError(b,"Invalid oscillator length"))
            poly = any(k -> haskey(inputs,k),names) ? reduce_density(merge(params,inputs)) : nominal
            return _density_products(poly,J,q2*b^2/4)
        end
        return q2 -> (inputs=(;)) -> evaluate(q2,inputs)
    end
    return NuclearResponseParameterization((names..., :b), rules, nothing,
        (; method=:anand_obdm, rows, J, T), (;), "")
end
