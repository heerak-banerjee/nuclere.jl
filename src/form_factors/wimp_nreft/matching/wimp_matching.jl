"""
    wimp_matching.jl

Matching from high-energy WIMP-quark couplings to nucleon-level NREFT coefficients c_i^N
following the coefficient naming conventions of arXiv:1505.03117.
"""
module WIMPNREFTMatching

using ..DataRegistryStore
using ..RuntimeLogs

export configure,
       match_couplings,
       hadronic_match_inputs

const _HADRONIC_DATA_PATH = joinpath(@__DIR__, "..", "..", "..", "data", "hadronic_data.toml")

const _NREFT_COUPLING_KEYS = (
    :c1_p, :c1_n,
    :c3_p, :c3_n,
    :c4_p, :c4_n,
    :c5_p, :c5_n,
    :c6_p, :c6_n,
    :c7_p, :c7_n,
    :c8_p, :c8_n,
    :c9_p, :c9_n,
    :c10_p, :c10_n,
    :c11_p, :c11_n,
    :c12_p, :c12_n,
    :c13_p, :c13_n,
    :c14_p, :c14_n,
    :c15_p, :c15_n,
    :c17_p, :c17_n,
    :c18_p, :c18_n,
)

const _ZERO_COUPLINGS = NamedTuple{_NREFT_COUPLING_KEYS}(ntuple(_ -> 0.0, length(_NREFT_COUPLING_KEYS)))

_cset(c, p::Symbol, n::Symbol, vp, vn) = merge(c, NamedTuple{(p, n)}((vp, vn)))
_im() = complex(0.0, 1.0)

function _fail_with_runtime_log(message::String; context::NamedTuple=NamedTuple())
    RuntimeLogs.log_runtime!(:error, message; context=context)
    throw(DomainError(context, message))
end

function _parse_spin(spin)
    spin in (0, 0.0, 0//1, :spin0, :scalar) && return 0
    spin in (1//2, 0.5, :spin_half, :spin1_2, :fermion) && return 1//2
    spin in (1, 1.0, 1//1, :spin1, :vector) && return 1
    error("Unsupported WIMP spin '$spin'. Use 0, 1//2, or 1.")
end

function _ensure_hadronic_loaded(path::String)
    try
        DataRegistryStore.get_term_raw(:scalar, :proton, :u)
    catch
        DataRegistryStore.load(:hadronic, path)
    end
end

_coeff(path...) = DataRegistryStore.get_term_raw(path...).coeff
_coeff_index(path...; index::Int) = DataRegistryStore.get_term_raw(path...; index=index).coeff

function hadronic_match_inputs(; hadronic_data_path::String=_HADRONIC_DATA_PATH)
    _ensure_hadronic_loaded(hadronic_data_path)

    mN_p = _coeff(:masses, :nucleon, :proton)
    mN_n = _coeff(:masses, :nucleon, :neutron)
    mq_u = _coeff_index(:masses, :quark; index=1)
    mq_d = _coeff_index(:masses, :quark; index=2)
    mq_s = _coeff_index(:masses, :quark; index=3)
    mq = (u=mq_u, d=mq_d, s=mq_s, c=1.27, b=4.18, t=172.76)

    fTp = (u=_coeff(:scalar, :proton, :u), d=_coeff(:scalar, :proton, :d), s=_coeff(:scalar, :strange))
    fTn = (u=_coeff(:scalar, :neutron, :u), d=_coeff(:scalar, :neutron, :d), s=_coeff(:scalar, :strange))
    fTG = (p=1 - (fTp.u + fTp.d + fTp.s), n=1 - (fTn.u + fTn.d + fTn.s))

    Δp = (u=_coeff(:axial, :quark, :u), d=_coeff(:axial, :quark, :d), s=_coeff(:axial, :quark, :s))
    Δn = (u=Δp.d, d=Δp.u, s=Δp.s)

    # Pseudoscalar defaults from 1505.03117 Appendix C Eq. (C7)
    Δtilde_p = (u=110.55, d=-107.17, s=-3.37, G=395.2e-3)
    Δtilde_n = (u=-108.03, d=108.60, s=-0.57, G=35.7e-3)

    # Tensor charges in isospin-symmetric approximation.
    δp = (u=_coeff(:tensor, :proton, :u, Symbol("1")), d=_coeff(:tensor, :proton, :d, Symbol("1")), s=_coeff(:tensor, :proton, :s, Symbol("1")))
    δn = (u=δp.d, d=δp.u, s=_coeff(:tensor, :neutron, :s, Symbol("1")))

    # Vector number operators for valence u,d quarks.
    Nvec = (p=(u=2.0, d=1.0), n=(u=1.0, d=2.0))

    return (
        mN=(p=mN_p, n=mN_n),
        mq=mq,
        fT=(p=fTp, n=fTn),
        fTG=fTG,
        Δ=(p=Δp, n=Δn),
        Δtilde=(p=Δtilde_p, n=Δtilde_n),
        δ=(p=δp, n=δn),
        Nvec=Nvec,
    )
end

function _hN_from_quark(params::NamedTuple, had)
    h1p = params.h1_u * had.mN.p / had.mq.u * had.fT.p.u +
          params.h1_d * had.mN.p / had.mq.d * had.fT.p.d +
          params.h1_s * had.mN.p / had.mq.s * had.fT.p.s +
          (2 / 27) * had.fTG.p * (params.h1_c * had.mN.p / had.mq.c + params.h1_b * had.mN.p / had.mq.b + params.h1_t * had.mN.p / had.mq.t)
    h1n = params.h1_u * had.mN.n / had.mq.u * had.fT.n.u +
          params.h1_d * had.mN.n / had.mq.d * had.fT.n.d +
          params.h1_s * had.mN.n / had.mq.s * had.fT.n.s +
          (2 / 27) * had.fTG.n * (params.h1_c * had.mN.n / had.mq.c + params.h1_b * had.mN.n / had.mq.b + params.h1_t * had.mN.n / had.mq.t)

    h2p = params.h2_u * had.Δtilde.p.u + params.h2_d * had.Δtilde.p.d + params.h2_s * had.Δtilde.p.s -
          had.Δtilde.p.G * (params.h2_c / had.mq.c + params.h2_b / had.mq.b + params.h2_t / had.mq.t)
    h2n = params.h2_u * had.Δtilde.n.u + params.h2_d * had.Δtilde.n.d + params.h2_s * had.Δtilde.n.s -
          had.Δtilde.n.G * (params.h2_c / had.mq.c + params.h2_b / had.mq.b + params.h2_t / had.mq.t)

    h3p = 2 * params.h3_u + params.h3_d
    h3n = params.h3_u + 2 * params.h3_d

    h4p = params.h4_u * had.Δ.p.u + params.h4_d * had.Δ.p.d + params.h4_s * had.Δ.p.s
    h4n = params.h4_u * had.Δ.n.u + params.h4_d * had.Δ.n.d + params.h4_s * had.Δ.n.s

    fTsum = (p=had.fT.p.u + had.fT.p.d + had.fT.p.s, n=had.fT.n.u + had.fT.n.d + had.fT.n.s)
    Δsum = (p=had.Δ.p.u + had.Δ.p.d + had.Δ.p.s, n=had.Δ.n.u + had.Δ.n.d + had.Δ.n.s)
    δsum = (p=had.δ.p.u + had.δ.p.d + had.δ.p.s, n=had.δ.n.u + had.δ.n.d + had.δ.n.s)
    Δtilde_sum = (p=had.Δtilde.p.u + had.Δtilde.p.d + had.Δtilde.p.s, n=had.Δtilde.n.u + had.Δtilde.n.d + had.Δtilde.n.s)

    return (
        h1=(p=h1p, n=h1n),
        h2=(p=h2n, n=h2n), # corrected below in merge to keep shape stable
        h3=(p=h3p, n=h3n),
        h4=(p=h4p, n=h4n),
        fT=fTsum,
        Δ=Δsum,
        δ=δsum,
        Δtilde=Δtilde_sum,
        N=(p=3.0, n=3.0),
        mN=had.mN,
    ) |> x -> merge(x, (h2=(p=h2p, n=h2n),))
end

function _hN_universal(params::NamedTuple)
    return (
        h1=(p=12.31 * params.h1, n=11.93 * params.h1),
        h2=(p=-0.28 * params.h2, n=-0.07 * params.h2),
        h3=(p=3.0 * params.h3, n=3.0 * params.h3),
        h4=(p=0.33 * params.h4, n=0.33 * params.h4),
        fT=(p=12.31, n=11.93),
        Δ=(p=0.33, n=0.33),
        δ=(p=0.564, n=0.564),
        Δtilde=(p=-0.28, n=-0.07),
        N=(p=3.0, n=3.0),
        mN=(p=0.9382720813, n=0.9395654133),
    )
end

function _as_hN(params::NamedTuple; hadronic_mode::Symbol, hadronic_data_path::String)
    if hadronic_mode == :universal
        return _hN_universal(params)
    elseif hadronic_mode == :quark
        had = hadronic_match_inputs(; hadronic_data_path=hadronic_data_path)
        return _hN_from_quark(params, had)
    end
    error("Unsupported hadronic_mode '$hadronic_mode'. Use :universal or :quark.")
end

function _spin0_uncharged(params::NamedTuple, hN)
    c = _ZERO_COUPLINGS
    c1p = hN.h1.p * params.g1 / params.mphi^2
    c1n = hN.h1.n * params.g1 / params.mphi^2
    c10p = -_im() * hN.h2.p * params.g1 / params.mphi^2 + 2 * _im() * params.g4 * hN.h4.p / params.mG^2 * hN.mN.p / params.mS
    c10n = -_im() * hN.h2.n * params.g1 / params.mphi^2 + 2 * _im() * params.g4 * hN.h4.n / params.mG^2 * hN.mN.n / params.mS
    c = _cset(c, :c1_p, :c1_n, c1p, c1n)
    c = _cset(c, :c10_p, :c10_n, c10p, c10n)
    return c
end

function _spin0_charged(params::NamedTuple, hN)
    c = _ZERO_COUPLINGS
    pref = 1 / (params.mQ * params.mS)
    y1sq, y2sq = abs2(params.y1), abs2(params.y2)
    y21 = conj(params.y2) * params.y1 - conj(params.y1) * params.y2
    c1 = ((y1sq - y2sq) * pref)
    c10 = (_im() * y21 * pref)
    c = _cset(c, :c1_p, :c1_n, c1 * hN.fT.p, c1 * hN.fT.n)
    c = _cset(c, :c10_p, :c10_n, c10 * hN.Δtilde.p, c10 * hN.Δtilde.n)
    return c
end

function _spinhalf_uncharged(params::NamedTuple, hN)
    c = _ZERO_COUPLINGS
    c = _cset(c, :c1_p, :c1_n,
        hN.h1.p * params.lambda1 / params.mphi^2 - hN.h3.p * params.lambda3 / params.mG^2,
        hN.h1.n * params.lambda1 / params.mphi^2 - hN.h3.n * params.lambda3 / params.mG^2,
    )
    c = _cset(c, :c4_p, :c4_n, 4 * hN.h4.p * params.lambda4 / params.mG^2, 4 * hN.h4.n * params.lambda4 / params.mG^2)
    c = _cset(c, :c6_p, :c6_n,
        hN.h2.p * params.lambda2 * hN.mN.p / (params.mphi^2 * params.mchi),
        hN.h2.n * params.lambda2 * hN.mN.n / (params.mphi^2 * params.mchi),
    )
    c = _cset(c, :c7_p, :c7_n, 2 * hN.h4.p * params.lambda3 / params.mG^2, 2 * hN.h4.n * params.lambda3 / params.mG^2)
    c = _cset(c, :c8_p, :c8_n, -2 * hN.h3.p * params.lambda4 / params.mG^2, -2 * hN.h3.n * params.lambda4 / params.mG^2)
    c = _cset(c, :c9_p, :c9_n,
        -2 * hN.h4.p * params.lambda3 * hN.mN.p / (params.mchi * params.mG^2) - 2 * hN.h3.p * params.lambda4 / params.mG^2,
        -2 * hN.h4.n * params.lambda3 * hN.mN.n / (params.mchi * params.mG^2) - 2 * hN.h3.n * params.lambda4 / params.mG^2,
    )
    c = _cset(c, :c10_p, :c10_n, hN.h2.p * params.lambda1 / params.mphi^2, hN.h2.n * params.lambda1 / params.mphi^2)
    c = _cset(c, :c11_p, :c11_n,
        -hN.h1.p * params.lambda2 * hN.mN.p / (params.mphi^2 * params.mchi),
        -hN.h1.n * params.lambda2 * hN.mN.n / (params.mphi^2 * params.mchi),
    )
    return c
end

function _spinhalf_charged(params::NamedTuple, hN)
    c = _ZERO_COUPLINGS
    l12 = conj(params.l1) * params.l2
    l21 = conj(params.l2) * params.l1
    d12 = conj(params.d1) * params.d2
    d21 = conj(params.d2) * params.d1
    l1sq, l2sq = abs2(params.l1), abs2(params.l2)
    d1sq, d2sq = abs2(params.d1), abs2(params.d2)

    a = (l2sq - l1sq) / (4 * params.mPhi^2)
    b = (d2sq - d1sq) / (4 * params.mV^2)
    cN = (-l2sq + l1sq) / (4 * params.mPhi^2) + (d2sq + d1sq) / (8 * params.mV^2)
    sN = (l12 - l21) / (2 * params.mPhi^2) + (d12 + d21) / (4 * params.mV^2)
    vN = (l12 - l21) / (2 * params.mPhi^2) - (d12 + d21) / (4 * params.mV^2)
    pN = _im() * ((l12 - l21) / (4 * params.mPhi^2) + (d21 - d12) / (4 * params.mV^2))
    qN = _im() * ((l21 - l12) / (4 * params.mPhi^2) + (d21 - d12) / (4 * params.mV^2))
    tN = (l21 - l12) / (params.mPhi^2)

    for (s, mN, fT, Δ, δ, Δt, Nn) in ((:p, hN.mN.p, hN.fT.p, hN.Δ.p, hN.δ.p, hN.Δtilde.p, hN.N.p),
                                       (:n, hN.mN.n, hN.fT.n, hN.Δ.n, hN.δ.n, hN.Δtilde.n, hN.N.n))
        c1 = (a + b) * fT + cN * Nn
        c4 = (l2sq - l1sq) / params.mPhi^2 * δ - ((l1sq + l2sq) / params.mPhi^2 + (d2sq - d1sq) / (2 * params.mV^2)) * Δ
        c6 = (a + b) * (mN / params.mchi) * Δt
        c7 = sN * Δ
        c8 = vN * Nn
        c9 = vN * Nn - vN * (mN / params.mchi) * Δ
        c10 = pN * Δt - _im() * (l12 - l21) / params.mPhi^2 * δ
        c11 = qN * (mN / params.mchi) * fT + _im() * (l12 - l21) / params.mPhi^2 * (mN / params.mchi) * δ
        c12 = tN * δ

        c = merge(c, NamedTuple{(Symbol("c1_$s"), Symbol("c4_$s"), Symbol("c6_$s"), Symbol("c7_$s"),
                                 Symbol("c8_$s"), Symbol("c9_$s"), Symbol("c10_$s"), Symbol("c11_$s"), Symbol("c12_$s"))}(
            (c1, c4, c6, c7, c8, c9, c10, c11, c12)))
    end
    return c
end

function _spin1_uncharged(params::NamedTuple, hN)
    c = _ZERO_COUPLINGS
    q2 = params.q2_gev2
    b6r, b6i = real(params.b6), imag(params.b6)
    b7r, b7i = real(params.b7), imag(params.b7)

    for (s, mN, h1, h2, h3, h4) in ((:p, hN.mN.p, hN.h1.p, hN.h2.p, hN.h3.p, hN.h4.p),
                                     (:n, hN.mN.n, hN.h1.n, hN.h2.n, hN.h3.n, hN.h4.n))
        c1 = params.b1 * h1 / params.mphi^2
        c4 = 4 * _im() * b7i * h4 / params.mG^2 + _im() * q2 / params.mX^2 * b7r * h4 / params.mG^2 -
             q2 / (params.mX * mN) * b6r * h3 / params.mG^2
        c5 = b6r * h3 / params.mG^2 * mN / params.mX
        c6 = b6r * h3 / params.mG^2 * mN / params.mX - _im() * b7r * h4 / params.mG^2 * (mN^2 / params.mX^2)
        c8 = 2 * _im() * b7i * h3 / params.mG^2
        c9 = -2 * b6r * h4 / params.mG^2 * mN / params.mX + 2 * _im() * b7i * h3 / params.mG^2
        c10 = params.b1 * h2 / params.mphi^2 - 3 * params.b5 * h4 / params.mG^2 * mN / params.mX
        c11 = b7r * h3 / params.mG^2 * mN / params.mX
        c14 = -2 * b7r * h4 / params.mG^2 * mN / params.mX
        c17 = -4 * _im() * b6i * h3 / params.mG^2 * mN / params.mX
        c18 = 4 * _im() * b6i * h4 / params.mG^2 * mN / params.mX
        c = merge(c, NamedTuple{(Symbol("c1_$s"), Symbol("c4_$s"), Symbol("c5_$s"), Symbol("c6_$s"), Symbol("c8_$s"),
                                 Symbol("c9_$s"), Symbol("c10_$s"), Symbol("c11_$s"), Symbol("c14_$s"), Symbol("c17_$s"), Symbol("c18_$s"))}(
            (c1, c4, c5, c6, c8, c9, c10, c11, c14, c17, c18)))
    end
    return c
end

function _spin1_charged(params::NamedTuple, hN)
    c = _ZERO_COUPLINGS
    pref = 1 / (params.mQ * params.mX)
    y3sq, y4sq = abs2(params.y3), abs2(params.y4)
    y43 = conj(params.y4) * params.y3 - conj(params.y3) * params.y4
    y34 = conj(params.y3) * params.y4 - conj(params.y4) * params.y3

    for (s, fT, δ, Δt) in ((:p, hN.fT.p, hN.δ.p, hN.Δtilde.p),
                           (:n, hN.fT.n, hN.δ.n, hN.Δtilde.n))
        c1 = (y3sq - y4sq) * pref * fT
        c4 = (2 * y3sq - y4sq) * pref * δ
        c10 = _im() * y43 * pref * Δt
        c11 = _im() * y43 * pref * δ
        c12 = 2 * _im() * y34 * pref * δ
        c18 = -2 * _im() * y43 * pref * δ
        c = merge(c, NamedTuple{(Symbol("c1_$s"), Symbol("c4_$s"), Symbol("c10_$s"), Symbol("c11_$s"), Symbol("c12_$s"), Symbol("c18_$s"))}(
            (c1, c4, c10, c11, c12, c18)))
    end
    return c
end

function match_couplings(; wimp_spin=1//2, mediator_charge::Symbol=:uncharged, hadronic_mode::Symbol=:universal,
    hadronic_data_path::String=_HADRONIC_DATA_PATH, params::NamedTuple)
    spin = _parse_spin(wimp_spin)
    validated_params = merge(_default_params(), params)
    _validate_matching_kinematics(validated_params)
    hN = _as_hN(validated_params; hadronic_mode=hadronic_mode, hadronic_data_path=hadronic_data_path)
    if spin == 0 && mediator_charge == :uncharged
        return _spin0_uncharged(validated_params, hN)
    elseif spin == 0 && mediator_charge == :charged
        return _spin0_charged(validated_params, hN)
    elseif spin == 1//2 && mediator_charge == :uncharged
        return _spinhalf_uncharged(validated_params, hN)
    elseif spin == 1//2 && mediator_charge == :charged
        return _spinhalf_charged(validated_params, hN)
    elseif spin == 1 && mediator_charge == :uncharged
        return _spin1_uncharged(validated_params, hN)
    elseif spin == 1 && mediator_charge == :charged
        return _spin1_charged(validated_params, hN)
    end
    error("Unsupported matching combination spin='$wimp_spin', mediator_charge='$mediator_charge'.")
end

function _default_params()
    return (
        # Quark-level inputs (for hadronic_mode=:quark)
        h1_u=0.0, h1_d=0.0, h1_s=0.0, h1_c=0.0, h1_b=0.0, h1_t=0.0,
        h2_u=0.0, h2_d=0.0, h2_s=0.0, h2_c=0.0, h2_b=0.0, h2_t=0.0,
        h3_u=0.0, h3_d=0.0,
        h4_u=0.0, h4_d=0.0, h4_s=0.0,
        # Universal-nucleon shorthand (for hadronic_mode=:universal)
        h1=0.0, h2=0.0, h3=0.0, h4=0.0,
        # Lagrangian couplings from 1505 naming
        g1=0.0, g4=0.0,
        lambda1=0.0, lambda2=0.0, lambda3=0.0, lambda4=0.0,
        b1=0.0, b5=0.0, b6=0.0 + 0.0im, b7=0.0 + 0.0im,
        y1=0.0 + 0.0im, y2=0.0 + 0.0im, y3=0.0 + 0.0im, y4=0.0 + 0.0im,
        l1=0.0 + 0.0im, l2=0.0 + 0.0im, d1=0.0 + 0.0im, d2=0.0 + 0.0im,
        # Mass scales and kinematics
        mphi=1.0, mG=1.0, mS=1.0, mQ=1.0, mchi=1.0, mPhi=1.0, mV=1.0, mX=1.0,
        q2_gev2=0.0,
    )
end

function _validate_matching_kinematics(params::NamedTuple)
    for key in (:mphi, :mG, :mS, :mQ, :mchi, :mPhi, :mV, :mX)
        value = getfield(params, key)
        isfinite(value) || _fail_with_runtime_log(
            "Invalid matching parameter: mass scale must be finite.";
            context=(parameter=key, value=value)
        )
        value > 0 || _fail_with_runtime_log(
            "Invalid matching parameter: mass scale must be positive.";
            context=(parameter=key, value=value)
        )
    end
    q2_gev2 = params.q2_gev2
    isfinite(q2_gev2) || _fail_with_runtime_log(
        "Invalid matching parameter: q2_gev2 must be finite.";
        context=(parameter=:q2_gev2, value=q2_gev2)
    )
    q2_gev2 >= 0 || _fail_with_runtime_log(
        "Invalid matching parameter: q2_gev2 must be non-negative.";
        context=(parameter=:q2_gev2, value=q2_gev2)
    )
    return nothing
end

function configure(; wimp_spin=1//2, mediator_charge::Symbol=:uncharged, hadronic_mode::Symbol=:universal,
    hadronic_data_path::String=_HADRONIC_DATA_PATH)
    defaults = _default_params()
    priors = map(_ -> nothing, defaults)
    response = p -> match_couplings(;
        wimp_spin=wimp_spin,
        mediator_charge=mediator_charge,
        hadronic_mode=hadronic_mode,
        hadronic_data_path=hadronic_data_path,
        params=merge(defaults, p) |> x -> (_validate_matching_kinematics(x); x),
    )
    return (
        params=defaults,
        priors=priors,
        response=response,
    )
end

end # module WIMPNREFTMatching
