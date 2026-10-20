# PROVENANCE: unchanged copy of code/G12/g12_flat.py of the audit (copied for task E of the post-audit comparison,
# code/post_audit_glavan/E_evolution). Only these comment lines were added; the code below is byte-identical.
"""g12_flat.py -- G12 helper: the corrected nonlocal source of the mode equation EXACTLY in k
(flat representation), derived by a route that is new in G12 (the "E-route"), plus numerical tools.

Purpose
    Independent re-derivation of the right-hand side R_nl(eta, k) of the corrected mode equation (C.27')
    for the corrected nonlocal kernel, keeping everything that C (54) drops.  Used by check_G12b (checks)
    and check_G12c (end-to-end late-time solution).

Input (ledger; corrected nonlocal kernel at x != x', D = 4, rescaled frame, definition sign;
G02: CC-CC part = 0; G03: kinetic part; G04: cross part with weight kappa kappa~ -> 1/12; G11 E2; T28 (8)):
    T := [-i M~^2]_nl = -(kappa^2 H^8/(4 pi)^4) [512 (aa')^3/y^3 + 512 (aa')^3/y^4 + 1920 (aa')^2 (a-a')^2/y^4].
    With y = aa' H^2 s, s = Dx^2 (flat interval), aa' = 1/(H^2 eta eta'), a - a' = aa' H (eta - eta'):
    T = -(kappa^2 H^2/(4 pi)^4) [c3/s^3 + c4p eta eta'/s^4 + c4d (eta - eta')^2/s^4],
    (c3, c4p, c4d) = (384, 0, 1920) kinetic + (128, 512, 0) cross = (512, 512, 1920) total.
    (The conversion is re-checked in check_G12b, part B0.)

Flat representation (one definite distributional extension; any other differs by local terms):
    F = ln(mu^2 s)/s,  1/s^3 := -(1/32) d^4 F,  1/s^4 := -(1/768) d^6 F,  d^2 = flat d'Alembertian in x
    (away from s = 0: d^2 F = -4/s^2, d^2 s^-2 = 8 s^-3, d^2 s^-3 = 24 s^-4 in D = 4).
SK rule (ledger T29-4): M~^2_ret = M~^2_{++} + M~^2_{+-} = i [T_{++} - T_{+-}], no local terms in M~^2_{+-}.
Retarded spatial Fourier transform (derived in the G12 notes from the jump
    F_{++} - F_{+-} = 2 pi i theta(Deta) d_s[theta(-s) ln|mu^2 s|]):
    int d^3r e^{ik.r} i [F_{++} - F_{+-}] = 4 pi^2 theta(D) Lam(D, k),
    Lam(D, k) = int_0^D dr cos(kr) ln(mu^2 (D^2 - r^2))
              = (1/k) { sin(kD) [ln(2 mu^2 D/k) - gamma + Ci(2kD)] - cos(kD) Si(2kD) }       (closed form, G12)
    Lam'(D,k) = cos(kD) [ln(2 mu^2 D/k) - gamma + Ci(2kD)] + sin(kD) Si(2kD),
    (d_D^2 + k^2) Lam = 2 cos(kD)/D.
    Independent check (check_G12b, B1): analytic continuation in the power of s with Bessel functions,
    FT[i Delta s^lam] = B(lam) = (2 pi/Gamma(-lam)) 4 pi 2^lam sqrt(pi/2) D^(3+2lam) J_(lam+3/2)(kD)/(kD)^(lam+3/2),
    so that B(-1) = 4 pi^2 sin(kD)/k, d_lam[mu^(2lam+2) B]_(lam=-1) = 4 pi^2 Lam, B(-2) = 2 pi^2 cos(kD)/D.

Source (units kappa^2 u0(0,k) H^4/(4 pi)^2, H = 1, eta = -1/a, eta_i = -1 so that a(eta_i) = 1):
    R_nl = (eta^2/4) [ -(c3/32) P^2 J[U] + (c4p/768) eta P^3 J[eta'U]
                       + (c4d/768) (eta^2 P^3 J[U] - 2 eta P^3 J[eta'U] + P^3 J[eta'^2 U]) ]  =: (eta^2/16) S,
    J[g](eta) = int_{eta_i}^eta d eta' Lam(eta - eta') g(eta'),  U(eta') = e^{-ik eta'} (= u0(eta')/u0(0,k)),
    P = d_eta^2 + k^2 (Fourier image of -d^2).
E-route (new in G12; T33 used the boundary formula P^n J[g] = J[P^n g] + sum beta-terms instead):
    with u = eta - eta' and T = eta - eta_i,
    J[eta'^j U] = e^{-ik eta} sum_m binom(j,m) eta^(j-m) (-1)^m E_m(T),  E_m(T) = int_0^T u^m Lam(u) e^{iku} du;
    P[e^{-ik eta} h] = e^{-ik eta} (h'' - 2ik h');  E_m' = T^m Lam(T) e^{ikT};  Lam'' = -k^2 Lam + 2cos(kT)/T.
    The derivative D below implements exactly these rules.  The E_m must drop out of P^2 J[U], P^3 J[eta'U],
    P^3 J[eta'^2 U] (this is P U = P^2(eta U) = P^3(eta^2 U) = 0); what is left depends on eta only through
    eta, Lam(T), Lam'(T) and elementary functions of T: initial-time boundary terms.

Main functions
    S_expr(sector)      S(eta, k) in the symbols eta, k, L0 = Lam(T), L1 = Lam'(T)  (T = 1 + eta)
    Lam_closed, LamP_closed, Lam_quad     Lam and Lam' (closed form / definition by quadrature), mu default 1/2
    S_num(sector, eta, k)                 numerical S (closed form of Lam)
    R_nl_num(sector, a, k)                R_nl = (eta^2/16) S at eta = -1/a
    S_k0_exact(sector)                    S(eta, 0) as an exact sympy expression (ell = ln 4mu^2 must drop out)
    J_quad(j, eta, k)                     J[eta'^j U] by direct quadrature (for the numerical-derivative check)
    B_bessel(lam, D, k)                   Bessel-continuation FT (for the FT check)
Expected result: no output when imported.  Import < 1 s; S_expr ~ 2 s per sector (cached).
"""
import sympy as sp
import mpmath as mp

k = sp.Symbol('k', positive=True)
eta = sp.Symbol('eta', real=True)
L0, L1 = sp.symbols('L0 L1')               # Lam(T), Lam'(T), T = eta - eta_i
E = sp.symbols('E0:3')                     # E_m(T) = int_0^T u^m Lam(u) e^{iku} du
ell = sp.Symbol('ell', real=True)          # ln(4 mu^2)
ETA_I = -1
T = eta - ETA_I

KERNEL = {'kinetic': (384, 0, 1920), 'cross': (128, 512, 0), 'total': (512, 512, 1920)}


def D(expr):
    """total derivative d/d eta with the E-route rules"""
    expr = sp.sympify(expr)
    res = sp.diff(expr, eta)
    res += sp.diff(expr, L0)*L1
    res += sp.diff(expr, L1)*(-k**2*L0 + 2*sp.cos(k*T)/T)
    for m in range(3):
        res += sp.diff(expr, E[m])*T**m*L0*sp.exp(sp.I*k*T)
    return sp.expand(res)


def Qop(h):
    """P[e^{-ik eta} h] = e^{-ik eta} Qop(h)"""
    d1 = D(h)
    return sp.expand(D(d1) - 2*sp.I*k*d1)


def h_of(j):
    return sp.expand(sum(sp.binomial(j, m)*eta**(j - m)*(-1)**m*E[m] for m in range(j + 1)))


_PNJ = {}


def PnJ(j, n):
    """e^{+ik eta} P^n J[eta'^j U] by the E-route; checks that every E_m has dropped out"""
    if (j, n) not in _PNJ:
        h = h_of(j)
        for _ in range(n):
            h = Qop(h)
        for m in range(3):
            c = sp.simplify(sp.diff(h, E[m]))
            if c != 0:
                raise AssertionError(f"E_{m} survives in P^{n} J[eta'^{j} U]: {c}")
        _PNJ[(j, n)] = sp.expand(h)
    return _PNJ[(j, n)]


_S = {}


def S_expr(sector='total'):
    """S(eta, k) with R_nl = (eta^2/16) S (units kappa^2 u0(0,k) H^4/(4pi)^2); includes e^{-ik eta}"""
    if sector not in _S:
        c3, c4p, c4d = KERNEL[sector]
        R = sp.Rational
        inner = (-R(c3, 32)*PnJ(0, 2) + R(c4p, 768)*eta*PnJ(1, 3)
                 + R(c4d, 768)*(eta**2*PnJ(0, 3) - 2*eta*PnJ(1, 3) + PnJ(2, 3)))
        _S[sector] = sp.expand(4*sp.exp(-sp.I*k*eta)*inner)
    return _S[sector]


def S_k0_exact(sector='total'):
    """S(eta, k = 0) exactly: Lam(T,0) = T(ell + 2 ln T - 2), Lam'(T,0) = ell + 2 ln T"""
    S = S_expr(sector)
    lt = sp.log(T)
    S0 = S.subs({L0: T*(ell + 2*lt - 2), L1: ell + 2*lt})
    S0 = sp.expand(S0)
    S0 = sp.limit(S0, k, 0) if S0.has(1/k) else S0.subs(k, 0)
    return sp.simplify(S0)


# ------------------------------------------------------------------------------------------------ numerics
MU_DEFAULT = mp.mpf(1)/2       # ell = ln(4 mu^2) = 0


def Lam_closed(Dv, kv, mu=None):
    mu = MU_DEFAULT if mu is None else mp.mpf(mu)
    Dv, kv = mp.mpf(Dv), mp.mpf(kv)
    z = kv*Dv
    br = mp.log(2*mu**2*Dv/kv) - mp.euler + mp.ci(2*z)
    return (mp.sin(z)*br - mp.cos(z)*mp.si(2*z))/kv


def LamP_closed(Dv, kv, mu=None):
    mu = MU_DEFAULT if mu is None else mp.mpf(mu)
    Dv, kv = mp.mpf(Dv), mp.mpf(kv)
    z = kv*Dv
    br = mp.log(2*mu**2*Dv/kv) - mp.euler + mp.ci(2*z)
    return mp.cos(z)*br + mp.sin(z)*mp.si(2*z)


def Lam_quad(Dv, kv, mu=None):
    """definition: int_0^D dr cos(kr) ln(mu^2 (D^2 - r^2))"""
    mu = MU_DEFAULT if mu is None else mp.mpf(mu)
    Dv, kv = mp.mpf(Dv), mp.mpf(kv)
    return mp.quad(lambda r: mp.cos(kv*r)*mp.log(mu**2*(Dv**2 - r**2)), [0, Dv/2, Dv])


_SF = {}


def S_num(sector, ev, kv, mu=None):
    if sector not in _SF:
        _SF[sector] = sp.lambdify((eta, k, L0, L1), S_expr(sector), modules='mpmath')
    Tv = mp.mpf(ev) - ETA_I
    return _SF[sector](mp.mpf(ev), mp.mpf(kv), Lam_closed(Tv, kv, mu), LamP_closed(Tv, kv, mu))


def R_nl_num(sector, av, kv, mu=None):
    ev = -1/mp.mpf(av)
    return ev**2*S_num(sector, ev, kv, mu)/16


def J_quad(j, ev, kv, mu=None):
    """J[eta'^j U](eta) = int_{eta_i}^{eta} Lam(eta - eta') eta'^j e^{-ik eta'} d eta' by quadrature (u = eta - eta')"""
    ev, kv = mp.mpf(ev), mp.mpf(kv)
    Tv = ev - ETA_I
    f = lambda u: Lam_closed(u, kv, mu)*(ev - u)**j*mp.expj(-kv*(ev - u)) if u > 0 else mp.mpf(0)
    return mp.quad(f, [0, Tv/4, Tv/2, Tv])


def B_bessel(lam, Dv, kv):
    """FT_ret of s^lam by analytic continuation (entire in lam): (2 pi/Gamma(-lam)) 4 pi 2^lam sqrt(pi/2)
    D^(3+2lam) J_(lam+3/2)(kD)/(kD)^(lam+3/2); uses sin(pi lam) Gamma(lam+1) = -pi/Gamma(-lam)"""
    lam, Dv, kv = mp.mpf(lam), mp.mpf(Dv), mp.mpf(kv)
    z = kv*Dv
    return 2*mp.pi*mp.rgamma(-lam)*4*mp.pi*mp.power(2, lam)*mp.sqrt(mp.pi/2)*mp.power(Dv, 3 + 2*lam) \
        * mp.besselj(lam + mp.mpf(3)/2, z)/mp.power(z, lam + mp.mpf(3)/2)
