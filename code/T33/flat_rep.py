"""flat_rep.py -- T33 sequential pass: the corrected nonlocal source of (27) EXACTLY in k, flat representation.

Purpose
    Independent route (no tables, no engine) to the right-hand side of the mode equation (C.27') for the
    corrected nonlocal kernel, keeping everything that (54) drops: u0(eta') = e^{-ik eta'}/sqrt(2k), the
    spatial phase, the k^2 part of (47) and every structure that a table would put in nabla^2 rows.

    Input (T27 (5), checked in check_corrected_inputs.py): in conformal coordinates the corrected nonlocal
    kernel is a polynomial in (eta, eta') times flat functions of Dx^2 = s:
        T := -iM~^2_nl = -(kappa^2 H^2/(4pi)^4) [ c3/s^3 + c4p eta eta'/s^4 + c4d (eta-eta')^2/s^4 ],
        (c3, c4p, c4d) = (384, 0, 1920) kinetic + (128, 512, 0) cross (weight 1/12 incl.) = (512, 512, 1920).
    Flat representation (a definite distributional extension; any other differs by contact terms at x = x'):
        1/s^2 := -(1/4) d^2 [ln(mu^2 s)/s],  1/s^3 := (1/8) d^2 (1/s^2),  1/s^4 := (1/24) d^2 (1/s^3),
    d^2 = flat d'Alembertian acting on x (Box of the rescaled frame).  SK rule (T29-4): M~^2_ret = i[T_{++} - T_{+-}].

Derivation (by hand, notes Sec. "Flat representation"; reproduced symbolically here), H = 1, eta_i = -1:
    FT_ret[ln(mu^2 s)/s](Deta, k) := int d^3r e^{ik.r} i[ln(mu^2 s_{++})/s_{++} - (+-)] = 4 pi^2 theta(Deta) Lam(Deta),
        Lam(D) = int_0^D dr cos(kr) ln(mu^2 (D^2 - r^2)),   P Lam = 2 cos(kD)/D  (D > 0),  P = d^2/dD^2 + k^2.
    In Fourier space d^2 -> -P, so FT_ret[1/s^3] = -(pi^2/8) P^2 [Lam theta], FT_ret[1/s^4] = (pi^2/192) P^3 [Lam theta].
    With J[g](eta) = int_{eta_i}^eta d eta' g(eta') Lam(eta - eta'), U(eta') = u0(eta')/u0(0) = e^{-ik eta'}:
        R / [kappa^2 u0(0,k) H^4/(4pi)^2] = (eta^2/16) S(eta, k),
        S = -(c3/8) P^2 J[U] + (c4p/192) eta P^3 J[eta' U] + (c4d/192) [eta^2 P^3 J[U] - 2 eta P^3 J[eta'U] + P^3 J[eta'^2 U]].
    Derivatives act on eta (the operator is pulled out of the eta' integral, as in C Step 2) and
        P^n J[g] = J[P^n g] + sum_{j<n} P^(n-1-j) beta[P^j g],   beta[h](eta) = h(eta_i) Lam'(eta - eta_i) + h'(eta_i) Lam(eta - eta_i).
    Here P^n g = 0 for every g that occurs (P U = 0, P^2(eta U) = 0, P^3(eta^2 U) = 0), so the nonlocal source is a
    sum of INITIAL-TIME boundary terms, smooth in eta at eta = 0: R = O(eta^2) = O(1/a^2) for every k.

Functions
    S_expr(sector)            S(eta, k) in terms of L0 = Lam(1+eta), L1 = Lam'(1+eta) and elementary functions.
    c2_closed(sector)         c2(k) = S(0,k)/16 (coefficient of 1/a^2 of R), closed form in Lam(1), Lam'(1).
    series_coeffs(sector,N,M) {(m, n): coefficient of (1/a)^m k^n} of R through k^N, a^-M (exact; ell = ln(4 mu^2)).
    R_exact(a, k, sector)     R(a, k) exactly (mpmath; Lam by quadrature, mu = 1/2).
    Lam_num(D, k)             Lam(D) and Lam'(D) by quadrature (mu = 1/2, i.e. ell = 0).

Usage: python3 flat_rep.py   (prints the closed forms, the series and sample values)
Expected result
    S(0, k)/16 = c2(k):  total  -7 (e^{ik} cos k + i k) + (15/2) k^2 - 5 k^2 e^{ik} (Lam'(1) - i k Lam(1));
    k -> 0: c2 = -7 (kinetic -9, cross +2), equal to T31's falling coefficients under (54);
    R has no a^0, no 1/a and no ln a term at any order in k; mu enters only through (k/a)^m terms (contact).
Runtime: about 20 s.
"""
import sys
import sympy as sp
import mpmath as mp
import corrected_inputs as CI

k = sp.Symbol('k', positive=True)
eta = sp.Symbol('eta')               # conformal time of x, H = 1, eta = -1/a
D = sp.Symbol('D', positive=True)    # Delta = eta - eta' > 0
ell = sp.Symbol('ell')               # ln(4 mu^2)
L0, L1 = sp.symbols('L0 L1')         # Lam(Delta_i), Lam'(Delta_i), Delta_i = eta - eta_i = 1 + eta
ETA_I = -1


def Pop(f, var):
    return sp.expand(sp.diff(f, var, 2) + k**2*f)


def PmLam(m):
    """P^m Lam(D) for m >= 1 (elementary): P Lam = 2 cos(kD)/D"""
    assert m >= 1
    f = 2*sp.cos(k*D)/D
    for _ in range(m - 1):
        f = sp.simplify(Pop(f, D))
    return f


def PmLam_and_deriv(m):
    """(P^m Lam, (P^m Lam)') as expressions; m = 0 -> symbols L0, L1"""
    if m == 0:
        return L0, L1
    f = PmLam(m)
    return f, sp.diff(f, D)


def beta_P(h, m):
    """P^m beta[h] evaluated at Delta_i = eta - eta_i (as an expression in eta, L0, L1)"""
    var = sp.Symbol('etap')
    hh = h.subs(eta, var)
    h_i = hh.subs(var, ETA_I)
    hp_i = sp.diff(hh, var).subs(var, ETA_I)
    f, fp = PmLam_and_deriv(m)
    if m == 0:
        return sp.expand(h_i*fp + hp_i*f)
    return sp.expand((h_i*fp + hp_i*f).subs(D, eta - ETA_I))


def PnJ(g, n):
    """P^n J[g] as boundary terms; asserts P^n g = 0"""
    gs = [sp.expand(g)]
    for _ in range(n):
        gs.append(Pop(gs[-1], eta))
    assert sp.simplify(gs[n]) == 0, f"P^{n} g != 0 for g = {g}"
    return sp.expand(sum(beta_P(gs[j], n - 1 - j) for j in range(n)))


U = sp.exp(-sp.I*k*eta)


def S_expr(sector='total'):
    c = CI.KERNEL_POLY[sector]
    S = (-sp.Rational(c['c3'], 8)*PnJ(U, 2)
         + sp.Rational(c['c4p'], 192)*eta*PnJ(eta*U, 3)
         + sp.Rational(c['c4d'], 192)*(eta**2*PnJ(U, 3) - 2*eta*PnJ(eta*U, 3) + PnJ(eta**2*U, 3)))
    return sp.expand(S)


def c2_closed(sector='total'):
    """coefficient of 1/a^2 in R (units kappa^2 u0(0,k) H^4/(4pi)^2): S(0,k)/16, in terms of L0 = Lam(1), L1 = Lam'(1)"""
    return sp.simplify(sp.expand(S_expr(sector).subs(eta, 0)/16))


def Lam_series(N):
    """Lam(D, k) = sum_m (-1)^m (kD)^(2m) D/(2m+1)! [ell + ln D^2 - 2 O_m],  O_m = sum_{j<=m} 1/(2j+1)  (exact)"""
    out = 0
    for m in range(N//2 + 1):
        Om = sum(sp.Rational(1, 2*j + 1) for j in range(m + 1))
        out += (-1)**m*(k*D)**(2*m)*D/sp.factorial(2*m + 1)*(ell + 2*sp.log(D) - 2*Om)
    return out


def series_coeffs(sector='total', N=8, M=4):
    """{(m, n): coefficient of (1/a)^m k^n} of R = (eta^2/16) S, eta = -1/a; exact rationals (+ell, i)"""
    S = S_expr(sector)
    lam = Lam_series(N + 2)
    sub = {L0: lam.subs(D, 1 + eta), L1: sp.diff(lam, D).subs(D, 1 + eta)}
    expr = sp.expand(eta**2*S.subs(sub)/16)
    # expand in eta to order M and in k to order N
    ser = sp.series(expr, eta, 0, M + 1).removeO()
    ser = sp.expand(ser)
    out = {}
    for m in range(0, M + 1):
        cm = sp.expand(ser.coeff(eta, m))
        cm = sp.series(cm, k, 0, N + 1).removeO()
        cm = sp.expand(cm)
        for n in range(0, N + 1):
            v = sp.expand(cm.coeff(k, n))
            if v != 0:
                out[(m, n)] = sp.expand(v*(-1)**m)      # eta^m = (-1/a)^m
    return out


# ------------------------------------------------------------------------------------------- numerics
def Lam_num(Dv, kv):
    """Lam(D) and Lam'(D) with mu = 1/2 (ell = ln(4 mu^2) = 0), by quadrature in t = r/D"""
    Dv = mp.mpf(Dv)
    kv = mp.mpf(kv)
    lam = Dv*mp.quad(lambda t: mp.cos(kv*Dv*t)*mp.log(Dv**2*(1 - t**2)/4), [0, 1])
    lamp = (mp.quad(lambda t: mp.cos(kv*Dv*t)*mp.log(Dv**2*(1 - t**2)/4), [0, 1])
            + Dv*mp.quad(lambda t: -kv*t*mp.sin(kv*Dv*t)*mp.log(Dv**2*(1 - t**2)/4) + 2*mp.cos(kv*Dv*t)/Dv, [0, 1]))
    return lam, lamp


_SF = {}


def R_exact(av, kv, sector='total'):
    """R(a, k) exactly, units kappa^2 u0(0,k) H^4/(4pi)^2 (mu = 1/2)"""
    if sector not in _SF:
        S = S_expr(sector).subs(ell, 0)
        _SF[sector] = sp.lambdify((eta, k, L0, L1), sp.expand(eta**2*S/16), modules='mpmath')
    av = mp.mpf(av)
    ev = -1/av
    lam, lamp = Lam_num(ev - ETA_I, kv)
    return _SF[sector](ev, mp.mpf(kv), lam, lamp)


def c2_num(kv, sector='total'):
    lam, lamp = Lam_num(1, kv)
    f = sp.lambdify((k, L0, L1), c2_closed(sector).subs(ell, 0), modules='mpmath')
    return f(mp.mpf(kv), lam, lamp)


if __name__ == '__main__':
    mp.mp.dps = 30
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    print("flat representation of the corrected kernel: R = (eta^2/16) S(eta,k), units kappa^2 u0(0,k) H^4/(4pi)^2, H = 1")
    for g, n in ((U, 1), (eta*U, 2), (eta**2*U, 3)):
        gs = g
        for _ in range(n):
            gs = Pop(gs, eta)
        print(f"   P^{n} [{g}] = {sp.simplify(gs)}")
    print("   P Lam = 2 cos(kD)/D;  P^2 Lam =", sp.simplify(PmLam(2)), ";  P^3 Lam =", sp.simplify(PmLam(3)))
    for sec in ('kinetic', 'cross', 'total'):
        c2 = c2_closed(sec)
        print(f"--- {sec}: c2(k) = S(0,k)/16 = {c2}")
        print(f"      k -> 0 (L0 = ell - 2, L1 = ell): {sp.simplify(c2.subs({L0: ell - 2, L1: ell}).subs(k, 0))}")
    # k = 0 closed form for all a (derived by hand in the notes): Lam(D,0) = D(ell + ln D^2 - 2), Lam'(D,0) = ell + ln D^2
    S0 = S_expr('total').subs({L0: (ell - 2 + 2*sp.log(1 + eta))*(1 + eta), L1: ell + 2*sp.log(1 + eta)})
    S0 = sp.simplify(sp.limit(S0, k, 0))
    Dd = 1 + eta
    hand = 88/Dd**2 - 80/Dd**3 - 120/Dd**4 - eta*(208/Dd**4 + sp.Rational(208, 3)/Dd**3) - 120*eta**2/Dd**4
    print(f"--- k = 0, all a: S(eta,0) - [88/D^2 - 80/D^3 - 120/D^4 - eta(208/D^4 + 208/(3D^3)) - 120 eta^2/D^4] = "
          f"{sp.simplify(S0 - hand)}   (D = 1 + eta = 1 - 1/a)")
    print(f"--- series of R through k^{N}, a^-4 (coefficient of a^-m k^n), total; ell = ln(4 mu^2)")
    co = series_coeffs('total', N, 4)
    for m in range(0, 5):
        row = {n: co.get((m, n), 0) for n in range(N + 1)}
        print(f"   a^-{m}: " + ";  ".join(f"k^{n}: {sp.simplify(v)}" for n, v in row.items() if v != 0))
    print("   no a^0, a^-1 terms:", all(co.get((m, n), 0) == 0 for m in (0, 1) for n in range(N + 1)))
    mudep = sorted((m, n) for (m, n), v in co.items() if sp.expand(v).has(ell))
    print("   (m, n) with ell (mu) dependence:", mudep, " -> all diagonal (m = n):", all(m == n for m, n in mudep))
    for sec in ('kinetic', 'cross'):
        cs = series_coeffs(sec, 4, 3)
        print(f"   {sec}: a^-2: " + "; ".join(f"k^{n}: {sp.simplify(cs.get((2, n), 0))}" for n in range(5))
              + f";  a^-3 k^0: {cs.get((3, 0), 0)}")
    print("--- exact values (mu = 1/2): c2(k) and a^2 R(a,k) at a = 200, 10^4")
    for kv in ('0.3', '1', '3', '10'):
        c2v = c2_num(kv)
        print(f"   k = {kv}: c2 = {mp.nstr(c2v, 15)};  a^2 R(200) = {mp.nstr(200**2*R_exact(200, kv), 15)};  "
              f"a^2 R(1e4) = {mp.nstr(10**8*R_exact(10**4, kv), 15)}")
