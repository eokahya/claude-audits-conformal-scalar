"""check_coincidence_hypergeometric.py -- T03: the (y/4)^1 coefficients and the coincidence limits
from the hypergeometric closed forms of the scalar propagators.

Purpose
    The conformal 4-point contribution of Paper A (arXiv:1409.7753v2) depends on the
    propagator series (47)-(50) only through k and the (y/4)^1 coefficients.  This script
    re-derives those coefficients and the coincidence limits independently of the printed
    series, from the propagator equations and the hypergeometric closed forms.

Checks
    (a) SymPy, explicit coordinates (D = 4, 5): D_A f(y) = a^D H^2 [(4y-y^2) f'' + D(2-y) f']
        and D_A ln a = -(D-1) H^2 a^D, with D_A = d_mu(a^{D-2} eta^{mu nu} d_nu) from (38).
        Hence, for x != x', (43) gives the ODEs
          A: (4y-y^2)A'' + D(2-y)A' = (D-1) k H^0      (source from k ln(aa'))
          B: ... - (D-2) B = 0,     C: ... - 2(D-3) C = 0    (masses from (39), (40)).
    (b) SymPy, symbolic D and n: the printed integer-power coefficients of (48)-(50) satisfy
        the recursions of these ODEs, in particular the n = 1 coefficient
          A: (D/2) a_1 = (D-1) k ;  B: (D/2) b_1 = (D-2) b_0 ;  C: (D/2) c_1 = 2(D-3) c_0,
        and the non-integer powers satisfy the homogeneous recursion.
    (c) SymPy: connection formula for the closed forms
          i Delta_B = K G(D-2)G(1)/G(D/2) 2F1(D-2,1;D/2;1-y/4),
          i Delta_C = K G(D-3)G(2)/G(D/2) 2F1(D-3,2;D/2;1-y/4),
          dA/dy     = -(k K/4) [2F1(D-1,1;D/2;1-y/4) - 1]/(1-y/4)
        (leading singularity K G(D/2-1)(4/y)^{D/2-1}, i.e. the delta-function normalization),
        giving the printed b_0, b_1, c_0, c_1 and a_1.
    (d) mpmath (30 digits): series (48)-(50) vs closed forms at non-integer D = 3.3, 4.7.
    (e) mpmath: the coincidence limits themselves at D = -0.6 and D = -1.4 (Re D < 0, where
        lim d d i Delta exists literally; dimensional regularization defines the value for
        other D by analytic continuation).  y and its coordinate derivatives by numerical
        differentiation (mp.diff), f', f'' from the closed forms, x' -> x along spacelike
        directions; compared with S^I = P[s_I eta + delta_IA u u], X^I = -P s_I eta.

Expected result
    (a)-(c) all True; (d) differences ~1e-28 or smaller; (e) deviations that decrease with
    the separation epsilon (roughly like epsilon^{min(1,-D)}).
    See expected_output/check_coincidence_hypergeometric.txt.

Runtime
    about 2 s.
"""
import sympy as sp
import mpmath as mp

D = sp.Symbol('D')
n = sp.Symbol('n', integer=True, nonnegative=True)
G = sp.gamma
Hs = sp.Symbol('H', positive=True)


def part_a():
    print("== (a) d'Alembertian on functions of y and on ln a (explicit coordinates) ==")
    for Dv in (4, 5):
        d = sp.Integer(Dv)
        X = sp.symbols('t ' + ' '.join(f'x{i}' for i in range(1, Dv)))
        Xp = sp.symbols('tp ' + ' '.join(f'x{i}p' for i in range(1, Dv)))
        a, ap = -1 / (Hs * X[0]), -1 / (Hs * Xp[0])
        y = a * ap * Hs**2 * (-(X[0] - Xp[0])**2 + sum((X[i] - Xp[i])**2 for i in range(1, Dv)))
        eta = [(-1 if i == 0 else 1) for i in range(Dv)]
        DA = lambda F: sum(sp.diff(a**(d - 2) * eta[m] * sp.diff(F, X[m]), X[m]) for m in range(Dv))
        # chain rule: D_A f(y) = f''(y) a^{D-2} eta^{mn} d_m y d_n y + f'(y) D_A y ; check both coefficients
        ok_grad = sp.simplify(a**(d - 2) * sum(eta[m] * sp.diff(y, X[m])**2 for m in range(Dv))
                              - a**d * Hs**2 * (4 * y - y**2)) == 0
        ok_lap = sp.simplify(DA(y) - a**d * Hs**2 * d * (2 - y)) == 0
        ok2 = sp.simplify(DA(sp.log(a)) + (d - 1) * Hs**2 * a**d) == 0
        print(f"  D={Dv}: a^(D-2)(dy)^2 = a^D H^2 (4y-y^2): {ok_grad};  D_A y = a^D H^2 D(2-y): {ok_lap}"
              f"  => D_A f(y) = a^D H^2[(4y-y^2)f''+D(2-y)f'];   D_A ln a = -(D-1)H^2 a^D : {ok2}")


def coeffs():
    k = G(D - 1) / G(D / 2)
    A_int = lambda m: G(m + D - 1) / (m * G(m + D / 2))           # (48), m >= 1
    B_int = lambda m: -G(m + D - 2) / G(m + D / 2)                # (49), m >= 0
    C_int = lambda m: (m + 1) * G(m + D - 3) / G(m + D / 2)       # (50), m >= 0
    return k, A_int, B_int, C_int


def part_b():
    print("== (b) recursions of the ODEs for the printed coefficients (symbolic D, n) ==")
    k, A_int, B_int, C_int = coeffs()
    # z = y/4 : z(1-z) f'' + D(1/2 - z) f' - m2 f = src ; coefficient of z^n:
    # (n+1)(n + D/2) f_{n+1} - [n(n-1) + D n + m2] f_n = src * delta_{n0}
    rec = lambda f, m, m2: (m + 1) * (m + D / 2) * f(m + 1) - (m * (m - 1) + D * m + m2) * f(m)
    gs = lambda e: sp.simplify(sp.gammasimp(e))
    print("  A: n=0:  (D/2) a_1 = (D-1) k :", gs(D / 2 * A_int(1) - (D - 1) * k) == 0,
          "   n>=1 homogeneous:", gs(rec(A_int, n + 1, 0) / A_int(n + 1)) == 0)
    print("  B: n=0:  (D/2) b_1 = (D-2) b_0 :", gs(rec(B_int, 0, D - 2)) == 0,
          "   n>=0 homogeneous:", gs(rec(B_int, n, D - 2) / B_int(n)) == 0)
    print("  C: n=0:  (D/2) c_1 = 2(D-3) c_0 :", gs(rec(C_int, 0, 2 * (D - 3))) == 0,
          "   n>=0 homogeneous:", gs(rec(C_int, n, 2 * (D - 3)) / C_int(n)) == 0)
    # non-integer powers p = n - D/2 + 2 (and the leading 1 - D/2): same recursion with exponent p
    recp = lambda fp, fpm1, p, m2: p * (p - 1 + D / 2) * fp - ((p - 1) * (p - 2) + D * (p - 1) + m2) * fpm1
    A_non = lambda m: -G(m + D / 2 + 1) / ((m - D / 2 + 2) * G(m + 2))    # power m - D/2 + 2, m>=1
    B_non = lambda m: G(m + D / 2) / G(m + 2)
    C_non = lambda m: -(m - D / 2 + 3) * G(m + D / 2 - 1) / G(m + 2)
    # leading terms: power 1-D/2 coefficient G(D/2-1) for all; A also has power 2-D/2 coefficient G(D/2+1)/(D/2-2)
    okA = gs(recp(G(D / 2 + 1) / (D / 2 - 2), G(D / 2 - 1), 2 - D / 2, 0)) == 0 and \
        gs(recp(A_non(1), G(D / 2 + 1) / (D / 2 - 2), 3 - D / 2, 0)) == 0 and \
        gs(recp(A_non(n + 2), A_non(n + 1), n + 4 - D / 2, 0) / A_non(n + 1)) == 0
    okB = gs(recp(B_non(0), G(D / 2 - 1), 2 - D / 2, D - 2)) == 0 and \
        gs(recp(B_non(n + 1), B_non(n), n + 3 - D / 2, D - 2) / B_non(n)) == 0
    # (49) has i Delta_B = i Delta_cf - K sum{...}: the non-integer series enters with sign +B_non
    okC = gs(recp(C_non(0), G(D / 2 - 1), 2 - D / 2, 2 * (D - 3))) == 0 and \
        gs(recp(C_non(n + 1), C_non(n), n + 3 - D / 2, 2 * (D - 3)) / C_non(n)) == 0
    print("  non-integer powers satisfy the homogeneous recursion:  A", okA, "  B", okB, "  C", okC)


def part_c():
    print("== (c) connection formula: closed forms -> printed coefficients ==")
    k, A_int, B_int, C_int = coeffs()
    gs = lambda e: sp.simplify(sp.gammasimp(e))
    for name, (aa, bb), f_int in (('B', (D - 2, 1), B_int), ('C', (D - 3, 2), C_int)):
        c = D / 2
        N = G(aa) * G(bb) / G(c)
        A1 = G(c) * G(c - aa - bb) / (G(c - aa) * G(c - bb))
        A2 = G(c) * G(aa + bb - c) / (G(aa) * G(bb))
        f0 = N * A1
        f1 = N * A1 * aa * bb / (aa + bb - c + 1)
        lead = N * A2
        print(f"  {name}: leading K G(D/2-1)(4/y)^(D/2-1): {gs(lead - G(D / 2 - 1)) == 0};"
              f"  (y/4)^0 coefficient = printed n=0: {gs(f0 - f_int(0)) == 0};"
              f"  (y/4)^1 coefficient = printed n=1: {gs(f1 - f_int(1)) == 0}")
    # A: dA/dz = -k [F(D-1,1;D/2;1-z) - 1]/(1-z), integer part at z=0: -k (A1 - 1)
    aa, bb, c = D - 1, 1, D / 2
    A1 = G(c) * G(c - aa - bb) / (G(c - aa) * G(c - bb))
    A2 = G(c) * G(aa + bb - c) / (G(aa) * G(bb))
    a1 = -k * (A1 - 1)
    lead = k * A2 / (D / 2 - 1)      # dA/dz ~ -k A2 z^{-D/2}  ->  A ~ k A2 z^{1-D/2}/(D/2-1)
    print(f"  A: leading K G(D/2-1)(4/y)^(D/2-1): {gs(lead - G(D / 2 - 1)) == 0};"
          f"  (y/4)^1 coefficient = printed n=1 of (48): {gs(a1 - A_int(1)) == 0}")


def part_d():
    print("== (d) series (48)-(50) vs closed forms, numerically (units of K) ==")
    mp.mp.dps = 30
    for Dn in (mp.mpf('3.3'), mp.mpf('4.7')):
        k = mp.gamma(Dn - 1) / mp.gamma(Dn / 2)
        def dA_series(y, N=300):
            s = mp.gamma(Dn / 2 - 1) * (1 - Dn / 2) * (y / 4)**(-Dn / 2) / 4 \
                + mp.gamma(Dn / 2 + 1) / (Dn / 2 - 2) * (2 - Dn / 2) * (y / 4)**(1 - Dn / 2) / 4
            for m in range(1, N):
                s += mp.gamma(m + Dn - 1) / (m * mp.gamma(m + Dn / 2)) * m * (y / 4)**(m - 1) / 4 \
                    - mp.gamma(m + Dn / 2 + 1) / ((m - Dn / 2 + 2) * mp.gamma(m + 2)) * (m - Dn / 2 + 2) * (y / 4)**(m - Dn / 2 + 1) / 4
            return s
        dA_closed = lambda y: -k / 4 * (mp.hyp2f1(Dn - 1, 1, Dn / 2, 1 - y / 4) - 1) / (1 - y / 4)
        cf = lambda y: mp.gamma(Dn / 2 - 1) * (4 / y)**(Dn / 2 - 1)
        B_series = lambda y, N=300: cf(y) - mp.fsum(mp.gamma(m + Dn - 2) / mp.gamma(m + Dn / 2) * (y / 4)**m
                                                     - mp.gamma(m + Dn / 2) / mp.gamma(m + 2) * (y / 4)**(m - Dn / 2 + 2) for m in range(N))
        C_series = lambda y, N=300: cf(y) + mp.fsum((m + 1) * mp.gamma(m + Dn - 3) / mp.gamma(m + Dn / 2) * (y / 4)**m
                                                     - (m - Dn / 2 + 3) * mp.gamma(m + Dn / 2 - 1) / mp.gamma(m + 2) * (y / 4)**(m - Dn / 2 + 2) for m in range(N))
        B_closed = lambda y: mp.gamma(Dn - 2) / mp.gamma(Dn / 2) * mp.hyp2f1(Dn - 2, 1, Dn / 2, 1 - y / 4)
        C_closed = lambda y: mp.gamma(Dn - 3) * mp.gamma(2) / mp.gamma(Dn / 2) * mp.hyp2f1(Dn - 3, 2, Dn / 2, 1 - y / 4)
        for yv in ('0.4', '1.2', '2.8'):
            y = mp.mpf(yv)
            print(f"  D={mp.nstr(Dn, 3)}, y={yv}:  dA/dy {mp.nstr(abs(dA_series(y) - dA_closed(y)), 3)},"
                  f"  B {mp.nstr(abs(B_series(y) - B_closed(y)), 3)},  C {mp.nstr(abs(C_series(y) - C_closed(y)), 3)}")


def part_e():
    print("== (e) coincidence limits from the closed forms at Re D < 0 (numerical, H = 1) ==")
    mp.mp.dps = 50
    for Dn in (mp.mpf('-0.6'), mp.mpf('-1.4')):
        k = mp.gamma(Dn - 1) / mp.gamma(Dn / 2)
        # f'(y), f''(y) in units of K
        def dA(y):
            w = 1 - y / 4
            F = mp.hyp2f1(Dn - 1, 1, Dn / 2, w)
            Fp = (Dn - 1) / (Dn / 2) * mp.hyp2f1(Dn, 2, Dn / 2 + 1, w)
            Gw = (F - 1) / w
            Gp = Fp / w - (F - 1) / w**2
            return -k / 4 * Gw, k / 16 * Gp
        def dhyp(N, aa, bb):
            c = Dn / 2
            def f(y):
                w = 1 - y / 4
                return (-N / 4 * aa * bb / c * mp.hyp2f1(aa + 1, bb + 1, c + 1, w),
                        N / 16 * aa * bb * (aa + 1) * (bb + 1) / (c * (c + 1)) * mp.hyp2f1(aa + 2, bb + 2, c + 2, w))
            return f
        dB = dhyp(mp.gamma(Dn - 2) / mp.gamma(Dn / 2), Dn - 2, 1)
        dC = dhyp(mp.gamma(Dn - 3) * mp.gamma(2) / mp.gamma(Dn / 2), Dn - 3, 2)
        sI = {'A': (Dn - 1) / Dn, 'B': -1 / Dn, 'C': 2 / (Dn * (Dn - 2))}
        afun = lambda t: -1 / t
        def yfun(t, x1, x2, tp, x1p, x2p):
            return afun(t) * afun(tp) * (-(t - tp)**2 + (x1 - x1p)**2 + (x2 - x2p)**2)
        logfun = lambda t, x1, x2, tp, x1p, x2p: k * mp.log(afun(t) * afun(tp))
        x0 = [mp.mpf('-0.9'), mp.mpf('0.1'), mp.mpf('0.2')]
        for v in ([mp.mpf('0.3'), mp.mpf('0.8'), mp.mpf('-0.5')], [mp.mpf('-0.6'), mp.mpf('0.2'), mp.mpf('0.9')]):
            for eps in (mp.mpf('1e-4'), mp.mpf('1e-8'), mp.mpf('1e-12')):
                xp = [x0[i] - eps * v[i] for i in range(3)]
                pt = x0 + xp
                y = yfun(*pt)
                P = k * afun(x0[0])**2                 # units of K, H = 1
                unit = lambda q: [1 if s == q else 0 for s in range(6)]
                dy = [mp.diff(yfun, pt, unit(q)) for q in range(6)]                 # 0-2: x, 3-5: x'
                d2 = lambda fun, i, j: mp.diff(fun, pt, [a + b for a, b in zip(unit(i), unit(j))])
                d2y = {(i, j): d2(yfun, i, j) for i in range(3) for j in range(6)}
                d2log = {(i, j): d2(logfun, i, j) for i in range(3) for j in range(6)}
                dev = 0
                for I, dfun in (('A', dA), ('B', dB), ('C', dC)):
                    f1, f2 = dfun(y)
                    for kind in ('same', 'cross'):
                        for al in range(3):
                            for be in range(3):
                                j = be if kind == 'same' else be + 3
                                val = f2 * dy[al] * dy[j] + f1 * d2y[(al, j)]
                                if I == 'A':
                                    val += d2log[(al, j)]
                                etaab = (-1 if al == 0 else 1) if al == be else 0
                                uu = 1 if (al == 0 and be == 0) else 0
                                if kind == 'same':
                                    expv = P * (sI[I] * etaab + (uu if I == 'A' else 0))
                                else:
                                    expv = -P * sI[I] * etaab
                                dev = max(dev, abs(val - expv) / abs(P))
                print(f"  D={mp.nstr(Dn, 3)}, direction {[mp.nstr(c, 2) for c in v]}, eps={mp.nstr(eps, 2)}:"
                      f"  max |numerical - predicted|/P over all I, (a,b), same/cross = {mp.nstr(dev, 3)}")


if __name__ == '__main__':
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()
