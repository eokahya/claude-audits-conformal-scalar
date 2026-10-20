"""verify_coincidence.py -- T03 verifier check of the two-derivative coincidence limits.

Purpose
    Verifier re-check (separate from check_coincidence_*.py) of the coincidence tensors used
    in T03 (Paper A = arXiv:1409.7753v2):
        S^I_ab = lim d_a d_b i Delta_I  = P (s_I eta_ab + delta_IA u_a u_b),
        X^I_ab = lim d_a d'_b i Delta_I = -P s_I eta_ab,
    s_A = (D-1)/D, s_B = -1/D, s_C = 2/(D(D-2)),  P = k H^2 a^2.

Equations checked
    (33), (47)-(50) as inputs; (55)-(57) and the unprinted mixed limits X^I.

Method
    (a) Explicit coordinates (D = 4, 5), SymPy: f = c1 y + k ln(a a'), y = a a' H^2 Dx^2,
        a = -1/(H eta); lim d d f and lim d d' f compared with 2 c1 H^2a^2 eta + k H^2a^2 u u
        and -2 c1 H^2a^2 eta.
    (b) The y^1 coefficients of (48)-(50), symbolic in D: c1_I = s_I k/2; for A also from the
        ODE  u(1-u)A'' + D(1/2-u)A' = (D-1)k  (u = y/4, H = 1), which follows from
        Box ln a = -(D-1)H^2 and D_A i Delta_A = 0 off coincidence.
        Numerically (mpmath, 30 digits): the printed series (49), (50) (with i Delta_cf)
        against the closed forms K Gamma(D-2)/Gamma(D/2) 2F1(D-2,1;D/2;1-y/4) and
        K Gamma(D-3)/Gamma(D/2) 2F1(D-3,2;D/2;1-y/4) (massive dS propagators, nu = (D-3)/2,
        (D-5)/2) at D = 3.3, 4.7, -1.3 and three y; and the printed A series (48) in the ODE
        at D = 3.3, -1.3.
    (c) Numerical coincidence limit at D = -1.3 (where it exists literally) of d0 d0 and
        d0 d'0 of the printed series of i Delta_B (all D-dependent powers included), along a
        spacelike separation eps -> 0, a = 1, H = 1.  Sample points only.

Expected result
    (a) True, True; (b) ratios 1 and residuals < 1e-28; (c) both ratios -> 1 as eps -> 0
    (about eps^1.3).  See expected_output/verify_coincidence.txt.

Runtime
    about 3 s.
"""
import sympy as sp
import mpmath as mp


def explicit(Dn):
    H, k, c1 = sp.symbols('H k c1', positive=True)
    X = sp.symbols('x0:%d' % Dn, real=True)
    Xp = sp.symbols('xp0:%d' % Dn, real=True)
    a = -1/(H*X[0])
    ap = -1/(H*Xp[0])
    dx2 = -(X[0] - Xp[0])**2 + sum((X[i] - Xp[i])**2 for i in range(1, Dn))
    y = a*ap*H**2*dx2
    f = c1*y + k*sp.log(a*ap)
    eta = sp.diag(*([-1] + [1]*(Dn - 1)))
    subs = {Xp[i]: X[i] for i in range(Dn)}
    same = sp.Matrix(Dn, Dn, lambda i, j: sp.simplify(sp.diff(f, X[i], X[j]).subs(subs)))
    cross = sp.Matrix(Dn, Dn, lambda i, j: sp.simplify(sp.diff(f, X[i], Xp[j]).subs(subs)))
    d00 = sp.zeros(Dn)
    d00[0, 0] = 1
    ok_same = sp.simplify(same - (2*c1*H**2*a**2*eta + k*H**2*a**2*d00)) == sp.zeros(Dn)
    ok_cross = sp.simplify(cross - (-2*c1*H**2*a**2*eta)) == sp.zeros(Dn)
    return ok_same, ok_cross


mp.mp.dps = 30


def series_B(Dv, yv):        # (49) / K
    cf = mp.gamma(Dv/2 - 1)*(4/yv)**(Dv/2 - 1)
    s = mp.nsum(lambda n: mp.gamma(n + Dv - 2)/mp.gamma(n + Dv/2)*(yv/4)**n
                - mp.gamma(n + Dv/2)/mp.gamma(n + 2)*(yv/4)**(n - Dv/2 + 2), [0, mp.inf])
    return cf - s


def series_C(Dv, yv):        # (50) / K
    cf = mp.gamma(Dv/2 - 1)*(4/yv)**(Dv/2 - 1)
    s = mp.nsum(lambda n: (n + 1)*mp.gamma(n + Dv - 3)/mp.gamma(n + Dv/2)*(yv/4)**n
                - (n - Dv/2 + 3)*mp.gamma(n + Dv/2 - 1)/mp.gamma(n + 2)*(yv/4)**(n - Dv/2 + 2), [0, mp.inf])
    return cf + s


def series_A(Dv, yv):        # (48) / K
    u = yv/4
    t = mp.gamma(Dv/2 - 1)*(1/u)**(Dv/2 - 1) + mp.gamma(Dv/2 + 1)/(Dv/2 - 2)*(1/u)**(Dv/2 - 2) \
        - mp.pi*mp.cot(mp.pi*Dv/2)*mp.gamma(Dv - 1)/mp.gamma(Dv/2)
    t += mp.nsum(lambda n: 1/n*mp.gamma(n + Dv - 1)/mp.gamma(n + Dv/2)*u**n
                 - 1/(n - Dv/2 + 2)*mp.gamma(n + Dv/2 + 1)/mp.gamma(n + 2)*u**(n - Dv/2 + 2), [1, mp.inf])
    return t


closed_B = lambda Dv, yv: mp.gamma(Dv - 2)/mp.gamma(Dv/2)*mp.hyp2f1(Dv - 2, 1, Dv/2, 1 - yv/4)
closed_C = lambda Dv, yv: mp.gamma(Dv - 3)/mp.gamma(Dv/2)*mp.hyp2f1(Dv - 3, 2, Dv/2, 1 - yv/4)

if __name__ == '__main__':
    print("== (a) explicit coordinates ==")
    for Dn in (4, 5):
        print("  D=%d: same-leg limit OK = %s; one-per-leg limit OK = %s" % ((Dn,) + explicit(Dn)))
    print("== (b) y^1 coefficients ==")
    D, K = sp.symbols('D K')
    k = K*sp.gamma(D - 1)/sp.gamma(D/2)
    printed = {'A': K*sp.gamma(D)/sp.gamma(D/2 + 1)/4, 'B': -K*sp.gamma(D - 1)/sp.gamma(D/2 + 1)/4,
               'C': K*2*sp.gamma(D - 2)/sp.gamma(D/2 + 1)/4}
    s = {'A': (D - 1)/D, 'B': -1/D, 'C': 2/(D*(D - 2))}
    for I in 'ABC':
        print("  c1_%s(printed n=1) / (s_%s k/2) =" % (I, I), sp.simplify(sp.gammasimp(printed[I]/(s[I]*k/2))))
    print("  c1_A(printed) / c1_A(ODE: (D/2) a_1 = (D-1) k) =",
          sp.simplify(sp.gammasimp(printed['A']/((2*(D - 1)*k/D)/4))))
    for Dv in (mp.mpf('3.3'), mp.mpf('4.7'), mp.mpf('-1.3')):
        for yv in (mp.mpf('0.37'), mp.mpf('1.9'), mp.mpf('3.1')):
            rb = abs(series_B(Dv, yv)/closed_B(Dv, yv) - 1)
            rc = abs(series_C(Dv, yv)/closed_C(Dv, yv) - 1)
            print("  D=%-5s y=%-5s: |(49)/closed - 1| = %.1e ; |(50)/closed - 1| = %.1e"
                  % (mp.nstr(Dv, 3), mp.nstr(yv, 3), float(rb), float(rc)))
    for Dv in (mp.mpf('3.3'), mp.mpf('-1.3')):
        for uv in (mp.mpf('0.1'), mp.mpf('0.45')):
            fA = lambda uu: series_A(Dv, 4*uu)
            lhs = uv*(1 - uv)*mp.diff(fA, uv, 2) + Dv*(mp.mpf(1)/2 - uv)*mp.diff(fA, uv, 1)
            rhs = (Dv - 1)*mp.gamma(Dv - 1)/mp.gamma(Dv/2)
            print("  A-series ODE, D=%-5s u=%-5s: |lhs/rhs - 1| = %.1e" % (mp.nstr(Dv, 3), mp.nstr(uv, 3), float(abs(lhs/rhs - 1))))
    print("== (c) numerical coincidence limit of i Delta_B at D = -1.3 (a = 1, H = 1; sample points) ==")
    Dv = mp.mpf('-1.3')
    kv = mp.gamma(Dv - 1)/mp.gamma(Dv/2)

    def yfun(e0, ep0, xs):
        return (1/e0)*(1/ep0)*(xs**2 - (e0 - ep0)**2)
    for eps in (mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')):
        f = lambda e0, ep0: series_B(Dv, yfun(e0, ep0, eps))
        same = mp.diff(lambda t: f(t, -1), -1, 2)
        cross = mp.diff(lambda t: mp.diff(lambda tp: f(t, tp), -1, 1), -1, 1)
        # expected: S^B_00 = s_B eta_00 P = +k/D ;  X^B_00 = -s_B eta_00 P = -k/D   (P = k at a = H = 1)
        print("  eps=%-6s: (d0 d0 iDelta_B)/(k/D) = %s ; (d0 d'0 iDelta_B)/(-k/D) = %s"
              % (mp.nstr(eps, 2), mp.nstr(same/(kv/Dv), 10), mp.nstr(cross/(-kv/Dv), 10)))
