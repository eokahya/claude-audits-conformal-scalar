"""check_coincidence_explicit.py -- T03: coincidence limits of two derivatives, explicit coordinates.

Purpose
    Independent check of the dimensionally regulated coincidence limits used in the
    conformal 4-point contribution of Paper A (arXiv:1409.7753v2):
        S^I_ab = lim_{x'->x} d_a d_b  i Delta_I(x;x')   (both derivatives on one leg)
        X^I_ab = lim_{x'->x} d_a d'_b i Delta_I(x;x')   (one derivative on each leg)
    for I = A, B, C, and comparison of S^I with the printed (55)-(57).

Equations checked
    (55), (56), (57); the mixed limits X^I (not printed in the paper); the identity
    S^I + X^I = (1/2) d_a d_b [ i Delta_I(x;x) ]  (from the x <-> x' symmetry).

Method
    SymPy, explicit coordinates x = (eta, x^1, ..., x^{D-1}) for D = 4, 5, 6, 7, H symbolic.
    y from (33) (delta -> 0) and a from (4).  By the dim-reg rule only the (y/4)^1 terms of
    (48)-(50) and k ln(aa') of (47) survive two derivatives (the D-dependent powers vanish
    at coincidence).  These terms are differentiated explicitly and x' -> x is taken.  The
    (y/4)^2 term is included to show that it drops out.  The coefficients are the printed
    n = 1 coefficients of (48)-(50) and k of (47) at the given integer D.

Expected result
    All 'True' for D = 4, 5, 6, 7:  S^A = P[(D-1)/D eta + u u], S^B = -P/D eta,
    S^C = 2P/(D(D-2)) eta, X^I = -P s_I eta (no u u term), with
    P = H^D a^2 Gamma(D-1)/((4 pi)^{D/2} Gamma(D/2)).  See
    expected_output/check_coincidence_explicit.txt.

Runtime
    about 5 s.
"""
import sympy as sp

R = sp.Rational
Hs = sp.Symbol('H', positive=True)


def run(Dv):
    d = sp.Integer(Dv)
    X = sp.symbols('t ' + ' '.join(f'x{i}' for i in range(1, Dv)))
    Xp = sp.symbols('tp ' + ' '.join(f'x{i}p' for i in range(1, Dv)))
    a = -1 / (Hs * X[0])                 # (4)
    ap = -1 / (Hs * Xp[0])
    dx2 = -(X[0] - Xp[0])**2 + sum((X[i] - Xp[i])**2 for i in range(1, Dv))
    y = a * ap * Hs**2 * dx2             # (33), delta -> 0
    K = Hs**(d - 2) / (4 * sp.pi)**(d / 2)
    G = sp.gamma
    # printed coefficients at this D: (47), (48) n=1,2 ; (49) n=1,2 ; (50) n=1,2
    k = K * G(d - 1) / G(d / 2)
    cA = [G(nn + d - 1) / (nn * G(nn + d / 2)) for nn in (1, 2)]
    cB = [-G(nn + d - 2) / G(nn + d / 2) for nn in (1, 2)]
    cC = [(nn + 1) * G(nn + d - 3) / G(nn + d / 2) for nn in (1, 2)]
    f = {'A': K * (cA[0] * y / 4 + cA[1] * (y / 4)**2) + k * sp.log(a * ap),
         'B': K * (cB[0] * y / 4 + cB[1] * (y / 4)**2),
         'C': K * (cC[0] * y / 4 + cC[1] * (y / 4)**2)}
    coinc = {Xp[i]: X[i] for i in range(Dv)}
    P = Hs**d * a**2 * G(d - 1) / ((4 * sp.pi)**(d / 2) * G(d / 2))
    eta = sp.diag(*([-1] + [1] * (Dv - 1)))
    uu = sp.zeros(Dv, Dv)
    uu[0, 0] = 1
    sI = {'A': (d - 1) / d, 'B': -1 / d, 'C': 2 / (d * (d - 2))}
    ok = {}
    for I in 'ABC':
        S = sp.Matrix(Dv, Dv, lambda i, j: sp.simplify(sp.diff(f[I], X[i], X[j]).subs(coinc) / P))
        Xm = sp.Matrix(Dv, Dv, lambda i, j: sp.simplify(sp.diff(f[I], X[i], Xp[j]).subs(coinc) / P))
        S_exp = sI[I] * eta + (uu if I == 'A' else sp.zeros(Dv, Dv))
        X_exp = -sI[I] * eta
        ok[f'S{I}'] = sp.simplify(S - S_exp) == sp.zeros(Dv, Dv)
        ok[f'X{I}'] = sp.simplify(Xm - X_exp) == sp.zeros(Dv, Dv)
        # printed (55)-(57): lim d^lambda d_mu = P * { ... }, i.e. eta^{lambda alpha} S_{alpha mu}
        up = eta.inv() * S
        d00 = sp.zeros(Dv, Dv)
        d00[0, 0] = 1                     # delta^lambda_0 delta^0_mu
        printed = {'A': (d - 1) / d * sp.eye(Dv) - d00, 'B': -1 / d * sp.eye(Dv), 'C': 2 / (d * (d - 2)) * sp.eye(Dv)}[I]
        ok[f'printed({ {"A":55,"B":56,"C":57}[I] })'] = sp.simplify(up - printed) == sp.zeros(Dv, Dv)
        # identity S + X = (1/2) d d [f(x,x)]
        fcoinc = f[I].subs(coinc)
        Hc = sp.Matrix(Dv, Dv, lambda i, j: sp.simplify(sp.diff(fcoinc, X[i], X[j]) / P))
        ok[f'S+X({I})'] = sp.simplify(S + Xm - Hc / 2) == sp.zeros(Dv, Dv)
        # the (y/4)^2 term alone drops out
        y2 = (y / 4)**2
        ok[f'y^2 drops({I})'] = all(sp.simplify(sp.diff(y2, X[i], Z[j]).subs(coinc)) == 0
                                     for Z in (X, Xp) for i in range(Dv) for j in range(Dv))
    return ok


if __name__ == '__main__':
    print("== coincidence limits of two derivatives (dim reg: (y/4)^1 terms and k ln(aa') only) ==")
    for Dv in (4, 5, 6, 7):
        ok = run(Dv)
        print(f"  D={Dv}: " + "; ".join(f"{kk} {vv}" for kk, vv in ok.items()))
    print("  (S^I: same leg, X^I: one derivative per leg; units P = H^D a^2 Gamma(D-1)/((4pi)^{D/2} Gamma(D/2)))")
    print("  coefficients: s_A=(D-1)/D, s_B=-1/D, s_C=2/(D(D-2));  S^I = P[s_I eta + delta_IA u u],  X^I = -P s_I eta")
