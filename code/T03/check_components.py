"""check_components.py -- T03: explicit-component contractions of the ten 4-point terms, D = 4..7.

Purpose
    Independent check (explicit tensor components, hand-written index sums) of the tensor
    algebra of the conformal 4-point contribution of Paper A (arXiv:1409.7753v2): the
    contractions (52)-(54), the coincident values of all ten terms of (21) with the
    derivative placement read off (15), and their exact-D closed forms from derived.py.

Equations checked
    (52), (53), (54) component by component; the ten coincident values (the numbers in
    (59)) for D = 4, 5, 6, 7 against the exact-D formulas of derived.py; the D = 4 numbers
    against the printed (59); the literal reading of the primes of (21) (one derivative on
    each leg in every term).

Method
    SymPy, exact rationals.  T^A, T^B, T^C built as D^4 arrays from (44)-(46) with
    etabar = eta + delta^0 delta^0 (32).  The coincidence matrices S_ab (same leg) and
    X_ab (one per leg) are recomputed here by explicit differentiation of the surviving
    terms (y/4)^1 of (48)-(50) and k ln(aa') of (47) with y from (33), then x' -> x.  Each
    of the ten terms is contracted by an explicit loop written out for that term (eta is
    diagonal, so a contracted pair of lower indices carries a factor eta^{mm} = e_m).
    Values are in units of K H^2 a^2 = H^D a^2/(4pi)^{D/2}  (= H^4 a^2/16 pi^2 at D = 4).

Expected result
    All 'True'.  D = 4 values [8, 20, -16, -32, 16, -8, -8, 64, -40, -16] (printed (59));
    literal primes give [-8, -32, 16, -32, 16, -8, -8, 64, 64, 16].
    See expected_output/check_components.txt.

Runtime
    about 10 s.
"""
import itertools
import sympy as sp
import derived

Hs = sp.Symbol('H', positive=True)
Dsym = sp.Symbol('D')


def coincidence_matrices(Dv):
    """S^I_ab, X^I_ab in units of K H^2 a^2, by explicit differentiation (cf. check_coincidence_explicit)."""
    d = sp.Integer(Dv)
    X = sp.symbols('t ' + ' '.join(f'x{i}' for i in range(1, Dv)))
    Xp = sp.symbols('tp ' + ' '.join(f'x{i}p' for i in range(1, Dv)))
    a, ap = -1 / (Hs * X[0]), -1 / (Hs * Xp[0])
    y = a * ap * Hs**2 * (-(X[0] - Xp[0])**2 + sum((X[i] - Xp[i])**2 for i in range(1, Dv)))
    G = sp.gamma
    k = G(d - 1) / G(d / 2)                                   # units of K
    c1 = {'A': G(d) / G(d / 2 + 1), 'B': -G(d - 1) / G(d / 2 + 1), 'C': 2 * G(d - 2) / G(d / 2 + 1)}
    f = {I: c1[I] * y / 4 + (k * sp.log(a * ap) if I == 'A' else 0) for I in 'ABC'}
    coinc = {Xp[i]: X[i] for i in range(Dv)}
    unit = Hs**2 * a**2
    S = {I: [[sp.simplify(sp.diff(f[I], X[i], X[j]).subs(coinc) / unit) for j in range(Dv)] for i in range(Dv)] for I in 'ABC'}
    Xm = {I: [[sp.simplify(sp.diff(f[I], X[i], Xp[j]).subs(coinc) / unit) for j in range(Dv)] for i in range(Dv)] for I in 'ABC'}
    return S, Xm


def tensors(Dv):
    d = sp.Integer(Dv)
    Rg = range(Dv)
    eta = [[(-1 if i == 0 else 1) if i == j else 0 for j in Rg] for i in Rg]
    u = [1 if m == 0 else 0 for m in Rg]
    eb = [[eta[m][n] + u[m] * u[n] for n in Rg] for m in Rg]
    TA = lambda m, n, r, s: eb[m][r] * eb[s][n] + eb[m][s] * eb[r][n] - sp.Integer(2) / (d - 3) * eb[m][n] * eb[r][s]
    TB = lambda m, n, r, s: -(u[m] * eb[n][r] * u[s] + u[n] * eb[m][r] * u[s] + u[m] * eb[n][s] * u[r] + u[n] * eb[m][s] * u[r])
    fC = lambda m, n: (d - 3) * u[m] * u[n] + eb[m][n]
    TC = lambda m, n, r, s: sp.Integer(2) / ((d - 3) * (d - 2)) * fC(m, n) * fC(r, s)
    return {'A': TA, 'B': TB, 'C': TC}, [eta[i][i] for i in Rg]


def ten_terms(T, e, S, X, Rg, literal=False):
    """Hand-written contractions; returns list of the ten values for one T^I."""
    P3 = list(itertools.product(Rg, Rg, Rg))
    Ls = X if literal else S        # literal primes of (21): one derivative per leg everywhere
    v = []
    v.append(sum(e[m] * e[n] * e[l] * T(m, n, l, n) * Ls[m][l] for m, n, l in P3))       # 1  h^{mn} d_m d^l h_{ln}
    v.append(sum(e[m] * e[n] * e[l] * T(m, n, m, n) * Ls[l][l] for m, n, l in P3))       # 2  h^{mn} d^l d_l h_{mn}
    v.append(sum(e[m] * e[n] * e[a] * T(m, n, a, a) * Ls[m][n] for m, n, a in P3))       # 3  h^{mn} d_m d_n h
    v.append(sum(e[m] * e[n] * e[l] * T(m, n, m, n) * X[l][l] for m, n, l in P3))        # 4  d_l h^{mn} d^l h_{mn}
    v.append(sum(e[m] * e[n] * e[a] * T(m, n, a, a) * X[m][n] for m, n, a in P3))        # 5  d_m h^{mn} d_n h
    v.append(sum(e[m] * e[n] * e[l] * T(m, n, l, n) * X[m][l] for m, n, l in P3))        # 6  d_m h^{mn} d^l h_{ln}
    v.append(sum(e[m] * e[n] * e[l] * T(m, n, l, n) * X[l][m] for m, n, l in P3))        # 7  d_l h^{mn} d_m h^l_n
    v.append(sum(e[a] * e[b] * e[m] * T(a, a, b, b) * X[m][m] for a, b, m in P3))        # 8  d_m h d^m h
    v.append(sum(e[a] * e[b] * e[m] * T(a, a, b, b) * Ls[m][m] for a, b, m in P3))       # 9  h d^m d_m h
    v.append(sum(e[a] * e[m] * e[n] * T(a, a, m, n) * Ls[m][n] for a, m, n in P3))       # 10 h d_m d_n h^{mn}
    return v


if __name__ == '__main__':
    res = derived.assemble()
    k = derived.PI.k_47
    print("== (52)-(54): [^{mu nu} T^I_{lambda nu}] component by component ==")
    for Dv in (4, 5, 6, 7):
        d = sp.Integer(Dv)
        T, e = tensors(Dv)
        Rg = range(Dv)
        dbar = lambda m, l: (1 if (m == l and m > 0) else 0)
        d00 = lambda m, l: (1 if (m == 0 and l == 0) else 0)
        printed = {'A': lambda m, l: (d**2 - 3 * d - 2) / (d - 3) * dbar(m, l),
                   'B': lambda m, l: dbar(m, l) + (d - 1) * d00(m, l),
                   'C': lambda m, l: sp.Integer(2) / ((d - 3) * (d - 2)) * ((d - 3)**2 * d00(m, l) + dbar(m, l))}
        oks = []
        for I in 'ABC':
            ok = all(sp.simplify(sum(e[m] * e[n] * T[I](m, n, l, n) for n in Rg) - printed[I](m, l)) == 0
                     for m in Rg for l in Rg)
            oks.append(f"({ {'A':52,'B':53,'C':54}[I] }) {ok}")
        print(f"  D={Dv}: " + "; ".join(oks))
    print("== the ten terms: explicit components vs exact-D formulas of derived.py (units K H^2 a^2) ==")
    for Dv in (4, 5, 6, 7):
        S, X = coincidence_matrices(Dv)
        T, e = tensors(Dv)
        Rg = range(Dv)
        vals = [sum(x) for x in zip(*[ten_terms(T[I], e, S[I], X[I], Rg) for I in 'ABC'])]
        lit = [sum(x) for x in zip(*[ten_terms(T[I], e, S[I], X[I], Rg, literal=True) for I in 'ABC'])]
        exact = [sp.simplify(sp.gammasimp((v * k).subs(Dsym, Dv))) for v in res['V']]
        match = [sp.simplify(sp.gammasimp(a - b)) == 0 for a, b in zip(vals, exact)]
        print(f"  D={Dv}: values {[sp.nsimplify(sp.gammasimp(x)) for x in vals]}")
        print(f"        == derived.py exact-D formulas: {all(match)}")
        if Dv == 4:
            printed59 = [8, 20, -16, -32, 16, -8, -8, 64, -40, -16]
            print(f"        == printed (59) values {printed59}: {[int(sp.nsimplify(x)) for x in vals] == printed59}")
            print(f"        literal primes of (21): {[int(sp.nsimplify(x)) for x in lit]}")
            r = [1, -sp.Rational(1, 2), -sp.Rational(1, 2), -sp.Rational(3, 8), -sp.Rational(1, 2),
                 sp.Rational(1, 2), sp.Rational(1, 4), sp.Rational(1, 8), sp.Rational(1, 4), -sp.Rational(1, 4)]
            print(f"        bracket (59): placement of (15) -> {sum(a * b for a, b in zip(r, vals))};  literal primes -> {sum(a * b for a, b in zip(r, lit))}")
