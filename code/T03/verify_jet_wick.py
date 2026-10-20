"""verify_jet_wick.py -- T03 verifier check: the whole 4-point chain by a second, independent route.

Purpose
    Adversarial re-check of task T03 (Paper A = arXiv:1409.7753v2, conformal 4-point
    contribution) that shares no code with derived.py / tensor_engine.py / check_*.py.
    Instead of the printed bracket of (15) term by term, it starts from the metric:
      (1) (sqrt(-g) R)^(2) for g = eta + eps h is built from scratch (Christoffel route)
          as an exact quadratic form in the jet variables J = {h_mn, d_a h_mn, d_a d_b h_mn}
          at one point (exact rationals, explicit components).  It is compared, monomial by
          monomial, with the printed ten-term bracket of (15): an exact polynomial identity
          at each D, not a sampling test.
      (2) The quadratic form is Wick-contracted with the dimensionally regulated coincidence
          rules  <h_mn d_a d_b h_rs> = sum_I T^I_mnrs S^I_ab,  <d_a h_mn d_b h_rs> =
          sum_I T^I_mnrs X^I_ab,  S^I = P (s_I eta + delta_IA u u),  X^I = -P s_I eta
          (re-derived independently in verify_coincidence.py), with T^I from (44)-(46)
          (unit-weight symmetrization; checked against (134)).  The placement of the
          derivatives (same leg / one per leg) is automatic in the jet formalism.
      (3) -iM^2_4pt / (i kappa^2 P delta^D) = -(D-2)/(4(D-1)) <B>/P  (from (14), (15)).

Equations checked
    input (15) bracket; (21) structure and coefficients (through r_i = -c_i/2); the ten values
    of (59) and their exact-D closed forms (T03.tex, eq. t03:Vexplicit); Sigma(D); the final
    (59) and its general-D form (t03:resultD); the dS-invariant / ln(aa') split; (59)
    recomputed with the literal primes of (21) and with all derivatives on one leg.

Method / why D = 4..14 proves the general-D statements
    For each integer D the contractions are exact.  Every quantity compared, multiplied by
    D (D-2)^2 (D-3), is a polynomial in D of degree <= 7 (a full contraction of three
    two-index objects built from eta, etabar, u gives degree <= 3; the coefficients of
    T^I and s_I contribute at most degree 4 after clearing denominators).  Agreement at the
    11 points D = 4..14 therefore proves the identities for all D.

Expected result
    All 'True'.  D=4: <B>/P = -6, -iM^2 = 1 * i kappa^2 P delta = 2 i kappa^2 H^4a^2/16pi^2
    delta^4; V_i/P = [4, 10, -8, -16, 8, -4, -4, 32, -20, -8] (= printed (59)/2); literal
    primes -> bracket 9 P (= 18 in units H^4a^2/16pi^2), all on one leg -> 3/4 P (= 3/2);
    ln(aa') part +2, dS-invariant part -1 (units i kappa^2 P delta).
    See expected_output/verify_jet_wick.txt.

Runtime
    about 40 s (D = 13, 14 dominate).  Pure Python (fractions); no SymPy needed.
"""
from fractions import Fraction as Fr
import sys


def closed_forms(D):
    """Closed forms claimed in T03.tex (units of P)."""
    D = Fr(D)
    V1 = (D**4 - 6*D**3 + 9*D**2 + 4*D - 16) / (D - 2)**2
    V3 = -4*(D**2 - 3*D + 4) / (D - 2)**2
    V2 = (D**6 - 10*D**5 + 35*D**4 - 44*D**3 - 10*D**2 + 52*D - 8) / ((D - 3)*(D - 2)**2)
    V9 = -4*(D**4 - 7*D**3 + 18*D**2 - 20*D + 4) / ((D - 3)*(D - 2)**2)
    V = [V1, V2, V3, -D*V1, -V3, -V1, -V1, -D*V3, V9, V3]
    Sigma = -D*(D - 1)*(D**2 - 9*D + 16) / (8*(D - 2))
    total = -D*(D**2 - 9*D + 16) / 16          # coefficient of i kappa^2 P delta^D
    return V, Sigma, total


def run(D):
    idx = range(D)
    e = [Fr(-1) if m == 0 else Fr(1) for m in idx]       # eta = diag(e), eta^{-1} = eta
    eta = [[e[m] if m == n else Fr(0) for n in idx] for m in idx]
    etab = [[Fr(1) if (m == n and m > 0) else Fr(0) for n in idx] for m in idx]
    u = [Fr(1) if m == 0 else Fr(0) for m in idx]

    var = {}

    def V(key):
        if key not in var:
            var[key] = len(var)
        return var[key]
    hv = lambda m, n: V(('h',) + tuple(sorted((m, n))))
    dhv = lambda m, n, a: V(('dh',) + tuple(sorted((m, n))) + (a,))
    ddhv = lambda m, n, a, b: V(('ddh',) + tuple(sorted((m, n))) + tuple(sorted((a, b))))

    def ladd(*ls):
        out = {}
        for l in ls:
            for k, c in l.items():
                out[k] = out.get(k, 0) + c
        return {k: c for k, c in out.items() if c != 0}
    lsc = lambda c, l: {k: c*v for k, v in l.items()} if c != 0 else {}

    def qmul(l1, l2):
        out = {}
        for i, a in l1.items():
            for j, b in l2.items():
                k = (i, j) if i <= j else (j, i)
                out[k] = out.get(k, 0) + a*b
        return out

    def qadd(*qs):
        out = {}
        for q in qs:
            for k, c in q.items():
                out[k] = out.get(k, 0) + c
        return {k: c for k, c in out.items() if c != 0}
    qsc = lambda c, q: {k: c*v for k, v in q.items()}

    h = [[{hv(m, n): Fr(1)} for n in idx] for m in idx]
    dh = [[[{dhv(m, n, a): Fr(1)} for a in idx] for n in idx] for m in idx]
    ddh = [[[[{ddhv(m, n, a, b): Fr(1)} for b in idx] for a in idx] for n in idx] for m in idx]

    # ---------------- (sqrt(-g) R)^(2) from the metric, g = eta + eps h ----------------
    M1 = [[lsc(e[m]*e[n], h[m][n]) for n in idx] for m in idx]                 # ginv = eta - eps M1 + ...
    N1 = [[[lsc(e[m]*e[n], dh[m][n][l]) for n in idx] for m in idx] for l in idx]   # d_l ginv = -eps N1 + ...
    G = [[[ladd(lsc(Fr(1, 2), dh[s][n][m]), lsc(Fr(1, 2), dh[s][m][n]), lsc(Fr(-1, 2), dh[m][n][s]))
           for n in idx] for m in idx] for s in idx]                            # Gamma_{smn}/eps
    dG = [[[[ladd(lsc(Fr(1, 2), ddh[s][n][m][l]), lsc(Fr(1, 2), ddh[s][m][n][l]), lsc(Fr(-1, 2), ddh[m][n][s][l]))
             for n in idx] for m in idx] for s in idx] for l in idx]            # d_l Gamma_{smn}/eps
    G1 = [[[lsc(e[r], G[r][m][n]) for n in idx] for m in idx] for r in idx]     # Gamma^r_{mn} at O(eps)
    R1 = [[ladd(*[ladd(lsc(e[r], dG[r][r][m][n]), lsc(-e[r], dG[n][r][m][r])) for r in idx])
           for n in idx] for m in idx]                                          # R_{mn} at O(eps)

    def dGam2(l, r, m, n):                                                       # d_l Gamma^r_{mn} at O(eps^2)
        out = {}
        for s in idx:
            out = qadd(out, qsc(-1, qmul(N1[l][r][s], G[s][m][n])), qsc(-1, qmul(M1[r][s], dG[l][s][m][n])))
        return out

    def R2(m, n):                                                                # R_{mn} at O(eps^2)
        out = {}
        for r in idx:
            out = qadd(out, dGam2(r, r, m, n), qsc(-1, dGam2(n, r, m, r)))
            for l in idx:
                out = qadd(out, qmul(G1[r][r][l], G1[l][m][n]), qsc(-1, qmul(G1[r][n][l], G1[l][m][r])))
        return out
    Rlin = ladd(*[lsc(e[m], R1[m][m]) for m in idx])
    Rq = {}
    for m in idx:
        Rq = qadd(Rq, qsc(e[m], R2(m, m)))
        for n in idx:
            Rq = qadd(Rq, qsc(-1, qmul(M1[m][n], R1[m][n])))
    trh = ladd(*[lsc(e[m], h[m][m]) for m in idx])
    sqrtgR2 = qadd(Rq, qmul(lsc(Fr(1, 2), trh), Rlin))                          # R^(2) + (h/2) R^(1)

    # ---------------- printed bracket of (15) -----------------------------------------
    dtr = [ladd(*[lsc(e[al], dh[al][al][a]) for al in idx]) for a in idx]
    ddtr = [[ladd(*[lsc(e[al], ddh[al][al][a][b]) for al in idx]) for b in idx] for a in idx]
    I3 = [(m, n, l) for m in idx for n in idx for l in idx]
    I2 = [(m, n) for m in idx for n in idx]
    T = {
        1: qadd(*[qsc(e[m]*e[n]*e[l], qmul(h[m][n], ddh[l][n][m][l])) for m, n, l in I3]),   # h^{mn} h_{ln,m}^{l}
        2: qadd(*[qsc(e[m]*e[n]*e[l], qmul(h[m][n], ddh[m][n][l][l])) for m, n, l in I3]),   # h^{mn} h_{mn,l}^{l}
        3: qadd(*[qsc(e[m]*e[n], qmul(h[m][n], ddtr[m][n])) for m, n in I2]),                # h^{mn} h_{,mn}
        4: qadd(*[qsc(e[m]*e[n]*e[l], qmul(dh[m][n][l], dh[m][n][l])) for m, n, l in I3]),   # h^{mn}_{,l} h_{mn}^{,l}
        5: qadd(*[qsc(e[m]*e[n], qmul(dh[m][n][m], dtr[n])) for m, n in I2]),                # h^{mn}_{,m} h_{,n}
        6: qadd(*[qsc(e[m]*e[n]*e[l], qmul(dh[m][n][m], dh[l][n][l])) for m, n, l in I3]),   # h^{mn}_{,m} h_{ln}^{,l}
        7: qadd(*[qsc(e[m]*e[n]*e[l], qmul(dh[m][n][l], dh[l][n][m])) for m, n, l in I3]),   # h^{mn}_{,l} h^l_{n,m}
        8: qadd(*[qsc(e[m], qmul(dtr[m], dtr[m])) for m in idx]),                             # h_{,m} h^{,m}
        9: qadd(*[qsc(e[m], qmul(trh, ddtr[m][m])) for m in idx]),                            # h h^{,m}_m
        10: qadd(*[qsc(e[m]*e[n], qmul(trh, ddh[m][n][m][n])) for m, n in I2]),               # h h^{mn}_{,mn}
    }
    c = {1: Fr(-2), 2: Fr(1), 3: Fr(1), 4: Fr(3, 4), 5: Fr(1), 6: Fr(-1), 7: Fr(-1, 2), 8: Fr(-1, 4),
         9: Fr(-1, 2), 10: Fr(1, 2)}
    bracket = qadd(*[qsc(c[i], T[i]) for i in T])
    identity15 = len(qadd(sqrtgR2, qsc(-1, bracket))) == 0

    # ---------------- tensor factors and coincidence rules ----------------------------
    Df = Fr(D)
    TA = lambda m, n, r, s: etab[m][r]*etab[n][s] + etab[m][s]*etab[n][r] - Fr(2)/(Df - 3)*etab[m][n]*etab[r][s]
    TB = lambda m, n, r, s: -(u[m]*etab[n][r]*u[s] + u[m]*etab[n][s]*u[r] + u[n]*etab[m][r]*u[s] + u[n]*etab[m][s]*u[r])
    TC = lambda m, n, r, s: Fr(2)/((Df - 3)*(Df - 2))*((Df - 3)*u[m]*u[n] + etab[m][n])*((Df - 3)*u[r]*u[s] + etab[r][s])
    Tf = {'A': TA, 'B': TB, 'C': TC}
    ok134 = all(TA(m, n, r, s) + TB(m, n, r, s) + TC(m, n, r, s)
                == eta[m][r]*eta[n][s] + eta[m][s]*eta[n][r] - Fr(2)/(Df - 2)*eta[m][n]*eta[r][s]
                for m in idx for n in idx for r in idx for s in idx)
    sI = {'A': (Df - 1)/Df, 'B': -1/Df, 'C': Fr(2)/(Df*(Df - 2))}
    S = lambda I, a, b: sI[I]*eta[a][b] + (u[a]*u[b] if I == 'A' else 0)
    S_noln = lambda I, a, b: sI[I]*eta[a][b]
    X = lambda I, a, b: -sI[I]*eta[a][b]
    inv = {v: k for k, v in var.items()}

    def wick(q, same=S, cross=X):
        tot = Fr(0)
        for (i, j), cf in q.items():
            ki, kj = inv[i], inv[j]
            if ki[0] == 'ddh':
                ki, kj = kj, ki
            if ki[0] == 'h' and kj[0] == 'ddh':
                (m, n), (r, s), (a, b) = ki[1:3], kj[1:3], kj[3:5]
                tot += cf*sum(Tf[I](m, n, r, s)*same(I, a, b) for I in 'ABC')
            elif ki[0] == 'dh' and kj[0] == 'dh':
                (m, n), a, (r, s), b = ki[1:3], ki[3], kj[1:3], kj[3]
                tot += cf*sum(Tf[I](m, n, r, s)*cross(I, a, b) for I in 'ABC')
            else:
                raise ValueError('unexpected monomial %s %s' % (ki, kj))
        return tot

    B_P = wick(sqrtgR2)
    total = -(Df - 2)/(4*(Df - 1))*B_P
    total_noln = -(Df - 2)/(4*(Df - 1))*wick(sqrtgR2, same=S_noln)
    Vi = [wick(T[i]) for i in range(1, 11)]
    r = [-c[i]/2 for i in range(1, 11)]
    Sigma = sum(a*b for a, b in zip(r, Vi))
    lit = [wick(T[i], same=X) if i in (1, 2, 3, 9, 10) else Vi[i - 1] for i in range(1, 11)]
    one = [wick(T[i], cross=S) if i in (4, 5, 6, 7, 8) else Vi[i - 1] for i in range(1, 11)]
    Vc, Sigc, totc = closed_forms(D)
    return dict(ok134=ok134, identity15=identity15, nmono=len(sqrtgR2), B_P=B_P, total=total,
                total_ok=(total == totc), Vi=Vi, Vi_ok=(Vi == Vc), Sigma=Sigma, Sigma_ok=(Sigma == Sigc),
                consistent=(total == (Df - 2)/(2*(Df - 1))*Sigma),
                ln_part=total - total_noln, dS_part=total_noln,
                lit=sum(a*b for a, b in zip(r, lit)), one=sum(a*b for a, b in zip(r, one)))


if __name__ == '__main__':
    Ds = [int(a) for a in sys.argv[1:]] or list(range(4, 15))
    allok = True
    print("units: P = H^D a^2 Gamma(D-1)/((4pi)^{D/2} Gamma(D/2))  (= 2 H^4a^2/16pi^2 at D=4)")
    for D in Ds:
        r = run(D)
        ok = r['ok134'] and r['identity15'] and r['total_ok'] and r['Vi_ok'] and r['Sigma_ok'] and r['consistent']
        allok = allok and ok
        print(f"D={D:2d}: (134) {r['ok134']}; (sqrt(-g)R)^(2) == bracket (15) exactly "
              f"[{r['nmono']} monomials]: {r['identity15']}")
        print(f"       <B>/P = {r['B_P']};  -iM^2/(i k^2 P delta) = {r['total']}  == -D(D^2-9D+16)/16: {r['total_ok']}")
        print(f"       V_i/P = {[str(v) for v in r['Vi']]}  == closed forms: {r['Vi_ok']}")
        print(f"       Sigma = {r['Sigma']} == closed form: {r['Sigma_ok']};  total == (D-2)/(2(D-1)) Sigma: {r['consistent']}")
        print(f"       split (units i k^2 P delta): ln(aa') part {r['ln_part']}, dS-invariant part {r['dS_part']};"
              f"  literal-primes bracket {r['lit']}, all-one-leg bracket {r['one']}")
    print("ALL TRUE:", allok)
    if Ds == list(range(4, 15)):
        print("11 points D=4..14; D(D-2)^2(D-3) x (each compared quantity) has degree <= 7 in D,"
              " so the closed forms hold identically in D.")
