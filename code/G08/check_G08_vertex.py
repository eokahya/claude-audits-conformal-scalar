"""
check_G08_vertex.py -- G08 part (a): the vertex data used by g08lib.

Purpose
  The ln(aa') part of the graviton propagator, k T^A [ln a + ln a'], is purely spatial
  and depends on time only.  In this sector the graviton is effectively h_ij(eta), and
  the scalar operator is that of the metric g~ = diag(-1, delta + kappa h(eta)).
  This script verifies the three inputs of g08lib.vertex_coefficients:
    (a1) sqrt(gamma) and sqrt(gamma) gamma^{ij} to O(kappa^2) in trace form
         (= B (14) restricted to h_ij(eta)): exact matrix series for random symmetric
         rational matrices in n = 2, 3, 4, 5 spatial dimensions;
    (a2) sqrt(-g) R to O(kappa^2) in trace form (= B (15) bracket restricted to h_ij(eta)):
         exact curvature computation (Christoffels, Ricci scalar) for a generic symmetric
         h_ij(t) of six (n=3) or three (n=2) arbitrary functions;
    (a3) the B (15) bracket itself, term by term S1..S10, reduced to h_ij(eta) by explicit
         index sums at D = 4 (paper input, already confirmed by T01);
    (a4) the five contraction numbers <A_ij B_kl> = [T^A]_ijkl of the bilinear invariants,
         by explicit index sums at D = 4..9, against the closed forms of g08lib.
Method: sympy, exact.  Expected: every residual 0.  Runtime: ~20 s.
"""
import itertools
import random
import sympy as sp
from g08lib import contraction_values

random.seed(8)
kap, t = sp.symbols('kappa t')


def rand_sym(n):
    M = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            M[i, j] = M[j, i] = sp.Rational(random.randint(-9, 9), random.randint(1, 7))
    return M


print("(a1) sqrt(gamma), sqrt(gamma) gamma^{-1}: exact series vs trace form (B (14) on h_ij(eta))")
for n in (2, 3, 4, 5):
    h = rand_sym(n)
    g = sp.eye(n) + kap * h
    sq = sp.series(sp.sqrt(g.det()), kap, 0, 3).removeO()
    tr1, tr2 = h.trace(), (h * h).trace()
    sq_tr = 1 + kap * tr1 / 2 + kap**2 * (tr1**2 / 8 - tr2 / 4)
    r1 = sp.expand(sq - sq_tr)
    ginv = (g.adjugate() / g.det())
    M = (sq_tr * ginv).applyfunc(lambda e: sp.series(e, kap, 0, 3).removeO())
    M_tr = sp.eye(n) + kap * (tr1 / 2 * sp.eye(n) - h) + kap**2 * (h * h - tr1 * h / 2 + (tr1**2 / 8 - tr2 / 4) * sp.eye(n))
    r2 = (M - M_tr).applyfunc(sp.expand)
    print(f"   n = {n}: residual sqrt = {r1}, residual sqrt*ginv = {r2 == sp.zeros(n, n)}")

print("\n(a2) sqrt(-g) R for g = diag(-1, 1 + kappa h(t)): exact curvature vs trace form")


def ricci_scalar_truncated(n):
    funcs = {}
    hm = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            f = sp.Function(f'h{i}{j}')(t)
            funcs[(i, j)] = f
            hm[i, j] = hm[j, i] = f
    Dd = n + 1
    X = [t] + list(sp.symbols(f'x1:{n+1}'))
    g = sp.zeros(Dd, Dd)
    g[0, 0] = -1
    gi = sp.zeros(Dd, Dd)
    gi[0, 0] = -1
    hinv = sp.eye(n) - kap * hm + kap**2 * hm * hm          # exact to O(kappa^2)
    for i in range(n):
        for j in range(n):
            g[i + 1, j + 1] = (sp.eye(n) + kap * hm)[i, j]
            gi[i + 1, j + 1] = hinv[i, j]

    def trunc(e):
        e = sp.expand(e)
        return sum(e.coeff(kap, k) * kap**k for k in range(3))

    Gam = [[[0] * Dd for _ in range(Dd)] for _ in range(Dd)]
    for l, m, nn in itertools.product(range(Dd), repeat=3):
        s = 0
        for r in range(Dd):
            if gi[l, r] != 0:
                s += gi[l, r] * (sp.diff(g[r, m], X[nn]) + sp.diff(g[r, nn], X[m]) - sp.diff(g[m, nn], X[r]))
        Gam[l][m][nn] = trunc(s / 2)
    Ric = sp.zeros(Dd, Dd)
    for m, nn in itertools.product(range(Dd), repeat=2):
        s = 0
        for l in range(Dd):
            s += sp.diff(Gam[l][m][nn], X[l]) - sp.diff(Gam[l][m][l], X[nn])
            for r in range(Dd):
                s += Gam[l][l][r] * Gam[r][m][nn] - Gam[l][nn][r] * Gam[r][m][l]
        Ric[m, nn] = trunc(s)
    R = trunc(sum(gi[m, nn] * Ric[m, nn] for m in range(Dd) for nn in range(Dd)))
    tr1, tr2 = hm.trace(), (hm * hm).trace()
    sq = 1 + kap * tr1 / 2 + kap**2 * (tr1**2 / 8 - tr2 / 4)
    sqR = trunc(sq * R)
    hd, hdd = hm.diff(t), hm.diff(t, 2)
    td, tdd = tr1.diff(t), tr1.diff(t, 2)
    form = kap * tdd + kap**2 * (-(hm * hdd).trace() - sp.Rational(3, 4) * (hd * hd).trace()
                                 + td**2 / 4 + tr1 * tdd / 2)
    return sp.simplify(sp.expand(sqR - form))


for n in (2, 3):
    print(f"   n = {n} (D = {n+1}): residual = {ricci_scalar_truncated(n)}")

print("\n(a3) B (15) bracket, S1..S10 reduced to h_ij(eta) by explicit index sums (D = 4)")
n = 3
Dd = 4
X = sp.symbols('t x1 x2 x3')
eta_m = sp.diag(-1, 1, 1, 1)
hm = sp.zeros(Dd, Dd)
for i in range(n):
    for j in range(i, n):
        f = sp.Function(f'h{i}{j}')(X[0])
        hm[i + 1, j + 1] = hm[j + 1, i + 1] = f
hup = eta_m * hm * eta_m                       # h^{mu nu}
htr = sum(eta_m[m, m] * hm[m, m] for m in range(Dd))
d = lambda e, m: sp.diff(e, X[m])
dup = lambda e, m: eta_m[m, m] * sp.diff(e, X[m])
R = range(Dd)
S = {}
S[1] = sum(hup[m, nn] * d(dup(hm[l, nn], l), m) for m in R for nn in R for l in R)
S[2] = sum(hup[m, nn] * sum(dup(d(hm[m, nn], l), l) for l in R) for m in R for nn in R)
S[3] = sum(hup[m, nn] * d(d(htr, m), nn) for m in R for nn in R)
S[4] = sum(d(hm[m, nn], l) * dup(hup[m, nn], l) for m in R for nn in R for l in R)
S[5] = sum(d(hup[m, nn], m) * d(htr, nn) for m in R for nn in R)
S[6] = sum(d(hup[m, nn], m) * dup(hm[l, nn], l) for m in R for nn in R for l in R)
S[7] = sum(d(hm[m, nn], l) * dup(hup[l, nn], m) for m in R for nn in R for l in R)
S[8] = sum(d(htr, m) * dup(htr, m) for m in R)
S[9] = htr * sum(dup(d(htr, l), l) for l in R)
S[10] = htr * sum(d(d(hup[m, nn], m), nn) for m in R for nn in R)
lin = -sum(dup(d(htr, l), l) for l in R) + sum(d(d(hup[m, nn], m), nn) for m in R for nn in R)
quad = (-2 * S[1] + S[2] + S[3] + sp.Rational(3, 4) * S[4] + S[5] - S[6] - S[7] / 2 - S[8] / 4
        - S[9] / 2 + S[10] / 2)
hs = hm[1:, 1:]
tr1 = hs.trace()
form1 = sp.diff(tr1, X[0], 2)
form2 = (-(hs * hs.diff(X[0], 2)).trace() - sp.Rational(3, 4) * (hs.diff(X[0]) * hs.diff(X[0])).trace()
         + sp.diff(tr1, X[0])**2 / 4 + tr1 * sp.diff(tr1, X[0], 2) / 2)
print("   linear term  -d^2 h + h^{mu nu}_{,mu nu}  - t'' :", sp.simplify(lin - form1))
print("   quadratic bracket of B (15)  - trace form      :", sp.simplify(sp.expand(quad - form2)))
print("   (S1, S3, S5, S6, S7, S10 vanish on h_ij(eta):",
      [sp.simplify(S[k]) == 0 for k in (1, 3, 5, 6, 7, 10)], ")")

print("\n(a4) contraction numbers <A_ij B_kl> = [T^A]_ijkl by explicit index sums")
for Dv in range(4, 10):
    nn = Dv - 1
    P = sp.symbols(f'p1:{nn+1}')
    p2 = sum(q**2 for q in P)
    dl = lambda i, j: 1 if i == j else 0
    T = lambda i, j, k, l: dl(i, k) * dl(j, l) + dl(i, l) * dl(j, k) - sp.Rational(2, Dv - 3) * dl(i, j) * dl(k, l)
    rng = range(nn)
    tt = sum(T(i, i, k, k) for i in rng for k in rng)
    tp = sp.expand(sum(T(i, i, k, l) * P[k] * P[l] for i in rng for k in rng for l in rng))
    pt = sp.expand(sum(T(i, j, k, k) * P[i] * P[j] for i in rng for j in rng for k in rng))
    pp = sp.expand(sum(T(i, j, k, l) * P[i] * P[j] * P[k] * P[l]
                       for i in rng for j in rng for k in rng for l in rng))
    tr = sum(T(i, j, j, i) for i in rng for j in rng)
    pq = sp.expand(sum(T(i, j, j, l) * P[i] * P[l] for i in rng for j in rng for l in rng))
    cv = contraction_values(sp.Integer(Dv))
    res = [sp.simplify(tt - cv['tt']), sp.simplify(tp - cv['tp'] * p2), sp.simplify(pt - cv['tp'] * p2),
           sp.simplify(pp - cv['pp'] * p2**2), sp.simplify(tr - cv['tr']), sp.simplify(pq - cv['pq'] * p2)]
    print(f"   D = {Dv}: residuals (trAtrB, trA pBp, pAp trB, pAp pBp, tr AB, pABp) = {res}")
cv = contraction_values()
print("   closed forms:", {k: sp.factor(v) for k, v in cv.items()})
print("   note: pAp pBp -> 2(D-4)/(D-3) p^4 vanishes at D = 4.")
