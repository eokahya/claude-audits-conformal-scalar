"""verify_independent.py -- T01 verifier re-check by routes different from the deriver's scripts.

Purpose
    Independent re-check (added at verification) of the T01 results of Papers A, B, C
    (S. Boran, E. O. Kahya, S. Park: arXiv:1409.7753v2, arXiv:1704.05880v3, arXiv:1708.01831v3).
    Nothing is imported from the other T01 scripts; no printed target is used as an input
    (printed values appear only as comparison targets, marked "printed").

Equations checked and method
    (V1) R~ and sqrt(-g~) R~ to O(kappa^2), pointwise [A (12), (15) = B (12), (15); notes eq. R~, (A.12')].
         Route: the fully covariant Riemann tensor
             R_{iklm} = 1/2 (g_{im,kl} + g_{kl,im} - g_{il,km} - g_{km,il})
                        + g_{np} (G^n_{kl} G^p_{im} - G^n_{km} G^p_{il}),   R = g^{il} g^{km} R_{iklm},
         which needs g^{-1} only at the point (the deriver's jetcurv.py uses dGamma with d g^{-1}).
         Exact arithmetic: g = eta + kappa h with random integer 2-jets of h, inverse over the field
         QQ(kappa), Taylor coefficients by series division.  D = 3, 4, 5 and 7 (D = 7 is not in the
         deriver's checks).  Only jets with h R1 != 0 at the point are kept, so that every jet
         discriminates R~ from sqrt(-g~) R~.  A ten-coefficient fit from the D = 3, 4, 5 data.
         Validation: S^2 (R = 2/r^2) and de Sitter (R = D(D-1)H^2, D = 3, 4, 5).
    (V2) Weyl identity with its total derivative [A (8) = B (8) = C (6); notes (A.8')]:
             L_Mat(phi, g) = L_Mat(phi~, g~) + d_mu V^mu,  V^mu = (D-2)/4 phi~^2 sqrt(-g~) g~^{mu nu} d_nu ln Omega.
         Route: exact evaluation at one point from random rational 2-jets of a fully generic
         (non-diagonal) g~, of Omega and of phi~, D = 3..7.  sqrt(-g~) is divided out exactly with
         Jacobi's formula (d_mu V^mu / sqrt(-g~) = d_mu W^mu + (1/2) g~^{ab} d_mu g~_{ab} W^mu) and
         sqrt(-g)/sqrt(-g~) = Omega^D.  Omega(x0) = q^2 (q rational).  Negative controls: drop d V,
         flip the sign of V, coupling 1/12 at D = 5 (must fail) and at D = 4 (must pass).
    (V3) A (10), A (11), B (14) from the exact metric (field inverse, determinant series), D = 4, 5, 7.
    (V4) Weyl mode h = sigma eta: exact (sqrt(-g)R)^(1), (2) of g = (1 + kappa sigma(x)) eta at a
         random point (covariant Riemann route) versus (1-D) d^2 s and
         -(1/2)(D-1)(D-4) s d^2 s - (1/4)(D-1)(D-6)(ds)^2, the value the A (15) bracket takes at
         h = s eta; D = 3..7.  (The reduction modulo total derivatives was redone by hand.)
    (V5) Tree identity at symbolic D [notes eq. (tree)]:
             [d_m(a^{D-2} eta^{mn} d_n) - D(D-2)/4 H^2 a^D](a^{1-D/2} f) = a^{D/2-1} d^2 f;
         the printed curvature term of A (2)/B (1) at D = 4 (no sqrt(-g)) leaves 2H^2(a^3 - 1/a) f.
    (V6) Cosmic-time plane-wave operators at D = 4 and the map u = u~/a [C (57); pointer for T29].
    (V7) A 0-dimensional model (2 scalar sites, 1 graviton mode, couplings g h p.V.p + lam h^2 p.W.p):
         d^2(i Gamma_1)/dF dF from i Gamma_1 = -(1/2) ln det(-i S'') equals
         <i dS3 i dS3>_0 + <i d^2 S4>_0 with <p p> = i K^{-1}, <h h> = i/Q  [A (13), (14) = B (13),
         definition sign Gamma = S - (1/2) F M^2 F]; the opposite sign fails; under a field-independent
         rescaling F = L F~ the kernel maps as M~ = L M L [notes eq. (map)].

Expected result
    Every check prints True or residual 0, except the negative controls (nonzero, as stated) and the
    line "printed (12) bracket == R~^(2)", which is False for every jet.  Fits: R~^(2) =
    (-2, 1, 1, 3/4, 1, -1, -1/2, -1/4, 0, 0), (sqrt(-g~)R~)^(2) = (-2, 1, 1, 3/4, 1, -1, -1/2, -1/4,
    -1/2, 1/2), rank 10, zero residual.

Runtime
    About 2-3 minutes (mostly the D = 5 and D = 7 curvature jets).  sympy and the standard library only.
"""
import itertools
import random
import time

import sympy as sp
from sympy import Rational as Q

k = sp.Symbol('kappa')
T0 = time.time()


def stamp():
    return f'[{time.time() - T0:.1f} s]'


# ----------------------------------------------------------------------------------------------
# covariant Riemann route: R at a point from (g, dg, ddg) and the exact inverse at the point
# ----------------------------------------------------------------------------------------------
def ricci_scalar(g0, g1, g2, D, ginv):
    """g0[i][j]; g1[i][j][l] = d_l g_ij; g2[i][j][l][r] = d_l d_r g_ij; ginv = exact inverse of g0."""
    Gl = [[[(g1[s][n][m] + g1[s][m][n] - g1[m][n][s]) / 2 for n in range(D)] for m in range(D)] for s in range(D)]
    Gu = [[[sum(ginv[r][s] * Gl[s][m][n] for s in range(D)) for n in range(D)] for m in range(D)] for r in range(D)]
    Rs = 0
    for i, kk, l, m in itertools.product(range(D), repeat=4):
        c = ginv[i][l] * ginv[kk][m]
        if c == 0:
            continue
        t = (g2[i][m][kk][l] + g2[kk][l][i][m] - g2[i][l][kk][m] - g2[kk][m][i][l]) / 2
        t += sum(g0[n][p] * (Gu[n][kk][l] * Gu[p][i][m] - Gu[n][kk][m] * Gu[p][i][l])
                 for n in range(D) for p in range(D))
        Rs += c * t
    return Rs


def taylor2(expr):
    """Exact Taylor coefficients c0, c1, c2 in kappa of a rational function regular at kappa = 0."""
    num, den = sp.fraction(sp.together(expr))
    pn, pd = sp.Poly(sp.expand(num), k), sp.Poly(sp.expand(den), k)
    n = [pn.coeff_monomial(k ** i) for i in range(3)]
    d = [pd.coeff_monomial(k ** i) for i in range(3)]
    c0 = n[0] / d[0]
    c1 = (n[1] - c0 * d[1]) / d[0]
    c2 = (n[2] - c0 * d[2] - c1 * d[1]) / d[0]
    return [sp.nsimplify(c0), sp.nsimplify(c1), sp.nsimplify(c2)]


def validate_routine():
    th, r = sp.symbols('th r', positive=True)
    G = sp.diag(r ** 2, r ** 2 * sp.sin(th) ** 2)
    x = [th, sp.Symbol('ph')]
    g0 = [[G[i, j] for j in range(2)] for i in range(2)]
    g1 = [[[sp.diff(G[i, j], x[l]) for l in range(2)] for j in range(2)] for i in range(2)]
    g2 = [[[[sp.diff(G[i, j], x[l], x[m]) for m in range(2)] for l in range(2)] for j in range(2)] for i in range(2)]
    Gi = G.inv()
    Rv = sp.simplify(ricci_scalar(g0, g1, g2, 2, [[Gi[i, j] for j in range(2)] for i in range(2)]))
    print(f'  S^2 of radius r: R = {Rv}  (== 2/r^2: {sp.simplify(Rv - 2 / r ** 2) == 0})')
    H, e = sp.symbols('H e')
    for D in (3, 4, 5):
        xs = [e] + list(sp.symbols(f'x1:{D}'))
        a = -1 / (H * e)
        G = sp.diag(*([-a ** 2] + [a ** 2] * (D - 1)))
        g0 = [[G[i, j] for j in range(D)] for i in range(D)]
        g1 = [[[sp.diff(G[i, j], xs[l]) for l in range(D)] for j in range(D)] for i in range(D)]
        g2 = [[[[sp.diff(G[i, j], xs[l], xs[m]) for m in range(D)] for l in range(D)] for j in range(D)] for i in range(D)]
        Gi = G.inv()
        Rv = sp.simplify(ricci_scalar(g0, g1, g2, D, [[Gi[i, j] for j in range(D)] for i in range(D)]))
        print(f'  de Sitter D={D}: R = {Rv}  (== D(D-1)H^2: {sp.simplify(Rv - D * (D - 1) * H ** 2) == 0})')


# ----------------------------------------------------------------------------------------------
# (V1)
# ----------------------------------------------------------------------------------------------
def rand_jet(D, rng, M=5):
    A = [[0] * D for _ in range(D)]
    B = [[[0] * D for _ in range(D)] for _ in range(D)]
    C = [[[[0] * D for _ in range(D)] for _ in range(D)] for _ in range(D)]
    for m in range(D):
        for n in range(m, D):
            v = rng.randint(-M, M); A[m][n] = A[n][m] = v
            for l in range(D):
                v = rng.randint(-M, M); B[m][n][l] = B[n][m][l] = v
                for r in range(l, D):
                    v = rng.randint(-M, M)
                    C[m][n][l][r] = C[n][m][l][r] = C[m][n][r][l] = C[n][m][r][l] = v
    return A, B, C


def basis(A, B, C, D):
    """S1..S10 and R1 at the point; h_{mn} = A + B x + C x x/2; indices moved with eta."""
    et = [-1] + [1] * (D - 1)
    rg = range(D)
    Au = [[et[m] * et[n] * A[m][n] for n in rg] for m in rg]
    trh = sum(et[m] * A[m][m] for m in rg)
    dtr = [sum(et[m] * B[m][m][l] for m in rg) for l in rg]
    ddtr = [[sum(et[m] * C[m][m][l][r] for m in rg) for r in rg] for l in rg]
    divB = [sum(et[m] * B[m][n][m] for m in rg) for n in rg]
    ddh = sum(et[m] * et[n] * C[m][n][m][n] for m in rg for n in rg)          # d_m d_n h^{mn}
    boxh = sum(et[l] * ddtr[l][l] for l in rg)                               # d^2 h
    S = [sum(Au[m][n] * et[l] * C[l][n][m][l] for m in rg for n in rg for l in rg),   # S1 h^{mn} d_m d^l h_{ln}
         sum(Au[m][n] * et[l] * C[m][n][l][l] for m in rg for n in rg for l in rg),   # S2 h^{mn} d^2 h_{mn}
         sum(Au[m][n] * ddtr[m][n] for m in rg for n in rg),                          # S3 h^{mn} d_m d_n h
         sum(et[l] * et[m] * et[n] * B[m][n][l] ** 2 for m in rg for n in rg for l in rg),  # S4
         sum(et[n] * divB[n] * dtr[n] for n in rg),                                   # S5 d_m h^{mn} d_n h
         sum(et[n] * divB[n] ** 2 for n in rg),                                       # S6 d_m h^{mn} d^l h_{ln}
         sum(B[m][n][l] * et[m] * et[l] * et[n] * B[l][n][m] for m in rg for n in rg for l in rg),  # S7
         sum(et[l] * dtr[l] ** 2 for l in rg),                                        # S8 d h . d h
         trh * boxh,                                                                  # S9 h d^2 h
         trh * ddh]                                                                   # S10 h d_m d_n h^{mn}
    return S, ddh - boxh


def curvature_series(A, B, C, D):
    from sympy.polys.matrices import DomainMatrix
    K = sp.QQ.frac_field(k)
    kk = K.from_sympy(k)
    et = [-1] + [1] * (D - 1)
    g0 = [[K.convert(et[i] if i == j else 0) + kk * K.convert(A[i][j]) for j in range(D)] for i in range(D)]
    g1 = [[[kk * K.convert(B[i][j][l]) for l in range(D)] for j in range(D)] for i in range(D)]
    g2 = [[[[kk * K.convert(C[i][j][l][r]) for r in range(D)] for l in range(D)] for j in range(D)] for i in range(D)]
    dM = DomainMatrix(g0, (D, D), K)
    Rt = taylor2(K.to_sympy(ricci_scalar(g0, g1, g2, D, dM.inv().to_list())))
    detp = sp.Poly(sp.expand(-K.to_sympy(dM.det())), k)
    p1, p2 = detp.coeff_monomial(k), detp.coeff_monomial(k ** 2)
    sq = [1, p1 / 2, p2 / 2 - p1 ** 2 / 8]
    return Rt, Rt[2] + sq[1] * Rt[1] + sq[2] * Rt[0]


def V1():
    print('== (V1) R~ and sqrt(-g~) R~ to O(kappa^2): covariant Riemann route, exact ==')
    validate_routine()
    rng = random.Random(20261019)
    d8 = [Q(-2), 1, 1, Q(3, 4), 1, -1, Q(-1, 2), Q(-1, 4), 0, 0]
    d10 = d8[:8] + [Q(-1, 2), Q(1, 2)]
    printed = [Q(-2), 1, 1, Q(3, 4), 1, -1, Q(-1, 2), Q(-1, 4), Q(-1, 2), Q(1, 2)]   # A (12)=B (12) as read
    rows, rR, rS = [], [], []
    for D, nj in ((3, 6), (4, 5), (5, 3), (7, 1)):
        done = 0
        while done < nj:
            A, B, C = rand_jet(D, rng)
            S, R1 = basis(A, B, C, D)
            if S[9] - S[8] == 0:      # h R1 = 0 at the point: cannot discriminate, skip
                continue
            Rt, sR2 = curvature_series(A, B, C, D)
            dR = sum(c * s for c, s in zip(d8, S)); dS = sum(c * s for c, s in zip(d10, S))
            pr = sum(c * s for c, s in zip(printed, S))
            print(f'  D={D} jet {done}: R^(0)=0 {Rt[0] == 0}; R^(1)=R1 {Rt[1] == R1}; R~^(2)=derived (8 terms) {Rt[2] == dR}; '
                  f'(sqrt(-g)R)^(2)=derived (10 terms) {sR2 == dS}; printed (12) bracket == R~^(2) {pr == Rt[2]}; '
                  f'printed == (sqrt(-g)R)^(2) {pr == sR2}; printed - R~^(2) == (S10-S9)/2 {pr - Rt[2] == Q(S[9] - S[8], 2)}  {stamp()}')
            if D in (3, 4, 5):
                rows.append(S); rR.append(Rt[2]); rS.append(sR2)
            done += 1
    M = sp.Matrix(rows)
    print(f'  fit from the D=3,4,5 jets: {M.shape[0]} equations, rank {M.rank()}')
    for name, rhs in (('R~^(2)', rR), ('(sqrt(-g~)R~)^(2)', rS)):
        sol = (M.T * M).solve(M.T * sp.Matrix(rhs))
        res = M * sol - sp.Matrix(rhs)
        print(f'    {name}: {list(sol)}; max |residual| = {max(abs(x) for x in res)}')


# ----------------------------------------------------------------------------------------------
# (V2)
# ----------------------------------------------------------------------------------------------
def rnd(rng, M=6, den=5):
    return Q(rng.randint(-M, M), rng.randint(1, den))


def weyl_residual(D, rng, coup=None, Vsign=1, keepV=True):
    c = Q(D - 2, 8 * (D - 1)) if coup is None else coup
    s = Q(2 - D, 2)
    eta = [-1] + [1] * (D - 1)
    G0 = [[0] * D for _ in range(D)]
    G1 = [[[0] * D for _ in range(D)] for _ in range(D)]
    G2 = [[[[0] * D for _ in range(D)] for _ in range(D)] for _ in range(D)]
    for i in range(D):
        for j in range(i, D):
            G0[i][j] = G0[j][i] = (eta[i] if i == j else 0) + rnd(rng) / 7
            for l in range(D):
                v = rnd(rng); G1[i][j][l] = G1[j][i][l] = v
                for r in range(l, D):
                    v = rnd(rng)
                    G2[i][j][l][r] = G2[j][i][l][r] = G2[i][j][r][l] = G2[j][i][r][l] = v
    q = Q(rng.randint(1, 9), rng.randint(1, 9))
    O0 = q ** 2
    O1 = [rnd(rng) for _ in range(D)]
    O2 = [[0] * D for _ in range(D)]
    for l in range(D):
        for r in range(l, D):
            O2[l][r] = O2[r][l] = rnd(rng)
    p0 = 0
    while p0 == 0:
        p0 = rnd(rng)
    p1 = [rnd(rng) for _ in range(D)]
    g0 = [[O0 ** 2 * G0[i][j] for j in range(D)] for i in range(D)]
    g1 = [[[2 * O0 * O1[l] * G0[i][j] + O0 ** 2 * G1[i][j][l] for l in range(D)] for j in range(D)] for i in range(D)]
    g2 = [[[[2 * (O1[l] * O1[r] + O0 * O2[l][r]) * G0[i][j] + 2 * O0 * (O1[l] * G1[i][j][r] + O1[r] * G1[i][j][l])
             + O0 ** 2 * G2[i][j][l][r] for r in range(D)] for l in range(D)] for j in range(D)] for i in range(D)]
    Gi = sp.Matrix(G0).inv(); Gi = [[Gi[i, j] for j in range(D)] for i in range(D)]
    gi = sp.Matrix(g0).inv(); gi = [[gi[i, j] for j in range(D)] for i in range(D)]
    Rg = ricci_scalar(g0, g1, g2, D, gi)
    Rt = ricci_scalar(G0, G1, G2, D, Gi)
    Os = q ** (2 * s)                       # Omega0^s
    ph0 = Os * p0
    ph1 = [Os * (p1[l] + s * p0 * O1[l] / O0) for l in range(D)]
    lhs = O0 ** D * (-Q(1, 2) * sum(gi[m][n] * ph1[m] * ph1[n] for m in range(D) for n in range(D)) - c * ph0 ** 2 * Rg)
    rhs = -Q(1, 2) * sum(Gi[m][n] * p1[m] * p1[n] for m in range(D) for n in range(D)) - c * p0 ** 2 * Rt
    dw = [O1[n] / O0 for n in range(D)]
    ddw = [[O2[m][n] / O0 - O1[m] * O1[n] / O0 ** 2 for n in range(D)] for m in range(D)]
    dGi = [[[-sum(Gi[m][a] * G1[a][b][l] * Gi[b][n] for a in range(D) for b in range(D)) for l in range(D)]
            for n in range(D)] for m in range(D)]
    W = [Q(D - 2, 4) * p0 ** 2 * sum(Gi[m][n] * dw[n] for n in range(D)) for m in range(D)]
    divW = Q(D - 2, 4) * sum(2 * p0 * p1[m] * Gi[m][n] * dw[n] + p0 ** 2 * dGi[m][n][m] * dw[n] + p0 ** 2 * Gi[m][n] * ddw[m][n]
                             for m in range(D) for n in range(D))
    trG = [Q(1, 2) * sum(Gi[a][b] * G1[a][b][l] for a in range(D) for b in range(D)) for l in range(D)]
    if keepV:
        rhs += Vsign * (divW + sum(trG[m] * W[m] for m in range(D)))
    return sp.nsimplify(lhs - rhs)


def V2():
    print('== (V2) Weyl identity with total derivative, generic non-diagonal g~, exact at a point ==')
    rng = random.Random(7)
    for D in (3, 4, 5, 6, 7):
        print(f'  D={D}: residuals (3 random jets) = {[weyl_residual(D, rng) for _ in range(3)]}  {stamp()}')
    print(f'  negative control, d_mu V^mu dropped (D=4): residual = {weyl_residual(4, rng, keepV=False)}')
    print(f'  negative control, V -> -V (D=5): residual = {weyl_residual(5, rng, Vsign=-1)}')
    print(f'  negative control, coupling 1/12 at D=5: residual = {weyl_residual(5, rng, coup=Q(1, 12))}')
    print(f'  coupling 1/12 at D=4 (the conformal value there): residual = {weyl_residual(4, rng, coup=Q(1, 12))}')


# ----------------------------------------------------------------------------------------------
# (V3)
# ----------------------------------------------------------------------------------------------
def V3():
    from sympy.polys.matrices import DomainMatrix
    print('== (V3) A (10), A (11), B (14) from the exact metric ==')
    rng = random.Random(11)
    K = sp.QQ.frac_field(k); kk = K.from_sympy(k)
    for D in (4, 5, 7):
        et = [-1] + [1] * (D - 1)
        A = [[0] * D for _ in range(D)]
        for i in range(D):
            for j in range(i, D):
                A[i][j] = A[j][i] = Q(rng.randint(-7, 7), rng.randint(1, 4))
        g = [[K.convert(et[i] if i == j else 0) + kk * K.convert(A[i][j]) for j in range(D)] for i in range(D)]
        dM = DomainMatrix(g, (D, D), K)
        gi = dM.inv().to_list()
        detp = sp.Poly(sp.expand(-K.to_sympy(dM.det())), k)
        p1, p2 = detp.coeff_monomial(k), detp.coeff_monomial(k ** 2)
        sq = [1, p1 / 2, p2 / 2 - p1 ** 2 / 8]
        up = [[et[m] * et[n] * A[m][n] for n in range(D)] for m in range(D)]
        tr = sum(et[m] * A[m][m] for m in range(D))
        hh = sum(up[m][n] * A[m][n] for m in range(D) for n in range(D))
        ok10 = ok14 = True
        for m in range(D):
            for n in range(D):
                t = taylor2(K.to_sympy(gi[m][n]))
                ex = [t[0], t[1] + sq[1] * t[0], t[2] + sq[1] * t[1] + sq[2] * t[0]]
                dl = et[m] if m == n else 0
                hmn2 = sum(up[m][r] * et[r] * up[r][n] for r in range(D))
                pr14 = [dl, Q(1, 2) * dl * tr - up[m][n],
                        Q(1, 8) * dl * tr ** 2 - Q(1, 4) * dl * hh - Q(1, 2) * tr * up[m][n] + hmn2]
                pr10 = [dl, -up[m][n], hmn2]
                ok14 &= all(sp.simplify(ex[i] - pr14[i]) == 0 for i in range(3))
                ok10 &= all(sp.simplify(t[i] - pr10[i]) == 0 for i in range(3))
        ok11 = all(sp.simplify(sq[i] - [1, Q(1, 2) * tr, Q(1, 8) * tr ** 2 - Q(1, 4) * hh][i]) == 0 for i in range(3))
        print(f'  D={D}: g~^(mn) == A (10): {ok10};  sqrt(-g~) == A (11): {ok11};  sqrt(-g~) g~^(mn) == B (14) bracket: {ok14}')


# ----------------------------------------------------------------------------------------------
# (V4)
# ----------------------------------------------------------------------------------------------
def V4():
    print('== (V4) Weyl mode h = sigma eta: exact (sqrt(-g)R)^(1),(2) of g = (1 + kappa sigma) eta ==')
    x = sp.symbols('x0:8')
    rng = random.Random(5)
    for D in (3, 4, 5, 6, 7):
        X = x[:D]
        sig = sum(Q(rng.randint(-5, 5), rng.randint(1, 3)) * X[i] for i in range(D)) + Q(rng.randint(-5, 5), 2)
        for i in range(D):
            for j in range(i, D):
                sig += Q(rng.randint(-5, 5), rng.randint(1, 3)) * X[i] * X[j]
        pt = {X[i]: Q(rng.randint(-3, 3), rng.randint(1, 3)) for i in range(D)}
        et = [-1] + [1] * (D - 1)
        G = [[(et[i] if i == j else 0) * (1 + k * sig) for j in range(D)] for i in range(D)]
        g0 = [[G[i][j].subs(pt) for j in range(D)] for i in range(D)]
        g1 = [[[sp.diff(G[i][j], X[l]).subs(pt) for l in range(D)] for j in range(D)] for i in range(D)]
        g2 = [[[[sp.diff(G[i][j], X[l], X[r]).subs(pt) for r in range(D)] for l in range(D)] for j in range(D)] for i in range(D)]
        s0 = sig.subs(pt)
        gi = [[(sp.Integer(et[i]) / (1 + k * s0)) if i == j else 0 for j in range(D)] for i in range(D)]
        Rt = taylor2(sp.together(ricci_scalar(g0, g1, g2, D, gi)))
        sq = [1, Q(D, 2) * s0, Q(D, 2) * (Q(D, 2) - 1) / 2 * s0 ** 2]        # (1 + k s)^{D/2}
        sR2 = Rt[2] + sq[1] * Rt[1] + sq[2] * Rt[0]
        d2s = sum(et[i] * sp.diff(sig, X[i], X[i]) for i in range(D)).subs(pt)
        ds2 = sum(et[i] * sp.diff(sig, X[i]) ** 2 for i in range(D)).subs(pt)
        pred2 = -Q(1, 2) * (D - 1) * (D - 4) * s0 * d2s - Q(1, 4) * (D - 1) * (D - 6) * ds2
        print(f'  D={D}: (sqrt(-g)R)^(1) == (1-D) d^2 s: {sp.simplify(Rt[1] - (1 - D) * d2s) == 0};  '
              f'(sqrt(-g)R)^(2) == A (15) bracket at h = s eta: {sp.simplify(sR2 - pred2) == 0}')


# ----------------------------------------------------------------------------------------------
# (V5), (V6)
# ----------------------------------------------------------------------------------------------
def V5_V6():
    print('== (V5) tree identity at symbolic D, and the printed curvature term of A (2)/B (1) ==')
    D, H, e = sp.symbols('D H e')
    x1 = sp.Symbol('x1')
    f = sp.Function('f')(e, x1)
    a = -1 / (H * e)
    phi = a ** (1 - D / 2) * f
    tree = -sp.diff(a ** (D - 2) * sp.diff(phi, e), e) + a ** (D - 2) * sp.diff(phi, x1, 2) - D * (D - 2) / 4 * H ** 2 * a ** D * phi
    rhs = a ** (D / 2 - 1) * (-sp.diff(f, e, 2) + sp.diff(f, x1, 2))
    print('  [d(a^(D-2) d) - D(D-2)/4 H^2 a^D](a^(1-D/2) f) == a^(D/2-1) d^2 f:',
          sp.simplify(sp.expand(sp.powsimp(sp.expand((tree - rhs) / a ** (D / 2 - 1)), force=True))) == 0)
    a4 = a.subs(D, 4)
    printed = -sp.diff(a4 ** 2 * sp.diff(f / a4, e), e) + a4 ** 2 * sp.diff(f / a4, x1, 2) - 2 * H ** 2 * f / a4
    res = sp.simplify(printed - a4 * (-sp.diff(f, e, 2) + sp.diff(f, x1, 2)))
    print('  printed -(1/6) R phi (no sqrt(-g)) at D=4 leaves 2H^2(a^3 - 1/a) f:', sp.simplify(res - 2 * H ** 2 * (a4 ** 3 - 1 / a4) * f) == 0)
    print('== (V6) cosmic-time operators, D = 4 (a = e^{Ht}, d_eta = a d_t) ==')
    t, Hh, kk = sp.symbols('t H k', positive=True)
    A_ = sp.exp(Hh * t)
    ut = sp.Function('ut')(t)
    de = lambda F: A_ * sp.diff(F, t)
    resc = sp.simplify(-de(de(ut)) - kk ** 2 * ut + A_ ** 2 * (sp.diff(ut, t, 2) + Hh * sp.diff(ut, t) + kk ** 2 / A_ ** 2 * ut))
    u = ut / A_
    phys = -de(A_ ** 2 * de(u)) - A_ ** 2 * kk ** 2 * u - 2 * Hh ** 2 * A_ ** 4 * u
    phys_op = -A_ ** 4 * (sp.diff(u, t, 2) + 3 * Hh * sp.diff(u, t) + 2 * Hh ** 2 * u + kk ** 2 / A_ ** 2 * u)
    print('  d^2 (u~ e^{ikx}) = -a^2 (d_t^2 + H d_t + k^2/a^2) u~ e^{ikx}:', resc == 0)
    print('  [d(a^2 d) - 2H^2 a^4](u e^{ikx}) = -a^4 (d_t^2 + 3H d_t + 2H^2 + k^2/a^2) u e^{ikx}:', sp.simplify(phys - phys_op) == 0)
    print('  physical operator on u = u~/a equals a x (rescaled operator on u~):', sp.simplify(phys - A_ * (-de(de(ut)) - kk ** 2 * ut)) == 0)


# ----------------------------------------------------------------------------------------------
# (V7)
# ----------------------------------------------------------------------------------------------
def V7():
    print('== (V7) 0-dimensional model: diagram definitions, definition sign, frame map ==')
    g, lam = sp.symbols('g lam')
    K = sp.Matrix([[Q(3), Q(1, 2)], [Q(1, 2), Q(-2)]])
    V = sp.Matrix([[Q(1), Q(2)], [Q(2), Q(-1, 3)]])
    W = sp.Matrix([[Q(2, 5), Q(-1)], [Q(-1), Q(3)]])
    Qh = Q(7, 3)
    f1, f2 = sp.symbols('f1 f2'); F = sp.Matrix([f1, f2])

    def hess_iG1(Km, Vm, Wm):
        Hm = sp.zeros(3, 3)
        Hm[:2, :2] = Km
        c = 2 * g * Vm * F
        Hm[:2, 2] = c; Hm[2, :2] = c.T
        Hm[2, 2] = Qh + 2 * lam * (F.T * Wm * F)[0]
        iG1 = -Q(1, 2) * sp.log((-sp.I * Hm).det())
        return sp.Matrix(2, 2, lambda i, j: sp.simplify(sp.diff(iG1, [f1, f2][i], [f1, f2][j]).subs({f1: 0, f2: 0})))

    hess = hess_iG1(K, V, W)
    Pp, Ph = sp.I * K.inv(), sp.I / Qh
    four = sp.I * 2 * lam * W * Ph                 # < i d^2 S4 / dF dF >_0
    three = (sp.I * 2 * g) ** 2 * Ph * (V * Pp * V)  # < i dS3/dF_i  i dS3/dF_j >_0,  dS3/dF = 2 g h V p
    print('  d^2(i Gamma_1)/dF dF == <i dS3 i dS3>_0 + <i d^2 S4>_0 :', sp.simplify(hess - (four + three)) == sp.zeros(2, 2))
    print('  opposite convention (Gamma = S + 1/2 F M^2 F) would need hess == -(diagrams):', sp.simplify(hess + (four + three)) == sp.zeros(2, 2))
    L = sp.diag(Q(2, 3), Q(5, 4))
    hesst = hess_iG1(L * K * L, L * V * L, L * W * L)   # S~[F~] = S[L F~]
    print('  field-independent rescaling F = L F~:  hess~ == L hess L  (M~ = L M L):', sp.simplify(hesst - L * hess * L) == sp.zeros(2, 2))


if __name__ == '__main__':
    V1(); V2(); V3(); V4(); V5_V6(); V7()
    print(f'total runtime {time.time() - T0:.1f} s')
