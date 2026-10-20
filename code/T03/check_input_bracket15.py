"""check_input_bracket15.py -- T03 input sanity check: is the quartic bracket of (15) the exact
O(kappa^2) part of sqrt(-g~) R~ ?

Purpose
    T03 takes the printed bracket of Paper A (arXiv:1409.7753v2), Eq. (15), as input.  The
    4-point vertex multiplies it by phi~^2, so it must be the exact local expansion of
    sqrt(-g~) R~ (no integration by parts is allowed).  This script tests that pointwise.
    (The full audit of (10)-(15) belongs to task T01; this is only a sanity check that
    decides whether T03 needs a corrected variant of its input.)

Method
    SymPy, exact rationals.  g_{mu nu} = eta_{mu nu} + eps h_{mu nu}(x) with random
    quadratic polynomials h (random symmetric A, B, C:  h = A + B x + C x x / 2), so that
    h, dh, ddh at x = 0 are independent random numbers.  R is computed exactly from the
    metric (Christoffels, Ricci with R_{mn} = d_l G^l_{mn} - d_n G^l_{ml} + G G - G G,
    R = g^{mn} R_{mn}; exact inverse metric and determinant), expanded to O(eps^2), and
    compared at x = 0 with the linear term and the ten-term bracket of (15).  A least-
    squares fit of the eps^2 coefficient on the ten structures (rank 10) is also done for
    sqrt(-g) R and for R alone.  D = 3, 4, 5.

Expected result
    All instances agree; the fitted coefficients of sqrt(-g) R are exactly the printed ones
    [-2, 1, 1, 3/4, 1, -1, -1/2, -1/4, -1/2, 1/2]; for R alone the last two are 0.  So the
    bracket of (15) is correct as the expansion of sqrt(-g~) R~ (as used in (15)), while
    the same bracket printed in (12) under the label R~ is in fact sqrt(-g~) R~.
    See expected_output/check_input_bracket15.txt.

Runtime
    about 2.5 min (D = 5 dominates).
"""
import itertools
import random
import sympy as sp

eps = sp.Symbol('eps')
R_ = sp.Rational
COEF15 = [R_(-2), R_(1), R_(1), R_(3, 4), R_(1), R_(-1), R_(-1, 2), R_(-1, 4), R_(-1, 2), R_(1, 2)]


def instance(Dv, seed):
    random.seed(seed)
    Rg = range(Dv)
    rnd = lambda: R_(random.randint(-5, 5), random.randint(1, 3))
    A = [[0] * Dv for _ in Rg]
    B, C = {}, {}
    for m in Rg:
        for nn in Rg:
            if nn < m:
                continue
            A[m][nn] = A[nn][m] = rnd()
            for a in Rg:
                B[(m, nn, a)] = B[(nn, m, a)] = rnd()
                for b in Rg:
                    if b < a:
                        continue
                    v = rnd()
                    for p, q in ((m, nn), (nn, m)):
                        C[(p, q, a, b)] = C[(p, q, b, a)] = v
    eta = sp.diag(*([-1] + [1] * (Dv - 1)))
    g = sp.Matrix(Dv, Dv, lambda m, nn: eta[m, nn] + eps * A[m][nn])
    dg = lambda a, m, nn: eps * B[(m, nn, a)]
    ddg = lambda a, b, m, nn: eps * C[(m, nn, a, b)]
    tr = lambda e: sp.expand(sp.series(sp.expand(e), eps, 0, 3).removeO()) if e != 0 else 0
    gi = g.inv().applyfunc(lambda e: sp.series(e, eps, 0, 3).removeO())
    Gl = {(r, m, nn): R_(1, 2) * (dg(m, r, nn) + dg(nn, r, m) - dg(r, m, nn)) for r in Rg for m in Rg for nn in Rg}
    dGl = {(s, r, m, nn): R_(1, 2) * (ddg(s, m, r, nn) + ddg(s, nn, r, m) - ddg(s, r, m, nn))
           for s in Rg for r in Rg for m in Rg for nn in Rg}
    dgi = {(s, l, r): tr(-sum(gi[l, a] * dg(s, a, b) * gi[b, r] for a in Rg for b in Rg)) for s in Rg for l in Rg for r in Rg}
    Gm = {(l, m, nn): tr(sum(gi[l, r] * Gl[(r, m, nn)] for r in Rg)) for l in Rg for m in Rg for nn in Rg}
    dG = {(s, l, m, nn): tr(sum(dgi[(s, l, r)] * Gl[(r, m, nn)] + gi[l, r] * dGl[(s, r, m, nn)] for r in Rg))
          for s in Rg for l in Rg for m in Rg for nn in Rg}
    Ric = {(m, nn): tr(sum(dG[(l, l, m, nn)] - dG[(nn, l, m, l)] for l in Rg)
                       + sum(Gm[(l, l, kk)] * Gm[(kk, m, nn)] - Gm[(l, nn, kk)] * Gm[(kk, m, l)] for l in Rg for kk in Rg))
           for m in Rg for nn in Rg}
    Rs = tr(sum(gi[m, nn] * Ric[(m, nn)] for m in Rg for nn in Rg))
    sqR = tr(sp.series(sp.sqrt(-g.det()), eps, 0, 3).removeO() * Rs)
    # the ten structures of (15) at x = 0 (h -> A, dh -> B, ddh -> C), indices raised with eta
    e = [eta[i, i] for i in Rg]
    hu = lambda m, nn: e[m] * e[nn] * A[m][nn]
    trh = sum(e[a] * A[a][a] for a in Rg)
    dtr = lambda a: sum(e[p] * B[(p, p, a)] for p in Rg)
    ddtr = lambda a, b: sum(e[p] * C[(p, p, a, b)] for p in Rg)
    P2 = list(itertools.product(Rg, Rg))
    P3 = list(itertools.product(Rg, Rg, Rg))
    t = [sum(hu(m, nn) * e[l] * C[(l, nn, m, l)] for m, nn, l in P3),                   # h^{mn} h_{ln,m}^{,l}
         sum(hu(m, nn) * e[l] * C[(m, nn, l, l)] for m, nn, l in P3),                   # h^{mn} h_{mn,l}^{,l}
         sum(hu(m, nn) * ddtr(m, nn) for m, nn in P2),                                  # h^{mn} h_{,mn}
         sum(e[m] * e[nn] * e[l] * B[(m, nn, l)]**2 for m, nn, l in P3),                # h^{mn}_{,l} h_{mn}^{,l}
         sum(e[m] * e[nn] * B[(m, nn, m)] * dtr(nn) for m, nn in P2),                   # h^{mn}_{,m} h_{,n}
         sum(e[m] * e[nn] * B[(m, nn, m)] * e[l] * B[(l, nn, l)] for m, nn, l in P3),   # h^{mn}_{,m} h_{ln}^{,l}
         sum(e[m] * e[nn] * B[(m, nn, l)] * e[l] * B[(l, nn, m)] for m, nn, l in P3),   # h^{mn}_{,l} h^l_{n,m}
         sum(e[m] * dtr(m)**2 for m in Rg),                                            # h_{,m} h^{,m}
         sum(trh * e[m] * ddtr(m, m) for m in Rg),                                     # h h^{,m}_m
         sum(trh * e[m] * e[nn] * C[(m, nn, m, nn)] for m, nn in P2)]                  # h h^{mn}_{,mn}
    lin = sum(e[m] * e[nn] * C[(m, nn, m, nn)] for m, nn in P2) - sum(e[m] * ddtr(m, m) for m in Rg)
    return sqR, Rs, t, lin


if __name__ == '__main__':
    for Dv, nseed in ((3, 12), (4, 12), (5, 11)):
        rows, r_sq, r_R, ok = [], [], [], True
        for seed in range(nseed):
            sqR, Rs, t, lin = instance(Dv, 1000 * Dv + seed)
            br = sum(c * x for c, x in zip(COEF15, t))
            ok = ok and sp.simplify(sqR.coeff(eps, 1) - lin) == 0 and sp.simplify(sqR.coeff(eps, 2) - br) == 0
            rows.append(t)
            r_sq.append(sqR.coeff(eps, 2))
            r_R.append(Rs.coeff(eps, 2))
        M = sp.Matrix(rows)
        print(f"D={Dv}: {nseed} random instances; linear term and bracket of (15) == sqrt(-g)R at O(eps), O(eps^2): {ok};  rank {M.rank()}")
        if M.rank() == 10:
            print(f"      fit sqrt(-g) R : {list(M.solve_least_squares(sp.Matrix(r_sq)))}")
            print(f"      fit R alone    : {list(M.solve_least_squares(sp.Matrix(r_R)))}")
    print("printed (15) bracket   :", COEF15)
