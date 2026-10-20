"""
check_07_vertex_couplings.py  --  T28: why the cross weight is w = kappa*kt/kt^2 = 8(D-1)/(D-2)

Purpose
    The cubic vertices of the rescaled matter Lagrangian C (6), (8), with g~ = eta + kappa h:
        kinetic:   -1/2 sqrt(-g) g^{mu nu} d_mu phi d_nu phi  ->  -1/2 kappa d phi d phi (1/2 eta^{mu nu} h - h^{mu nu})
        conformal: -(D-2)/(8(D-1)) phi^2 sqrt(-g) R           ->  -kt phi^2 (h^{mu nu}_{,mu nu} - d^2 h),
                   kt = (D-2) kappa/(8(D-1))   (A (19), B (19)).
    Hence the kinetic-conformal (cross) diagram is proportional to kappa*kt, the conformal-conformal one to kt^2,
    the kinetic-kinetic one to kappa^2.  B (26)-(27) wrote kt for the kinetic vertex, so B's cross results are
    proportional to kt^2 and must be multiplied by kappa/kt = 8(D-1)/(D-2).

Method
    Exact SymPy, first order in kappa, for an explicit symmetric polynomial h_{mu nu}(x) (fixed integer
    coefficients) in D = 3 and D = 4:  sqrt(-g), g^{mu nu} (Neumann series), Christoffel symbols and Ricci scalar
    from their definitions (MTW sign conventions).  The convention is fixed by checking R = D(D-1)H^2 for the
    de Sitter metric a^2 eta, a = -1/(H eta).

Expected result
    O(kappa) of sqrt(-g) g^{mu nu} = 1/2 h eta^{mu nu} - h^{mu nu};  O(kappa) of sqrt(-g) R = h^{mu nu}_{,mu nu} - d^2 h;
    R(de Sitter) = D(D-1) H^2.
Runtime  ~ 75 s.
"""
import random
import sympy as sp

random.seed(28)
k, H = sp.symbols('kappa H')


def ricci_scalar(g, X, order=None):
    n = len(X)
    ginv = g.inv() if order is None else order
    Gam = [[[sum(ginv[r, s] * (sp.diff(g[s, m], X[nn]) + sp.diff(g[s, nn], X[m]) - sp.diff(g[m, nn], X[s]))
                 for s in range(n)) / 2 for nn in range(n)] for m in range(n)] for r in range(n)]
    Ric = sp.zeros(n, n)
    for m in range(n):
        for nn in range(n):
            e = 0
            for r in range(n):
                e += sp.diff(Gam[r][m][nn], X[r]) - sp.diff(Gam[r][m][r], X[nn])
                for l_ in range(n):
                    e += Gam[r][r][l_] * Gam[l_][m][nn] - Gam[r][nn][l_] * Gam[l_][m][r]
            Ric[m, nn] = e
    return sum(ginv[m, nn] * Ric[m, nn] for m in range(n) for nn in range(n))


def d_dk0(expr):
    """first-order coefficient in kappa (exact: derivative at kappa = 0)."""
    return sp.expand(sp.diff(expr, k).subs(k, 0))


def ricci_first_order(h, X, eta):
    """O(kappa) coefficient of R for g = eta + kappa h, from the definitions:
    Gamma = 1/2 g^{-1}(dg + dg - dg) is O(kappa) because d eta = 0, so Gamma*Gamma = O(kappa^2) and
    R_1 = eta^{mu nu} (d_r Gamma1^r_{mu nu} - d_nu Gamma1^r_{mu r})."""
    n = len(X)
    G1 = [[[sum(eta[r, s] * (sp.diff(h[s, m], X[nn]) + sp.diff(h[s, nn], X[m]) - sp.diff(h[m, nn], X[s]))
                for s in range(n)) / 2 for nn in range(n)] for m in range(n)] for r in range(n)]
    R1 = 0
    for m in range(n):
        for nn in range(n):
            if eta[m, nn] == 0:
                continue
            R1 += eta[m, nn] * sum(sp.diff(G1[r][m][nn], X[r]) - sp.diff(G1[r][m][r], X[nn]) for r in range(n))
    return sp.expand(R1)


for Dd in (3, 4):
    X = sp.symbols('x0:%d' % Dd)
    eta = sp.diag(*([-1] + [1] * (Dd - 1)))
    # de Sitter check of the curvature convention (full nonlinear Ricci scalar)
    t = X[0]
    a = -1 / (H * t)
    RdS = sp.simplify(ricci_scalar(a**2 * eta, X))
    print('D = %d: R(a^2 eta) = %s   (expected D(D-1)H^2 = %s)' % (Dd, RdS, Dd * (Dd - 1) * H**2))
    # explicit polynomial perturbation
    h = sp.zeros(Dd, Dd)
    for m in range(Dd):
        for nn in range(m, Dd):
            poly = sum(random.randint(-3, 3) * X[p] * X[q] for p in range(Dd) for q in range(p, Dd)) \
                + sum(random.randint(-3, 3) * X[p] for p in range(Dd))
            h[m, nn] = h[nn, m] = poly
    g = eta + k * h
    hup = eta * h * eta
    htr = sum(eta[m, m] * h[m, m] for m in range(Dd))
    # exactness of the O(kappa) inverse: g * (eta - kappa eta h eta) = 1 + O(kappa^2)
    ginv1 = eta - k * eta * h * eta
    chk = sp.expand(g * ginv1 - sp.eye(Dd))
    print('   g (eta - kappa eta h eta) - 1 has no O(kappa^0, kappa^1) part:',
          all(sp.expand(chk[m, nn]).coeff(k, 0) == 0 and sp.expand(chk[m, nn]).coeff(k, 1) == 0
              for m in range(Dd) for nn in range(Dd)))
    detg = g.det()
    sq0 = sp.sqrt(-detg.subs(k, 0))
    sq1 = sp.expand(-d_dk0(detg) / (2 * sq0))           # O(kappa) of sqrt(-det g)
    ok1 = True
    for m in range(Dd):
        for nn in range(Dd):
            lhs = sp.expand(sq1 * eta[m, nn] + sq0 * (-hup[m, nn]))   # O(kappa) of sqrt(-g) g^{mu nu}
            rhs = sp.Rational(1, 2) * htr * eta[m, nn] - hup[m, nn]
            ok1 &= sp.simplify(lhs - rhs) == 0
    print('   O(kappa) of sqrt(-g) g^{mu nu} == 1/2 h eta^{mu nu} - h^{mu nu} :', ok1)
    lhs = ricci_first_order(h, X, eta)               # sqrt(-g) R at O(kappa) = R_1 since R_0 = 0
    rhs = sum(sp.diff(hup[m, nn], X[m], X[nn]) for m in range(Dd) for nn in range(Dd)) \
        - sum(eta[m, m] * sp.diff(htr, X[m], 2) for m in range(Dd))
    print('   O(kappa) of sqrt(-g) R == h^{mu nu}_{,mu nu} - d^2 h :', sp.simplify(lhs - rhs) == 0)

Dsym = sp.Symbol('D')
kt_over_k = (Dsym - 2) / (8 * (Dsym - 1))
print('Couplings: kinetic cubic vertex ~ kappa; conformal cubic vertex ~ (D-2)/(8(D-1)) kappa = kt.')
print('Cross diagram ~ kappa*kt = ktt^2 = %s kappa^2;  B computed kt^2 = %s kappa^2;  ratio kappa/kt = %s (D=4: %s)' % (
    sp.factor(kt_over_k), sp.factor(kt_over_k**2), sp.factor(1 / kt_over_k), (1 / kt_over_k).subs(Dsym, 4)))
