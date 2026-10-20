"""check_01_background_invariants.py -- A (92): the four-derivative invariants reduced on de Sitter.

Purpose
    Independent checks of the statement that, on the de Sitter background g^ = a^2 eta (Paper A (4),(31)),
    every invariant quadratic in varphi of mass dimension four (times kappa^2) reduces, up to total
    derivatives, to a combination of the three structures
        sqrt(-g) (Box varphi)^2,   H^2 sqrt(-g) g^{mu nu} d varphi d varphi,   H^4 sqrt(-g) varphi^2,
    including the invariants that are NOT removed by a shift symmetry for the CC scalar:
    varphi^2 R_{mu nu rho sigma} R^{mu nu rho sigma}, varphi^2 Box R (missing from A (92)) and the
    invariants carrying the bare parameter Lambda = (D-1)H^2.

Equations checked
    Paper A (31) R^ = D(D-1)H^2 and the text before (93) R^_{mu nu} = (D-1)H^2 g^_{mu nu} (inputs, re-derived
    from the metric); the background values of R^2, R_{mu nu}R^{mu nu}, R_{mu nu rho sigma}R^{mu nu rho sigma},
    the Weyl tensor (= 0) and Box R (= 0); the commutator identity
        varphi_{;mu nu} varphi^{;mu nu} = (Box varphi)^2 - R_{mu nu} varphi^{;mu} varphi^{;nu} + total derivative;
    and the reduction of each candidate density (Euler-Lagrange operators compared).

Method
    Explicit metric diag(-a^2, a^2, ...) with a = -1/(H eta) in D = 3, 4, 5 (curvature) and D = 4, 5
    (Euler-Lagrange operators, field depending on all D coordinates).  Equality of Euler-Lagrange
    operators = equality of the densities up to total derivatives.

Expected result
    All lines print True.  Runtime: about 3 s.
"""
import sympy as sp
from sympy.calculus.euler import euler_equations
import time

T0 = time.time()
H = sp.Symbol('H', positive=True)
eta = sp.Symbol('eta', negative=True)


def background(Dv):
    xs = sp.symbols('x1:%d' % Dv, real=True)
    X = (eta,) + xs
    a = -1/(H*eta)
    g = sp.diag(*([-a**2] + [a**2]*(Dv - 1)))
    gi = g.inv()
    n = Dv
    Gam = [[[sp.simplify(sum(gi[l, m]*(sp.diff(g[m, i], X[j]) + sp.diff(g[m, j], X[i]) - sp.diff(g[i, j], X[m]))
                              for m in range(n))/2) for j in range(n)] for i in range(n)] for l in range(n)]
    # Riemann R^r_{s m v} = d_m Gam^r_{v s} - d_v Gam^r_{m s} + Gam^r_{m l} Gam^l_{v s} - Gam^r_{v l} Gam^l_{m s}
    Riem = [[[[sp.simplify(sp.diff(Gam[r][v][s], X[m]) - sp.diff(Gam[r][m][s], X[v])
                           + sum(Gam[r][m][l]*Gam[l][v][s] - Gam[r][v][l]*Gam[l][m][s] for l in range(n)))
               for v in range(n)] for m in range(n)] for s in range(n)] for r in range(n)]
    Ric = sp.Matrix(n, n, lambda s, v: sp.simplify(sum(Riem[r][s][r][v] for r in range(n))))
    Rs = sp.simplify(sum(gi[s, v]*Ric[s, v] for s in range(n) for v in range(n)))
    return X, a, g, gi, Gam, Riem, Ric, Rs


print('== background curvature from g^ = a^2 eta (Paper A (4),(31)) ==')
for Dv in (3, 4, 5):
    X, a, g, gi, Gam, Riem, Ric, Rs = background(Dv)
    n = Dv
    ok_R = sp.simplify(Rs - Dv*(Dv - 1)*H**2) == 0
    ok_Ric = all(sp.simplify(Ric[i, j] - (Dv - 1)*H**2*g[i, j]) == 0 for i in range(n) for j in range(n))
    # lower all indices of Riemann: R_{r s m v} = g_{r p} R^p_{s m v}
    Rl = [[[[sum(g[r, p]*Riem[p][s][m][v] for p in range(n)) for v in range(n)] for m in range(n)] for s in range(n)] for r in range(n)]
    # since g is diagonal, raising = multiplying by gi diagonal entries
    Riem2 = sp.simplify(sum(Rl[r][s][m][v]**2*gi[r, r]*gi[s, s]*gi[m, m]*gi[v, v]
                            for r in range(n) for s in range(n) for m in range(n) for v in range(n)))
    Ric2 = sp.simplify(sum(Ric[i, j]**2*gi[i, i]*gi[j, j] for i in range(n) for j in range(n)))
    maxsym = all(sp.simplify(Rl[r][s][m][v] - H**2*(g[r, m]*g[s, v] - g[r, v]*g[s, m])) == 0
                 for r in range(n) for s in range(n) for m in range(n) for v in range(n))
    weyl2 = sp.simplify(Riem2 - 4/sp.Integer(Dv - 2)*Ric2 + 2/sp.Integer((Dv - 1)*(Dv - 2))*Rs**2) if Dv > 2 else None
    boxR = sp.simplify(sp.diff(a**(Dv - 2)*(-1)*sp.diff(Rs, eta), eta)/a**Dv)
    print('  D=%d: R = D(D-1)H^2: %s | R_mn = (D-1)H^2 g_mn: %s | R_mnrs = H^2(g g - g g): %s'
          % (Dv, ok_R, ok_Ric, maxsym))
    print('        R^2 = %s, R_mn R^mn = %s [D(D-1)^2 H^4: %s], Riem^2 = %s [2D(D-1)H^4: %s], Weyl^2 = %s, Box R = %s'
          % (sp.factor(Rs**2), Ric2, sp.simplify(Ric2 - Dv*(Dv - 1)**2*H**4) == 0, Riem2,
             sp.simplify(Riem2 - 2*Dv*(Dv - 1)*H**4) == 0, weyl2, boxR))

print('\n== Euler-Lagrange equality of candidate densities on the background (D = 4, 5) ==')


def EL(L, F, X):
    L = sp.expand(L)
    if L == 0 or not L.has(F):
        return sp.Integer(0)
    eq = euler_equations(L, [F], X)
    return sp.expand(eq[0].lhs) if eq else sp.Integer(0)


for Dv in (4, 5):
    X, a, g, gi, Gam, Riem, Ric, Rs = background(Dv)
    n = Dv
    ph = sp.Function('varphi')(*X)
    sq = a**Dv                                               # sqrt(-g^)
    dph = [sp.diff(ph, x) for x in X]
    hess = sp.Matrix(n, n, lambda m, v: sp.diff(ph, X[m], X[v]) - sum(Gam[l][m][v]*dph[l] for l in range(n)))
    boxph = sp.expand(sum(gi[m, v]*hess[m, v] for m in range(n) for v in range(n)))
    box_printed = -sp.diff(ph, eta, 2)/a**2 - (Dv - 2)*H/a*sp.diff(ph, eta) + sum(sp.diff(ph, x, 2) for x in X[1:])/a**2
    gradsq = sum(gi[m, m]*dph[m]**2 for m in range(n))      # g^{mn} d phi d phi (diagonal metric)
    Lam = (Dv - 1)*H**2
    # the three background structures
    Q1 = sq*boxph**2
    Q2 = H**2*sq*gradsq
    Q3 = H**4*sq*ph**2
    E1, E2, E3 = EL(Q1, ph, X), EL(Q2, ph, X), EL(Q3, ph, X)
    print('  D=%d: covariant Box from the Christoffels = printed Box (A (62)): %s'
          % (Dv, sp.simplify(boxph - box_printed) == 0))

    def same(L, target):
        return sp.simplify(EL(L, ph, X) - target) == 0

    hess2 = sp.expand(sum(hess[m, v]*hess[r, s]*gi[m, r]*gi[v, s] for m in range(n) for v in range(n)
                          for r in range(n) for s in range(n)))
    Ricdd = sp.expand(sum(Ric[m, v]*gi[m, r]*gi[v, s]*dph[r]*dph[s] for m in range(n) for v in range(n)
                          for r in range(n) for s in range(n)))
    box2ph = sp.expand(sum(gi[m, v]*(sp.diff(sp.diff(boxph, X[v]), X[m]) - sum(Gam[l][m][v]*sp.diff(boxph, X[l]) for l in range(n)))
                           for m in range(n) for v in range(n)))
    Rddph = sp.expand(sum(Ric[m, v]*gi[m, r]*gi[v, s]*hess[r, s] for m in range(n) for v in range(n)
                          for r in range(n) for s in range(n)))
    Rl = [[[[sum(g[r, p]*Riem[p][s][m][v] for p in range(n)) for v in range(n)] for m in range(n)] for s in range(n)] for r in range(n)]
    Riem2 = sp.simplify(sum(Rl[r][s][m][v]**2*gi[r, r]*gi[s, s]*gi[m, m]*gi[v, v]
                            for r in range(n) for s in range(n) for m in range(n) for v in range(n)))
    Ric2 = sp.simplify(sum(Ric[i, j]**2*gi[i, i]*gi[j, j] for i in range(n) for j in range(n)))
    cands = [
        ('phi_;mn phi^;mn  ~ (Box phi)^2 - (D-1)H^2 dphi.dphi', sq*hess2, E1 - (Dv - 1)*E2),
        ('phi Box^2 phi    ~ (Box phi)^2', sq*ph*box2ph, E1),
        ('R dphi.dphi      = D(D-1) H^2 dphi.dphi', sq*Rs*gradsq, Dv*(Dv - 1)*E2),
        ('R^mn dphi dphi   = (D-1) H^2 dphi.dphi', sq*Ricdd, (Dv - 1)*E2),
        ('R phi Box phi    ~ -D(D-1) H^2 dphi.dphi', sq*Rs*ph*boxph, -Dv*(Dv - 1)*E2),
        ('R^mn phi phi_;mn ~ -(D-1) H^2 dphi.dphi', sq*ph*Rddph, -(Dv - 1)*E2),
        ('phi dphi.dR      = 0', sq*ph*sum(gi[m, m]*dph[m]*sp.diff(Rs, X[m]) for m in range(n)), 0),
        ('phi^2 Box R      = 0 (not in A (92))', sq*ph**2*sp.diff(a**(Dv - 2)*(-1)*sp.diff(Rs, eta), eta)/a**Dv, 0),
        ('phi^2 R^2        = D^2(D-1)^2 H^4 phi^2', sq*ph**2*Rs**2, Dv**2*(Dv - 1)**2*E3),
        ('phi^2 R_mn R^mn  = D(D-1)^2 H^4 phi^2', sq*ph**2*Ric2, Dv*(Dv - 1)**2*E3),
        ('phi^2 Riem^2     = 2D(D-1) H^4 phi^2 (not in A (92))', sq*ph**2*Riem2, 2*Dv*(Dv - 1)*E3),
        ('phi^2 Lambda R   = D(D-1)^2 H^4 phi^2', sq*ph**2*Lam*Rs, Dv*(Dv - 1)**2*E3),
        ('phi^2 Lambda^2   = (D-1)^2 H^4 phi^2', sq*ph**2*Lam**2, (Dv - 1)**2*E3),
        ('Lambda dphi.dphi = (D-1) H^2 dphi.dphi', sq*Lam*gradsq, (Dv - 1)*E2),
    ]
    for name, L, target in cands:
        print('    D=%d  %-52s %s' % (Dv, name, same(L, target)))
    # independence of the three structures (Euler-Lagrange operators)
    c = sp.symbols('q1:4')
    comb = sp.expand(c[0]*E1 + c[1]*E2 + c[2]*E3)
    ders = sorted(comb.atoms(sp.Derivative) | {ph}, key=str)
    Qs = sp.symbols('Q0:%d' % len(ders))
    e = sp.expand(comb.xreplace(dict(zip(ders, Qs)))*eta**12)
    eqs = []
    for cf in sp.Poly(e, *Qs).coeffs():
        eqs += sp.Poly(sp.expand(cf), eta).coeffs()
    sol = sp.solve(eqs, c, dict=True)
    print('    D=%d  the three background structures are independent: %s' % (Dv, sol == [{ci: 0 for ci in c}] or sol == []))
print('runtime %.1f s' % (time.time() - T0))
