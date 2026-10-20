"""check_vertices_EL.py -- T18 check of the vertex variations B (24)-(27).

Purpose
    Independent symbolic check of the functional derivatives of the cubic vertices of Paper B
    (arXiv:1704.05880v3): the conformal vertex B (19) (coupling kappa~ = (D-2) kappa/(8(D-1))) and the kinetic
    vertex B (21) (coupling kappa).  Printed targets: B (24), (25), (26), (27).
Method
    Explicit components in D = 3 and D = 4 (eta = diag(-1,1,..)); phi(x) and the D(D+1)/2 independent components
    h_{mu nu}(x) are generic sympy Functions.  delta S/delta phi is computed with sympy's euler_equations
    (Euler-Lagrange operator dL/dphi - d_mu dL/d(d_mu phi)), independently of the hand derivation.  It is compared
    with the printed right-hand sides, keeping kappa and kappa~ as independent symbols, and with the same
    expressions after kappa~ -> kappa in (26)-(27).
Expected result
    (24), (25): EL == printed.  (26), (27): EL - printed = (kappa~ - kappa) x (structure) != 0;
    EL == printed with kappa~ -> kappa.
Runtime
    About 6 s.
"""
import sympy as sp
from sympy.calculus.euler import euler_equations
from itertools import combinations_with_replacement

kappa, kt = sp.symbols('kappa kappa_t')


def run(Dv):
    X = sp.symbols('x0:%d' % Dv)
    eta = sp.diag(*([-1] + [1] * (Dv - 1)))
    phi = sp.Function('phi')(*X)
    hc = {}
    for m, q in combinations_with_replacement(range(Dv), 2):
        f = sp.Function('h%d%d' % (m, q))(*X)
        hc[(m, q)] = f
        hc[(q, m)] = f
    hdn = lambda m, q: hc[(m, q)]
    hup = lambda m, q: eta[m, m] * eta[q, q] * hc[(m, q)]          # h^{mn}
    htr = sum(eta[m, m] * hc[(m, m)] for m in range(Dv))           # h = eta^{mn} h_{mn}
    d = lambda f, m: sp.diff(f, X[m])
    box = lambda f: sum(eta[m, m] * d(d(f, m), m) for m in range(Dv))
    ddh = sum(d(d(hup(m, q), m), q) for m in range(Dv) for q in range(Dv))     # d_mu d_nu h^{mu nu}
    dphi = [d(phi, m) for m in range(Dv)]
    # vertex Lagrangians: B (19) with coupling kt, B (21) with coupling kappa
    L3a = -kt * phi**2 * (-box(htr))
    L3b = -kt * phi**2 * ddh
    LK3c = -sp.Rational(1, 2) * kappa * sum(dphi[m] * dphi[q] * (-hup(m, q)) for m in range(Dv) for q in range(Dv))
    LK3d = -sp.Rational(1, 2) * kappa * sum(dphi[m] * dphi[q] * (sp.Rational(1, 2) * eta[m, q] * htr)
                                           for m in range(Dv) for q in range(Dv))
    EL = lambda L: sp.expand(euler_equations(L, [phi], list(X))[0].lhs)
    # printed right-hand sides (24)-(27) (coupling kt everywhere, as printed)
    P24 = -kt * (-2 * phi * box(htr))
    P25 = -kt * (2 * phi * ddh)
    P26 = -kt * sum(d(dphi_up_q, m) for m, dphi_up_q in
                    [(m, sum(dphi[q] * hup(m, q) for q in range(Dv))) for m in range(Dv)])
    P27 = kt / 2 * sum(d(eta[m, m] * dphi[m] * htr, m) for m in range(Dv))
    res = {}
    for name, L, P in (('24', L3a, P24), ('25', L3b, P25), ('26', LK3c, P26), ('27', LK3d, P27)):
        e = EL(L)
        diff_printed = sp.expand(e - P)
        diff_corr = sp.expand(e - P.subs(kt, kappa))
        fac = sp.factor(diff_printed)
        res[name] = (diff_printed == 0, diff_corr == 0, fac)
    return res


if __name__ == '__main__':
    print('== T18: functional derivatives of the cubic vertices, Euler-Lagrange operator (sympy) ==')
    print('   couplings kept independent: kappa (kinetic vertex B (21)), kappa_t (conformal vertex B (19))')
    for Dv in (3, 4):
        res = run(Dv)
        print('D = %d' % Dv)
        for name in ('24', '25'):
            ok_p, ok_c, fac = res[name]
            print('  B (%s): EL == printed (coupling kappa~): %s' % (name, ok_p))
        for name in ('26', '27'):
            ok_p, ok_c, fac = res[name]
            vanish_if_equal = sp.expand(fac.subs(kt, kappa)) == 0      # linear in the couplings -> prop. to (kappa - kappa_t)
            print('  B (%s): EL == printed (coupling kappa~): %-5s | EL - printed vanishes for kappa_t = kappa '
                  '(i.e. is prop. to kappa - kappa_t): %-5s | EL == printed with kappa~ -> kappa: %s'
                  % (name, ok_p, vanish_if_equal, ok_c))
    print('Conclusion: (24), (25) agree as printed; (26), (27) agree only with the kinetic coupling kappa of (21).')
