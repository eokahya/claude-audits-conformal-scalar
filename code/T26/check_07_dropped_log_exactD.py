"""check_07_dropped_log_exactD.py -- T26 (sequential pass): exact-D confirmation of the dropped logarithm (T26-2) and of the
corrected inputs.

  (A) The corrected Totals used by T26 (corrected_inputs.RAW_R2, RAW_R3) equal the Totals that the T22 engine (copied here as
      t22_*.py) computes from the corrected rows R2 (and their canonical-minimal form R3), coefficient by coefficient, exact in D
      (cDp1, cD, cDm1, cDm2, a3, b1, h0, and the D = 4 1/y slot c4).
  (B) For every operator of R2, the D = 4 limit of the exact-D coefficient function at the orders y^-1, y^0, y^1, y^2: each order
      collects  a y^(k+4-D) [U] + b y^(k+2-D/2) [U G1/g] + c y^k [U (G1/g)^2]  (k = -1, 0, 1, 2), expanded at D = 4 + eps with
      pi cot(pi D/2) = 2/eps - pi^2 eps/6.  The only ln y term is f_zeta > -(1/24) (H^4/pi^4) ln y at order y^0 (the closed-form
      value of rows_D4.py); poles occur only in analytic (polynomial) terms.
  (C) The same for R1 (the paper's decomposition, minimally completed, T22): y^0 logarithms occur there too (zeta, eps1), so the
      Totals format of Tables XXI-XXXI drops non-analytic y^0 terms in the paper's own representation as well.
Units: U = H^(2D-4) pi^-D Gamma(D/2-1)^2 -> H^4/pi^4 (= 256 N^2).  Expected: (A) all True; (B) only zeta has ln y (-1/24);
(C) zeta 3/16 and eps1 nonzero.  Runtime: about 1.5 min (run alone).
"""
import time
import sympy as sp
import t22_corrected_rows as cr
from t22_engine import to_expr, D as DE, P as PE
import t22_printed_inputs as pi_
import corrected_inputs as CI

t0 = time.time()
eps, Ly = sp.Symbol('epsilon'), sp.Symbol('L')
G1g = sp.gamma(DE + 1)/(sp.gamma(DE/2 + 1)*sp.gamma(DE/2 - 1)*4**(DE/2))
Pser = 2/eps - sp.pi**2*eps/6
ratio = sp.series(G1g.subs(DE, 4 + eps), eps, 0, 3).removeO()


def d4slot(f, k):
    """(pole, ln y coefficient, constant) at D = 4 of the y^k order of f (units H^4/pi^4)."""
    a, b, c = to_expr(f.coeff(-2, k + 4)), to_expr(f.coeff(-1, k + 2)), to_expr(f.coeff(0, k))
    expr = (a.subs({PE: Pser, DE: 4 + eps})*sp.exp(-eps*Ly) + b.subs({PE: Pser, DE: 4 + eps})*ratio*sp.exp(-eps*Ly/2)
            + c.subs({PE: Pser, DE: 4 + eps})*ratio**2)
    s = sp.expand(sp.series(expr, eps, 0, 1).removeO())
    return tuple(_clean(e) for e in (s.coeff(eps, -1), s.coeff(eps, 0).coeff(Ly, 1), s.coeff(eps, 0).subs(Ly, 0)))


def _clean(e):
    e = sp.expand(sp.simplify(e))
    return e if e.has(sp.log, sp.pi, sp.EulerGamma) else sp.nsimplify(e)


def coeffs_of(f):
    return {'cDp1': to_expr(f.coeff(-2, -1)), 'cD': to_expr(f.coeff(-2, 0)), 'cDm1': to_expr(f.coeff(-2, 1)),
            'cDm2': to_expr(f.coeff(-2, 2)), 'a3': to_expr(f.coeff(-2, 3)), 'b1': to_expr(f.coeff(-1, 1)),
            'h0': to_expr(f.coeff(-1, 0))}


print('== (A) corrected Totals: corrected_inputs.py versus the T22 engine on the corrected rows ==')
Dd = CI.D
for rep, raw in (('R2', CI.RAW_R2), ('R3', CI.RAW_R3)):
    tots = cr.totals(rep)
    ok = True
    for X in pi_.OPERATORS:
        eng = coeffs_of(tots[X])
        for k, val in eng.items():
            mine = raw[X][k].subs(Dd, DE)
            if sp.simplify(sp.sympify(val) - mine) != 0:
                ok = False
                print('   mismatch', rep, X, k, val, mine)
        pole, lg, c4 = d4slot(tots[X], -1)
        if pole != 0 or lg != raw[X]['l4'] or sp.simplify(c4 - raw[X]['c4']) != 0:
            ok = False
            print('   1/y slot mismatch', rep, X, pole, lg, c4)
    print('  %s transcription exact in D (all eleven operators, all slots): %s' % (rep, ok))

for rep in ('R2', 'R1'):
    print('\n== (%s) D = 4 limits of the exact-D coefficient functions, representation %s (units H^4/pi^4) =='
          % ('B' if rep == 'R2' else 'C', rep))
    tots = cr.totals(rep)
    logs = {}
    for X in pi_.OPERATORS:
        line = []
        for k in (-1, 0, 1, 2):
            pole, lg, c = d4slot(tots[X], k)
            line.append('y^%d: pole %s, ln y %s' % (k, pole, lg))
            if lg != 0 and k >= 0:
                logs[(X, k)] = lg
        print('  %-7s %s' % (X, ' | '.join(line)))
    print('  non-analytic terms beyond the Totals format (order >= y^0):', logs)
    if rep == 'R2':
        print('  only f_zeta > -(1/24) ln y (equal to rows_D4.py / corrected_inputs.DROPPED_LOGS_R2):',
              logs == {('zeta', 0): CI.DROPPED_LOGS_R2['zeta']})
