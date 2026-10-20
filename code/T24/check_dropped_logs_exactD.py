"""check_dropped_logs_exactD.py -- T24 (sequential pass): the y^0 logarithms of the kinetic coefficient functions are
the D -> 4 limit of the EXACT-D functions (not an artefact of a D = 4 integration convention).

Method.  t17_engine.py / t17_corrected_rows.py are verbatim copies of code/T17/engine.py and corrected_rows.py
(only the import line of the latter is renamed).  They build the T16 derived rows on the full propagator series
(46)-(48), (32) in exact D, as sums c_{m,j} y^{j + m D/2} with coefficients in QQ(D, P), P = pi cot(pi D/2), and the
dimensional-regularization antiderivative I[y^p] = y^{p+1}/(p+1) (no constants).  For every operator X the
y^0 slot  a4(D) y^{4-D} + b2(D) (G1/g) y^{2-D/2}  (units U = H^{2D-4} pi^-D Gamma(D/2-1)^2 -> H^4/pi^4) is expanded
at D = 4 + eps exactly as T17 expands the 1/y slot: pole, finite constant and coefficient of ln y.
Also the 1/y slot is recomputed (must reproduce T17's (c, l)) and the y^1 slot is listed.
Expected: no poles; ln y coefficient of the y^0 slot = 3/128 (delta), -1/32 (zeta), 0 otherwise, i.e. 6 and -8 in
units N^2 = H^4/(4pi)^4, as found at D = 4 by rows_D4.py.  Runtime: about 1 minute.
"""
import sympy as sp
import t17_engine as E
import t17_corrected_rows as CR

eps = sp.Symbol('eps')
Ly = sp.Symbol('Ly')            # ln y
D, P = E.D, E.P
G1_over_g = sp.gamma(D + 1)/sp.gamma(D/2 + 1)/(sp.gamma(D/2 - 1)*4**(D/2))


def slot_limit(a, b, ja, jb):
    """a y^{ja-D} + b (G1/g) y^{jb-D/2} at D = 4 + eps: returns (pole, constant, ln y coefficient) of y^{ja-4}."""
    ae, be = E.to_expr(a), E.to_expr(b)
    Pser = 2/eps - sp.pi**2*eps/6
    ratio = sp.series(G1_over_g.subs(D, 4 + eps), eps, 0, 3).removeO()
    expr = (ae.subs({P: Pser, D: 4 + eps})*sp.exp(-eps*Ly)
            + be.subs({P: Pser, D: 4 + eps})*ratio*sp.exp(-eps*Ly/2))
    s = sp.expand(sp.series(expr, eps, 0, 1).removeO())
    pole = sp.simplify(s.coeff(eps, -1))
    fin0 = sp.simplify(s.coeff(eps, 0))
    return pole, sp.nsimplify(sp.simplify(fin0.subs(Ly, 0))), sp.simplify(fin0.coeff(Ly, 1))


if __name__ == '__main__':
    fs = CR.derived_f()
    print("D -> 4 limit of the exact-D slots of the corrected coefficient functions (units H^4/pi^4)")
    print(f"{'X':7s} | {'1/y slot: pole, const, ln y':40s} | {'y^0 slot: pole, const, ln y':40s} | y^1 slot: pole, ln y")
    found = {}
    for op in CR.OPS:
        f = fs[op]
        s1 = slot_limit(f.coeff(-2, 3), f.coeff(-1, 1), 3, 1)
        s0 = slot_limit(f.coeff(-2, 4), f.coeff(-1, 2), 4, 2)
        s2 = slot_limit(f.coeff(-2, 5), f.coeff(-1, 3), 5, 3)
        found[op] = s0[2]
        print(f"{op:7s} | {str(s1):40s} | {str(s0):40s} | ({s2[0]}, {s2[2]})")
    ok = (found['delta'] == sp.Rational(3, 128) and found['zeta'] == sp.Rational(-1, 32)
          and all(v == 0 for k, v in found.items() if k not in ('delta', 'zeta')))
    print("\ny^0 ln y coefficients:", found)
    print("in units N^2 (x256):", {k: 256*v for k, v in found.items() if v != 0})
    print("AGREES WITH rows_D4.py (delta 6 ln y, zeta -8 ln y in units N^2):", ok)
