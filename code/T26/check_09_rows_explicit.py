"""check_09_rows_explicit.py -- T26 (sequential pass): explicit-coordinate pointwise test of the corrected Table X rows,
independent of canon.py, of the y-ODE form of Box and of the localization identities.

Each row 'astructure * H^hp * Box^nBox Lap^nLap [g(x)]' is evaluated at a spacelike point pair by exact truncated bivariate
Taylor series in (eta, r) (jets.py, copied from T24): Lap = d_r^2 + (2/r) d_r, Box = H^2 eta^2 (-d_eta^2 + Lap) + 2 H^2 eta
d_eta (Paper B (55) at D = 4).  The sum of the rows must equal the direct kernel of (104) at the point,
        K = H^4 (aa')^3 Phi_pp(y),   Phi_pp = -1536 (y + 4)/y^4     (units N^2 per kappa kappa~; check_06),
for the corrected tables (R2, R3, canonical), and must differ for the printed B Table X and for R2 without the dropped
logarithm.  Exact rational arithmetic with the formal symbol LY = ln(y0/4); values printed with 25 digits.
Numerical at sample points (two spacelike pairs, H = 7/10 and 13/10).  Runtime: about 1 min.
"""
import time
import sympy as sp
import derived as DV
import printed_inputs as PI
import printed_targets as PT
from jets import Point, as_ydict

t0 = time.time()
PREF = {'p3': 'aa3', 'p2s': 'aa2s', 'p2': 'aa2', 'p1s': 'aa1s', 'p1': 'aa1'}
lnaa = sp.Symbol('lnaa')


def rows_value(pt, rows):
    tot = 0
    for (astr, nb, nl), coef in rows.items():
        if sp.sympify(coef) == 0:
            continue
        hp = 4 - 2*nb - 2*nl
        g = pt.op(pt.of_y(as_ydict(coef, PI.x, lnaa)), nb, nl)
        tot += pt.prefactor(PREF[astr])*pt.H**hp*g.value()
    return sp.expand(tot)


tables = {'R2 (corrected, primary)': DV.assemble(DV.corrected_inputs_dict('R2'))['rows'],
          'R3 (corrected)': DV.assemble(DV.corrected_inputs_dict('R3'))['rows'],
          'canonical (corrected)': DV.canonical_rows(),
          'R2 without the dropped f_zeta log': DV.assemble(DV.corrected_inputs_dict('R2', dropped_logs=False))['rows'],
          'printed B Table X': PT.TABLE_X}
for (eta0, etap, r0, H) in (('-13/10', '-9/10', '1', '7/10'), ('-7/10', '-8/5', '3/2', '13/10')):
    pt = Point(eta0, etap, r0, H, N=8)
    p = pt.a*pt.ap
    K = pt.H**4*p**3*(-1536*(pt.y0 + 4)/pt.y0**4)
    print('point eta = %s, eta\' = %s, r = %s, H = %s: y = %s, direct kernel K = %s' % (eta0, etap, r0, H, pt.y0,
                                                                                  sp.N(K, 25)))
    for name, rows in tables.items():
        val = rows_value(pt, rows)
        res = sp.expand(val - K)
        num = pt.numeric(res, 30)
        print('   %-36s sum of rows - K = %-34s exact zero: %s' % (name, sp.N(num, 12), sp.simplify(res) == 0))
