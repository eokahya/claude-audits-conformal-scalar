"""printed_targets.py -- the printed T23 targets (Paper B, arXiv:1704.05880v3), used ONLY for comparison.

Purpose
    The printed values that T23 re-derives: the local part of (151) (p. 21), Tables III-V (pp. 21-22),
    the finite ln(aa') line of (152) (p. 23) and both printed forms of (153)-(157) (p. 24).
    Read from page images at 200-300 dpi.  None of these values is used in derived.py.

Units: Tables III-V entries multiply i kappa^2 H^{D-4} Gamma(D/2)/((4pi)^{D/2}(D-4)(D-3)) (header).
Expected output: expected_output/printed_targets.txt (listing).  Runtime < 1 s.
"""
import sympy as sp
from printed_inputs import D, CA

g = sp.EulerGamma
Pc = sp.pi*sp.cot(sp.pi*D/2)

# (151), local part, p. 21:  i H^{D-4}/(4pi)^{D/2} Gamma(D/2)/((D-4)(D-3)) { ... } delta^D
EQ151_LOCAL = {
    'B2': -D/(D**2 - 3*D + 2),      # printed as "-D/(D^2-3D+2) H^2 a^2 Box^2" (extra H^2: typo)
    'HB': D*(D - 4)/(2*(D - 1)),
    'dB': -2*D/(D - 1),
    'L': D/(D - 1),
    'H3d': -D*(D - 2)/(D - 1),
    'H4': sp.Integer(1),
}
EQ151_B2_HAS_EXTRA_H2 = True

# Tables III-V, pp. 21-22 (rows as printed; no gamma3, no eps3, no zeta rows)
TABLES = {
    'H4': {'alpha': -D**3*(D - 2)/(16*(D - 1)),
           'beta2': (D**6 - 9*D**5 + 16*D**4 + 36*D**3 - 72*D**2 + 16*D + 32)/(16*(D**2 - 3*D + 2)),
           'gamma1': (15*D**5 - 104*D**4 + 284*D**3 - 320*D**2 - 32*D + 160)/(16*(D - 1)),
           'gamma2': (-4*D**4 + 22*D**3 - 11*D**2 - 90*D + 108)/4},
    'B2': {'alpha': -D/(D**2 - 3*D + 2), 'beta2': D/(D**2 - 3*D + 2)},
    'HB': {'alpha': D*(D - 4)/(2*(D - 1)),
           'beta2': (D**5 - 6*D**4 + 5*D**3 + 34*D**2 - 12*D + 8)/(4*(D - 2)*(D - 1)**2),
           'gamma1': (D**3 + 4*D - 8)/(4*(D - 2)*(D - 1)),
           'gamma2': sp.Integer(-1)},
    'L':  {'alpha': D/(D - 1), 'beta2': D*(D**2 - 2*D + 4)/(D**2 - 3*D + 2),
           'delta': D*(D**2 - 2*D - 4)/(4*(D**2 - 3*D + 2)), 'eps1': -4*(D**2 - 7*D + 4)/(4*(D - 1)),
           'eps2': -D/(D - 1)},
    'dB': {'alpha': -2*D/(D - 1), 'beta2': 2*D/(D - 1)},
    'LB': {'delta': -D/(D**2 - 3*D + 2), 'eps1': D/(D**2 - 3*D + 2)},
    'Ld': {'delta': D**2/(D**2 - 3*D + 2), 'eps1': -D**2/(D**2 - 3*D + 2)},
}
TABLE_TOTALS = {
    'H4': (-15*D**6 + 130*D**5 - 406*D**4 + 434*D**3 + 372*D**2 - 1112*D + 608)/(8*(D**2 - 3*D + 2)),
    'B2': sp.Integer(0),
    'HB': (D**5 - 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24)/(4*(D - 2)*(D - 1)**2),
    'L': -D*(D**3 - 14*D**2 + 28*D - 20)/(4*(D**2 - 3*D + 2)),
    'dB': sp.Integer(0), 'LB': sp.Integer(0), 'Ld': sp.Integer(0),
}
TABLE_OF = {'H4': 'III', 'B2': 'IV', 'HB': 'IV', 'L': 'V', 'dB': 'V', 'LB': 'V', 'Ld': 'V'}

# (152), p. 23: + i kappa^2 1/(4pi)^2 a^2 (11/4 ln H^2 Box + 11/2 ln H^3 d0/a - 6 ln H^4 - 3/2 ln H^2 Lap/a^2) delta^4
EQ152_LOG = {'HB': sp.Rational(11, 4), 'H3d': sp.Rational(11, 2), 'H4': sp.Integer(-6), 'L': -sp.Rational(3, 2)}
EQ152_LOG_PREFACTOR = 1/(4*sp.pi)**2       # multiplies i kappa^2
EQ152_HAS_H3d_DIVERGENT_TERM = False      # the d_i basis of (152) has no H^3 a d0 structure

# (153)-(157), p. 24.  First forms: d = H^{D-4}/(4pi)^{D/2} { Gamma(D/2)/((D-4)(D-3)) B + Gamma(D-1)/Gamma(D/2)[a + c Pc] }
D_FIRST = {
    'B2': (sp.Integer(0), sp.Integer(0), sp.Integer(0)),
    'HB': ((D**5 + 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24)/(4*(D - 2)*(D - 1)**3), sp.Integer(-2),
           D*(D - 5)/4 - CA),
    'H4': ((-15*D**6 + 130*D**5 - 406*D**4 + 434*D**3 + 372*D**2 - 1112*D + 608)/(8*(D - 2)*(D - 1)),
           -sp.Rational(9, 2), (D - 2)*(3*D - 8)*CA/4),
    'L':  (-D*(D**3 - 14*D**2 + 28*D - 20)/(4*(D - 2)*(D - 1)), sp.Rational(5, 2), -(D*(D - 5)/4 - CA)),
    'dB': (sp.Integer(0), sp.Integer(0), sp.Integer(0)),
}
# second forms: the curly bracket
D_SECOND = {
    'B2': sp.Integer(0),
    'HB': (4*D**8 - 64*D**7 + 396*D**6 - 1239*D**5 + 2111*D**4 - 1886*D**3 + 742*D**2 + 44*D - 72)
          / (8*(D - 4)*(D - 3)*(D - 1)**3) - 4 + sp.Rational(205, 18)*g,
    'H4': (9*D**6 - 150*D**5 + 914*D**4 - 2774*D**3 + 4596*D**2 - 3960*D - 1376)/(16*(D - 4)*(D - 3)*(D - 1))
          - 9 + sp.Rational(98, 3)*g,
    'L':  (-4*D**6 + 56*D**5 - 281*D**4 + 638*D**3 - 608*D**2 + 108*D + 96)/(8*(D - 4)*(D - 3)*(D - 1))
          + 5 - sp.Rational(65, 3)*g,
    'dB': sp.Integer(0),
}
D_GAMMA_PRINTED = {'HB': sp.Rational(205, 18), 'H4': sp.Rational(98, 3), 'L': -sp.Rational(65, 3)}

def first_form(k):
    B, a, c = D_FIRST[k]
    return sp.gamma(D/2)/((D - 4)*(D - 3))*B + sp.gamma(D - 1)/sp.gamma(D/2)*(a + c*Pc)

if __name__ == '__main__':
    print('(151) local part (units U):', EQ151_LOCAL, ' [B2 printed with an extra H^2]')
    for k, rows in TABLES.items():
        print(f'Table {TABLE_OF[k]:3s} column {k:4s}:', rows, ' Total:', TABLE_TOTALS[k])
    print('(152) ln(aa\') coefficients:', EQ152_LOG, ' prefactor i kappa^2 x', EQ152_LOG_PREFACTOR)
    for k in D_FIRST:
        print(f'{k}: first form (B, a, c) =', D_FIRST[k])
        print(f'{"":4s}second form =', D_SECOND[k])
