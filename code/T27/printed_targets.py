"""
printed_targets.py -- T27: the printed TARGETS of T27 (Paper B arXiv:1704.05880v3), stored only for the
comparison step.  Nothing in derived.py uses this file.

  (165) p. 27: -iM^2_reg = i kappa^2 a^2 (d1 Box^2 + ... + d5 H d0 Box/a) delta^D + Table VI
               + (8(D-1)/(D-2))^2 Table X + i kappa^2 (4pi)^-2 a^2 (ln(aa') terms of (152)) delta^4 + O(D-4)
  (166)-(170) p. 28: total d_i, two printed forms each (prefactor H^(D-4)/(4pi)^(D/2) stripped)
  (171)-(172) p. 28: c_i = -d_i + Dc_i (i=1,3,4),  c2 = -d2 + (D-2) d1 + Dc2
  (173) p. 28: d5 = 2(D-2) d1
  (174) p. 29: -iM^2_ren = i kappa^2 a^2 (Dc1 Box^2 + Dc2 H^2 Box + Dc3 H^4 + Dc4 H^2 Lap/a^2
               + 4 Dc1 H d0 Box/a) delta^4 + [ln(aa') line of (152)] + Table VI + (8(D-1)/(D-2))^2 Table X + O(D-4)
Run: python3 printed_targets.py  (< 1 s)
"""
import sympy as sp
from common import D, G, R, P, gE
from printed_inputs import c2, c3, N4

TABLE_X_FACTOR_165 = (8 * (D - 1) / (D - 2))**2          # (165) p. 27 and (174) p. 29

r1T = -(D - 2) / (8 * (D - 1)**2)
r2T = (D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144) / (32 * (D - 2) * (D - 1)**3)
r3T = -(100*D**7 - 853*D**6 + 2230*D**5 + 1040*D**4 - 17136*D**3 + 35824*D**2 - 31648*D + 10496) \
      / (64 * (D - 2) * (D - 1)**2)
r4T = (-9*D**8 + 143*D**7 - 1040*D**6 + 4408*D**5 - 11464*D**4 + 19056*D**3 - 19776*D**2 + 11648*D - 2944) \
      / (128 * (D - 2) * (D - 1)**2)
r5T = -(D - 2)**2 / (4 * (D - 1)**2)
DT_RATIONAL_BRACKET = {1: r1T, 2: r2T, 3: r3T, 4: r4T, 5: r5T}
DT_FIRST = {
    1: G * r1T,                                                    # (166)
    2: G * r2T + R * (-2 + c2 * P),                                # (167)
    3: G * r3T + R * (-sp.Rational(9, 2) + c3 * P),                # (168)
    4: G * r4T + R * (sp.Rational(5, 2) - c2 * P),                 # (169)
    5: G * r5T,                                                    # (170)
}
DT_SECOND = {
    1: -(D - 2)**2 / (16 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 72,
    2: (D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144) / (64 * (D - 4) * (D - 3) * (D - 1)**3)
       - 4 + sp.Rational(823, 72) * gE,
    3: -(100*D**7 - 853*D**6 + 2230*D**5 + 1040*D**4 - 17136*D**3 + 35824*D**2 - 31648*D + 10496)
       / (128 * (D - 4) * (D - 3) * (D - 1)**2) - 9 + sp.Rational(1159, 36) * gE,
    4: (-9*D**8 + 143*D**7 - 1040*D**6 + 4408*D**5 - 11464*D**4 + 19056*D**3 - 19776*D**2 + 11648*D - 2944)
       / (256 * (D - 4) * (D - 3) * (D - 1)**2) + 5 - sp.Rational(2285, 108) * gE,
    5: -(D - 2)**3 / (8 * (D - 4) * (D - 3) * (D - 1)**2) + gE / 18,
}
Dc1, Dc2, Dc3, Dc4 = sp.symbols('Dc1 Dc2 Dc3 Dc4')
d1, d2, d3, d4, d5 = sp.symbols('d1 d2 d3 d4 d5')
CT_CHOICE_171_172 = {'c1': -d1 + Dc1, 'c2': -d2 + (D - 2) * d1 + Dc2, 'c3': -d3 + Dc3, 'c4': -d4 + Dc4}
REL_173 = sp.Eq(d5, 2 * (D - 2) * d1)
# (174): coefficients of E1..E5 at D=4 in units i kappa^2 (E6 absent)
LOCAL_174 = {'E1_a2Box2': Dc1, 'E2_H2a2Box': Dc2, 'E3_H4a2': Dc3, 'E4_H2Lap': Dc4, 'E5_Had0Box': 4 * Dc1,
             'E6_H3ad0': 0}
LN_174 = {'E2_H2a2Box': sp.Rational(11, 4), 'E6_H3ad0': sp.Rational(11, 2), 'E3_H4a2': -6,
          'E4_H2Lap': -sp.Rational(3, 2)}

if __name__ == '__main__':
    print('Table X factor in (165)/(174):', TABLE_X_FACTOR_165, ' at D=4:', TABLE_X_FACTOR_165.subs(D, 4))
    for i in range(1, 6):
        print('d%d total printed first:' % i, DT_FIRST[i])
