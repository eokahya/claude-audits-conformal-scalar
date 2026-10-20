"""
printed_targets.py -- T25: the PRINTED targets, used only for the comparison AFTER the derivation.

Source: Paper B, arXiv:1704.05880v3; read from 400-600 dpi page renders.
  (158) p. 24;  Tables VII, VIII, IX p. 25;  (159) p. 26;  (160)-(164) p. 27.

Units: table entries are coefficients of  i kappa~^2 H^(D-4) Gamma(D/2) / ((4 pi)^(D/2) (D-4)(D-3))
(Table headers, p. 25).  The d_i of (160)-(164) are written as
    d_i = H^(D-4)/(4pi)^(D/2) { Gamma(D/2)/((D-4)(D-3)) [ BRACKET_i ] }
        = H^(D-4)/(4pi)^(D/2) { POLE_i(D)/(D-4) + GAMMA_i * gamma_E + O(D-4) } .

Run:  python3 printed_targets.py   (< 1 s)
"""
import sympy as sp

D = sp.symbols('D')

# (158), local part, p. 24:  -(i H^(D-4)/(4pi)^(D/2)) Gamma(D/2-1)/((D-4)(D-3)) { ... } delta^D
# braces as printed (note "H^4 a" in the second term).  Stored as coefficients of the structures,
# with the printed "H^4 a" recorded under its own key.  Second line of (158) (read at 400 dpi):
#   - (aa')^(D/2+1) Box 3H^4/(2 pi^4) (1/y)   -- no H^2 although beta1 = (aa')^(D/2+1) H^2 Box (the last line has it).
EQ158_PREFACTOR = "-(i H^(D-4)/(4pi)^(D/2)) Gamma(D/2-1)/((D-4)(D-3))"
EQ158_BRACES = {'H2a2Box': 16*(D - 1), 'H4a (printed)': 4*D*(D - 2)*(D - 1), 'H3a_d0': 16*(D - 2)*(D - 1)}
EQ158_INPUT_TOTAL = {'(1/y)^(D-2)': -(D - 1)/2, '1/y (units H^4/pi^4)': sp.Rational(-3, 2)}   # first line of (158)
# map from the column names of this file to the structure names S1..S9 of t25lib/T10
KEYMAP = {'a2Box2': 'S1', 'H2a2Box': 'S2', 'H4a2': 'S3', 'H2Lap': 'S4', 'Ha_d0Box': 'S5', 'H3a_d0': 'S6',
          'H4a (printed)': 'S3'}

# Table VII, coefficient of H^4 a^2 delta
TABLE_VII = {
    'beta1': -8*D*(D - 1),
    'beta2': -(D**5 - 6*D**4 + 2*D**3 + 16*D**2 + 8*D)/(2*(D - 2)),
    'gamma1': -(D**4 + 6*D**3 - 58*D**2 - 173*D + 344),
    'gamma2': (D**5 - 4*D**4 + 10*D**3 - 254*D**2 + 764*D - 616)/(2*(D - 2)),
    'gamma3': (D**5 + 24*D**4 - 253*D**3 + 752*D**2 - 852*D + 324)/(D - 2),
}
TABLE_VII_TOTAL = (20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704)/(D - 2)

# Table VIII, coefficients of a^2 Box^2 delta and H^2 a^2 Box delta
TABLE_VIII_A2BOX2 = {'beta2': -8/(D - 2)}
TABLE_VIII_A2BOX2_TOTAL = -8/(D - 2)
TABLE_VIII_H2A2BOX = {
    'beta1': -32/(D - 2),
    'beta2': -(2*D**3 - 6*D**2 - 36*D + 96)/(D - 2),
    'gamma1': -4*(D**2 + 3*D + 1)/(D - 2),
    'gamma2': 2*(D**2 + 4*D + 2)/(D - 2),
    'gamma3': 4*(D**2 + 4*D - 10)/(D - 2),
}
TABLE_VIII_H2A2BOX_TOTAL = (2*D**3 - 8*D**2 - 48*D + 168)/(D - 2)

# Table IX, coefficients of H^2 Lap delta and H a d0 Box delta
TABLE_IX_H2LAP = {
    'beta2': -(8*D*(D - 2) + 32)/(D - 2),
    'eps1': -4*(D - 6),
    'eps2': -2*D*(D - 8)/(D - 1),
    'eps3': -4*(D**3 - 3*D**2 + 22*D - 16)/((D - 3)*(D - 1)),
}
TABLE_IX_H2LAP_TOTAL = -(D - 2)*(9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184)/(2*(D - 3)*(D - 1))
TABLE_IX_HAD0BOX = {'beta2': sp.Integer(-16)}
TABLE_IX_HAD0BOX_TOTAL = sp.Integer(-16)

PRINTED_ENTRIES = {
    'H4a2': TABLE_VII, 'a2Box2': TABLE_VIII_A2BOX2, 'H2a2Box': TABLE_VIII_H2A2BOX,
    'H2Lap': TABLE_IX_H2LAP, 'Ha_d0Box': TABLE_IX_HAD0BOX,
}
PRINTED_TOTALS = {
    'H4a2': TABLE_VII_TOTAL, 'a2Box2': TABLE_VIII_A2BOX2_TOTAL, 'H2a2Box': TABLE_VIII_H2A2BOX_TOTAL,
    'H2Lap': TABLE_IX_H2LAP_TOTAL, 'Ha_d0Box': TABLE_IX_HAD0BOX_TOTAL,
}

# (159), p. 26: -i M^2_regcross = i kappa^2 a^2 ( d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 Lap/a^2
#                                             + d5 H d0 Box / a ) delta^D + Table X + O(D-4)
# "The multiplier ((D-2)/(8(D-1)))^2 is inserted in the coefficients d_i."
EQ159_STRUCTURES = ['a2Box2', 'H2a2Box', 'H4a2', 'H2Lap', 'Ha_d0Box']   # no H^3 a d0 term

# (160)-(164), p. 27
D_BRACKET = {
    1: -(D - 2)/(2**3*(D - 1)**2),
    2: (D - 2)*(D**3 - 4*D**2 - 24*D + 84)/(2**5*(D - 1)**2),
    3: (D - 2)*(20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704)/(2**6*(D - 1)**2),
    4: -(D - 2)**3*(9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184)/(2**7*(D - 1)**2),
    5: -(D - 2)**2/(2**2*(D - 1)**2),
}
D_POLE_NUMERATOR = {   # the second printed form: POLE_i(D)/(D-4) with POLE_i as below
    1: -(D - 2)**2/(2**4*(D - 3)*(D - 1)**2),
    2: (D - 2)**2*(D**3 - 4*D**2 - 24*D + 84)/(2**6*(D - 3)*(D - 1)**2),
    3: (D - 2)**2*(20*D**4 - 187*D**3 + 696*D**2 - 1180*D + 704)/(2**7*(D - 3)*(D - 1)**2),
    4: -(D - 2)**4*(9*D**4 - 71*D**3 + 256*D**2 - 400*D + 184)/(2**8*(D - 3)*(D - 1)**2),
    5: -(D - 2)**3/(2**3*(D - 3)*(D - 1)**2),
}
D_GAMMA = {1: sp.Rational(1, 72), 2: sp.Rational(1, 24), 3: -sp.Rational(17, 9),
           4: sp.Rational(55, 108), 5: sp.Rational(1, 18)}
D_STRUCT = {1: 'a2Box2', 2: 'H2a2Box', 3: 'H4a2', 4: 'H2Lap', 5: 'Ha_d0Box'}

if __name__ == '__main__':
    print("Printed targets of T25 (comparison only)")
    for col, ent in PRINTED_ENTRIES.items():
        print(col)
        for X, v in ent.items():
            print("   %-7s %s" % (X, v))
        print("   Total  ", PRINTED_TOTALS[col])
    for i in range(1, 6):
        print("d%d bracket %s ; pole numerator %s ; gamma coefficient %s" % (i, D_BRACKET[i], D_POLE_NUMERATOR[i], D_GAMMA[i]))
