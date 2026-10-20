"""printed_inputs.py -- T26: every printed input used to derive Table X of Paper B, as sympy objects with source.

Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3 (margin stamp 6 Aug 2017, title page dated
24 Sep 2018).  Every item below was read from 400 dpi renders of the PDF pages (page numbers are PDF pages).

Contents
  PREF                 H^(2D-4) pi^(-D) Gamma(D/2-1)^2, the common factor of the Totals.
  TOTALS[X]            the printed "Total for f_X(y)" of Tables XXI-XXXI, written as
                         f_X = PREF*[c0 (1/y)^D + c1 (1/y)^(D-1) + c2 (1/y)^(D-2)] + (H^4/pi^4)*[e/y + t ln(y)/y],
                       with c0, c1, c2 exact in D and e, t the D = 4 numbers (no printed Total has c0 or t).
  OPERATORS_D4[X]      the eleven external operators (90)-(100) at D = 4, split into a-structures with (95), (99):
                       list of (astructure, nBox, nLap, weight); the operator is
                       astructure * Box^nBox * Lap^nLap * H^(4 - 2 nBox - 2 nLap).
  OPERATORS_LITERAL[X] the same operators unsplit, (prefactor as a function of a, a', D; nBox; nLap; H power),
                       for the explicit-coordinate test.
  NONLOCAL_PRINTED[k]  the printed nonlocal parts of (145) (k = 2), (146) (k = 1), (147) (k = 0) for general D:
                       (1/y)^(D-k) -> sum_j (Box/H^2)^j [lamc_j(D) * L + omc_j(D) * W] + O(D-4),
                       L = (4/y) ln(y/4) = ln(x)/x, W = 4/y = 1/x, x = y/4.
  TABLE_II             printed Table II (coefficients of kappa~^2 H^4/(4pi)^4), keyed like the Table X rows.
  EQ112                printed (112), used ONLY to test the internal consistency of the input Table II
                       (check_05_diagnosis.py); it is not an input of the derived Table X.
  ASTRUCT              a-structure symbols and their explicit forms.

Run `python3 printed_inputs.py` to print everything (expected_output/printed_inputs.txt).  Runtime < 1 s.
"""
import sympy as sp

R = sp.Rational
D, H = sp.symbols('D H', positive=True)
x, y = sp.symbols('x y', positive=True)
a, ap = sp.symbols('a ap', positive=True)          # a = a(eta), ap = a(eta')

PREF = H**(2*D - 4) * sp.pi**(-D) * sp.gamma(D/2 - 1)**2

# ------------------------------------------------------------------------------------------------ Totals
# Each entry: c0, c1, c2 = exact-D coefficients of PREF*(1/y)^(D-k); e, t = D=4 coefficients of
# (H^4/pi^4)/y and (H^4/pi^4) ln(y)/y.  'src' = table and PDF page of Paper B.
TOTALS = {
    'alpha':  dict(c0=0, c1=0, c2=0, e=0, t=0,
                   src='Table XXI, p. 37: Total = 0'),
    'beta1':  dict(c0=0, c1=0, c2=-(D - 1)/2, e=R(-3, 2), t=0,
                   src='Table XXII, p. 37: -(D-1) PREF (1/y)^(D-2)/2 - 3H^4/(2 pi^4) (1/y)'),
    'beta2':  dict(c0=0, c1=-(D - 2)**2/8, c2=-(D/2 - 1)*(D/2)*(D - 1)/16, e=0, t=0,
                   src='Table XXIII, p. 37: -(D-2)^2 PREF (1/y)^(D-1)/8 - (D/2-1)(D/2)(D-1) PREF (1/y)^(D-2)/16 + 0 (1/y)'),
    'gamma1': dict(c0=0, c1=-(D**2 + 3*D + 1)*(D/2 - 1)**2/2,
                   c2=-(D - 2)*(D**4 + 5*D**3 - 57*D**2 - 162*D + 348)/64, e=R(3, 32), t=0,
                   src='Table XXIV, p. 38: -(D^2+3D+1)(D/2-1)^2 PREF (1/y)^(D-1)/2 '
                       '- (D-2)(D^4+5D^3-57D^2-162D+348) PREF (1/y)^(D-2)/64 + 3H^4/(32 pi^4) (1/y)'),
    'gamma2': dict(c0=0, c1=(D**2 + 6*D - 2)*(D/2 - 1)**2/8,
                   c2=(D - 2)*(D**4 - 3*D**3 + 4*D**2 - 212*D - 304)/256, e=0, t=0,
                   src='Table XXV, p. 39: (D^2+6D-2)(D/2-1)^2 PREF (1/y)^(D-1)/8 '
                       '+ (D-2)(D^4-3D^3+4D^2-212D-304) PREF (1/y)^(D-2)/256'),
    'gamma3': dict(c0=0, c1=(D**2 + 4*D - 10)*(D/2 - 1)**2/8,
                   c2=(D - 2)*(D**4 + 25*D**3 - 204*D**2 + 372*D - 192)/256, e=0, t=0,
                   src='Table XXVI, p. 40: (D^2+4D-10)(D/2-1)^2 PREF (1/y)^(D-1)/8 '
                       '+ (D-2)(D^4+25D^3-204D^2+372D-192) PREF (1/y)^(D-2)/256'),
    'delta':  dict(c0=0, c1=0, c2=0, e=R(-1, 16), t=0,
                   src='Table XXVII, p. 41: -H^4/(16 pi^4) (1/y)'),
    'eps1':   dict(c0=0, c1=0, c2=-(D - 2)*(D - 6)/16, e=0, t=0,
                   src='Table XXVIII, p. 42: -(D-2)(D-6) PREF (1/y)^(D-2)/16'),
    'eps2':   dict(c0=0, c1=0, c2=-D*(D - 8)*(D - 2)/(64*(D - 1)), e=R(3, 4), t=0,
                   src='Table XXIX, p. 43: -D(D-8)(D-2) PREF (1/y)^(D-2)/(64(D-1)) + 3H^4/(4 pi^4) (1/y)'),
    'eps3':   dict(c0=0, c1=0, c2=-(D - 2)*(D**3 - 3*D**2 + 22*D - 16)/(64*(D - 3)*(D - 1)), e=R(9, 8), t=0,
                   src='Table XXX, p. 43: -(D-2)(D^3-3D^2+22D-16) PREF (1/y)^(D-2)/(64(D-3)(D-1)) + 9H^4/(8 pi^4) (1/y)'),
    'zeta':   dict(c0=0, c1=0, c2=0, e=R(-1, 16), t=0,
                   src='Table XXXI, p. 44: -H^4/(16 pi^4) (1/y)'),
}
ORDER_X = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']

# ------------------------------------------------------------------------------------------------ operators
ASTRUCT = {'p3': (a*ap)**3, 'p2s': (a*ap)**2*(a**2 + ap**2), 'p2': (a*ap)**2,
           'p1s': (a*ap)*(a**2 + ap**2), 'p1': a*ap}
ASTRUCT_TEXT = {'p3': "(aa')^3", 'p2s': "(aa')^2(a^2+a'^2)", 'p2': "(aa')^2", 'p1s': "(aa')(a^2+a'^2)", 'p1': "(aa')"}

# (90)-(100), p. 12, at D = 4; gamma3 = 2 gamma1 + gamma2 (95), eps3 = 2 eps1 + eps2 (99).
OPERATORS_D4 = {
    'alpha':  [('p3', 2, 0, 1)],                        # (90)  (aa')^{D/2+1} Box^2
    'beta1':  [('p3', 1, 0, 1)],                        # (91)  (aa')^{D/2+1} H^2 Box
    'beta2':  [('p2s', 1, 0, 1)],                       # (92)  (aa')^{D/2}(a^2+a'^2) H^2 Box
    'gamma1': [('p3', 0, 0, 1)],                        # (93)  (aa')^{D/2+1} H^4
    'gamma2': [('p2s', 0, 0, 1)],                       # (94)  (aa')^{D/2}(a^2+a'^2) H^4
    'gamma3': [('p3', 0, 0, 2), ('p2s', 0, 0, 1)],      # (95)  (aa')^{D/2}(a+a')^2 H^4 = 2 gamma1 + gamma2
    'delta':  [('p1s', 1, 1, 1)],                       # (96)  (aa')^{D/2-1}(a^2+a'^2) Lap Box
    'eps1':   [('p2', 0, 1, 1)],                        # (97)  (aa')^{D/2} H^2 Lap
    'eps2':   [('p1s', 0, 1, 1)],                       # (98)  (aa')^{D/2-1}(a^2+a'^2) H^2 Lap
    'eps3':   [('p2', 0, 1, 2), ('p1s', 0, 1, 1)],      # (99)  (aa')^{D/2-1}(a+a')^2 H^2 Lap = 2 eps1 + eps2
    'zeta':   [('p1', 0, 2, 1)],                        # (100) (aa')^{D/2-1} Lap^2
}
# Literal operators (90)-(100) for general D: (prefactor(a, ap, D), nBox, nLap, power of H).
OPERATORS_LITERAL = {
    'alpha':  ((a*ap)**(D/2 + 1), 2, 0, 0),
    'beta1':  ((a*ap)**(D/2 + 1), 1, 0, 2),
    'beta2':  ((a*ap)**(D/2)*(a**2 + ap**2), 1, 0, 2),
    'gamma1': ((a*ap)**(D/2 + 1), 0, 0, 4),
    'gamma2': ((a*ap)**(D/2)*(a**2 + ap**2), 0, 0, 4),
    'gamma3': ((a*ap)**(D/2)*(a + ap)**2, 0, 0, 4),
    'delta':  ((a*ap)**(D/2 - 1)*(a**2 + ap**2), 1, 1, 0),
    'eps1':   ((a*ap)**(D/2), 0, 1, 2),
    'eps2':   ((a*ap)**(D/2 - 1)*(a**2 + ap**2), 0, 1, 2),
    'eps3':   ((a*ap)**(D/2 - 1)*(a + ap)**2, 0, 1, 2),
    'zeta':   ((a*ap)**(D/2 - 1), 0, 2, 0),
}
OPERATOR_SRC = '(90)-(100), p. 12 (the Table XXVII header adds an H^2 to delta; (96) is used)'

# ------------------------------------------------------------------------------------------------ (145)-(147)
# Nonlocal parts, p. 20: {j: (coefficient of (Box/H^2)^j L, coefficient of (Box/H^2)^j W)}, L = (4/y)ln(y/4), W = 4/y.
NONLOCAL_PRINTED = {
    2: {1: (-16/4**D, 0), 0: (32/4**D, -16/4**D)},                                   # (145) (1/y)^(D-2)
    1: {2: (-2/4**D, 0), 1: (8/4**D, -2/4**D), 0: (-8/4**D, 4/4**D)},                # (146) (1/y)^(D-1)
    0: {3: (-R(1, 12)/4**D, 0), 2: (-R(1, 3)/4**D, R(1, 12)/4**D), 0: (R(1, 3)/4**D, -R(1, 6)/4**D)},  # (147) (1/y)^D
}
NONLOCAL_SRC = {2: '(145), p. 20', 1: '(146), p. 20', 0: '(147), p. 20'}
# Delta-function prefactor common to (145)-(147) (not used for Table X, quoted for completeness):
DELTA_PREF = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))

# ------------------------------------------------------------------------------------------------ Table II
# p. 15, coefficients of kappa~^2 H^4/(4pi)^4; keys (astructure, nBox, nLap).
TABLE_II = {('p3', 0, 0): -144/x, ('p2s', 0, 0): -192/x, ('p2', 0, 1): -24*sp.log(x), ('p1s', 0, 1): -8/x}
TABLE_II_SRC = 'Table II, p. 15: (aa\')^3H^4: -144/x; (aa\')^2(a^2+a\'^2)H^4: -192/x; (aa\')^2H^2Lap: -24 ln x; ' \
               '(aa\')(a^2+a\'^2)H^2Lap: -8/x'

# ------------------------------------------------------------------------------------------------ (112), p. 14
# -iM^2_log = kappa~^2 (H^2/8pi^2){24H^4(aa')^3[5F+2yF'] + 24H^4(aa')^2(a^2+a'^2) yF' - 12H^2(aa')^2 Lap I[F]
#              - 4H^2(aa')(a^2+a'^2) Lap F},  F(y) -> H^2/((4pi)^2 x) at D = 4 ((75)), I[f] = Int^y dy' f ((84)).
EQ112 = {('p3', 0, 0): ('24*(5F+2yF\')', 24, 5, 2), ('p2s', 0, 0): ('24*yF\'', 24, 0, 1),
         ('p2', 0, 1): ('-12*I[F]', -12, None, None), ('p1s', 0, 1): ('-4*F', -4, None, None)}

PRINTED_INPUTS = dict(TOTALS=TOTALS, OPERATORS_D4=OPERATORS_D4, NONLOCAL=NONLOCAL_PRINTED, TABLE_II=TABLE_II)


def at4(c):
    """D = 4 value of an exact-D coefficient (error if it has a pole)."""
    v = sp.sympify(c)
    if not v.has(D):
        return v
    v4 = sp.simplify(v.subs(D, 4))
    if v4.has(sp.zoo, sp.oo, sp.nan):
        raise ValueError('pole at D = 4: %s' % c)
    return v4


if __name__ == '__main__':
    print('== T26 printed inputs (Paper B, arXiv:1704.05880v3) ==')
    print('PREF =', PREF, ';  at D = 4:', sp.simplify(PREF.subs(D, 4)))
    print('-- Totals of Tables XXI-XXXI: exact-D coefficients and D = 4 values (units PREF -> H^4/pi^4) --')
    for X in ORDER_X:
        t = TOTALS[X]
        print('  %-7s c1 = %-40s c2 = %-55s e = %-6s | D=4: c1 = %s, c2 = %s' % (
            X, sp.factor(t['c1']), sp.factor(t['c2']), t['e'], at4(t['c1']), at4(t['c2'])))
        print('          source:', t['src'])
    print('-- operators (90)-(100) at D = 4, split by (95), (99):', OPERATOR_SRC)
    for X in ORDER_X:
        print('  %-7s' % X, OPERATORS_D4[X], ' literal prefactor:', OPERATORS_LITERAL[X][0])
    print('-- printed nonlocal parts of (145)-(147): {j: (coef of Bx^j L, coef of Bx^j W)} and D = 4 values x 256 --')
    for k in (2, 1, 0):
        print('  ', NONLOCAL_SRC[k], ' (1/y)^(D-%d):' % k,
              {j: (sp.simplify(256*v[0].subs(D, 4)) if v[0] != 0 else 0,
                   sp.simplify(256*v[1].subs(D, 4)) if v[1] != 0 else 0) for j, v in NONLOCAL_PRINTED[k].items()})
    print('-- Table II:', TABLE_II_SRC)
    for k, v in TABLE_II.items():
        print('  ', k, v)
