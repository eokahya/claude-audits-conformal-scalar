"""check_G09_content.py -- G09 (c): canonical contact content of the null combinations of the corrected tables,
and the consistency of every local/nonlocal pairing of the ledger.

Purpose
    A D = 4 distribution sum_r O_r[g_r] that vanishes for x != x' is a finite sum of derivatives of delta^4(x-x'):
    its contact content is canonical (independent of any finite-part prescription).  The corrected tables give
    five such null combinations:
      A Table IV (V5), A Table IV (V5b)      (T12 (4): the corrected Table IV vanishes pointwise),
      B Table VI rep. R - canonical          (T24 (2), (4): same kernel),
      B Table X R3 - canonical, R2 - R3      (T26 (2)-(4): same kernel).
    For each, the content is computed with the exponent-scheme engine (g09lib.py, validated by
    check_G09_engine.py) and decomposed on S1..S9 (T10).  Units: coefficients h_j of  i kappa^2 S_j/(16 pi^2)
    in -iM~^2 (B/C sign: -iM~^2 > +i kappa^2 sum h_j S_j/16pi^2), with the table weights W/kappa^2 = -1/36 (A,
    -4 kappa~^2, T04-1/T11-5), 1 (B VI), 1/12 (B X, kappa kappa~, T18-1).
Comparisons (ledger values typed in below, with their sources)
  (C1) A: h3(V5), h3(V5b) against T31 (4) (late-time constants of the null rows: 161/60, -277/180).
  (C2) A: L_T11 + L_hid booking independent, all structures (T11: V5 and V5b local parts).
  (C3) B VI: S3 of [R - canonical] against T31 (4) (-140/3); the full content gives the local part that pairs
       with the canonical table (T24 (4) left it uncomputed).
  (C4) B X: [R3 - canonical] = 0 (T26 (2)); [R2 - R3] = L_R3 - L_R2 of T25 (3), (4) in all nine structures,
       including the non-counterterm d7 (Lap Box) and d9 (H a^-1 Lap d0) of the R2 local part (G05 open item).
  (C5) Classification: symmetry (T10 relations) and counterterm form (span{V[P1], V[P2], S3, S4}).
  (C6) Totals for Paper C: A's complete CC-CC local kernel; the regulated local part of T28 (2) completed by
       L_hid; the constant source of C (27) under (54) (T31 pairing).
Method: exact sympy.  Expected: every comparison exact.  Runtime: about 5 s.
Run: cd code/G09 && python3 check_G09_content.py
"""
import sympy as sp

from g09lib import content, h_values, decompose, symmetric_ok, counterterm_coords, SNAMES, SIGMA_UNIT, pointwise_sum
import g09_tables as T

R = sp.Rational
ALL = True


def report(label, ok):
    global ALL
    ALL &= bool(ok)
    print('   %-100s %s' % (label, 'OK' if ok else 'FAIL'))


def fmt(h):
    return '{' + ', '.join('%s: %s' % (k, v) for k, v in h.items() if v != 0) + '}'


def null_content(name, rows, w):
    assert pointwise_sum(rows) == {}, name + ' is not null'
    L = content(rows)
    h, left = h_values(L, w)
    assert h is not None and left == '', (name, left)
    s, _ = decompose(L, SIGMA_UNIT)
    assert not any(v.has(sp.log) for v in L.values()), name + ': logarithm in the contact content'
    print('  %-26s h = %s' % (name, fmt(h)))
    print('  %-26s symmetric: %s; counterterm coordinates (c1 V[P1] + c2 V[P2] + c3 S3 + c4 S4): %s'
          % ('', symmetric_ok(s), counterterm_coords(h)))
    return h


print('== Contact content of the null combinations (units i kappa^2 S_j/16pi^2, B/C sign) ==')
hV5 = null_content('A Table IV, V5', T.A_IV_V5, T.WEIGHTS['A'])
hV5b = null_content('A Table IV, V5b', T.A_IV_V5B, T.WEIGHTS['A'])
hVI = null_content('B VI: R - canonical', T.B_VI_R + T.neg(T.B_VI_CAN), T.WEIGHTS['B_VI'])
hX3 = null_content('B X: R3 - canonical', T.B_X_R3 + T.neg(T.B_X_CAN), T.WEIGHTS['B_X'])
hX2 = null_content('B X: R2 - R3', T.B_X_R2 + T.neg(T.B_X_R3), T.WEIGHTS['B_X'])

# ---------------------------------------------------------------------------------------------------------
print('\n(C1) A: S3 parts against T31 (4) (late-time constants of the null rows, independent SK engine)')
report('h3(V5)  = 161/60   [T31: 161/60]', hV5['S3'] == R(161, 60))
report('h3(V5b) = -277/180 [T31: -277/180]', hV5b['S3'] == R(-277, 180))

print('\n(C2) A: booking independence of L_T11 + L_hid (T11 local parts, B/C sign, finite, no poles)')
LT11 = {'V5': {'S2': R(-7, 20), 'S3': R(-47, 20), 'S4': R(17, 90), 'S6': R(-7, 10)},     # T11 corrected outputs (4)
        'V5b': {'S2': R(77, 180), 'S3': R(337, 180), 'S4': R(-43, 90), 'S6': R(77, 90)}}  # T11 chapter, booking V5b
K4 = {}
for nm in SNAMES:
    t5 = LT11['V5'].get(nm, 0) + hV5[nm]
    t5b = LT11['V5b'].get(nm, 0) + hV5b[nm]
    K4[nm] = t5
    if t5 != 0 or t5b != 0:
        report('%s: L_T11 + L_hid = %s (V5) and %s (V5b)' % (nm, t5, t5b), t5 == t5b)
print('   K4 (CC-CC 3-point local kernel of Paper A at D = 4) =', fmt(K4))
report('K4 = (1/6) V[P2] + (1/3) S3 - (2/9) S4, i.e. counterterm form (T11 classification)',
       counterterm_coords(K4) == (0, R(1, 6), R(1, 3), R(-2, 9)))
report('no H^3 a d0 delta^4 independent of V[P2] (S6 = 2 S2), no S1, S5, S7, S8, S9',
       K4['S6'] == 2*K4['S2'] and all(K4[n] == 0 for n in ('S1', 'S5', 'S7', 'S8', 'S9')))

# ---------------------------------------------------------------------------------------------------------
print('\n(C3) B VI: R - canonical')
report('S3 = -140/3 [T31 (4): canonical pairs with local d3 = -5/2, contact +140/3 relative to R]',
       hVI['S3'] == R(-140, 3))
T23 = {'S2': R(143, 6), 'S3': R(265, 6), 'S4': R(-71, 3), 'S6': R(170, 3)}               # T23 (5), finite parts (L)
Lcan = {nm: T23.get(nm, 0) + hVI[nm] for nm in SNAMES}
print('   local part paired with the canonical Table VI (finite parts; poles and gamma terms as in T23 (5)):', fmt(Lcan))
report('canonical pairing: d2 = 3/4, d3 = -5/2, d4 = 3/2, d6 = 21/2 (= 2 d2 + 9, the pole of d2 times (D-4)/(D-4))',
       (Lcan['S2'], Lcan['S3'], Lcan['S4'], Lcan['S6']) == (R(3, 4), R(-5, 2), R(3, 2), R(21, 2)))
report('[R - canonical] is of counterterm form (symmetric, no S1, S5, S7, S8, S9)', counterterm_coords(hVI) is not None)

# ---------------------------------------------------------------------------------------------------------
print('\n(C4) B X: representation differences against T25 local parts')
report('R3 - canonical = 0 in all nine structures (T26 (2): canonical = R3 as distributions)',
       all(v == 0 for v in hX3.values()))
LR2 = {'S1': R(65, 432), 'S2': R(809, 432), 'S3': R(-917, 72), 'S4': R(-697, 216), 'S5': R(-7, 108),
       'S6': R(679, 216), 'S7': R(25, 216), 'S9': R(25, 54)}                             # T25 (3), finite parts
LR3 = {'S1': R(5, 18), 'S2': R(13, 9), 'S3': R(-5, 3), 'S4': R(-20, 9), 'S5': R(4, 9), 'S6': R(16, 9)}  # T25 (4)
for nm in SNAMES:
    pred = LR3.get(nm, 0) - LR2.get(nm, 0)
    report('%s: [R2 - R3] = %s ; T25: L_R3 - L_R2 = %s' % (nm, hX2[nm], pred), hX2[nm] == pred)
report('S3 of [R2 - R3] = 797/72 [T31 (3): R2 constant 797/72, R3 0]', hX2['S3'] == R(797, 72))
report('R2 table carries -(25/216)(S7 + 4 S9): exactly cancels the R2 local d7 = 25/216, d9 = 25/54',
       hX2['S7'] == R(-25, 216) and hX2['S9'] == R(-25, 54))
# T25 (6): with the slot used as a distribution, the Box slots of beta1, beta2 (D=4 1/y coefficients 3/2 and 0 in units
# H^4/pi^4, T26 (5)) carry 4 units k/H^2 = 4 * 2/(16 pi^2) of S3, i.e. h3 = 8.  The beta1 slot enters the (aa')^3 H^2 Box
# row as (3/2)(H^4/pi^4)/y = 96 (H^4/(4pi)^4)/x; its Box acts on 1/x, so its content is canonical.
from g09lib import row_content
from g09_tables import p3
hs, _ = h_values(row_content((96, p3, 2, 1, 0, 'om')), T.WEIGHTS['B_X'])
report('T25 (6): beta1 Box slot of R2 carries h3 = %s = 4 units k/H^2 (canonical Box-on-1/x content)' % hs['S3'],
       hs['S3'] == 8 and all(v == 0 for k_, v in hs.items() if k_ != 'S3'))

# ---------------------------------------------------------------------------------------------------------
print('\n(C5) Classification of the canonical contents')
for nm_, h in (('A V5', hV5), ('A V5b', hV5b), ('VI R - can', hVI), ('X R3 - can', hX3), ('X R2 - R3', hX2)):
    ct = counterterm_coords(h)
    ln = 'none (no logarithm in any canonical coefficient; residues are log-free)'
    print('   %-12s counterterm form: %-5s ln(aa\') delta: %s' % (nm_, ct is not None, ln))

# ---------------------------------------------------------------------------------------------------------
print('\n(C6) Totals for Paper C')
fourpt = {'S3': 2}                                                                       # T03 / A (59): 2 S3
A_tot = {nm: K4[nm] + fourpt.get(nm, 0) for nm in SNAMES}
print('   Paper A complete local part (CC-CC 3-point K4 + 4-point):', fmt(A_tot), '-> counterterm coords',
      counterterm_coords(A_tot))
T28 = {'S1': (R(-1, 3), R(5, 18)), 'S2': (R(23, 3), R(4487, 180)), 'S3': (0, R(803, 20)), 'S4': (R(-38, 3), R(-257, 10)),
       'S5': (R(-4, 3), R(4, 9)), 'S6': (R(50, 3), R(5197, 90))}                     # T28 (2): [residue; finite]
comp = {nm: (T28[nm][0], T28[nm][1] + hV5[nm]) for nm in T28}
print('   T28 (2) completed by A\'s L_hid (V5): [residue; finite] =', {k: '[%s; %s]' % v for k, v in comp.items()})
fin2, fin1, res2, res1 = comp['S2'][1], comp['S1'][1], comp['S2'][0], comp['S1'][0]
report('completed finite d6 = 2(f2 - 2 f1 - r1) + (r2 - 2 r1), i.e. d6 = (D-2)[d2 - (D-2) d1] still holds',
       comp['S6'][1] == 2*(fin2 - 2*fin1 - res1) + (res2 - 2*res1))
print('   constant source of C (27) under (54), local d3 + late-time table constant (T31 values for the full tables):')
print('     A    : V5  %s + %s = %s ; V5b %s + %s = %s' % (LT11['V5']['S3'], hV5['S3'], LT11['V5']['S3'] + hV5['S3'],
                                                         LT11['V5b']['S3'], hV5b['S3'], LT11['V5b']['S3'] + hV5b['S3']))
c_kin_R, c_kin_can = R(-265, 6), R(5, 2)                                                 # T31 (3)
report('kinetic: rep R 265/6 + (-265/6) = 0 ; canonical (-5/2) + 5/2 = 0 ; difference of table constants = '
       '-140/3 = G09 S3 of [R - can]', c_kin_R - c_kin_can == hVI['S3'] and Lcan['S3'] + c_kin_can == 0)
c_x_R2, c_x_R3 = R(797, 72), 0
report('cross: R2 (-917/72) + 797/72 = R3 (-5/3) + 0 ; difference of table constants = G09 S3 of [R2 - R3]',
       c_x_R2 - c_x_R3 == hX2['S3'] and LR2['S3'] + c_x_R2 == LR3['S3'] + c_x_R3)

print('\nALL CONTENT CHECKS PASSED:', ALL)
