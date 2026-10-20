"""check_07_consequences.py -- consequences of the allowed-structure analysis for printed local divergences.

Purpose (observations for the tasks that audit the localisation tables; NOT T10 targets)
    The T10 results (exact rescaled images; symmetric-kernel constraints) are confronted with printed local
    divergences of Papers A, B, C:
    (i)   A (119): the localisation of a^(D/2+1) 16(D-2) Box^2 (a^(1-D/2) delta) must equal 16(D-2) x image(k=2);
    (ii)  A Tables I-III: row alpha against the image; every row against the symmetric-kernel constraints
          S5 = 2(D-2) S1, S6 = (D-2)(S2 - (D-2) S1); the totals;
    (iii) B (151): local part of the alpha example against -D/((D-1)(D-2)) x image(k=2); is it symmetric?
          B Table III / Table V alpha entries against the image;
    (iii-b) B (158): local part of the cross beta1 example against 16(D-1) x H^2 image(k=1); symmetric?
          Table VII / VIII beta1 entries against (158) (conversion factor fixed by the Table VII entry);
    (iv)  B Tables IV, V, VIII, IX: the S6 (H^3 a d0) totals that the symmetric-kernel constraint requires
          (the printed tables have no S6 column; computed from the printed totals, which are not re-verified here);
    (v)   C (35), (36) and B (166), (167): residue at D = 4 of d2 - (D-2) d1, i.e. the divergent d6 that the
          literal c2 vertex (and the symmetry of the kernel) requires.

Method
    Exact rational-function algebra in D with the printed entries (printed_targets.py) and the derived images
    (derived.assemble).  Residues at D = 4 via series.

Expected result (as found)
    (i) A (119): S1, S2, S5, S6 agree; S4 printed 16(D-2)D vs derived 16D(D-2)^2 (Table II has the derived value);
        S3 printed -(D-2)^2 D^2 vs derived +(D-2)^3 D^2 (Table I alpha inherits the printed value).
    (ii) rows alpha, beta1, beta2, gamma1 satisfy both constraints exactly; gamma2 violates the S6 constraint by
        12(D-4)(D+2)/((D-2)(D+1)) (finite after the 1/(D-4) prefactor: 1/20 in units i k^2/16pi^2 at D = 4).
    (iii) B (151): S1, S2, S5 agree with the image; S3, S4, S6 do not; the printed local part is not symmetric.
        Table III alpha (S3) agrees with the image; Table V alpha (S4) has the (151) value.
    (iii-b) B (158): all coefficients agree with 16(D-1) x H^2 image(k=1) (incl. 16(D-2)(D-1) H^3 a d0); symmetric.
        Conversion factor -2/(D-2); Table VIII beta1 printed -32/(D-2), (158) gives -32(D-1)/(D-2); implied S6 -32(D-1).
    (iv), (v): nonzero divergent S6 required.  Caveat for (iv): the kinetic H^2 a^2 Box total equals its row sum,
        the cross (Table VIII) total is minus its row sum (observation for the cross-table task).  Runtime: about 10 s.
"""
import sympy as sp
import time
from printed_targets import (A119_BRACES, A119_EXPECTED_MULTIPLE_OF_IMAGE2, B151_BRACES, B151_EXPECTED_MULTIPLE_OF_IMAGE2,
                             B_TABLE_ALPHA, A_TABLES, A_TOTALS, B_TOTALS, C_D, B_D, g_E,
                             B158_BRACES, B158_EXPECTED_MULTIPLE_OF_H2_IMAGE1, B_TABLE_BETA1, B_S2_ROWS,
                             A_TABLE_II_EPS_S4)
from derived import assemble

T0 = time.time()
D = sp.Symbol('D')
R = assemble()
img2 = R['images'][2][:6]
names = ['S1 a^2Box^2', 'S2 H^2a^2Box', 'S3 H^4a^2', 'S4 H^2Lap', 'S5 Ha d0 Box', 'S6 H^3a d0']


def compare(printed, expected, tag):
    print('  %s:' % tag)
    for n_, p, e in zip(names, printed, expected):
        ok = sp.simplify(p - e) == 0
        print('     %-13s printed %-32s derived %-32s %s' % (n_, sp.factor(p), sp.factor(e), 'agree' if ok else 'DIFFER'))


print('== (i) A (119) against 16(D-2) x image(k=2) ==')
compare(A119_BRACES, [sp.factor(A119_EXPECTED_MULTIPLE_OF_IMAGE2*x) for x in img2], 'A (119) braces')

print('\n== (ii) A Tables I-III ==')
pref_alpha = -(D + 2)*(D + 4)/(2*(D - 2)**2*(D + 1))       # alpha local part = pref_alpha x image(k=2)
compare(A_TABLES['alpha'], [sp.factor(pref_alpha*x) for x in img2], 'row alpha against the image')
print('  symmetric-kernel constraints row by row (S5 - 2(D-2)S1, S6 - (D-2)(S2-(D-2)S1)):')
for row, v in A_TABLES.items():
    S1, S2, S3, S4, S5, S6 = v
    c5 = sp.factor(S5 - 2*(D - 2)*S1)
    c6 = sp.factor(S6 - (D - 2)*(S2 - (D - 2)*S1))
    print('     %-7s %-6s %s' % (row, c5, c6))
ok_sums = []
for j, key in enumerate(('S1', 'S2', 'S3', 'S4', 'S5', 'S6')):
    srow = sum(v[j] for v in A_TABLES.values()) + (sum(A_TABLE_II_EPS_S4) if key == 'S4' else 0)
    ok_sums.append(sp.simplify(srow - A_TOTALS[key]) == 0)
print('  transcription test: row sums = printed totals for S1..S6:', ok_sums)
tot6 = sp.factor(A_TOTALS['S6'] - (D - 2)*(A_TOTALS['S2'] - (D - 2)*A_TOTALS['S1']))
print('  totals: S5 total =', A_TOTALS['S5'], '| S6 total - (D-2)(S2 total - (D-2) S1 total) =', tot6)
kt2 = ((D - 2)/(8*(D - 1)))**2
excess = sp.nsimplify(sp.limit(kt2*sp.gamma(D/2)*tot6/((D - 4)*(D - 3)), D, 4))
print('  finite excess at D = 4 in units i k^2 H^3 a d0 delta/16pi^2:', excess)

print('\n== (iii) B (151) against -D/((D-1)(D-2)) x image(k=2) ==')
compare(B151_BRACES, [sp.factor(B151_EXPECTED_MULTIPLE_OF_IMAGE2*x) for x in img2], 'B (151) braces')
for lab, key, j in (('B Table III alpha (H^4 a^2)', 'S3', 2), ('B Table V alpha (H^2 Lap)  ', 'S4', 3)):
    der = sp.factor(B151_EXPECTED_MULTIPLE_OF_IMAGE2*img2[j])
    print('  %s: printed %-26s derived %-26s %s' % (lab, sp.factor(B_TABLE_ALPHA[key]), der,
                                                    'agree' if sp.simplify(B_TABLE_ALPHA[key] - der) == 0 else 'DIFFER'))
S1, S2, S3, S4, S5, S6 = B151_BRACES
print('  B (151) local part symmetric?  S5-2(D-2)S1 =', sp.factor(S5 - 2*(D - 2)*S1),
      '| S6-(D-2)(S2-(D-2)S1) =', sp.factor(S6 - (D - 2)*(S2 - (D - 2)*S1)))

print('\n== (iii-b) B (158) against 16(D-1) x H^2 image(k=1) (cross part, beta1 example) ==')
img1H2 = [sp.factor(x) for x in R['inv_vertices']['I2'][:6]]          # H^2 a^(D/2+1) Box (a^(1-D/2) delta) = V(I2)
compare(B158_BRACES, [sp.factor(B158_EXPECTED_MULTIPLE_OF_H2_IMAGE1*x) for x in img1H2], 'B (158) braces')
S1, S2, S3, S4, S5, S6 = B158_BRACES
print('  B (158) local part symmetric?  S5-2(D-2)S1 =', sp.factor(S5 - 2*(D - 2)*S1),
      '| S6-(D-2)(S2-(D-2)S1) =', sp.factor(S6 - (D - 2)*(S2 - (D - 2)*S1)))
# conversion (158) units -> table units: fixed by the Table VII entry (S3)
conv = sp.factor(B_TABLE_BETA1['S3']/B158_BRACES[2])
print('  conversion factor (158) -> Tables VII-IX units, from Table VII beta1 (S3):', conv,
      ' [= -Gamma(D/2-1)/Gamma(D/2):', sp.simplify(conv + 2/(D - 2)) == 0, ']')
print('  Table VIII beta1 (H^2 a^2 Box): printed', sp.factor(B_TABLE_BETA1['S2']), ' from (158):', sp.factor(conv*B158_BRACES[1]),
      '->', 'agree' if sp.simplify(B_TABLE_BETA1['S2'] - conv*B158_BRACES[1]) == 0 else 'DIFFER')
print('  beta1 H^3 a d0 entry implied by (158) (no column in Tables VII-IX):', sp.factor(conv*B158_BRACES[5]))

print('\n== (iv) B tables: S6 totals required by the symmetric-kernel constraint (tables print no S6 column) ==')
for part, tt in B_TOTALS.items():
    need = sp.factor((D - 2)*(tt['S2'] - (D - 2)*tt['S1']))
    print('  %-8s S5 total - 2(D-2) S1 total = %s ;  required S6 total = %s  (at D = 4: %s)'
          % (part, sp.factor(tt['S5'] - 2*(D - 2)*tt['S1']), need, need.subs(D, 4)))
    rs = sp.factor(sp.simplify(sum(B_S2_ROWS[part])))
    print('           caveat: H^2 a^2 Box column, sum of printed rows = %s, printed total = %s  (%s)'
          % (rs, sp.factor(tt['S2']), 'equal' if sp.simplify(rs - tt['S2']) == 0 else
             ('total = -(row sum)' if sp.simplify(rs + tt['S2']) == 0 else 'DIFFER')))

print('\n== (v) residue at D = 4 of d2 - (D-2) d1 (units H^(D-4)/(4pi)^(D/2)/(D-4)) ==')
eps = sp.Symbol('epsilon')
def res4(expr):
    e = sp.series(expr.subs(D, 4 + eps), eps, 0, 1).removeO()
    return sp.nsimplify(sp.expand(e*eps).subs(eps, 0))
rC1, rC2 = res4(C_D['d1']), res4(C_D['d2'])
print('  C (35), (36):  res d1 = %s, res d2 = %s, res[d2 - (D-2) d1] = %s  -> required res d6 = %s'
      % (rC1, rC2, rC2 - 2*rC1, 2*(rC2 - 2*rC1)))
rB1, rB2 = res4(B_D['d1']), res4(B_D['d2_pole_part'])
print('  B (166), (167): res d1 = %s, res d2 = %s, res[d2 - (D-2) d1] = %s  -> required res d6 = %s'
      % (rB1, rB2, rB2 - 2*rB1, 2*(rB2 - 2*rB1)))
print('runtime %.1f s' % (time.time() - T0))
