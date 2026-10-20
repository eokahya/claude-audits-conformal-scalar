"""
check_08_inputs_vs_tables.py -- T27 check 8 (cross-check of T27's INPUTS, not of T27's targets; the owners
are T23 (Tables III-V, (153)-(157)) and T25 (Tables VII-IX, (160)-(164))).

(a) Do the printed row entries of Tables III-V and VII-IX add up to the printed Totals?  Exact, general D;
    the difference is also evaluated at D = 4, where it multiplies the pole 1/(D-4) of the table header.
(b) Are the cross d_i of (160)-(164) equal to G (kappa_tilde/kappa)^2 x Total (see check_06)?
(c) Kinematic consistency of the alpha row (Tables III-V) with (149): alpha acting on c delta/a^D gives
    c [E1 - (D-4)(D-2)/2 E2 + D^2(D-2)^2/16 E3 + D(D-2) E4 + 2(D-2) E5 - (D-2)^3/2 E6] (check_05); with c fixed
    by the printed a^2 Box^2 entry, compare the printed H^2 a^2 Box, H^4 a^2, H^2 Lap, H a d0 Box entries.
Expected: several row-sum mismatches (listed); (163) lacks 1/((D-3)(D-1)); alpha row: E2, E3, E5 consistent,
E4 (H^2 Lap) not.
Runtime: < 2 s.   Output: expected_output/check_08_inputs_vs_tables.txt
"""
import sympy as sp
from common import D, G
import printed_inputs as PI

T = PI.TABLES_LOCAL
print('Check 8(a): row sums vs printed Totals')
for key, tab in T.items():
    s = sp.factor(sp.together(sum(tab['rows'])))
    diff = sp.factor(sp.together(s - tab['total']))
    d4 = sp.nsimplify(diff.subs(D, 4)) if diff != 0 else 0
    print('  %-14s (%s): row sum - Total = %s   [at D=4: %s]' % (key, tab['src'], diff, d4))
print('Check 8(b): (160)-(164) vs G (kt/k)^2 x Total')
tot = {1: T['VIII_a2Box2']['total'], 2: T['VIII_H2a2Box']['total'], 3: T['VII_H4a2']['total'],
       4: T['IX_H2Lap']['total'], 5: T['IX_Had0Box']['total']}
for i in range(1, 6):
    diff = sp.factor(sp.simplify(PI.DX_FIRST[i] - G * PI.KT_OVER_K**2 * tot[i]))
    print('  d%dX - G (kt/k)^2 Total = %s' % (i, diff))
print('  (163) printed bracket / bracket from Table IX =',
      sp.factor(PI.DX_RATIONAL_BRACKET[4] / (PI.KT_OVER_K**2 * tot[4])))
print('Check 8(c): alpha row of Tables III-V against the kinematics of (149)')
c = T['IV_a2Box2']['rows'][0]
pred = {'IV_H2a2Box': -c * (D - 4) * (D - 2) / 2, 'III_H4a2': c * D**2 * (D - 2)**2 / 16,
        'V_H2Lap': c * D * (D - 2), 'V_Had0Box': c * 2 * (D - 2)}
for key, p in pred.items():
    printed = T[key]['rows'][T[key]['labels'].index('alpha')]
    print('  %-11s alpha: printed %s ; from (149) %s ; equal: %s' % (key, sp.factor(printed), sp.factor(p),
                                                                 sp.simplify(printed - p) == 0))
print('  (H^3 a d0 is not tabulated; (149) predicts', sp.factor(-c * (D - 2)**3 / 2),
      '; the printed (151) shows -D(D-2)/(D-1))')
