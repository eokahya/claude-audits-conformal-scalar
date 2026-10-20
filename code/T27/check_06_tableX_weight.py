"""
check_06_tableX_weight.py -- T27 check 6: coupling-factor bookkeeping of (159), (165), (174).

(a) The local cross coefficients (160)-(164) are 'Table VII-IX Total x G x m' with which multiplier m?  Fit m
    from the printed d1, d2, d3, d5 (the rows not affected by the (163) issue) -> (kappa_tilde/kappa)^2.
(b) Hence, in kappa^2 units, the nonlocal cross part (Table X, header kappa_tilde^2 H^4/(4pi)^4) must carry the
    same factor (local and nonlocal pieces of one diagram share its coupling factor):
        w_X = (kappa_tilde/kappa)^2 = ((D-2)/(8(D-1)))^2 -> 1/144 ;
    with a kappa*kappa_tilde cross normalization: w_X = kappa_tilde/kappa -> 1/12 and d_i^X -> d_i^X * kappa/kappa_tilde.
(c) Printed factor in (165)/(174): (8(D-1)/(D-2))^2 = (kappa/kappa_tilde)^2 -> 144.  Ratios printed/derived, for
    two readings of '(8(D-1)/(D-2))^2 Table X':
      literal      -- Table X keeps its header unit kappa~^2 H^4/(4pi)^4, as in (159); the correct step is '+ Table X'
                      (factor 1), so the printed term is (8(D-1)/(D-2))^2 = 144 times too large (12 times relative to
                      the corrected kappa kappa~ weight of T18-1);
      common unit  -- both tables referred to kappa^2 H^4/(4pi)^4; the correct factor is ((D-2)/(8(D-1)))^2, so the
                      printed one is 144^2 = 20736 times too large (1728 relative to T18-1's weight 1/12).
Expected: m = ((D-2)/(8(D-1)))^2 exactly; printed factor = 1/m; ratios 144 / 20736 (paper's kappa~^2) and 12 / 1728
(kappa kappa~, T18-1).
Runtime: < 2 s.   Output: expected_output/check_06_tableX_weight.txt
"""
import sympy as sp
from common import D, G
import printed_inputs as PI
import printed_targets as PT

T = PI.TABLES_LOCAL
tot = {1: T['VIII_a2Box2']['total'], 2: T['VIII_H2a2Box']['total'], 3: T['VII_H4a2']['total'],
       4: T['IX_H2Lap']['total'], 5: T['IX_Had0Box']['total']}
print('Check 6(a): multiplier m in d_i^X = G * m * Total (printed (160)-(164) vs printed Totals)')
for i in range(1, 6):
    m = sp.factor(sp.simplify(PI.DX_FIRST[i] / (G * tot[i])))
    print('  d%dX: m = %s   == (kt/k)^2 : %s' % (i, m, sp.simplify(m - PI.KT_OVER_K**2) == 0))
print('Check 6(b): consistent Table X weight in kappa^2 units')
wkk = PI.KT_OVER_K**2
wkkt = PI.KT_OVER_K
print('  kappa_tilde^2 normalization (as in (26)-(28), (159)): w_X =', sp.factor(wkk), '-> D=4:', wkk.subs(D, 4))
print('  kappa*kappa_tilde normalization (vertex couplings (19) and (21)): w_X =', sp.factor(wkkt), '-> D=4:', wkkt.subs(D, 4))
print('  printed (165)/(174): ', PT.TABLE_X_FACTOR_165, '-> D=4:', PT.TABLE_X_FACTOR_165.subs(D, 4))
print('  printed factor * (kt/k)^2 =', sp.simplify(PT.TABLE_X_FACTOR_165 * wkk), ' (=1 means exactly inverted)')
F4 = PT.TABLE_X_FACTOR_165.subs(D, 4)
print('Check 6(c): ratios printed/correct at D=4')
print('  literal reading (Table X with its kappa~^2 header; correct factor 1):  paper normalization', F4,
      '; relative to the kappa kappa~ weight (T18-1):', F4 * wkk.subs(D, 4) / wkkt.subs(D, 4))
print('  common-unit reading (entries in kappa^2 H^4/(4pi)^4): paper normalization', F4 / wkk.subs(D, 4),
      '; relative to the kappa kappa~ weight (T18-1):', F4 / wkkt.subs(D, 4))
print('  internal consistency of (165): local cross weight / nonlocal cross weight =',
      sp.factor(wkk / PT.TABLE_X_FACTOR_165), '-> D=4:', (wkk / PT.TABLE_X_FACTOR_165).subs(D, 4))
