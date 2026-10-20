"""
check_01_sums_and_brackets.py -- T27 check 1: are the printed total d_i (B (166)-(170), first forms) the sums
of the printed kinetic (B (153)-(157)) and cross (B (160)-(164)) first forms?  Exact sympy, general D.

Method: compare (i) the rational brackets multiplying G = Gamma(D/2)/((D-4)(D-3)) and (ii) the
Gamma(D-1)/Gamma(D/2)[c0 + c(D) pi cot(pi D/2)] parts, separately and exactly.  For d3, test the hypothesis
that the printed total bracket equals r3K + (D-2) r3X (cross bracket multiplied by an extra (D-2)).
Expected: d1, d2, d4, d5 brackets agree exactly; the pi-cot parts of (167)-(169) equal those of (154)-(156);
the d3 bracket differs by (D-3) r3X, i.e. printed = r3K + (D-2) r3X.
Runtime: < 2 s.   Output: expected_output/check_01_sums_and_brackets.txt
"""
import sympy as sp
from common import D, G, R, P
import printed_inputs as PI
import printed_targets as PT

print('Check 1: printed total brackets vs. sums of printed parts (exact, general D)')
for i in range(1, 6):
    s = sp.together(PI.DK_RATIONAL_BRACKET[i] + PI.DX_RATIONAL_BRACKET[i])
    diff = sp.factor(sp.together(s - PT.DT_RATIONAL_BRACKET[i]))
    print('  d%d: sum of brackets = %s' % (i, sp.factor(s)))
    print('       printed total   = %s' % sp.factor(PT.DT_RATIONAL_BRACKET[i]))
    print('       difference (sum - printed) = %s   -> %s' % (diff, 'AGREE' if diff == 0 else 'DISAGREE'))
# pi cot parts
print('  pi-cot / Gamma(D-1)/Gamma(D/2) parts of the totals vs kinetic parts:')
for i in (2, 3, 4):
    dk_rpart = sp.simplify(PI.DK_FIRST[i] - G * PI.DK_RATIONAL_BRACKET[i])
    dt_rpart = sp.simplify(PT.DT_FIRST[i] - G * PT.DT_RATIONAL_BRACKET[i])
    print('    d%d: difference = %s' % (i, sp.simplify(dk_rpart - dt_rpart)))
# full closed forms
print('  closed forms: printed total - (kinetic + cross):')
for i in range(1, 6):
    print('    d%d: %s' % (i, sp.factor(sp.simplify(PT.DT_FIRST[i] - PI.DK_FIRST[i] - PI.DX_FIRST[i]))))
# hypothesis for d3
h = sp.factor(sp.together(PT.DT_RATIONAL_BRACKET[3] - PI.DK_RATIONAL_BRACKET[3] - (D - 2) * PI.DX_RATIONAL_BRACKET[3]))
print('  d3 hypothesis: printed total bracket - [r3K + (D-2) r3X] =', h, '->', 'HOLDS' if h == 0 else 'FAILS')
extra = sp.factor(sp.simplify(G * (D - 3) * PI.DX_RATIONAL_BRACKET[3]))
print('  extra term in printed (168) = G (D-3) r3X =', extra)
print('  its value structure: Gamma(D/2) r3X/(D-4); residue at D=4 =', sp.nsimplify(PI.DX_RATIONAL_BRACKET[3].subs(D, 4)))
