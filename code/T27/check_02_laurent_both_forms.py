"""
check_02_laurent_both_forms.py -- T27 check 2: exact Laurent data at D = 4 + eps of every printed d_i (kinetic
(153)-(157), cross (160)-(164), total (166)-(170)), first (closed) and second (expanded) printed forms, and of
the derived totals (sum of the first forms).  Prefactor K = H^(D-4)/(4pi)^(D/2) kept unexpanded.

Each expression is written d = A/eps + B + C*gamma + O(eps).  Facts used as checks:
  * with K unexpanded, Euler's gamma enters only through Gamma(1+eps/2) ~ 1 - gamma eps/2 (from G) and through
    Gamma(D-1)/Gamma(D/2) = 2[1 + eps(1 - gamma/2)] + O(eps^2) (from R), so every correct expansion obeys C = -A/2;
  * the pi cot(pi D/2) pieces (from the kinetic 4-point and local parts) carry residues 4 c(4):
    c2(4) = -4, c3(4) = 6, -c2(4) = 4  ->  -16, +24, +16 for d2, d3, d4.
Expected: (160), (161), (164), (166), (170) self-consistent; the other second forms are not the expansions of
their first forms (details printed).
Also tests the hypothesis that the second forms of (154), (156) expand Gamma(D-1)/Gamma(D/2) as Gamma(D-1) only.
Runtime: about 10 s.   Output: expected_output/check_02_laurent_both_forms.txt
"""
import sympy as sp
from common import D, G, R, P, gE, laurent
import printed_inputs as PI
import printed_targets as PT


def row(label, ex1, ex2):
    l1, l2 = laurent(ex1), laurent(ex2)
    ok = all(sp.simplify(u - v) == 0 for u, v in zip(l1, l2))
    rule1 = sp.simplify(l1[2] + l1[0] / 2) == 0
    rule2 = sp.simplify(l2[2] + l2[0] / 2) == 0
    print('  %-10s first : A=%-10s B=%-12s C=%-10s  C=-A/2:%s' % (label, l1[0], l1[1], l1[2], rule1))
    print('  %-10s second: A=%-10s B=%-12s C=%-10s  C=-A/2:%s   forms consistent: %s'
          % ('', l2[0], l2[1], l2[2], rule2, ok))
    if not ok:
        print('  %-10s first-second: dA=%s dB=%s dC=%s' % ('', l1[0] - l2[0], l1[1] - l2[1], l1[2] - l2[2]))
    return l1, l2


print('Check 2: Laurent data of the printed d_i (units K = H^(D-4)/(4pi)^(D/2))')
print('-- kinetic (153)-(157)')
LK = {i: row('d%dK' % i, PI.DK_FIRST[i], PI.DK_SECOND[i]) for i in range(1, 6)}
print('-- cross (160)-(164)')
LX = {i: row('d%dX' % i, PI.DX_FIRST[i], PI.DX_SECOND[i]) for i in range(1, 6)}
print('-- printed totals (166)-(170)')
LT = {i: row('d%dT' % i, PT.DT_FIRST[i], PT.DT_SECOND[i]) for i in range(1, 6)}

print('-- pi cot contributions R*(c0 + c P) of the kinetic part (first forms):')
for i in (2, 3, 4):
    c0, c = PI.DK_PICOT[i]
    lp = laurent(R * (c0 + c * P))
    print('   d%d: c(4)=%s  A=%s B=%s C=%s' % (i, sp.nsimplify(c.subs(D, 4)), *lp))
    lg = laurent(G * PT.DT_RATIONAL_BRACKET[i])
    print('       G-part of printed total (168-style bracket): A=%s B=%s C=%s ; printed second-form pole=%s'
          % (*lg, LT[i][1][0]))

print('-- derived totals: sum of printed first forms (kinetic + cross)')
for i in range(1, 6):
    l = laurent(PI.DK_FIRST[i] + PI.DX_FIRST[i])
    lp = LT[i][1]
    print('   d%d derived: A=%-10s B=%-13s C=%-10s | printed second form: A=%-10s B=%-13s C=%-10s'
          % (i, l[0], l[1], l[2], lp[0], lp[1], lp[2]))
print('-- reconstruction of the printed total gamma coefficients from the printed part gamma coefficients:')
for i in range(1, 6):
    print('   d%d: C(K,second)+C(X,second) = %s ; printed total C = %s' % (i, LK[i][1][2] + LX[i][1][2], LT[i][1][2]))
print('   d3 with the cross gamma coefficient -17/36 (consistent with (162) first form):',
      LK[3][1][2] + sp.Rational(-17, 36))
print('-- the printed total second forms equal [G-part of the printed first form] + kinetic constant + summed gammas?')
for i in (2, 3, 4):
    lg = laurent(G * PT.DT_RATIONAL_BRACKET[i])
    print('   d%d: pole of G-part=%s, printed second-form pole=%s (pi cot pole omitted: %s)'
          % (i, lg[0], LT[i][1][0], sp.simplify(lg[0] - LT[i][1][0]) == 0))
print('-- hypothesis for (154), (156): second form = first form with Gamma(D-1)/Gamma(D/2) -> Gamma(D-1) in the pi-cot part')
for i in (2, 4):
    c0, c = PI.DK_PICOT[i]
    wrong = laurent(sp.gamma(D - 1) * (c0 + c * P))
    right = laurent(R * (c0 + c * P))
    pred = [sp.simplify(u - v) for u, v in zip(right, wrong)]
    obs = [sp.simplify(u - v) for u, v in zip(LK[i][0], LK[i][1])]
    print('   d%dK: predicted first-second = %s ; observed = %s ; match: %s' % (i, pred, obs, pred == obs))
