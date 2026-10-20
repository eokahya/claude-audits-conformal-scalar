"""check_error_mechanism.py -- hypothesis tests: how did the printed Table I and Table III entries arise?

Purpose
  The derived Table I (alpha, gamma1, gamma2) and Table III (gamma2, column 2) entries differ from the printed ones
  (Paper A, arXiv:1409.7753v2, pp. 14-15).  This script tests simple error hypotheses that reproduce the printed
  values EXACTLY from the printed inputs.  It classifies discrepancies; it is not evidence for the derived values
  (that evidence is in check_operator_identities.py and check_symmetry.py).

Hypotheses tested (lambda(t) = -(t-D)(t-1) is the eigenvalue of Box on a^(t-D); n = t - D)
  H1  the H^4 coefficient of (116) is used as E(n) = (n/2)(n+D-1)^2 instead of n^2(n+D-1)^2
      (for alpha this is exactly the printed 6th term of (119));
  H2  the non-derivative local term '-8' of (113) is dropped;
  H3  the whole local part of (112), i.e. the (1/y)^(D-2) term of the Total, is dropped (for gamma's);
  H4  sign slip in the -2n H a^(n-1) d_0 term of (115) for the a'^2 piece (n = 2 - D/2) of the (1/y)^D, Box-term of
      gamma2.

  Systematic search for gamma2 (Table I): 6 forms of the Box eigenvalue x 6 forms of the Box^2 coefficient x 6
  assignments of the exponents n x 4 treatments of the '-8' of (113) x 3 treatments of the (1/y)^(D-2) term
  (2592 combinations), plus rescalings of the (1/y)^D and (1/y)^(D-1) blocks by 0, 1/2, 1, 2 combined with the 6 forms
  of the Box^2 coefficient, 2 treatments of the '-8' and 2 of the (1/y)^(D-2) term (384 combinations); 2976 in all.

Expected result: alpha (Table I) = H1; gamma1 (Table I) = H1+H2+H3 exactly; gamma2 (Table I): no simple hypothesis
  found in the searched space (the required Box^2 eigen-sum is printed); gamma2 (Table III col. 2) = H4 exactly.
  Runtime: about 2 min.
"""
import sympy as sp

import derived
import printed_targets as PT
from printed_inputs import D, INPUTS

CONV = derived.CONV
T = INPUTS['totals']
lam = lambda t: -(t - D) * (t - 1)


def table1(X, E2=None, drop8=False, drop112=False):
    tot = 0
    for (coef, p, q, j, l, h) in INPUTS['operators'][X]:
        t = q + D / 2 - 1
        n = t - D
        e2 = lam(t) ** 2 if E2 is None else E2(n)
        if X in ('gamma1', 'gamma2'):
            tot += coef * T[X]['D'] * CONV * (4 / ((D - 2) * (D - 1) * D) * e2 - 4 / ((D - 1) * D) * lam(t))
            tot += coef * T[X]['D-1'] * CONV * (8 / (D - 2) * lam(t) - (0 if drop8 else 8))
            tot += 0 if drop112 else coef * T[X]['D-2'] * CONV * 16 * (D - 2)
        elif X == 'alpha':
            tot += coef * T[X]['D-2'] * CONV * 16 * (D - 2) * e2
    return sp.factor(sp.simplify(tot))


E_H1 = lambda n: n / 2 * (n + D - 1) ** 2
print('alpha  Table I, true formula      - derived.py :', sp.simplify(table1('alpha') - derived.derive_all()['rows']['alpha']['H4a2']))
print('alpha  Table I, H1                - printed    :', sp.simplify(table1('alpha', E_H1) - PT.TABLE['alpha']['H4a2']))
print('       (119) 6th term under H1: 16(D-2) E(1-D/2) =', sp.factor(16 * (D - 2) * E_H1(1 - D / 2)), ' printed', PT.EQ119_BRACE['H4a2'])
print('       (119) 5th term: printed 16(D-2)D, true 16(D-2) 4n(n-1) =', sp.factor(16 * (D - 2) * 4 * (1 - D / 2) * (-D / 2)),
      '; Table II alpha col. 3 uses the true value')
print('gamma1 Table I, H1+H2+H3          - printed    :', sp.simplify(table1('gamma1', E_H1, True, True) - PT.TABLE['gamma1']['H4a2']))
for hyp in [(None, False, False), (E_H1, False, False), (E_H1, True, False), (E_H1, False, True), (None, True, True)]:
    d = sp.simplify(table1('gamma1', *hyp) - PT.TABLE['gamma1']['H4a2'])
    print('   gamma1 variant', ('H1' if hyp[0] else 'true E') + (' +H2' if hyp[1] else '') + (' +H3' if hyp[2] else ''),
          ' printed - variant == 0 :', d == 0)
for hyp in [(None, False, False), (E_H1, False, False), (E_H1, True, True), (None, True, True)]:
    d = sp.simplify(table1('gamma2', *hyp) - PT.TABLE['gamma2']['H4a2'])
    print('   gamma2 variant', ('H1' if hyp[0] else 'true E') + (' +H2' if hyp[1] else '') + (' +H3' if hyp[2] else ''),
          ' printed - variant == 0 :', d == 0)
# required Box^2 eigen-sum for gamma2 under H2+H3
Es = sp.Symbol('Es')
tot = 0
for (coef, p, q, j, l, h) in INPUTS['operators']['gamma2']:
    t = q + D / 2 - 1
    tot += coef * T['gamma2']['D'] * CONV * (-4 / ((D - 1) * D) * lam(t)) + coef * T['gamma2']['D-1'] * CONV * 8 / (D - 2) * lam(t)
tot += T['gamma2']['D'] * CONV * 4 / ((D - 2) * (D - 1) * D) * Es
req = sp.solve(sp.Eq(tot, PT.TABLE['gamma2']['H4a2']), Es)[0]
print('   gamma2 under H2+H3: Box^2 eigen-sum required by the printed entry:', sp.factor(req),
      '  true:', sp.factor(sum(lam(q + D / 2 - 1) ** 2 for (_, p, q, *_r) in INPUTS['operators']['gamma2'])))

# Table III col. 2, gamma2
der = derived.derive_all()['rows']['gamma2']['H3a_d0']
diff = sp.factor(sp.simplify(PT.TABLE['gamma2']['H3a_d0'] - der))
n1, n2 = -D / 2, 2 - D / 2
true_box = -4 / ((D - 1) * D) * (-2 * n1 - 2 * n2)
slip_box = -4 / ((D - 1) * D) * (-2 * n1 + 2 * n2)
print('gamma2 Table III col.2: printed - derived =', diff)
print('   H4 shifts the entry by', sp.factor(T['gamma2']['D'] * CONV * (slip_box - true_box)), ' equal:',
      sp.simplify(T['gamma2']['D'] * CONV * (slip_box - true_box) - diff) == 0)
print('   note: the shift is O(D-4): the printed and derived entries agree at D = 4; only the finite d0 term changes')

# ---------------------------------------------------------------- systematic search, gamma2 Table I
import itertools
Tg = INPUTS['totals']['gamma2']
target = PT.TABLE['gamma2']['H4a2']
true_n = [-D / 2, 2 - D / 2]
Evars = {'true': lambda n: -n * (n + D - 1), 'sign': lambda n: n * (n + D - 1), 'Dm2': lambda n: -n * (n + D - 2),
         'half': lambda n: -n * (n + D - 1) / 2, 'nD': lambda n: -n * (n + D), 'nsq': lambda n: -n**2}
E2vars = {'sq': lambda n, E: E**2, 'H1': lambda n, E: n / 2 * (n + D - 1) ** 2, 'msq': lambda n, E: -E**2,
          'n(n+D-1)^2': lambda n, E: n * (n + D - 1) ** 2, 'sq/2': lambda n, E: E**2 / 2, 'n^2(n+D-1)': lambda n, E: n**2 * (n + D - 1)}
nvars = {'true': true_n, 'swap': true_n[::-1], 'both 1-D/2': [1 - D / 2] * 2, 'both -D/2': [-D / 2] * 2,
         'both 2-D/2': [2 - D / 2] * 2, 't instead of t-D': [D / 2, D / 2 + 2]}
found, cnt1 = [], 0
for (ek, Ef), (e2k, E2f), (nk, ns), k8, c2f in itertools.product(Evars.items(), E2vars.items(), nvars.items(),
                                                                  [1, 0, -1, 2], [1, 0, 4 / (D - 2) ** 2]):
    cnt1 += 1
    tot = 0
    for n in ns:
        E = Ef(n)
        tot += Tg['D'] * CONV * (4 / ((D - 2) * (D - 1) * D) * E2f(n, E) - 4 / ((D - 1) * D) * E)
        tot += Tg['D-1'] * CONV * (8 / (D - 2) * E - 8 * k8)
        tot += c2f * Tg['D-2'] * CONV * 16 * (D - 2)
    if sp.simplify(sp.together(tot - target)) == 0:
        found.append((ek, e2k, nk, k8, c2f))
found2, cnt2 = [], 0
for fD, fD1, (e2k, E2f), k8, c2f in itertools.product([0, sp.Rational(1, 2), 1, 2], [0, sp.Rational(1, 2), 1, 2],
                                                     E2vars.items(), [1, 0], [0, 1]):
    cnt2 += 1
    tot = 0
    for n in true_n:
        E = -n * (n + D - 1)
        tot += fD * Tg['D'] * CONV * (4 / ((D - 2) * (D - 1) * D) * E2f(n, E) - 4 / ((D - 1) * D) * E)
        tot += fD1 * Tg['D-1'] * CONV * (8 / (D - 2) * E - 8 * k8)
        tot += c2f * Tg['D-2'] * CONV * 16 * (D - 2)
    if sp.simplify(sp.together(tot - target)) == 0:
        found2.append((fD, fD1, e2k, k8, c2f))
print('gamma2 Table I, systematic search (%d + %d = %d combinations): matches =' % (cnt1, cnt2, cnt1 + cnt2),
      found + found2 if (found or found2) else 'none')
