"""check_56_58.py -- T32: C (56) and C (58) (= Erratum (6), (7)) from the Totals of Tables VIII-X.

Purpose
    Rebuild the right-hand side of C (27) from the Totals, solve it at late times, map to u = u~/a with
    kappa^2 = 16 pi G, and compare with the printed (56), (58) and Erratum (6), (7).  Scan the
    conventions (coupling weights, late-time rule, mode operator, overall sign, input Totals) and
    report which combinations reproduce the printed coefficients.

Equations
    inputs : Totals of Tables VIII-X; C (27)-(33); C (44); C (57); kappa^2 = 16 pi G; the weights
             of Appendix A (Erratum item 3) and of Paper B (174);
    targets: C (56), C (58), Erratum (6), (7)  (printed values in printed_inputs.PRINTED_TARGETS).

Method
    derived.assemble() (exact rational arithmetic).  Variants:
      Totals  P (printed) / R (row sums) / D (recomputed rows, non-authoritative, see inputs_variants.py)
      weights (w_VIII, w_IX, w_X) in {(1,1,1/12), (1/144,1,1/12), (1,1,1/144), (1,1,1), (1/144,1,1/144), (1/144,1,1)}
      operator/rule: c = 3 with printed (28),(31); c = 3 exact; c = 1 exact (operator derived from (26))
      sign s = +1 (implied by (27) + captions + SK rule) or -1.

Expected result
    Exactly one combination reproduces (56) and (58) (nonlocal part): Totals P, weights (1,1,1/12),
    c = 3 with the printed rules, and s = -1, i.e. the opposite of the sign implied by the paper's own
    chain.  The local term of (58) requires c3 = 1/pi; printed 1.  Erratum (6), (7) = (56), (58).
    Runtime ~5 s.
"""
import itertools
import sympy as sp

from derived import assemble, fmt56, fmt58
from inputs_variants import VARIANTS
from printed_inputs import PRINTED_TARGETS, dc4

R = sp.Rational
pi = sp.pi
P56, P58 = PRINTED_TARGETS['C56'], PRINTED_TARGETS['C58']
E6, E7 = PRINTED_TARGETS['E6'], PRINTED_TARGETS['E7']

print('Printed (56): outer sign', P56['outer_sign'], ' bracket b1 =', P56['X1'], ' b2 =', P56['X2'])
print('Erratum (6) identical to (56):', all(P56[x] == E6[x] for x in ('outer_sign', 'X1', 'X2')))
print('Printed (58): c1 =', P58['c1'], ' c2 =', P58['c2'], ' c3 =', P58['c3'])
print('Erratum (7) identical to (58):', all(sp.simplify(P58[x] - E7[x]) == 0 for x in ('c1', 'c2', 'c3')))
print()

weights = {'(1,1,1/12)': dict(VIII=1, IX=1, X=R(1, 12)),
           '(1/144,1,1/12)': dict(VIII=R(1, 144), IX=1, X=R(1, 12)),
           '(1,1,1/144)': dict(VIII=1, IX=1, X=R(1, 144)),
           '(1,1,1)': dict(VIII=1, IX=1, X=1),
           '(1/144,1,1/144)': dict(VIII=R(1, 144), IX=1, X=R(1, 144)),
           '(1/144,1,1)': dict(VIII=R(1, 144), IX=1, X=1)}
schemes = {'c=3 printed (28),(31)': dict(friction=3, rule='printed'),
           'c=3 exact': dict(friction=3, rule='exact'),
           'c=1 exact (derived op.)': dict(friction=1, rule='exact')}

print('Convention scan (Totals x weights x operator/rule x sign): matches with printed (56) / (58)-nonlocal')
matches = []
for (tv, wl, sl, s) in itertools.product(VARIANTS, weights, schemes, (+1, -1)):
    r = assemble(dict(totals=VARIANTS[tv](), weights=weights[wl], sign=s, **schemes[sl]))
    m56 = (r['C56']['outer_sign'] == P56['outer_sign'] and r['C56']['b1'] == P56['X1']
           and r['C56']['b2'] == P56['X2'])
    # (56) in the printed form is invariant under (s, b) -> (-s, -b): test that too
    m56b = (r['C56']['outer_sign'] == -P56['outer_sign'] and r['C56']['b1'] == -P56['X1']
            and r['C56']['b2'] == -P56['X2'])
    m58 = (sp.simplify(r['C58']['c1'] - P58['c1']) == 0 and sp.simplify(r['C58']['c2'] - P58['c2']) == 0)
    if m56 or m56b or m58:
        matches.append((tv, wl, sl, s, m56 or m56b, m58))
for mm in matches:
    print('   MATCH: Totals', mm[0], ' weights', mm[1], ' ', mm[2], ' sign s =', mm[3],
          ' (56):', mm[4], ' (58) nonlocal:', mm[5])
print('   number of matching combinations:', len(matches), 'out of',
      len(VARIANTS)*len(weights)*len(schemes)*2)
print()

print('Same bracket, opposite sign: with s = +1 (paper chain) and the matching conventions')
r0 = assemble(dict(totals=VARIANTS['P'](), weights=weights['(1,1,1/12)'], sign=+1, friction=3, rule='printed'))
print('  ', fmt56(r0))
print('  ', fmt58(r0))
print('   printed (58) local coefficient c3 = 1; derived c3 =', r0['C58']['c3'], '(from (44) with kappa^2 = 16 pi G)')
print()

print('Variant table (s = +1 throughout; b1, b2 of kappa^2 u~1 = s (kappa^2H^2/pi^2)[b1 a ln a + b2 a] u~0;')
print('  c1, c2 of the (58) form G H^2 [c1 ln a - c2])')
hdr = f"{'Totals':6s} {'weights':16s} {'operator/rule':24s} {'b1':>14s} {'b2':>16s} {'b1 (dec)':>10s} {'b2 (dec)':>10s} {'c1*pi':>12s} {'c2*pi':>14s}"
print(hdr)
for tv in VARIANTS:
    for wl in ('(1,1,1/12)', '(1/144,1,1/12)', '(1,1,1/144)', '(1,1,1)'):
        for sl in schemes:
            r = assemble(dict(totals=VARIANTS[tv](), weights=weights[wl], sign=+1, **schemes[sl]))
            b1, b2 = r['C56']['b1'], r['C56']['b2']
            print(f"{tv:6s} {wl:16s} {sl:24s} {str(b1):>14s} {str(b2):>16s} {float(b1):10.5f} {float(b2):10.5f}"
                  f" {str(sp.sympify(r['C58']['c1']*pi)):>12s} {str(sp.sympify(r['C58']['c2']*pi)):>14s}")
print()
print('In the paper\'s 2^n*15 notation (Totals P, weights (1,1,1/12), s = +1):')


def pow2_15(x):
    """Write a rational x as p/(2^m*15) when 15*x has a power-of-two denominator."""
    y = sp.Rational(x)*15
    q = y.q
    m = q.bit_length() - 1
    if q == 2**m:
        return f'{y.p}/(2^{m}*15)'
    return str(x)


for sl in schemes:
    r = assemble(dict(totals=VARIANTS['P'](), weights=weights['(1,1,1/12)'], sign=+1, **schemes[sl]))
    b1, b2 = r['C56']['b1'], r['C56']['b2']
    print(f'   {sl:24s}: b1 = {pow2_15(b1)},  b2 = {pow2_15(b2)};   (58): c1 = {pow2_15(r["C58"]["c1"]*pi)}/pi,'
          f'  c2 = {pow2_15(r["C58"]["c2"]*pi)}/pi')
print('   printed (56): b1 =', pow2_15(P56['X1']), ' b2 =', pow2_15(P56['X2']), ' (outer sign -1);  printed (58): c1 =',
      pow2_15(P58['c1']*pi) + '/pi', ' c2 =', pow2_15(P58['c2']*pi) + '/pi')
