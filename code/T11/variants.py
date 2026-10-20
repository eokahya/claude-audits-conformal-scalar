"""variants.py -- T11 targets recomputed for variants of the inputs (Paper A, arXiv:1409.7753v2).

Purpose
  The audit rule: where an input is suspect or corrected, compute the targets for every variant.  With
  derived.assemble(inputs):
    (a) the printed inputs (first draft baseline);
    (b) norm91 = 4 only: (13) with (24)-(25) gives -4 kappa-tilde^2 in (26)/(91) (ledger T04-1);
    (c) the corrected inputs of the sequential pass = printed_inputs.CORRECTED_INPUTS: norm91 = 4 (T04-1) and the
        corrected Table XVI Total (T07-1; T08 corrected outputs, booking V5);
    (d) T08's equivalent booking V5b with norm91 = 4: Table XVI as printed, the same correction carried by the gamma1
        and gamma2 Totals.  (c) and (d) must have the same poles; their finite local parts may differ;
    (e) the local part of (114) read literally, Box^2/H^2 instead of Box^2/H^4 (ledger T09-1): the gamma1 and gamma2
        entries of the a^2 Box^2 column then carry a factor H^2, i.e. the printed Table II entries cannot come from it.
  The first draft's sensitivity variant for Table XII (Gamma(D/2-1)^2 instead of the printed Gamma(D/2)^2 in the
  (1/y)^(D-2) term) is dropped: T08 derived that coefficient and confirmed the literal printed reading.
  For each variant it prints d1-d4 (Laurent: pole and finite part, units H^(D-4)/(4 pi)^(D/2)), the coefficient of
  i kappa^2 (H^3 a/16 pi^2) d_0 delta^4 in the sign of (91) (before counterterms), the factor of Table IV in -iM^2, and
  the H^2 sector in the form -i kappa^2 d2 H^2 [a^2 Box + r (D-2) H a d_0] delta^D (r = 1: the flat H^2 d^2 = V[P2]).

Expected result: (a) d2 = 7/80, d3 = 47/80 (no pole), d4 = 2/(9(D-4)) - 59/540 - gamma/9, d0 term -7/40, r = 1;
  (b) all four numbers times 4; (c) d2 = 7/20, d3 = 47/20, d4 = -17/90 (no pole), d0 term -7/10, r = 1;
  (d) d2 = -77/180, d3 = -337/180, d4 = 43/90, no poles, r = 1; (e) H^2-carrying a^2 Box^2 entries.  Runtime: ~15 s.
"""
import sympy as sp

import derived
import printed_inputs as PI
from printed_inputs import D, H

R0 = derived.derive_all()


def report(name, R):
    lau = R['laurent']
    print('== %s ==' % name)
    for k in ('d1', 'd2', 'd3', 'd4'):
        print('   %s: pole %-6s finite %s' % (k, lau[k][-1], sp.nsimplify(lau[k][0])))
    print('   d0 delta^4 coefficient (sign of (91)):', R['d0_term_coef'], '  Table IV factor in -iM^2:', R['sign_table_IV'])
    T2b, T3b = R['totals']['H2a2Box'], R['totals']['H3a_d0']
    r = sp.simplify(T3b / ((D - 2) * T2b)) if T2b != 0 else None
    print('   H^2 sector: T3b/((D-2) T2b) =', r, '(1 = flat H^2 d^2, absorbed by a c2 vertex i c2 kappa^2 H^2 d^2 delta^D)')


report('(a) printed inputs', R0)

inp_b = dict(PI.INPUTS)
inp_b['norm91'] = 4
report('(b) norm91 = 4 [(26) with the factors 2 of (24)-(25)]', derived.assemble(inp_b))

report('(c) corrected inputs: norm91 = 4 (T04-1) + Table XVI Total (T07-1/T08)', derived.assemble(PI.CORRECTED_INPUTS))
Rc = derived.assemble(PI.CORRECTED_INPUTS)
print('   corrected Table II eps1 entry:', sp.factor(Rc['rows']['eps1']['H2Lap']), '  (printed:',
      sp.factor(R0['rows']['eps1']['H2Lap']), ')')
print('   corrected Table II col.3 Total:', sp.factor(Rc['totals']['H2Lap']))

report('(d) T08 equivalent booking V5b, norm91 = 4', derived.assemble(PI.V5B_INPUTS))

print('== (e) local part of (114) read literally (Box^2/H^2) ==')
inp_e = dict(PI.INPUTS)
loc = dict(PI.INPUTS['local'])
loc['D'] = {2: PI.LOCAL_114_PRINTED['Box2/H2'] * H**2, 1: PI.LOCAL_114_PRINTED['Box/H2']}   # Box^2/H^2 = H^2 (Box/H^2)^2
inp_e['local'] = loc
Re = derived.assemble(inp_e)
for X in ('gamma1', 'gamma2'):
    print('   %s, a^2 Box^2 column: %s   (printed: %s, dimensionless)'
          % (X, sp.factor(Re['rows'][X]['a2Box2']), sp.factor(R0['rows'][X]['a2Box2'])))
print('   => the printed Table II gamma1/gamma2 entries were computed with Box^2/H^4 (typo in (114) only).')

print('== D = 4 values of the Table I entries (unit i H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3))) ==')
import printed_targets as PT
for X in ('alpha', 'beta1', 'beta2', 'gamma1', 'gamma2'):
    print('   %-7s derived %-8s printed %s' % (X, sp.nsimplify(R0['rows'][X]['H4a2'].subs(D, 4)),
                                             sp.nsimplify(PT.TABLE[X]['H4a2'].subs(D, 4))))
print('   Total   derived %-8s printed %s' % (sp.nsimplify(R0['totals']['H4a2'].subs(D, 4)), PT.TOTAL['H4a2'].subs(D, 4)))
print('   Table II col.2 Total/(D-4) at D=4: derived %s printed %s' %
      (sp.nsimplify(sp.cancel(R0['totals']['H2a2Box'] / (D - 4)).subs(D, 4)),
       sp.nsimplify(sp.cancel(PT.TOTAL['H2a2Box'] / (D - 4)).subs(D, 4))))
print('   Table III col.2 Total/(D-4) at D=4: derived %s printed %s' %
      (sp.nsimplify(sp.cancel(R0['totals']['H3a_d0'] / (D - 4)).subs(D, 4)),
       sp.nsimplify(sp.cancel(PT.TOTAL['H3a_d0'] / (D - 4)).subs(D, 4))))
print('   derived Table I Total/(D-4) at D=4:', sp.nsimplify(sp.cancel(R0['totals']['H4a2'] / (D - 4)).subs(D, 4)),
      '; kappa-tilde^2/kappa^2 at D=4 =', PI.KT2_OVER_K2.subs(D, 4))
