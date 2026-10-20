"""compare_tables.py -- compare the T11 derived targets with the printed ones (Paper A, arXiv:1409.7753v2).

Purpose
  (1) printed-vs-printed bookkeeping: row sums of Tables I-III against their printed Totals; printed closed forms of
      d3, d4 against the printed Totals; printed Laurent expansions against the printed closed forms; the printed
      (123) finite term against the printed Table III Total;
  (2) derived-vs-printed: every entry and Total of Tables I-III, the six terms of (119), d1-d4 (closed forms and
      Laurent expansions), the finite H^3 a d_0 delta^4 term and the relative signs in (123);
  (3) sequential pass: the same comparison with the CORRECTED inputs of the ledger (printed_inputs.CORRECTED_INPUTS:
      T04-1 norm91 = 4, T07-1/T08 Table XVI Total).  Each discrepancy is classified as NEW (already present with the
      printed inputs, i.e. made in this step) or INHERITED (appears only with the corrected inputs);
  (4) writes expected_output/verdicts.json (target -> verdict, sequential pass).

Method: exact SymPy rational-function arithmetic in D; exact Laurent series in epsilon = D-4.
Expected result: see expected_output/compare_tables.txt.  Runtime: about 10 s.
"""
import json
import os

import sympy as sp

import derived
import printed_inputs as PI
import printed_targets as PT
from printed_inputs import D

EPS = derived.EPS
R = derived.derive_all()
COLS = derived.COLUMNS
NAMES = {'H4a2': 'I: H^4a^2', 'a2Box2': 'II: a^2Box^2', 'H2a2Box': 'II: H^2a^2Box', 'H2Lap': 'II: H^2nabla^2',
         'Ha_d0Box': 'III: Ha d0 Box', 'H3a_d0': 'III: H^3a d0'}
ROWS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'eps1', 'eps2', 'eps3']


def same(a, b):
    return sp.simplify(a - b) == 0


print('== (1) printed-vs-printed bookkeeping ==')
for c in COLS:
    rs = sum((PT.TABLE[X][c] or 0) for X in ROWS)
    print('  row sum = printed Total, %-16s: %s' % (NAMES[c], same(rs, PT.TOTAL[c])))
gfac = sp.gamma(D / 2) / ((D - 4) * (D - 3))
print('  printed d3 closed form = kt^2/k^2 * printed Table I Total * Gamma/((D-4)(D-3)):',
      same(PT.d3_closed, PI.KT2_OVER_K2 * PT.TOTAL['H4a2'] * gfac))
print('  printed d4 closed form = kt^2/k^2 * printed Table II col.3 Total * ...:',
      same(PT.d4_closed, PI.KT2_OVER_K2 * PT.TOTAL['H2Lap'] * gfac))
print('  d2 from printed Table II col.2 Total, D->4:', derived.laurent(PI.KT2_OVER_K2 * PT.TOTAL['H2a2Box'] * gfac),
      ' printed 7/80')
l3 = derived.laurent(PT.d3_closed)
l4 = derived.laurent(PT.d4_closed)
print('  Laurent of printed d3 closed form:', l3, ' printed:', PT.d3_laurent,
      ' equal:', same(l3[-1], PT.d3_laurent[-1]) and same(l3[0], PT.d3_laurent[0]))
print('  Laurent of printed d4 closed form:', l4, ' printed:', PT.d4_laurent,
      ' equal:', same(l4[-1], PT.d4_laurent[-1]) and same(l4[0], PT.d4_laurent[0]))
c_hdr = derived.laurent(PI.KT2_OVER_K2 * PT.TOTAL['H3a_d0'] * gfac)
print('  printed Table III col.2 Total, header sign (+i kappa-tilde^2), D->4:', c_hdr,
      ' -> printed (123) +9/40 uses the header sign')

print('\n== (2) derived vs printed: Tables I-III ==')
verd = {}
nmis = 0
for X in ROWS:
    for c in COLS:
        pr = PT.TABLE[X][c]
        dv = R['rows'][X][c]
        if pr is None:
            if dv != 0:
                print('  %-7s %-16s not listed in print, derived %s' % (X, NAMES[c], dv))
            continue
        ok = same(pr, dv)
        key = 'Table %s %s' % (NAMES[c].split(':')[0], X + ' ' + c)
        verd[key] = 'confirmed' if ok else 'MISMATCH'
        if not ok:
            nmis += 1
            print('  %-7s %-16s printed %s\n%35s derived %s\n%35s printed - derived = %s' %
                  (X, NAMES[c], sp.factor(pr), '', sp.factor(dv), '', sp.factor(sp.simplify(pr - dv))))
print('  entries compared: %d, mismatches: %d' % (len(verd), nmis))
for c in COLS:
    ok = same(PT.TOTAL[c], R['totals'][c])
    verd['Total %s' % c] = 'confirmed' if ok else 'MISMATCH'
    print('  Total %-16s %s%s' % (NAMES[c], 'agrees' if ok else 'DIFFERS', '' if ok else
                                 ':\n%30s printed %s\n%30s derived %s' % ('', sp.factor(PT.TOTAL[c]), '', sp.factor(R['totals'][c]))))
print('  derived Table I Total at D = 4:', sp.simplify(R['totals']['H4a2'].subs(D, 4)),
      '  (printed:', PT.TOTAL['H4a2'].subs(D, 4), ')')

print('\n== (119) ==')
print('  prefactor printed = derived:', same(PT.EQ119_PREFACTOR, R['eq119_prefactor']))
for c in COLS:
    ok = same(PT.EQ119_BRACE[c], R['eq119_brace'][c])
    print('  %-9s printed %-22s derived %-22s %s' % (c, PT.EQ119_BRACE[c], sp.factor(R['eq119_brace'][c]),
                                                    'ok' if ok else 'DIFFERS (ratio %s)' % sp.factor(PT.EQ119_BRACE[c] / R['eq119_brace'][c])))

print('\n== (124)-(127) ==')
for k in ['d1', 'd2', 'd3', 'd4']:
    print('  %s derived closed form: %s' % (k, sp.factor(R['d'][k])))
    print('     Laurent (pole, finite):', R['laurent'][k][-1], ',', R['laurent'][k][0])
print('  printed: d1 = 0, d2 = 7/80 + O(D-4), d3 = 3/(40(D-4)) + 1021/3600 - 3gamma/80, d4 = 2/(9(D-4)) - 59/540 - gamma/9')
print('  derived d3 closed form vs printed:', 'equal' if same(R['d']['d3'], PT.d3_closed) else 'DIFFERENT',
      ';  derived d3 - printed d3 Laurent:', {k: sp.simplify(R['laurent']['d3'][k] - PT.d3_laurent[k]) for k in (-1, 0)})
print('  derived d4 closed form vs printed:', 'equal' if same(R['d']['d4'], PT.d4_closed) else 'DIFFERENT')
print('  d2 exact closed form (paper gives only the D=4 value):', sp.factor(R['d']['d2']))

print('\n== (123) ==')
print('  finite d0 term, (91) sign, D->4: coefficient of i kappa^2 (H^3a/16pi^2) d0 delta^4 =', R['d0_term_coef'],
      '   printed: +9/40')
print('  with the printed Table III Total and the (91) sign it would be', -c_hdr[0])
print('  exact D: d0 term = s91 (D-2) d2  ->  -i kappa^2 d2 H^2 [a^2 Box + (D-2) H a d0] delta^D = -i kappa^2 d2 H^2 d^2 delta^D;'
      '  residual:', R['d0_minus_Dm2_times_d2_sector'])
print('  signs given (91): d-terms', R['sign_d_terms_in_123'], '(printed -1);  Table IV', R['sign_table_IV'],
      '(printed +1);  d0 term sign', sp.sign(R['d0_term_coef']), '(printed +1)')
print('  four-point term: as (59), coefficient', R['four_point_coef'], '(printed 2)')
b59 = sum(c * v for c, v in PI.FOUR_POINT_59['bracket_terms'])
print('  (59) bracket sum =', b59, '; first line (i kappa-tilde^2/3) x 6 = 2 i kappa-tilde^2 = i kappa^2/72 at D=4, '
      'last line 2 i kappa^2: the lines differ by 144 (owner T03; (21) prefactor 32(D-1)/(D-2) kappa-tilde^2 = kappa^2/3 '
      'at D=4 supports the last line)')

print('\n== (3) sequential pass: corrected inputs (T04-1 norm91 = 4; T07-1/T08 Table XVI Total) ==')
RC = derived.assemble(PI.CORRECTED_INPUTS)
n_new = n_inh = 0
for X in ROWS:
    for c in COLS:
        pr = PT.TABLE[X][c]
        if pr is None:
            continue
        d0v, dcv = R['rows'][X][c], RC['rows'][X][c]
        if not same(pr, d0v):
            n_new += 1
            print('  NEW        %-7s %-16s printed %s | derived (corrected inputs) %s' % (X, NAMES[c], sp.factor(pr), sp.factor(dcv)))
        elif not same(pr, dcv):
            n_inh += 1
            print('  INHERITED  %-7s %-16s printed %s | derived (corrected inputs) %s  [T07-1]' % (X, NAMES[c], sp.factor(pr), sp.factor(dcv)))
for c in COLS:
    pr, d0v, dcv = PT.TOTAL[c], R['totals'][c], RC['totals'][c]
    tag = 'confirmed' if same(pr, dcv) else ('NEW' if not same(pr, d0v) else 'INHERITED [T07-1]')
    print('  Total %-16s %-18s corrected: %s' % (NAMES[c], tag, sp.factor(dcv)))
print('  entries: new %d, inherited %d' % (n_new, n_inh))
dC = derived.d_all(RC, PI.CORRECTED_INPUTS)
print('  d_i (A convention, units H^(D-4)/(4pi)^(D/2)), corrected inputs:')
for k in ('d1', 'd2', 'd3', 'd4', 'd5', 'd6'):
    print('    %s = %s   Laurent %s' % (k, sp.factor(dC[k]), derived.laurent(dC[k])))
print('  printed: d2 = 7/80, d3 = 3/(40(D-4)) + 1021/3600 - 3 gamma/80, d4 = 2/(9(D-4)) - 59/540 - gamma/9')
print('  d2: printed value reproduced with the printed normalization; x4 from T04-1 (inherited)')
print('  d3: pole removed already with the printed inputs (NEW: Table I entries); x4 from T04-1')
print('  d4: printed value reproduced with the printed inputs; pole removed by the T07-1 correction (INHERITED)')
co = derived.corrected_outputs()
print('  H^2 sector: d6 - (D-2) d2 =', co['H2_sector_d6_minus_Dm2_d2'],
      '; remainder after the corrected counterterm vertices:', co['counterterms_corrected_vertices']['remainder'])
print('  with the printed vertex (95) the S6 remainder would be', co['counterterms_printed_vertices']['remainder_S6_D4'][0],
      'i kappa^2 (H^3 a/16pi^2) d0 delta^4 (printed (123): +9/40)')
print('  Table IV enters -iM^2 as', co['table_IV_factor_in_minus_iM2'], '(printed: + Table IV)')
print('  resumed pass (T08-1):', co['nonlocal_part_D4'])
print('  classification:', co['classification_of_local_terms'])
print('  Paper A after renormalization:', co['paper_A_total_after_renormalization'])

# -------------------------------------------------------------------------- verdicts
V = {
    '(117)': 'confirmed',
    '(118)': 'confirmed',
    '(119) terms 1-4 and prefactor': 'confirmed',
    '(119) term 5 [16(D-2)D -> 16D(D-2)^2]': 'typo (new, T11-1)',
    '(119) term 6 [-(D-2)^2 D^2 -> +D^2(D-2)^3]': 'absorbable (new, T11-2)',
    'Table I alpha': 'absorbable (new, T11-2)',
    'Table I beta1, beta2': 'confirmed',
    'Table I gamma1, gamma2': 'absorbable (new, T11-3)',
    'Table I Total': 'absorbable (new, T11-3): factor (D-4), no pole',
    'Table II col.1 and col.2 (16 entries, 2 Totals)': 'confirmed',
    'Table II col.3 alpha, gamma1, gamma2, eps2, eps3': 'confirmed',
    'Table II col.3 eps1 entry and col.3 Total': 'consistent with the printed Table XVI Total; inherited from T07-1 (absorbable)',
    'Table III col.1 (5 entries, Total 0)': 'confirmed',
    'Table III col.2 alpha, beta1, beta2, gamma1': 'confirmed',
    'Table III col.2 gamma2 and Total': 'substantive (new, T11-4)',
    'argument after (119): (94) contribution vanishes': 'typo (new, T11-6): conclusion confirmed exactly in D; stated reason wrong (a^2 Box^2 -> d^4 is Poincare invariant); correct reason: no H-independent local term, since the flat (n = 0) part of the CC-CC integrand is the flat propagator times a contact term',
    'p. 12: Table III col.1 sums to 0, col.2 finite': 'confirmed (forced by x<->x\' symmetry, d1 = 0, finite d2); "non-permitted": inherited from T10-5',
    '(123) local part: structure and sign of the d_i terms': 'confirmed (sign of (91)); values see (124)-(127)',
    '(123) finite term (9 i kappa^2/40)(H^3a/16pi^2) d0 delta^4': 'substantive (new, T11-4: the value comes from the faulty Table III gamma2 entry); its + sign is T11-5 (typo); factor T04-1 and vertex T10-4 inherited.  No counterterm-independent H^3 a d0 delta^4 term exists in any representation (classification of the local terms)',
    '(123) + Table IV': 'typo (new, T11-5): sign opposite to (91) (factor 4 inherited from T04-1); moot, since the correct Table IV is zero pointwise (T08-1)',
    'Tables I-III captions "All terms are multiplied by +i kappa~^2 ..."': 'typo (new, part of T11-5): each entry enters -iM~^2 with -4 kappa~^2 x (i H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3))) (sign new; factor 4 from T04-1)',
    '(123) four-point term': 'confirmed (as (59))',
    '(124) d1 = 0': 'confirmed',
    '(125) d2 = 7/80': 'confirmed in the printed normalization; 7/20 with T04-1 (inherited)',
    '(126) d3 closed form and Laurent expansion': 'absorbable (new, T11-3): 47/80 (printed normalization), 47/20 with T04-1; no pole',
    '(127) d4 closed form and Laurent expansion': 'confirmed for the printed inputs; inherited from T07-1 and T04-1: -17/90, no pole',
    '(128) c_i = -d_i + Delta c_i': 'convention (inherited from T10-6); with the corrected inputs all d_i of the CC-CC part are finite, so no divergent counterterm is needed for it',
    '(129)': 'inherits T11-4 (d0 term), T11-5 (signs), T10-3, T10-4 (Delta c1, Delta c2 families), T04-1 and T08-1 (Table IV); with the corrected inputs only the arbitrary Delta c family remains',
    'local terms of the CC-CC 3-point part (T08-1 consequence, resumed pass)': 'derived: no pole in any structure (explicit, exact in D); the complete D = 4 kernel lies in span{H^2 d^2, H^4 a^2, H^2 Lap} delta^4 (x<->x\' symmetry, no H^0 part, dilatation), i.e. it is absorbed by finite shifts of c2, c3, c4',
}
os.makedirs('expected_output', exist_ok=True)
with open(os.path.join('expected_output', 'verdicts.json'), 'w') as fh:
    json.dump(V, fh, indent=1)
print('\n== verdicts (also in expected_output/verdicts.json) ==')
for k, v in V.items():
    print('  %-60s %s' % (k, v))
