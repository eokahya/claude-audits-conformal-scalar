"""
check_tables_vs_printed.py -- T25: the printed targets against (i) the step check from the printed Totals and
(ii) the corrected results (sequential pass).  Used only after the derivation.

Checks
  (A) (158): the printed braces against the beta1 row from the printed Table XXII Total ("H^4 a" vs H^4 a^2), and
      the corrected beta1 row (R2).
  (B) Tables VII-IX, every entry: step-derived (printed Totals; and with +304 in the Table XXV Total) minus printed.
  (B') diagnoses of the differing entries: beta2 H^2a^2Box with the sign of the n = 2-D/2 term of (149) flipped;
      gamma2 H^2a^2Box with (D^2+4D+2) in place of (D^2+6D-2) in the (1/y)^(D-1) coefficient.
  (C) Totals: printed row sums vs printed Totals; step-derived Totals; search over {printed, derived} choices of
      the differing entries (and an overall sign) reproducing each printed Total.
  (D) gamma2 entries vs candidate Table XXV Totals (quadratic D^2+6D-2 or D^2+4D+2; constant -304 or +304).
  (E) (160)-(164): printed brackets vs (kappa~/kappa)^2 x printed Table Totals and vs the step-derived brackets.
  (F) residues of d1..d6 at D = 4: printed; printed x 8(D-1)/(D-2) (T18-1 only); step-derived x 8(D-1)/(D-2);
      corrected (R2 and complete R3 bookkeeping).
Expected: see expected_output/check_tables_vs_printed.txt (the differences are the findings of T25).
Runtime: about 30 s.
Run:  python3 check_tables_vs_printed.py
"""
import itertools
import sympy as sp

import printed_inputs as PI
import printed_targets as PT
import derived as DV
import t25lib as L

D = L.D
KM = PT.KEYMAP


def s(e):
    return sp.factor(sp.simplify(e))


def main():
    res = DV.assemble(DV.variant_inputs('printed'))
    res304 = DV.assemble(DV.variant_inputs('printed_XXV_plus304'))
    cor = DV.assemble(DV.variant_inputs('corrected'))
    r3 = DV.assemble(DV.variant_inputs('R3_full'))

    print('(A) (158), braces of -(i H^(D-4)/(4pi)^(D/2)) Gamma(D/2-1)/((D-4)(D-3)) {...} delta')
    for pk, pv in PT.EQ158_BRACES.items():
        k = KM[pk]
        v = res['eq158'].get(k, 0)
        print('   %-14s step-derived %-26s printed %-26s difference %s' % (pk, v, s(pv), s(v - pv)))
    print('   -> coefficients agree; "H^4 a" must read H^4 a^2.  Second line of (158): the 1/y term lacks the H^2 of beta1.')
    print('   corrected beta1 row (R2 Total (D-6)(D-1)/4 instead of -(D-1)/2), braces:', cor['eq158'])
    print('   ratio corrected/printed braces:', {k: s(v / res['eq158'][k]) for k, v in cor['eq158'].items()})

    print('(B) Tables VII-IX entries: step-derived - printed  [with +304 in Table XXV in brackets]')
    for col, ent in PT.PRINTED_ENTRIES.items():
        k = KM[col]
        print('   column %s (%s)' % (col, k))
        for X, pv in ent.items():
            dv = res['rows'][X][k]
            dv3 = res304['rows'][X][k]
            print('      %-7s derived %-58s printed %-58s derived-printed = %-24s [%s]'
                  % (X, dv, s(pv), s(dv - pv), s(dv3 - pv)))
    print('   column H3a_d0 = S6 (not tabulated in Paper B; T10-4/5):')
    for X in res['rows']:
        if res['rows'][X]['S6'] != 0:
            print('      %-7s %s' % (X, res['rows'][X]['S6']))
    print('      Total   %s   (= %s at D=4)' % (res['totals']['S6'], res['totals']['S6'].subs(D, 4)))

    print("(B') diagnoses")
    P, Q = res['P']['beta2'][1], res['P']['beta2'][0]
    n0, n2 = -D / 2, 2 - D / 2
    c = lambda n: -2 * n * (3 * n + D - 1)          # H^2 a^2 Box coefficient of B2(n) from (149)
    flipped = s(P * (c(n0) - c(n2)) + 2 * Q)
    print('   beta2 H^2a^2Box with the n = 2-D/2 term of (149) sign-flipped: %s ; printed %s ; equal: %s'
          % (flipped, s(PT.TABLE_VIII_H2A2BOX['beta2']), sp.simplify(flipped - PT.TABLE_VIII_H2A2BOX['beta2']) == 0))
    p_alt = (D**2 + 4 * D + 2) * (D / 2 - 1)**2 / 8
    inp = DV.variant_inputs('printed')
    inp['totals']['gamma2'][1] = p_alt
    g2 = L.row('gamma2', inp['totals']['gamma2'])
    print('   gamma2 H^2a^2Box with (D^2+4D+2) in the (1/y)^(D-1) coefficient: %s ; printed %s ; equal: %s'
          % (g2['S2'], s(PT.TABLE_VIII_H2A2BOX['gamma2']), sp.simplify(g2['S2'] - PT.TABLE_VIII_H2A2BOX['gamma2']) == 0))
    print('     (the same change would alter the Table VII gamma2 entry: %s vs printed %s)'
          % (g2['S3'], s(PT.TABLE_VII['gamma2'])))

    print('(C) Totals')
    for col, ent in PT.PRINTED_ENTRIES.items():
        k = KM[col]
        prs = s(sum(ent.values()))
        pt = s(PT.PRINTED_TOTALS[col])
        dt, dt3 = res['totals'][k], res304['totals'][k]
        print('   column %s' % col)
        print('      printed Total            %s' % pt)
        print('      printed row sum          %s' % prs)
        print('      step-derived Total       %s   [+304: %s]' % (dt, dt3))
        print('      printed Total - printed row sum = %s ; ratio = %s' % (s(pt - prs), s(pt / prs) if prs != 0 else 'n/a'))
        print('      printed Total - derived Total   = %s ; (+304 variant: %s)' % (s(pt - dt), s(pt - dt3)))
        diffs = [X for X in ent if sp.simplify(ent[X] - res['rows'][X][k]) != 0]
        found = []
        for choice in itertools.product([0, 1], repeat=len(diffs)):
            tot = 0
            for X in ent:
                tot += ent[X] if (X in diffs and choice[diffs.index(X)] == 1) else res['rows'][X][k]
            for sg in (1, -1):
                if sp.simplify(sg * tot - pt) == 0:
                    found.append((sg, [diffs[i] for i in range(len(diffs)) if choice[i] == 1]))
        print('      (overall sign, entries taken as printed) reproducing the printed Total:', found)

    print('(D) gamma2 entries vs candidate Totals of Table XXV')
    for quad in (D**2 + 6 * D - 2, D**2 + 4 * D + 2):
        for c0 in (-304, 304):
            inp = DV.variant_inputs('printed')
            inp['totals']['gamma2'] = {1: quad * (D / 2 - 1)**2 / 8,
                                       2: (D - 2) * (D**4 - 3 * D**3 + 4 * D**2 - 212 * D + c0) / 256}
            r = L.row('gamma2', inp['totals']['gamma2'])
            m7 = sp.simplify(r['S3'] - PT.TABLE_VII['gamma2']) == 0
            m8 = sp.simplify(r['S2'] - PT.TABLE_VIII_H2A2BOX['gamma2']) == 0
            print('   quadratic %-14s constant %+d : Table VII gamma2 %s ; Table VIII gamma2 %s'
                  % (quad, c0, 'reproduced' if m7 else 'not reproduced', 'reproduced' if m8 else 'not reproduced'))

    print('(E) (160)-(164) brackets (printed weight (kappa~/kappa)^2)')
    w = PI.KAPPA_TILDE_OVER_KAPPA**2
    for i in range(1, 6):
        col = PT.D_STRUCT[i]
        from_tab = s(w * PT.PRINTED_TOTALS[col])
        pb = s(PT.D_BRACKET[i])
        db = res['d'][i]['bracket']
        print('   d%d: printed bracket %s' % (i, pb))
        print('       (kappa~/kappa)^2 x printed Table Total = %s ; printed/this = %s' % (from_tab, s(pb / from_tab)))
        print('       step-derived bracket = %s ; printed/derived = %s' % (db, s(pb / db)))
        print('       step-derived bracket (+304) = %s ; printed/derived = %s' % (res304['d'][i]['bracket'],
                                                                              s(pb / res304['d'][i]['bracket'])))

    print('(F) residues of d_j at D = 4 (units H^(D-4)/(4pi)^(D/2)/(D-4))')
    conv = 8 * (D - 1) / (D - 2)
    print('   %-4s %-12s %-22s %-24s %-14s %-14s' % ('', 'printed', 'printed x 8(D-1)/(D-2)', 'step-derived x 8(D-1)/(D-2)',
                                                    'corrected R2', 'corrected R3'))
    for i in range(1, 7):
        if i <= 5:
            pr = sp.limit(sp.gamma(D / 2) * PT.D_BRACKET[i] / (D - 3), D, 4)
            prc = sp.limit(sp.gamma(D / 2) * PT.D_BRACKET[i] * conv / (D - 3), D, 4)
        else:
            pr, prc = 'absent', 'absent'
        st = sp.limit(sp.gamma(D / 2) * res['d'][i]['bracket'] * conv / (D - 3), D, 4)
        print('   d%-3d %-12s %-22s %-24s %-14s %-14s' % (i, pr, prc, st, cor['d'][i]['residue'], r3['d'][i]['residue']))


if __name__ == '__main__':
    main()
