"""check_G10b_resulttables.py -- G10 part (b): C Tables VIII-X recomputed from Tables I-III, with explicit weights.

Purpose / equations checked
    Every row of C Tables VIII, IX, X (rows of Tables I-III without nabla^2), their Totals, (E1), (E2),
    by the rule of (55)/(E2):
        entry = nu * c * a^(p-2) Dop^N S_K[f],   (p, K) = (3, 3) for (aa')^3,
                                                (4, 2) + (2, 4) for (aa')^2(a^2+a'^2),
    Dop = Box/H^2 at k = 0 = -(a^2 d_a^2 + 4 a d_a) (C (47) with (54)).  S_K comes from G10's light-cone
    engine (route L, check_G10a) -- the printed Tables IV-VII are NOT used.  The coupling-ratio weights
    nu are explicit: printed reading (1/144, 1, 1/12); raw (1, 1, 1); corrected ledger (-1/36, 1, 1/12).
    Then the same rule on OUR corrected inputs (corrected_G10.py): Totals of VIII'-X' and the complete
    late-time source through O(a^-2), all representations.

Method
    Exact sympy series in 1/a with La = ln a, through a^-2 after multiplication.  Paper format = the
    coefficients of a ln a and a; the rest of each row ('0' in the print) is reported separately.
    An independent closed-formula check: nu 2^N a[-alpha ln a + (3 + N/2) alpha - beta] (rows (aa')^2(a^2+a'^2)).

Expected result
    Printed rows reproduced except VIII row 7 (ln a coefficient), IX row 7, X rows 7 and 8 and the IX and X
    Totals (ledger T31-1..T31-6); VIII entries include 1/144, X entries are raw (T31-8).  Corrected: every
    Total has zero a ln a, a, ln^2 a and ln a coefficients; constants -265/6 (II' R), 5/2 (II' canonical),
    0 (III' canonical, R3), 797/72 (III' R2), with nu included.  Final line 'G10b: ALL CHECKS PASSED'.
Runtime ~ 15 s.
"""
import sympy as sp
import g10_engine as G
import printed_G10 as P
import corrected_G10 as CI

a, La = G.a, G.La
R = sp.Rational
ok = True

from g10_tables import (S, DopN, PK, row_value, pair_value, paper_format, nonfalling, closed_formula,
                        printed_rows)


print('== (b1) rows of C Tables VIII-X from the printed Tables I-III (G10 engine, printed Tables IV-VII unused) ==')
TABS = [('VIII', 'I', P.TABLE_I, P.TABLE_VIII, P.TOTAL_VIII), ('IX', 'II', P.TABLE_II, P.TABLE_IX, P.TOTAL_IX),
        ('X', 'III', P.TABLE_III, P.TABLE_X, P.TOTAL_X)]
derived_totals = {}
mismatch = []
for tname, src, tab, prows, ptot in TABS:
    rows = printed_rows(tab)
    print('\n-- Table %s (from Table %s); entries raw (nu = 1); printed/raw ratio diagnoses the implicit weight --'
          % (tname, src))
    totA = totB = 0
    totrest = 0
    for i, (lab, p, N, coef) in enumerate(rows):
        val = row_value(p, N, coef)
        A, B, rest = paper_format(val)
        totA += A; totB += B; totrest += rest
        if p == 22:
            cf = closed_formula(N, coef.get('L', 0), coef.get('W', 0))
            ok &= (cf == (A, B))
        pr = prows[i]
        nf = nonfalling(rest)
        if pr is None:
            status = 'printed 0; our a ln a, a coefficients (%s, %s); non-falling rest: %s' % (A, B, nf)
            ok &= (A == 0 and B == 0)
        else:
            w = P.W_PRINTED_READING[src]
            match_w = (pr == (w*A, w*B))
            match_raw = (pr == (A, B))
            status = 'raw a[%s La + %s]; x%s: a[%s La + %s]; printed a[%s La + %s] -> %s' % (
                A, B, w, w*A, w*B, pr[0], pr[1],
                'MATCH (weighted)' if match_w and w != 1 else 'MATCH (raw)' if match_raw else 'DIFFERS')
            if not (match_w or match_raw):
                mismatch.append((tname, i + 1))
        print('  row %d %-30s %s' % (i + 1, lab, status))
    w = P.W_PRINTED_READING[src]
    derived_totals[tname] = (totA, totB)
    tag_w = (ptot == (w*totA, w*totB))
    tag_r = (ptot == (totA, totB))
    if not (tag_w or tag_r):
        mismatch.append((tname, 'Total'))
    rowsum = [sum(r[k] for r in prows if r is not None) for k in (0, 1)]
    print('  Total: raw a[%s La + %s]; x%s: a[%s La + %s]; printed a[%s La + %s] -> %s' % (
        totA, totB, w, w*totA, w*totB, ptot[0], ptot[1],
        'MATCH (weighted)' if tag_w and w != 1 else 'MATCH (raw)' if tag_r else 'DIFFERS'))
    print('  printed rows summed: a[%s La + %s]  (printed Total - printed row sum = (%s, %s))' % (
        rowsum[0], rowsum[1], ptot[0] - rowsum[0], ptot[1] - rowsum[1]))
    print('  complete non-falling source from these rows (raw, beyond paper format): %s'
          % sp.collect(nonfalling(totrest), La))

print('\n  rows/Totals differing from the print:', mismatch)
expected_mismatch = [('VIII', 7), ('IX', 7), ('IX', 'Total'), ('X', 7), ('X', 8), ('X', 'Total')]
ok &= (mismatch == expected_mismatch)

print('\n== (b2) diagnosis of the differing printed entries (variants) ==')
# VIII row 7 with weight 1/144: alpha = 36, beta = -51/2, N = 1
A7, B7 = closed_formula(1, 36, R(-51, 2))
print('  VIII row 7: derived a[%s La + %s] (x1/144); printed -101/24 = 2 x (-101/48): %s'
      % (R(A7, 144), R(B7, 144), R(-101, 24) == -2*R(101, 48)))
# IX row 7 printed vs N'=2 with beta -> -beta
v = closed_formula(2, R(1, 3), -R(5, 6))
print('  IX row 7: derived', closed_formula(1, R(1, 3), R(5, 6)), '; N=2 rule with beta->-beta gives', v,
      '; printed', P.TABLE_IX[6])
ok &= (v == P.TABLE_IX[6])
v = closed_formula(2, 178, -26)
print('  X row 7: derived', closed_formula(1, 178, -26), '; N=2 rule gives', v, '; printed', P.TABLE_X[6])
ok &= (v == P.TABLE_X[6])
v = closed_formula(0, -256, -66)
print('  X row 8: derived', closed_formula(0, -252, -66), '; alpha=-256 gives', v, '; printed', P.TABLE_X[7])
ok &= (v[1] == P.TABLE_X[7][1])
rs = [P.TABLE_X[4], P.TABLE_X[5], closed_formula(2, 178, -26), closed_formula(0, -256, -66)]
print('  X Total printed = rows 5, 6 + row 7 (N=2) + row 8 (alpha=-256):',
      (sum(r[0] for r in rs), sum(r[1] for r in rs)) == P.TOTAL_X)
ok &= (sum(r[0] for r in rs), sum(r[1] for r in rs)) == P.TOTAL_X

print('\n== (b3) Appendix E ==')
e1_3 = G.truncate(R(1, 3)*a*DopN(S(3, 'L'), 3), 0)
e1_2 = G.truncate(R(1, 3)*a*DopN(S(3, 'L'), 2), 0)
e1_3 = nonfalling(e1_3); e1_2 = nonfalling(e1_2)
print('  (E1) with Box^3/H^2 = H^4 Dop^3:', e1_3)
print('       with Dop^2 (as printed)    :', e1_2, ' printed:', P.E1, ' equal:', sp.simplify(e1_2 - P.E1) == 0)
ok &= sp.simplify(e1_2 - P.E1) == 0
e2 = row_value(22, 3, {'L': R(-1, 6)})
A, B, rest = paper_format(e2)
print('  (E2):', (A, B), ' printed', P.E2, ' equal:', (A, B) == P.E2, '; remainder through O(a^-2):', rest)
ok &= (A, B) == P.E2

print('\n== (b4) OUR corrected inputs (ledger baseline): Tables VIII\'-X\' and the complete late-time source ==')
const = {}
for src, tabs in (('I', CI.TABLE_I), ('II', CI.TABLE_II), ('III', CI.TABLE_III)):
    nu = CI.NU[src]
    for rep, rows in tabs.items():
        tot = 0
        lines = []
        for (lab, p, N, coef) in rows:
            val = row_value(p, N, coef)
            A, B, rest = paper_format(val)
            lines.append('    %-30s a[%s La + %s] (nu incl.)' % (lab, nu*A, nu*B) if (A or B) else
                         '    %-30s 0 in paper format' % lab)
            tot += val
        pv, pair_ok = pair_value(rows)
        ok &= pair_ok
        tot = sp.expand(nu*(tot + pv))
        A, B, rest = paper_format(tot)
        nf = nonfalling(rest)
        cst = nf.subs(La, 0) if not nf.has(La) else None
        clean = (A == 0 and B == 0 and not nf.has(La))
        ok &= clean
        const[(src, rep)] = cst
        print('  Table %s\' %-9s (nu = %s): Total a[%s La + %s]; complete source through O(a^-2) = %s'
              % (src, rep, nu, A, B, sp.collect(rest, La)))
        for ln_ in lines:
            print(ln_)
exp_const = {('II', 'R'): R(-265, 6), ('II', 'canonical'): R(5, 2), ('III', 'canonical'): 0, ('III', 'R3'): 0,
             ('III', 'R2'): R(797, 72)}
for k, v in exp_const.items():
    ok &= (const[k] == v)
print('  constants (nu included):', {('%s %s' % k): v for k, v in const.items()})
print('  Table I\' constants raw (nu = 1): V5 %s, V5b %s' % (const[('I', 'V5')]/CI.NU['I'], const[('I', 'V5b')]/CI.NU['I']))

print('\n== (b5) pairing with the local H^4 a^2 delta^4 terms (ledger values) -> regulated constant source ==')
tot_k = const[('II', 'R')] + CI.LOCAL_D3[('II', 'R')]
tot_k2 = const[('II', 'canonical')] + CI.LOCAL_D3[('II', 'canonical')]
tot_c = const[('III', 'R2')] + CI.LOCAL_D3[('III', 'R2')]
tot_c3 = const[('III', 'R3')] + CI.LOCAL_D3[('III', 'R3')]
print('  kinetic: R %s, canonical %s;  cross: R2 %s, R3 %s' % (tot_k, tot_k2, tot_c, tot_c3))
ok &= (tot_k == 0 and tot_k2 == 0 and tot_c == tot_c3 == R(-5, 3))
# Paper A: the ledger's pairing (T31 (4)) uses the constant with nu_I = -1/36 included
for rep in ('V5', 'V5b'):
    craw = const[('I', rep)]/CI.NU['I']
    print('  Paper A %s: local d3 %s + Table I\' constant (nu = -1/36 incl.) %s = %s   [raw constant %s]'
          % (rep, CI.LOCAL_D3[('I', rep)], const[('I', rep)], CI.LOCAL_D3[('I', rep)] + const[('I', rep)], craw))
    ok &= (CI.LOCAL_D3[('I', rep)] + const[('I', rep)] == R(1, 3))

print('\nG10b: ALL CHECKS PASSED' if ok else '\nG10b: FAILURES')
