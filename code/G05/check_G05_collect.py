"""
check_G05_collect.py -- G05 part (c): global divergence and counterterm consistency test.

Purpose
  Collect every local (delta-function) term of the complete one-loop rescaled-frame self-mass, printed and
  corrected (g05_sources.py), in the basis S1..S9 and ln(aa') x S_j, and test:
    (c1) x<->x' symmetry of every row and every source (exact in D);
    (c2) source-by-source pole and finite parts;
    (c3) the TOTAL pole part against the allowed counterterm span of part (a): leftover = pole parts of
         Phi5..Phi9; decomposition into the three de Sitter invariant images V[I1], V[I2], V[I3] and the
         gauge-induced V[N3] = H^2 Lap; the kinetic shift-symmetry constraint Res d3^K = 0; local ln(aa');
    (c4) d5 = 2(D-2) d1 (B (173), C (42)) at the pole and at finite level;
    (c5) the finite remainders that are not of counterterm form: A's 9/40 H^3 a d0 term, B's local ln(aa')
         line, the R2 finite S7, S9 terms; and what the PRINTED counterterm vertex B (133) would leave.
Equations: printed sources listed in g05_sources.py (A (59), Tables I-III, (123)-(127); B (57), (64)-(67), (72),
  (151), (152)-(170), Tables III-V, VII-IX, (158); C (34)-(39) = E (1)-(5)); corrected: ledger outputs of T03,
  T11, T13, T15, T16-14, T19-3, T18-6, T23, T25 (and T27, T28 for the comparison of the totals).
Method: exact sympy; Laurent data at D = 4 + eps with K = H^(D-4)/(4 pi)^(D/2) unexpanded; residues in units of
  K/(D-4), finite parts in units of K (gamma_E terms shown separately where present).
Expected result: corrected: every source symmetric, total pole in the allowed span (Phi5 = Phi6 = 0 exactly in D,
  no S7-S9 or ln(aa') pole), residues (-1/3, 23/3, 0, -38/3, -4/3, 50/3), no local ln(aa') at D = 4, no finite
  non-counterterm term except the R2 bookkeeping terms d7, d9.  Printed: B (165) and C (34) lack the H^3 a d0 pole
  required by symmetry (leftover Phi6 = 245/18 resp. 128/9, units K/(D-4)); A's 9/40 = 7/40 (absorbed by the
  correct c2 vertex) + 1/20 (Table III gamma2 entry error).
Runtime: about 2-3 min.
"""
import time
import sympy as sp
from g05lib import (D, Pc, gE, S_NAMES, S_TEX, Phi, Phi_sym, laurent, to_eps, fmt, Gm as G, Rr as R, W as w)
import g05_sources as S

t0 = time.time()
eps = sp.Symbol('epsilon')


def lr(e):
    """(residue, finite rational part, gamma coefficient) at D = 4."""
    e = sp.sympify(e)
    if e == 0:
        return (0, 0, 0)
    if not e.has(D) and not e.has(Pc):
        fin = sp.expand(e)
        return (0, fin.coeff(gE, 0), fin.coeff(gE, 1))
    r, f = laurent(e)
    f = sp.expand(f)
    return (sp.nsimplify(r), sp.nsimplify(f.coeff(gE, 0)), sp.nsimplify(f.coeff(gE, 1)))


def ff(f_, g_):
    """finite part with the gamma_E coefficient shown separately and signed."""
    if g_ == 0:
        return '%s' % f_
    return '%s %s %s gE' % (f_, '+' if g_ > 0 else '-', abs(g_))


def show_vec(lab, v, l=None, exactD=True):
    parts = []
    for nm in S_NAMES:
        if v.get(nm, 0) == 0:
            continue
        r_, f_, g_ = lr(v[nm])
        parts.append('%s: res %s, fin %s' % (nm, r_, ff(f_, g_)))
    print('  %-44s %s' % (lab, '; '.join(parts) if parts else '0'))
    if l is not None and any(l.get(nm, 0) != 0 for nm in S_NAMES):
        print('  %-44s ln(aa\') x {%s} (D=4)' % ('', ', '.join('%s: %s' % (nm, sp.nsimplify(sp.simplify(
            sp.sympify(l[nm]).subs(D, 4)))) for nm in S_NAMES if l.get(nm, 0) != 0)))


def phis(v, tag):
    out = {}
    for k_, x in Phi(v).items():
        out[k_] = lr(sp.simplify(x)) if sp.simplify(x) != 0 else (0, 0, 0)
    return out


print('=' * 110)
print('G05 part (c): global collection of local terms; units: residue of K/(D-4), finite part of K, K -> 1/(16 pi^2)')
print('convention: -i M~^2 contains + i kappa^2 sum_j d_j S_j delta^D (Paper B/C sign)')
print('=' * 110)

# ============================================================================================ (c1) rows
print('\n[c1] x<->x\' symmetry row tests (exact in D): sym5 = S5-2(D-2)S1, sym6 = S6-(D-2)S2+(D-2)^2 S1, '
      'sym9 = S9-D S7')


def rowtest(lab, rows, has_S6=None):
    for nm, r in rows.items():
        sy = Phi_sym(r)
        out = []
        for k_, x in sy.items():
            if k_ == 'sym6' and has_S6 is not None and nm not in has_S6:
                if r['S1'] != 0 or r['S2'] != 0:
                    out.append('sym6: S6 not printed (symmetric value %s)' % fmt((D - 2) * r['S2'] - (D - 2)**2 * r['S1']))
                continue
            x = sp.factor(sp.simplify(x))
            if x != 0:
                out.append('%s = %s' % (k_, x))
        print('  %-28s %-8s %s' % (lab, nm, '; '.join(out) if out else 'symmetric'))


rowtest('A Tables I-III printed', S.A_rows_printed)
rowtest('A Tables I-III corrected', S.A_rows_corr)
print('  A Table III gamma2: printed S6 - symmetric S6 =',
      fmt(S.A_rows_printed['gamma2']['S6'] - ((D - 2) * S.A_rows_printed['gamma2']['S2']
                                               - (D - 2)**2 * S.A_rows_printed['gamma2']['S1'])))
for lab, rows, tot in (('A printed', S.A_rows_printed, S.A_tot_printed), ('A corrected', S.A_rows_corr, S.A_tot_corr)):
    dif = {nm: sp.simplify(sum(r[nm] for r in rows.values()) - tot[nm]) for nm in S_NAMES}
    print('  %-28s row sums - Totals: %s' % (lab, {k_: fmt(x) for k_, x in dif.items() if x != 0} or 0))
rowtest('B Tables IV-V printed', S.BK_rows_printed, has_S6={'alpha'})
rowtest('B Tables corrected (T23)', S.BK_rows_corr)
dif = {nm: sp.simplify(sum(r[nm] for r in S.BK_rows_corr.values()) - S.BK_tot_corr[nm]) for nm in S_NAMES}
print('  %-28s row sums - Totals: %s' % ('B kinetic corrected', {k_: fmt(x) for k_, x in dif.items() if x != 0} or 0))
dif = {nm: sp.simplify(sum(r[nm] for r in S.BK_rows_printed.values()) - S.BK_tot_printed[nm]) for nm in S_NAMES
       if nm != 'S6'}
print('  %-28s row sums - Totals: %s' % ('B kinetic printed', {k_: fmt(x) for k_, x in dif.items() if x != 0} or 0))
rowtest('B Tables VII-IX printed', S.BX_rows_printed, has_S6=set())
r158 = dict(S.BX_rows_printed['beta1'])
r158['S6'] = S.BX_158['S6']
print('  beta1 with (158) S6 and Table VIII S2: sym6 =', fmt(Phi_sym(r158)['sym6']),
      '; with (158) S2 [-32(D-1)/(D-2)]: sym6 =', fmt(Phi_sym(S.BX_158)['sym6']))
dif = {nm: sp.simplify(sum(r[nm] for r in S.BX_rows_printed.values()) - S.BX_tot_printed[nm]) for nm in S_NAMES
       if nm != 'S6'}
print('  %-28s row sums - Totals: %s' % ('B cross printed', {k_: fmt(x) for k_, x in dif.items() if x != 0} or 0))
for rep in ('R3', 'R2'):
    sy = {k_: fmt(sp.simplify(x)) for k_, x in Phi_sym(S.BX_corr[rep]).items()}
    print('  B cross corrected Totals %s: %s ; S7, S8 = %s, %s' % (rep, sy, fmt(S.BX_corr[rep]['S7']),
                                                                 fmt(S.BX_corr[rep]['S8'])))

# ============================================================================================ (c2) sources
print('\n[c2] Source-by-source local terms (pole residue, finite part; ln(aa\') coefficients at D = 4):')
print(' PRINTED')
for lab, src in S.P.items():
    show_vec(lab + ' [' + src['src'] + ']', src['d'], src['l'])
print(' CORRECTED')
for lab, src in list(S.C.items()) + list(S.C_R2.items()):
    show_vec(lab + ' [' + src['src'] + ']', src['d'], src['l'])

print('\n  per-source symmetry of the pole part (Phi5, Phi6 residues) and exact-D sym6:')
for lab, src in list(S.P.items()) + list(S.C.items()) + list(S.C_R2.items()):
    if not src.get('exactD', True):
        continue
    v = src['d']
    s6 = sp.simplify(Phi_sym(v)['sym6'])
    s5 = sp.simplify(Phi_sym(v)['sym5'])
    r6, f6, g6 = lr(s6) if s6 != 0 else (0, 0, 0)
    r5 = lr(s5)[0] if s5 != 0 else 0
    note = ' [no S6 printed]' if (v['S6'] == 0 and (v['S2'] != 0 or v['S1'] != 0)) else ''
    print('  %-44s Res sym5 = %-5s sym6: res %-8s fin %-22s exact sym6 == 0: %-5s%s'
          % (lab, r5, r6, ff(f6, g6), s6 == 0, note))

# ============================================================================================ (c3) totals
print('\n[c3] Totals')


def total(srcs):
    d = {nm: 0 for nm in S_NAMES}
    l = {nm: 0 for nm in S_NAMES}
    for src in srcs:
        for nm in S_NAMES:
            d[nm] += src['d'].get(nm, 0)
            l[nm] += src['l'].get(nm, 0)
    return d, l


def invariant_coeffs(d):
    c1 = d['S1']
    c2 = d['S2'] + (D - 2) * (D - 4) / 2 * d['S1']
    c4 = d['S4'] - D * (D - 2) * d['S1']
    c3 = d['S3'] - D**2 * (D - 2)**2 / 16 * d['S1'] - D * (D - 2) / 4 * c2
    return {'V[I1]': c1, 'V[I2]': c2, 'V[I3]': c3, 'V[N3]': c4}


def report_total(lab, d, l, ledger=None):
    print('  --- ' + lab)
    show_vec('d_j', d)
    ph = phis(d, lab)
    print('    Phi5..Phi9 (residue, finite, gE):', {k_: v for k_, v in ph.items()})
    ex = {k_: (sp.simplify(x) == 0) for k_, x in Phi(d).items()}
    print('    Phi5..Phi9 vanish identically in D:', ex)
    if all(lr(x)[0] == 0 for x in Phi(d).values()):
        ic = invariant_coeffs(d)
        print('    pole part = (K/(D-4)) x [%s]' % ', '.join('%s %s' % (lr(c)[0], k_) for k_, c in ic.items()))
    lnv = {nm: sp.nsimplify(sp.simplify(sp.sympify(l[nm]).subs(D, 4))) for nm in S_NAMES if l[nm] != 0}
    print('    local ln(aa\') at D=4:', lnv if lnv else 0, '; exact-D:',
          {nm: fmt(l[nm]) for nm in S_NAMES if l[nm] != 0} or 0)
    if ledger:
        print('    comparison with', ledger)


# printed totals
for lab in ('B final (165) first forms', 'B final (165) second forms', 'C final (34)'):
    report_total('PRINTED ' + lab, S.P[lab]['d'], S.P[lab]['l'])
print('    (B, C print no H^3 a d0 = S6 term at all; Phi6 is then -(D-2)[d2-(D-2)d1].)')

# S6 poles visible in B's intermediate equations but not collected
s6_items = {'(57)': S.P['B K4pt (57)']['d']['S6'], '(67)': S.P['B K3loc (64)-(67)']['d']['S6'],
            '(151) alpha': S.P['B Ktab (151) alpha S6']['d']['S6'], '(158) beta1': S.P['B Xtab (158) beta1 S6']['d']['S6']}
tot6 = 0
for k_, x in s6_items.items():
    r_ = lr(x)[0]
    tot6 += r_
    print('    printed S6 pole in %-12s residue %s' % (k_, r_))
print('    sum of the printed, uncollected S6 poles:', tot6, '(other table rows: S6 not printed)')
imp_K = G * (D - 2) * S.BK_tot_printed['S2']
imp_X = w**2 * G * (D - 2) * (S.BX_tot_printed['S2'] - (D - 2) * S.BX_tot_printed['S1'])
print('    S6 that symmetry implies for the printed Tables III-V / VII-IX Totals: residues', lr(imp_K)[0], lr(imp_X)[0])
restored = {nm: 0 for nm in S_NAMES}
for lab in ('B K4pt (57)', 'B K3loc (64)-(67)', 'B Ktab Tables III-V', 'B Xtab Tables VII-IX'):
    for nm in S_NAMES:
        restored[nm] += S.P[lab]['d'][nm]
restored['S6'] += imp_K + imp_X
print('    printed B with every S6 restored (tables completed by symmetry): Res Phi6 =',
      lr(sp.simplify(Phi(restored)['Phi6']))[0], '(from (57): %s)' % lr(sp.simplify(Phi_sym(S.P['B K4pt (57)']['d'])['sym6']))[0])

# corrected totals
corr_R3 = [S.C[k_] for k_ in S.C]
dR3, lR3 = total(corr_R3)
report_total('CORRECTED total (A + kinetic + cross R3), incl. the 4-point constant of T03', dR3, lR3,
             'T27 (1) residues (-1/3, 23/3, 0, -38/3, -4/3, 50/3); T28 (2) finite (R3+A V5, without 4-point)')
for nm in S_NAMES:
    if dR3[nm] == 0:
        continue
    r_, f_, g_ = lr(dR3[nm])
    f_no4 = f_ - (2 if nm == 'S3' else 0)
    okr = (r_ == S.LEDGER_RES.get(nm, 0))
    okf = (f_no4 == S.LEDGER_FIN_T28.get(nm, f_no4))
    print('     %s: residue %-7s (ledger %s) finite w/o 4-pt %-10s (T28 %s) gE %s (= -res/2: %s)'
          % (nm, r_, S.LEDGER_RES.get(nm, 0), f_no4, S.LEDGER_FIN_T28.get(nm, '-'), g_, g_ == -r_ / 2))
corr_R2 = [S.C[k_] for k_ in S.C if 'cross' not in k_ and 'Xtab' not in k_ and 'Xloc' not in k_] + list(S.C_R2.values())
dR2, lR2 = total(corr_R2)
report_total('CORRECTED total, cross in R2 bookkeeping', dR2, lR2)

# kinetic sector alone: shift symmetry
dK, lK = total([S.C['B K4pt (T13)'], S.C['B K3add (T16-14)'], S.C['B K3log (T15)'], S.C['B Ktab (T23)']])
print('\n  kinetic sector (shift symmetric: no S3 pole allowed): corrected Res d3 =', lr(dK['S3'])[0],
      '; printed B (155) first form Res d3 =', lr(S.P['B kinetic (152)-(157)']['d']['S3'])[0])
for nm in ('S2', 'S3', 'S4', 'S6'):
    r_, f_, g_ = lr(dK[nm])
    print('     kinetic corrected %s: residue %s, finite %s' % (nm, r_, ff(f_, g_)))
print('     (T23 (5): d2 = 9/eps + 143/6 - 9gE/2; d3 = 265/6; d4 = -10/eps - 71/3 + 5gE; d6 = 18/eps + 170/3 - 9gE)')

# ============================================================================================ (c4) d5 = 2(D-2) d1
print('\n[c4] d5 = 2(D-2) d1  (B (173), C (42)):')
cases = {'B (166),(170) first forms': S.P['B final (165) first forms']['d'],
         'B (166),(170) second forms': S.P['B final (165) second forms']['d'],
         'C (35),(39) = E (1),(5)': S.P['C final (34)']['d'],
         'printed A (Tables II, III)': S.P['A3pt Tables I-III [caption sign]']['d'],
         'printed kinetic (Tables IV, V)': S.P['B Ktab Tables III-V']['d'],
         'printed cross (Tables VIII, IX)': S.P['B Xtab Tables VII-IX']['d'],
         'corrected total (R3)': dR3, 'corrected total (R2)': dR2}
for lab, v in cases.items():
    x = sp.simplify(v['S5'] - 2 * (D - 2) * v['S1'])
    if x == 0:
        print('  %-34s d5 - 2(D-2) d1 = 0 identically in D' % lab)
    else:
        print('  %-34s d5 - 2(D-2) d1: residue %s, finite %s; O(eps) remainder %s' % (
            lab, *lr(x)[:2], sp.simplify(sp.series(to_eps(x), eps, 0, 1).removeO())))

# ============================================================================================ (c5) finite remainders
print('\n[c5] Finite remainders that are not of counterterm form')
X2 = w**2 * G * S.A_tot_printed['S2']
X6 = w**2 * G * S.A_tot_printed['S6']
print('  A printed: X2 = w^2 G T2 -> %s, X6 = w^2 G T6 -> %s (units K, caption sign)'
      % (sp.nsimplify(lr(X2)[1]), sp.nsimplify(lr(X6)[1])))
print('    X6 = (D-2) X2 + excess; (D-2) X2 -> %s ; excess = w^2 G * 12(D-4)(D+2)/((D-2)(D+1)) -> %s'
      % (sp.nsimplify(lr((D - 2) * X2)[1]),
         sp.nsimplify(lr(w**2 * G * 12 * (D - 4) * (D + 2) / ((D - 2) * (D + 1)))[1])))
for lab in ('A3pt Tables I-III [caption sign]', 'A3pt Tables I-III [A(123)/C(34) signs]'):
    print('    counterterm-independent Phi6 (finite) with %-24s: %s' % (lab.split('[')[1][:-1],
                                                                       sp.nsimplify(lr(Phi(S.P[lab]['d'])['Phi6'])[1])))
print('    ... with A\'s printed entries in the corrected normalization -4 w^2 G (T04-1, T11-5):',
      sp.nsimplify(lr(Phi({nm: -4 * w**2 * G * S.A_tot_printed[nm] for nm in S_NAMES})['Phi6'])[1]))
print('    ... corrected (T11 entries, -4 w^2 G): Phi6 == 0 identically:',
      sp.simplify(Phi(S.C['A3pt (T11)']['d'])['Phi6']) == 0)
print('    printed c2 vertex A (95) (S2 only): the non-removable S6 coefficient is X6 itself = 9/40')
print('  B/C local ln(aa\') line (units K, D = 4): printed (152)/(165)/(174), C (34)/(43):',
      {nm: S.B_ln_line[nm] for nm in S_NAMES if S.B_ln_line[nm] != 0})
sumP = {nm: sp.sympify(S.P['B K4pt (57)']['l'][nm] + S.P['B K3log (72)']['l'][nm]) for nm in S_NAMES}
print('    printed inputs (57) + (72):', {nm: v for nm, v in sumP.items() if v != 0}, '(= 2 x the printed line, T23-4)')
lnK = {nm: sp.factor(sp.simplify(S.C['B K4pt (T13)']['l'][nm] + S.C['B K3log (T15)']['l'][nm])) for nm in S_NAMES}
print('    corrected (T13 + T15, re-derived in part b), exact in D:', {nm: v for nm, v in lnK.items() if v != 0},
      '-> D = 4:', {nm: v.subs(D, 4) for nm, v in lnK.items() if v != 0})
print('    tied non-log S3 (T13 + T15):', fmt(S.C['B K4pt (T13)']['d']['S3'] + S.C['B K3log (T15)']['d']['S3']),
      '-> D = 4:', sp.simplify((S.C['B K4pt (T13)']['d']['S3'] + S.C['B K3log (T15)']['d']['S3']).subs(D, 4)))
for rep in ('R2',):
    d7 = G * S.BX_corr[rep]['S7']
    d9 = G * S.BX_corr[rep]['S9']
    print('  cross %s bookkeeping: d7 -> %s, d9 -> %s (finite; S9 = D S7 symmetric; flat-Lorentz violating; '
          'compensated by the R2 Table X, absent in R3)' % (rep, lr(d7)[:2], lr(d9)[:2]))
print('  4-point constant (A (59) = T03): S3 = 2 (units K), absorbed by Delta c3 in both columns.')
# printed counterterm vertex B (133): S6 not removable
print('\n  With the PRINTED c2 vertex B (133) = S2 (no S6 image): every S6 pole is left over.')
print('    corrected total d6 residue', lr(dR3['S6'])[0], '-> leftover', lr(dR3['S6'])[0],
      '(T27 (2): 50/3); printed explicit S6 poles', tot6)

# ============================================================================================ summary
print('\n[summary] two columns (residues in K/(D-4); ln coefficients in K at D = 4)')
rows = []
pB = S.P['B final (165) first forms']['d']
pC = S.P['C final (34)']['d']
for nm in S_NAMES[:6]:
    rows.append((nm, lr(pC[nm])[0], lr(pB[nm])[0], lr(dR3[nm])[0]))
print('  %-4s %-12s %-12s %-12s' % ('', 'printed C', 'printed B', 'corrected'))
for r_ in rows:
    print('  %-4s %-12s %-12s %-12s' % r_)
print('  Phi6 %-12s %-12s %-12s' % (lr(Phi(pC)['Phi6'])[0], lr(Phi(pB)['Phi6'])[0], lr(Phi(dR3)['Phi6'])[0]))
print('\nruntime %.1f s' % (time.time() - t0))
