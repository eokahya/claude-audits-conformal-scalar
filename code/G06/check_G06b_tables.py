"""
check_G06b_tables.py -- G06 part (b): the short-distance (flat-space) limit of the papers'
nonlocal tables and divergences, compared with the flat-space result of check_G06a_flat.py.

Flat truth (check_G06a_flat.py), rescaled frame, x != x', D = 4, de Sitter short distance
= (aa')^{1-D/2} x flat:
    CC-CC = 0,   KK = 0,   cross = -4 kappa kappa~ d^2(dG.dG)/(aa') = -6144 kappa kappa~/((4pi)^4 aa' Dx^8),
    i.e. Psi_lead = 0, 0, -6144/y^4 (units kappa kappa~ H^4/(4pi)^4; see g06lib.py).
    Divergence: +i kappa^2 a^2 d1 Box^2 delta^D with d1 = H^{D-4}/(4pi)^{D/2} Gamma(D/2)/((D-4)(D-3)) b1,
    b1 = 0, 0, -1/(D-1) (mu = aH/2, the papers' x = y/4; the residue is scale independent).

Checked here:
  (b1) the y-engine of g06lib reproduces the ledger closed forms exactly (all y, not only H^0):
       corrected A Table IV (T12) = 0; corrected B Table VI (T24 R and canonical) = T24 (1);
       corrected B Table X (T26 canonical, R3, R2) = T26 (1).
  (b2) H^0 (flat) part of every table, printed and corrected: absence of more singular orders,
       of ln H at H^0, Lorentz invariance (no Deta dependence), and the coefficient of 1/y^4.
       The naive 'leading-row sum' (row (aa')^3 Box^3/H^2 + 2 x row (aa')^2 sigma Box^3/H^2) of the
       G06 plan is printed next to it; it equals A/(-3072) only when no other row contributes at H^0.
  (b3) cross normalization: ratio (table H^0 kernel x weight)/(flat truth) for every candidate
       weight kappa~^2, kappa kappa~, (8(D-1)/(D-2))^2 kappa~^2 = kappa^2, (8(D-1)/(D-2))^2 kappa^2.
  (b4) the a^2 Box^2 delta divergence: A (124), B (153), (160), (166), C (35) = E (1) vs flat.
Expected: all True.  Runtime: about 15 s.
"""
import sympy as sp
from g06lib import table_psi, flat_part, describe_lead, leading_row_sum, row_psi, y, u
import g06_tables as T

ok_all = True
def report(name, ok):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f'  [{"True" if ok else "FALSE"}] {name}')

print('(b1) engine validation against the ledger closed forms (exact, all orders in H)')
checks = [
    ('A Table IV corrected (T12 V5)', T.A_IV_corrected, 0),
    ('B Table VI corrected R (T24 (2))', T.B_VI_corrected_R, -384 / y**3 - 1920 * (u - 2) / y**4),
    ('B Table VI corrected canonical (T24 (4))', T.B_VI_corrected_canon, -384 / y**3 - 1920 * (u - 2) / y**4),
    ('B Table X corrected canonical (T26 (2))', T.B_X_corrected_canon, -1536 * (y + 4) / y**4),
    ('B Table X corrected R3 (T26 (3))', T.B_X_corrected_R3, -1536 * (y + 4) / y**4),
    ('B Table X corrected R2 (T26 (4))', T.B_X_corrected_R2, -1536 * (y + 4) / y**4),
]
for nm, rows, target in checks:
    P, ex = table_psi(rows)
    report(f'{nm}: Psi = {sp.factor(target)}', sp.simplify(P - target) == 0 and not ex)

print()
print('(b2) H^0 (flat) part of each table.  Psi_lead = A/y^4 + (Deta-dependent part) + ln(H)-part;')
print('     flat truth: A = 0 (CC-CC, KK), A = -6144 (cross, units kappa kappa~ H^4/(4pi)^4).')
tables = [
    ('CC', 'A Table IV printed', T.A_IV_printed),
    ('CC', 'A Table IV corrected (T12 V5)', T.A_IV_corrected),
    ('KK', 'B Table VI printed, row 11 literal (H^2 Lap Box^2)', T.B_VI_printed_literal),
    ('KK', 'B Table VI printed, row 11 read Lap Box^2/H^2 (T24-5)', T.B_VI_printed_T245),
    ('KK', 'B Table VI corrected R (T24 (2))', T.B_VI_corrected_R),
    ('KK', 'B Table VI corrected canonical (T24 (4))', T.B_VI_corrected_canon),
    ('X', 'B Table X printed (row 1 = 2 ln x/x)', T.B_X_printed),
    ('X', 'C Table III v3 = B Table X with row 1 = 0 (Erratum item 3)', T.C_III_printed),
    ('X', 'V0 (T26-1: B printed inputs, re-assembled)', T.B_X_V0),
    ('X', 'B Table X corrected canonical (T26 (2))', T.B_X_corrected_canon),
    ('X', 'B Table X corrected R3 (T26 (3))', T.B_X_corrected_R3),
    ('X', 'B Table X corrected R2 (T26 (4))', T.B_X_corrected_R2),
]
flat = {}
for part, nm, rows in tables:
    P, ex = table_psi(rows)
    mn, lead, d = flat_part(P)
    A, wdep, logp = describe_lead(lead)
    Sn = leading_row_sum(rows)
    flat[nm] = (part, A, wdep, logp, mn, Sn)
    exs = f'; rows with extra H power (vanish as H->0): {[(e[0], e[1]) for e in ex]}' if ex else ''
    print(f'  {nm}:')
    print(f'      most singular order eps^{mn}; A = {A}; Deta-dependent part = {wdep}; ln H part = {logp};'
          f' A/(-3072) = {sp.nsimplify(A / -3072)}; naive row sum = {Sn}{exs}')
    # per-row H^0 contributions (rows that reach eps^-4 or beyond)
    contrib = []
    for lab, op, c in rows:
        p, e = row_psi(op, c)
        if e:
            continue
        m2, l2, d2 = flat_part(p)
        if m2 is not None and m2 <= -4:
            A2, w2, lg2 = describe_lead(l2)
            more = {k: v for k, v in d2.items() if k < -4 and v != 0}
            contrib.append((lab, A2, w2) + ((('eps^-5 part', more),) if more else ()))
    print(f'      rows reaching H^0: {contrib}')
    truth = 0 if part in ('CC', 'KK') else -6144
    fine = (mn is None or mn >= -4) and wdep == 0 and logp == 0
    flat[nm] = flat[nm] + (fine and A == truth,)

print()
print('     verdicts (H^0 kernel finite, H-independent, Lorentz invariant, and equal to the flat truth')
print('     in the table\'s own unit; the cross normalization is examined in (b3)):')
expect = {
    'A Table IV printed': True, 'A Table IV corrected (T12 V5)': True,
    'B Table VI printed, row 11 literal (H^2 Lap Box^2)': True,
    'B Table VI printed, row 11 read Lap Box^2/H^2 (T24-5)': False,
    'B Table VI corrected R (T24 (2))': True, 'B Table VI corrected canonical (T24 (4))': True,
    'B Table X printed (row 1 = 2 ln x/x)': False,
    'C Table III v3 = B Table X with row 1 = 0 (Erratum item 3)': True,
    'V0 (T26-1: B printed inputs, re-assembled)': True,
    'B Table X corrected canonical (T26 (2))': True, 'B Table X corrected R3 (T26 (3))': True,
    'B Table X corrected R2 (T26 (4))': True}
for nm, v in flat.items():
    print(f'      {nm}: matches flat truth (own unit) = {v[-1]}')
    report(f'{nm}: verdict as expected ({expect[nm]})', v[-1] == expect[nm])
report('B Table VI printed (T24-5 reading): H^0 part is Lorentz violating (Deta-dependent)',
       flat['B Table VI printed, row 11 read Lap Box^2/H^2 (T24-5)'][2] != 0)
report('B Table X printed: H^0 kernel is exactly twice the flat cross kernel (in its own unit)',
       flat['B Table X printed (row 1 = 2 ln x/x)'][1] == -12288)
report('corrected R2: naive leading-row sum (49/12) differs from the invariant A/(-3072) = 2',
       flat['B Table X corrected R2 (T26 (4))'][5] == sp.Rational(49, 12)
       and flat['B Table X corrected R2 (T26 (4))'][1] == -6144)

print()
print('(b3) cross normalization: ratio = weight x A_table / ((kappa kappa~/kappa^2) x (-6144)), D = 4')
D = sp.Symbol('D')
kt_over_k = (D - 2) / (8 * (D - 1))
weights = [
    ('kappa~^2   (printed B Table X header; C 2017 Table III header)', kt_over_k**2),
    ('kappa kappa~ (T18-1; C v3 / Erratum item 3)', kt_over_k),
    ('(8(D-1)/(D-2))^2 kappa~^2 = kappa^2  (B (165), (174) literal)', 1),
    ('(8(D-1)/(D-2))^2 kappa^2  (B (165) common-unit reading, T27-1)', 1 / kt_over_k**2),
]
truth_k2 = kt_over_k * (-6144)
xt = ['B Table X printed (row 1 = 2 ln x/x)', 'C Table III v3 = B Table X with row 1 = 0 (Erratum item 3)',
      'V0 (T26-1: B printed inputs, re-assembled)', 'B Table X corrected canonical (T26 (2))',
      'B Table X corrected R2 (T26 (4))']
ratios = {}
for nm in xt:
    A = flat[nm][1]
    print(f'  {nm}  (A = {A}):')
    for wn, wv in weights:
        r = sp.nsimplify(sp.simplify((wv * A / truth_k2).subs(D, 4)))
        ratios[(nm, wn)] = r
        print(f'      weight {wn}: ratio = {r}')
report('B Table X printed as printed in (159) (kappa~^2 header): 1/6 of the flat truth',
       ratios[(xt[0], weights[0][0])] == sp.Rational(1, 6))
report('B Table X printed as used in (165)/(174) (x(8(D-1)/(D-2))^2): 24 times the flat truth',
       ratios[(xt[0], weights[2][0])] == 24)
report('C Table III v3 with the Erratum weight kappa kappa~: ratio exactly 1 (sign +)',
       ratios[(xt[1], weights[1][0])] == 1)
report('C Table III with the 2017 weight kappa~^2: 1/12 of the flat truth', ratios[(xt[1], weights[0][0])] == sp.Rational(1, 12))
report('corrected Table X (canonical and R2) with kappa kappa~: ratio exactly 1 (sign +)',
       ratios[(xt[3], weights[1][0])] == 1 and ratios[(xt[4], weights[1][0])] == 1)
report('no weight other than kappa kappa~ gives ratio 1 for a table with A = -6144',
       all(ratios[(xt[3], wn)] != 1 for wn, _ in weights if not wn.startswith('kappa kappa~')))

print()
print('(b4) a^2 Box^2 delta divergence: d1 = H^{D-4}/(4pi)^{D/2} Gamma(D/2)/((D-4)(D-3)) x b1')
G = sp.gamma(D / 2) / ((D - 4) * (D - 3))
ep = sp.Symbol('epsilon')
def laurent(expr):
    s = sp.series(sp.simplify(expr).subs(D, 4 + ep), ep, 0, 1).removeO()
    s = sp.expand(s)
    return [sp.nsimplify(s.coeff(ep, -1)), sp.nsimplify(s.coeff(ep, 0).subs(sp.EulerGamma, 0)),
            sp.nsimplify(s.coeff(ep, 0).coeff(sp.EulerGamma))]
flat_b1 = {'CC': 0, 'KK': 0, 'X': -1 / (D - 1)}
printed = [
    ('A (124), CC-CC (sign convention -i kappa^2 a^2 d1)', 'CC', 0),
    ('B (153), KK', 'KK', 0),
    ('B (160), cross', 'X', G * (-(D - 2) / (8 * (D - 1)**2))),
    ('B (166), total = A + KK + cross', 'X', G * (-(D - 2) / (8 * (D - 1)**2))),
    ('C (35) = E (1), total (Laurent form as printed)', 'X', -(D - 2) / (2 * (D - 4) * (D - 3) * (D - 1)) + sp.EulerGamma / 6),
]
for nm, part, val in printed:
    fl = G * flat_b1[part]
    if val == 0:
        print(f'  {nm}: printed 0; flat {fl}')
        report(f'{nm} agrees with the flat value', fl == 0)
        continue
    lp_, lf_ = laurent(val), laurent(fl)
    print(f'  {nm}: printed [residue, finite, gamma] = {lp_}; flat = {lf_}; residue ratio printed/flat = {lp_[0] / lf_[0]}')
    if nm.startswith('C (35)'):
        report(f'{nm}: equals the flat d1 through O(1) (residue, finite part, gamma)', lp_ == lf_)
    else:
        rr = sp.simplify(val / fl)
        print(f'      exact-D ratio printed/flat = {sp.factor(rr)} = kappa~/kappa')
        report(f'{nm}: printed/flat = (D-2)/(8(D-1)) exactly in D (kappa~^2 used instead of kappa kappa~)',
               sp.simplify(rr - kt_over_k) == 0)
print()
print('ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED')
