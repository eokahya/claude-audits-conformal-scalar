"""check_G04a.py -- G04 part (a): appendix test of Paper B's CROSS decomposition (Tables XXI-XXXI), generic powers.

Paper B = arXiv:1704.05880v3.  Inputs: the definition (13) with the vertices of the printed Lagrangians (19) and (21)
(both orderings; check_engine E1-E3), the twelve terms of (104) with C1..C4 of (105) (p. 13), iDelta_cf =
(aa')^{D/2-1} F (58), the operators (90)-(100) (p. 12) with Box of (55) and delta without H^2 (T20-5), I[f] of (84)
(no integration constant), the printed rows and headers of Tables XXI-XXXI (pp. 37-44; g04_printed_rows.py) and the
ledger rows (g04rows.ledger(): R2 of T22 = T20 derived (2A), T20 canonical (B), T21 derived (3A),(3C),(4A),(4C),
printed (1A),(7A)).

Purpose
  At x != x' compare, exactly, the brute-force normal part of each row group of (104) (naive derivatives of the
  products, no identity used; the group includes its header coefficient C_k) with
      RHS_label = sum_op h_op(label) op[f_op(label)]
  (per-operator header coefficients h, so that anomalous printed headers are tested where they act), and in total:
      definition (13)+(19)+(21)   vs   +kappa kappa~ sum_X X[f_X]   (ledger, T18-1 + T20-1)
                                  vs   -kappa~^2 sum_X X[f_X]       (printed (130))
Labels: 1A (term 1), 2A (term 2), 3A/3C (terms 3, 4), 4A/4C (terms 5, 6), B (terms 7-10), 7A (terms 11, 12).
Method
  Generic powers A = y^qA, B = y^qB, C = y^qC, F = y^pF.  qB = qA + 1, qC = qA - 1 (distinct functions, one class
  mod Z, so that every quantity, including totals and the literal A inside the printed XXVIII f(4C) row, is an exact
  rational times y0^(qA + pF)).  Two power sets; pF generic and pF = 1 - D/2; D = 4 and 5; spacelike points with a, a'
  perfect squares, H = 13/10.
Row versions
  L   ledger rows, corrected headers;
  P0  printed rows and printed headers, literally;
  PT  printed rows with the ledger's typo readings (T20-2, T21-3): XXVIII -C1 f(2A), -C2 f(3A), C'' in f_eps1(4C),
      XXX +C4 f_eps3(4A) restored, XXXI I^3[F X^(3)] in f_zeta(4X);
  PM  PT plus the ledger's minimal fixes of (2A) and (B) (T20-3, T20-4: eps1, gamma1 only); labels 3, 4 printed.
Expected  L: every group exactly 0 and total ratio definition/[kappa kappa~ sum] = 1.  Printed: (1A), (7A) exact,
          all other groups nonzero; PM: (2A), (B) exact.
Runtime   about 16 min (exact rational arithmetic, 24 cases x 4 row versions; run alone).
"""
import time
from fractions import Fraction as Fr
import mpmath as mp
import g04lib as L
import g04rows as GR

mp.mp.dps = 30
T0 = time.time()
H = Fr(13, 10)
POWER_SETS = [('S1', Fr(-3, 11)), ('S2', Fr(2, 7))]
POINTS = {4: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4))),
              (Fr(1, 4), 9, (Fr(5, 2), Fr(7, 3), -1), (0, -Fr(1, 2), Fr(1, 5))),
              (9, Fr(16, 9), (Fr(1, 3), -Fr(3, 5), Fr(1, 2)), (-Fr(1, 6), Fr(1, 4), 0))],
          5: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3), Fr(2, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4), 0)),
              (Fr(1, 4), 9, (Fr(5, 2), Fr(7, 3), -1, Fr(1, 2)), (0, -Fr(1, 2), Fr(1, 5), -1)),
              (9, Fr(16, 9), (Fr(1, 3), -Fr(3, 5), Fr(1, 2), -Fr(1, 4)), (-Fr(1, 6), Fr(1, 4), 0, Fr(1, 3)))]}
LABELS = L.LABELS
kt_of = lambda D: Fr(D - 2, 8 * (D - 1))


def rel(a, b):
    if b == 0:
        return float('inf') if a != 0 else 0.0
    return abs(float((a - b) / b))


def versions(D):
    return {
        'L': (GR.ledger(), GR.headers_ledger(D)),
        'P0': (GR.printed(), GR.headers_printed(None, D)),
        'PT': (GR.printed(GR.TYPO_FIXED), GR.headers_printed(GR.TYPO_FIXED, D)),
        'PM': (GR.minimal(), GR.headers_printed(GR.TYPO_FIXED, D)),
    }


# --------------------------------------------------------------------------- section 0: spot checks of the transcription
print('0. transcription spot checks (re-read by G04 from 130-200 dpi renders of pp. 37-44): headers as printed')
H4 = GR.headers_printed(None, 4)
for op in L.OPS11:
    print('   %-6s (Table %-6s) h(label) at D=4: %s' % (op, L.TABLE_OF11[op], ', '.join('%s %s' % (l, h) for l, h in H4[op].items())))
print()

summary = {}
MEMO = {}
for D in (4, 5):
    kt = kt_of(D)
    T = L.tensors(D)
    tC = L.vertex_terms(D, 'C', kt)[0]
    tK = L.vertex_terms(D, 'K', 1)[0]
    n0 = Fr(D, 2) - 1
    VER = versions(D)
    for sname, qA in POWER_SETS:
        Q = {'A': qA, 'B': qA + 1, 'C': qA - 1}
        for pFname, pF in (('generic pF=-5/7', Fr(-5, 7)), ('true pF=1-D/2', 1 - Fr(D, 2))):
            print('=' * 110)
            print('D = %d, %s (qA = %s, qB = %s, qC = %s), %s, kappa~/kappa = %s' % (D, sname, Q['A'], Q['B'], Q['C'], pFname, kt))
            for ip, (a, ap, xs, xps) in enumerate(POINTS[D], 1):
                pb = L.Point(D, H, a, ap, xs, xps, mode='bi', caps=(3, 3))
                pu = L.Point(D, H, a, ap, xs, xps, mode='uni', N=4)
                eng = L.OpEngine(pu)
                y0 = pb.y0
                J = {I: pb.fy(pb.ders_power(Q[I])) for I in 'ABC'}
                G = pb.aap_pow(n0) * pb.fy(pb.ders_power(pF))
                tw = L.twelve_terms(D, J['A'], J['B'], J['C'], G)            # / y0^(qX + pF) per label
                ck = L.cross_kernel(D, tC, tK, T, J, G)
                # common base y0^(qA + pF)
                sc = {lab: y0 ** int(Q[L.PROP_OF[lab]] - qA) for lab in LABELS}
                scI = {I: y0 ** int(Q[I] - qA) for I in 'ABC'}
                lhs_def = sum((ck['3K'][I] + ck['K3'][I]) * scI[I] for I in 'ABC')     # kappa = 1: units kappa^2
                lhs104 = sum(tw[lab] * sc[lab] for lab in LABELS)
                print('-- point %d: a = %s, a\' = %s, y0 = %s = %.6f' % (ip, a, ap, y0, float(y0)))
                print('   brute force per label / y0^(qX+pF): ' + ', '.join('%s %.5e' % (l, float(tw[l])) for l in LABELS))
                print('   definition (13)+(19)+(21) - kappa kappa~ x (104) = %s' % (lhs_def - kt * lhs104))
                for ver, (rows, heads) in VER.items():
                    rhs = {}
                    for lab in LABELS:
                        X = L.PROP_OF[lab]
                        s0 = Q[X] + pF
                        mk = (ver, lab, D, Q[X], pF)
                        if mk not in MEMO:
                            MEMO[mk] = GR.group_rows_PS(rows, heads, lab, D, Q[X], Q['A'], pF)
                        fr = MEMO[mk]
                        rhs[lab] = sum((L.B_operator(op, pu, eng, f.ders(y0, s0, 4)) for op, f in fr.items() if f.t), Fr(0))
                    tot = sum(rhs[lab] * sc[lab] for lab in LABELS)
                    resid = {lab: rel(rhs[lab], tw[lab]) for lab in LABELS}
                    exact = [lab for lab in LABELS if rhs[lab] == tw[lab]]
                    r_ledger = lhs_def / (kt * tot) if tot != 0 else None
                    r_printed = lhs_def / (-kt * kt * tot) if tot != 0 else None
                    r_printed_t2 = (kt * lhs_def) / (-kt * kt * tot) if tot != 0 else None   # kinetic coupling kappa~ (printed (26))
                    print('   %-3s rel. residual per label: %s' % (ver, '  '.join('%s %.2e' % (l, resid[l]) for l in LABELS)))
                    print('       exact labels: %s;  total: def/[+kk~ sum] = %s ; def/[-k~^2 sum (130)] = %s ; '
                          'def(k~ coupling)/[-k~^2 sum] = %s ; rel. residual vs +kk~ sum %.3e'
                          % (','.join(exact) or '-', mp.nstr(mp.mpf(r_ledger.numerator) / r_ledger.denominator, 10),
                             mp.nstr(mp.mpf(r_printed.numerator) / r_printed.denominator, 10),
                             mp.nstr(mp.mpf(r_printed_t2.numerator) / r_printed_t2.denominator, 10),
                             rel(kt * tot, lhs_def)))
                    key = (ver,)
                    s_ = summary.setdefault(ver, {'res': {l: [] for l in LABELS}, 'tot': [], 'rl': [], 'rp': []})
                    for l in LABELS:
                        s_['res'][l].append(resid[l])
                    s_['tot'].append(rel(kt * tot, lhs_def))
                    s_['rl'].append(float(r_ledger))
                    s_['rp'].append(float(r_printed))
print()
print('=' * 110)
print('SUMMARY over %d cases (2 dimensions x 2 power sets x 2 F-powers x 3 points): min-max relative residual'
      % len(summary['L']['tot']))
for ver, s_ in summary.items():
    print('  %-3s ' % ver + '  '.join('%s [%.1e, %.1e]' % (l, min(s_['res'][l]), max(s_['res'][l])) for l in LABELS))
    print('       total vs +kk~ sum: [%.2e, %.2e]; ratio def/[+kk~ sum] in [%.4g, %.4g]; def/[-k~^2 sum] in [%.4g, %.4g]'
          % (min(s_['tot']), max(s_['tot']), min(s_['rl']), max(s_['rl']), min(s_['rp']), max(s_['rp'])))
print('runtime %.1f s' % (time.time() - T0))
