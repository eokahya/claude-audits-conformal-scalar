"""check_G03a.py -- G03 part (a): appendix test of Paper B's kinetic decomposition (Tables XI-XX) with generic powers.

Paper B = arXiv:1704.05880v3.  Inputs: the nine terms of (62) with C_A, C_C of (63) (p. 8; confirmed against the
definition (13)+(21) in check_engine E6), iDelta_cf = (aa')^{D/2-1} F (58), the operators (90)-(100) (p. 12) with
Box of (55), I[f] of (84) (no integration constant), the printed rows and headers of Tables XI-XX (pp. 32-36,
own transcription in g03lib.printed_rows), and the ledger rows (T16 derived, g03lib.derived_rows).

Purpose
  At x != x' compare, exactly, the brute-force normal part of the nine terms of (62) (naive derivatives of the
  products, no identity used) with sum_X X[f_X] built from the rows, group by group:
     term 2 (x C_A)          <->  C_A-part of f_X(A)         ('A_CA')
     terms 1, 3, 4           <->  C_A^{-1}-marked part        ('A_unit')
     terms 5-8               <->  f_X(B)                      ('B')
     term 9 (x -C_C)         <->  f_X(C) (header +C_C or -C_C)('C')
  and in total (numerically, 30 digits, since the groups carry different powers y0^{qX+pF}).
Method
  Generic powers A = y^qA, B = y^qB, C = y^qC with qA = -3/11, qB = -4/13, qC = 2/9, and F = y^pF with
  pF = -5/7 (generic) and pF = 1 - D/2 (the true power of F).  Every row is then a finite power sum in s0 + Z,
  s0 = qX + pF; both sides are exact rationals times y0^s0.  D = 4 and D = 5, three spacelike points per D with
  a, a' perfect squares, H = 13/10.  Derivatives from exact jets (check_engine E1, E2).
Versions of the rows
  L   ledger rows (T16 derived), header -C_C;
  P0  printed rows literally, printed header +C_C;   P0m: printed rows with -C_C;
  P1  P0m + misprint readings: Table XI factor 2 -> 1, XIII f(B) 1/4 -> 1/2, XVIII y[BF] -> y[BF'];
  P1g2, P1g3: P1 with the broken glyph 'I^[...]' of Table XVIII (C_A^{-1} entry) or XIX (f(A)) read as I^2;
  T16-11 / T16-12 exact identifications: the printed C_A^{-1} part plus the ledger's missing n0 terms, and the
  printed f(B) (P1 readings) minus the ledger's n0 combination, must reproduce the brute force exactly.
Expected
  L: every group exactly 0, total ratio RHS/LHS = +1 (i.e. -iM^2_normal = +kappa^2 sum X[f_X], ledger T16-6).
  Printed: nonzero in every group (ledger T16-10, T16-11, T16-12); the C group matches only with -C_C (T16-7).
Runtime  about 1 min.
"""
import time
from fractions import Fraction as Fr
import mpmath as mp
import g03lib as L

mp.mp.dps = 30
T0 = time.time()
H = Fr(13, 10)
qA, qB, qC = Fr(-3, 11), Fr(-4, 13), Fr(2, 9)
POINTS = {4: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4))),
              (Fr(1, 4), 9, (Fr(5, 2), Fr(7, 3), -1), (0, -Fr(1, 2), Fr(1, 5))),
              (9, Fr(16, 9), (Fr(1, 3), -Fr(3, 5), Fr(1, 2)), (-Fr(1, 6), Fr(1, 4), 0))],
          5: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3), Fr(2, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4), 0)),
              (Fr(1, 4), 9, (Fr(5, 2), Fr(7, 3), -1, Fr(1, 2)), (0, -Fr(1, 2), Fr(1, 5), -1)),
              (9, Fr(16, 9), (Fr(1, 3), -Fr(3, 5), Fr(1, 2), -Fr(1, 4)), (-Fr(1, 6), Fr(1, 4), 0, Fr(1, 3)))]}
PARTS = ['A_CA', 'A_unit', 'B', 'C']
PROP = {'A_CA': 'A', 'A_unit': 'A', 'B': 'B', 'C': 'C'}
QOF = {'A': qA, 'B': qB, 'C': qC}


def lhs_groups(D, pt_bi, pF):
    n0 = Fr(D, 2) - 1
    J = {X: pt_bi.fy(pt_bi.ders_power(QOF[X])) for X in 'ABC'}
    G = pt_bi.aap_pow(n0) * pt_bi.fy(pt_bi.ders_power(pF))
    t = L.nine_terms(D, J['A'], J['B'], J['C'], G)
    return {'A_CA': t[2], 'A_unit': -(t[1] + t[3] + t[4]), 'B': t[5] + t[6] + t[7] + t[8], 'C': t[9]}


def rhs_group(D, pt_uni, eng, rows, X, pF):
    s0 = QOF[X] + pF
    tot = Fr(0)
    for op, f in rows.items():
        if not f.t:
            continue
        ders = f.ders(pt_uni.y0, s0, 4)
        tot += L.B_operator(op, pt_uni, eng, ders)
    return tot


def rows_for(version, D, part, X, F, extra=None):
    Xp = L.PS.mono(QOF[X])
    if version == 'L':
        return L.derived_rows(D, Xp, F, part)
    flags = {'P0': (), 'P0m': (), 'P1': ('alpha1', 'g1B_half', 'e2B_prime'),
             'P1g2': ('alpha1', 'g1B_half', 'e2B_prime', 'glyph_e2_I2'),
             'P1g3': ('alpha1', 'g1B_half', 'e2B_prime', 'glyph_e3_I2'),
             'P0lit_g1B': ()}[version]
    return L.printed_rows(D, Xp, F, part, flags)


def n0_fix_unit(D, X, F):
    """ledger T16-11: missing terms of the printed C_A^{-1} part (printed -> corrected): eps1 + n0(D-1)G,
    eps3 + n0 y G', zeta: (1/2)I^3[A'F'] -> (1/2)I[W] - (n0/2)I[G], i.e. + (n0/2)(I^2[AF'] - I[G])."""
    D = Fr(D); n0 = D / 2 - 1
    G = L.I(X * L.d(F, 2), 2)
    return {'eps1': G * (n0 * (D - 1)), 'eps3': L.Yv() * L.d(G) * n0, 'zeta': (L.I(X * L.d(F), 2) - L.I(G)) * (n0 / 2)}


def n0_fix_B(D, X, F):
    """ledger T16-12: printed - derived = n0{eps1[I^2[B'F'] + (D-1)G] + eps2[I^2[B'F']] + eps3[yG' - I^2[B'F']]
    - (1/2) zeta[I[G]]}; returned with a minus sign (to be added to the printed rows)."""
    D = Fr(D); n0 = D / 2 - 1
    G = L.I(X * L.d(F, 2), 2)
    J2 = L.I(L.d(X) * L.d(F), 2)
    return {'eps1': (J2 + G * (D - 1)) * (-n0), 'eps2': J2 * (-n0), 'eps3': (L.Yv() * L.d(G) - J2) * (-n0),
            'zeta': L.I(G) * (n0 / 2)}


def addrows(r1, r2):
    out = dict(r1)
    for k, v in r2.items():
        out[k] = out.get(k, L.PS()) + v
    return out


def rel(a, b):
    if b == 0:
        return float('inf') if a != 0 else 0.0
    return abs(float((a - b) / b))


summary = {}
for D in (4, 5):
    CA, CC = L.CA_CC(D)
    for pFname, pF in (('generic pF=-5/7', Fr(-5, 7)), ('true pF=1-D/2', Fr(1) - Fr(D, 2))):
        print('=' * 100)
        print('D = %d, %s, C_A = %s, C_C = %s' % (D, pFname, CA, CC))
        F = L.PS.mono(pF)
        for ip, (a, ap, xs, xps) in enumerate(POINTS[D], 1):
            pb = L.Point(D, H, a, ap, xs, xps, mode='bi')
            pu = L.Point(D, H, a, ap, xs, xps, mode='uni', N=4)
            assert pb.y0 > 0, 'spacelike points only'
            eng = L.OpEngine(pu)
            lhs = lhs_groups(D, pb, pF)
            print('-- point %d: a = %s, a\' = %s, y0 = %s = %.6f' % (ip, a, ap, pb.y0, float(pb.y0)))
            print('   brute force (62), group values / y0^(qX+pF): ' +
                  ', '.join('%s %.6e' % (g, float(v)) for g, v in lhs.items()))
            res = {}
            for ver in ('L', 'P0', 'P1', 'P1g2', 'P1g3'):
                res[ver] = {}
                for part in PARTS:
                    X = PROP[part]
                    rows = rows_for(ver, D, part, X, F)
                    res[ver][part] = rhs_group(D, pu, eng, rows, X, pF)
            # T16-11 / T16-12 exact identifications
            Xa, Xb = L.PS.mono(qA), L.PS.mono(qB)
            r_unit_fix = rhs_group(D, pu, eng, addrows(rows_for('P0', D, 'A_unit', 'A', F), n0_fix_unit(D, Xa, F)), 'A', pF)
            r_B_fix = rhs_group(D, pu, eng, addrows(rows_for('P1', D, 'B', 'B', F), n0_fix_B(D, Xb, F)), 'B', pF)
            for ver in ('L', 'P0', 'P1', 'P1g2', 'P1g3'):
                print('   %-5s relative residual |RHS-LHS|/|LHS|:  A_CA %.3e   A_unit %.3e   B %.3e   C %.3e'
                      % (ver, rel(res[ver]['A_CA'], lhs['A_CA']), rel(res[ver]['A_unit'], lhs['A_unit']),
                         rel(res[ver]['B'], lhs['B']), rel(res[ver]['C'], lhs['C'])))
            print('   L exact differences: ' + ', '.join('%s %s' % (p, res['L'][p] - lhs[p]) for p in PARTS))
            print('   T16-11 check: printed C_A^{-1} part + ledger n0 terms - brute force = %s' % (r_unit_fix - lhs['A_unit']))
            r_unit_g2 = rhs_group(D, pu, eng, addrows(rows_for('P1g2', D, 'A_unit', 'A', F), n0_fix_unit(D, Xa, F)), 'A', pF)
            print('       same with the XVIII glyph read as I^2: rel. residual %.3e' % rel(r_unit_g2, lhs['A_unit']))
            for fl, lab in ((('alpha1', 'e2B_prime'), 'XIII f(B) literal 1/4'), (('alpha1', 'g1B_half'), 'XVIII literal y[BF]')):
                rB = rhs_group(D, pu, eng, addrows(L.printed_rows(D, Xb, F, 'B', fl), n0_fix_B(D, Xb, F)), 'B', pF)
                print('       T16-12 identification with %-22s: rel. residual %.3e' % (lab, rel(rB, lhs['B'])))
            print('   T16-12 check: printed f(B) (XIII 1/2, XVIII y[BF\']) - ledger n0 combination - brute force = %s'
                  % (r_B_fix - lhs['B']))
            # totals (numerical): sum over groups with y0^(qX+pF)
            y0 = mp.mpf(pb.y0.numerator) / pb.y0.denominator
            wt = {p: y0 ** (mp.mpf(QOF[PROP[p]].numerator) / QOF[PROP[p]].denominator
                            + mp.mpf(pF.numerator) / pF.denominator) for p in PARTS}
            cfl = {'A_CA': CA, 'A_unit': 1, 'B': 1, 'C': -CC}
            LHS = sum(mp.mpf(cfl[p].numerator if isinstance(cfl[p], Fr) else cfl[p]) /
                      (cfl[p].denominator if isinstance(cfl[p], Fr) else 1) * wt[p] *
                      (mp.mpf(lhs[p].numerator) / lhs[p].denominator) for p in PARTS)

            def tot(ver, sgnC):
                c = {'A_CA': CA, 'A_unit': Fr(1), 'B': Fr(1), 'C': sgnC * CC}
                return sum(mp.mpf(c[p].numerator) / c[p].denominator * wt[p] *
                           (mp.mpf(res[ver][p].numerator) / res[ver][p].denominator) for p in PARTS)
            rows_out = []
            for ver, sgn, lab in (('L', -1, 'ledger rows, -C_C'), ('L', +1, 'ledger rows, +C_C'),
                                  ('P0', +1, 'printed rows, printed +C_C'), ('P0', -1, 'printed rows, -C_C'),
                                  ('P1', -1, 'printed + misprint readings, -C_C'),
                                  ('P1g2', -1, 'P1 + XVIII glyph I^2'), ('P1g3', -1, 'P1 + XIX glyph I^2')):
                R = tot(ver, sgn)
                rows_out.append((lab, R / LHS, abs(R - LHS) / abs(LHS)))
            print('   totals: LHS = kappa^-2 x (-iM^2_normal) = %s' % mp.nstr(LHS, 20))
            for lab, ratio, rr in rows_out:
                print('     %-38s ratio RHS/LHS = %s   rel. residual = %s' % (lab, mp.nstr(ratio, 15), mp.nstr(rr, 3)))
            summary[(D, pFname, ip)] = rows_out
print('=' * 100)
print('SUMMARY (max over points of the total relative residual):')
for D in (4, 5):
    for pFname in ('generic pF=-5/7', 'true pF=1-D/2'):
        labs = [lab for lab, _, _ in summary[(D, pFname, 1)]]
        for k, lab in enumerate(labs):
            m = max(summary[(D, pFname, ip)][k][2] for ip in (1, 2, 3))
            print('  D = %d, %-16s %-38s %s' % (D, pFname, lab, mp.nstr(m, 3)))
print('runtime %.1f s' % (time.time() - T0))
