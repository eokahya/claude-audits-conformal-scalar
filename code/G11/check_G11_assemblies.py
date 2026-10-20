"""check_G11_assemblies.py -- G11 part (b): overall factors of the nonlocal tables that carry the self-mass, tested
against the complete direct D = 4 kernel at x != x' (the "direct-sum ratio" of G02-G04, here for the sums that the
papers actually form).

Papers: A = arXiv:1409.7753v2 (Table IV p. 16, (123), (129) p. 17); B = arXiv:1704.05880v3 (Table VI p. 23,
Table X p. 26, (152), (159), (165) p. 27, (174) p. 29); C = arXiv:1708.01831v3 (Tables I-III pp. 10-11, (11),
(34), (43)) with Erratum PRD 98, 029903(E) item 3.

Inputs
  * Direct kernel (reference): -iM~^2 / (kappa^2 N^2) = KK + (kappa~/kappa) X + CC with the closed forms of T24 (1)
    (KK), T26 (1) (X, per kappa kappa~) and CC = 0 (T08-1).  check_G11_direct.py re-derives all three from the
    definition (13) with an independent engine and finds exact agreement at the same points (E2).
  * Printed tables, own reading of 300 dpi renders: C Table I (= A Table IV), C Table II (= B Table VI),
    C Table III (v3, row 1 = 0 by Erratum item 3), B Table X (row 1 = 2 ln x/x).
  * Corrected tables (ledger): T12 Table IV' (booking V5), T24 Table VI' (representation R and canonical),
    T26 Table X' (canonical, R3, R2); transcribed from the sequential-pass corrected outputs.
Weights in kappa^2 H^4/(4pi)^4 units at D = 4 (kappa~ = kappa/12):
    printed headers: C I kappa~^2 -> 1/144; C II kappa^2 -> 1; C III kappa~~^2 = kappa kappa~ -> 1/12 (v3/Erratum);
                     2017 C III kappa~^2 -> 1/144 (quoted by the Erratum); B VI 1; B X kappa~^2 -> 1/144;
                     B (165)/(174): (8(D-1)/(D-2))^2 x Table X -> literal 144 x (1/144) = 1, common-unit 144.
    definition sign (ledger): Table I/IV entries are +bracket coefficients, multiplier -4 kappa~^2 -> -1/36
                     (T04-1, T11-5); Table II/VI +kappa^2 -> 1 (T16-6, T24); Table III/X +kappa kappa~ -> 1/12
                     (T18-1, T20-1, T26, T28-5).
Output  for every assembly: the exact value r0 + r1 ln(y0/4) + r2 ln(aa') + r3 ln(y0/4) ln(aa') (r's rational),
        the ratio direct/assembly at P1-P3 and the coefficient of ln(y0/4) (which must vanish, because the direct
        kernel is a rational function).
Expected  corrected assemblies: ratio exactly 1 and no logarithm; printed assemblies: point-dependent ratios and
          nonzero logarithm coefficients, so that no overall factor or sign can repair them.
Runtime   a few seconds.
"""
import time
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
import g11lib as L

mp.mp.dps = 30
T0 = time.time()
H = sp.Rational(3, 2)
XP = (sp.Rational(1, 7), -sp.Rational(2, 5), sp.Rational(3, 11))
AP = sp.Rational(6, 5)
POINTS = [('P1', sp.Rational(2), (sp.Rational(1, 2), -sp.Rational(1, 3), sp.Rational(2, 5))),
          ('P2', sp.Rational(1), (sp.Rational(1, 3), sp.Rational(1, 5), -sp.Rational(1, 4))),
          ('P3', sp.Rational(1, 3), (sp.Rational(2), -sp.Rational(3, 2), sp.Rational(5, 4)))]
R = Fr

# ------------------------------------------------------------------ printed tables (key: (prefactor, nBox, nLap))
# basis: lam = ln x/x, om = 1/x, om2 = 1/x^2, lnx = ln x, 'L_*' = ln(aa') * (*); x = y/4
C_I = {   # C Table I (p. 10) = A Table IV (p. 16); header kappa~^2 H^4/(4pi)^4
    ('aa3', 3, 0): {'lam': R(9, 5)},
    ('aa3', 2, 0): {'lam': R(9), 'om': R(-21, 5)},
    ('aa3', 1, 0): {'lam': R(-267, 5), 'om': R(51)},
    ('aa3', 0, 0): {'lam': R(258, 5), 'om': R(-549, 5)},
    ('aa2s', 3, 0): {'lam': R(-9, 10)},
    ('aa2s', 2, 0): {'lam': R(-99, 10), 'om': R(-9, 10)},
    ('aa2s', 1, 0): {'lam': R(36), 'om': R(-51, 2)},
    ('aa2s', 0, 0): {'lam': R(-108, 5), 'om': R(174, 5)},
    ('aa2', 0, 1): {'lam': R(128, 5), 'om': R(166, 5)},
    ('aa2', 1, 1): {'lam': R(-64, 5)},
    ('aa1s', 0, 1): {'lam': R(-4), 'om': R(-2)},
    ('aa1s', 1, 1): {'lam': R(2), 'om': R(2)},
    ('aa1', 0, 2): {},                                     # printed 0
}
C_II = {  # C Table II (p. 11) = B Table VI (p. 23); header kappa^2 H^4/(4pi)^4
    ('aa3', 3, 0): {'lam': R(1, 3)},
    ('aa3', 2, 0): {'lam': R(-3, 2)},
    ('aa3', 1, 0): {'lam': R(25), 'om': R(-3, 2)},
    ('aa3', 0, 0): {'lam': R(-44), 'om': R(-26), 'L_om': R(-30)},
    ('aa2s', 3, 0): {'lam': R(-1, 6)},
    ('aa2s', 2, 0): {'lam': R(7, 6), 'om': R(-1, 6)},
    ('aa2s', 1, 0): {'lam': R(1, 3), 'om': R(5, 6)},
    ('aa2s', 0, 0): {'lam': R(-4), 'om': R(-7, 2)},
    ('aa2', 0, 1): {'lam': R(4), 'om': R(-14), 'L_lnx': R(9), 'L_om': R(20)},
    ('aa2', 1, 1): {'lam': R(8, 3), 'om': R(1, 3)},
    ('aa2', 2, 1): {'lam': R(1, 3)},                     # printed (aa')^2 H^2 Lap Box^2, read as /H^2 (T24-5)
    ('aa1s', 0, 1): {'lam': R(22, 3), 'om': R(-67, 6), 'L_om': R(12)},
    ('aa1s', 1, 1): {'lam': R(-11, 3), 'om': R(4, 6)},
    ('aa1', 0, 2): {'lnx': R(-1), 'om': R(16, 3), 'L_lnx': R(2), 'L_om': R(-2)},
}
C_III_v3 = {  # C Table III (p. 11, v3 = Erratum); header kappa~~^2 H^4/(4pi)^4, kappa~~^2 = kappa kappa~
    ('aa3', 3, 0): {},                                     # 0 (Erratum item 3)
    ('aa3', 2, 0): {'lam': R(-27)},
    ('aa3', 1, 0): {'lam': R(-378), 'om': R(-59)},
    ('aa3', 0, 0): {'lam': R(608), 'om': R(-436)},
    ('aa2s', 3, 0): {'lam': R(1)},
    ('aa2s', 2, 0): {'lam': R(-28), 'om': R(1)},
    ('aa2s', 1, 0): {'lam': R(178), 'om': R(-26)},
    ('aa2s', 0, 0): {'lam': R(-252), 'om': R(-66)},
    ('aa2', 0, 1): {'lnx': R(-24), 'lam': R(-142, 3), 'om': R(508, 3)},
    ('aa2', 1, 1): {'lam': R(76, 3)},
    ('aa1s', 0, 1): {'lam': R(-24), 'om': R(58)},
    ('aa1s', 1, 1): {'lam': R(12), 'om': R(4)},
    ('aa1', 0, 2): {'om': R(4)},
}
B_X = dict(C_III_v3)                                       # B Table X (p. 26): same rows, row 1 = 2 ln x/x
B_X[('aa3', 3, 0)] = {'lam': R(2)}

# ------------------------------------------------------------------ corrected tables (ledger)
T12_V5 = {   # T12 corrected output (3): corrected Table IV (= C Table I'), bracket coefficients per kappa~^2
    ('aa3', 3, 0): {'lam': R(9, 5)},
    ('aa3', 2, 0): {'lam': R(9), 'om': R(-21, 5)},
    ('aa3', 1, 0): {'lam': R(-243, 5), 'om': R(243, 5)},
    ('aa3', 0, 0): {'lam': R(234, 5), 'om': R(-537, 5)},
    ('aa2s', 3, 0): {'lam': R(-9, 10)},
    ('aa2s', 2, 0): {'lam': R(-99, 10), 'om': R(-9, 10)},
    ('aa2s', 1, 0): {'lam': R(162, 5), 'om': R(-237, 10)},
    ('aa2s', 0, 0): {'lam': R(-18), 'om': R(33)},
    ('aa2', 0, 1): {'lam': R(-32, 5), 'om': R(-234, 5), 'lnx': R(72)},
    ('aa2', 1, 1): {'lam': R(16, 5)},
    ('aa1s', 0, 1): {'lam': R(-4), 'om': R(-2)},
    ('aa1s', 1, 1): {'lam': R(2), 'om': R(2)},
    ('aa1', 0, 2): {'lnx': R(-8)},
}
T24_R = {   # T24 corrected output (2): Table VI' (= C Table II'), representation R, per kappa^2
    ('aa3', 3, 0): {'lam': R(1, 3)},
    ('aa3', 2, 0): {'lam': R(-28, 3), 'om': R(-35, 3)},
    ('aa3', 1, 0): {'lam': R(209, 6), 'om': R(-8, 3)},
    ('aa3', 0, 0): {'lam': R(-35), 'om': R(107, 2)},
    ('aa2s', 3, 0): {'lam': R(-1, 6)},
    ('aa2s', 2, 0): {'lam': R(17, 12), 'om': R(-1, 6)},
    ('aa2s', 1, 0): {'lam': R(-11, 3), 'om': R(-23, 12)},
    ('aa2s', 0, 0): {'lam': R(3), 'om': R(9, 2)},
    ('aa2', 0, 1): {'lam': R(16, 3), 'om': R(25, 3)},
    ('aa2', 1, 1): {'lam': R(-10, 3), 'om': R(1, 3)},
    ('aa2', 2, 1): {'lam': R(1, 3)},
    ('aa1s', 0, 1): {'lam': R(-26, 3), 'om': R(-55, 3)},
    ('aa1s', 1, 1): {'lam': R(14, 3), 'om': R(49, 6), 'lnx': R(6)},
    ('aa1s', 2, 1): {'lam': R(-1, 6)},
    ('aa1', 0, 2): {'lnx': R(-16), 'om': R(-2, 3)},
}
T24_CANON = {   # T24 corrected output (4)
    ('aa3', 3, 0): {'lam': R(-5, 4)},
    ('aa3', 2, 0): {'lam': R(8), 'om': R(-5, 4)},
    ('aa3', 1, 0): {'lam': R(-17), 'om': R(11, 2)},
    ('aa3', 0, 0): {'lam': R(12), 'om': R(-6)},
    ('aa2s', 3, 0): {'lam': R(5, 8)},
    ('aa2s', 2, 0): {'lam': R(-5, 2), 'om': R(5, 8)},
    ('aa2s', 1, 0): {'lam': R(5, 2), 'om': R(-5, 4)},
}
T26_CANON = {   # T26 corrected output (2): Table X' (= C Table III'), per kappa kappa~
    ('aa3', 3, 0): {'lam': R(2)},
    ('aa3', 2, 0): {'lam': R(4), 'om': R(2)},
    ('aa3', 1, 0): {'lam': R(-40), 'om': R(8)},
    ('aa3', 0, 0): {'lam': R(48), 'om': R(-24)},
}
T26_R3 = {   # T26 corrected output (3)
    ('aa3', 3, 0): {'lam': R(2)},
    ('aa3', 2, 0): {'lam': R(4), 'om': R(2)},
    ('aa3', 1, 0): {'lam': R(-16), 'om': R(8)},
    ('aa3', 0, 0): {'om2': R(24)},
    ('aa2s', 1, 0): {'lam': R(-12)},
    ('aa2s', 0, 0): {'lam': R(24), 'om': R(-12), 'om2': R(-12)},
}
T26_R2 = {   # T26 corrected output (4)
    ('aa3', 4, 0): {'lam': R(-5, 36)},
    ('aa3', 3, 0): {'lam': R(9, 2), 'om': R(-5, 36)},
    ('aa3', 2, 0): {'lam': R(-113, 6), 'om': R(38, 9)},
    ('aa3', 1, 0): {'lam': R(178, 9), 'om': R(1541, 18)},
    ('aa3', 0, 0): {'lam': R(2), 'om': R(-193), 'om2': R(-18)},
    ('aa2s', 4, 0): {'lam': R(5, 72)},
    ('aa2s', 3, 0): {'lam': R(-5, 24), 'om': R(5, 72)},
    ('aa2s', 2, 0): {'lam': R(6), 'om': R(-5, 72)},
    ('aa2s', 1, 0): {'lam': R(-265, 18), 'om': R(211, 36)},
    ('aa2s', 0, 0): {'lam': R(6), 'om': R(-3), 'om2': R(9)},
    ('aa2', 2, 1): {'lam': R(1, 3)},
    ('aa2', 1, 1): {'lam': R(-7), 'om': R(1, 3)},
    ('aa2', 0, 1): {'lam': R(38, 3), 'om': R(23)},
    ('aa1s', 2, 1): {'lam': R(-1)},
    ('aa1s', 1, 1): {'lam': R(20, 3), 'om': R(-1)},
    ('aa1s', 0, 1): {'lam': R(-28, 3), 'om': R(14, 3)},
    ('aa1', 0, 2): {'om': R(-4), 'lnx': R(-32, 3)},
}

# ------------------------------------------------------------------ assemblies (weights in kappa^2 units)
W_I_PR, W_I_DEF = R(1, 144), R(-1, 36)         # C Table I / A Table IV: printed +kappa~^2, definition -4 kappa~^2
W_III_V3, W_III_2017 = R(1, 12), R(1, 144)       # C Table III: v3/Erratum kappa kappa~, 2017 kappa~^2
W_X_B159 = R(1, 144)                             # B (159): Table X with its kappa~^2 header

ASSEMBLIES = [
    # (label, kind, list of (table, weight), sector of the direct kernel it should equal)
    ('corr: Table IV\' alone (T12 V5)', 'C', [(T12_V5, 1)], 'CC'),
    ('corr: C (34)/(43) = -1/36 I\' + II\'(R) + 1/12 III\'(canon)', 'C',
     [(T12_V5, W_I_DEF), (T24_R, 1), (T26_CANON, W_III_V3)], 'TOT'),
    ('corr: same, II\' canonical, III\' R3', 'C', [(T12_V5, W_I_DEF), (T24_CANON, 1), (T26_R3, W_III_V3)], 'TOT'),
    ('corr: same, II\' R, III\' R2', 'C', [(T12_V5, W_I_DEF), (T24_R, 1), (T26_R2, W_III_V3)], 'TOT'),
    ('corr: kinetic II\'(R) alone', 'C', [(T24_R, 1)], 'KK'),
    ('corr: cross III\'(canon) alone, per kappa kappa~', 'C', [(T26_CANON, 1)], 'Xkk'),
    ('prnt: A (129) "+Table IV" (weight +1/144)', 'P', [(C_I, W_I_PR)], 'CC'),
    ('prnt: C (34)/(43) v3: 1/144 I + II + 1/12 III', 'P', [(C_I, W_I_PR), (C_II, 1), (C_III_v3, W_III_V3)], 'TOT'),
    ('prnt: C tables with corrected weights -1/36, 1, 1/12', 'P', [(C_I, W_I_DEF), (C_II, 1), (C_III_v3, W_III_V3)], 'TOT'),
    ('prnt: C 2017 weights 1/144, 1, 1/144 (III row 1 = 2L)', 'P', [(C_I, W_I_PR), (C_II, 1), (B_X, W_III_2017)], 'TOT'),
    ('prnt: C (34) without Table I: II + 1/12 III (B-only part)', 'P', [(C_II, 1), (C_III_v3, W_III_V3)], 'KX'),
    ('prnt: B (152)+(159) as headed: VI + 1/144 X', 'P', [(C_II, 1), (B_X, W_X_B159)], 'KX'),
    ('prnt: B (165)/(174) literal: VI + 144 x (1/144) X', 'P', [(C_II, 1), (B_X, 1)], 'KX'),
    ('prnt: B (165)/(174) common unit: VI + 144 X', 'P', [(C_II, 1), (B_X, 144)], 'KX'),
    ('prnt: kinetic C II = B VI alone', 'P', [(C_II, 1)], 'KK'),
    ('prnt: cross C III v3 per kappa kappa~', 'P', [(C_III_v3, 1)], 'Xkk'),
    ('prnt: cross B X per kappa kappa~ (row 1 = 2L)', 'P', [(B_X, 1)], 'Xkk'),
]

ev = L.TableEval(H)
print('G11 part (b): overall factors of the nonlocal tables against the direct D = 4 kernel (units kappa^2 N^2)')
print('H = %s, x\' = %s, a\' = %s; kappa~ = kappa/12; ratios = direct / assembly' % (H, XP, AP))
print()

ref = {}
pdat = {}
for name, a, dx in POINTS:
    eta0, etap0 = -1 / (H * a), -1 / (H * AP)
    r2 = sum(d ** 2 for d in dx)
    y0 = L.exact(a * AP * H ** 2 * (r2 - (eta0 - etap0) ** 2))
    kk = L.closed_KK(H, a, AP, y0)
    xk = L.closed_X(H, a, AP, y0)          # per kappa kappa~
    ref[name] = {'KK': kk, 'Xkk': xk, 'CC': sp.Integer(0), 'KX': kk + xk / 12, 'TOT': kk + xk / 12}
    pdat[name] = (a, AP, y0)
    print('%s: a = %s, y = %s;  KK = %s,  X/(kappa kappa~) = %s,  total = %s'
          % (name, a, y0, mp.nstr(mp.mpf(sp.N(kk, 40)), 12), mp.nstr(mp.mpf(sp.N(xk, 40)), 12),
             mp.nstr(mp.mpf(sp.N(kk + xk / 12, 40)), 12)))
print()

results = {}
for label, kind, parts, sector in ASSEMBLIES:
    tab = L.combine(*parts)
    row = []
    for name, a, dx in POINTS:
        a0, ap0, y0 = pdat[name]
        val = ev.value(tab, a0, ap0, y0)
        r0, co = L.log_split(val)
        lx = L.Lg(y0 / 4)
        laa = L.Lg(a0 * ap0)
        c_lx = co.get(lx, 0)
        c_laa = co.get(laa, 0)
        c_mix = co.get(lx * laa, 0)
        num = L.numeric(val, a0, ap0, y0)
        dref = ref[name][sector]
        dnum = mp.mpf(sp.N(dref, 40))
        exact_equal = (c_lx == 0 and c_laa == 0 and c_mix == 0 and L.exact(r0 - dref) == 0)
        ratio = (dnum / num) if num != 0 else None
        row.append((name, num, dnum, ratio, c_lx, c_laa, c_mix, exact_equal))
    results[label] = row
    print(label)
    for (name, num, dnum, ratio, c_lx, c_laa, c_mix, ok) in row:
        rs = 'exact equality' if ok else ('direct/assembly = %s' % (mp.nstr(ratio, 8) if ratio is not None else 'inf (assembly 0)'))
        print('   %s: assembly = %s  [ln(y/4) coeff %s; ln(aa\') coeff %s; product %s]  -> %s'
              % (name, mp.nstr(num, 12), mp.nstr(mp.mpf(sp.N(c_lx, 30)), 8), mp.nstr(mp.mpf(sp.N(c_laa, 30)), 8),
                 mp.nstr(mp.mpf(sp.N(c_mix, 30)), 8), rs))
print()

# ------------------------------------------------------------------ exact weight fit
# Unknown weights w_j for a set of tables.  As functions of (x, x'), every table assembly has the form
# r0 + r1 ln(y/4) + r2 ln(aa') + r3 ln(y/4) ln(aa') with rational functions r_i, while the direct kernel is a rational
# function.  ln(y/4) and ln(aa') are algebraically independent over the rational functions (logarithms of
# multiplicatively independent rational functions), so an identity sum_j w_j T_j = K forces r1 = r2 = r3 = 0 and
# r0 = K identically, in particular at P1-P3.  These 12 point equations are therefore NECESSARY conditions: if they
# have no solution, no set of overall weights can turn the tables into the kernel.
print('Exact weight fit: weights w_j with sum_j w_j T_j = direct kernel at P1-P3 (logarithm coefficients must vanish)')
FITS = [
    ('corrected: II\'(R), III\'(canon) vs total', [T24_R, T26_CANON], 'TOT'),
    ('corrected: I\'(V5), II\'(R), III\'(canon) vs total', [T12_V5, T24_R, T26_CANON], 'TOT'),
    ('corrected: II\'(canon), III\'(R2) vs total', [T24_CANON, T26_R2], 'TOT'),
    ('printed C: I, II, III(v3) vs total', [C_I, C_II, C_III_v3], 'TOT'),
    ('printed C: II, III(v3) vs total', [C_II, C_III_v3], 'TOT'),
    ('printed B: VI, X vs total', [C_II, B_X], 'TOT'),
    ('printed: C II = B VI vs kinetic', [C_II], 'KK'),
    ('printed: C III(v3) vs cross per kappa kappa~', [C_III_v3], 'Xkk'),
    ('printed: A IV = C I vs CC (= 0), nontrivial weight?', [C_I], 'CC'),
]
FIT_RESULTS = {}
for label, tabs, sector in FITS:
    ws = sp.symbols('w0:%d' % len(tabs))
    eqs = []
    for name, a, dx in POINTS:
        a0, ap0, y0 = pdat[name]
        lx, laa = L.Lg(y0 / 4), L.Lg(a0 * ap0)
        parts = [L.log_split(ev.value(T, a0, ap0, y0)) for T in tabs]
        eqs.append(sum(w * p[0] for w, p in zip(ws, parts)) - ref[name][sector])
        for mono in (lx, laa, lx * laa):
            eqs.append(sum(w * p[1].get(mono, 0) for w, p in zip(ws, parts)))
    sol = sp.linsolve(eqs, *ws)
    if sector == 'CC':
        # homogeneous system: only the trivial solution means no nonzero weight makes the table vanish
        M = sp.Matrix([[sp.diff(e, w) for w in ws] for e in eqs])
        txt = 'rank %d of %d: %s' % (M.rank(), len(ws), 'only w = 0 (table never vanishes)' if M.rank() == len(ws) else 'nontrivial null weights')
    else:
        txt = ('no solution' if sol == sp.EmptySet else str(sol))
    FIT_RESULTS[label] = txt
    print('   %-52s -> %s' % (label, txt))
print()
print('SUMMARY (direct / assembly at P1, P2, P3; "=" means exact equality incl. vanishing logarithms)')
for label, kind, parts, sector in ASSEMBLIES:
    row = results[label]
    cells = []
    for (name, num, dnum, ratio, c_lx, c_laa, c_mix, ok) in row:
        if ok:
            cells.append('=')
        elif ratio is None:
            cells.append('(assembly 0)')
        else:
            cells.append(mp.nstr(ratio, 6))
    print('  %-62s sector %-4s %s' % (label, sector, ', '.join(cells)))
print('  exact weight fits:')
for label in FIT_RESULTS:
    print('    %-52s %s' % (label, FIT_RESULTS[label]))
print('  runtime %.0f s' % (time.time() - T0))
