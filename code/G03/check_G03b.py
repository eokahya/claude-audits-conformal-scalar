"""check_G03b.py -- G03 part (b): Table VI of Paper B against the kinetic 3-point self-mass evaluated directly, D = 4.

Paper B = arXiv:1704.05880v3.  Inputs: the definition (13) (p. 3) with the vertex of the printed Lagrangian (21)
(p. 4), derived by sympy's Euler-Lagrange routine (check_engine E4); the graviton propagator (40), (42)-(44) and
(45)-(48) at D = 4 (p. 6-7: the n-series vanish at D = 4, the text below (48)); iDelta_cf = (aa')^{D/2-1} F (58),
F -> H^2/(4pi)^2 x^-1 (75).  Targets: Table VI (p. 23) and Table I (p. 11), own reading of 300 dpi renders.
Ledger tables: T24 corrected Table VI (representation R) and T24's canonical representation; T15 corrected Table I.

Purpose
  (b0) -iM^2_3ptK(x;x') at x != x' (D = 4) from (13)+(21): component contraction of the vertex with the full tensor
       propagator, with the actual functions (units N = H^2/16pi^2, kappa = 1)
          iDelta_A = 4/y - 2 ln y + c + 2 ln(aa')  (k = 2N),   iDelta_B = iDelta_C = 4/y,   iDelta_cf = aa' 4/y,
       exact rationals at three spacelike points.  Controls: the constant c and the constant part of the logs give 0
       (so the result is independent of c); the nine terms of (62) give the same; T24's closed form
       -H^4[384 p^3/y^3 + 1920 p^2 (a-a')^2/y^4] is reproduced; split into normal part and k ln(aa') part.
  (b1)-(b4) printed Table VI evaluated literally (rows = prefactor x Box^n Lap^m H^(4-2n-2m) on functions of x = y/4,
       Box of (55); ln(aa') entries multiply), in units kappa^2 H^4/(4pi)^4 = kappa^2 N^2:
          b1  Table I included completely (Table I's 12 ln x added to row 9, which the printed Table VI lacks);
          b2  as printed (12 ln x omitted);
          b3  Table I recomputed with y-derivatives: printed Table I replaced by printed (72) evaluated with
              d/dy and I = int dy (B (84)) [entries derived in the notes];
          b4  printed Table I replaced by the ledger Table I (T15-4).
       Ledger: LR = T24 corrected Table VI (representation R); LC = T24 canonical representation; ablations of LR.
  For every version: value at each point, ratio direct/table, relative residual, and the coefficients of
  ln(y0/4), ln(a0 a0') and their product (which must vanish, since the direct kernel is rational).
Expected  (b0) exact agreement of all routes with the closed form; LR = LC = direct exactly; printed versions fail
          with point-dependent ratios.
Runtime   about 10 s.
"""
import time
from fractions import Fraction as Fr
from math import factorial
import mpmath as mp
import sympy as sp
import g03lib as L

mp.mp.dps = 30
T0 = time.time()
H = Fr(3, 2)
XP = (Fr(1, 7), -Fr(2, 5), Fr(3, 11))
AP = Fr(6, 5)
POINTS = [('P1', Fr(2), (Fr(1, 2), -Fr(1, 3), Fr(2, 5))),
          ('P2', Fr(1), (Fr(1, 3), Fr(1, 5), -Fr(1, 4))),
          ('P3', Fr(1, 3), (Fr(2), -Fr(3, 2), Fr(5, 4)))]
D = 4


def xs_of(dx):
    return tuple(XP[i] + dx[i] for i in range(3))


# ------------------------------------------------------------------------------------------- tables
R_ = Fr
# rows: key (pref, nBox, nLap) -> dict basis -> coeff; basis: lam = ln x/x, om = 1/x, lnx = ln x, and 'L_*' = ln(aa') * *
TVI_PRINTED = {
    ('aa3', 3, 0): {'lam': R_(1, 3)},
    ('aa3', 2, 0): {'lam': R_(-3, 2)},
    ('aa3', 1, 0): {'lam': R_(25), 'om': R_(-3, 2)},
    ('aa3', 0, 0): {'lam': R_(-44), 'om': R_(-26), 'L_om': R_(-30)},
    ('aa2s', 3, 0): {'lam': R_(-1, 6)},
    ('aa2s', 2, 0): {'lam': R_(7, 6), 'om': R_(-1, 6)},
    ('aa2s', 1, 0): {'lam': R_(1, 3), 'om': R_(5, 6)},
    ('aa2s', 0, 0): {'lam': R_(-4), 'om': R_(-7, 2)},
    ('aa2', 0, 1): {'lam': R_(4), 'om': R_(-14), 'L_lnx': R_(9), 'L_om': R_(20)},
    ('aa2', 1, 1): {'lam': R_(8, 3), 'om': R_(1, 3)},
    ('aa2', 2, 1): {'lam': R_(1, 3)},           # printed operator "(aa')^2 H^2 Lap Box^2": read as /H^2 (T24-5)
    ('aa1s', 0, 1): {'lam': R_(22, 3), 'om': R_(-67, 6), 'L_om': R_(12)},
    ('aa1s', 1, 1): {'lam': R_(-11, 3), 'om': R_(4, 6)},
    ('aa1', 0, 2): {'lnx': R_(-1), 'om': R_(16, 3), 'L_lnx': R_(2), 'L_om': R_(-2)},
}
TI_PRINTED = {
    ('aa3', 0, 0): {'om': R_(-48), 'L_om': R_(-30)},
    ('aa2', 0, 1): {'lnx': R_(12), 'om': R_(-10), 'L_lnx': R_(9), 'L_om': R_(20)},
    ('aa1s', 0, 1): {'om': R_(-6), 'L_om': R_(12)},
    ('aa1', 0, 2): {'lnx': R_(-1), 'L_lnx': R_(2), 'L_om': R_(-2)},
}
# printed (72) evaluated with y-calculus (F = 2/x in units kappa^2 k -> kappa^2 N^2 is factor 8 on F = 1/(4pi^2 y)...):
# kappa^2 k F = 2/x, kappa^2 k I[F] = 8 ln y = 8 ln x + const (const killed by Lap), yF' = -F  (see notes, G03:TIy)
TI_Y = {
    ('aa3', 0, 0): {'om': R_(-48), 'L_om': R_(-30)},
    ('aa2', 0, 1): {'lnx': R_(48), 'om': R_(2), 'L_lnx': R_(36), 'L_om': R_(-4)},
    ('aa1s', 0, 1): {},
    ('aa1', 0, 2): {'lnx': R_(-4), 'L_lnx': R_(8), 'L_om': R_(-2)},
}
TI_LEDGER = {('aa2', 0, 1): {'om': R_(4)}, ('aa1', 0, 2): {'lnx': R_(-8)}}          # T15-4
TVI_LEDGER_R = {                                                                       # T24 corrected output (2)
    ('aa3', 3, 0): {'lam': R_(1, 3)},
    ('aa3', 2, 0): {'lam': R_(-28, 3), 'om': R_(-35, 3)},
    ('aa3', 1, 0): {'lam': R_(209, 6), 'om': R_(-8, 3)},
    ('aa3', 0, 0): {'lam': R_(-35), 'om': R_(107, 2)},
    ('aa2s', 3, 0): {'lam': R_(-1, 6)},
    ('aa2s', 2, 0): {'lam': R_(17, 12), 'om': R_(-1, 6)},
    ('aa2s', 1, 0): {'lam': R_(-11, 3), 'om': R_(-23, 12)},
    ('aa2s', 0, 0): {'lam': R_(3), 'om': R_(9, 2)},
    ('aa2', 0, 1): {'lam': R_(16, 3), 'om': R_(25, 3)},
    ('aa2', 1, 1): {'lam': R_(-10, 3), 'om': R_(1, 3)},
    ('aa2', 2, 1): {'lam': R_(1, 3)},
    ('aa1s', 0, 1): {'lam': R_(-26, 3), 'om': R_(-55, 3)},
    ('aa1s', 1, 1): {'lam': R_(14, 3), 'om': R_(49, 6), 'lnx': R_(6)},
    ('aa1s', 2, 1): {'lam': R_(-1, 6)},
    ('aa1', 0, 2): {'lnx': R_(-16), 'om': R_(-2, 3)},
}
DROPPED_LOGS = {('aa1s', 1, 1): {'lnx': R_(6)}, ('aa1', 0, 2): {'lnx': R_(-8)}}         # T24-6
TVI_LEDGER_CANON = {                                                                   # T24 corrected output (4)
    ('aa3', 3, 0): {'lam': R_(-5, 4)},
    ('aa3', 2, 0): {'lam': R_(8), 'om': R_(-5, 4)},
    ('aa3', 1, 0): {'lam': R_(-17), 'om': R_(11, 2)},
    ('aa3', 0, 0): {'lam': R_(12), 'om': R_(-6)},
    ('aa2s', 3, 0): {'lam': R_(5, 8)},
    ('aa2s', 2, 0): {'lam': R_(-5, 2), 'om': R_(5, 8)},
    ('aa2s', 1, 0): {'lam': R_(5, 2), 'om': R_(-5, 4)},
}


def combine(*pairs):
    out = {}
    for tab, c in pairs:
        for k, row in tab.items():
            r = out.setdefault(k, {})
            for b, v in row.items():
                r[b] = r.get(b, 0) + c * v
    return out


ADD12 = {('aa2', 0, 1): {'lnx': R_(12)}}
VERSIONS = [
    ('b1', 'printed Table VI + Table I 12 ln x (Table I fully included)', combine((TVI_PRINTED, 1), (ADD12, 1))),
    ('b2', 'printed Table VI as printed (12 ln x omitted)', TVI_PRINTED),
    ('b3', 'printed Table VI with Table I recomputed in y (printed (72))',
     combine((TVI_PRINTED, 1), (ADD12, 1), (TI_PRINTED, -1), (TI_Y, 1))),
    ('b4', 'printed Table VI with the ledger Table I (T15-4)',
     combine((TVI_PRINTED, 1), (ADD12, 1), (TI_PRINTED, -1), (TI_LEDGER, 1))),
    ('LR', 'LEDGER: T24 corrected Table VI (representation R)', TVI_LEDGER_R),
    ('LC', 'LEDGER: T24 canonical representation', TVI_LEDGER_CANON),
    ('LR-dl', 'ablation: LR without the dropped logs (T24-6)', combine((TVI_LEDGER_R, 1), (DROPPED_LOGS, -1))),
    ('LR-TIp', 'ablation: LR with printed Table I instead of T15', combine((TVI_LEDGER_R, 1), (TI_LEDGER, -1), (TI_PRINTED, 1))),
    ('LR-TIy', 'ablation: LR with Table I = printed (72) in y-calculus', combine((TVI_LEDGER_R, 1), (TI_LEDGER, -1), (TI_Y, 1))),
    ('LR-11', 'ablation: LR without the new row (aa\')sigma Lap Box^2/H^2 (T24-4)',
     combine((TVI_LEDGER_R, 1), ({('aa1s', 2, 1): {'lam': R_(-1, 6)}}, -1))),
]


# ------------------------------------------------------------------------------------------- evaluation helpers
def basis_ders(y0, N):
    """f^(k)(y0) for om = 4/y, lam_nc = (ln(y/4) - ln(y0/4)) 4/y = ln(y/y0) 4/y, lnx_nc = ln(y/y0), one = 1."""
    yv = sp.Symbol('y', positive=True)
    y0s = sp.Rational(y0.numerator, y0.denominator)
    out = {}
    for name, e in (('om', 4 / yv), ('lam_nc', sp.log(yv / y0s) * 4 / yv), ('lnx_nc', sp.log(yv / y0s)), ('one', sp.Integer(1))):
        ds = []
        for k in range(N + 1):
            v = sp.nsimplify(sp.diff(e, yv, k).subs(yv, y0s))
            assert v.is_Rational, (name, k, v)
            ds.append(Fr(int(v.p), int(v.q)))
        out[name] = ds
    return out


def eval_table(tab, pt, eng, bd, Hval):
    """value of sum_rows prefactor Box^nb Lap^nl H^(4-2nb-2nl) [row], as dict {'1','lx','la','la*lx'} of Fractions,
    lx = ln(y0/4), la = ln(a0 a0')."""
    out = {'1': Fr(0), 'lx': Fr(0), 'la': Fr(0), 'la*lx': Fr(0)}
    for (pref, nb, nl), row in tab.items():
        fac = L.table_prefactor(pref, pt) * Hval ** (4 - 2 * nb - 2 * nl)
        op = {b: eng.on_ders(nb, nl, bd[b]) for b in bd}
        for b, c in row.items():
            Lpart = b.startswith('L_')
            base = b[2:] if Lpart else b
            if base == 'om':
                comp = {'1': op['om']}
            elif base == 'lam':
                comp = {'1': op['lam_nc'], 'lx': op['om']}
            elif base == 'lnx':
                comp = {'1': op['lnx_nc'], 'lx': op['one']}
            else:
                raise KeyError(b)
            for kk, v in comp.items():
                key = kk if not Lpart else ('la' if kk == '1' else 'la*lx')
                out[key] += c * fac * v
    return out


def num(v, lx, la):
    f = lambda q: mp.mpf(q.numerator) / q.denominator
    return f(v['1']) + f(v['lx']) * lx + f(v['la']) * la + f(v['la*lx']) * la * lx


# ------------------------------------------------------------------------------------------- (b0) direct kernel
terms, resid = L.kinetic_vertex(D)
T = L.tensors(D)
print('vertex from B (21): %d terms, reconstruction residual %s' % (len(terms), resid))
print('units: kappa^2 N^2 = kappa^2 H^4/(4 pi)^4; H = %s; x\' = %s, a\' = %s' % (H, XP, AP))
print()
results = {}
for name, a, dx in POINTS:
    xs = xs_of(dx)
    pb = L.Point(D, H, a, AP, xs, XP, mode='bi')
    y0 = pb.y0
    assert y0 > 0
    one = pb.one
    F4 = pb.fy([4 * (-1) ** k * factorial(k) / y0 ** (k + 1) for k in range(5)])        # 4/y
    lny = pb.fy([0] + [Fr((-1) ** (k + 1) * factorial(k - 1)) / y0 ** k for k in range(1, 5)])   # ln y - ln y0
    lnaa = pb.ln_aap_nc()
    G = pb.aap_pow(1) * F4
    zero = one.scale(0)
    K = lambda JA, JB, JC: L.direct_kernel(D, terms, T, {'A': JA, 'B': JB, 'C': JC}, G)
    k_1y = K(F4, F4, F4)                         # 1/y parts of A, B, C
    k_lny = K(lny, zero, zero)                   # (ln y - ln y0) in A
    k_laa = K(lnaa, zero, zero)                  # (ln(aa') - ln(a0a0')) in A
    k_one = K(one, zero, zero)                   # constant in A
    normal = sum(k_1y.values()) - 2 * k_lny['A']
    logpart = 2 * k_laa['A']
    direct = normal + logpart                    # + (c - 2 ln y0 + 2 ln a0a0') * k_one (= 0, printed below)
    # (62) route
    JA = F4 - lny.scale(2) + lnaa.scale(2)
    t = L.nine_terms(D, JA, F4, F4, G)
    c62 = L.C62(D)
    via62 = sum(c62[i] * t[i] for i in range(1, 10))
    t_one = L.nine_terms(D, one, zero, zero, G)
    via62_one = sum(c62[i] * t_one[i] for i in range(1, 5))
    p = a * AP
    closed = -H ** 4 * (384 * p ** 3 / y0 ** 3 + 1920 * p ** 2 * (a - AP) ** 2 / y0 ** 4)
    # largest single contribution for scale
    print('%s: a = %s, y0 = %s = %.6f, u = (a^2+a\'^2)/(aa\') = %s' % (name, a, y0, float(y0), (a * a + AP * AP) / p))
    print('   (b0) definition (13)+(21):   -iM^2 = %s = %.12e' % (direct, float(direct)))
    print('        T^A, T^B, T^C parts of the 1/y pieces: %.6e, %.6e, %.6e;  -2 ln y piece: %.6e'
          % (float(k_1y['A']), float(k_1y['B']), float(k_1y['C']), float(-2 * k_lny['A'])))
    print('        normal part (A = 4/y - 2 ln y): %s ;  k ln(aa\') part: %s' % (normal, logpart))
    print('        sum of the three 1/y pieces (exact) = %s  [the kernel comes from -2 ln y and k ln(aa\') only]' % sum(k_1y.values()))
    print('        constant in iDelta_A (multiplies c - 2 ln y0 + 2 ln a0a0\'): (13)+(21) %s, (62) %s' % (k_one['A'], via62_one))
    print('        nine terms of (62): %s ;  difference %s' % (via62, via62 - direct))
    print('        T24 closed form -H^4[384 p^3/y^3 + 1920 p^2 (a-a\')^2/y^4] = %s ;  difference %s' % (closed, closed - direct))
    pu = L.Point(D, H, a, AP, xs, XP, mode='uni', N=6)
    eng = L.OpEngine(pu)
    bd = basis_ders(pu.y0, 6)
    lx = mp.log(mp.mpf(y0.numerator) / y0.denominator / 4)
    la = mp.log(mp.mpf(p.numerator) / p.denominator)
    dnum = mp.mpf(direct.numerator) / direct.denominator
    # Table I check against the direct k ln(aa') part
    print('   Table I vs the direct k ln(aa\') part (%s = %.10f):' % (logpart, float(logpart)))
    for lab, tab in (('printed Table I', TI_PRINTED), ('printed (72) in y-calculus', TI_Y), ('ledger Table I (T15)', TI_LEDGER)):
        v = eval_table(tab, pu, eng, bd, H)
        vn = num(v, lx, la)
        print('     %-28s value %s ; [1: %.6e, ln x: %.6e, ln(aa\'): %.6e, ln(aa\')ln x: %.6e]; minus direct = %s'
              % (lab, mp.nstr(vn, 15), float(v['1']), float(v['lx']), float(v['la']), float(v['la*lx']),
                 mp.nstr(vn - mp.mpf(logpart.numerator) / logpart.denominator, 10)))
    print('   Table VI versions vs direct:')
    res = {}
    for key, lab, tab in VERSIONS:
        v = eval_table(tab, pu, eng, bd, H)
        vn = num(v, lx, la)
        exact0 = (v['1'] == direct and v['lx'] == 0 and v['la'] == 0 and v['la*lx'] == 0)
        res[key] = (vn, v)
        print('     %-7s %-62s value %s  ratio direct/table %s  rel.res %s%s'
              % (key, lab, mp.nstr(vn, 12), mp.nstr(dnum / vn, 10) if vn != 0 else 'inf',
                 mp.nstr(abs(vn - dnum) / abs(dnum), 4), '  [EXACT]' if exact0 else ''))
        if not exact0:
            print('             components: 1: %.6e (direct %.6e), ln x: %.6e, ln(aa\'): %.6e, ln(aa\') ln x: %.6e'
                  % (float(v['1']), float(direct), float(v['lx']), float(v['la']), float(v['la*lx'])))
    # literal row 11 operator reading (H^2 instead of 1/H^2): changes b2 by (H^4 - 1) x row 11
    r11 = eval_table({('aa2', 2, 1): {'lam': R_(1, 3)}}, pu, eng, bd, H)
    r11n = num(r11, lx, la)
    b2lit = res['b2'][0] + (H ** 4 - 1) * r11n
    print('     b2-lit  printed with row 11 literally (aa\')^2 H^2 Lap Box^2: value %s  ratio %s'
          % (mp.nstr(b2lit, 12), mp.nstr(dnum / b2lit, 10)))
    # attribution of the printed failure (b2) relative to LR
    parts = {
        'Table I (printed incl. 12 ln x -> T15)': num(eval_table(combine((TI_PRINTED, 1), (TI_LEDGER, -1)), pu, eng, bd, H), lx, la),
        '12 ln x omitted from row 9': num(eval_table(ADD12, pu, eng, bd, H), lx, la) * -1,
        'dropped logs (T24-6)': -num(eval_table(DROPPED_LOGS, pu, eng, bd, H), lx, la),
    }
    rest = res['b2'][0] - dnum - sum(parts.values())
    print('   attribution of b2 - direct = %s:' % mp.nstr(res['b2'][0] - dnum, 12))
    for k_, v_ in parts.items():
        print('       %-42s %s' % (k_, mp.nstr(v_, 12)))
    print('       %-42s %s' % ('rest (Totals/rows/assembly, T16/T17/T24)', mp.nstr(rest, 12)))
    results[name] = (dnum, res)
    print()

print('SUMMARY: ratio direct/table at P1, P2, P3')
for key, lab, _ in VERSIONS:
    print('  %-7s %-62s %s' % (key, lab, ', '.join(mp.nstr(results[n][0] / results[n][1][key][0], 8) for n, _, _ in POINTS)))
print('runtime %.1f s' % (time.time() - T0))
