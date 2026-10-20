"""check_G04b.py -- G04 part (b): Table X (and Table II) of Paper B against the cross 3-point self-mass evaluated
directly from the definition at D = 4, x != x'.

Paper B = arXiv:1704.05880v3.  Inputs: the definition (13) (p. 3) with the vertices of the printed Lagrangians (19)
and (21) (p. 4), both vertex orderings, derived by sympy's Euler-Lagrange routine (check_engine E1-E3); the graviton
propagator (40), (42)-(44), (45)-(48) at D = 4; iDelta_cf = (aa')^{D/2-1} F (58).  Units N = H^2/16pi^2 (so
N^2 = H^4/(4pi)^4), k = 2N:  iDelta_A = 4/y - 2 ln y + c + 2 ln(aa'),  iDelta_B = iDelta_C = 4/y,  iDelta_cf = aa' 4/y.
Targets (own reading of 150 dpi renders): Table X (p. 26, header kappa~^2 H^4/(4pi)^4) and Table II (p. 15).
Ledger tables (T26 corrected outputs (2)-(4), T19 corrected output (3), T26-1 V0, T26 (5) complete f_X).

Normalizations.  K = direct kernel as a coefficient of kappa kappa~ N^2 (kinetic coupling kappa, as B (21) gives;
ledger T18-1).  With the printed kinetic coupling kappa~ of (26)-(27) the kernel is kappa~^2 K.  A table T claims
-iM~^2 = (header unit) x T.  Reported ratios:
   r_kk  = (true kernel kappa kappa~ K) / (kappa~^2 T) = 12 K/T   [printed header, true kernel]
   r_tt  = (kappa~^2 K) / (kappa~^2 T) = K/T                     [printed header, kernel with printed coupling]
For tables in the unit kappa kappa~ (ledger, and C's Table III after Erratum item 3, which weights it by
(D-2)kappa^2/(8(D-1)) = kappa kappa~) the ratio K/T is the test.
Row 1 of Table X is taken as 2 ln x/x (Paper B) and as 0 (C after Erratum item 3).  Each printed version is also
tested with Table II added once more ("Table X + Table II"), since Table X already contains the Table II terms
(T26: V0 reproduces them in rows 4, 8, 9, 11).
Every table value is computed as v_1 + v_l ln(y0/4) exactly; the direct kernel is rational, so v_l must vanish.
Runtime  about 1 min.
"""
import time
from fractions import Fraction as Fr
from math import factorial
import mpmath as mp
import sympy as sp
import g04lib as L

mp.mp.dps = 30
T0 = time.time()
H = Fr(3, 2)
XP = (Fr(1, 7), -Fr(2, 5), Fr(3, 11))
AP = Fr(6, 5)
POINTS = [('P1', Fr(2), (Fr(1, 2), -Fr(1, 3), Fr(2, 5))),
          ('P2', Fr(1), (Fr(1, 3), Fr(1, 5), -Fr(1, 4))),
          ('P3', Fr(1, 3), (Fr(2), -Fr(3, 2), Fr(5, 4)))]
D = 4
KT = Fr(1, 12)
R_ = Fr

# ------------------------------------------------------------------------------- tables (key: (pref, nBox, nLap))
# basis: lam = ln x/x, om = 1/x, om2 = 1/x^2, lnx = ln x  (x = y/4)
TX_PRINTED = {   # B Table X, p. 26, unit kappa~^2 H^4/(4pi)^4
    ('aa3', 3, 0): {'lam': R_(2)}, ('aa3', 2, 0): {'lam': R_(-27)}, ('aa3', 1, 0): {'lam': R_(-378), 'om': R_(-59)},
    ('aa3', 0, 0): {'lam': R_(608), 'om': R_(-436)}, ('aa2s', 3, 0): {'lam': R_(1)},
    ('aa2s', 2, 0): {'lam': R_(-28), 'om': R_(1)}, ('aa2s', 1, 0): {'lam': R_(178), 'om': R_(-26)},
    ('aa2s', 0, 0): {'lam': R_(-252), 'om': R_(-66)},
    ('aa2', 0, 1): {'lnx': R_(-24), 'lam': R_(-142, 3), 'om': R_(508, 3)}, ('aa2', 1, 1): {'lam': R_(76, 3)},
    ('aa1s', 0, 1): {'lam': R_(-24), 'om': R_(58)}, ('aa1s', 1, 1): {'lam': R_(12), 'om': R_(4)},
    ('aa1', 0, 2): {'om': R_(4)}}
ROW1 = {('aa3', 3, 0): {'lam': R_(2)}}
TII_PRINTED = {('aa3', 0, 0): {'om': R_(-144)}, ('aa2s', 0, 0): {'om': R_(-192)},
               ('aa2', 0, 1): {'lnx': R_(-24)}, ('aa1s', 0, 1): {'om': R_(-8)}}          # p. 15, kappa~^2 unit
TII_LEDGER = {('aa1s', 0, 1): {'om': R_(16)}}                                          # T19 (3), kappa kappa~ unit
V0 = {  # T26-1: Table X assembled from the paper's own printed inputs (kappa~^2 unit, row 1 = 0 by T26-3)
    ('aa3', 2, 0): {'lam': R_(42)}, ('aa3', 1, 0): {'lam': R_(-410), 'om': R_(-54)},
    ('aa3', 0, 0): {'lam': R_(652), 'om': R_(-464)}, ('aa2s', 3, 0): {'lam': R_(1)},
    ('aa2s', 2, 0): {'lam': R_(-13), 'om': R_(1)}, ('aa2s', 1, 0): {'lam': R_(194), 'om': R_(-11)},
    ('aa2s', 0, 0): {'lam': R_(-344), 'om': R_(-20)},
    ('aa2', 0, 1): {'lnx': R_(-24), 'lam': R_(-152, 3), 'om': R_(508, 3)}, ('aa2', 1, 1): {'lam': R_(76, 3)},
    ('aa1s', 0, 1): {'lam': R_(-24), 'om': R_(124)}, ('aa1s', 1, 1): {'lam': R_(12), 'om': R_(-4)},
    ('aa1', 0, 2): {'om': R_(-4)}}
CANON = {('aa3', 3, 0): {'lam': R_(2)}, ('aa3', 2, 0): {'lam': R_(4), 'om': R_(2)},       # T26 (2), kk~ unit
         ('aa3', 1, 0): {'lam': R_(-40), 'om': R_(8)}, ('aa3', 0, 0): {'lam': R_(48), 'om': R_(-24)}}
R3 = {('aa3', 3, 0): {'lam': R_(2)}, ('aa3', 2, 0): {'lam': R_(4), 'om': R_(2)},           # T26 (3)
      ('aa3', 1, 0): {'lam': R_(-16), 'om': R_(8)}, ('aa3', 0, 0): {'om2': R_(24)},
      ('aa2s', 1, 0): {'lam': R_(-12)}, ('aa2s', 0, 0): {'lam': R_(24), 'om': R_(-12), 'om2': R_(-12)}}
R2 = {  # T26 (4)
    ('aa3', 4, 0): {'lam': R_(-5, 36)}, ('aa3', 3, 0): {'lam': R_(9, 2), 'om': R_(-5, 36)},
    ('aa3', 2, 0): {'lam': R_(-113, 6), 'om': R_(38, 9)}, ('aa3', 1, 0): {'lam': R_(178, 9), 'om': R_(1541, 18)},
    ('aa3', 0, 0): {'lam': R_(2), 'om': R_(-193), 'om2': R_(-18)},
    ('aa2s', 4, 0): {'lam': R_(5, 72)}, ('aa2s', 3, 0): {'lam': R_(-5, 24), 'om': R_(5, 72)},
    ('aa2s', 2, 0): {'lam': R_(6), 'om': R_(-5, 72)}, ('aa2s', 1, 0): {'lam': R_(-265, 18), 'om': R_(211, 36)},
    ('aa2s', 0, 0): {'lam': R_(6), 'om': R_(-3), 'om2': R_(9)},
    ('aa2', 2, 1): {'lam': R_(1, 3)}, ('aa2', 1, 1): {'lam': R_(-7), 'om': R_(1, 3)},
    ('aa2', 0, 1): {'lam': R_(38, 3), 'om': R_(23)},
    ('aa1s', 2, 1): {'lam': R_(-1)}, ('aa1s', 1, 1): {'lam': R_(20, 3), 'om': R_(-1)},
    ('aa1s', 0, 1): {'lam': R_(-28, 3), 'om': R_(14, 3)},
    ('aa1', 0, 2): {'om': R_(-4), 'lnx': R_(-32, 3)}}
DROPPED_LOG = {('aa1', 0, 2): {'lnx': R_(-32, 3)}}                                        # T26-2
# T26 (5): complete D = 4 R2 coefficient functions, units N^2, as functions of y (ln y written as ln(y))
yv = sp.Symbol('y', positive=True)
FX_R2 = {'beta1': 384 / yv - 384 / yv**2, 'beta2': -96 / yv**2 - 128 / yv**3,
         'gamma1': -768 / yv + 1344 / yv**2 + 4928 / yv**3 - 13824 / yv**4 + 20480 / yv**5,
         'gamma2': 576 / yv**2 + 768 / yv**3 + 3712 / yv**4 - 10240 / yv**5,
         'gamma3': -384 / yv**2 - 768 / yv**3, 'delta': sp.Rational(32, 3) / yv**2,
         'eps1': 160 / yv + sp.Rational(208, 3) / yv**2 - sp.Rational(128, 3) / yv**3,
         'eps2': -sp.Rational(128, 3) / yv - sp.Rational(224, 3) / yv**2 + sp.Rational(128, 3) / yv**3,
         'eps3': -sp.Rational(64, 3) / yv + sp.Rational(32, 3) / yv**2,
         'zeta': -16 / yv - sp.Rational(32, 3) * sp.log(yv)}


def combine(*pairs):
    out = {}
    for tab, c in pairs:
        for k, row in tab.items():
            r = out.setdefault(k, {})
            for b, v in row.items():
                r[b] = r.get(b, 0) + c * v
    return out


VERSIONS = [  # (key, label, table, unit) unit 'tt' = kappa~^2 header (printed), 'kk' = kappa kappa~
    ('B', 'printed B Table X, row 1 = 2 ln x/x', TX_PRINTED, 'tt'),
    ('B+II', 'printed B Table X + printed Table II', combine((TX_PRINTED, 1), (TII_PRINTED, 1)), 'tt'),
    ('C', 'printed, row 1 = 0 (= C Table III, Erratum item 3)', combine((TX_PRINTED, 1), (ROW1, -1)), 'tt'),
    ('C+II', 'row 1 = 0 + printed Table II', combine((TX_PRINTED, 1), (ROW1, -1), (TII_PRINTED, 1)), 'tt'),
    ('Ckk', 'row 1 = 0, unit kappa kappa~ (C after Erratum)', combine((TX_PRINTED, 1), (ROW1, -1)), 'kk'),
    ('V0', 'T26-1: Table X of the printed inputs', V0, 'tt'),
    ('CAN', 'LEDGER: T26 canonical', CANON, 'kk'),
    ('R3', 'LEDGER: T26 R3', R3, 'kk'),
    ('R2', 'LEDGER: T26 R2', R2, 'kk'),
    ('R2-dl', 'ablation: R2 without the dropped f_zeta log (T26-2)', combine((R2, 1), (DROPPED_LOG, -1)), 'kk'),
    ('R2+II', 'ablation: R2 + ledger Table II once more', combine((R2, 1), (TII_LEDGER, 1)), 'kk'),
    ('CAN+r1', 'ablation: canonical without row 1', combine((CANON, 1), (ROW1, -1)), 'kk'),
    ('R2-IIp', 'ablation: R2 with printed Table II (x 1/12) for ledger II',
     combine((R2, 1), (TII_LEDGER, -1), (TII_PRINTED, Fr(1, 12))), 'kk'),
]


def basis_ders(y0, N):
    """f^(k)(y0) for om = 4/y, om2 = 16/y^2, lam_nc = ln(y/y0) 4/y, lnx_nc = ln(y/y0), one = 1."""
    y0s = sp.Rational(y0.numerator, y0.denominator)
    out = {}
    for name, e in (('om', 4 / yv), ('om2', 16 / yv**2), ('lam_nc', sp.log(yv / y0s) * 4 / yv),
                    ('lnx_nc', sp.log(yv / y0s)), ('one', sp.Integer(1))):
        ds = []
        for k in range(N + 1):
            v = sp.Rational(sp.diff(e, yv, k).subs(yv, y0s))
            ds.append(Fr(int(v.p), int(v.q)))
        out[name] = ds
    return out


def eval_table(tab, pt, eng, bd):
    """{'1': rational part, 'lx': coefficient of ln(y0/4)}."""
    out = {'1': Fr(0), 'lx': Fr(0)}
    for (pref, nb, nl), row in tab.items():
        fac = L.table_prefactor(pref, pt) * H ** (4 - 2 * nb - 2 * nl)
        for b, c in row.items():
            if b == 'om':
                comp = {'1': eng.on_ders(nb, nl, bd['om'])}
            elif b == 'om2':
                comp = {'1': eng.on_ders(nb, nl, bd['om2'])}
            elif b == 'lam':
                comp = {'1': eng.on_ders(nb, nl, bd['lam_nc']), 'lx': eng.on_ders(nb, nl, bd['om'])}
            elif b == 'lnx':
                comp = {'1': eng.on_ders(nb, nl, bd['lnx_nc']), 'lx': eng.on_ders(nb, nl, bd['one'])}
            else:
                raise KeyError(b)
            for kk, v in comp.items():
                out[kk] += c * fac * v
    return out


def mpf(q):
    return mp.mpf(q.numerator) / q.denominator


# ------------------------------------------------------------------------------- direct kernel
T = L.tensors(D)
tC, rC, _, _ = L.vertex_terms(D, 'C', KT)
tK, rK, _, _ = L.vertex_terms(D, 'K', 1)
print('vertices from B (19), (21): %d and %d terms, reconstruction residuals %s, %s' % (len(tC), len(tK), rC, rK))
print('units: N^2 = H^4/(4pi)^4; kappa = 1, kappa~ = 1/12; K = kernel / (kappa kappa~ N^2); H = %s, x\' = %s, a\' = %s'
      % (H, XP, AP))
print()
summary = {}
for name, a, dx in POINTS:
    xs = tuple(XP[i] + dx[i] for i in range(3))
    pb = L.Point(D, H, a, AP, xs, XP, mode='bi', caps=(3, 3))
    y0 = pb.y0
    assert y0 > 0
    one = pb.one
    zero = one.scale(0)
    F4 = pb.fy([4 * (-1) ** k * factorial(k) / y0 ** (k + 1) for k in range(7)])
    lny = pb.fy([0] + [Fr((-1) ** (k + 1) * factorial(k - 1)) / y0 ** k for k in range(1, 7)])
    lnaa = pb.ln_aap_nc()
    G = pb.aap_pow(1) * F4
    CK = lambda JA, JB, JC: L.cross_kernel(D, tC, tK, T, {'A': JA, 'B': JB, 'C': JC}, G)
    tot = lambda ck: sum(ck['3K'].values()) + sum(ck['K3'].values())
    k_1y = CK(F4, F4, F4)
    k_lny = CK(lny, zero, zero)
    k_laa = CK(lnaa, zero, zero)
    k_one = CK(one, zero, zero)
    normal = (tot(k_1y) - 2 * tot(k_lny)) / KT
    logpart = 2 * tot(k_laa) / KT
    K = normal + logpart
    o3K = (sum(k_1y['3K'].values()) - 2 * sum(k_lny['3K'].values()) + 2 * sum(k_laa['3K'].values())) / KT
    tw = L.twelve_terms(D, F4 - lny.scale(2) + lnaa.scale(2), F4, F4, G)
    via104 = sum(tw.values())
    p = a * AP
    closed = -1536 * H ** 4 * p ** 3 * (y0 + 4) / y0 ** 4
    print('%s: a = %s, y0 = %s = %.6f' % (name, a, y0, float(y0)))
    print('   definition (13)+(19)+(21):  K = %s = %.12e' % (K, float(K)))
    print('     normal part (A = 4/y - 2 ln y) %s ; k ln(aa\') part %s' % (normal, logpart))
    print('     T^A, T^B, T^C parts of the 1/y pieces: %s ; their sum %.6e'
          % (', '.join('%.6e' % float((k_1y['3K'][I] + k_1y['K3'][I]) / KT) for I in 'ABC'), float(tot(k_1y) / KT)))
    print('     constant in iDelta_A (c, ln y0, ln a0a0\'): %s' % tot(k_one))
    print('     ordering 3K alone: %.6e ; K3 alone: %.6e  (A (29) keeps only 3K: ratio 3K/full = %.6f)'
          % (float(o3K), float(K - o3K), float(o3K / K)))
    print('     exact: 2 x (3K alone) - K = %s ; 3K - K3 = %s' % (2 * o3K - K, o3K - (K - o3K)))
    print('     twelve terms (104) x 1: %s ; minus definition: %s' % (via104, via104 - K))
    print('     T26 closed form -1536 H^4 (aa\')^3 (y+4)/y^4 = %s ; minus definition: %s' % (closed, closed - K))
    pu = L.Point(D, H, a, AP, xs, XP, mode='uni', N=8)
    eng = L.OpEngine(pu)
    bd = basis_ders(y0, 8)
    lx = mp.log(mpf(y0) / 4)
    # log part vs Table II
    for lab, tab, unit in (('ledger Table II (T19, kk~)', TII_LEDGER, 'kk'), ('printed Table II (k~^2)', TII_PRINTED, 'tt')):
        v = eval_table(tab, pu, eng, bd)
        vn = mpf(v['1']) + mpf(v['lx']) * lx
        print('     log part vs %-28s table %s (ln x coeff %s); K_log/T = %s%s'
              % (lab, mp.nstr(vn, 12), v['lx'], mp.nstr(mpf(logpart) / vn, 10),
                 ('' if unit == 'kk' else ' ; 12 K_log/T = %s' % mp.nstr(12 * mpf(logpart) / vn, 10))))
    # normal part vs T26 complete f_X (R2, D = 4)
    s_ = Fr(0)
    for op, f in FX_R2.items():
        ders = []
        y0s = sp.Rational(y0.numerator, y0.denominator)
        fnc = f.subs(sp.log(yv), sp.log(yv / y0s))          # ln y -> ln(y/y0): drops a constant (killed by Lap^2)
        for k in range(5):
            v = sp.Rational(sp.diff(fnc, yv, k).subs(yv, y0s))
            ders.append(Fr(int(v.p), int(v.q)))
        s_ += L.B_operator(op, pu, eng, ders)
    print('     normal part vs sum_X X[f_X] (T26 (5), complete R2 functions at D = 4): difference %s' % (s_ - normal))
    print('   Table X versions:')
    res = {}
    for key, lab, tab, unit in VERSIONS:
        v = eval_table(tab, pu, eng, bd)
        vn = mpf(v['1']) + mpf(v['lx']) * lx
        exact = v['1'] == K and v['lx'] == 0
        r_tt = mpf(K) / vn
        res[key] = r_tt
        if unit == 'tt':
            print('     %-7s %-50s K/T = %-14s 12K/T = %-14s ln(y0/4) coeff %-12s rel.res |T-12K|/|12K| %s'
                  % (key, lab, mp.nstr(r_tt, 8), mp.nstr(12 * r_tt, 8), mp.nstr(mpf(v['lx']), 6),
                     mp.nstr(abs(vn - 12 * mpf(K)) / abs(12 * mpf(K)), 4)))
        else:
            print('     %-7s %-50s K/T = %-14s %s ln(y0/4) coeff %-12s rel.res %s'
                  % (key, lab, mp.nstr(r_tt, 12), '[EXACT]' if exact else '       ', mp.nstr(mpf(v['lx']), 6),
                     mp.nstr(abs(vn - mpf(K)) / abs(mpf(K)), 4)))
    summary[name] = res
    print()

print('SUMMARY: K/T at P1, P2, P3 (for k~^2-header tables the true-kernel ratio is 12 K/T)')
for key, lab, _, unit in VERSIONS:
    print('  %-7s %-52s %s' % (key, lab, ', '.join(mp.nstr(summary[n][key], 8) for n, _, _ in POINTS)))
print('runtime %.1f s' % (time.time() - T0))
