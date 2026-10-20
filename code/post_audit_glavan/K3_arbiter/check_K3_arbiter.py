"""check_K3_arbiter.py -- K3: arbitration by the definition of the one-loop self-mass at x != x' (D = 4).

Post-audit comparison, made at the author's request after the audit was finished; the audit's results are fixed and
none of its engines is modified here (they are imported in place by k3_engines.py).

Question.  At x != x' the complete one-loop self-mass -iM~^2(x;x') of the rescaled conformally coupled scalar is
finite and nonlocal.  Two closed forms are compared with the definition:
  (i)  the audit's corrected kernel, T27 corrected output (5):
           -(2 kappa^2/pi^4) [ H^2/Dx^6 + 1/(aa' Dx^8) + (15/4) H^2 Deta^2/Dx^8 ];
  (ii) the nonlocal part of D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020),
       arXiv:2003.02549, Eq. (115), transcribed from the rendered PDF (glavan115.py) and evaluated literally:
           derivatives applied as printed, logarithms kept formal, additive constants (ln mu^2, ln(H^2/4) and the
           -/+ i pi of a timelike Dx^2) kept as free symbols that must drop out.

Definition, primary route (units kappa^2 N^2 = kappa^2 H^4/(4 pi)^4, kappa = 1, kappa~ = 1/12, H = 3/2):
    DEF = CC[G02] + KK[G03] + 3K[G04] + K3[G04].
The 4-point term and the counterterms are local (delta^4 and derivatives) and vanish at x != x'.
Second routes: CC and KK from G04's pair_kernel; KK and cross from T27's canon (symbolic B (62), (104)); all four
parts from G11's independent Engine4; the T24 (KK) and T26 (cross) closed forms part by part.
Part by part against Glavan et al. Sec. 3.2 (same split of the vertices): KK vs (60) (aa), 3K + K3 vs (81)
(ab+ba), CC vs (98) (bb, purely local, so its nonlocal part is 0).
Controls (should fail): (c1) cross weight kappa~^2 as printed in B (26)-(27) instead of kappa kappa~; (c2) one cross
ordering only (A (29)); (c3) KK alone; (c4) cross alone; (g1)-(g3) misreadings V1-V3 of (115) (glavan115.terms).
Symbolic part: the canonical form of KK + (1/12) cross from T27's canon equals (i) (identity in a, a', y).

Points: 6 spacelike and 7 timelike pairs, exact rationals (k3_engines.POINTS).
Runtime: about 15 s (one process).
"""
import time
from fractions import Fraction as Fr
import mpmath as mp
import k3_engines as E
import glavan115 as G

mp.mp.dps = 30
T0 = time.time()


def f30(q, d=25):
    return mp.nstr(mp.mpf(q.numerator) / q.denominator, d) if q != 0 else '0'


def rel(a, b):
    """relative residual |a - b|/|a| as an exact Fraction."""
    return abs(a - b) / abs(a)


def rstr(q):
    return 'exactly 0' if q == 0 else '%.3e' % float(q)


print('K3: arbitration by the definition, D = 4, x != x\' (post-audit comparison)')
print('units kappa^2 N^2 = kappa^2 H^4/(4 pi)^4; kappa = 1, kappa~ = kappa/12; H = %s' % E.H)
print()

# ------------------------------------------------------------------------------------------------ set-up
t = time.time()
g02 = E.RouteG02()
g03 = E.RouteG03()
g04 = E.RouteG04()
g11 = E.RouteG11()
print('engines loaded: G02 (CC vertex from A (22): %d terms), G03 (KK vertex from B (21): %d terms),'
      % (len(g02.K.vertex), len(g03.terms)))
print('                G04 (B (19): %d terms, B (21): %d terms), G11 Engine4   [%.0f s]'
      % (len(g04.tC), len(g04.tK), time.time() - t))
t = time.time()
t27 = E.RouteT27()
print('T27 canon: symbolic direct kernels of B (62) and B (104) built, both free of logarithms   [%.0f s]' % (time.time() - t))
t = time.time()
GL = {v: G.terms(v)['total'] for v in ('printed', 'V1', 'V2', 'V3')}
GP = G.parts()
for v, pair in list(GL.items()) + list(GP.items()):
    assert G.is_rational_kernel(pair), 'Glavan %s: logarithm or additive constant left' % v
print('(115) nonlocal part (printed and V1-V3) and the parts (60), (81), (98) built; each is free of ln, of ln mu^2,')
print('of ln(H^2/4) and of i pi   [%.0f s]' % (time.time() - t))
print()


def glavan_value(pair, pt):
    """(ii) at the point, units kappa^2 N^2 (the field value is in units kappa^2/pi^4; factor 256/H^4)."""
    v = G.value(pair[1], pt.eta, pt.xs, pt.etap, pt.xps, E.H, Fr(3, 7), Fr(-5, 11))   # arbitrary c1, c2
    return v * 256 / E.H ** 4


# ------------------------------------------------------------------------------------------------ points
rows = []
ctrl = []
all_ok = True
for pt in E.POINTS:
    t = time.time()
    cc02, big02 = g02.cc(pt)
    kk03, k0_03 = g03.kk(pt)
    p04, c04 = g04.parts(pt)
    p27 = t27.parts(pt)
    p11, logs11 = g11.parts(pt)
    DEF = cc02 + kk03 + p04['3K'] + p04['K3']
    tot04 = p04['CC'] + p04['KK'] + p04['3K'] + p04['K3']
    tot27 = p04['CC'] + p27['KK'] + p27['X']
    tot11 = p11['CC'] + p11['KK'] + p11['3K'] + p11['K3']
    I = E.ours(pt)
    II = glavan_value(GL['printed'], pt)
    clk, clx = E.closed_KK(pt), E.closed_X(pt)
    consts_zero = (k0_03 == 0 and all(v == 0 for v in c04.values()))
    parts_ok = (cc02 == 0 and p04['CC'] == 0 and p11['CC'] == 0
                and kk03 == p04['KK'] == p27['KK'] == p11['KK'] == clk
                and p04['3K'] + p04['K3'] == p27['X'] == p11['3K'] + p11['K3'] == clx
                and p04['3K'] == p04['K3'] and p11['3K'] == p11['K3'] and p04['3K'] == p11['3K'])
    routes_ok = (DEF == tot04 == tot27 == tot11)
    ok = consts_zero and logs11 and parts_ok and routes_ok
    all_ok = all_ok and ok
    rI, rII = rel(DEF, I), rel(DEF, II)
    g60 = glavan_value(GP['aa (60)'], pt)
    g81 = glavan_value(GP['ab+ba (81)'], pt)
    g98 = glavan_value(GP['bb (98)'], pt)
    r60, r81 = rel(kk03, g60), rel(p04['3K'] + p04['K3'], g81)
    rows.append((pt, DEF, I, II, rI, rII, r60, r81, cc02 == g98))
    print('%s (%s; %s): a = %s, a\' = %s, Deta = %s, |Dx_vec|^2 = %s, Dx^2 = %s, y = %s'
          % (pt.name, pt.kind, pt.note, pt.a, pt.ap, pt.deta, pt.r2, pt.s, f30(pt.y, 12)))
    print('   definition, part by part (exact):')
    print('     CC  [G02, A (13)+(22)]        = %s   (largest single term of the double sum: %s)' % (cc02, f30(big02, 6)))
    print('     KK  [G03, B (13)+(21)]        = %s' % f30(kk03))
    print('     3K  [G04, B (13)+(19)+(21)]   = %s' % f30(p04['3K']))
    print('     K3  [G04]                     = %s' % f30(p04['K3']))
    print('     constant of iDelta_A drops out (G03, G04): %s;  G11 log placeholders cancel: %s' % (consts_zero, logs11))
    print('     second routes agree part by part (G04 pair_kernel, T27 canon, G11, T24/T26 closed forms; 3K = K3): %s'
          % parts_ok)
    print('   DEF = CC + KK + 3K + K3 = %s' % f30(DEF))
    print('         exact %s' % DEF)
    print('         totals of the other routes equal DEF exactly (G04 alone, T27 canon + G04 CC, G11): %s' % routes_ok)
    print('   (i)  audit, T27 (5)          = %s   rel. residual vs DEF: %s' % (f30(I), rstr(rI)))
    print('   (ii) Glavan et al. (115)     = %s   rel. residual vs DEF: %s' % (f30(II), rstr(rII)))
    print('   part by part against Glavan et al. Sec. 3.2: KK vs (60) aa: %s;  3K + K3 vs (81) ab+ba: %s;'
          % (rstr(r60), rstr(r81)))
    print('                                                CC = 0 vs (98) bb (local only, nonlocal part %s): %s'
          % (g98, cc02 == g98))
    c = {
        'c1 cross with kappa~^2': rel(DEF, cc02 + kk03 + E.KT * (p04['3K'] + p04['K3'])),
        'c2 one ordering (3K only)': rel(DEF, cc02 + kk03 + p04['3K']),
        'c3 KK alone': rel(DEF, kk03),
        'c4 cross alone': rel(DEF, p04['3K'] + p04['K3']),
        'g1 (115) V1': rel(DEF, glavan_value(GL['V1'], pt)),
        'g2 (115) V2': rel(DEF, glavan_value(GL['V2'], pt)),
        'g3 (115) V3': rel(DEF, glavan_value(GL['V3'], pt)),
    }
    ctrl.append((pt, c))
    print('   all checks at this point: %s   [%.0f s]' % (ok, time.time() - t))
    print()

# ------------------------------------------------------------------------------------------------ summary
print('SUMMARY: definition (DEF) versus (i) and (ii), relative residuals |DEF - X|/|DEF|')
print('  %-4s %-9s %-14s %-27s %-11s %-11s' % ('pt', 'kind', 'y', 'DEF (kappa^2 N^2)', '(i) audit', '(ii) (115)'))
for pt, DEF, I, II, rI, rII, r60, r81, c98 in rows:
    print('  %-4s %-9s %-14s %-27s %-11s %-11s' % (pt.name, pt.kind, f30(pt.y, 8), f30(DEF, 18), rstr(rI), rstr(rII)))
nI = sum(1 for r in rows if r[4] == 0)
nII = sum(1 for r in rows if r[5] == 0)
nparts = sum(1 for r in rows if r[6] == 0 and r[7] == 0 and r[8])
print('  exact agreement: (i) at %d of %d points, (ii) at %d of %d points; (i) = (ii) at every point: %s'
      % (nI, len(rows), nII, len(rows), all(r[2] == r[3] for r in rows)))
print('  part by part (KK = (60), 3K + K3 = (81), CC = 0 = nonlocal part of (98)) exactly at %d of %d points'
      % (nparts, len(rows)))
print()
print('CONTROLS (must fail): relative residual vs DEF, smallest and largest over the %d points' % len(rows))
for key in ctrl[0][1]:
    vals = [c[key] for _, c in ctrl]
    print('  %-30s min %.3e  max %.3e  (zero at %d points)' % (key, float(min(vals)), float(max(vals)),
                                                              sum(1 for v in vals if v == 0)))
print()

# ------------------------------------------------------------------------------------------------ symbolic
t = time.time()
c, target, same = t27.canonical_total()
print('SYMBOLIC (T27 canon, H = 1): canonical form of KK + (1/12) cross, units kappa^2 H^4/(4 pi)^4 x aa\':')
print('  Phi_pp = %s;  Phi_ps = %s;  Phi_ss = %s' % (c['pp'], c['ps'], c['ss']))
print('  equals (i) (Phi_pp, Phi_ps, Phi_ss) = (3328/y^4 - 512/y^3, -1920/y^4, 0) identically: %s   [%.0f s]'
      % (same, time.time() - t))
print()
verdict = all_ok and nI == len(rows) and nII == len(rows) and nparts == len(rows) and same
print('VERDICT: at all %d points the definition (G02 + G03 + G04; the same totals from G04 alone, T27 canon and G11;'
      % len(rows))
print('         exact rationals) equals both (i) and (ii) exactly, and part by part (60), (81), (98); all internal checks')
print('         pass and every control fails: %s' % (verdict and all(min(c[k] for _, c in ctrl) > 0 for k in ctrl[0][1])))
print('runtime %.0f s' % (time.time() - T0))
