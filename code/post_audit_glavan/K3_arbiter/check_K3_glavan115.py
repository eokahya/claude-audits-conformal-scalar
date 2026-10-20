"""check_K3_glavan115.py -- K3 part (A): the nonlocal part of Glavan et al. (115) at x != x', reduced exactly.

Paper: D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549v2.
Post-audit comparison (the paper was not used during the audit).  Transcription: glavan115.py (own reading of the
rendered PDF, printed pp. 17-20).

Steps
 (A1) Each nonlocal term N1, N2, N3 of (115) is evaluated literally with the exact log-pair calculus of glavan115.py
      (evaluator 1).  No formal logarithm survives, and nothing depends on ln mu^2, on ln(H^2/4) or on an additive
      -/+ i pi (timelike Feynman prescription).  Each term is decomposed in the basis
      {H^2/Dx^6, 1/(aa' Dx^8), H^2 Deta^2/Dx^8} (coefficients from three points, then verified as an identity of
      rational functions).
 (A2) N1 + N2 + N3 equals the audit's corrected kernel (i) identically, as rational functions of
      (eta, eta', |x - x'|^2, H).
 (A3) Independent route (evaluator 2): exact Taylor jets in all eight Cartesian coordinates, with the Jet class of
      the audit's G03 engine, at the 13 K3 points (k3_engines.POINTS).  It must reproduce evaluator 1 exactly, and the
      coefficients of the constants ln(mu^2 Dx0^2), ln(H^2 Dx0^2/4) (complex at timelike points) must vanish.
 (A4) Flat limit (101): the nonlocal part kappa^2 d^6 [ln(mu^2 Dx^2)/Dx^2]/(384 pi^4) equals -2 kappa^2/(pi^4 Dx^8),
      the H -> 0, aa' -> 1 limit of (i).
 (A5) The misreadings V1-V3 of glavan115.terms give different coefficients (the comparison resolves the
      transcription), on both evaluators.
 (A6) The 3-point parts of their Sec. 3.2, (60) aa = kinetic-kinetic, (81) ab+ba = cross, (98) bb =
      conformal-conformal (purely local): nonlocal parts reduced exactly, compared identically with the audit's KK
      (T24 (1)), cross (T26 (1)) and CC (0) shares, summed back to (99)/(115), and re-evaluated on jets.
Units: kappa^2/pi^4 throughout.
Runtime: about 6 s.
"""
import time
from fractions import Fraction as Fr
import glavan115 as G
import k3_engines as E

T0 = time.time()
TARGET = (Fr(-2), Fr(-2), Fr(-15, 2))
LAB = [b for b, _ in G.BASIS]


def show(co):
    return ' + '.join('(%s) %s' % (c, b) for c, b in zip(co, LAB))


print('K3 part (A): nonlocal part of Glavan et al. (115) at x != x\', D = 4 (units kappa^2/pi^4)')
print()
print('(A1) literal evaluation, term by term (evaluator 1):')
TT = G.terms('printed')
for key, label in (('N1', "+ d^2 d'^2 ( (1/(aa')) d^2 [ln(mu^2 Dx^2)/Dx^2] ) / 384"),
                   ('N2', '- H^2 (19 d^4 - 18 Lap d^2) [ln(mu^2 Dx^2)/Dx^2] / 384'),
                   ('N3', '+ H^2 d^2 Lap [((1/2) ln(H^2 Dx^2/4) + 1)/Dx^2] / 16')):
    pair = TT[key]
    co, ok = G.decompose(pair[1])
    print('  %s = %s' % (key, label))
    print('       rational (no ln, no ln mu^2, no ln(H^2/4), no i pi): %s' % G.is_rational_kernel(pair))
    print('       = %s   [identity verified: %s]' % (show(co), ok))
print('  (%.0f s)' % (time.time() - T0))
print()
tot = TT['total']
co, ok = G.decompose(tot[1])
same = G.is_rational_kernel(tot) and (tot[1] - G.ours()) == 0
print('(A2) N1 + N2 + N3 = %s   [identity verified: %s]' % (show(co), ok))
print('     audit (i), T27 (5):  -2 [H^2/Dx^6 + 1/(aa\' Dx^8) + (15/4) H^2 Deta^2/Dx^8] = %s' % show(TARGET))
print('     (115) nonlocal - (i) = 0 identically (rational functions of eta, eta\', |x - x\'|^2, H): %s' % same)
print()

# (A3) independent route: jets in the eight Cartesian coordinates
t = time.time()
JR = G.JetRoute()
print('(A3) independent route: exact Taylor jets in (eta, x1, x2, x3 | eta\', x1\', x2\', x3\'), validity (4 | 2)')
ok3 = True
for pt in E.POINTS:
    v, k1, k2 = JR.evaluate(pt.eta, pt.xs, pt.etap, pt.xps, E.H)
    v1 = G.value(tot[1], pt.eta, pt.xs, pt.etap, pt.xps, E.H)
    good = (v == v1 and k1 == 0 and k2 == 0)
    ok3 = ok3 and good
    print('     %s (%-9s): jets %-26s evaluator 1 %-26s equal: %s; coefficients of ln(mu^2 Dx0^2), ln(H^2 Dx0^2/4): %s, %s'
          % (pt.name, pt.kind, '%.18e' % float(v), '%.18e' % float(v1), v == v1, k1, k2))
print('     all 13 points exact and constant-free: %s   [%.0f s]' % (ok3, time.time() - t))
print()

# (A4) flat limit (101)
fl = G.flat_101()
print('(A4) flat limit (101): d^6 [ln(mu^2 Dx^2)/Dx^2]/384 is rational: %s ; equals -2/Dx^8: %s'
      % (G.is_rational_kernel(fl), fl[1] == -2 / G.S ** 4))
print('     (i) at H -> 0 with aa\' -> 1 is -2/Dx^8 as well (its 1/(aa\' Dx^8) term).')
print()

# (A5) misreadings
print('(A5) deliberate misreadings of (115) (none may equal (i)):')
p0 = E.POINTS[0]
for v, lab in (('V1', '1/(aa\') to the left of the outer d^2 d\'^2 in N1'),
               ('V2', 'factor 1/2 in front of ln(H^2 Dx^2/4) in N3 dropped'),
               ('V3', '-18 Lap d^2 read as +18 Lap d^2 in N2')):
    pair = G.terms(v)['total']
    cv, okv = G.decompose(pair[1])
    jv, _, _ = JR.evaluate(p0.eta, p0.xs, p0.etap, p0.xps, E.H, variant=v)
    e1 = G.value(pair[1], p0.eta, p0.xs, p0.etap, p0.xps, E.H)
    print('  %s (%s): %s   [identity verified: %s; equals (i): %s; jets = evaluator 1 at %s: %s]'
          % (v, lab, show(cv), okv, tuple(cv) == TARGET, p0.name, jv == e1))
print()

# (A6) the parts of Sec. 3.2
t = time.time()
print('(A6) the 3-point parts of Glavan et al. Sec. 3.2 (a = kinetic vertex (15), b = conformal vertex (16)):')
PP = G.parts()
OP = G.ours_parts()
pairs = (('aa (60)', 'KK', 'T24 (1)'), ('ab+ba (81)', 'cross', 'T26 (1) x kappa~/kappa'), ('bb (98)', 'CC', 'T08/T12/G02'))
ok6 = True
for gk, ok_, src in pairs:
    pair = PP[gk]
    if pair[0] == 0 and pair[1] == 0:
        cg, idg = [Fr(0)] * 3, True
    else:
        cg, idg = G.decompose(pair[1])
    eq = G.is_rational_kernel(pair) and (pair[1] - OP[ok_]) == 0
    ok6 = ok6 and idg and eq
    print('  %-10s nonlocal part = %s   [identity verified: %s]' % (gk, show(cg), idg))
    print('             equals the audit\'s %s share (%s) identically: %s' % (ok_, src, eq))
summ = G.add(PP['aa (60)'], PP['ab+ba (81)'], PP['bb (98)'])
print('  (60) + (81) + (98) = nonlocal part of (99) and (115), identically: %s' % ((summ[1] - tot[1]) == 0 and summ[0] == 0))
okj = True
for pt in E.POINTS:
    r = JR.evaluate_parts(pt.eta, pt.xs, pt.etap, pt.xps, E.H)
    va = G.value(PP['aa (60)'][1], pt.eta, pt.xs, pt.etap, pt.xps, E.H)
    vx = G.value(PP['ab+ba (81)'][1], pt.eta, pt.xs, pt.etap, pt.xps, E.H)
    okj = okj and r['aa (60)'] == (va, 0, 0) and r['ab+ba (81)'] == (vx, 0)
print('  jets reproduce (60) and (81) exactly and without constants at all 13 points: %s   [%.0f s]' % (okj, time.time() - t))
print()
print('runtime %.0f s' % (time.time() - T0))
