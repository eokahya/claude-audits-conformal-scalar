"""check_G02_direct.py -- G02 part (a): the conformal-conformal 3-point self-mass evaluated directly at D = 4.

Paper A = arXiv:1409.7753v2.  Inputs: the definition (13) p. 3, the vertex (22) p. 4, the printed (26) p. 4,
<phi phi'> = iDelta_cf (27) p. 5 with (63) p. 8, the propagator (42), (44)-(46) and the D = 4 limits of (48)-(50)
pp. 6 (checked in check_engine.py, E3), y of (33).

Purpose
    At D = 4 and x != x' compute, exactly at three rational spacelike point pairs (and one timelike pair):
      (a1) -iM^2_3pt from the DEFINITION (13) with the vertex (22): the operator of delta S/delta phi is
           obtained from the printed Lagrangian (22) by sympy's Euler-Lagrange routine, and
           -iM^2 = i * i * <phi phi'> * sum_{terms} c c' d_m d_n d'_r d'_s <h_ab(x) h_cd(x')>,
           summing over all components of the tensor propagator (no pre-contracted operator, no d'_i = -d_i);
      (a2) -iM^2_3pt from the printed (26): -kappa_t^2 iDelta_cf {bracket}, with the printed index placement of
           the middle term and with the placement of (24)-(25) (ledger T04-3).
    Propagators (units N = H^2/16 pi^2, kappa_t = 1, H = 3/2):
      iDelta_A = A(y) + k ln(aa') = 4/y - 2 ln y + c_A + 2 ln(aa'),   iDelta_B = iDelta_C = F = 4/y,
      <phi(x) phi(x')> = (aa') F(y).
    Every term has two unprimed and two primed derivatives, so all values are exact rationals.
Controls
    (k) the k ln(aa') term and the constant c_A alone (must give exactly 0);
    (s) the split of the actual kernel into the 1/y part and the -2 ln y part (each nonzero, they cancel);
    (c1) C -> (101/100) C, (c2) A -> A + y (off-shell deformations): the kernel is nonzero, and the ratio
         (a1)/(a2) must be the same constant at every point (it is 4 if ledger T04-1 is right);
    (c3) an added pair-NON-symmetric tensor d0_m d0_n etabar_rs / y^2: the two placements of the middle term of
         (26) then differ, and only the (24)-(25) placement equals (a1)/4 (ledger T04-3);
    (66) the seven structures of A (66) evaluated directly (with d'_i = -d_i of (61)), with the printed (67) and
         with the coefficients implied by (60) (ledger T04-2), against the bracket of (26).
Expected
    (a1) = (a2) = 0 exactly at all points; (k) = 0; (s) parts nonzero and opposite; (c1), (c2): ratio = 4 exactly
    at every point; (c3): (a1)/(a2, T04-3 placement) = 4, (a1)/(a2, printed placement) != 4.
Runtime: a few seconds (one process).
"""
import time
import sympy as sp
import g02lib as L

R = sp.Rational
T0 = time.time()
K = L.DirectKernel()
print('G02 part (a): direct D = 4 evaluation of the CC-CC 3-point kernel (units kappa_t^2 N^2 = kappa_t^2 H^4/(4 pi)^4)')
print('vertex operator from A (22) via Euler-Lagrange: %d terms, reconstruction residual %s' % (len(K.vertex), K.vertex_check))
print('  delta S/delta phi = phi * sum c d_m d_n h_ab with c in %s  (= -2 kappa_t R1, see check_engine E1)'
      % sorted(set(str(c) for (_, _, c) in K.vertex)))
print()

std = K.comps_standard()                         # actual D = 4 propagators incl. k ln(aa')
pts = list(L.POINTS) + list(L.TIMELIKE)
y_ = K.y
results = {}
for p in pts:
    a, ap, y0, u0 = L.point_yu(p)
    kd, contribs = K.kernel_definition(std, p)
    k26p, parts_p = K.kernel_26(std, p, 'printed')
    k26c, parts_c = K.kernel_26(std, p, 'T04-3')
    scale_d = max(abs(c) for c in contribs)*abs(K.iDcf(p))
    scale_26 = max(abs(t) for t in parts_p)*abs(K.iDcf(p))
    results[p] = (kd, k26p, k26c)
    kind = 'spacelike' if p in L.POINTS else 'TIMELIKE (extra)'
    print('%s (%s): y = %s = %s, u = %s, a = %s, a\' = %s' % (p, kind, y0, L.num(y0, 12), L.num(u0, 12), a, ap))
    print('  (a1) definition (13)+(22): -iM^2 = %s   [exact: %s]' % (L.num(kd), kd))
    print('       largest single contribution x |iDelta_cf| = %s ; number of nonzero contributions = %d'
          % (L.num(scale_d, 6), len(contribs)))
    print('  (a2) printed (26), printed placement:  -iM^2 = %s   [exact: %s]' % (L.num(k26p), k26p))
    print('       (26), placement of (24)-(25):     -iM^2 = %s   [exact: %s]' % (L.num(k26c), k26c))
    print('       four bracket terms (printed placement) x(-iDelta_cf): %s'
          % ', '.join(L.num(-K.iDcf(p)*t, 8) for t in parts_p))
    print('       largest bracket term x |iDelta_cf| = %s' % L.num(scale_26, 6))
print()

# (k): k ln(aa') and constant alone
print('(k) k ln(aa\') and the constant c_A alone:')
klog_only = [('klog', L.TA, 2*sp.log(K.a*K.ap)), ('zeroB', L.TB, sp.Integer(0)), ('zeroC', L.TC, sp.Integer(0))]
const_only = [('const', L.TA, sp.Rational(7, 3)), ('zeroB', L.TB, sp.Integer(0)), ('zeroC', L.TC, sp.Integer(0))]
for p in L.POINTS:
    k1, _ = K.kernel_definition(klog_only, p)
    k2, _ = K.kernel_definition(const_only, p)
    print('  %s: k ln(aa\') part = %s, constant part = %s' % (p, k1, k2))
print()

# (s): split into the 1/y part (T^A+T^B+T^C on 4/y) and the -2 ln y part (T^A only)
print('(s) split of the actual kernel (definition route):')
part_y = [('Ay', L.TA, 4/y_), ('By', L.TB, 4/y_), ('Cy', L.TC, 4/y_)]
part_log = [('Alog', L.TA, -2*sp.log(y_)), ('zeroB', L.TB, sp.Integer(0)), ('zeroC', L.TC, sp.Integer(0))]
for p in L.POINTS:
    k1, _ = K.kernel_definition(part_y, p)
    k2, _ = K.kernel_definition(part_log, p)
    print('  %s: 1/y part = %s, -2 ln y part = %s, sum = %s' % (p, L.num(k1, 20), L.num(k2, 20), k1 + k2))
print()

# controls (c1), (c2): ratio (a1)/(a2)
print('(c1), (c2) off-shell controls: ratio definition / printed (26)')
ctrl = {'c1: C -> 1.01 C': K.comps_standard(mult_C=sp.Rational(101, 100)),
        'c2: A -> A + y': K.comps_standard(extra_A=y_)}
for name, comps in ctrl.items():
    for p in L.POINTS:
        kd, _ = K.kernel_definition(comps, p)
        k26p, _ = K.kernel_26(comps, p, 'printed')
        k26c, _ = K.kernel_26(comps, p, 'T04-3')
        print('  %s, %s: (a1) = %s, (a2) = %s, ratio (a1)/(a2) = %s (T04-3 placement: %s)'
              % (name, p, L.num(kd, 15), L.num(k26p, 15), sp.nsimplify(kd/k26p), sp.nsimplify(kd/k26c)))
print()

# control (c3): pair-non-symmetric tensor
print('(c3) added pair-NON-symmetric tensor d0_m d0_n etabar_rs / y^2 (index-placement control, T04-3):')
comps3 = std + [('asym', L.T_asym, 1/y_**2)]
for p in L.POINTS:
    kd, _ = K.kernel_definition(comps3, p)
    k26p, _ = K.kernel_26(comps3, p, 'printed')
    k26c, _ = K.kernel_26(comps3, p, 'T04-3')
    print('  %s: (a1)/(a2, (24)-(25) placement) = %s ; (a1)/(a2, printed placement) = %s'
          % (p, sp.nsimplify(kd/k26c), L.num(kd/k26p, 15)))
print()

# (66) evaluated directly with the seven structures (after (61): d'_i = -d_i, Lap' = Lap), printed (67) vs (60)
print('(66) the seven structures of A (66) evaluated directly (d\'_i = -d_i of (61)), against the bracket of (26):')
fs = K.functions()
def S1(fk, f, p):   # d0^2 d0'^2 f
    return K.dval(fk, f, (0, 0), (0, 0), p)
def S2(fk, f, p):   # Lap^2 f = Lap Lap' f
    return sum(K.dval(fk, f, (i, i), (j, j), p) for i in (1, 2, 3) for j in (1, 2, 3))
def S3(fk, f, p):   # Lap (d0^2 + d0'^2) f = d0^2 Lap' f + Lap d0'^2 f
    return sum(K.dval(fk, f, (0, 0), (i, i), p) + K.dval(fk, f, (i, i), (0, 0), p) for i in (1, 2, 3))
def S4(fk, f, p):   # Lap d0 d0' f = - sum_i d0 di d0' di' f
    return -sum(K.dval(fk, f, (0, i), (0, i), p) for i in (1, 2, 3))
coef = {'printed (67)': dict(C1a=-12, C2a=-4, C3a=8, Cb=4, C1c=4, C2c=1, C3c=R(3, 2)),
        'from (60) [T04-2]': dict(C1a=-12, C2a=-4, C3a=8, Cb=4, C1c=9, C2c=1, C3c=-3)}
fA, fB, fC = ('A66', fs['A']), ('B66', fs['B']), ('C66', fs['C'])
for p in L.POINTS:
    br26, _ = K.bracket26(std, p, 'T04-3')
    line = []
    for nm, c in coef.items():
        b66 = (c['C1a']*S1(*fA, p) + c['C2a']*S2(*fA, p) + c['C3a']*S3(*fA, p) + c['Cb']*S4(*fB, p)
               + c['C1c']*S1(*fC, p) + c['C2c']*S2(*fC, p) + c['C3c']*S3(*fC, p))
        line.append('%s: -iDelta_cf x bracket(66) = %s' % (nm, L.num(-K.iDcf(p)*b66, 20)))
    print('  %s: bracket(26) = %s ; %s' % (p, br26, ' ; '.join(line)))
print()

allzero = all(v == 0 for r in results.values() for v in r)
print('RESULT (a): the CC-CC 3-point kernel vanishes exactly at every point (both routes, both placements):', allzero)
print('runtime %.1f s' % (time.time() - T0))
