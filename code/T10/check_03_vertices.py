"""check_03_vertices.py -- A (94)-(96), (103); B (132)-(134), (136): literal second variations, exact in D.

Purpose
    (a) the literal second variations (flat measure d^D x, Box = A (62) acting on phi~) of the printed
        counterterm Lagrangians P1..P4 (A (93), (102) = B (131), (135) = C (10)), decomposed on the
        structures S1..S9, compared with the printed vertices;
    (b) the vertices of the invariant densities (the rescaled images a^(D/2+1) Box^k (a^(1-D/2) delta^D)),
        and a consistency check of the k = 1, 2 images against the printed commutation rules
        A (115)-(116) = B (148)-(149) at n = 1 - D/2 (those rules are inputs here, not targets);
    (c) whether each printed vertex operator is a symmetric kernel (K^dagger = K, flat measure), i.e.
        whether it can be the second variation of ANY local action;
    (d) the same comparisons repeated with numerical D = 4, 5, 6 and a second, independent route to the
        vertex: the explicit formula delta^2/delta phi delta phi' [1/2 int w (A phi)(B phi)]
        = 1/2 [A^dagger(w B delta) + B^dagger(w A delta)] with Box^dagger = a^D Box a^-D.

Equations checked
    Paper A (94), (95), (96), (103); Paper B (132), (133), (134), (136); the claim of B after (132) that
    (132) corrects A (94) and KW07 (130).

Expected result
    V(P1) = S1 + (D-2) S2 + 2(D-2) S5 = B (132) (A (94) lacks the last two terms);
    V(P2) = S2 + (D-2) S6  (A (95) = B (133) lack (D-2) H^3 a d0);  V(P3) = S3;  V(P4) = S4.
    Symmetric: B (132), (96)=(134), (103)=(136), V(P2); not symmetric: A (94), A (95) = B (133).
    KW07 (130): a^D Box^2 delta is the literal vertex of 1/2 a^D (Box varphi)^2 and is symmetric.
    Runtime: about 9 s.
"""
import sympy as sp
import time
from common import (D, H, t, a, f, g, pt, phi, XS, COORDS, d0, lap, flat_box, flat_grad_sq, spatial_grad_sq,
                    make_box, EL, adjoint, canon, decompose, structures, fmt_vec, STRUCT_NAMES)
from printed_inputs import INPUTS, PRINTED_LAGRANGIANS
from printed_targets import VERTICES, VERTEX_OF
from derived import assemble

T0 = time.time()
half = sp.Rational(1, 2)
box = make_box(INPUTS['box'])
S = structures(box, f)
R = assemble()
VP = R['printed_vertices']

print('== (a) literal second variations of the printed Lagrangians (symbolic D) ==')
for k, v in VP.items():
    print('  V(%s) = %s' % (k, fmt_vec(v)))
print()
for lab, vec in VERTICES.items():
    der = VP[VERTEX_OF[lab]][:6]
    same = all(sp.simplify(x - y) == 0 for x, y in zip(der, vec))
    miss = [sp.factor(x - y) for x, y in zip(der, vec)]
    print('  %-8s printed %-40s derived = printed: %-5s  missing: %s'
          % (lab, fmt_vec(vec), same, fmt_vec(miss) if not same else '-'))

print('\n== (b) vertices of the invariant densities = rescaled images (symbolic D) ==')
for k in ('J1', 'I1', 'I2', 'I3', 'N1', 'N2', 'N3'):
    print('  V(%s) = %s' % (k, fmt_vec(R['inv_vertices'][k])))
img = R['images']
print('  image k=2 = V(I1):', img[2] == R['inv_vertices']['I1'],
      ' | H^2 image k=1 = V(I2):', [sp.factor(H**2*x) for x in img[1]] == R['inv_vertices']['I2'],
      ' | H^4 image k=0 = V(I3):', [sp.factor(H**4*x) for x in img[0]] == R['inv_vertices']['I3'])
# printed A (115),(116) = B (148),(149) at n = 1 - D/2, multiplied by a^(D/2+1)
nn = 1 - D/2
r115 = [sp.Integer(0), sp.Integer(1)/H**2, -(nn**2 + nn*(D - 1))/H**2, 0, 0, -2*nn/H**2, 0, 0, 0]
r116 = [sp.Integer(1), -2*nn*(3*nn + D - 1), nn**2*(nn + D - 1)**2, 4*nn*(nn - 1), -4*nn, 4*nn**3, 0, 0, 0]
print('  image k=1 = a^(D/2+1) x A (115) at n = 1-D/2:', all(sp.simplify(x - y) == 0 for x, y in zip(img[1], r115)))
print('  image k=2 = a^(D/2+1) x A (116) at n = 1-D/2:', all(sp.simplify(x - y) == 0 for x, y in zip(img[2], r116)))

print('\n== (c) symmetric kernels? (K^dagger = K with the flat measure) ==')


def symmetric(vec):
    K = sum(c*Sj for c, Sj in zip(list(vec) + [0]*(9 - len(vec)), S))
    if K == 0:
        return True
    return canon(adjoint(K, f, g) - K.replace(f.func, g.func), (g,)) == 0


for lab, vec in VERTICES.items():
    print('  %-8s %-45s symmetric: %s' % (lab, fmt_vec(vec), symmetric(vec)))
for k in ('P1', 'P2', 'P3', 'P4'):
    print('  literal V(%s) %-38s symmetric: %s' % (k, fmt_vec(VP[k][:6]), symmetric(VP[k])))
# KW07 (130): physical field, Delta L = 1/2 alpha1 kappa^2 Box varphi Box varphi a^D -> a^D Box^2 delta (symmetric?)
KW = EL(half*a**D*box(f)**2, f)
print('  KW07 (130): literal vertex of 1/2 a^D (Box varphi)^2 = a^D Box^2 :',
      canon(KW - a**D*box(box(f)), (f,)) == 0, '| symmetric:', canon(adjoint(a**D*box(box(f)), f, g) - a**D*box(box(g)), (g,)) == 0)

print('\n== (d) numerical D = 4, 5, 6 and the explicit adjoint formula ==')
for Dv in (4, 5, 6):
    bx = make_box(INPUTS['box'], Dv)
    SD = structures(bx, f)
    Pr = PRINTED_LAGRANGIANS(bx, a, f, d0, lap, flat_grad_sq, spatial_grad_sq)
    vecs = {k: decompose(EL(v, f), SD) for k, v in Pr.items()}
    expect = {'P1': [1, Dv - 2, 0, 0, 2*(Dv - 2), 0, 0, 0, 0], 'P2': [0, 1, 0, 0, 0, Dv - 2, 0, 0, 0],
              'P3': [0, 0, 1, 0, 0, 0, 0, 0, 0], 'P4': [0, 0, 0, 1, 0, 0, 0, 0, 0]}
    ok = {k: vecs[k] == expect[k] for k in vecs}
    # second route for P1: Box^dagger = a^D Box a^-D ; V = Box^dagger(a^2 Box delta)
    route2 = a**Dv*bx(a**(-Dv)*a**2*bx(f))
    ok2 = canon(route2 - EL(Pr['P1'], f), (f,)) == 0
    ok3 = canon(EL(Pr['P2'], f) - H**2*flat_box(f), (f,)) == 0
    print('  D=%d: literal vertices = expected: %s | V(P1) = Box^dag(a^2 Box): %s | V(P2) = H^2 d^2: %s'
          % (Dv, ok, ok2, ok3))
print('runtime %.1f s' % (time.time() - T0))
