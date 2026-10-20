"""check_05_allowed_structures.py -- the list of allowed local delta-structures for the rescaled self-mass.

Purpose
    A counterterm vertex is the second variation of a local action, hence a kernel symmetric under x <-> x'
    (K^dagger = K for the flat measure).  Conversely every symmetric local kernel of the right weight is the
    vertex of the action 1/2 int phi~ K phi~.  This script determines, exactly in D, the symmetric kernels in
    span(S1..S9) and imposes the flat-space-limit condition.  It also checks the adjoint rules used in the notes,
    Box^dagger = a^D Box a^-D and (a^-1 d_0)^dagger = -a^-1 d_0 + H, and compares the resulting allowed space with
    the vertex sets printed in A ((94)-(96),(103)) and B ((132)-(134),(136)).

Equations checked
    The list of allowed delta-structures (T10 target); B (173) / C (42) d5 = 2(D-2) d1 as a consequence of the
    symmetry of the kernel; the new condition d6 = (D-2)(d2 - (D-2) d1) for the coefficient d6 of H^3 a d0 delta.

Expected result
    symmetric space: dim 6 with k5 = 2(D-2) k1, k6 = (D-2)(k2 - (D-2) k1), k9 = D k7 (k3, k4, k8 free);
    flat-space limit adds k7 = k8 = 0 -> dim 4 = span{V(P1), V(P2), S3, S4};  intersections with the printed
    vertex spans: A 2-dimensional, B 3-dimensional.  Same at D = 4, 5, 6.  Runtime: about 8 s.
"""
import sympy as sp
import time
from common import (D, H, t, a, f, g, XS, d0, lap, make_box, EL, adjoint, canon, linear_equations, decompose,
                    structures, fmt_vec, STRUCT_NAMES)
from printed_inputs import INPUTS
from printed_targets import VERTICES
from derived import assemble

T0 = time.time()
box = make_box(INPUTS['box'])
S = structures(box, f)

print('== adjoint rules (flat measure, symbolic D) ==')
print('  Box^dagger g = a^D Box (a^-D g):', canon(adjoint(box(f), f, g) - a**D*box(a**(-D)*g), (g,)) == 0)
print('  (a^-1 d0)^dagger g = -a^-1 d0 g + H g:', canon(adjoint(d0(f)/a, f, g) - (-d0(g)/a + H*g), (g,)) == 0)
print('  Lap^dagger = Lap, a^n self-adjoint:', canon(adjoint(lap(f), f, g) - lap(g), (g,)) == 0,
      canon(adjoint(a**5*f, f, g) - a**5*g, (g,)) == 0)

print('\n== adjoints of the single structures (symbolic D), expressed on S1..S9 ==')
for j, Sj in enumerate(S):
    adj = adjoint(Sj, f, g).replace(g.func, f.func)
    vec = decompose(adj, S)
    print('  (%s)^dagger = %s   symmetric alone: %s' % (STRUCT_NAMES[j], fmt_vec(vec), vec == [1 if i == j else 0 for i in range(9)]))

print('\n== the general symmetric kernel and the flat-space-limit condition (symbolic D) ==')
R = assemble()
ks = sp.symbols('k1:10')
print('  symmetric: dim', R['symmetric']['dim'], 'free', R['symmetric']['free'])
for k, v in R['symmetric']['solution'].items():
    print('     %s = %s' % (k, v))
sol = R['symmetric']['solution']
k1, k2, k3, k4, k5, k6, k7, k8, k9 = ks
rel1 = sp.simplify(sol[k1]*2*(D - 2) - k5) == 0 if k1 in sol else None
rel2 = sp.simplify(sol[k2] - (k5/2 + k6/(D - 2))) == 0 if k2 in sol else None
print('  equivalent form: k5 = 2(D-2) k1 :', rel1, '|  k6 = (D-2)(k2 - (D-2) k1) :', rel2, '|  k9 = D k7 :',
      sp.simplify(sol.get(k7, 0) - k9/D) == 0)
print('  with the flat-space limit: dim', R['allowed']['dim'], 'free', R['allowed']['free'])
for k, v in R['allowed']['solution'].items():
    print('     %s = %s' % (k, v))
VP = R['printed_vertices']
MP = sp.Matrix([VP['P1'], VP['P2'], VP['P3'], VP['P4']])
# basis of the allowed space from the solution
Ball = []
for fr in R['allowed']['free']:
    vec = [sp.Integer(1) if k == fr else (R['allowed']['solution'][k].subs({x: (1 if x == fr else 0) for x in R['allowed']['free']})
                                           if k in R['allowed']['solution'] else sp.Integer(0)) for k in ks]
    Ball.append(vec)
MA = sp.Matrix(Ball)
print('  allowed space = span{V(P1), V(P2), V(P3), V(P4)}:', MA.rank() == 4 and MA.col_join(MP).rank(simplify=True) == 4)

print('\n== intersections with the printed vertex spans ==')
for paper, labs in (('A', ['A (94)', 'A (95)', 'A (96)', 'A (103)']), ('B', ['B (132)', 'B (133)', 'B (134)', 'B (136)'])):
    MPr = sp.Matrix([list(VERTICES[l]) + [0, 0, 0] for l in labs])
    dim_int = MPr.rank() + MA.rank() - MPr.col_join(MA).rank(simplify=True)
    print('  %s: dim span(printed vertices) = %d, dim(intersection with the allowed space) = %d'
          % (paper, MPr.rank(), dim_int))

print('\n== numerical D = 4, 5, 6 ==')
for Dv in (4, 5, 6):
    bx = make_box(INPUTS['box'], Dv)
    SD = structures(bx, f)
    K = sum(k*Sj for k, Sj in zip(ks, SD))
    eqs = linear_equations(adjoint(K, f, g) - K.replace(f.func, g.func), ks, funcs=(g,))
    s2 = sp.solve(eqs, ks, dict=True)[0]
    print('  D=%d: dim %d,  k5 - 2(D-2)k1 = %s,  k6 - (D-2)(k2-(D-2)k1) = %s,  k9 - D k7 = %s'
          % (Dv, 9 - len(s2), sp.simplify((k5 - 2*(Dv - 2)*k1).subs(s2)),
             sp.simplify((k6 - (Dv - 2)*(k2 - (Dv - 2)*k1)).subs(s2)), sp.simplify((k9 - Dv*k7).subs(s2))))
print('runtime %.1f s' % (time.time() - T0))
