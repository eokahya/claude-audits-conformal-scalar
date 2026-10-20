"""
check_04_counterterms_symmetry.py -- T27 check 4: counterterm vertices, the x<->x' symmetry of local kernels,
and the counterterm choice (171)-(172).

(a) Second variations of the counterterm Lagrangians of B (131), (135) computed by an explicit Euler-Lagrange
    derivation on test functions (flat measure d^Dx of the rescaled frame, indices with eta), decomposed in the
    basis E1..E6; compared with the printed vertices (132)-(134), (136).
(b) Flat-measure adjoints of E1..E6 (test functions); the conditions for a local kernel sum_m d_m E_m delta to be
    symmetric under x<->x' (L = L^dagger); the 4-dimensional symmetric subspace; which printed vertices lie in it.
(c) Counterterm algebra: finiteness of the E1..E4 rows with the printed vertices gives (171)-(172); residual
    E5, E6 rows; D -> 4 local part of (174); same with the self-adjoint c2 vertex.
(d) The ln(aa') line of (152) as a local kernel ln(aa') * L delta: symmetric iff L is self-adjoint; test.
(e) The c1 vertex (132) versus the rescaled-frame image a^(D/2+1) Box^2 a^(1-D/2) delta of the invariant
    sqrt(-g)(Box phi)^2: is the difference a combination of the other three vertices?
Expected: (132), (134), (136) reproduced; (133) differs from the variation of DL2 by (D-2) H^3 a d0 (the
variation of DL2 is H^2 d^2 = H^2 a^2 Box + (D-2) H^3 a d0); symmetry <=> d5 = 2(D-2) d1 and
d6 = (D-2)[d2-(D-2)d1]; (171)-(172) reproduced; ln line symmetric at D=4; (e) yes with the self-adjoint c2
vertex, no with the printed (133).
Runtime: about 2 s.   Output: expected_output/check_04_counterterms_symmetry.txt
"""
import sympy as sp
from common import (D, a, H, PHI, d0, lap, box, decompose, apply_adjoint, BASIS_NAMES, vec)
import printed_inputs as PI

print('Check 4(a): second variations of the counterterm Lagrangians (131), (135) [Euler-Lagrange, test functions]')
# S1 = int 1/2 a^2 (Box phi)^2 :  delta S1 = int (Box phi)(-d0^2 - (D-2) H a d0 + Lap) dphi
#  => EL1 = -d0^2(Box phi) + (D-2) H d0(a Box phi) + Lap Box phi
bp = box(PHI)
EL1 = -d0(d0(bp)) + (D - 2) * H * d0(a * bp) + lap(bp)
# S2 = int -1/2 H^2 eta^{mu nu} d_mu phi d_nu phi  => EL2 = H^2 (-d0^2 + Lap) phi
EL2 = H**2 * (-d0(d0(PHI)) + lap(PHI))
EL3 = H**4 * a**2 * PHI                      # S3 = int 1/2 H^4 a^2 phi^2
EL4 = H**2 * lap(PHI)                        # S4 = int -1/2 H^2 grad phi . grad phi
derived_vertices = {}
for name, el in (('c1', EL1), ('c2', EL2), ('c3', EL3), ('c4', EL4)):
    v = vec(decompose(el))
    derived_vertices[name] = v
    pv = sp.Matrix(PI.VERTICES_PRINTED[name])
    print('  %s: from Lagrangian %s | printed %s | difference %s' % (name, list(v), list(pv), list(sp.simplify(v - pv))))

print('Check 4(b): flat-measure adjoints of the basis, symmetry conditions')
Madj = sp.zeros(6, 6)
for j, nm in enumerate(BASIS_NAMES):
    dec = decompose(apply_adjoint(nm, PHI))
    for i, nm2 in enumerate(BASIS_NAMES):
        Madj[i, j] = dec[nm2]
    print('  adj(%s) = %s' % (nm, [dec[n] for n in BASIS_NAMES]))
d1, d2, d3, d4, d5, d6 = sp.symbols('d1 d2 d3 d4 d5 d6')
dv = sp.Matrix([d1, d2, d3, d4, d5, d6])
conds = [sp.factor(c) for c in (Madj * dv - dv) if sp.simplify(c) != 0]
sol = sp.solve(conds, [d5, d6], dict=True)[0]
print('  L = L^dagger  <=> ', {k: sp.factor(v) for k, v in sol.items()})
print('    i.e. d5 = 2(D-2) d1  and  d6 = (D-2)[d2 - (D-2) d1]:',
      sp.simplify(sol[d5] - 2 * (D - 2) * d1) == 0 and sp.simplify(sol[d6] - (D - 2) * (d2 - (D - 2) * d1)) == 0)
null = (Madj - sp.eye(6)).nullspace()
print('  dimension of the symmetric subspace:', len(null))
def is_sym(v):
    return sp.simplify(Madj * v - v) == sp.zeros(6, 1)
for name in ('c1', 'c2', 'c3', 'c4'):
    print('  printed vertex %s symmetric: %s ; Lagrangian vertex symmetric: %s'
          % (name, is_sym(sp.Matrix(PI.VERTICES_PRINTED[name])), is_sym(derived_vertices[name])))
Vd = sp.Matrix.hstack(*[derived_vertices[c] for c in ('c1', 'c2', 'c3', 'c4')])
print('  rank of the four Lagrangian vertices:', Vd.rank(),
      '; they span the symmetric subspace:', sp.Matrix.hstack(Vd, *null).rank() == 4)

print('Check 4(c): counterterm choice and renormalized local part')
Dc = sp.symbols('Dc1 Dc2 Dc3 Dc4')
for label, VV in (('printed vertices (132)-(136)', PI.VERTICES_PRINTED),
                  ('c2 vertex from DL2 (self-adjoint)', {**PI.VERTICES_PRINTED, 'c2': list(derived_vertices['c2'])})):
    M = sp.Matrix([[sp.sympify(VV[c][m]) for c in ('c1', 'c2', 'c3', 'c4')] for m in range(6)])
    c = -M[:4, :].inv() * dv[:4, :] + sp.Matrix(Dc)
    res = (dv + M * c).applyfunc(sp.expand)
    print('  %s:' % label)
    print('    c1 = %s ; c2 = %s ; c3 = %s ; c4 = %s' % tuple(sp.expand(z) for z in c))
    for m, nm in enumerate(BASIS_NAMES):
        print('    %-12s residual = %s' % (nm, sp.factor(res[m]) if res[m] != 0 else 0))
    sym = res.subs({d5: 2 * (D - 2) * d1, d6: (D - 2) * (d2 - (D - 2) * d1)}).applyfunc(sp.expand)
    print('    residual for a symmetric regulated part (d5, d6 from 4(b)), at D=4:',
          [sp.expand(z.subs(D, 4)) for z in sym])

print('Check 4(d): the ln(aa\') line of (152) is ln(aa\') * L delta with L =', PI.LN_LOCAL)
lv = [PI.LN_LOCAL[nm] for nm in BASIS_NAMES]
print('   symmetry defects at D=4: d5-2(D-2)d1 =', sp.simplify(lv[4] - 2 * 2 * lv[0]),
      '; d6-(D-2)[d2-(D-2)d1] =', sp.simplify(lv[5] - 2 * (lv[1] - 2 * lv[0])))
print('   i.e. 11/4 H^2 a^2 Box + 11/2 H^3 a d0 = (11/4) H^2 d^2 at D=4 (flat d\'Alembertian):',
      list(sp.Rational(11, 4) * derived_vertices['c2'].subs(D, 4)))

print('Check 4(e): c1 vertex (132) [flat-measure DL1 = 1/2 c1 a^2 (Box phi)^2] versus the rescaled-frame image of the')
print('            invariant sqrt(-g)(Box phi)^2 with phi = a^(1-D/2) phi~, i.e. a^(D/2+1) Box^2 a^(1-D/2) delta')
img = vec(decompose(a**(D / 2 + 1) * box(box(a**(1 - D / 2) * PHI))))
print('  image vector:', list(img), ' symmetric:', is_sym(img))
cc = sp.symbols('x1:5')
eqs = list(img - sum((ci * derived_vertices[n] for ci, n in zip(cc, ('c1', 'c2', 'c3', 'c4'))), sp.zeros(6, 1)))
solc = sp.solve(eqs, cc, dict=True)
print('  image = x1 V1 + x2 V2(DL2) + x3 V3 + x4 V4 with', {str(k): sp.factor(v) for k, v in solc[0].items()} if solc else 'NO SOLUTION')
Mp = sp.Matrix.hstack(*[sp.Matrix(PI.VERTICES_PRINTED[n]) for n in ('c1', 'c2', 'c3', 'c4')])
print('  same with the printed (133): rank[V1 V2(133) V3 V4 | image] =', sp.Matrix.hstack(Mp, img).rank(),
      'vs rank[V1 V2(133) V3 V4] =', Mp.rank(), '-> image in the span:', sp.Matrix.hstack(Mp, img).rank() == Mp.rank())
Md = sp.Matrix.hstack(*[derived_vertices[n] for n in ('c1', 'c2', 'c3', 'c4')])
chk = sp.simplify(img - Md * sp.Matrix([solc[0][c] for c in cc]))
print('  residual of the decomposition with V2(DL2):', list(chk))
