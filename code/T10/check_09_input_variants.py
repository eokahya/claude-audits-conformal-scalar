"""check_09_input_variants.py -- T10 targets recomputed for printed-input variants (suspected input errors).

Purpose
    The task asks, for every printed input that looks wrong, for the targets computed both with the printed input
    and with the corrected variant.  Three inputs qualify:
    (a) the rescaling exponent.  Paper A (7) with Omega = a and (16) give phi~ = a^(D/2-1) varphi (exact in D; used
        throughout T10).  The text before A (93) writes phi~ = a varphi, the D = 4 form.  derived.assemble() is run
        with rescale_pow = D/2 - 1 and with rescale_pow = 1: with s = 1 the conformal identity fails by a term
        proportional to (D-4), the rescaled images change at O(D-4), and the invariant densities acquire factors
        a^(D-4), so their vertices are not combinations of S1..S9 for general D.  At D = 4 both variants coincide.
    (b) the coefficient c4, missing in A (102) and B (135) (present in C (10)): the literal vertex of the printed
        Delta L4 = -1/2 kappa^2 H^2 grad phi~ . grad phi~ is i kappa^2 H^2 Lap delta (no c4); with c4 restored it is
        A (103) = B (136).
    (c) the printed Delta L1 = 1/2 c1 kappa^2 a^2 (Box phi~)^2 of A (93) = B (131) = C (10) (input of the literal
        variations, and itself a target): its vertex V(P1) (= B (132)) versus the vertex V(I1) of the invariant
        1/2 sqrt(-g)(Box varphi)^2 written for phi~ (= the rescaled image a^(D/2+1) Box^2 (a^(1-D/2) delta)).

Equations checked
    A (7), (16), text before (93); A (93), (94), (102), (103); B (131), (132), (135), (136); C (10).

Method
    derived.assemble(inputs) with modified input dictionaries; Euler-Lagrange operators (common.EL).

Expected result
    (a) exact exponent: conformal identity holds, all densities decompose; s = 1: identity defect proportional to
        (D-4), images differ from the exact ones by O(D-4) terms, invariant vertices not decomposable (None) for
        symbolic D; at D = 4 (all inputs numerical) the two variants give identical images and vertices.
    (b) True / True.  (c) V(P1) - V(I1) printed; nonzero.  Runtime: about 15 s.
"""
import sympy as sp
import time
from common import D, H, a, f, lap, spatial_grad_sq, EL, canon, fmt_vec
from printed_inputs import INPUTS
from derived import assemble

T0 = time.time()
half = sp.Rational(1, 2)

print('== (a) rescaling exponent: exact A (7)/(16) s = D/2-1 versus the D = 4 form s = 1 (text before A (93)) ==')
R_exact = assemble(INPUTS)
inp1 = dict(INPUTS)
inp1['rescale_pow'] = sp.Integer(1)
R_s1 = assemble(inp1)
print('  conformal identity a^s Box a^-s - (a^-2 d^2 + xi R):  exact:', R_exact['O_check'], ' | s = 1:', sp.factor(R_s1['O_check']))
for k in range(3):
    ve, v1 = R_exact['images'][k], R_s1['images'][k]
    diff = [sp.factor(H**(4 - 2*k)*(x - y)) for x, y in zip(v1, ve)]
    print('  image k=%d:  s = 1 minus exact = %s   (vanishes at D = 4: %s)'
          % (k, fmt_vec(diff), all(sp.simplify(d_.subs(D, 4)) == 0 for d_ in diff)))
for name in ('J1', 'I1', 'I2', 'I3', 'N3'):
    print('  vertex of %s:  exact: %-5s | s = 1: %s' % (name, 'S-form' if R_exact['inv_vertices'][name] is not None else 'None',
                                                     'S-form' if R_s1['inv_vertices'][name] is not None else 'not of S-form (None)'))
print('  closed forms with s = 1 (expected False except the P1 identity, which does not involve s):')
for k_, v_ in R_s1['closed_forms'].items():
    print('     %-78s %s' % (k_, v_))
# D = 4: all inputs numerical
def at4(inp):
    out = {}
    for k_, v_ in inp.items():
        out[k_] = {kk: sp.sympify(vv).subs(D, 4) for kk, vv in v_.items()} if isinstance(v_, dict) else sp.sympify(v_).subs(D, 4)
    return out
R4e = assemble(at4(INPUTS))
R4s = assemble(at4(inp1))
same_img = all(R4e['images'][k] == R4s['images'][k] for k in range(3))
same_v = all(R4e['inv_vertices'][n] == R4s['inv_vertices'][n] for n in R4e['inv_vertices'])
print('  D = 4 (numerical inputs): s = 1 coincides with s = D/2-1 = 1 for images: %s, invariant vertices: %s' % (same_img, same_v))

print('\n== (b) c4 in A (102) / B (135) ==')
V_noc4 = EL(-half*H**2*spatial_grad_sq(f), f)                 # printed Delta L4/kappa^2 (no c4)
c4 = sp.Symbol('c4')
V_c4 = EL(-half*c4*H**2*spatial_grad_sq(f), f)
print('  printed Delta L4 (no c4): delta^2/delta phi~ delta phi~ = H^2 Lap (coefficient 1):', canon(V_noc4 - H**2*lap(f)) == 0)
print('  corrected Delta L4 (c4): = c4 H^2 Lap, i.e. A (103) = B (136):', canon(V_c4 - c4*H**2*lap(f)) == 0)

print('\n== (c) printed Delta L1 versus the invariant image ==')
print('  V(P1) [printed Delta L1]   =', fmt_vec(R_exact['printed_vertices']['P1']))
print('  V(I1) [invariant, image]   =', fmt_vec(R_exact['inv_vertices']['I1']))
print('  V(P1) - V(I1)              =', fmt_vec([sp.factor(x - y) for x, y in zip(R_exact['printed_vertices']['P1'],
                                                                          R_exact['inv_vertices']['I1'])]))
print('runtime %.1f s' % (time.time() - T0))
