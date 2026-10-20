"""check_02_rescaled_invariants.py -- A (93) exactly in D: the invariants written for phi~ = a^(D/2-1) varphi.

Purpose
    (a) the conformal identity a^s (Box - xi R) a^-s = a^-2 d^2 (s = D/2-1) and the power rule
        Box(a^n F) = a^n [Box - 2nH a^-1 d_0 - n(n+D-1)H^2] F, symbolic n and D;
    (b) the exact-D closed forms of the invariant / noninvariant densities in terms of phi~ (from
        derived.assemble) re-verified at D = 4, 5, 6;
    (c) the printed Lagrangians of A (93) = B (131) = C (10) (and A (102)) compared with these images
        (Euler-Lagrange operators): P1 = 1/2 a^2 (Box phi~)^2 is NOT the image of 1/2 sqrt(-g)(Box varphi)^2,
        P2 is the image of a combination of two invariants, P3 and P4 are exact images;
    (d) an independent isometry test, in terms of the physical field varphi at D = 4: under each Killing
        vector xi (translation, rotation, dilatation, spatial special conformal transformation), the action
        S = int L is invariant iff the Euler operator of E[L] (xi.d varphi) vanishes identically.

Equations checked
    Paper A (93), (102); Paper B (131), (135); Paper C (10) (as targets), Paper A (62), (7), (16), (31) (inputs).

Expected result
    (a), (b): True.  (c): V(P1) - V(I1) != 0 and equals the printed combination; V(P2) = V(I2) - D(D-2)/4 V(I3).
    (d): I1, I2, I3, P2, P3 and P1 + D(D-2) P4 invariant under all four classes; N3, P4 and P1 fail ONLY the
    special conformal transformation.  Runtime: about 15 s.
"""
import sympy as sp
from sympy.calculus.euler import euler_equations
import time
from common import (D, H, t, a, f, pt, phi, XS, COORDS, d0, lap, flat_box, flat_grad_sq, spatial_grad_sq,
                    make_box, EL, canon, decompose, structures, fmt_vec)
from printed_inputs import INPUTS, PRINTED_LAGRANGIANS
from derived import assemble

T0 = time.time()
half = sp.Rational(1, 2)
box = make_box(INPUTS['box'])
s = D/2 - 1
xiR = INPUTS['xi']*INPUTS['Rhat']

print('== (a) conformal identity and power rule (symbolic D, n) ==')
F = sp.Function('F')(*COORDS)
n = sp.Symbol('n')
lhs = a**s*(box(a**(-s)*F) - xiR*a**(-s)*F)
print('  a^s (Box - xi R)(a^-s F) - a^-2 d^2 F = 0 :', sp.simplify(canon(lhs - flat_box(F)/a**2, (F,))) == 0)
pr = box(a**n*F) - a**n*(box(F) - 2*n*H/a*d0(F) - n*(n + D - 1)*H**2*F)
print('  Box(a^n F) - a^n[Box - 2nH a^-1 d0 - n(n+D-1)H^2]F = 0 :', sp.simplify(canon(pr, (F,))) == 0)

print('\n== (b) closed forms (symbolic D, from derived.assemble) ==')
R = assemble()
for k, v in R['closed_forms'].items():
    print('  %-78s %s' % (k, v))
print('  ...and re-verified at D = 4, 5, 6 with numerical exponents:')
for Dv in (4, 5, 6):
    boxD = make_box(INPUTS['box'], Dv)
    sD = sp.Rational(Dv, 2) - 1
    xiRD = sp.sympify(xiR).subs(D, Dv)
    P = a**(-sD)*pt
    fb = flat_box(pt)
    oks = [
        canon(half*a**Dv*(boxD(P) - xiRD*P)**2 - half*fb**2/a**2, (pt,)) == 0,
        canon(half*a**Dv*boxD(P)**2 - half*(fb + xiRD*a**2*pt)**2/a**2, (pt,)) == 0,
        canon(-half*H**2*a**(Dv - 2)*flat_grad_sq(P) - (-half*H**2*flat_grad_sq(pt) + half*sD*(sD + 1)*H**4*a**2*pt**2)
              + d0(half*sD*H**3*a*pt**2), (pt,)) == 0,
        canon(half*H**4*a**Dv*P**2 - half*H**4*a**2*pt**2, (pt,)) == 0,
        canon(-half*H**2*a**(Dv - 2)*spatial_grad_sq(P) + half*H**2*spatial_grad_sq(pt), (pt,)) == 0,
    ]
    print('    D=%d: J1, I1, I2 (mod d0), I3, N3 closed forms: %s' % (Dv, oks))

print('\n== (c) printed Lagrangians against the images (Euler-Lagrange operators, symbolic D) ==')
S = structures(box, f)
VP = R['printed_vertices']
VI = R['inv_vertices']
diff1 = [sp.factor(x - y) for x, y in zip(VP['P1'], VI['I1'])]
print('  V(P1) - V(I1) =', fmt_vec(diff1))
print('  = 1/2(D-2)^2 V(P2) - D(D-2) V(P4) - D^2(D-2)^2/16 V(P3):',
      all(sp.simplify(diff1[j] - (half*(D - 2)**2*VP['P2'][j] - D*(D - 2)*VP['P4'][j]
                                  - D**2*(D - 2)**2/16*VP['P3'][j])) == 0 for j in range(9)))
print('  V(P2) = V(I2) - D(D-2)/4 V(I3):', all(sp.simplify(VP['P2'][j] - VI['I2'][j] + D*(D - 2)/4*VI['I3'][j]) == 0 for j in range(9)))
print('  V(P3) = V(I3):', VP['P3'] == VI['I3'], '   V(P4) = V(N3):', VP['P4'] == VI['N3'])
print('  coefficient map (printed basis -> invariant basis I1, I2, I3 and noninvariant N3):')
for k, v in R['coeff_map'].items():
    print('     coefficient of %s : %s' % (k, v))
print('  D = 4: I1 = 1/2 a^2 (Box pt + 2 H a^-1 d0 pt + 2 H^2 pt)^2 exactly:',
      canon(half*a**4*make_box(INPUTS['box'], 4)(pt/a)**2
            - half*a**2*(make_box(INPUTS['box'], 4)(pt) + 2*H/a*d0(pt) + 2*H**2*pt)**2, (pt,)) == 0)

print('\n== (d) isometry test at D = 4 (physical field varphi; Killing vectors of g^ = a^2 eta) ==')
box4 = make_box(INPUTS['box'], 4)
x1, x2, x3 = XS
eta = t
xdotx = x1**2 + x2**2 + x3**2 - eta**2
killing = {
    'translation x1': (0, 1, 0, 0),
    'rotation x1-x2': (0, -x2, x1, 0),
    'dilatation': (eta, x1, x2, x3),
    'spatial SCT b=e1': (2*eta*x1, 2*x1*x1 - xdotx, 2*x1*x2, 2*x1*x3),
}
ph = phi
s4 = sp.Integer(1)
dens = {
    'I1 = 1/2 a^4 (Box varphi)^2': half*a**4*box4(ph)**2,
    'I2 = -1/2 H^2 a^2 eta dvarphi dvarphi': -half*H**2*a**2*flat_grad_sq(ph),
    'I3 = 1/2 H^4 a^4 varphi^2': half*H**4*a**4*ph**2,
    'N3 = -1/2 H^2 a^2 (grad varphi)^2': -half*H**2*a**2*spatial_grad_sq(ph),
}
Pr = PRINTED_LAGRANGIANS(box4, a, a**s4*ph, d0, lap, flat_grad_sq, spatial_grad_sq)   # printed P_i with phi~ = a varphi
for k in ('P1', 'P2', 'P3', 'P4'):
    dens['printed %s (phi~ = a varphi)' % k] = Pr[k]
dens['printed P1 + D(D-2) P4 = P1 + 8 P4'] = Pr['P1'] + 8*Pr['P4']


def invariant(L, xi):
    E = EL(L, ph)
    var = sum(c*sp.diff(ph, X) for c, X in zip(xi, COORDS))
    dens2 = sp.expand(E*var)
    eqs = euler_equations(dens2, [ph], COORDS)
    if not eqs:
        return True
    return sp.simplify(sp.expand(eqs[0].lhs)) == 0


for name, L in dens.items():
    res = {kn: invariant(L, xi) for kn, xi in killing.items()}
    print('  %-38s ' % name + '  '.join('%s: %s' % (kn.split()[0], v) for kn, v in res.items()))
print('runtime %.1f s' % (time.time() - T0))
