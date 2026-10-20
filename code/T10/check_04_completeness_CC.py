"""check_04_completeness_CC.py -- completeness of the counterterm basis for the CC scalar (no shift symmetry).

Purpose
    Extend the KW07 completeness test (prior audit, Ch. 7 Task 15, check_136_145.py) to the conformally
    coupled scalar, which has NO shift symmetry: the admissible counterterm densities
        L_ct = kappa^2 a^D Q(a^-1 d_0, a^-1 d_i, H)[varphi, varphi]   (residual symmetries of the gauge A (35))
    may now contain an undifferentiated varphi.  Show that every such candidate reduces, up to total
    derivatives, to span{B1..B6}, with the KW07 basis B1..B5 and
        B6 = H^4 a^D varphi^2   (de Sitter invariant),
    so that the noninvariant part is still span{B3, B4, B5} (A (101) = KW07 (I.144)) and, after the flat-space
    limit, only B5 (A (102)).  Then map to phi~ = a^(D/2-1) varphi: the phi~-vertices of B1..B6 span exactly the
    6-dimensional space of symmetric kernels, and those of B1, B2, B5, B6 span the 4-dimensional space of the
    literal vertices V(P1..P4) of the printed Lagrangians.

Method
    Euler-Lagrange operators (equality = equality up to total derivatives); linear algebra on the coefficients
    of the field derivatives and of the powers of a.  Candidates: the 15 shift-symmetric monomials of the
    prior audit and 13 monomials with an undifferentiated varphi.  D = 4, 5, 6 (numerical exponents); the
    phi~ map with symbolic D.

Expected result
    B1..B6 independent at D = 4, 5, 6; every candidate in their span (coefficient vectors printed);
    rank statements True.  Runtime: about 16 s.
"""
import sympy as sp
import time
from common import (D, H, t, a, f, g, phi, pt, XS, d0, lap, flat_box, flat_grad_sq, spatial_grad_sq,
                    make_box, EL, canon, decompose, structures, fmt_vec)
from printed_inputs import INPUTS, KW_BASIS
from derived import assemble

T0 = time.time()
half = sp.Rational(1, 2)
x1, x2, x3 = XS


def candidates(bx, Dv):
    aD = lambda p: a**(Dv + p)
    ph = phi
    c = {
        # 15 shift-symmetric monomials (prior audit, check_136_145.py)
        '(a^-2 d0^2 phi)^2': aD(0)*(d0(d0(ph))/a**2)**2,
        '(a^-2 d0^2)(a^-2 Lap)': aD(0)*(d0(d0(ph))/a**2)*(lap(ph)/a**2),
        '(a^-2 Lap phi)^2': aD(0)*(lap(ph)/a**2)**2,
        'a^-4 (d0 d_i phi)^2': aD(-4)*sum(sp.diff(ph, t, xi)**2 for xi in XS),
        'a^-4 (d_i d_j phi)^2': aD(-4)*sum(sp.diff(ph, xi, xj)**2 for xi in XS for xj in XS),
        'a^-4 d0phi d0^3 phi': aD(-4)*d0(ph)*sp.diff(ph, t, 3),
        'a^-4 d0phi d0 Lap phi': aD(-4)*d0(ph)*d0(lap(ph)),
        'a^-4 d_i phi d_i d0^2 phi': aD(-4)*sum(sp.diff(ph, xi)*sp.diff(ph, xi, t, t) for xi in XS),
        'a^-4 d_i phi d_i Lap phi': aD(-4)*sum(sp.diff(ph, xi)*lap(sp.diff(ph, xi)) for xi in XS),
        'a^D (a^-1 d0 (a^-1 d0 phi))^2': aD(0)*(d0(d0(ph)/a)/a)**2,
        'H a^-3 d0phi d0^2 phi': H*aD(-3)*d0(ph)*d0(d0(ph)),
        'H a^-3 d0phi Lap phi': H*aD(-3)*d0(ph)*lap(ph),
        'H a^-3 d_i phi d0 d_i phi': H*aD(-3)*sum(sp.diff(ph, xi)*sp.diff(ph, xi, t) for xi in XS),
        'H a^-1 d0phi Box phi': H*aD(-1)*d0(ph)*bx(ph),
        'H^2 a^-2 (d0 phi)^2': H**2*aD(-2)*d0(ph)**2,
        # 13 monomials with an undifferentiated varphi (allowed for the CC scalar)
        'H^4 phi^2 (= B6)': H**4*aD(0)*ph**2,
        'H^3 a^-1 phi d0 phi': H**3*aD(-1)*ph*d0(ph),
        'H^2 a^-2 phi d0^2 phi': H**2*aD(-2)*ph*d0(d0(ph)),
        'H^2 a^-2 phi Lap phi': H**2*aD(-2)*ph*lap(ph),
        'H a^-3 phi d0^3 phi': H*aD(-3)*ph*sp.diff(ph, t, 3),
        'H a^-3 phi d0 Lap phi': H*aD(-3)*ph*d0(lap(ph)),
        'a^-4 phi d0^4 phi': aD(-4)*ph*sp.diff(ph, t, 4),
        'a^-4 phi d0^2 Lap phi': aD(-4)*ph*d0(d0(lap(ph))),
        'a^-4 phi Lap^2 phi': aD(-4)*ph*lap(lap(ph)),
        'phi Box^2 phi': aD(0)*ph*bx(bx(ph)),
        'H^2 phi Box phi': H**2*aD(0)*ph*bx(ph),
        'H phi a^-1 d0 Box phi': H*aD(-1)*ph*d0(bx(ph)),
        'phi (a^-1 d0)^4 phi': aD(0)*ph*(lambda F: d0(d0(d0(d0(F)/a)/a)/a)/a)(ph),
    }
    return c


print('== span test in terms of varphi (D = 4, 5, 6) ==')
for Dv in (4, 5, 6):
    bx = make_box(INPUTS['box'], Dv)
    B = KW_BASIS(bx, a, phi, Dv, d0, lap, flat_grad_sq, spatial_grad_sq)
    B['B6'] = H**4*a**Dv*phi**2
    ELB = [EL(v, phi) for v in B.values()]
    ks = sp.symbols('z0:6')
    from common import linear_equations
    eqs = linear_equations(sum(k*e for k, e in zip(ks, ELB)), ks, funcs=(phi,))
    sol = sp.solve(eqs, ks, dict=True)
    indep = (sol == [] or all(v == 0 for v in sol[0].values()) and len(sol[0]) == 6)
    print('  D=%d: Euler-Lagrange operators of B1..B6 linearly independent: %s' % (Dv, indep))
    for name, Lc in candidates(bx, Dv).items():
        vec = decompose(EL(Lc, phi), ELB, funcs=(phi,))
        print('    %-34s -> c(B1..B6) = %s' % (name, vec if vec is not None else 'NOT IN SPAN'))

print('\n== map to phi~ = a^(D/2-1) varphi (symbolic D) ==')
R = assemble()
box = make_box(INPUTS['box'])
S = structures(box, f)
s = D/2 - 1
P = a**(-s)*pt
Bt = KW_BASIS(box, a, P, D, d0, lap, flat_grad_sq, spatial_grad_sq)
Bt['B6'] = H**4*a**D*P**2
VB = {k: decompose(EL(v, pt).replace(pt.func, f.func), S) for k, v in Bt.items()}
for k, v in VB.items():
    print('  phi~-vertex of %s: %s' % (k, fmt_vec(v)))
M6 = sp.Matrix([VB[k] for k in ('B1', 'B2', 'B3', 'B4', 'B5', 'B6')])
print('  rank of the phi~-vertices of B1..B6:', M6.rank(simplify=True), '(= dim of the symmetric-kernel space:',
      R['symmetric']['dim'], ')')
# each satisfies the symmetric constraints
sol = R['symmetric']['solution']
ks = sp.symbols('k1:10')
ok = all(all(sp.simplify(v.subs(dict(zip(ks, VB[k]))) - VB[k][ks.index(kk)]) == 0 for kk, v in sol.items()) for k in VB)
print('  every phi~-vertex of B1..B6 satisfies the symmetric-kernel constraints:', ok)
M4 = sp.Matrix([VB[k] for k in ('B1', 'B2', 'B5', 'B6')])
MP = sp.Matrix([R['printed_vertices']['P%d' % i] for i in (1, 2, 3, 4)])
print('  rank[B1,B2,B5,B6] =', M4.rank(simplify=True), ' rank[V(P1..P4)] =', MP.rank(simplify=True),
      ' rank of both together =', M4.col_join(MP).rank(simplify=True), '(4 = same 4-dim space)')
print('runtime %.1f s' % (time.time() - T0))
