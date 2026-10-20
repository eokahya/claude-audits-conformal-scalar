"""check_vertices.py -- T01 code checks (3) and (4): vertices, polarization and Weyl-mode tests.

Purpose
    Check the cubic and quartic vertices of the rescaled-frame matter action
        L_K  = -(1/2) d_m phi~ d_n phi~ g~^{mn} sqrt(-g~),
        L_CC = -(D-2)/(8(D-1)) phi~^2 R~ sqrt(-g~),     g~ = eta + kappa h,
    against the exact metric, and test their relative normalization with the
    Weyl (pure-trace) mode h_{mn} = sigma eta_{mn}.

Equations checked
    B (14) (kinetic term to O(kappa^2)); A (28) = B (21) (kinetic cubic vertex);
    A (22) = B (19) with kappa~ = (D-2) kappa/(8(D-1)) (conformal cubic vertex);
    the quartic bracket of A (15) = B (15) (polarization, momentum space);
    the Weyl-mode couplings: cubic c = (D-2) kappa/4, and the quartic one.

Method
    (A) Kinetic bracket: exact inverse (adjugate/determinant) and exact
        sqrt(-det g~), a = 1 (adapted from the prior audit's
        code/01_feynman_rules/check_eq6.py), Taylor-expanded in kappa:
        D = 2, 3 symbolic h; D = 4, 5 random rational h.  Compared with B (14).
        Polarization with distinct scalar legs (p, q) and distinct gravitons
        (h3, h4), D = 3, 4 symbolic: coefficient of t1 t2 s3 s4.
    (B) Conformal cubic vertex: O(kappa) of -(D-2)/(8(D-1)) phi~^2 sqrt(-g~)R~ from
        exact jets (D = 3, 4, 5) equals -kappa~ phi~^2 (-d^2 h + d_m d_n h^{mn}).
    (C) Quartic conformal vertex in momentum space: two plane-wave gravitons
        eps3 e^{i k3.x}, eps4 e^{i k4.x} (random rational, distinct momenta);
        the s3 s4 coefficient of the exact (sqrt(-g)R)^(2) against the
        bilinear form of the printed bracket, D = 3, 4.
    (D) Weyl mode h = sigma eta.  The rescaled matter action is Weyl invariant,
        so for g~ = (1 + kappa sigma) eta it equals the flat action of
        (1 + kappa sigma)^{(D-2)/4} phi~ up to a total derivative.
        (D1) cubic: (22) + (28) - c sigma phi~ d^2 phi~ is a total derivative iff
             c = (D-2) kappa/4;
        (D2) quartic: kinetic O(kappa^2) of B (14) + conformal O(kappa^2) of A (15)
             minus the O(kappa^2) part of -(1/2)(d[(1+kappa sigma)^{(D-2)/4} phi~])^2
             is a total derivative.
        Both are tested (i) at symbolic D, by reduction to a basis modulo total
        derivatives, and (ii) at D = 3, 4, 5, 6 with arbitrary functions
        sigma(x), phi~(x), by the Euler-Lagrange operator (a density is a total
        divergence iff all its Euler-Lagrange expressions vanish identically).
        Negative controls: kappa~ replaced by kappa/12 at D = 5, and the sign of
        the conformal vertex flipped.

Expected result
    All checks True / 0; the negative controls give nonzero Euler-Lagrange
    expressions.

Runtime
    About 3 minutes (the D = 4 symbolic polarization of (A) takes most of it).

Run
    python3 check_vertices.py
"""
import random
import time

import sympy as sp
from sympy.calculus.euler import euler_equations

from jetcurv import R, eta, random_jets, exact_series, structures, plane_wave_jets, bilinear_structures
from printed_inputs import PRINTED

kappa = sp.Symbol('kappa')
Dsym = sp.Symbol('D')
t0 = time.time()
STR = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9', 'S10']
PR_QUAD = PRINTED['A15']['value']['quadratic']
B14 = PRINTED['B14']['value']


def symm(D, name):
    M = sp.zeros(D, D)
    for i in range(D):
        for j in range(i, D):
            s = sp.Symbol(f'{name}{i}{j}'); M[i, j] = s; M[j, i] = s
    return M


def kin_bracket_printed(h, D, k):
    """B (14) curly bracket, indices raised with eta, as a matrix (upper indices)."""
    E = eta(D); Ei = E.inv(); hu = Ei * h * Ei; tr = (Ei * h).trace()
    hh = sum(h[i, j] * hu[i, j] for i in range(D) for j in range(D))
    chain = hu * E * hu
    return (B14['K0'] * Ei + k * (B14['K1b'] * Ei * tr + B14['K1a'] * hu)
            + k ** 2 * (B14['K2a'] * Ei * tr ** 2 + B14['K2b'] * Ei * hh + B14['K2c'] * tr * hu + B14['K2d'] * chain))


def kin_exact(h, D, k):
    g = eta(D) + k * h
    detg = g.det()
    M = sp.sqrt(-detg) * g.adjugate() / detg
    return M.applyfunc(lambda e: sp.series(e, k, 0, 3).removeO())


print('== (A) kinetic term: exact sqrt(-g~) g~^{mn} versus B (14), and A (28) = B (21) ==')
rng = random.Random(3)
for D in (2, 3, 4, 5):
    if D <= 3:
        h = symm(D, 'h')
    else:
        h = sp.zeros(D, D)
        for i in range(D):
            for j in range(i, D):
                v = R(rng.randint(-9, 9), rng.randint(1, 7)); h[i, j] = v; h[j, i] = v
    diff = (kin_exact(h, D, kappa) - kin_bracket_printed(h, D, kappa)).applyfunc(sp.expand)
    ok = all(e == 0 for e in diff)
    # A (28): O(kappa) of -(1/2) p_m p_n (...) = -(1/2) kappa p p (-h^{mn} + eta^{mn} h/2)
    E = eta(D); Ei = E.inv(); hu = Ei * h * Ei; tr = (Ei * h).trace()
    p = sp.Matrix(sp.symbols(f'p0:{D}'))
    L1_exact = sp.expand(-R(1, 2) * (p.T * kin_exact(h, D, kappa) * p)[0, 0]).coeff(kappa, 1)
    L1_A28 = sp.expand(-R(1, 2) * (p.T * (-hu + R(1, 2) * Ei * tr) * p)[0, 0])
    tag = 'symbolic h' if D <= 3 else 'random rational h'
    print(f'  D={D} ({tag}): B (14) bracket exact: {ok};  A (28) cubic vertex exact: {sp.expand(L1_exact - L1_A28) == 0}')

print('  polarization, distinct legs (p, q; h3, h4):')
t1s, t2s, s3, s4 = sp.symbols('t1 t2 s3 s4')
for D in (3, 4):
    p = sp.Matrix(sp.symbols(f'p0:{D}')); q = sp.Matrix(sp.symbols(f'q0:{D}'))
    h3, h4 = symm(D, 'a'), symm(D, 'b')
    P = t1s * p + t2s * q
    hsum = s3 * h3 + s4 * h4
    Lex = sp.expand(-R(1, 2) * (P.T * kin_exact(hsum, D, kappa) * P)[0, 0])
    Lpr = sp.expand(-R(1, 2) * (P.T * kin_bracket_printed(hsum, D, kappa) * P)[0, 0])
    c3ex = Lex.coeff(kappa, 1).coeff(t1s, 1).coeff(t2s, 1).coeff(s3, 1)
    c3pr = Lpr.coeff(kappa, 1).coeff(t1s, 1).coeff(t2s, 1).coeff(s3, 1)
    c4ex = Lex.coeff(kappa, 2).coeff(t1s, 1).coeff(t2s, 1).coeff(s3, 1).coeff(s4, 1)
    c4pr = Lpr.coeff(kappa, 2).coeff(t1s, 1).coeff(t2s, 1).coeff(s3, 1).coeff(s4, 1)
    print(f'    D={D}: phi1 phi2 h3 vertex equal: {sp.expand(c3ex - c3pr) == 0};'
          f'  phi1 phi2 h3 h4 vertex equal: {sp.expand(c4ex - c4pr) == 0}')
print(f'  [{time.time() - t0:.1f} s]')

print('== (B) conformal cubic vertex from the exact curvature: -kappa~ phi^2 R1, kappa~ = (D-2)kappa/(8(D-1)) ==')
for D, sd in ((3, 21), (4, 22), (5, 23)):
    jets = random_jets(D, random.Random(sd))
    ser = exact_series(*jets, D, kappa)
    S = structures(*jets, D)
    cxi = -R(D - 2, 8 * (D - 1))
    lhs = cxi * kappa * ser['sqrtgR'][1]                     # O(kappa) of L_CC / phi~^2
    ktil = R(D - 2, 8 * (D - 1)) * kappa
    rhs = -ktil * S['R1']
    print(f'  D={D}: O(kappa) of L_CC/phi~^2 = -kappa~ (-d^2h + dd h): {sp.expand(lhs - rhs) == 0};'
          f'  kappa~/kappa = {R(D - 2, 8 * (D - 1))}')

print('== (C) quartic conformal vertex, two plane-wave gravitons (momentum-space polarization) ==')
s3, s4 = sp.symbols('s3 s4')
for D, sd in ((3, 31), (4, 32)):
    rr = random.Random(sd)
    def reps():
        M = sp.zeros(D, D)
        for i in range(D):
            for j in range(i, D):
                v = R(rr.randint(-6, 6), rr.randint(1, 5)); M[i, j] = v; M[j, i] = v
        return M
    e3, e4 = reps(), reps()
    k3 = [R(rr.randint(-6, 6), rr.randint(1, 5)) for _ in range(D)]
    k4 = [R(rr.randint(-6, 6), rr.randint(1, 5)) for _ in range(D)]
    jets = plane_wave_jets(D, [e3, e4], [k3, k4], [s3, s4])
    ser = exact_series(*jets, D, kappa)
    ex34 = sp.expand(ser['sqrtgR'][2]).coeff(s3, 1).coeff(s4, 1)
    jA = plane_wave_jets(D, [e3], [k3], [1]); jB = plane_wave_jets(D, [e4], [k4], [1])
    Bf = bilinear_structures(jA, jB, D)
    pr34 = sp.expand(2 * sum(sp.sympify(PR_QUAD[k]) * Bf[k] for k in STR))   # s3 s4 coefficient = 2 x bilinear form
    print(f'  D={D}: s3 s4 coefficient exact = {ex34}; from printed bracket = {pr34}; equal: {sp.expand(ex34 - pr34) == 0}')
print(f'  [{time.time() - t0:.1f} s]')

print('== (D) Weyl mode h_{mn} = sigma eta_{mn} ==')
# (i) symbolic D: reduction modulo total derivatives
#     cubic monomials: A = phi^2 d^2 sigma, B = sigma (d phi)^2, C = sigma phi d^2 phi; relation A ~ 2C + 2B
#     quartic monomials: P = sigma^2 (d phi)^2, Q = phi^2 (d sigma)^2, X = sigma phi d sigma . d phi,
#                        Y = sigma phi^2 d^2 sigma ~ -Q - 2X,  Z = sigma^2 phi d^2 phi ~ -P - 2X
Dd = Dsym
ktil = (Dd - 2) / (8 * (Dd - 1)) * kappa
cxi = -(Dd - 2) / (8 * (Dd - 1))
# structures at h = sigma eta (contractions give powers of D)
S_at_mode = {'S1': ('Ys', 1), 'S2': ('Ys', Dd), 'S3': ('Ys', Dd), 'S4': ('Qs', Dd), 'S5': ('Qs', Dd),
             'S6': ('Qs', 1), 'S7': ('Qs', 1), 'S8': ('Qs', Dd ** 2), 'S9': ('Ys', Dd ** 2), 'S10': ('Ys', Dd)}
# cubic: (22): -kappa~ phi^2 (-D d^2 sigma + d^2 sigma) ;  (28): -(1/2) kappa (D/2 - 1) sigma (d phi)^2
cA = -ktil * (1 - Dd)
cB = -R(1, 2) * kappa * (B14['K1a'] + Dd * B14['K1b'])
for label, cfac in (('c = (D-2) kappa/4', (Dd - 2) * kappa / 4),):
    # L3 - c C ~ (2 cA - c) C + (2 cA + cB) B
    resC = sp.simplify(2 * cA - cfac); resB = sp.simplify(2 * cA + cB)
    print(f'  (D1, symbolic D) cubic: residual coefficients modulo total derivatives: C: {resC}, B: {resB}  [{label}]')
# quartic: vertices
kin4 = -R(1, 2) * kappa ** 2 * (B14['K2a'] * Dd ** 2 + B14['K2b'] * Dd + B14['K2c'] * Dd + B14['K2d'])   # times P
cc_Y = cxi * kappa ** 2 * sum(sp.sympify(PR_QUAD[k]) * c for k, (t, c) in S_at_mode.items() if t == 'Ys')
cc_Q = cxi * kappa ** 2 * sum(sp.sympify(PR_QUAD[k]) * c for k, (t, c) in S_at_mode.items() if t == 'Qs')
# reduce Y ~ -Q - 2X
vert = {'P': kin4, 'Q': cc_Q - cc_Y, 'X': -2 * cc_Y}
pp = (Dd - 2) / 4
target = {'P': -R(1, 2) * pp * (2 * pp - 1) * kappa ** 2, 'X': -pp * (2 * pp - 1) * kappa ** 2, 'Q': -R(1, 2) * pp ** 2 * kappa ** 2}
print('  (D2, symbolic D) quartic, coefficients modulo total derivatives (vertices - target):',
      {k: sp.factor(sp.simplify(vert[k] - target[k])) for k in ('P', 'Q', 'X')})
print('       conformal bracket at h = sigma eta: Y-coefficient', sp.factor(sum(sp.sympify(PR_QUAD[k]) * c for k, (t, c) in S_at_mode.items() if t == 'Ys')),
      ', Q-coefficient', sp.factor(sum(sp.sympify(PR_QUAD[k]) * c for k, (t, c) in S_at_mode.items() if t == 'Qs')))
print(f'  [{time.time() - t0:.1f} s]')


def ddalem(f, X):
    return -sp.diff(f, X[0], 2) + sum(sp.diff(f, x, 2) for x in X[1:])


def dot(f, g, X):
    return -sp.diff(f, X[0]) * sp.diff(g, X[0]) + sum(sp.diff(f, x) * sp.diff(g, x) for x in X[1:])


def euler_zero(L, fields, X):
    eqs = euler_equations(L, fields, X)
    return [sp.simplify(sp.expand(e.lhs)) for e in eqs]


print('  (ii) explicit D, arbitrary sigma(x), phi~(x), Euler-Lagrange operator:')
for D in (3, 4, 5, 6):
    X = sp.symbols(f'x0:{D}')
    sg = sp.Function('sigma')(*X); ph = sp.Function('phi')(*X)
    kt = R(D - 2, 8 * (D - 1)) * kappa
    # cubic vertices (22) + (28) at h = sigma eta
    L22 = -kt * ph ** 2 * (-D * ddalem(sg, X) + ddalem(sg, X))
    L28 = -R(1, 2) * kappa * (-sg * dot(ph, ph, X) + R(1, 2) * D * sg * dot(ph, ph, X))
    L3 = L22 + L28 - R(D - 2, 4) * kappa * sg * ph * ddalem(ph, X)
    e3 = euler_zero(L3, [sg, ph], X)
    # quartic: B (14) O(kappa^2) + A (15) O(kappa^2) at h = sigma eta, versus the field-redefinition target
    kin4 = -R(1, 2) * kappa ** 2 * (B14['K2a'] * D ** 2 + B14['K2b'] * D + B14['K2c'] * D + B14['K2d']) * sg ** 2 * dot(ph, ph, X)
    Ys = sg * ddalem(sg, X); Qs = dot(sg, sg, X)
    Smode = {'S1': Ys, 'S2': D * Ys, 'S3': D * Ys, 'S4': D * Qs, 'S5': D * Qs, 'S6': Qs, 'S7': Qs,
             'S8': D ** 2 * Qs, 'S9': D ** 2 * Ys, 'S10': D * Ys}
    cc4 = -R(D - 2, 8 * (D - 1)) * kappa ** 2 * ph ** 2 * sum(sp.sympify(PR_QUAD[k]) * Smode[k] for k in STR)
    Om = (1 + kappa * sg) ** R(D - 2, 4)
    Lflat = -R(1, 2) * dot(Om * ph, Om * ph, X)
    target4 = sp.expand(sp.series(Lflat, kappa, 0, 3).removeO()).coeff(kappa, 2) * kappa ** 2
    e4 = euler_zero(kin4 + cc4 - target4, [sg, ph], X)
    # negative controls
    Lbad1 = (-(kappa / 12) * ph ** 2 * (-D * ddalem(sg, X) + ddalem(sg, X)) + L28
             - R(D - 2, 4) * kappa * sg * ph * ddalem(ph, X))
    Lbad2 = -L22 + L28 - R(D - 2, 4) * kappa * sg * ph * ddalem(ph, X)
    nb1 = any(e != 0 for e in euler_zero(Lbad1, [sg, ph], X)) if D != 4 else 'n/a (kappa/12 is exact at D=4)'
    nb2 = any(e != 0 for e in euler_zero(Lbad2, [sg, ph], X))
    print(f'    D={D}: cubic E-L = {e3};  quartic E-L = {e4};  negative controls nonzero: kappa/12: {nb1}, sign flip: {nb2}'
          f'   [{time.time() - t0:.1f} s]')
print(f'total runtime {time.time() - t0:.1f} s')
