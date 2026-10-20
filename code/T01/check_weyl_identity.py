"""check_weyl_identity.py -- T01 code check (2): the Weyl identity with its total derivative.

Purpose
    Verify, by direct symbolic computation of the Ricci scalar, the identity
    derived in the T01 notes (derivation (a)):

        L_Mat(phi, g) = L_Mat(phi~, g~) + d_mu V^mu,
        L_Mat(phi, g) = -(1/2) d_m phi d_n phi g^{mn} sqrt(-g) - (D-2)/(8(D-1)) phi^2 R sqrt(-g),
        g = Omega^2 g~,  phi = Omega^{(2-D)/2} phi~,
        V^mu = (D-2)/4 * phi~^2 sqrt(-g~) g~^{mu nu} d_nu ln Omega,

    which is A (8) = B (8) = C (6) with the total derivative written out.

Equations checked
    A (8), B (8), C (6); the explicit total derivative (not printed).

Method
    Omega = exp(w).  Ricci scalar by direct symbolic differentiation (MTW sign
    conventions, same routine as check_curvature_bracket.py, validated there on
    de Sitter).
    (a) conformally flat g = exp(2w) eta, with w(x), phi~(x) arbitrary functions
        of all D coordinates, D = 3, 4, 5, 6 (the plan's 'conformally flat' test);
    (b) g~ = diag(-e^{2A}, e^{2B}, e^{2C}[, e^{2E}]) with arbitrary functions,
        D = 3 and D = 4;
    (c) non-diagonal g~ = eta + kappa h(x), random rational quadratic polynomial
        h, kappa = 1/5, polynomial w and phi~, D = 3, evaluated exactly at two
        rational points;
    (d) de Sitter specialization at symbolic D: g~ = eta, Omega = a = -1/(H eta),
        phi~ = f(eta): -(1/2)a^{D-2}eta^{mn}d phi d phi - (D-2)D H^2 a^D phi^2/8
        = -(1/2) eta^{mn} d phi~ d phi~ + d_0 V^0,  V^0 = -(D-2) H a phi~^2/4
        (the spatial-gradient part is invariant without any total derivative);
    (e) negative control: with the total derivative dropped, the residual is
        nonzero (so the identity holds only up to a total derivative).

Expected result
    'residual = 0' everywhere in (a)-(d); a nonzero residual in (e).

Runtime
    About 10 s.

Run
    python3 check_weyl_identity.py
"""
import random
import time

import sympy as sp

R = sp.Rational


def ricci_direct(g, X, gi=None):
    Dm = len(X)
    if gi is None:
        gi = g.inv()
    Gam = [[[R(1, 2) * sum(gi[r, s] * (sp.diff(g[s, n], X[m]) + sp.diff(g[s, m], X[n]) - sp.diff(g[m, n], X[s]))
                           for s in range(Dm)) for n in range(Dm)] for m in range(Dm)] for r in range(Dm)]
    Ric = sp.zeros(Dm, Dm)
    for m in range(Dm):
        for n in range(Dm):
            t = sum(sp.diff(Gam[r][m][n], X[r]) for r in range(Dm)) - sum(sp.diff(Gam[r][r][m], X[n]) for r in range(Dm))
            t += sum(Gam[r][r][l] * Gam[l][m][n] for r in range(Dm) for l in range(Dm))
            t -= sum(Gam[r][n][l] * Gam[l][r][m] for r in range(Dm) for l in range(Dm))
            Ric[m, n] = t
    return sum(gi[m, n] * Ric[m, n] for m in range(Dm) for n in range(Dm))


def L_mat(phi, g, X, sqrtg, gi):
    Dm = len(X)
    kin = -R(1, 2) * sum(sp.diff(phi, X[m]) * sp.diff(phi, X[n]) * gi[m, n] for m in range(Dm) for n in range(Dm)) * sqrtg
    cc = -R(Dm - 2, 8 * (Dm - 1)) * phi ** 2 * ricci_direct(g, X, gi) * sqrtg
    return kin + cc


def weyl_residual(gt, gti, sqrtgt, w, phit, X, with_td=True):
    """L(phi, e^{2w} gt) - L(phit, gt) - d_mu V^mu."""
    Dm = len(X)
    Om2 = sp.exp(2 * w)
    g = Om2 * gt
    gi = gti / Om2
    sqrtg = sp.exp(Dm * w) * sqrtgt
    phi = sp.exp(R(2 - Dm, 2) * w) * phit
    lhs = L_mat(phi, g, X, sqrtg, gi)
    rhs = L_mat(phit, gt, X, sqrtgt, gti)
    if with_td:
        V = [R(Dm - 2, 4) * phit ** 2 * sqrtgt * sum(gti[m, n] * sp.diff(w, X[n]) for n in range(Dm)) for m in range(Dm)]
        rhs += sum(sp.diff(V[m], X[m]) for m in range(Dm))
    return lhs - rhs


t0 = time.time()
print('== (a) conformally flat g = e^{2w} eta, arbitrary w(x), phi~(x) ==')
for Dm in (3, 4, 5, 6):
    X = sp.symbols(f'x0:{Dm}')
    w = sp.Function('w')(*X)
    pt = sp.Function('f')(*X)
    E = sp.diag(*([-1] + [1] * (Dm - 1)))
    res = weyl_residual(E, E, sp.Integer(1), w, pt, X)
    res = sp.simplify(sp.expand(res))
    print(f'  D={Dm}: residual = {res}   [{time.time() - t0:.1f} s]')

print('   sensitivity controls (conformally flat, D=4 and D=5):')
for Dm in (4, 5):
    X = sp.symbols(f'x0:{Dm}')
    w = sp.Function('w')(*X)
    pt = sp.Function('f')(*X)
    E = sp.diag(*([-1] + [1] * (Dm - 1)))
    r_noTD = sp.simplify(sp.expand(weyl_residual(E, E, sp.Integer(1), w, pt, X, with_td=False)))
    print(f'     D={Dm}: total derivative dropped -> residual is zero: {r_noTD == 0}  (expected False)')
    # wrong conformal coupling: replace (D-2)/(8(D-1)) by 1/12 (the D=4 value) in both frames
    Om2 = sp.exp(2 * w)
    g = Om2 * E; gi = E / Om2; sqrtg = sp.exp(Dm * w); phi = sp.exp(R(2 - Dm, 2) * w) * pt
    def Lwrong(ph, gg, ggi, sq):
        kin = -R(1, 2) * sum(sp.diff(ph, X[m]) * sp.diff(ph, X[n]) * ggi[m, n] for m in range(Dm) for n in range(Dm)) * sq
        return kin - R(1, 12) * ph ** 2 * ricci_direct(gg, X, ggi) * sq
    V = [R(Dm - 2, 4) * pt ** 2 * sum(E[m, n] * sp.diff(w, X[n]) for n in range(Dm)) for m in range(Dm)]
    r_xi = sp.simplify(sp.expand(Lwrong(phi, g, gi, sqrtg) - Lwrong(pt, E, E, sp.Integer(1))
                                 - sum(sp.diff(V[m], X[m]) for m in range(Dm))))
    print(f'     D={Dm}: coupling 1/12 instead of (D-2)/(8(D-1)) -> residual is zero: {r_xi == 0}'
          + ('  (expected True: 1/12 is the conformal value at D=4)' if Dm == 4 else '  (expected False)'))

print('== (b) diagonal g~ with arbitrary functions, arbitrary w, phi~ ==')
for Dm in (3, 4):
    X = sp.symbols(f'x0:{Dm}')
    fs = [sp.Function(n)(*X) for n in 'ABCE'[:Dm]]
    gt = sp.diag(*([-sp.exp(2 * fs[0])] + [sp.exp(2 * f) for f in fs[1:]]))
    gti = sp.diag(*([-sp.exp(-2 * fs[0])] + [sp.exp(-2 * f) for f in fs[1:]]))
    sqrtgt = sp.exp(sum(fs))
    w = sp.Function('w')(*X)
    pt = sp.Function('f')(*X)
    res = sp.simplify(sp.expand(weyl_residual(gt, gti, sqrtgt, w, pt, X)))
    print(f'  D={Dm}: residual = {res}   [{time.time() - t0:.1f} s]')

print('== (c) non-diagonal g~ = eta + h(x)/5 (random quadratic polynomial), D=3, exact at two points ==')
rng = random.Random(5)
Dm = 3
X = sp.symbols('x0:3')


def rpoly(scale=1):
    p = R(rng.randint(-4, 4), rng.randint(1, 3))
    p += sum(R(rng.randint(-4, 4), rng.randint(1, 3)) * X[l] for l in range(Dm))
    p += sum(R(rng.randint(-4, 4), rng.randint(1, 3)) * X[l] * X[r] for l in range(Dm) for r in range(l, Dm))
    return scale * p


h = sp.zeros(Dm, Dm)
for m in range(Dm):
    for n in range(m, Dm):
        v = rpoly(); h[m, n] = v; h[n, m] = v
gt = sp.diag(-1, 1, 1) + R(1, 5) * h
gti = gt.inv()
sqrtgt = sp.sqrt(-gt.det())
w = rpoly(R(1, 7))
pt = rpoly()
res = weyl_residual(gt, gti, sqrtgt, w, pt, X)
for P in ({X[0]: R(1, 10), X[1]: R(-1, 7), X[2]: R(1, 9)}, {X[0]: R(-1, 8), X[1]: R(1, 11), X[2]: R(1, 6)}):
    val = sp.nsimplify(sp.simplify(res.subs(P)))
    print(f'  point {tuple(P.values())}: residual = {val}   [{time.time() - t0:.1f} s]')
res_noTD = weyl_residual(gt, gti, sqrtgt, w, pt, X, with_td=False)
P = {X[0]: R(1, 10), X[1]: R(-1, 7), X[2]: R(1, 9)}
print(f'== (e) negative control: total derivative dropped, same point: residual = '
      f'{sp.N(res_noTD.subs(P), 12)}')

print('== (d) de Sitter specialization at symbolic D ==')
Dsym, Hs, et = sp.symbols('D H eta')
f = sp.Function('f')(et)
a = -1 / (Hs * et)
phi = a ** (1 - Dsym / 2) * f
xi_R = (Dsym - 2) / (4 * (Dsym - 1)) * Dsym * (Dsym - 1) * Hs ** 2
lhs = -R(1, 2) * a ** (Dsym - 2) * (-(sp.diff(phi, et)) ** 2) - R(1, 2) * xi_R * a ** Dsym * phi ** 2
V0 = -(Dsym - 2) * Hs * a * f ** 2 / 4
rhs = -R(1, 2) * (-(sp.diff(f, et)) ** 2) + sp.diff(V0, et)
print(f'  time-derivative part: residual = {sp.simplify(sp.expand(sp.powsimp(lhs - rhs, force=True)))}')
print('  spatial part: a^{D-2} (grad phi)^2 = a^{D-2} a^{2-D} (grad phi~)^2 identically (no total derivative needed)')
print(f'  V^0 in terms of g~ = eta: (D-2)/4 * phi~^2 * eta^{{00}} * d_0 ln a = '
      f'{sp.simplify((Dsym - 2) / 4 * f ** 2 * (-1) * sp.diff(sp.log(-1 / (Hs * et)), et) - V0)} (difference from V0)')
print(f'total runtime {time.time() - t0:.1f} s')
