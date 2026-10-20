"""
verify_quasipoly.py -- T06 (verifier, round 2): EXACT test of Paper A Table VI with
quasi-polynomial test functions, i.e. a different function class and a different
realisation of the integrals I^n than all other T06 scripts.

Equations checked
    Paper A (arXiv:1409.7753v2) Table VI, all eleven rows, as printed and with the
    candidate corrections, against its definition F(y) d0^2 d0'^2 A(y) with the
    operators of Paper A (80)-(90); the derived table of the notes (result box of
    T06.tex); the kernel relation (eq:T06:kernel) and the claim
    printed(corrected) - derived = K[f]; the exact residuals of the one-correction
    variants.

Purpose
    The other scripts use F = y^p, A = y^q (zero integration constants) or non-power
    F, A with I^n = Cauchy integral from 0.  Here
        F = P_F(y) e^{c1 y},   A = P_A(y) e^{c2 y}     (P_F, P_A polynomials).
    Every table entry then lies in V_k = { P(y) e^{k y} }, k = c1 + c2 != 0.  On V_k the
    derivative d/dy is invertible and I = (d/dy)^{-1} is unique (V_k contains no
    constants):  I[P e^{ky}] = Q e^{ky},  Q = sum_j (-1)^j P^{(j)} / k^{j+1}.
    If the table holds here too, it depends only on I being a two-sided inverse of
    d/dy on a space closed under d/dy and multiplication by y -- the property behind
    the integration-by-parts steps of (74).  This bears on the reader flag about
    dropped integration constants.

Method (imports nothing from the other T06 scripts)
    Explicit conformal coordinates: a = -1/(H eta) (Paper A (4)), so a a' H^2 =
    1/(eta eta') and, from (33), y = (r^2 - (eta-eta')^2)/(eta eta'); radial Laplacian
    d_r^2 + (D-2)/r d_r (exact on functions of r = ||x-x'|| in D-1 space dimensions);
    Box from (62):  Box = -H^2 eta^2 d_eta^2 + (D-2) H^2 eta d_eta + H^2 eta^2 Lap.
    Own chain-rule engine: an operator acting on a generic f(y) is an expression
    linear in symbols f0, f1, ... (= f^(j)(y)); d_v E = dE/dv + sum_j dE/dfj f_{j+1} dy/dv.
    At a rational point (eta, eta', r) the coefficients are polynomials in a SYMBOLIC
    D; with f^(j) = e^{ky} (d/dy + k)^j P the factor e^{ky} drops out.  Hence the
    residual  sum_X X[f_X] - F d0^2 d0'^2 A  (divided by e^{ky}) is an exact rational
    polynomial in D, tested for vanishing.  Three points (one timelike, y < 0: all
    functions here are entire in y), three (F, A) pairs.
    Own transcriptions: the printed table from the 600/1200-dpi rendering of p. 21,
    the derived table from the result box of T06.tex.

Expected result
    derived table: residual == 0 (identically in D) at all points, all pairs;
    printed table: == 0 only with BOTH corrections (beta1 <-> beta2, primes restored);
    the residual with only the primes restored equals (D-2)(3D-4)/2 (beta1-beta2)[I^4[FA'''']];
    with only the betas exchanged it equals
        gamma1[-20(D-1) I[y I^2[(F-F')A''']]] + gamma2[-32y I^2[(F-F')A''']];
    reading '1/2(D-2)2D' in eps1 as 1/2(D-2)^2 D fails, with a residual proportional to
    D(D-2)(D-4); K[f] sums to zero; printed(corrected) - derived = K[f] entry by entry.
    Runtime: ~5 s.
"""
import sympy as sp

D = sp.Symbol('D')
yv = sp.Symbol('y')
eta, etp, r = sp.symbols('eta etp r')
H = sp.Rational(7, 5)
R = sp.Rational
NF = 12
fs = sp.symbols('f0:%d' % NF)

Yc = (r**2 - (eta - etp)**2)/(eta*etp)          # (33) with a a' H^2 = 1/(eta eta')
a = -1/(H*eta)
ap = -1/(H*etp)
dY = {v: sp.diff(Yc, v) for v in (eta, etp, r)}


def d(e, v):
    """total derivative of an expression linear in f0..f(NF-1), f_j = f^(j)(y)."""
    out = sp.diff(e, v)
    for j in range(NF - 1):
        c = sp.diff(e, fs[j])
        if c != 0:
            out += c*fs[j + 1]*dY[v]
    return out


def lap(e):
    return d(d(e, r), r) + (D - 2)/r*d(e, r)


def box(e):                                      # (62): a^-1 = -H eta, a^-2 = H^2 eta^2
    return -H**2*eta**2*d(d(e, eta), eta) + (D - 2)*H**2*eta*d(e, eta) + H**2*eta**2*lap(e)


m, n, f = a*ap, a**2 + ap**2, fs[0]
OPS = {                                          # (80)-(90), a, a' to the left
    'alpha': lambda: m**2*box(box(f)), 'beta1': lambda: m**2*H**2*box(f),
    'beta2': lambda: m*n*H**2*box(f), 'gamma1': lambda: m**2*H**4*f,
    'gamma2': lambda: m*n*H**4*f, 'gamma3': lambda: m*(a + ap)**2*H**4*f,
    'delta': lambda: n*lap(box(f)), 'eps1': lambda: m*H**2*lap(f),
    'eps2': lambda: n*H**2*lap(f), 'eps3': lambda: (a + ap)**2*H**2*lap(f),
    'zeta': lambda: lap(lap(f)),
}
OPEXPR = {k: sp.expand(v()) for k, v in OPS.items()}
LHSEXPR = sp.expand(d(d(d(d(f, eta), eta), etp), etp))   # d0^2 d0'^2 A, A^(j) -> f_j


def make_cache(pt):
    c = {}
    for X, E in list(OPEXPR.items()) + [('lhs', LHSEXPR)]:
        e = E.subs(pt)
        c[X] = [sp.expand(sp.together(e.coeff(fs[j]))) for j in range(NF)]
    c['y0'] = Yc.subs(pt)
    return c


def Iq(P, k, nn=1):
    """n-fold I on V_k: I[P e^{ky}] = Q e^{ky}, Q = sum_j (-1)^j P^(j) / k^(j+1)."""
    for _ in range(nn):
        Q, j, Pj = 0, 0, sp.expand(P)
        while Pj != 0:
            Q += (-1)**j*Pj/k**(j + 1)
            Pj = sp.diff(Pj, yv)
            j += 1
        P = sp.expand(Q)
    return P


def dpow(P, j, k):
    """(d/dy)^j acting on P e^{ky}, divided by e^{ky}."""
    for _ in range(j):
        P = sp.expand(sp.diff(P, yv) + k*P)
    return P


def build(PF, PA, c1, c2):
    k = c1 + c2
    I = lambda P, nn=1: Iq(P, k, nn)
    y = yv
    dA = lambda j: dpow(PA, j, c2)
    Fp = sp.expand(sp.diff(PF, yv) + c1*PF)                  # F'/e^{c1 y}
    FA4 = sp.expand(PF*dA(4))
    a1, a2, a3 = [sp.expand(Fp*dA(j)) for j in (1, 2, 3)]   # F'A', F'A'', F'A'''
    FA3 = sp.expand(PF*dA(3))                                # unprimed F A''' (as printed)
    g = I(FA4, 4)
    J1 = sp.expand(I(a1) + I(a2, 2) + I(a3, 3))
    J2 = sp.expand(I(a2) + I(a3, 2))
    J3 = I(a3)
    S = sp.expand(24*J2 + 24*(y - 2)*J3)
    der = {                                                  # result box of T06.tex
        'alpha': g, 'beta1': -(D - 2)*(D - 1)*g, 'beta2': R(1, 2)*(D - 2)**2*g,
        'gamma1': R(1, 2)*(D - 2)**3*(D - 1)*g + 4*(y - 2)*J1 + (14*y**2 - 56*y + 44)*J2
                  + 8*(y - 2)*(y**2 - 4*y + 6)*J3,
        'gamma2': R(1, 2)*(D - 2)**2*y*I(FA4, 3) + 4*J1 + (8*y - 16)*J2
                  + (2*y**2 - 8*y + 48)*J3 - 12*(D - 1)*(I(a2, 2) + I(a3, 3))
                  + (D - 1)*(24*I(a3, 2) - 12*I(y*I(a3))),
        'gamma3': R(1, 2)*(D - 2)**2*(y**2*I(FA4, 2) + y*I(FA4, 3)) + R(1, 2)*(D - 2)**3*y*I(FA4, 3),
        'delta': -g,
        'eps1': (D - 2)*D*g + 2*(D - 2)*I(y*I(FA4, 2)) - R(1, 2)*(D - 2)*I(y**2*I(FA4, 2))
                - R(1, 2)*(D - 2)*D*I(y*I(FA4, 3)) - R(1, 4)*(D - 2)**3*I(FA4, 5)
                - (D - 2)**2*g - (D - 2)*(D - 1)*g,
        'eps2': 6*(I(a2, 3) + I(a3, 4)) + 6*I(y*I(a3), 2) - 12*I(a3, 3),
        'eps3': -(D - 2)*y*I(FA4, 3), 'zeta': g + R(1, 2)*(D - 2)*I(FA4, 5),
    }
    assert sp.expand(der['eps2'] - R(1, 4)*I(S, 2)) == 0          # eps2 = I^2[S]/4
    assert sp.expand(der['gamma2'] - (R(1, 2)*(D - 2)**2*y*I(FA4, 3) + 4*J1 + (8*y - 16)*J2
                     + (2*y**2 - 8*y + 48)*J3 - R(1, 2)*(D - 1)*I(S))) == 0

    def printed(primes=False, swap=False, eps1sq=False):     # p. 21, own transcription
        X3 = a3 if primes else FA3
        c = R(1, 2)*((D - 2)**2*D if eps1sq else (D - 2)*2*D)
        T = {
            'alpha': I(FA4, 4),
            'beta1': R(1, 2)*(D - 2)**2*I(FA4, 4),
            'beta2': -(D - 2)*(D - 1)*I(FA4, 4),
            'gamma1': (R(1, 2)*(D - 2)**3*(D - 1)*I(FA4, 4) - 2*(D - 1)*(I(a1, 2) + I(a2, 3) + I(a3, 4))
                       + (12 + 40*y - 26*y**2)*(I(a2) + I(a3, 2)) + 8*(D - 1)*(I(a2, 2) + I(a3, 3))
                       + (-48*y + 64*y**2 - 20*y**3)*I(a3)
                       + (D - 1)*(-24*I(a3, 2) + 28*I(y*I(a3)) - 14*I(y**2*I(a3)))
                       - 20*(D - 1)*I(y*I(a2) + y*I(X3, 2))),
            'gamma2': (R(1, 2)*(D - 2)**2*y*I(FA4, 3) - 32*y*(I(a2) + I(X3, 2))
                       - 12*(D - 1)*(I(a2, 2) + I(a3, 3)) + (D - 1)*(24*I(a3, 2) - 12*I(y*I(a3)))
                       + (48*y - 26*y**2)*I(a3)),
            'gamma3': R(1, 2)*(D - 2)**2*(y**2*I(FA4, 2) + y*I(FA4, 3)) + R(1, 2)*(D - 2)**3*y*I(FA4, 3),
            'delta': -I(FA4, 4),
            'eps1': (c*I(FA4, 4) + 2*(D - 2)*I(y*I(FA4, 2)) - R(1, 2)*(D - 2)*I(y**2*I(FA4, 2))
                     - R(1, 2)*(D - 2)*D*I(y*I(FA4, 3)) - R(1, 4)*(D - 2)**3*I(FA4, 5)
                     - (D - 2)**2*I(FA4, 4) - (D - 2)*(D - 1)*I(FA4, 4) + (I(a1, 3) + I(a2, 4) + I(a3, 5))
                     + 10*I(y*I(a2) + y*I(a3, 2), 2) - 4*(I(a2, 3) + I(a3, 4))
                     + 7*I(y**2*I(a3), 2) - 14*I(y*I(a3), 2) + 12*I(a3, 3)),
            'eps2': 6*(I(a2, 3) + I(a3, 4)) + 6*I(y*I(a3), 2) - 12*I(a3, 3),
            'eps3': -(D - 2)*y*I(FA4, 3),
            'zeta': I(FA4, 4) + R(1, 2)*(D - 2)*I(FA4, 5),
        }
        if swap:
            T['beta1'], T['beta2'] = T['beta2'], T['beta1']
        return {kk: sp.expand(v) for kk, v in T.items()}

    fk = sp.expand(4*J1 + (40*y - 16)*J2 + (28*y**2 - 56*y + 48)*J3)
    kern = {'gamma1': sp.expand((2 - y)*fk - R(1, 2)*(D - 1)*I(fk)), 'gamma2': -fk,
            'eps1': R(1, 4)*I(fk, 2)}
    dF = sp.expand(FA3 - a3)                                 # (F - F') A'''
    closed = {
        'primes only': {'beta1': R(1, 2)*(D - 2)*(3*D - 4)*g, 'beta2': -R(1, 2)*(D - 2)*(3*D - 4)*g},
        'swap only': {'gamma1': sp.expand(-20*(D - 1)*I(y*I(dF, 2))), 'gamma2': sp.expand(-32*y*I(dF, 2))},
    }
    return {kk: sp.expand(v) for kk, v in der.items()}, printed, kern, closed, k


def opsum(table, k, c):
    """sum_X X[f_X] / e^{k y0} at the cached point (exact, polynomial in D)."""
    y0, tot = c['y0'], 0
    for X, P in table.items():
        if P != 0:
            tot += sum(c[X][j]*dpow(P, j, k).subs(yv, y0) for j in range(NF) if c[X][j] != 0)
    return sp.expand(tot)


def lhs(PF, PA, c2, c):
    """F d0^2 d0'^2 A / e^{k y0}."""
    y0 = c['y0']
    return sp.expand(PF.subs(yv, y0)*sum(c['lhs'][j]*dpow(PA, j, c2).subs(yv, y0) for j in range(5)))


if __name__ == '__main__':
    pts = [{eta: R(-3, 7), etp: R(-11, 13), r: R(9, 10)},
           {eta: R(-5, 4), etp: R(-2, 9), r: R(17, 11)},
           {eta: R(-1, 3), etp: R(-1, 2), r: R(1, 10)}]       # last one timelike (y < 0)
    caches = [make_cache(p) for p in pts]
    print('points: y0 =', [c['y0'] for c in caches], '(last one timelike)')
    cases = [(1 + yv + yv**2/3, 2 - yv, R(1, 3), R(-5, 7)),
             (sp.Integer(1), sp.Integer(1), R(2, 5), R(3, 4)),
             (yv**3 - yv/2, 1 + 3*yv**2, R(-7, 6), R(1, 9))]
    allok = True
    for PF, PA, c1, c2 in cases:
        der, printed, kern, closed, k = build(PF, PA, c1, c2)
        print('\nF = (%s) exp(%s y),  A = (%s) exp(%s y)' % (PF, c1, PA, c2))
        L = [lhs(PF, PA, c2, c) for c in caches]
        variants = [('derived table', der, True),
                    ('printed as printed', printed(False, False), False),
                    ('printed, primes restored only', printed(True, False), False),
                    ('printed, beta1<->beta2 only', printed(False, True), False),
                    ('printed, both corrections', printed(True, True), True),
                    ('both corrections, eps1 read 1/2(D-2)^2 D', printed(True, True, True), False)]
        for name, T, expect0 in variants:
            res = [sp.expand(opsum(T, k, c) - Lc) for c, Lc in zip(caches, L)]
            zero = all(x == 0 for x in res)
            ok = zero == expect0
            allok &= ok
            extra = '' if zero else '   [point 1 residual = %s]' % sp.factor(res[0]) if 'eps1' in name else ''
            print('  %-42s residual == 0 (all D): %-5s expected %-5s %s%s'
                  % (name, zero, expect0, 'OK' if ok else 'MISMATCH', extra))
        for label, var in (('primes only', printed(True, False)), ('swap only', printed(False, True))):
            ok = all(sp.expand(opsum(var, k, c) - Lc - opsum(closed[label], k, c)) == 0
                     for c, Lc in zip(caches, L))
            allok &= ok
            print('  %-49s : %s' % ('residual(%s) == stated closed form' % label, ok))
        ok = all(opsum(kern, k, c) == 0 for c in caches)
        allok &= ok
        print('  %-49s : %s' % ('kernel element K[f] sums to zero', ok))
        pc = printed(True, True)
        diff = {X: sp.expand(pc[X] - der[X] - kern.get(X, 0)) for X in der}
        ok = all(v == 0 for v in diff.values())
        allok &= ok
        rows = [X for X in der if sp.expand(pc[X] - der[X]) != 0]
        print('  %-49s : %s  (rows that differ: %s)' % ('printed(corrected) - derived == K[f], row by row', ok, rows))
    print('\nALL AS EXPECTED:', allok)
