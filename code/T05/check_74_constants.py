"""check_74_constants.py -- integration constants in (A.74).

Purpose
    (74) contains I^4[FA''''] under four external derivatives and the bracket
    functions K1 = I[F'A']+I^2[F'A'']+I^3[F'A'''], K2 = I[F'A'']+I^2[F'A'''],
    K3 = I[F'A'''].  Shifting I^4[FA''''] by a cubic P3(y) does NOT drop out
    under d_rho d_sigma d'_alpha d'_beta (y is not linear in x).  This script
    shows numerically that (74) survives such a shift exactly when
    K3 -> K3 - P3''', K2 -> K2 - P3'', K1 -> K1 - P3' (the integration-by-parts
    consistent choice), and fails otherwise.

Method
    Same explicit-coordinate setting as check_74_pointwise.py (D = 4, F=y^p,
    A=y^q), 24 random index choices, two random spacelike points, mp.dps = 40.

Expected result
    compensated shift: residual < 1e-30; uncompensated shift: residual O(1e-3..1).

Runtime
    about 10-20 s.
"""
import itertools, random
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
P = sp.Rational(-7319, 10000); Q = sp.Rational(-12671, 10000); Hs = sp.Rational(13, 10)
D = 4
X = sp.symbols('x0:4'); Xp = sp.symbols('xp0:4')
a = -1 / (Hs * X[0]); ap = -1 / (Hs * Xp[0])
y = a * ap * Hs**2 * (sum((X[i] - Xp[i])**2 for i in range(1, D)) - (X[0] - Xp[0])**2)
Y = sp.Symbol('Y', positive=True)
F = Y**P; A = Y**Q


def Iop(expr, n):
    cf, s = sp.expand(expr).as_coeff_exponent(Y)
    for k in range(1, n + 1): cf /= (s + k)
    return cf * Y**(s + n)

Fp = sp.diff(F, Y); dA = lambda n: sp.diff(A, Y, n)
K1 = Iop(Fp * dA(1), 1) + Iop(Fp * dA(2), 2) + Iop(Fp * dA(3), 3)
K2 = Iop(Fp * dA(2), 1) + Iop(Fp * dA(3), 2)
K3 = Iop(Fp * dA(3), 1)
G4 = Iop(F * dA(4), 4)
P3 = sp.Rational(3, 7) - sp.Rational(5, 11) * Y + sp.Rational(2, 13) * Y**2 + sp.Rational(-4, 9) * Y**3


def yd(un, pr):
    e = y
    for i in un: e = sp.diff(e, X[i])
    for j in pr: e = sp.diff(e, Xp[j])
    return e

rnd = random.Random(3)
combos = [tuple(rnd.randrange(D) for _ in range(4)) for _ in range(24)]
pts = [[mp.mpf(v) for v in ('-0.8', '0.3', '-0.2', '0.5', '-1.1', '-0.6', '0.7', '-0.4')],
       [mp.mpf(v) for v in ('-1.7', '-0.5', '0.9', '0.1', '-1.3', '0.4', '-0.3', '0.8')]]
syms = list(X) + list(Xp)
wc, wu = mp.mpf(0), mp.mpf('inf')
for (r, s, al, be) in combos:
    lhs = F.subs(Y, y) * sp.diff(A.subs(Y, y), X[r], X[s], Xp[al], Xp[be])
    S4 = yd([r, s], [al, be])
    S2 = (yd([r], []) * yd([s], [al, be]) + yd([s], []) * yd([r], [al, be]) + yd([], [al]) * yd([r, s], [be])
          + yd([], [be]) * yd([r, s], [al]) + yd([r, s], []) * yd([], [al, be]) + yd([r], [al]) * yd([s], [be])
          + yd([r], [be]) * yd([s], [al]))
    S3 = (yd([r], []) * yd([s], [al]) * yd([], [be]) + yd([r], []) * yd([s], [be]) * yd([], [al])
          + yd([s], []) * yd([r], [al]) * yd([], [be]) + yd([s], []) * yd([r], [be]) * yd([], [al])
          + yd([r], []) * yd([s], []) * yd([], [al, be]) + yd([], [al]) * yd([], [be]) * yd([r, s], []))
    G = (G4 + P3).subs(Y, y)
    ext = sp.diff(G, X[r], X[s], Xp[al], Xp[be])
    comp = ext + S4 * (K1 - sp.diff(P3, Y)).subs(Y, y) + S2 * (K2 - sp.diff(P3, Y, 2)).subs(Y, y) \
        + S3 * (K3 - sp.diff(P3, Y, 3)).subs(Y, y)
    unc = ext + S4 * K1.subs(Y, y) + S2 * K2.subs(Y, y) + S3 * K3.subs(Y, y)
    fn = sp.lambdify(syms, [lhs, comp, unc], 'mpmath')
    for pt in pts:
        l, cmp_, u = fn(*pt)
        sc = max(abs(l), abs(cmp_), mp.mpf(1))
        wc = max(wc, abs(l - cmp_) / sc); wu = min(wu, abs(l - u) / sc)
print('compensated cubic shift:   max rel. residual = %s' % mp.nstr(wc, 5))
print('uncompensated cubic shift: min rel. residual = %s' % mp.nstr(wu, 5))
assert wc < 1e-30 and wu > 1e-8
print('PASS: constants in (74) cancel only with the integration-by-parts consistent choice.')
