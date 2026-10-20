"""check_74_pointwise.py -- pointwise test of the four-derivative identity (A.74).

Purpose
    Test Paper A, Eq. (74), for every index choice (rho, sigma, alpha, beta)
    in explicit conformal coordinates, D = 4 and D = 5, with generic powers
    F = y^p, A = y^q, at three random spacelike points, 40 working digits
    (mp.dps = 40; the pass threshold is a relative residual of 1e-30).

Equation checked
    F d_rho d_sigma d'_alpha d'_beta A
      = d^4 I^4[F A''''] + y_{rho sigma alpha' beta'} {I[F'A'] + I^2[F'A''] + I^3[F'A''']}
        + T2 {I[F'A''] + I^2[F'A''']} + T3 I[F'A''']
    with T2, T3 the printed brackets of (74), symmetrization of weight 1/2.
    Also tested: perturbed variants in which one of the four structures is
    multiplied by 1.1 (sanity: the test must be able to fail).

Method
    y = a a' H^2 (|dx|^2 - deta^2), a = -1/(H eta) (Paper A (33) without i*delta,
    spacelike points only).  LHS: sympy differentiates the composite A(y(x,x'))
    directly.  RHS: sympy differentiates the composite I^4[FA''''](y(x,x'))
    directly; the y-derivative products are built from separately computed
    partial derivatives of y.  I^n acts on powers as I[y^s] = y^(s+1)/(s+1)
    (no integration constants), the convention under which integration by parts
    I[f g'] = f g - I[f' g] holds exactly.  Evaluation with mpmath, mp.dps = 40.

Expected result
    max relative residual < 1e-30 for all D^4 index choices; the deliberately
    perturbed identity gives O(1) residuals.

Runtime
    about 80 s.
"""
import itertools, random
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
P = sp.Rational(-7319, 10000)   # generic power of F
Q = sp.Rational(-12671, 10000)  # generic power of A
Hs = sp.Rational(13, 10)


def In(s, n):
    """coefficient c with I^n[y^s] = c y^(s+n) (power-law antiderivative)."""
    c = sp.Integer(1)
    for k in range(1, n + 1):
        c /= (s + k)
    return c


def run(D, npts=3, seed=1):
    X = sp.symbols('x0:%d' % D)    # x^0 = eta
    Xp = sp.symbols('xp0:%d' % D)
    a = -1 / (Hs * X[0]); ap = -1 / (Hs * Xp[0])
    y = a * ap * Hs**2 * (sum((X[i] - Xp[i])**2 for i in range(1, D)) - (X[0] - Xp[0])**2)
    Y = sp.Symbol('Y', positive=True)
    # functions of Y (powers):  F = Y^P, A = Y^Q
    F = Y**P; A = Y**Q
    def dA(n):  # n-th derivative of A as monomial
        return sp.diff(A, Y, n)
    Fp = sp.diff(F, Y)
    # I^k[F' A^(m)] : F'A^(m) = c Y^s
    def Iop(expr, n):
        expr = sp.expand(expr)
        c, s = expr.as_coeff_exponent(Y)
        return c * In(s, n) * Y**(s + n)
    J11 = Iop(Fp * dA(1), 1); J22 = Iop(Fp * dA(2), 2); J33 = Iop(Fp * dA(3), 3)
    J12 = Iop(Fp * dA(2), 1); J23 = Iop(Fp * dA(3), 2); J13 = Iop(Fp * dA(3), 1)
    I4 = Iop(F * dA(4), 4)
    Acomp = A.subs(Y, y); I4comp = I4.subs(Y, y)
    # derivatives of y
    ycache = {}
    def yd(un, pr):
        key = (tuple(sorted(un)), tuple(sorted(pr)))
        if key not in ycache:
            e = y
            for i in un: e = sp.diff(e, X[i])
            for j in pr: e = sp.diff(e, Xp[j])
            ycache[key] = e
        return ycache[key]
    rnd = random.Random(seed)
    pts = []
    while len(pts) < npts:
        eta = -rnd.uniform(0.5, 2.0); etap = -rnd.uniform(0.5, 2.0)
        xs = [rnd.uniform(-1, 1) for _ in range(D - 1)]
        xps = [rnd.uniform(-1, 1) for _ in range(D - 1)]
        r2 = sum((u - v)**2 for u, v in zip(xs, xps))
        if r2 > 1.5 * (eta - etap)**2 and r2 > 0.1:
            pts.append([sp.Rational(str(round(eta, 6)))] + [sp.Rational(str(round(u, 6))) for u in xs]
                       + [sp.Rational(str(round(etap, 6)))] + [sp.Rational(str(round(u, 6))) for u in xps])
    allsyms = list(X) + list(Xp)
    worst = mp.mpf(0); worst_pert = mp.mpf('inf')
    ncomb = 0
    for (r, s, al, be) in itertools.product(range(D), repeat=4):
        lhs_e = F.subs(Y, y) * sp.diff(Acomp, X[r], X[s], Xp[al], Xp[be])
        ext_e = sp.diff(I4comp, X[r], X[s], Xp[al], Xp[be])
        y_r, y_s = yd([r], []), yd([s], [])
        y_a, y_b = yd([], [al]), yd([], [be])
        y4 = yd([r, s], [al, be])
        T2 = (yd([r], []) * yd([s], [al, be]) + yd([s], []) * yd([r], [al, be])
              + yd([], [al]) * yd([r, s], [be]) + yd([], [be]) * yd([r, s], [al])
              + yd([r, s], []) * yd([], [al, be])
              + yd([r], [al]) * yd([s], [be]) + yd([r], [be]) * yd([s], [al]))
        T3 = (y_r * yd([s], [al]) * y_b + y_r * yd([s], [be]) * y_a
              + y_s * yd([r], [al]) * y_b + y_s * yd([r], [be]) * y_a
              + y_r * y_s * yd([], [al, be]) + y_a * y_b * yd([r, s], []))
        terms = [lhs_e, ext_e, y4 * (J11 + J22 + J33).subs(Y, y), T2 * (J12 + J23).subs(Y, y),
                 T3 * J13.subs(Y, y)]
        f = sp.lambdify(allsyms, terms, 'mpmath')
        ncomb += 1
        for pt in pts:
            vals = f(*[mp.mpf(sp.Rational(v).p) / sp.Rational(v).q for v in pt])
            lhs, ext, t4, t2, t3 = vals
            rhs = ext + t4 + t2 + t3
            scale = max(abs(lhs), abs(ext), abs(t4), abs(t2), abs(t3), mp.mpf(10)**-30)
            res = abs(lhs - rhs) / scale
            worst = max(worst, res)
            # perturbed identities: scale one structure at a time by 1.1
            for t in (ext, t4, t2, t3):
                if abs(t) / scale > 1e-12:
                    pert = abs(lhs - (rhs + t * mp.mpf('0.1'))) / scale
                    worst_pert = min(worst_pert, pert)
    return ncomb, worst, worst_pert


if __name__ == '__main__':
    for D in (4, 5):
        n, w, wp = run(D)
        print('D=%d: %d index choices x 3 points; max rel. residual of (74) = %s' % (D, n, mp.nstr(w, 5)))
        print('      perturbed variants (one structure x1.1): min rel. residual over nonvanishing structures = %s' % mp.nstr(wp, 5))
        assert w < mp.mpf(10)**-30
    print('PASS: (A.74) holds pointwise for all index choices at D=4,5 (power-law I convention).')
