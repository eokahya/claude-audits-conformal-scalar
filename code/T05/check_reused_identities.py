"""check_reused_identities.py -- spot checks of the reused KW07 identities and of (78) in Cartesian form.

Purpose
    Paper A quotes, from KW07, (68) [= KW07 (I.68)], (69) [= (I.70)],
    (70)-(73) [= (I.75)-(I.78)] and (79) [= (I.74)].  These were verified in
    the prior audit (claude-audits-quantum-gravity, ch05, Task 11).  Here they
    are spot-checked pointwise in explicit conformal coordinates, and (78) is
    tested with an explicit Cartesian nabla^4 (independent of the radial
    formula used in check_75_78_symbolicD.py), plus the derivative table (76).

Method
    y = a a' H^2 (|dx|^2 - deta^2), a = -1/(H eta); f = y^p, A = y^q (generic
    rational powers), I[y^s] = y^(s+1)/(s+1).  Direct sympy differentiation of
    composite functions, evaluation with mpmath at 30+ digits at three random
    spacelike points, D = 4 and 5; all index choices for (69), (71)-(73).

Expected result
    all relative residuals < 1e-30.

Runtime
    under a minute.
"""
import itertools, random
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
P = sp.Rational(-5813, 10000); Q = sp.Rational(-9127, 10000); Hs = sp.Rational(7, 5)


def Ipow(expr, n, Y):
    expr = sp.expand(expr)
    cf, s = expr.as_coeff_exponent(Y)
    for k in range(1, n + 1): cf /= (s + k)
    return cf * Y**(s + n)


def points(D, rnd, n=3):
    pts = []
    while len(pts) < n:
        eta, etap = -rnd.uniform(0.5, 2), -rnd.uniform(0.5, 2)
        xs = [rnd.uniform(-1, 1) for _ in range(D - 1)]; xps = [rnd.uniform(-1, 1) for _ in range(D - 1)]
        r2 = sum((u - v)**2 for u, v in zip(xs, xps))
        if r2 > 1.5 * (eta - etap)**2 and r2 > 0.1:
            pts.append([mp.mpf(str(round(v, 6))) for v in [eta] + xs + [etap] + xps])
    return pts


def run(D):
    X = sp.symbols('x0:%d' % D); Xp = sp.symbols('xp0:%d' % D)
    a = -1 / (Hs * X[0]); ap = -1 / (Hs * Xp[0])
    r2 = sum((X[i] - Xp[i])**2 for i in range(1, D))
    y = a * ap * Hs**2 * (r2 - (X[0] - Xp[0])**2)
    Y = sp.Symbol('Y', positive=True)
    f = Y**P; A = Y**Q
    fA2 = sp.expand(f * sp.diff(A, Y, 2)); fpA1 = sp.expand(sp.diff(f, Y) * sp.diff(A, Y))
    I2fA2 = Ipow(fA2, 2, Y).subs(Y, y)
    J1, J2, J3 = [Ipow(fpA1, n, Y).subs(Y, y) for n in (1, 2, 3)]
    syms = list(X) + list(Xp)
    pts = points(D, random.Random(7 + D))
    worst = {}
    def test(name, lhs, rhs):
        fn = sp.lambdify(syms, [lhs, rhs], 'mpmath')
        for pt in pts:
            l, r = fn(*pt)
            res = abs(l - r) / max(abs(l), abs(r), mp.mpf(10)**-30)
            worst[name] = max(worst.get(name, 0), res)
    fy = f.subs(Y, y); Ay = A.subs(Y, y)
    # (69), all index pairs
    for rr, ss in itertools.product(range(D), repeat=2):
        lhs = fy * sp.diff(Ay, X[rr], Xp[ss])
        test('(69) all rho,sigma', lhs, sp.diff(I2fA2, X[rr], Xp[ss]) + sp.diff(y, X[rr], Xp[ss]) * J1)
    gdg = lambda g: sum(sp.diff(g, X[i], Xp[i]) for i in range(1, D))   # grad.grad'
    # (70)
    test('(70)', fy * sp.diff(Ay, X[0], Xp[0]),
         sp.diff(I2fA2, X[0], Xp[0]) - gdg(J3) / 2 + Hs**2 * a * ap * ((2 - y) * J1 - (D - 1) * J2))
    for j in range(1, D):
        test('(71)', fy * sp.diff(Ay, X[0], Xp[j]), sp.diff(I2fA2, X[0], Xp[j]) + Hs * a * sp.diff(J2, Xp[j]))
        test('(72)', fy * sp.diff(Ay, X[j], Xp[0]), sp.diff(I2fA2, X[j], Xp[0]) + Hs * ap * sp.diff(J2, X[j]))
        for i in range(1, D):
            test('(73)', fy * sp.diff(Ay, X[i], Xp[j]),
                 sp.diff(I2fA2, X[i], Xp[j]) - 2 * Hs**2 * a * ap * (1 if i == j else 0) * J1)
    # (79) with f -> y^P
    test('(79)', a * ap * Hs**2 * r2 * fy,
         -sp.Rational(D - 1, 2) * Ipow(f, 1, Y).subs(Y, y) - gdg(Ipow(f, 2, Y).subs(Y, y)) / (4 * a * ap * Hs**2))
    # (76) derivative table
    c2 = 2 * Hs**2 * a * ap
    for i in range(1, D):
        test('(76) dy/dx^i', sp.diff(y, X[i]), c2 * (X[i] - Xp[i]))
        test("(76) dy/dx'^j", sp.diff(y, Xp[i]), -c2 * (X[i] - Xp[i]))
        for j in range(1, D):
            d = 1 if i == j else 0
            test('(76) d2y/dx^i dx^j', sp.diff(y, X[i], X[j]) + c2, c2 * d + c2)
            test("(76) d2y/dx^i dx'^j", sp.diff(y, X[i], Xp[j]) + c2, -c2 * d + c2)
            for k in range(1, D):
                test('(76) third derivatives vanish', sp.diff(y, X[i], X[j], Xp[k]) + 1, sp.Integer(1))
    test('(76) traces', sum(sp.diff(y, X[i], X[i]) for i in range(1, D)), c2 * (D - 1))
    # (78) in Cartesian form, F = y^P, A = y^Q
    F = f; FpA2 = sp.expand(sp.diff(F, Y) * sp.diff(A, Y, 2)); FpA3 = sp.expand(sp.diff(F, Y) * sp.diff(A, Y, 3))
    FA4 = sp.expand(F * sp.diff(A, Y, 4))
    lap = lambda g: sum(sp.diff(g, X[i], 2) for i in range(1, D))
    lhs = fy * lap(lap(Ay))
    I4 = Ipow(FA4, 4, Y).subs(Y, y)
    g1 = (Ipow(FpA2, 1, Y) - Ipow(FpA3, 2, Y)).subs(Y, y)
    rhs = lap(lap(I4)) + 4 * (D**2 - 1) * Hs**4 * (a * ap)**2 * g1 + 4 * (D + 1) * Hs**2 * a * ap * lap(Ipow(FpA3, 3, Y).subs(Y, y))
    test('(78) Cartesian', lhs, rhs)
    rhs8 = lap(lap(I4)) + 8 * (D**2 - 1) * Hs**4 * (a * ap)**2 * (Ipow(FpA2, 1, Y) + Ipow(FpA3, 2, Y)).subs(Y, y) \
        + 16 * (D + 1) * (Hs**2 * a * ap)**3 * r2 * Ipow(FpA3, 1, Y).subs(Y, y)
    test('(77) last line as printed [expected to FAIL]', lhs, rhs8)
    rhs4 = rhs8 - 4 * (D**2 - 1) * Hs**4 * (a * ap)**2 * (Ipow(FpA2, 1, Y) + Ipow(FpA3, 2, Y)).subs(Y, y)
    test('(77) with 4(D^2-1)', lhs, rhs4)
    return worst


if __name__ == '__main__':
    ok = True
    for D in (4, 5):
        w = run(D)
        for k, v in w.items():
            print('D=%d  %-46s max rel. residual = %s' % (D, k, mp.nstr(v, 5)))
            if 'FAIL' in k:
                ok &= v > 1e-6
            else:
                ok &= v < 1e-30
    print('PASS' if ok else 'FAILURE')
    assert ok
