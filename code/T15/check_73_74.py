"""check_73_74.py -- (B.73), (B.74) and the F-basis forms of X and Y (T15).

Purpose
    (i)  Verify (B.73) = KW07 (I.86) and (B.74) = KW07 (I.88) for a generic f(y):
            (a' d_0 + a d'_0) f(y) = -(D-1) H a a' f + Lap I[f] / (2H)
            (a d_0 + a' d'_0) f(y) =  H (a+a')^2 y f' + (D-1) H a a' f - Lap I[f] / (2H)
         with I[f] = int^y dy' f (y-integration, (B.84)).
    (ii) Verify the F-basis forms used in the notes, for G = (aa')^(D/2-1) F(y) with
         F = c y^(1-D/2) (i.e. G is the flat propagator):
            X = H (a' d_0 + a d'_0) Lap G = (aa')^(D/2-1) [ -H^2 aa' Lap F + (1/2) Lap^2 I[F] ]
            Y = H (a d_0 + a' d'_0) Lap G = -X
         and that G is a function of Delta x only.
    (iii) Negative control: (B.74) with -Lap I[f]/(2H) replaced by +Lap I[f]/(2H) fails.

Method
    sympy, exact, explicit conformal coordinates with n = D-1 spatial dimensions,
    n = 2, 3, 4, 5.  f is an undefined function of y (I[f] is represented by an undefined
    function J with J' = f, so the check does not depend on integration constants).

Expected result
    all True except the control (False).

Runtime  ~3 s.
"""
import sympy as sp

H = sp.Symbol('H', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)


def run(n):
    D = n + 1
    xs = sp.symbols(f'x1:{n + 1}', real=True)
    a, ap = -1 / (H * eta), -1 / (H * etap)
    r2 = sum(xi**2 for xi in xs)                      # x' = 0 (translation invariance)
    y = a * ap * H**2 * (r2 - (eta - etap)**2)
    Y_ = sp.Symbol('Y_')
    J = sp.Function('J')                               # J = I[f]
    Jy = J(y)
    fy = sp.diff(J(Y_), Y_).subs(Y_, y)                # f(y) = J'(y)
    fpy = sp.diff(J(Y_), Y_, 2).subs(Y_, y)            # f'(y)
    d0 = lambda g: sp.diff(g, eta)
    d0p = lambda g: sp.diff(g, etap)
    lap = lambda g: sum(sp.diff(g, xi, 2) for xi in xs)
    lhs73 = ap * d0(fy) + a * d0p(fy)
    rhs73 = -(D - 1) * H * a * ap * fy + lap(Jy) / (2 * H)
    lhs74 = a * d0(fy) + ap * d0p(fy)
    rhs74 = H * (a + ap)**2 * y * fpy + (D - 1) * H * a * ap * fy - lap(Jy) / (2 * H)
    ctrl74 = H * (a + ap)**2 * y * fpy + (D - 1) * H * a * ap * fy + lap(Jy) / (2 * H)
    ok73 = sp.simplify(sp.expand(lhs73 - rhs73)) == 0
    ok74 = sp.simplify(sp.expand(lhs74 - rhs74)) == 0
    okc = sp.simplify(sp.expand(lhs74 - ctrl74)) == 0
    # (ii) explicit F
    c = sp.Symbol('c', positive=True)
    p = 1 - sp.Rational(D, 2)
    F = c * y**p
    IF = c * sp.log(y) if p + 1 == 0 else c * y**(p + 1) / (p + 1)   # D = 4: I[c/y] = c ln y
    G = (a * ap)**(sp.Rational(D, 2) - 1) * F
    flat = sp.simplify(G - c * (H**2)**p * (r2 - (eta - etap)**2)**p) == 0
    X = H * (ap * d0(lap(G)) + a * d0p(lap(G)))
    Yv = H * (a * d0(lap(G)) + ap * d0p(lap(G)))
    Xf = (a * ap)**(sp.Rational(D, 2) - 1) * (-H**2 * a * ap * lap(F) + lap(lap(IF)) / 2)
    pt = {eta: sp.Rational(-7, 5), etap: sp.Rational(-9, 10)}
    pt.update({xi: sp.Rational(k + 2, 3) for k, xi in enumerate(xs)})
    pt[H] = sp.Rational(3, 4)
    pt[c] = sp.Rational(5, 7)
    num = lambda e: sp.N(e.subs(pt), 40)
    okX = abs(num(X - Xf)) < 1e-30 * (1 + abs(num(X)))
    okY = abs(num(X + Yv)) < 1e-30 * (1 + abs(num(X)))
    print(f'== D = {D} ==')
    print(f'  (73) generic f                      : {ok73}')
    print(f'  (74) generic f                      : {ok74}')
    print(f'  control: (74) with +Lap I/(2H)       : {okc}   (must be False)')
    print(f'  G = (aa\')^(D/2-1) F is flat         : {flat}')
    print(f'  X = (aa\')^n[-H^2aa\' Lap F + Lap^2 I[F]/2] (40-digit point): {okX}   X = {sp.N(num(X), 15)}')
    print(f'  Y = -X                               : {okY}')


if __name__ == '__main__':
    for n in (2, 3, 4, 5):
        run(n)
