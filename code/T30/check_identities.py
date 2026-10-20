"""check_identities.py -- T30: identities (45)-(48) of Paper C by direct differentiation.

Purpose
    Verify, from the printed d'Alembertian (12) and length function (13) only:
      (a) Box f(y) = H^2 [ (4y - y^2) f'' + D (2 - y) f' ] for the conformal-coordinate de Sitter Box
          in D = 3, 4, 5 (D-1 explicit spatial coordinates, Box = a^-2[-d0^2 - (D-2) a H d0 + Lap]);
          the printed (12) is the D = 4 case (friction coefficient 2);
      (b) (45)  4/y = Box/H^2 ln(y/4) + 3                                  (D = 4, explicit H)
          (46)  (4/y) ln(y/4) = Box/H^2 [ln^2(y/4)/2 - ln(y/4)] + 3 ln(y/4) - 2
          checked in explicit coordinates (eta, x1, x2, x3) with y from (13) at delta = 0;
      (c) (47)  Box/H^2 [F(a) e^{i k.x}] = -[a^2 F'' + 4 a F' + k^2/(a^2 H^2) F] e^{i k.x},  a = -1/(H eta);
          (48)  Lap e^{i k.x} = -k^2 e^{i k.x};
      (d) properties of Dop = Box/H^2 at k = 0 used in Steps 6-7:  Dop a^n = -n(n+3) a^n,
          Dop ln a = -3,  Dop (ln a/a) = (2 ln a - 1)/a,  Dop ln^2 a = -2 - 6 ln a.
Method
    sympy differentiation and simplification; nothing from Tables IV-VII is used.
Expected result
    every residual printed is 0.
Runtime: ~10 s.
"""
import sympy as sp

H, k = sp.symbols('H k', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)
xs = sp.symbols('x1:6', real=True)
xps = sp.symbols('xp1:6', real=True)


def box_conformal(f, D, coords):
    """a^-2 [ -d0^2 - (D-2) a H d0 + Lap ] f,  a = -1/(H eta)   (Paper C (12) for D = 4)."""
    a = -1/(H*eta)
    lap = sum(sp.diff(f, c, 2) for c in coords)
    return (-sp.diff(f, eta, 2) - (D - 2)*a*H*sp.diff(f, eta) + lap)/a**2


def y_of(D):
    coords = xs[:D - 1]
    a, ap = -1/(H*eta), -1/(H*etap)
    r2 = sum((xs[i] - xps[i])**2 for i in range(D - 1))
    return a*ap*H**2*(r2 - (eta - etap)**2), coords


def check_a():
    Y = sp.Symbol('Y')
    out = []
    for D in (3, 4, 5):
        y, coords = y_of(D)
        # test functions f = exp(c y): the residual is a polynomial in c, so all f'' and f' terms are tested
        c = sp.Symbol('c')
        test = sp.exp(c*Y)
        l = box_conformal(test.subs(Y, y), D, coords)
        r = H**2*((4*y - y**2)*c**2 + D*(2 - y)*c)*test.subs(Y, y)
        out.append((D, sp.simplify((l - r)/test.subs(Y, y))))
    return out


def check_b():
    y, coords = y_of(4)
    L = sp.log(y/4)
    r45 = sp.simplify(box_conformal(L, 4, coords)/H**2 + 3 - 4/y)
    r46 = sp.simplify(box_conformal(L**2/2 - L, 4, coords)/H**2 + 3*L - 2 - 4*L/y)
    # general D: what the constants become (D-dim Box acting on ln(y/4))
    Yv, Dv = sp.symbols('y D', positive=True)
    f = sp.log(Yv/4)
    boxf = (4*Yv - Yv**2)*sp.diff(f, Yv, 2) + Dv*(2 - Yv)*sp.diff(f, Yv)
    return r45, r46, sp.simplify(sp.expand(boxf))


def check_c():
    a = -1/(H*eta)
    A = sp.Symbol('A', positive=True)
    F = sp.Function('F')
    k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)
    phase = sp.exp(sp.I*(k1*xs[0] + k2*xs[1] + k3*xs[2]))
    lhs = box_conformal(F(a)*phase, 4, xs[:3])/H**2/phase
    ksq = k1**2 + k2**2 + k3**2
    rhs = -(A**2*sp.diff(F(A), A, 2) + 4*A*sp.diff(F(A), A) + ksq/(A**2*H**2)*F(A)).subs(A, a)
    r47 = sp.simplify(sp.expand(lhs - rhs))
    lap = sum(sp.diff(phase, c, 2) for c in xs[:3])/phase
    r48 = sp.simplify(lap + ksq)
    return r47, r48


def check_d():
    a, n = sp.symbols('a n', positive=True)
    Dop = lambda f: sp.expand(-(a**2*sp.diff(f, a, 2) + 4*a*sp.diff(f, a)))
    return {'Dop a^n + n(n+3) a^n': sp.simplify(Dop(a**n) + n*(n + 3)*a**n),
            'Dop ln a + 3': sp.simplify(Dop(sp.log(a)) + 3),
            'Dop(ln a/a) - (2 ln a - 1)/a': sp.simplify(Dop(sp.log(a)/a) - (2*sp.log(a) - 1)/a),
            'Dop ln^2 a - (-2 - 6 ln a)': sp.simplify(Dop(sp.log(a)**2) + 2 + 6*sp.log(a))}


if __name__ == '__main__':
    print('(a) Box f(y) - H^2[(4y-y^2) f\'\' + D(2-y) f\'] for f = exp(c y):')
    for D, r in check_a():
        print(f'    D = {D}: residual = {r}')
    r45, r46, boxgen = check_b()
    print('(b) (45) residual in explicit coordinates:', r45)
    print('    (46) residual in explicit coordinates:', r46)
    print('    general D: Box ln(y/4)/H^2 =', boxgen, ' (D = 4: 4/y - 3)')
    r47, r48 = check_c()
    print('(c) (47) residual (incl. k^2 term):', r47)
    print('    (48) residual:', r48)
    print('(d) Dop properties:')
    for kk, v in check_d().items():
        print(f'    {kk} = {v}')
