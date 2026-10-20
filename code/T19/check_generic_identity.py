"""check_generic_identity.py -- exact operator identities behind the T19 derivation.

Purpose
    Verify, for an ARBITRARY smooth function G(eta - eta', x - x') (no propagator equation
    used), that the ln(aa') parts of the twelve terms of Paper B (B.104) -- obtained by
    replacing i Delta_A -> L = ln(aa') (k = 1), i Delta_C -> 0 (no logarithm, (B.59)),
    i Delta_B -> 0 (no logarithm) and i Delta_cf -> G -- are
        terms 1, 3, 4, 7-12 : 0
        term 2  : -C1 H^2 (a^2 + a'^2) Lap G
        term 5  :  C4 H^2 a'^2 d_0^2 G
        term 6  :  C4 H^2 a^2 d'_0^2 G
    and that their sum equals
        H^2 { (C4 - C1)(a^2 + a'^2) Lap G - C4 (a'^2 S + a^2 S') },
    with S = d^2 G = (-d_0^2 + Lap) G and S' = (-d'_0^2 + Lap') G.  For G a function of
    x - x', S' = S.  For the propagator S = i delta^D (flat propagator equation), which turns
    the last term into the local part -i C4 H^2 (a^2 + a'^2) delta^D = -2 i C4 H^2 a^2 delta^D.
    Since the identity holds for every smooth G it holds for distributions (derivatives are
    continuous on distributions), which licenses S -> i delta^D.

Method
    sympy, exact.  G = g(eta - eta', x1 - x1', ..., xn - xn') with g undefined; C1, C2, C3, C4
    are kept as symbols; n = 2 and n = 3 spatial dimensions.  Two negative controls.

Expected result
    every line prints True, except the control lines, which must print False.

Runtime  ~3 s.
"""
import sympy as sp

H = sp.Symbol('H', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)
C1, C2, C3, C4 = sp.symbols('C1 C2 C3 C4')


def run(n):
    xs = sp.symbols(f'x1:{n + 1}', real=True)
    xps = sp.symbols(f'xp1:{n + 1}', real=True)
    g = sp.Function('g')
    G = g(eta - etap, *[xi - xpi for xi, xpi in zip(xs, xps)])
    a, ap = -1 / (H * eta), -1 / (H * etap)
    L = sp.log(a) + sp.log(ap)       # ln(aa'): the only logarithmic piece (i Delta_A -> k L, k = 1)
    A, B, C = L, sp.Integer(0), sp.Integer(0)
    d0 = lambda f: sp.diff(f, eta)
    d0p = lambda f: sp.diff(f, etap)
    di = lambda f, i: sp.diff(f, xs[i])
    dpi = lambda f, i: sp.diff(f, xps[i])
    lap = lambda f: sum(sp.diff(f, xi, 2) for xi in xs)
    lapp = lambda f: sum(sp.diff(f, xi, 2) for xi in xps)
    R = range(n)
    # the twelve terms of (104) (curly bracket, without kappa~^2)
    t = {}
    t[1] = C1 * sum(di(di(G, i) * (lap(A) + lapp(A)), i) for i in R)
    t[2] = -C1 * sum(di(di(G, i) * (d0(d0(A)) + d0p(d0p(A))), i) for i in R)
    t[3] = d0(d0(G) * lapp(-C2 * A + C3 * C))
    t[4] = d0p(d0p(G) * lap(-C2 * A + C3 * C))
    t[5] = C4 * d0(d0(G) * d0p(d0p(A - C)))
    t[6] = C4 * d0p(d0p(G) * d0(d0(A - C)))
    t[7] = C1 * sum(d0(di(G, i) * dpi(d0p(B), i)) for i in R) + C1 * sum(d0p(dpi(G, i) * di(d0(B), i)) for i in R)
    t[8] = C1 * sum(di(d0(G) * dpi(d0p(B), i), i) for i in R) + C1 * sum(dpi(d0p(G) * di(d0(B), i), i) for i in R)
    t[9] = -C1 * sum(di(sp.diff(G, xs[j]) * sp.diff(A, xps[i], xps[j]), i) for i in R for j in R) \
        - C1 * sum(dpi(sp.diff(G, xps[j]) * sp.diff(A, xs[i], xs[j]), i) for i in R for j in R)
    S = -d0(d0(G)) + lap(G)
    Sp = -d0p(d0p(G)) + lapp(G)
    checks = {
        'terms 1,3,4,7,8,9(=11,12) have no log part': sp.Matrix([t[k] for k in (1, 3, 4, 7, 8, 9)]),
        'term 2 = -C1 H^2 (a^2+a\'^2) Lap G': t[2] + C1 * H**2 * (a**2 + ap**2) * lap(G),
        'term 5 = C4 H^2 a\'^2 d0^2 G': t[5] - C4 * H**2 * ap**2 * d0(d0(G)),
        'term 6 = C4 H^2 a^2 d0\'^2 G': t[6] - C4 * H**2 * a**2 * d0p(d0p(G)),
        'sum = H^2{(C4-C1)(a^2+a\'^2)Lap G - C4(a\'^2 S + a^2 S\')}':
            t[2] + t[5] + t[6] - H**2 * ((C4 - C1) * (a**2 + ap**2) * lap(G) - C4 * (ap**2 * S + a**2 * Sp)),
        'S\' = S for G = g(x - x\')': S - Sp,
        'd0^2 L = H^2 a^2, d0\'^2 L = H^2 a\'^2, d0 d0\' L = 0':
            sp.Matrix([d0(d0(L)) - H**2 * a**2, d0p(d0p(L)) - H**2 * ap**2, d0(d0p(L))]),
        'control (must be False): term 5 with a^2 instead of a\'^2': t[5] - C4 * H**2 * a**2 * d0(d0(G)),
        'control (must be False): sum without the S terms':
            t[2] + t[5] + t[6] - H**2 * (C4 - C1) * (a**2 + ap**2) * lap(G),
    }
    print(f'== n = {n} spatial dimensions (D = {n + 1}) ==')
    for name, expr in checks.items():
        if isinstance(expr, sp.Matrix):
            ok = all(sp.simplify(e) == 0 for e in expr)
        else:
            ok = sp.simplify(sp.expand(expr)) == 0
        print(f'  {name:62s}: {ok}')


if __name__ == '__main__':
    for n in (2, 3):
        run(n)
