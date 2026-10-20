"""check_generic_identity.py -- exact operator identities behind the T15 decomposition.

Purpose
    Verify, for an ARBITRARY smooth function G(eta - eta', x - x') (so with no use of the
    propagator equation), the decompositions used in the notes for the four logarithm
    structures of Paper B (B.62), terms 1-4 with i Delta_A -> k ln(aa'):
        V1 = d_i d'_i [L d_i d'_i G]          = L Lap^2 G
        W  = d_0 d'_0 [L d_0 d'_0 G]          = d_0 d'_0[L S] - L Lap S + L Lap^2 G - H (a' d_0 + a d'_0) Lap G
        V3 = d_i d'_0 [L d_i d'_0 G]          = -L Lap S + L Lap^2 G + H a' d'_0 Lap G
        V4 = d_0 d'_i [L d_0 d'_i G]          = -L Lap S + L Lap^2 G + H a  d_0  Lap G
    where L = ln(a a'), a = -1/(H eta), and S = d^2 G = (-d_0^2 + Lap) G (flat d'Alembertian).
    Also  H (a' d_0 + a d'_0) Lap G + H (a d_0 + a' d'_0) Lap G = 0.
    For the propagator, S = i delta^D (flat propagator equation); the identities hold for every
    smooth G, hence (by density / continuity of derivatives) for distributions, which is
    what licenses replacing S by i delta^D.

Method
    sympy, exact.  G is an undefined function g(eta - eta', x1 - x1', ..., x_n - x_n'); repeated
    indices i are summed over n spatial directions.  Checked for n = 2 and n = 3 (D = 3, 4),
    which shows that no D-dependent coefficient enters.

Expected result
    every line prints True, except the two 'control' lines, which must print False.

Runtime  ~2 s.
"""
import sympy as sp

H = sp.Symbol('H', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)


def run(n):
    xs = sp.symbols(f'x1:{n + 1}', real=True)
    xps = sp.symbols(f'xp1:{n + 1}', real=True)
    g = sp.Function('g')
    G = g(eta - etap, *[xi - xpi for xi, xpi in zip(xs, xps)])
    a, ap = -1 / (H * eta), -1 / (H * etap)
    L = sp.log(a) + sp.log(ap)
    d0 = lambda f: sp.diff(f, eta)
    d0p = lambda f: sp.diff(f, etap)
    lap = lambda f: sum(sp.diff(f, xi, 2) for xi in xs)
    S = -d0(d0(G)) + lap(G)

    V1 = sum(sp.diff(L * sum(sp.diff(G, xs[j], xps[j]) for j in range(n)), xs[i], xps[i]) for i in range(n))
    W = d0(d0p(L * d0(d0p(G))))
    V3 = sum(sp.diff(L * sp.diff(G, xs[i], etap), xs[i], etap) for i in range(n))
    V4 = sum(sp.diff(L * sp.diff(G, eta, xps[i]), eta, xps[i]) for i in range(n))

    X = H * (ap * d0(lap(G)) + a * d0p(lap(G)))
    Y = H * (a * d0(lap(G)) + ap * d0p(lap(G)))
    checks = {
        'V1 = L Lap^2 G': V1 - L * lap(lap(G)),
        'W  = d0d0\'[L S] - L Lap S + L Lap^2 G - X': W - (d0(d0p(L * S)) - L * lap(S) + L * lap(lap(G)) - X),
        'V3 = -L Lap S + L Lap^2 G + H a\' d0\' Lap G': V3 - (-L * lap(S) + L * lap(lap(G)) + H * ap * d0p(lap(G))),
        'V4 = -L Lap S + L Lap^2 G + H a d0 Lap G': V4 - (-L * lap(S) + L * lap(lap(G)) + H * a * d0(lap(G))),
        'X + Y = 0': X + Y,
        'control (must be False): W with +X': W - (d0(d0p(L * S)) - L * lap(S) + L * lap(lap(G)) + X),
        'control (must be False): V3 without H a\' d0\' Lap G': V3 - (-L * lap(S) + L * lap(lap(G))),
        'd0 d0\' L = 0, d0 L = H a, d0\' L = H a\'': sp.Matrix([d0(d0p(L)), d0(L) - H * a, d0p(L) - H * ap]),
    }
    print(f'== n = {n} spatial dimensions (D = {n + 1}) ==')
    for name, expr in checks.items():
        ok = sp.simplify(sp.expand(expr)) == 0 if not isinstance(expr, sp.Matrix) else \
            all(sp.simplify(e) == 0 for e in expr)
        print(f'  {name:48s}: {ok}')


if __name__ == '__main__':
    for n in (2, 3):
        run(n)
