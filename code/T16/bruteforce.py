"""bruteforce.py -- exact brute-force normal parts of the nine terms of B (62), general D (T16).

Purpose   Independent reference for every check of T16: the normal part of each term of (62), computed
          by naive differentiation (no extraction identities, no external operators), and written in
          the unique canonical form
                (aa')^{D/2-1} H^4 [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],
          p = a a', s = a^2 + a'^2 (the sum of a symmetric pair of terms is of this form; single
          terms 3, 4, 6, 7 also have antisymmetric pieces, which are returned separately).
Method    Exact symbolic chain rule with variables u = a, v = a', Y = y and H = 1 (H only rescales):
              d_0  = u^2 d_u + (uY - 2u + 2v) d_Y ,   d'_0 = v^2 d_v + (vY - 2v + 2u) d_Y ,
              d_i S = Dx_i 2uv S_Y ,  d'_i = -d_i ,
              d_i (Dx_i S) = (D-1) S + [2Y + 2(u-v)^2/(uv)] S_Y   (Dx^2 = Y/(uv) + (u-v)^2/(uv)^2).
          (aa')^{D/2-1} F(y) = i Delta_cf is the flat propagator; A, B, C, F are arbitrary functions;
          they are replaced by powers only at the end (to_ps).  Spatial indices are summed
          independently in each pair, as in KW07 (I.47').
Expected  imported by check_canonical.py; running it prints the canonical form of term 1 for
          arbitrary A, F as a demonstration.
Runtime   ~ 5 s per term at symbolic D.
"""
import sympy as sp
from powcalc import PS, Y

u, v = sp.symbols('u v', positive=True)
D = sp.Symbol('D')
n0 = D / 2 - 1


class V:
    """Vector Dx_i * S (index to be contracted)."""

    def __init__(self, S):
        self.S = S


def d0(X):
    if isinstance(X, V):
        return V(d0(X.S))
    return u**2 * sp.diff(X, u) + (u * Y - 2 * u + 2 * v) * sp.diff(X, Y)


def d0p(X):
    if isinstance(X, V):
        return V(d0p(X.S))
    return v**2 * sp.diff(X, v) + (v * Y - 2 * v + 2 * u) * sp.diff(X, Y)


def di(S):
    return V(2 * u * v * sp.diff(S, Y))


def dip(S):
    return V(-2 * u * v * sp.diff(S, Y))


def div(X):            # d_i (Dx_i S)
    S = X.S
    return (D - 1) * S + (2 * Y + 2 * (u - v)**2 / (u * v)) * sp.diff(S, Y)


def divp(X):           # d'_i (Dx_i S)
    return -div(X)


def mulv(f, X):
    return V(f * X.S)


Af, Bf, Cf, Ff = [sp.Function(n) for n in 'ABCF']
Phi = (u * v)**n0 * Ff(Y)          # i Delta_cf = (aa')^{D/2-1} F(y)


def unit_terms(P):
    """Unit (coefficient-free) brackets of the nine terms of (62); P = propagator function A, B or C.
    Returned without the (62) coefficients; term k of (62) = coeff_k * unit_k."""
    Py = P(Y)
    return {
        1: div(dip(Py * (-div(di(Phi))))),            # d_i d'_i [P d_j d'_j Phi]   (d_j d'_j Phi = -Lap Phi)
        2: d0(d0p(Py * d0(d0p(Phi)))),                 # d_0 d'_0 [P d_0 d'_0 Phi]
        3: div(d0p(mulv(Py, di(d0p(Phi))))),           # d_i d'_0 [P d_i d'_0 Phi]
        4: d0(divp(mulv(Py, dip(d0(Phi))))),           # d_0 d'_i [P d_0 d'_i Phi]
        5: d0(d0p(Py * (-div(di(Phi))))),              # d_0 d'_0 [P d_i d'_i Phi]
        6: div(d0p(mulv(Py, dip(d0(Phi))))),           # d_i d'_0 [P d_0 d'_i Phi]
        7: d0(divp(mulv(Py, di(d0p(Phi))))),           # d_0 d'_i [P d_i d'_0 Phi]
        8: div(dip(Py * d0(d0p(Phi)))),                # d_i d'_i [P d_0 d'_0 Phi]
        9: d0(d0p(Py * d0(d0p(Phi)))),                 # d_0 d'_0 [P d_0 d'_0 Phi]
    }


def canonical(expr):
    """expr = (uv)^{n0} * (homogeneous degree-4 polynomial in u, v with coefficients in Y-functions).
    Returns (Phi_pp, Phi_ps, Phi_ss, antisym) where antisym = expr/(uv)^{n0} - symmetric part."""
    R = sp.expand(sp.simplify(sp.powsimp(sp.expand(expr / (u * v)**n0), force=True)))
    R = sp.expand(R)
    poly = sp.Poly(R, u, v)
    c = {m: poly.coeff_monomial(u**m[0] * v**m[1]) for m in [(4, 0), (3, 1), (2, 2), (1, 3), (0, 4)]}
    tot = sum(c[m] * u**m[0] * v**m[1] for m in c)
    if sp.simplify(sp.expand(R - tot)) != 0:
        raise ValueError('not homogeneous of degree 4')
    css = (c[(4, 0)] + c[(0, 4)]) / 2
    cps = (c[(3, 1)] + c[(1, 3)]) / 2
    cpp = c[(2, 2)] - 2 * css
    anti = ((c[(4, 0)] - c[(0, 4)]) / 2, (c[(3, 1)] - c[(1, 3)]) / 2)
    return cpp, cps, css, anti


def to_ps(e, rep):
    """Replace the functions by powers (rep: {A: q, F: pF, ...}) and convert to a PS."""
    e = e.subs({Af(Y): Y**rep.get('A', 0), Bf(Y): Y**rep.get('B', 0), Cf(Y): Y**rep.get('C', 0),
                Ff(Y): Y**rep.get('F', 0)}).doit()
    e = sp.expand(sp.powsimp(sp.expand(e), force=True))
    from powcalc import from_poly
    return from_poly(e)


if __name__ == '__main__':
    t1 = unit_terms(Af)[1]
    pp, ps, ss, anti = canonical(t1)
    print('term 1 unit  d_i d\'_i[A d_j d\'_j Phi]  canonical form (H = 1):')
    print('  Phi_pp =', sp.factor(pp)); print('  Phi_ps =', sp.factor(ps)); print('  Phi_ss =', sp.factor(ss))
    print('  antisymmetric part =', anti)
