"""rows_D4.py -- T24 helper (sequential pass): the COMPLETE coefficient functions f_X(y) of Paper B
(Tables XI-XX) at D = 4, from the T16 derived rows (ledger T16-7 ... T16-12), evaluated on the closed-form
D = 4 propagators.

Why: the Totals of Tables XI-XX (printed, and T17's corrected Totals in the same format) keep only the
(1/y)^(D-1), (1/y)^(D-2) coefficients and the D = 4 1/y part.  At D = 4 the functions f_X also contain
terms of order y^0 ln y, y ln y, ... (and polynomials).  They are integrable, but the external operators
(up to four derivatives) map them to nonlocal 1/y^k terms, so they belong in Table VI.

Source of the formulas: the building blocks H2dd, Lapdd, Quart and the unit brackets U1, U2 (= U9), U34,
U5, U67, U8 are copied verbatim (as formulas) from code/T17/corrected_rows.py, which re-types
code/T16/derived.py; here they act on plain sympy expressions at D = 4 (n0 = 1, m = D(D-2)/4 = 2).
Header implied by (62) (T16-7): f_X = C_A U2[A] - U1[A] - U34[A] + U5[B] + U67[B] + U8[B] - C_C U2[C],
C_A = 3, C_C = 4;  -iM~^2_3ptK|normal = +kappa^2 sum_X X[f_X]  (T16-6).
Propagators (units N = H^2/(16 pi^2), H = 1):  F = B = C = 4/y,  A = 4/y - 2 ln(y/4) - 1 + cA.
Antiderivatives: sympy.integrate without constants (I is applied only to products of propagators;
the constant ambiguity of I therefore only adds POLYNOMIALS in y to f_X, whose images under the
operators are polynomials, i.e. they cannot affect the singular part of the kernel).
Units of f_X: N^2 (= H^4/(4 pi)^4 = Table VI unit); the paper's Totals are in H^4/pi^4 = 256 N^2.
"""
import sympy as sp

y = sp.Symbol('Y', positive=True)
cA = sp.Symbol('cA')
D = sp.Integer(4)
n0 = sp.Integer(1)
m2 = D*(D - 2)/4


def d(f, n=1):
    return sp.expand(sp.diff(f, y, n))


def I(f, n=1):
    for _ in range(n):
        f = sp.expand(sp.integrate(sp.expand(f), y))
    return f


def Bop(g):
    return sp.expand(d(g, 2)*(4*y - y**2) + d(g)*(D*(2 - y)))


def add(*dicts, coeffs=None):
    out = {}
    coeffs = coeffs or [1]*len(dicts)
    for dd, c in zip(dicts, coeffs):
        for k, g in dd.items():
            out[k] = sp.expand(out.get(k, 0) + g*c)
    return out


def H2dd(g):
    return {'gamma3': (d(g)*((D - 1)*y) + d(g, 2)*y**2)/2, 'beta2': g/2, 'gamma2': d(g)*y/2,
            'gamma1': g*((D - 2)**2/4), 'eps1': I(g)/2 - g}


def Lapdd(g):
    return {'eps3': (d(g)*((D - 1)*y) + d(g, 2)*y**2)/2, 'delta': g/2, 'eps2': d(g)*y/2,
            'eps1': g*n0**2, 'zeta': -g}


def Quart(G):
    out = {'alpha': G, 'gamma1': G*m2**2, 'delta': -G, 'eps2': G*m2, 'zeta': G}
    out['gamma1'] = out['gamma1'] + Bop(G)*(-2*m2)
    return out


def U1(P, F):
    return {'zeta': I(P*d(F, 2), 2), 'eps1': I(d(P)*d(F))*(2*(D - 1))}


def U2(P, F):
    G = I(P*d(F, 2), 2)
    K_ = I(d(P)*d(F))
    parts = [(H2dd(P*F), -n0*D/2), (Lapdd(I(P*d(F), 2)), n0/2), (H2dd(I(d(P)*F)), n0*(D - 1)),
             (Lapdd(I(K_, 2)), sp.Rational(1, 2)), (H2dd(K_*(2 - y) - I(K_)*(D - 1)), 1), (Quart(G), 1),
             (H2dd(G), n0*D/2), (Lapdd(I(G)), -n0/2)]
    return add(*[p for p, c in parts], coeffs=[c for p, c in parts])


def U34(P, F):
    G = I(P*d(F, 2), 2)
    W = I(P*d(F))*n0 + I(d(P)*d(F), 2)
    return {'eps2': W*(D/2), 'eps3': d(W)*y - d(G)*y*n0, 'eps1': W*(D - 1) - G*(n0*(D - 1)),
            'zeta': I(W)*sp.Rational(-1, 2) + I(G)*(n0/2) + G*2, 'delta': -G}


def U5(P, F):
    G = I(P*d(F, 2), 2)
    K_ = I(d(P)*d(F))
    return add(Lapdd(G), H2dd(K_), coeffs=[-1, -2*(D - 1)])


def U67(P, F):
    G = I(P*d(F, 2), 2)
    W = I(P*d(F))*n0 + I(d(P)*d(F), 2)
    return {'eps1': W - G*(n0*(D - 1)), 'zeta': I(W)*sp.Rational(-1, 2) + G*2 + I(G)*(n0/2),
            'eps3': -(d(G)*((D - 1)*y) + d(G, 2)*y**2), 'delta': -G, 'eps2': -(d(G)*y)}


def U8(P, F):
    G = I(P*d(F, 2), 2)
    K_ = I(d(P)*d(F))
    return {'eps3': -(P*d(F)*((D - 1)*y) + P*d(F, 2)*y**2)/2, 'eps2': -(P*d(F)*y + P*Bop(F))/2,
            'eps1': P*F*(-n0**2) + K_*(2*(D - 1)), 'zeta': G}


OPS = ["alpha", "beta2", "gamma1", "gamma2", "gamma3", "delta", "eps1", "eps2", "eps3", "zeta"]


def f_full(with_cA=False):
    """Complete f_X at D = 4 (units N^2), {op: sympy expression in Y}."""
    A4 = 4/y - 2*sp.log(y/4) - 1 + (cA if with_cA else 0)
    F4 = 4/y
    u1, u2, u34 = U1(A4, F4), U2(A4, F4), U34(A4, F4)
    u5, u67, u8, u9 = U5(F4, F4), U67(F4, F4), U8(F4, F4), U2(F4, F4)
    out = {}
    for op in OPS:
        out[op] = sp.expand(sp.expand_log(3*u2.get(op, 0) - u1.get(op, 0) - u34.get(op, 0) + u5.get(op, 0)
                                          + u67.get(op, 0) + u8.get(op, 0) - 4*u9.get(op, 0), force=True))
    return out


def split(f):
    """Split f (units N^2) into the Totals format (y^-3, y^-2, y^-1, ln(y)/y terms) and the remainder.
    Returns (trunc, rem, coeffs) with coeffs = {(k, m): c} for the monomials y^k ln(y)^m."""
    L = sp.Symbol('L')
    g = sp.expand(sp.expand_log(f, force=True).subs(sp.log(y), L))
    poly = sp.Poly(g*y**8, y, L)
    co = {}
    for (k, m), c in poly.terms():
        co[(k - 8, m)] = co.get((k - 8, m), 0) + c
    trunc = sum(c*y**k*sp.log(y)**m for (k, m), c in co.items() if k < 0 and (k > -4 and (k == -1 or m == 0)))
    rem = sp.expand(f - trunc)
    return sp.expand(trunc), rem, co
