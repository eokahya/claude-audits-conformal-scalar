"""corrected_rows.py -- the T16 derived rows of Tables XI-XX, evaluated on the propagator series (T17 seq. pass).

Purpose
    The sequential pass must evaluate the Totals with OUR corrected rows (ledger T16-7 ... T16-12), not
    with the printed rows.  The corrected rows are those of T16 (notes/chapters/T16.tex, Step 10;
    code/T16/derived.py).  T16 encodes them with a power-sum helper for monomials A = y^q.  Here the
    same unit brackets U_1, U_2 (= U_9), U_3+U_4, U_5, U_6+U_7, U_8 are re-typed on top of the exact
    series engine of T17 (engine.Fn, coefficients in QQ(D, P), P = pi cot(pi D/2)), so that they can be
    applied to the full propagator series (46)-(48) and F of (32).
    The formulas are copied verbatim from code/T16/derived.py (building blocks H2dd, Lapdd, Quart and the
    unit brackets); only the arithmetic layer (class S below) is new.  The port is checked against the
    original T16 code in check_port.py.

Equations
    B (62) (coefficients of the nine terms), (63) (C_A, C_C), T16 corrected rows, and the operator
    redundancies of B (90)-(100).  Header implied by (62): f_X = C_A f_X(A) + f_X(A)|unit + f_X(B) - C_C f_X(C)
    (ledger T16-7), overall -iM~^2_3ptK(normal) = +kappa^2 sum_X X[f_X] (ledger T16-6).

Usage
    from corrected_rows import derived_f
    f = derived_f()            # {op: Fn}, the full coefficient functions f_X (all three propagators)
    parts = derived_parts()    # {op: {'A_CA','A_unit','B','C'}} in the table layout (C without -C_C)
Runtime: about 10 s (imported).
"""
import sympy as sp
from t17_engine import Fn, K, toK, F_fn, prop, D as Dsym

D = Dsym
Y = sp.Symbol('Y', positive=True)
n0 = D / 2 - 1
m2 = D * (D - 2) / 4


def _poly_fn(e):
    """polynomial in Y with coefficients in D -> Fn"""
    p = sp.Poly(sp.expand(e), Y)
    t = {}
    for (k,), c in p.terms():
        t[(0, k)] = toK(c)
    return Fn(t)


class S:
    """Thin arithmetic wrapper around engine.Fn mimicking the PS interface used in code/T16."""

    def __init__(self, fn):
        self.f = fn

    def __add__(self, o):
        return S(self.f + _as_fn(o))

    __radd__ = __add__

    def __neg__(self):
        return S(-self.f)

    def __sub__(self, o):
        return S(self.f - _as_fn(o))

    def __rsub__(self, o):
        return S(_as_fn(o) - self.f)

    def __mul__(self, o):
        if isinstance(o, S):
            return S(self.f.times(o.f))
        o = sp.sympify(o)
        if o.has(Y):
            return S(self.f.times(_poly_fn(o)))
        return S(self.f.scale(toK(o)))

    __rmul__ = __mul__


def _as_fn(o):
    if isinstance(o, S):
        return o.f
    o = sp.sympify(o)
    if o.has(Y):
        return _poly_fn(o)
    return Fn({(0, 0): toK(o)}) if o != 0 else Fn()


def d(f, n=1):
    return S(f.f.d(n))


def I(f, n=1):
    return S(f.f.I(n))


def Bop(g):
    return d(g, 2) * (4 * Y - Y**2) + d(g) * (D * (2 - Y))


def add(*dicts, coeffs=None):
    out = {}
    coeffs = coeffs or [1] * len(dicts)
    for dd, c in zip(dicts, coeffs):
        for k, g in dd.items():
            out[k] = out.get(k, S(Fn())) + g * c
    return out


# ----------------------------------------------------------------- building blocks (verbatim from T16)
def H2dd(g):
    return {'gamma3': (d(g) * ((D - 1) * Y) + d(g, 2) * Y**2) * sp.Rational(1, 2),
            'beta2': g * sp.Rational(1, 2),
            'gamma2': d(g) * Y * sp.Rational(1, 2),
            'gamma1': g * ((D - 2)**2 / 4),
            'eps1': I(g) * sp.Rational(1, 2) - g}


def Lapdd(g):
    return {'eps3': (d(g) * ((D - 1) * Y) + d(g, 2) * Y**2) * sp.Rational(1, 2),
            'delta': g * sp.Rational(1, 2),
            'eps2': d(g) * Y * sp.Rational(1, 2),
            'eps1': g * n0**2,
            'zeta': -g}


def Quart(G):
    out = {'alpha': G, 'gamma1': G * m2**2, 'delta': -G, 'eps2': G * m2, 'zeta': G}
    out['gamma1'] = out['gamma1'] + Bop(G) * (-2 * m2)
    return out


def U1(P, F):
    return {'zeta': I(P * d(F, 2), 2), 'eps1': I(d(P) * d(F)) * (2 * (D - 1))}


def U2(P, F):
    G = I(P * d(F, 2), 2)
    K_ = I(d(P) * d(F))
    parts = [
        (H2dd(P * F), -n0 * D / 2),
        (Lapdd(I(P * d(F), 2)), n0 / 2),
        (H2dd(I(d(P) * F)), n0 * (D - 1)),
        (Lapdd(I(K_, 2)), sp.Rational(1, 2)),
        (H2dd(K_ * (2 - Y) - I(K_) * (D - 1)), 1),
        (Quart(G), 1),
        (H2dd(G), n0 * D / 2),
        (Lapdd(I(G)), -n0 / 2),
    ]
    return add(*[p for p, c in parts], coeffs=[c for p, c in parts])


def U34(P, F):
    G = I(P * d(F, 2), 2)
    W = I(P * d(F)) * n0 + I(d(P) * d(F), 2)
    return {'eps2': W * (D / 2),
            'eps3': d(W) * Y - d(G) * Y * n0,
            'eps1': W * (D - 1) - G * (n0 * (D - 1)),
            'zeta': I(W) * sp.Rational(-1, 2) + I(G) * (n0 / 2) + G * 2,
            'delta': -G}


def U5(P, F):
    G = I(P * d(F, 2), 2)
    K_ = I(d(P) * d(F))
    return add(Lapdd(G), H2dd(K_), coeffs=[-1, -2 * (D - 1)])


def U67(P, F):
    G = I(P * d(F, 2), 2)
    W = I(P * d(F)) * n0 + I(d(P) * d(F), 2)
    return {'eps1': W - G * (n0 * (D - 1)),
            'zeta': I(W) * sp.Rational(-1, 2) + G * 2 + I(G) * (n0 / 2),
            'eps3': -(d(G) * ((D - 1) * Y) + d(G, 2) * Y**2),
            'delta': -G,
            'eps2': -(d(G) * Y)}


def U8(P, F):
    G = I(P * d(F, 2), 2)
    K_ = I(d(P) * d(F))
    return {'eps3': (P * d(F) * ((D - 1) * Y) + P * d(F, 2) * Y**2) * sp.Rational(-1, 2),
            'eps2': (P * d(F) * Y + P * Bop(F)) * sp.Rational(-1, 2),
            'eps1': P * F * (-n0**2) + K_ * (2 * (D - 1)),
            'zeta': G}


OPS = ["alpha", "beta2", "gamma1", "gamma2", "gamma3", "delta", "eps1", "eps2", "eps3", "zeta"]

# coefficients of the nine terms of B (62) (confirmed by T14), C_A, C_C of (63)
CA = (D - 1) / (D - 3)
CC = 2 * (D - 2) / (D - 3)
C62 = {1: -1, 2: CA, 3: -1, 4: -1, 5: 1, 6: 1, 7: 1, 8: 1, 9: -CC}


def derived_parts(A=None, B=None, C=None, F=None):
    """Rows in the table layout: f_X = C_A*A_CA + A_unit + B - C_C*C."""
    A = A or S(prop("A")); B = B or S(prop("B")); C = C or S(prop("C")); F = F or S(F_fn())
    u1, u2, u34 = U1(A, F), U2(A, F), U34(A, F)
    u5, u67, u8, u9 = U5(B, F), U67(B, F), U8(B, F), U2(C, F)
    z = S(Fn())
    out = {}
    for op in OPS:
        out[op] = {'A_CA': u2.get(op, z),
                   'A_unit': u1.get(op, z) * C62[1] + u34.get(op, z) * C62[3],
                   'B': u5.get(op, z) * C62[5] + u67.get(op, z) * C62[6] + u8.get(op, z) * C62[8],
                   'C': u9.get(op, z)}
    return out


def derived_f(parts=None):
    parts = parts or derived_parts()
    return {op: (p['A_CA'] * CA + p['A_unit'] + p['B'] - p['C'] * CC).f for op, p in parts.items()}


if __name__ == "__main__":
    f = derived_f()
    for op in OPS:
        print(op, "number of terms:", len(f[op].t))
