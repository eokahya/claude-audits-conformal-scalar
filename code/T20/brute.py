"""brute.py -- brute-force normal parts of the terms (1A), (2A), (7A), (B) of (B.104) (T20 helper).

Purpose
    Evaluates, by explicit-coordinate differentiation (sympy) and 40-digit numerics, the
    normal part of the following terms of (B.104), with the common factor kappa~^2 stripped:
        T1A = C1 d_i[ d_i iDcf (Lap + Lap') A ]
        T2A = -C1 d_i[ d_i iDcf (d_0^2 + d'_0^2) A ]
        T7A = -C1 d_i[ d_j iDcf d'_i d'_j A ] - C1 d'_i[ d'_j iDcf d_i d_j A ]
        TB  = C1 { d_0[d_i iDcf d'_i d'_0 B] + d'_0[d'_i iDcf d_i d_0 B]
                 + d_i[d_0 iDcf d'_i d'_0 B] + d'_i[d'_0 iDcf d_i d_0 B] }
    with iDcf = (aa')^(D/2-1) F(y) (B.58), F = y^p, A = y^q, B = y^s (generic powers),
    y = aa'H^2(|Dx|^2 - Deta^2) (B.31, i delta dropped, spacelike points), a = -1/(H eta).
    The normal part is the y != 0 function: the k ln(aa') part of iDelta_A is dropped (it is the
    logarithm part, (B.109)), and delta functions do not arise at y != 0.
    Coordinates: eta, eta', and the D-1 components of Dx = x - x' (so d'_i = -d_i on Dx).

Runtime: ~1-10 s per (D, point).
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 40


def setup(Dval, H):
    t, tp = sp.symbols('t tp', negative=True)
    xs = sp.symbols('x1:%d' % Dval, real=True)
    a = -1 / (H * t)
    ap = -1 / (H * tp)
    r2 = sum(xi**2 for xi in xs)
    y = a * ap * H**2 * (r2 - (t - tp)**2)
    return t, tp, xs, a, ap, y


def terms(Dval, H, p, q, s, C1=4):
    """return dict of sympy expressions T1A, T2A, T7A, TB (kappa~^2 stripped) and the symbols."""
    t, tp, xs, a, ap, y = setup(Dval, H)
    n = sp.Rational(Dval, 2) - 1
    X = (a * ap)**n * y**p
    A = y**q
    B = y**s
    d = lambda f, v: sp.diff(f, v)
    dpi = lambda f, v: -sp.diff(f, v)    # d'_i on functions of Dx
    lapA = sum(d(d(A, xi), xi) for xi in xs)
    T1A = C1 * sum(d(d(X, xi) * (2 * lapA), xi) for xi in xs)
    D0sq = d(d(A, t), t) + d(d(A, tp), tp)
    T2A = -C1 * sum(d(d(X, xi) * D0sq, xi) for xi in xs)
    T7A = 0
    for xi in xs:
        for xj in xs:
            T7A += -C1 * d(d(X, xj) * dpi(dpi(A, xi), xj), xi)
            T7A += -C1 * dpi(dpi(X, xj) * d(d(A, xi), xj), xi)
    TB = 0
    for xi in xs:
        TB += d(d(X, xi) * d(dpi(B, xi), tp), t)
        TB += d(dpi(X, xi) * d(d(B, xi), t), tp)
        TB += d(d(X, t) * d(dpi(B, xi), tp), xi)
        TB += dpi(d(X, tp) * d(d(B, xi), t), xi)
    TB = C1 * TB
    return dict(T1A=T1A, T2A=T2A, T7A=T7A, TB=TB), (t, tp, xs, a, ap, y)


def point(Dval, H, tv, tpv, xv):
    """numerical point: returns subs dict and the derived (a, a', y)."""
    t, tp, xs, a, ap, y = setup(Dval, H)
    sub = {t: tv, tp: tpv}
    sub.update({xi: v for xi, v in zip(xs, xv)})
    return sub, dict(a=a.subs(sub), ap=ap.subs(sub), H=H, y=sp.nsimplify(y.subs(sub)))


def evaluate(expr, sub):
    return mp.mpf(sp.N(expr.subs(sub), 45))
