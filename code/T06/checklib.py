"""
checklib.py -- independent pointwise test of a decomposition
        F(y) d0^2 d0'^2 A(y)  ==  sum_X  X[ f_X(y) ]
for the eleven external operators X of Paper A Eqs. (80)-(90).

Independence: nothing here uses the analytic reduction formulas of the notes
(no (I.84)-(I.88), no (74), no (79), no Box f(y) formula).  y is built from
Paper A (33) in explicit conformal coordinates, Box from Paper A (62), and every
derivative is taken by brute force with SymPy; the result is evaluated with
mpmath-precision floats (30 digits).

Two modes:
  'cart'  : D = 4 or 5, Cartesian spatial coordinates (D-1 of them).
  'radial': general (non-integer) D, functions of r = ||x - x'|| only, with the
            radial Laplacian  f'' + (D-2) f'/r  (exact for such functions).
F and A are generic powers y**p, y**q (p, q non-integer rationals), integration
constants zero (generic-power convention, iops.py).
"""
import sympy as sp
from iops import Y, evalI
from printed_inputs import OPS

DIG = 30


def make_frame(Dv, mode, seed=0):
    import random
    rnd = random.Random(seed)
    R = sp.Rational
    H = sp.Symbol('H', positive=True)
    t, tp = sp.symbols('t tp', negative=True)
    pt = {H: R(rnd.choice([7, 9, 11, 13]), 10), t: -R(rnd.randint(3, 9), 7), tp: -R(rnd.randint(10, 19), 7)}
    if mode == 'cart':
        xs = sp.symbols('x1:%d' % Dv, real=True)
        ys = [R(rnd.randint(-9, 9), 13) for _ in xs]
        r2 = sum((xi - yi)**2 for xi, yi in zip(xs, ys))
        for xi in xs:
            pt[xi] = R(rnd.randint(-19, 19), 11)
        lap = lambda e: sum(sp.diff(e, xi, 2) for xi in xs)
    else:
        rr = sp.Symbol('rr', positive=True)
        r2 = rr**2
        pt[rr] = R(rnd.randint(25, 60), 17)
        lap = lambda e: sp.diff(e, rr, 2) + (Dv - 2)/rr*sp.diff(e, rr)
    a, ap = -1/(H*t), -1/(H*tp)
    yc = a*ap*H**2*(r2 - (t - tp)**2)
    box = lambda e: -sp.diff(e, t, 2)/a**2 - (Dv - 2)*H/a*sp.diff(e, t) + lap(e)/a**2
    fr = dict(H=H, t=t, tp=tp, a=a, ap=ap, y=yc, box=box, lap=lap, pt=pt, D=Dv)
    pt = {k: sp.Float(v, 50) for k, v in pt.items()}
    fr['pt'] = pt
    assert yc.evalf(subs=pt) > 0, 'choose spacelike point'
    return fr


def apply_op(name, f, fr):
    """X[f] with X one of the eleven external operators (a, a' to the left)."""
    H, a, ap, box, lap = fr['H'], fr['a'], fr['ap'], fr['box'], fr['lap']
    m, n = a*ap, a**2 + ap**2
    return {
        'alpha': lambda: m**2*box(box(f)),
        'beta1': lambda: m**2*H**2*box(f),
        'beta2': lambda: m*n*H**2*box(f),
        'gamma1': lambda: m**2*H**4*f,
        'gamma2': lambda: m*n*H**4*f,
        'gamma3': lambda: m*(a + ap)**2*H**4*f,
        'delta': lambda: n*lap(box(f)),
        'eps1': lambda: m*H**2*lap(f),
        'eps2': lambda: n*H**2*lap(f),
        'eps3': lambda: (a + ap)**2*H**2*lap(f),
        'zeta': lambda: lap(lap(f)),
    }[name]()


def residual(table, F, A, fr, verbose=False):
    """Return (lhs, rhs, per-operator values) numerically at fr['pt']."""
    yc, t, tp, pt = fr['y'], fr['t'], fr['tp'], fr['pt']
    lhs_e = F.subs(Y, yc)*sp.diff(A.subs(Y, yc), t, 2, tp, 2)
    lhs = lhs_e.evalf(DIG, subs=pt)
    vals = {}
    for o in OPS:
        fX = table.get(o, 0)
        fX = evalI(sp.sympify(fX))
        if fX == 0:
            vals[o] = sp.Float(0, DIG)
            continue
        e = apply_op(o, fX.subs(Y, yc), fr)
        vals[o] = e.evalf(DIG, subs=pt)
    rhs = sum(vals.values())
    return lhs, rhs, vals
