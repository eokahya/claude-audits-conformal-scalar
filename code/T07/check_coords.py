"""
check_coords.py -- independent numerical check of Paper A Tables VII and VIII
(printed and derived) in explicit conformal coordinates.

Equations checked
    F nabla^2 (d0^2 + d0'^2) A = sum_X X[f_X^{VII}],   F nabla^2 d0 d0' B = sum_X X[f_X^{VIII}].
Method (independent of the (a, a', y) calculus and of (A.74), (A.79))
    Explicit coordinates x = (eta, x^1..x^{D-1}), x' = (eta', 0); a = -1/(H eta),
    y = a a' H^2 (|x|^2 - (eta-eta')^2) (A.33), naive derivatives, H = 13/10.
    F = y^p, B or A = y^q with non-integer p = -37/100, q = -113/100; f_X(y) built from
    the rows in the generic-power representation (pure powers), then substituted y -> y(x,x').
    Operators: Box = -a^-2 d_eta^2 - (D-2) H a^-1 d_eta + a^-2 nabla^2 (A.62), and (A.83)-(A.90).
    D = 4 and D = 5; three random spacelike pairs (fixed seed 7); 40-digit working precision.
Expected result
    relative residual (LHS - RHS)/|LHS| ~ 1e-28 or smaller for: derived VII, derived VIII,
    printed VIII, printed VII with the corrected eps1 sign; O(1e-1..1) for printed VII.
Runtime  about 1-3 minutes.
"""
import random
import sympy as sp
import mpmath as mp
from common import GP, Ctx, y as Y
from printed_inputs import PRINTED_INPUTS, PRINTED_TABLES
from derived import assemble

mp.mp.dps = 40
R = sp.Rational
H = R(13, 10)
pv, qv = R(-37, 100), R(-113, 100)


def gp_to_expr(g, yy):
    return sum(v * yy**(g.s + k) for k, v in g.terms.items())


def run(Dv, rows_sets, seed=7):
    t, tp = sp.symbols('t tp')
    xs = sp.symbols('x1:%d' % Dv)
    a, ap = -1/(H*t), -1/(H*tp)
    r2 = sum(x**2 for x in xs)
    yy = a*ap*H**2*(r2 - (t - tp)**2)
    lap = lambda f: sum(sp.diff(f, x, 2) for x in xs)
    box = lambda f: -sp.diff(f, t, 2)/a**2 - (Dv - 2)*H*sp.diff(f, t)/a + lap(f)/a**2
    sig = a**2 + ap**2
    ops = {
        'gamma1': lambda f: (a*ap)**2*H**4*f,
        'gamma2': lambda f: a*ap*sig*H**4*f,
        'delta': lambda f: sig*lap(box(f)),
        'eps1': lambda f: a*ap*H**2*lap(f),
        'eps2': lambda f: sig*H**2*lap(f),
        'eps3': lambda f: (a + ap)**2*H**2*lap(f),
        'zeta': lambda f: lap(lap(f)),
    }
    Fe, Ae = yy**pv, yy**qv
    lhs = {'VII': Fe*lap(sp.diff(Ae, t, 2) + sp.diff(Ae, tp, 2)),
           'VIII': Fe*lap(sp.diff(Ae, t, tp))}
    ctx = Ctx(GP.power(pv), GP.power(qv), Dval=Dv)
    random.seed(seed)
    pts = []
    while len(pts) < 3:
        tv = -R(random.randint(20, 90), 37)
        tpv = -R(random.randint(20, 90), 41)
        xv = [R(random.randint(-60, 60), 23) for _ in xs]
        if sum(v**2 for v in xv) > (tv - tpv)**2 * R(11, 10):   # spacelike
            pts.append({t: tv, tp: tpv, **dict(zip(xs, xv))})
    out = []
    for label, tab, rows in rows_sets:
        rhs = 0
        for op, row in rows.items():
            g = row(ctx)
            rhs += ops[op](gp_to_expr(g, yy))
        res = lhs[tab] - rhs
        fl = sp.lambdify([t, tp] + list(xs), lhs[tab], 'mpmath')
        fr = sp.lambdify([t, tp] + list(xs), res, 'mpmath')
        rels = []
        for pt in pts:
            args = [mp.mpf(sp.Rational(pt[v]).p)/sp.Rational(pt[v]).q for v in [t, tp] + list(xs)]
            L = fl(*args)
            rr = fr(*args)
            rels.append(mp.nstr(abs(rr)/abs(L), 5))
        out.append((label, rels))
        print('D=%d  %-40s rel. residuals at 3 points: %s' % (Dv, label, ', '.join(rels)))
    return out


from common import D as Dsym


def inputs_at(Dv):
    sub = lambda v: tuple(sp.sympify(x).subs(Dsym, Dv) for x in v) if isinstance(v, tuple) else sp.sympify(v).subs(Dsym, Dv)
    return {k: (sub(v) if k != 'keep' else v) for k, v in PRINTED_INPUTS.items()}


fixed = dict(PRINTED_TABLES['VII'])


def fixed_eps1(c):
    F, A = c.F, c.A
    K2 = c.I(c.d(F)*c.d(A, 2)) + c.I(c.d(F)*c.d(A, 3), 2)
    return PRINTED_TABLES['VII']['eps1'](c) - 8*(c.D - 1)*c.I(K2, 2)


fixed['eps1'] = fixed_eps1
print('H = %s, p = %s, q = %s, working precision %d digits' % (H, pv, qv, mp.mp.dps))
for Dv in [4, 5]:
    der = assemble(inputs_at(Dv))
    sets = [('derived Table VII', 'VII', der['VII']), ('printed Table VII', 'VII', PRINTED_TABLES['VII']),
            ('printed VII, eps1 sign corrected', 'VII', fixed),
            ('derived Table VIII', 'VIII', der['VIII']), ('printed Table VIII', 'VIII', PRINTED_TABLES['VIII'])]
    run(Dv, sets)
