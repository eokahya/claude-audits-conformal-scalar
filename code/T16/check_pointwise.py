"""check_pointwise.py -- pointwise test in explicit coordinates of the T16 rows (Paper B, Tables XI-XX).

Purpose   The check planned for T16: for each group of terms of B (62), the brute-force normal part
          (naive derivatives of the printed (62) with iDelta_cf = (aa')^{D/2-1} F, F ~ y^{1-D/2}, and
          A, B, C -> y^q) must equal sum_X X[f_X] built from (i) the derived rows (derived.py) and
          (ii) the printed rows (printed_inputs.py).  Independent of bruteforce.py/opmaps.py: here every
          derivative, Box (B (55)) and Lap is taken in explicit conformal coordinates.
Equations checked  (62) normal parts, groups: term 2; terms 1+3+4; terms 5+6+7+8; and the full (62)
          (with (63)); external operators (90)-(100).
Method    sympy in explicit coordinates; A = y^(-3/7), B = y^(-5/11), C = y^(2/9); (eta, x_1..x_{D-1}; eta', x'_1..x'_{D-1}), a = -1/(H eta),
          y = aa'H^2(|x-x'|^2 - (eta-eta')^2), H = 13/10; D = 4 and D = 5; three random
          spacelike points; 30 significant digits.  Relative residuals are printed.
Expected  derived: relative residual < 1e-20 at every point, D = 4, 5 (all groups and the full sum);
          printed: O(1) relative residuals (as printed and with the misprint readings of VARIANTS).
Runtime   ~ 90 s.
"""
import random
import sympy as sp
import derived as dv
import printed_inputs as pi
from powcalc import PS, Y

R = sp.Rational
H = R(13, 10)
qv = R(-3, 7)
qB = R(-5, 11)
qC = R(2, 9)
random.seed(16)


def setup(Dv):
    t, tp = sp.symbols('t tp', negative=True)
    xs = sp.symbols(f'x1:{Dv}', real=True)
    ys = sp.symbols(f'z1:{Dv}', real=True)
    a, ap = -1 / (H * t), -1 / (H * tp)
    r2 = sum((xs[i] - ys[i])**2 for i in range(Dv - 1))
    y = a * ap * H**2 * (r2 - (t - tp)**2)
    return t, tp, xs, ys, a, ap, y


def points(t, tp, xs, ys, n=3):
    pts = []
    while len(pts) < n:
        pt = {t: -R(random.randint(3, 9), 4), tp: -R(random.randint(10, 19), 4)}
        for v in xs + ys:
            pt[v] = R(random.randint(-12, 12), 5)
        pts.append(pt)
    return pts


def run(Dv):
    t, tp, xs, ys, a, ap, y = setup(Dv)
    p = a * ap
    n0 = R(Dv, 2) - 1
    Fy = y**(1 - R(Dv, 2))
    Py = y**qv                     # A
    Pb = y**qB                     # B  (distinct powers: with A = B = C the full sum happens to vanish at D = 4)
    Pc = y**qC                     # C
    Phi = p**n0 * Fy
    d0 = lambda e: sp.diff(e, t)
    d0p = lambda e: sp.diff(e, tp)
    di = lambda e, i: sp.diff(e, xs[i])
    dip = lambda e, i: sp.diff(e, ys[i])
    rng = range(Dv - 1)
    lap = lambda e: sum(sp.diff(e, xs[i], 2) for i in rng)
    box = lambda e: -sp.diff(e, t, 2) / a**2 - (Dv - 2) * H / a * d0(e) + lap(e) / a**2
    # ---- brute force unit brackets of (62)
    U = {}
    U[1] = sum(di(dip(Py * sum(di(dip(Phi, j), j) for j in rng), i), i) for i in rng)
    U[2] = d0(d0p(Py * d0(d0p(Phi))))
    U[3] = sum(di(d0p(Py * di(d0p(Phi), i)), i) for i in rng)
    U[4] = sum(d0(dip(Py * d0(dip(Phi, i)), i)) for i in rng)
    U[5] = d0(d0p(Pb * sum(di(dip(Phi, i), i) for i in rng)))
    U[6] = sum(di(d0p(Pb * d0(dip(Phi, i))), i) for i in rng)
    U[7] = sum(d0(dip(Pb * di(d0p(Phi), i), i)) for i in rng)
    U[8] = sum(di(dip(Pb * d0(d0p(Phi)), i), i) for i in rng)
    U[9] = d0(d0p(Pc * d0(d0p(Phi))))
    CA = R(Dv - 1, Dv - 3)
    CC = R(2 * (Dv - 2), Dv - 3)
    groups = {'term 2': U[2], 'terms 1+3+4': -U[1] - U[3] - U[4], 'terms 5-8': U[5] + U[6] + U[7] + U[8],
              'full (62)': CA * U[2] - U[1] - U[3] - U[4] + U[5] + U[6] + U[7] + U[8] - CC * U[9]}

    def fy(ps):          # PS in Y (numeric D, q) -> expression in coordinates
        return sum(sp.sympify(c) * y**sp.sympify(s) for s, c in ps.d.items())

    s2 = a**2 + ap**2
    OPF = {'alpha': lambda g: p**(n0 + 2) * box(box(g)), 'beta1': lambda g: p**(n0 + 2) * H**2 * box(g),
           'beta2': lambda g: p**(n0 + 1) * s2 * H**2 * box(g), 'gamma1': lambda g: p**(n0 + 2) * H**4 * g,
           'gamma2': lambda g: p**(n0 + 1) * s2 * H**4 * g, 'gamma3': lambda g: p**(n0 + 1) * (a + ap)**2 * H**4 * g,
           'delta': lambda g: p**n0 * s2 * lap(box(g)), 'eps1': lambda g: p**(n0 + 1) * H**2 * lap(g),
           'eps2': lambda g: p**n0 * s2 * H**2 * lap(g), 'eps3': lambda g: p**n0 * (a + ap)**2 * H**2 * lap(g),
           'zeta': lambda g: p**n0 * lap(lap(g))}

    def build(rows):
        return sum(OPF[op](fy(g)) for op, g in rows.items() if g.d)

    P = PS.mono(qv); PB = PS.mono(qB); PC = PS.mono(qC); F = PS.mono(1 - R(Dv, 2))
    # derived rows
    res = dv.assemble(A=P, B=PB, C=PC, F=F)
    sub = lambda rows: {op: g.subs({dv.D: Dv}) for op, g in rows.items()}
    der = {'term 2': sub(res['units'][2]),
           'terms 1+3+4': sub({op: res['units'][1].get(op, PS()) * -1 + res['units'][34].get(op, PS()) * -1
                               for op in set(res['units'][1]) | set(res['units'][34])}),
           'terms 5-8': sub({op: res['units'][5].get(op, PS()) + res['units'][67].get(op, PS()) + res['units'][8].get(op, PS())
                             for op in set(res['units'][5]) | set(res['units'][67]) | set(res['units'][8])}),
           'full (62)': sub(res['total'])}
    # printed rows
    def prows(key, var=()):
        PP = PB if key == 'B' else P
        return {op: pi.PRINTED_TARGETS['rows'][key](op, PP, F, var).subs({pi.D: Dv}) for op in pi.OPS_TABLES}
    pr = {'term 2': [('as printed', prows('A_CA')), ('g1_quarter+e1_half+e3_y2', prows('A_CA', ('g1_quarter', 'e1_half', 'e3_y2')))],
          'terms 1+3+4': [('as printed', prows('A_unit'))],
          'terms 5-8': [('as printed', prows('B')), ('g1B_half+e2B_yBF1', prows('B', ('g1B_half', 'e2B_yBF1')))]}
    full_pr = {}
    for op in pi.OPS_TABLES:
        full_pr[op] = (pi.rows_A_CA(op, P, F) * CA + pi.rows_A_unit(op, P, F) + pi.rows_B(op, PB, F)
                       + pi.rows_C(op, PC, F) * CC).subs({pi.D: Dv})
    full_pr2 = {op: full_pr[op] - (pi.rows_C(op, PC, F) * (2 * CC)).subs({pi.D: Dv}) for op in pi.OPS_TABLES}
    pr['full (62)'] = [('printed headers (+C_C)', full_pr), ('headers with -C_C', full_pr2)]
    pts = points(t, tp, xs, ys)
    print(f'--- D = {Dv}  (H = 13/10, A = y^(-3/7), B = y^(-5/11), C = y^(2/9), three random points) ---')
    for g, bfe in groups.items():
        vals = [sp.N(bfe.subs(pt), 30) for pt in pts]
        dres = build(der[g])
        rel = [abs(sp.N(dres.subs(pt), 30) - v) / abs(v) for pt, v in zip(pts, vals)]
        print(f'  {g:12s} derived rows : max rel. residual = {float(max(rel)):.2e}   {"PASS" if max(rel) < 1e-20 else "FAIL"}')
        for lab, rows in pr.get(g, []):
            e = build(rows)
            rel = [abs(sp.N(e.subs(pt), 30) - v) / abs(v) for pt, v in zip(pts, vals)]
            print(f'  {g:12s} printed [{lab}] : rel. residuals = {[float(x) for x in rel]}')


if __name__ == '__main__':
    for Dv in (4, 5):
        run(Dv)
