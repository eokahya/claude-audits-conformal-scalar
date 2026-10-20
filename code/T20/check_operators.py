"""check_operators.py -- the eleven operators (B.90)-(B.100) on functions of y: explicit coordinates
versus the formulas used in pslib.py and the (u, y) triples of rowcalc.py.

Purpose
    For f = sum of generic powers of y, evaluates each operator op[f] three ways:
      (a) explicit coordinates: Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap  (B.55), Lap = sum d_i^2;
      (b) pslib.apply_op (Box f = H^2[(4y-y^2) f'' + D(2-y) f'], Lap at fixed times);
      (c) rowcalc triples: op[f] = (aa')^(D/2+1) H^4 [P0 + u P1 + u^2 P2], u = (a^2+a'^2)/(aa').
Expected: agreement to ~1e-35 for all eleven operators, D = 4, 5.
Runtime: ~10 s.
"""
import sympy as sp
import mpmath as mp
import brute
import pslib
import rowcalc as rc

mp.mp.dps = 40
R = sp.Rational


def main():
    H = R(13, 10)
    e1, e2 = R(-17, 10), R(5, 7)
    for Dval in [4, 5]:
        t, tp, xs, a, ap, y = brute.setup(Dval, H)
        sub, pt = brute.point(Dval, H, R(-7, 10), R(-3, 10), [R(3, 10), R(5, 11), R(2, 7), R(1, 3)][:Dval - 1])
        f = 3 * y**e1 - R(2, 5) * y**e2
        aa, s2, s1 = a * ap, a**2 + ap**2, (a + ap)**2
        hD = R(Dval, 2)
        lap = lambda g: sum(sp.diff(g, x, x) for x in xs)
        box = lambda g: -sp.diff(g, t, 2) / a**2 - (Dval - 2) * H / a * sp.diff(g, t) + lap(g) / a**2
        explicit = {
            'alpha': aa**(hD + 1) * box(box(f)), 'beta1': aa**(hD + 1) * H**2 * box(f),
            'beta2': aa**hD * s2 * H**2 * box(f), 'gamma1': aa**(hD + 1) * H**4 * f,
            'gamma2': aa**hD * s2 * H**4 * f, 'gamma3': aa**hD * s1 * H**4 * f,
            'delta': aa**(hD - 1) * s2 * lap(box(f)), 'eps1': aa**hD * H**2 * lap(f),
            'eps2': aa**(hD - 1) * s2 * H**2 * lap(f), 'eps3': aa**(hD - 1) * s1 * H**2 * lap(f),
            'zeta': aa**(hD - 1) * lap(lap(f))}
        fps = pslib.power(e1, 3) + pslib.power(e2, -R(2, 5))
        u = (pt['a']**2 + pt['ap']**2) / (pt['a'] * pt['ap'])
        pre = mp.mpf(sp.N((pt['a'] * pt['ap'])**(hD + 1) * H**4, 50))
        # rowcalc acts on rows; encode f as F-only rows: use X = 'A' with A = 1 -> y^0 (m = 0), F = f
        # simpler: build triples directly with pslib-like power sums through rowcalc on rows
        for op, ex in explicit.items():
            va = brute.evaluate(ex, sub)
            vb = pslib.apply_op(op, fps, pt, Dval)
            # (c): triple via rowcalc with rows y^0 I^0[F] for F = y^e1 and F = y^e2 (A = y^0)
            vc = mp.mpf(0)
            for (coef, ee) in [(3, e1), (-R(2, 5), e2)]:
                row = {(0, 0, 0, 0, 0, 'A'): 1}
                tri = rc.triple(op, row)
                val = 0
                for i, P in enumerate(tri):
                    ps = pslib.row_ps(rc.to_list(P), ee, {'A': 0}, Dval)
                    val += mp.mpf(sp.N(u, 50))**i * pslib.evalps(ps, pt['y'], {sp.Symbol('D'): Dval})
                vc += mp.mpf(sp.N(coef, 50)) * val
            vc *= pre
            print('D=%d %-6s explicit=%-24s (b)/(a)-1=%-10s (c)/(a)-1=%s' %
                  (Dval, op, mp.nstr(va, 18), mp.nstr(vb / va - 1, 3), mp.nstr(vc / va - 1, 3)))


if __name__ == '__main__':
    main()
