"""check_identities.py -- the printed input identities (B.73), (B.74), (B.83) and the
"paper route" algebra of T19, in explicit coordinates.

Purpose
    (a) (B.73) (a' d_0 + a d'_0) f = -(D-1) H a a' f + Lap I[f] / (2H)
        (B.74) (a d_0 + a' d'_0) f = H (a+a')^2 y f' + (D-1) H a a' f - Lap I[f] / (2H)
        for several test functions f(y), D = 3, 4, 5, 6.
    (b) (B.83) d_0 d'_0[(aa')^n f] as printed (first term WITHOUT H^2) and with H^2 inserted
        in the first term, n = 0, 1, D/2 - 1, D = 3, 4, 5, 6.  Box acting on f(y) is taken from
        (B.55): Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap; we also check
        Box f(y) = H^2[(4y - y^2) f'' + D(2 - y) f'].
    (c) operator identity  a'^2 d_0^2 + a^2 d'_0^2 = P^2 - 2 a a' d_0 d'_0 - H a a' P,
        P = a' d_0 + a d'_0  (on a generic function of eta, eta', x).
    (d) the paper-route reduction at D = 4, F = H^2/(4 pi^2 y):
          H^2 [a'^2 d_0^2 + a^2 d'_0^2] [(aa') F]
            = 4H^4(aa')^3 F + 2H^3(aa')^2 P F + H^2 (aa')(a'^2 d_0^2 + a^2 d'_0^2) F       (Leibniz)
            = -(3/2) H^2 (aa')^2 Lap I[F] + (1/4)(aa') Lap^2 I^2[F] + 2 H^2 (aa')^2 Lap F  (via (73), (83)+H^2)
            = H^2 (aa')(a^2 + a'^2) Lap F                                                   (route 1)
        and the intermediate  (a'^2 d_0^2 + a^2 d'_0^2) F = 2H^2(aa')^2 F - (5/2) aa' Lap I[F]
                                                          + Lap^2 I^2[F]/(4H^2) + 2 aa' Lap F.
Method
    sympy differentiation in explicit conformal coordinates (x' = 0), 30-digit evaluation at
    two spacelike points; H = 7/10.  Differences are printed relative to the size of the terms.

Expected result
    (a) all ~1e-30;  (b) printed (83): O(1) differences (except where the first term vanishes),
    (83) with H^2: ~1e-30;  Box formula ~1e-30;  (c) True;  (d) all ~1e-30.

Runtime  ~20 s.
"""
import sympy as sp

H = sp.Rational(7, 10)
eta, etap = sp.symbols('eta etap', negative=True)
Y = sp.Symbol('Y', positive=True)
PTS = [dict(eta=sp.Rational(-13, 10), etap=sp.Rational(-7, 10), x=(sp.Rational(9, 10), sp.Rational(-1, 2), sp.Rational(7, 5), sp.Rational(1, 3), sp.Rational(2, 7))),
       dict(eta=sp.Rational(-21, 10), etap=sp.Rational(-3, 2), x=(sp.Rational(2, 1), sp.Rational(3, 10), sp.Rational(-4, 5), sp.Rational(1, 2), sp.Rational(-1, 4)))]
TESTF = {'Y^(-7/3)': Y**sp.Rational(-7, 3), 'exp(Y/5)': sp.exp(Y / 5), 'Y^2 ln Y': Y**2 * sp.log(Y)}


def setup(Dn):
    xs = sp.symbols(f'x1:{Dn}', real=True)
    a, ap = -1 / (H * eta), -1 / (H * etap)
    y = a * ap * H**2 * (sum(xi**2 for xi in xs) - (eta - etap)**2)
    d0 = lambda f: sp.diff(f, eta)
    d0p = lambda f: sp.diff(f, etap)
    lap = lambda f: sum(sp.diff(f, xi, 2) for xi in xs)
    return xs, a, ap, y, d0, d0p, lap


def num(e, pt, xs):
    sub = {eta: pt['eta'], etap: pt['etap']}
    sub.update({xi: pt['x'][i] for i, xi in enumerate(xs)})
    return sp.N(e.subs(sub), 30)


def rel(lhs, rhs, pt, xs):
    l, r = num(lhs, pt, xs), num(rhs, pt, xs)
    return float(abs(l - r) / (abs(l) + abs(r) + sp.Float(1e-60)))


def part_ab():
    print('== (a) (B.73), (B.74);  (b) (B.83) printed / with H^2;  Box on f(y) ==')
    for Dn in (3, 4, 5, 6):
        xs, a, ap, y, d0, d0p, lap = setup(Dn)
        Dq = sp.Integer(Dn)
        for name, fY in TESTF.items():
            f = fY.subs(Y, y)
            fp = sp.diff(fY, Y).subs(Y, y)
            fpp = sp.diff(fY, Y, 2).subs(Y, y)
            IfY = sp.integrate(fY, Y)
            If = IfY.subs(Y, y)
            box = lambda g: -d0(d0(g)) / a**2 - (Dq - 2) * H * d0(g) / a + lap(g) / a**2
            r73 = max(rel((ap * d0(f) + a * d0p(f)), -(Dq - 1) * H * a * ap * f + lap(If) / (2 * H), pt, xs) for pt in PTS)
            r74 = max(rel((a * d0(f) + ap * d0p(f)), H * (a + ap)**2 * y * fp + (Dq - 1) * H * a * ap * f
                          - lap(If) / (2 * H), pt, xs) for pt in PTS)
            boxf = H**2 * ((4 * y - y**2) * fpp + Dq * (2 - y) * fp)
            rbox = max(rel(box(f), boxf, pt, xs) for pt in PTS)
            line = f'  D={Dn} f={name:9s} (73): {r73:.1e}  (74): {r74:.1e}  Box: {rbox:.1e}  (83)'
            for nn in (sp.Integer(0), sp.Integer(1), Dq / 2 - 1):
                lhs = d0(d0p((a * ap)**nn * f))
                common = ((a**2 + ap**2) * (boxf + H**2 * y * fp) / 2
                          + (nn**2 - (Dq - 1) * (nn - (Dq - 2) / 2)) * H**2 * a * ap * f
                          + (nn - (Dq - 2) / 2) * lap(If) / 2 - lap(f))
                first = (a + ap)**2 * ((Dq - 1) * y * fp + y**2 * fpp) / 2
                pr = (a * ap)**nn * (first + common)
                cor = (a * ap)**nn * (H**2 * first + common)
                rp = max(rel(lhs, pr, pt, xs) for pt in PTS)
                rc = max(rel(lhs, cor, pt, xs) for pt in PTS)
                line += f' n={nn}: pr {rp:.0e} H2 {rc:.0e};'
            print(line)


def part_c():
    print('== (c) a\'^2 d0^2 + a^2 d0\'^2 = P^2 - 2aa\' d0 d0\' - H aa\' P  (generic g) ==')
    Hs = sp.Symbol('H', positive=True)
    g = sp.Function('g')(eta, etap, sp.Symbol('r'))
    a, ap = -1 / (Hs * eta), -1 / (Hs * etap)
    P = lambda f: ap * sp.diff(f, eta) + a * sp.diff(f, etap)
    lhs = ap**2 * sp.diff(g, eta, 2) + a**2 * sp.diff(g, etap, 2)
    rhs = P(P(g)) - 2 * a * ap * sp.diff(g, eta, etap) - Hs * a * ap * P(g)
    print('  ', sp.simplify(lhs - rhs) == 0)


def part_d():
    print('== (d) paper route at D = 4, F = H^2/(4 pi^2 y) ==')
    xs, a, ap, y, d0, d0p, lap = setup(4)
    c = H**2 / (4 * sp.pi**2)
    F, IF, I2F = c / y, c * sp.log(y), c * (y * sp.log(y) - y)
    G = a * ap * F
    lhs = H**2 * (ap**2 * d0(d0(G)) + a**2 * d0p(d0p(G)))
    P = lambda f: ap * d0(f) + a * d0p(f)
    leib = 4 * H**4 * (a * ap)**3 * F + 2 * H**3 * (a * ap)**2 * P(F) + H**2 * a * ap * (ap**2 * d0(d0(F)) + a**2 * d0p(d0p(F)))
    route2 = -sp.Rational(3, 2) * H**2 * (a * ap)**2 * lap(IF) + a * ap * lap(lap(I2F)) / 4 + 2 * H**2 * (a * ap)**2 * lap(F)
    route1 = H**2 * a * ap * (a**2 + ap**2) * lap(F)
    inter_l = ap**2 * d0(d0(F)) + a**2 * d0p(d0p(F))
    inter_r = 2 * H**2 * (a * ap)**2 * F - sp.Rational(5, 2) * a * ap * lap(IF) + lap(lap(I2F)) / (4 * H**2) + 2 * a * ap * lap(F)
    for ip, pt in enumerate(PTS):
        print(f'  point {ip}: Leibniz {rel(lhs, leib, pt, xs):.1e}  route 2 {rel(lhs, route2, pt, xs):.1e}  '
              f'route 1 {rel(lhs, route1, pt, xs):.1e}  intermediate {rel(inter_l, inter_r, pt, xs):.1e}')


if __name__ == '__main__':
    part_ab()
    part_c()
    part_d()
