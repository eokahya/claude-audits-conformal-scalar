"""check_localization.py -- T24: independent pointwise checks of the localization ingredients used for
Table VI of Paper B (arXiv:1704.05880v3): (139)-(141) and the nonlocal parts of (145)-(147).

All operators are applied in explicit coordinates by exact jets (jets.py), not by the y-ODE form.
  (A) Box f(y) in explicit coordinates equals H^2[(4y - y^2) f'' + D(2 - y) f'] (the pointwise part of
      (138)) for test functions, at D = 4 and at the non-integer D = 43/10 (formal radial continuation).
  (B) (139)-(141) pointwise at D = 43/10 and D = 37/10 (identities between powers, exact for x != x').
  (C) At D = 4 and x != x': (1/y)^2 = N2, (1/y)^3 = N1 and (1/y)^4 = N0 exactly, where N2, N1 are the
      printed nonlocal parts of (145), (146) at D = 4 and N0 the recomposition (139) o (146); the printed
      nonlocal part of (147) fails (it is not used for the kinetic Totals, which contain no (1/y)^D).
  (D) The "add zero" construction (143) away from coincidence at D = 4 + eps, eps = 10^-3, 10^-6, 10^-9:
      2/((D-4)(D-3)) Box/H^2 [(4/y)^(D-3) - (4/y)^(D/2-1)] - 4/(D-4)[(4/y)^(D-3) - D(D-2)/(8(D-3)) (4/y)^(D/2-1)]
      equals (4/y)^(D-2) pointwise (evaluated with 80 digits), and tends to the D = 4 nonlocal
      expression of (144) linearly in eps.
Expected: all differences 0 (exact) in (A)-(C) except the printed (147) line; in (D) the first
difference is 0 to 80 digits and the second is O(eps).  Runtime: about 5 s.
"""
import sympy as sp
import mpmath as mp
import printed_inputs as P
from jets import Point, Y, LY, as_ydict

R = sp.Rational
mp.mp.dps = 40


def boxY(fd, Dv, H):
    """y-ODE form applied to {k: c_k(Y)} with Ly = ln(Y/4): returns the same representation."""
    from jets import dY
    d1 = dY(fd)
    d2 = dY(d1)
    out = {}
    for k, c in d2.items():
        out[k] = out.get(k, 0) + H**2*(4*Y - Y**2)*c
    for k, c in d1.items():
        out[k] = out.get(k, 0) + H**2*Dv*(2 - Y)*c
    return {k: sp.simplify(v) for k, v in out.items()}


def val(fd, pt):
    return sp.expand(sum(sp.expand(c.subs(Y, pt.y0))*LY**k for k, c in fd.items()))


print("== (A) explicit-coordinate Box versus the y-ODE form (pointwise part of (138)) ==")
tests = {'y^-1': {0: 1/Y}, 'y^-2': {0: Y**-2}, 'y^-3': {0: Y**-3}, 'ln(y/4)/y': {1: 1/Y}, 'ln(y/4)': {1: sp.Integer(1)}}
for Dv in (4, R(43, 10)):
    pt = Point(-R(3, 2), -R(13, 4), 5, R(7, 10), N=2, Dim=Dv)
    for nm, fd in tests.items():
        ex = pt.op(pt.of_y(fd), 1, 0).value()
        od = val(boxY(fd, Dv, pt.H), pt)
        print(f"  D = {Dv}: {nm:10s}: explicit - ODE = {sp.simplify(ex - od)}")
    nm = 'y^-(D-2)'
    fd = {0: Y**(-(Dv - 2))}
    ex = pt.op(pt.of_y(fd), 1, 0).value()
    od = val(boxY(fd, Dv, pt.H), pt)
    print(f"  D = {Dv}: {nm:10s}: explicit - ODE = {sp.N(ex - od, 20)}")

print("== (B) (139)-(141) pointwise at non-integer D (explicit coordinates) ==")
for Dv in (R(43, 10), R(37, 10)):
    pt = Point(-R(5, 4), -R(11, 4), R(14, 3), R(13, 10), N=2, Dim=Dv)
    for nm, d in P.LOC_139_141.items():
        p = d['lhs_power'].subs(P.D, Dv)
        A, B = d['A'].subs(P.D, Dv), d['B'].subs(P.D, Dv)
        lhs = (4/pt.y0)**p
        g = pt.of_y({0: (4/Y)**(p - 1)})
        rhs = A*pt.op(g, 1, 0).value()/pt.H**2 + B*g.value()
        print(f"  D = {Dv}: {nm}: lhs - rhs = {sp.N(lhs - rhs, 25)}")

print("== (C) D = 4 nonlocal parts reproduce the powers pointwise ==")
N2 = {k: sp.expand(v.subs(P.D, 4)) for k, v in P.NL_145.items()}
N1 = {k: sp.expand(v.subs(P.D, 4)) for k, v in P.NL_146.items()}
N0p = {k: sp.expand(v.subs(P.D, 4)) for k, v in P.NL_147.items()}
N0r = {k + 1: sp.expand(R(1, 4)*R(2, 12)*v) for k, v in N1.items()}     # (139) at D=4: (1/y)^4 = (1/24) B (1/y)^3
for ip, (eta0, etap, r0, H) in enumerate([(-R(3, 2), -R(13, 4), 5, R(7, 10)), (-R(7, 4), -R(15, 4), R(23, 3), R(3, 2))]):
    pt = Point(eta0, etap, r0, H, N=6)
    for nm, Nd, pw in (('(145) N2 vs 1/y^2', N2, 2), ('(146) N1 vs 1/y^3', N1, 3),
                       ('(139)o(146) N0 vs 1/y^4', N0r, 4), ('printed (147) vs 1/y^4', N0p, 4)):
        tot = 0
        for k, coef in Nd.items():
            tot += pt.op(pt.of_y(as_ydict(coef, P.x, P.lnaa)), k, 0).value()/pt.H**(2*k)
        diff = sp.expand(tot - pt.y0**(-pw))
        print(f"  point {ip}: {nm:26s}: difference = {'0 (exact)' if diff == 0 else pt.numeric(diff, 15)}")

print("== (D) the add-zero construction (143) at D = 4 + eps, away from coincidence ==")
pt4 = Point(-R(3, 2), -R(13, 4), 5, R(7, 10), N=2, Dim=4)
y0 = pt4.y0
# D = 4 nonlocal value of (144): -B[(4/y) ln(y/4)] + 2 (4/y) ln(y/4) - 4/y  (explicit coordinates)
g = pt4.of_y({1: 4/Y})
lim = sp.expand(-pt4.op(g, 1, 0).value()/pt4.H**2 + 2*g.value() - 4/y0)
print(f"  D=4 nonlocal value of (144) at the point: {pt4.numeric(lim, 25)};  (4/y)^2 = {sp.N((4/y0)**2, 25)}")
for e in (R(1, 10**3), R(1, 10**6), R(1, 10**9)):
    Dv = 4 + e
    pt = Point(-R(3, 2), -R(13, 4), 5, R(7, 10), N=2, Dim=Dv)
    g1 = pt.of_y({0: (4/Y)**(Dv - 3) - (4/Y)**(Dv/2 - 1)})
    g2 = (4/y0)**(Dv - 3) - Dv*(Dv - 2)/(8*(Dv - 3))*(4/y0)**(Dv/2 - 1)
    comb = 2/((Dv - 4)*(Dv - 3))*pt.op(g1, 1, 0).value()/pt.H**2 - 4/(Dv - 4)*g2
    d1 = sp.N(sp.N(comb, 80) - sp.N((4/y0)**(Dv - 2), 80), 12)
    d2 = sp.N(sp.N(comb, 80) - sp.N(lim.subs(LY, sp.log(y0/4)), 80), 12)
    print(f"  eps = {e}: (143) combination - (4/y)^(D-2) = {d1};  combination - D=4 nonlocal value = {d2}")
