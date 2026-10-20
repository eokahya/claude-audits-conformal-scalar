"""check_01_localization_D4.py -- the localization identities (106)-(114) that T12 composes with the operators.

Paper A = arXiv:1409.7753v2, p. 13.  Independent of derived.py.

What is checked
  (A) the y-representation of the de Sitter Box (62) on functions of y,
        Box f(y) = H^2 [(4y - y^2) f'' + D (2 - y) f']   (x != x'),
      in explicit conformal coordinates at D = 4 and D = 5, for f = y^s with s = -7/3, at two spacelike points
      (40 digits).  This is the operator L used in (C).
  (B) exact-in-D pointwise forms of (106), (107), (108) (pure powers, symbolic D).
  (C) the D -> 4 limit of the nonlocal part of (110): it reproduces the nonlocal part of (111), hence (112)
      [series in e = D - 4, symbolic y].  Also the local coefficient of (111) from (110).
  (D) the decisive D = 4 pointwise test (x != x', where the local terms vanish):
        NL(112) = y^-2,  NL(113) = y^-3,  NL(114) = y^-4 ?
      for three versions of NL(114): recomposed from (106)+(113), printed, and printed with the Box^2/H^4 group
      and the last group sign-flipped ('flipped').  The residuals are printed.
  (E) the local part of (114) recomposed from (106) and the local part of (113), exact in D, compared with the
      printed local part (mass-dimension check of Box^2/H^2).
Expected result: (A) residuals ~1e-38; (B) three zeros; (C) zero differences; (D) zero for (112), (113) and the
recomposed (114), nonzero for the printed and the flipped (114); (E) recomposed = {4/((D-2)(D-1)D) Box^2/H^4,
-4/((D-1)D) Box/H^2}, i.e. the printed Box^2/H^2 lacks a factor 1/H^2.
Runtime: about 5 s.
"""
import sympy as sp
import mpmath as mp

R = sp.Rational
y = sp.Symbol('y', positive=True)
D = sp.Symbol('D')
e = sp.Symbol('e')


def Lop(f, Dv):
    """y-representation of Box/H^2 on f(y), pointwise (x != x')."""
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + Dv*(2 - y)*sp.diff(f, y))


print('== (A) Box f(y) = H^2[(4y-y^2)f\'\' + D(2-y)f\'] in explicit conformal coordinates ==')
mp.mp.dps = 40
s = R(-7, 3)
for Dv in (4, 5):
    nsp = Dv - 1
    eta, etap, H = sp.symbols('eta etap H', real=True)
    X = sp.symbols('x1:%d' % (nsp + 1), real=True)
    a = -1/(H*eta); ap_ = -1/(H*etap)
    r2 = sum(xi**2 for xi in X)                      # x' = (etap, 0)
    yy = a*ap_*H**2*(r2 - (eta - etap)**2)
    f = yy**s
    box = -a**-2*sp.diff(f, eta, 2) - (Dv - 2)*H/a*sp.diff(f, eta) + a**-2*sum(sp.diff(f, xi, 2) for xi in X)
    rhs = H**2*Lop(y**s, Dv).subs(y, yy)
    for pt in ({eta: R(-3, 4), etap: R(-11, 10), H: R(13, 10), **{xi: R(2*k + 3, 5) for k, xi in enumerate(X)}},
               {eta: R(-2, 1), etap: R(-1, 3), H: R(7, 10), **{xi: R(-(k + 5), 3) for k, xi in enumerate(X)}}):
        assert yy.subs(pt) > 0
        lv, rv = sp.N(box.subs(pt), 40), sp.N(rhs.subs(pt), 40)
        print(f"  D={Dv}: Box f = {sp.N(lv, 12)},  H^2 L f = {sp.N(rv, 12)},  rel. residual = {sp.N(abs(lv - rv)/abs(lv), 3)}")

print('== (B) exact-D pointwise extraction identities ==')
o = 4/y
r106 = sp.simplify(o**D - 2/((D - 1)*D)*Lop(o**(D - 1), D))
r107 = sp.simplify(o**(D - 1) - (2/(D - 2)**2*Lop(o**(D - 2), D) - 2/(D - 2)*o**(D - 2)))
r108 = sp.simplify(o**(D - 2) - (2/((D - 4)*(D - 3))*Lop(o**(D - 3), D) - 4/(D - 4)*o**(D - 3)))
r109 = sp.simplify(Lop(o**(D/2 - 1), D) - D/2*(D/2 - 1)*o**(D/2 - 1))
print('  (106) residual:', r106, ';  (107):', r107, ';  (108):', r108,
      ';  (109) pointwise part:', r109)

print('== (C) D -> 4 limit of the nonlocal part of (110) ==')
# (110): (4/y)^(D-2) = 2/((D-4)(D-3)) {delta-term + (Box/H^2)[(4/y)^(D-3) - (4/y)^(D/2-1)]}
#                      - 4/(D-4) {(4/y)^(D-3) - D(D-2)/(8(D-3)) (4/y)^(D/2-1)}
inner = (2/((D - 4)*(D - 3))*(o**(D - 3) - o**(D/2 - 1))).subs(D, 4 + e)
outer = (-4/(D - 4)*(o**(D - 3) - D*(D - 2)/(8*(D - 3))*o**(D/2 - 1))).subs(D, 4 + e)
inner0 = sp.simplify(sp.series(inner, e, 0, 1).removeO())
outer0 = sp.simplify(sp.series(outer, e, 0, 1).removeO())
g = o*sp.log(y/4)
print('  function acted on by Box/H^2 at D=4:', inner0, ';  minus (-(4/y)ln(y/4)):', sp.simplify(inner0 + g))
print('  remaining function at D=4:', sp.expand(outer0), ';  minus (2(4/y)ln(y/4) - 4/y):', sp.simplify(outer0 - (2*g - o)))
loc110 = 2/((D - 4)*(D - 3))*(4*sp.pi)**(D/2)/sp.gamma(D/2 - 1)
loc111 = (4*sp.pi)**(D/2)*(D - 2)/((D - 4)*(D - 3)*sp.gamma(D/2))
print('  local coefficient (110) vs (111):', sp.simplify(sp.gammasimp(loc110 - loc111)))

print('== (D) D = 4 pointwise tests of the nonlocal parts (x != x\') ==')
L4 = lambda f: Lop(f, 4)
def Ln(f, n):
    for _ in range(n):
        f = L4(f)
    return f
N112 = R(16, 256)*(-L4(g) + 2*g - o)
N113 = R(1, 256)*(-2*Ln(g, 2) + L4(8*g - 2*o) - 8*g + 4*o)
N114_rec = R(1, 24)*L4(N113)          # (106): (1/y)^D = (1/(2(D-1)D)) (Box/H^2)(1/y)^(D-1), 1/24 at D=4
N114_rec_explicit = R(1, 256)*(-R(1, 12)*Ln(g, 3) + Ln(R(1, 3)*g - R(1, 12)*o, 2) - R(1, 3)*L4(g) + R(1, 6)*L4(o))
N114_pr = -R(1, 256)*(R(1, 12)*Ln(g, 3) + Ln(R(1, 3)*g - R(1, 12)*o, 2) - R(1, 3)*g + R(1, 6)*o)
N114_fl = R(1, 256)*(-R(1, 12)*Ln(g, 3) + Ln(R(1, 3)*g - R(1, 12)*o, 2) - R(1, 3)*g + R(1, 6)*o)
print('  NL(112) - y^-2                 =', sp.simplify(N112 - y**-2))
print('  NL(113) - y^-3                 =', sp.simplify(N113 - y**-3))
print('  recomposed NL(114): explicit form - (1/24) L NL(113) =', sp.simplify(N114_rec_explicit - N114_rec))
print('  recomposed NL(114) - y^-4      =', sp.simplify(N114_rec - y**-4))
rp = sp.simplify(N114_pr - y**-4)
rf = sp.simplify(N114_fl - y**-4)
print('  printed NL(114) - y^-4         =', rp, ' at y=1:', sp.N(rp.subs(y, 1), 8))
print('  flipped NL(114) - y^-4         =', rf, ' at y=1:', sp.N(rf.subs(y, 1), 8))
print('  flipped - recomposed           =', sp.simplify(N114_fl - N114_rec),
      '  [= (1/256){-(1/3)(1 - L)g + (1/6)(1 - L)(4/y)}]')

print('== (E) local part of (114) recomposed from (106) and (113), exact in D ==')
# (1/y)^(D-1) local = P {8/(D-2) (Box/H^2) - 8} delta/a^D ;  (1/y)^D = (1/(2(D-1)D)) (Box/H^2) (1/y)^(D-1)
c = 1/(2*(D - 1)*D)
rec = {2: sp.factor(c*8/(D - 2)), 1: sp.factor(-c*8)}
print('  recomposed: P x {', rec[2], '(Box/H^2)^2 ,', rec[1], '(Box/H^2) } delta^D/a^D')
print('  printed   : P x {', 4/((D - 2)*(D - 1)*D), 'Box^2/H^2 ,', -4/((D - 1)*D), 'Box/H^2 } delta^D/a^D')
print('  coefficients equal:', sp.simplify(rec[2] - 4/((D - 2)*(D - 1)*D)) == 0, sp.simplify(rec[1] + 4/((D - 1)*D)) == 0,
      '; printed first term has mass dimension 2 instead of 0 (Box^2/H^2 vs Box^2/H^4)')
