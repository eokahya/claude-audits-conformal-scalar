"""check_01_localization.py -- T26 check of the localization inputs as they are used for Table X.

Equations checked (Paper B, arXiv:1704.05880v3): (55), (139)-(147) (nonlocal parts only).
  (A) The de Sitter d'Alembertian (55), Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap, acting on a function of
      y = a a' H^2 (r^2 - (eta - eta')^2) in explicit conformal coordinates equals the y-form used in (138),
      H^2[(4y - y^2) g'' + D(2 - y) g'], for D = 4 and D = 5 (exact, sympy; test functions y^s and ln(y)/y).
  (B) At D = 4 and x != x', the printed nonlocal parts of (145) and (146) reproduce (1/y)^2 and (1/y)^3 pointwise,
      and the recomposition NL_0 = Bx NL_1/24 from (139)+(146) reproduces (1/y)^4; the printed (147) does not
      (its ln(x)/x content is non-zero).  Exact (sympy), with Bx f = (4y - y^2) f'' + 4(2 - y) f'.
  (C) The finite nonlocal terms of (144) are the D -> 4 limits of the terms of (143) (series in D - 4), and the
      1/y forms (145), (146) follow from (144) and (140) by algebra (exact).
Method: symbolic.  Expected: every line ends in True (the (147) line prints its non-zero residual on purpose).
Runtime: ~3 s.
"""
import sympy as sp
from printed_inputs import NONLOCAL_PRINTED, at4

D, H, s = sp.symbols('D H s', positive=True)
eta, etap, r, y = sp.symbols('eta etap r y', positive=True)

print('== (A) Box of (55) on functions of y: explicit coordinates vs y-form ==')
a_, ap_ = -1/(H*eta), -1/(H*etap)
Y = a_*ap_*H**2*(r**2 - (eta - etap)**2)
for Dv in (4, 5):
    for name, g in (('y^s', lambda u: u**s), ('ln(y)/y', lambda u: sp.log(u)/u)):
        f = g(Y)
        box = (-a_**-2*sp.diff(f, eta, 2) - (Dv - 2)*H/a_*sp.diff(f, eta)
               + a_**-2*(sp.diff(f, r, 2) + (Dv - 2)/r*sp.diff(f, r)))
        u = sp.Symbol('u', positive=True)
        gu = g(u)
        yform = (H**2*((4*u - u**2)*sp.diff(gu, u, 2) + Dv*(2 - u)*sp.diff(gu, u))).subs(u, Y)
        diff = sp.simplify(sp.expand(sp.expand_log(box - yform, force=True)))
        print('  D = %d, g = %-8s: Box g(y) - H^2[(4y-y^2)g\'\' + D(2-y)g\'] = 0 :' % (Dv, name), diff == 0)

print('== (B) pointwise reproduction of the powers at D = 4 (units: x 256) ==')
Bx = lambda f: sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))
L = (4/y)*sp.log(y/4)
W = 4/y


def apply_rep(rep):
    tot = 0
    for j, g in rep.items():
        h = g
        for _ in range(j):
            h = Bx(h)
        tot += h
    return sp.simplify(sp.expand(sp.expand_log(tot, force=True)))


rep = {}
for k in (2, 1, 0):
    rep[k] = {j: 256*(at4(cl)*L + at4(co)*W) for j, (cl, co) in NONLOCAL_PRINTED[k].items()}
targets = {2: 256/y**2, 1: 256/y**3, 0: 256/y**4}
for k, name in ((2, '(145)'), (1, '(146)')):
    res = sp.simplify(apply_rep(rep[k]) - targets[k])
    print('  %s nonlocal part at D=4 reproduces (1/y)^%d pointwise:' % (name, 4 - k), res == 0)
rec0 = {j + 1: g/24 for j, g in rep[1].items()}
print('  (139)+(146) recomposed NL_0 reproduces (1/y)^4 pointwise:', sp.simplify(apply_rep(rec0) - targets[0]) == 0)
res147 = sp.simplify(apply_rep(rep[0]) - targets[0])
print('  printed (147) nonlocal part - 256/y^4 =', sp.factor(res147), '  (non-zero: printed (147) is not a pointwise identity)')
lc = sp.limit(sp.simplify(res147*y/(4*sp.log(y))), y, sp.oo)
print('  ln(x)/x content of the printed (147) residual (coefficient of 4 ln(y)/y as y -> oo):', lc)
pairs = {k: {j: (256*at4(cl), 256*at4(co)) for j, (cl, co) in NONLOCAL_PRINTED[k].items()} for k in (0, 1)}
rec_pairs = {j + 1: (cl/24, co/24) for j, (cl, co) in pairs[1].items()}
print('  NL_0 at D=4, x 256, as {Bx power j: (coef of L, coef of W)}:')
print('     printed (147)          :', dict(sorted(pairs[0].items())))
print('     recomposed (139)+(146) :', dict(sorted(rec_pairs.items())))
print('  Lemma used for the ln(x)/x-content test: Bx^n L - 2^n L is free of logarithms (n = 1..4):',
      all(sp.expand(sp.expand_log(apply_rep({n: L}) - 2**n*L, force=True)).has(sp.log) is False for n in range(1, 5)))

print('== (C) D -> 4 limits of the terms of (143) and the 1/y forms ==')
e = sp.Symbol('e')                      # e = D - 4
Dm = 4 + e
t1 = 2/((Dm - 4)*(Dm - 3))*((4/y)**(Dm - 3) - (4/y)**(Dm/2 - 1))            # multiplies Box/H^2 in (143)
t2 = -4/(Dm - 4)*((4/y)**(Dm - 3) - Dm*(Dm - 2)/(8*(Dm - 3))*(4/y)**(Dm/2 - 1))
l1 = sp.simplify(sp.series(t1, e, 0, 1).removeO())
l2 = sp.simplify(sp.series(t2, e, 0, 1).removeO())
print('  lim (143) Box-bracket = -(4/y)ln(y/4) :', sp.simplify(sp.expand_log(l1 + L, force=True)) == 0)
print('  lim (143) other bracket = 2(4/y)ln(y/4) - 4/y :', sp.simplify(sp.expand_log(l2 - 2*L + W, force=True)) == 0)
# (145) = 4^(2-D) x (144): nonlocal coefficients -16/4^D, 32/4^D, -16/4^D
c145 = {1: (-sp.Integer(16)/4**D, 0), 0: (32/4**D, -16/4**D)}
print('  (145) nonlocal = 4^(2-D) x (144) nonlocal :',
      all(sp.simplify(c145[j][i] - NONLOCAL_PRINTED[2][j][i]) == 0 for j in (0, 1) for i in (0, 1)))
# (146) from (140) in 1/y form: (1/y)^(D-1) = (1/4)[2/(D-2)^2 Bx - 2/(D-2)] (1/y)^(D-2); at D = 4: (Bx/2 - 1)/4
n145 = {j: (at4(cl), at4(co)) for j, (cl, co) in NONLOCAL_PRINTED[2].items()}
comp = {}
for j, (cl, co) in n145.items():
    comp[j + 1] = (comp.get(j + 1, (0, 0))[0] + cl/8, comp.get(j + 1, (0, 0))[1] + co/8)
    comp[j] = (comp.get(j, (0, 0))[0] - cl/4, comp.get(j, (0, 0))[1] - co/4)
n146 = {j: (at4(cl), at4(co)) for j, (cl, co) in NONLOCAL_PRINTED[1].items()}
print('  (146) nonlocal at D=4 = (140) applied to (145) nonlocal :',
      all(sp.simplify(comp.get(j, (0, 0))[i] - n146.get(j, (0, 0))[i]) == 0 for j in range(3) for i in (0, 1)))
print('  (1/y)^(D-1) -> (1/y)^(D-2) factor (1/4)[2/(D-2)^2 Bx - 2/(D-2)] at D=4 =',
      sp.Rational(1, 4)*2/(4 - 2)**2, 'Bx', -sp.Rational(1, 4)*2/(4 - 2))
