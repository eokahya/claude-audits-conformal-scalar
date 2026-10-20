"""check_04_alpha_example.py -- the alpha example (120)-(122) of Paper A, re-derived independently of derived.py.

Paper A = arXiv:1409.7753v2, p. 16.  Inputs: Table IX Total (p. 22), (80), the nonlocal part of (112) (p. 13).

Steps
  (120) (aa')^(D/2-1) alpha f_alpha = (aa')^(D/2+1) Box^2 f_alpha, f_alpha = c(D) (1/y)^(D-2) - (3H^4/32pi^4)/y,
        c(D) = -(D+2)(D+4) H^(2D-4) Gamma(D/2-1)^2 / (128 (D-2)(D+1) pi^D).
  (121) insert the nonlocal part of (112) at D = 4, x = y/4:
        (1/y)^(D-2) -> -(1/16)(Box/H^2)(ln x/x) + (1/8)(ln x/x) - (1/16)(1/x).
  (122) collect: coefficients of (H^2/pi^4)(aa')^3 Box^3 [.] and (H^4/pi^4)(aa')^3 Box^2 [.].
Also: (a) the alpha contribution in Table IV units (kappa_tilde^2 H^4/(4pi)^4): 3/5 ln x/x to (aa')^3 Box^3/H^2
and -6/5 ln x/x - 27/(5x) to (aa')^3 Box^2; (b) a pointwise D = 4 check of the alpha piece alone,
L^2 f_alpha = L^3 g_1^alpha + L^2 g_2^alpha with L = Box/H^2 on functions of y.
Expected: zero differences with the printed (121)/(122); (a) as stated; (b) residual 0.  Runtime: < 2 s.
"""
import sympy as sp

R = sp.Rational
D = sp.Symbol('D')
y = sp.Symbol('y', positive=True)
x = sp.Symbol('x', positive=True)
lx = sp.log(x)

c = -(D + 2)*(D + 4)*sp.gamma(D/2 - 1)**2/(128*(D - 2)*(D + 1))     # units H^(2D-4)/pi^D
c4 = sp.simplify(c.subs(D, 4))
d = -R(3, 32)                                                         # units H^4/pi^4
print('== (120)-(121) ==')
print('  c(4) =', c4, ' (printed (121) uses -(3/80) H^4/pi^4)')
# NL(112) at D = 4 in x: {1: -(16/256) ln x/x, 0: (32/256) ln x/x - (16/256)/x}
nl = {1: -R(16, 256)*lx/x, 0: R(32, 256)*lx/x - R(16, 256)/x}
# (aa')^3 Box^2 acting: row (Box^3/H^2) gets c4*nl[1]; row Box^2 gets c4*nl[0] + d/(4x)
row3 = sp.expand(c4*nl[1])              # coefficient of (H^2/pi^4)(aa')^3 Box^3 [.]
row2 = sp.expand(c4*nl[0] + d/(4*x))    # coefficient of (H^4/pi^4)(aa')^3 Box^2 [.]
p122_3 = R(3, 1280)*lx/x
p122_2 = -R(3, 640)*(lx/x + R(9, 2)/x)
print('== (122) ==')
print('  (aa\')^3 Box^3 coefficient [H^2/pi^4]:', row3, '  printed:', p122_3, '  diff:', sp.simplify(row3 - p122_3))
print('  (aa\')^3 Box^2 coefficient [H^4/pi^4]:', row2, '  printed:', sp.expand(p122_2), '  diff:', sp.simplify(row2 - p122_2))
print('== (a) Table IV units (x 256) ==')
print('  (aa\')^3 Box^3/H^2:', sp.expand(256*row3), ';  (aa\')^3 Box^2:', sp.expand(256*row2))
print('== (b) pointwise D = 4 check of the alpha piece ==')
L = lambda f: sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))
lhs = L(L(c4*y**-2 + d/y))
G3, G2 = row3.subs(x, y/4), row2.subs(x, y/4)
rhs = L(L(L(G3))) + L(L(G2))
print('  residual:', sp.simplify(lhs - rhs))
