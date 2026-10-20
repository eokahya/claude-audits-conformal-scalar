"""check_box_footnote.py -- the d'Alembertian (A.62) used in the operators, and footnote 1.

Purpose
    (i)  Check (62): Box = (1/sqrt(-g)) d_mu (sqrt(-g) g^{mu nu} d_nu) for
         g = a^2 eta, a = -1/(H eta), general D, equals
         -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 nabla^2 (input to (80)-(86)).
    (ii) Conformal weight of Box: under eta -> lam eta, x -> lam x (a -> a/lam)
         Box is invariant, so the eleven operators (80)-(90) all scale as lam^-4.
    (iii) Footnote 1: y ~ a^2 H^2 (x-x')^2 at coincidence; Euclidean power counting
         of int d^4x' y^-n near x' = x: log divergent for n = 2, convergent for n < 2;
         in D dimensions y^(-D/2) is the log-divergent power.

Method
    sympy, general D, test function phi(eta, x1) (one spatial coordinate is
    enough for the operator identity; nabla^2 = d_1^2 there plus the other
    directions, which enter identically).

Expected result
    residual 0 for (i), invariance for (ii), integral ~ -log(eps) for (iii).

Runtime
    seconds.
"""
import sympy as sp

D, H, lam = sp.symbols('D H lam', positive=True)
eta = sp.Symbol('eta', negative=True)
x1, eps, r = sp.symbols('x1 eps r', positive=True)
phi = sp.Function('phi')(eta, x1)
a = -1 / (H * eta)
sqrtg = a**D
box = (sp.diff(sqrtg * a**-2 * (-1) * sp.diff(phi, eta), eta) + sp.diff(sqrtg * a**-2 * sp.diff(phi, x1), x1)) / sqrtg
printed = -a**-2 * sp.diff(phi, eta, 2) - (D - 2) * H / a * sp.diff(phi, eta) + a**-2 * sp.diff(phi, x1, 2)
res = sp.simplify(box - printed)
print('(62) residual:', res)
assert res == 0

# (ii) weight of Box: apply to phi(eta/lam, x/lam) and compare with (Box phi)(eta/lam, x/lam)
E, X = sp.symbols('E X')
psi = sp.Function('psi')
f_scaled = psi(eta / lam, x1 / lam)
lhs = (-a**-2 * sp.diff(f_scaled, eta, 2) - (D - 2) * H / a * sp.diff(f_scaled, eta) + a**-2 * sp.diff(f_scaled, x1, 2))
aE = -1 / (H * E)
boxpsi = (-aE**-2 * sp.diff(psi(E, X), E, 2) - (D - 2) * H / aE * sp.diff(psi(E, X), E) + aE**-2 * sp.diff(psi(E, X), X, 2))
rhs = boxpsi.subs({E: eta / lam, X: x1 / lam})
res2 = sp.simplify((lhs - rhs).doit())
print('Box conformal-weight residual (0 = Box invariant):', res2)
assert res2 == 0

# (iii) footnote 1: radial integral of r^3 * r^(-2n) near 0 (4D Euclidean power counting)
for n in (sp.Rational(3, 2), 2, sp.Rational(5, 2)):
    I = sp.integrate(r**3 * r**(-2 * n), (r, eps, 1))
    print('n = %s:  int_eps^1 r^3 r^(-2n) dr = %s' % (n, sp.simplify(I)))
Dg = sp.Symbol('Dg', positive=True)
print('D dims, y^(-D/2):', sp.simplify(sp.integrate(r**(Dg - 1) * r**(-Dg), (r, eps, 1))))
print('PASS')
