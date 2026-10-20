"""check_01_box_on_y.py -- Paper A (105) = Paper B (138): Box acting on a function of y, with its delta term.

Equations checked: A (105)/B (138) (pointwise part and delta coefficient); consistency with A (34) (propagator).
Method (SymPy, exact, D symbolic):
  (a) apply the printed Box of A (62) to f(y(eta, r)), y = a a' H^2 (r^2 - (eta-eta')^2), with the Laplacian of a
      radial function in D-1 spatial dimensions, f'' (d_0 y)^2 etc. by the chain rule, and eliminate r in favour of y;
      the coefficients must be H^2 (4y - y^2) and H^2 D (2 - y)  [= KW07 (I.93)];
  (b) L[(4/y)^(D/2-1)] = xi R/H^2 (4/y)^(D/2-1), i.e. A (34) solves (Box - xi R) F = 0 away from y = 0;
  (c) the delta coefficient: with (Box - xi R) i Delta_cf = i delta^D/sqrt(-g) and i Delta_cf = NF (4/y)^(D/2-1),
      Box (4/y)^(D/2-1) contains i delta/(NF a^D); for f = c y^(1-D/2) this gives c * Cres * i delta/sqrt(-g);
  (d) cross-check of the delta normalization against the flat propagator (A (27),(63)): near coincidence
      y -> a^2 H^2 dx^2, Box -> a^-2 d^2, and d^2 (dx^2)^(1-D/2) = i 4 pi^(D/2)/Gamma(D/2-1) delta  (Feynman),
      whose Euclidean counterpart is Lap r^(2-D) = -(D-2) Omega_D delta, Omega_D = 2 pi^(D/2)/Gamma(D/2);
  (e) residue bookkeeping: y^(D/2-2) (4/y)^q is proportional to 1/y only for q = D/2-1 (generic D).
Expected: all lines True.
Runtime: < 5 s.
"""
import sympy as sp
from printed_inputs import D, H, INPUTS
from printed_targets import P
import derived

Y = derived.Y
L2, L1 = derived.derive_L(INPUTS)
print('(a) L2 == H^2(4y - y^2):', sp.simplify(L2 - H**2*(4*Y - Y**2)) == 0)
print('    L1 == H^2 D(2 - y): ', sp.simplify(L1 - H**2*D*(2 - Y)) == 0)
Lop = derived.make_Lop(L2, L1)
pF = INPUTS['pF']
print('(b) L[(4/y)^(D/2-1)] - D(D-2)/4 (4/y)^(D/2-1) == 0:',
      sp.simplify(sp.powsimp(Lop((4/Y)**pF) - INPUTS['xiR']/H**2*(4/Y)**pF, force=True)) == 0)
res = derived.assemble(with_commutators=False)
print('(c) Cres derived =', res['Cres'])
print('    equals printed 4 pi^(D/2) H^(2-D)/Gamma(D/2-1):', sp.simplify(sp.gammasimp(res['Cres'] - P['105']['Cres'])) == 0)
a = sp.Symbol('a', positive=True)
flat = a**-2*(4/(a**2*H**2))**(D/2 - 1)*sp.I*4*sp.pi**(D/2)/sp.gamma(D/2 - 1)     # Box (4/y)^(D/2-1) near coincidence
dS = sp.I/(INPUTS['NF']*a**D)
print('(d) flat-limit delta coefficient == i/(NF a^D):', sp.simplify(sp.powsimp(sp.gammasimp(flat/dS), force=True)) == 1)
OmD = 2*sp.pi**(D/2)/sp.gamma(D/2)
print('    (D-2) Omega_D == 4 pi^(D/2)/Gamma(D/2-1):', sp.simplify(sp.gammasimp((D - 2)*OmD - 4*sp.pi**(D/2)/sp.gamma(D/2 - 1))) == 0)
for q in (D, D - 1, D - 2, D - 3, D/2 - 1):
    e = sp.powsimp(sp.expand(Y**(D/2 - 2)*(4/Y)**q*Y), force=True)
    print(f'(e) q = {q}: y * y^(D/2-2)(4/y)^q =', sp.simplify(e), '  -> residue', 'nonzero' if not sp.simplify(e).has(Y) else '0 (generic D)')
