"""check_05_flat_analogue.py -- residues of the delta terms of A (111)-(114) = B (144)-(147) against the flat
(Euclidean, dimensionally continued) analogue, exact in D with a Gaussian test function.

Facts used (Euclidean R^D, phi = exp(-r^2)):
  <r^(-2p), phi> = Omega_D Gamma(D/2 - p)/2 (analytic continuation in D),  Omega_D = 2 pi^(D/2)/Gamma(D/2),
  Lap r^(-2p) = 2p(2p+2-D) r^(-2p-2),  Lap phi = (4r^2 - 2D) phi,  Lap r^(2-D) = -(D-2) Omega_D delta,
  Lap phi(0) = -2D,  Lap^2 phi(0) = 4D(D+2).
Checks:
  (a) exact flat analogue of the add-zero step (A (110)):
      r^(-2(D-2)) = [Lap(r^(-2(D-3)) - r^(2-D)) - (D-2) Omega_D delta]/(2(D-3)(D-4)), both sides on phi, all D;
  (b) exact: r^(-2(D-1)) = Lap r^(-2(D-2))/(2(D-2)^2) and r^(-2D) = Lap r^(-2(D-1))/(2D(D-1)) on phi;
  (c) pole residues at D = 4: <r^(-2(D-2)),phi>, <r^(-2(D-1)),phi>, <r^(-2D),phi> versus the flat limit of the
      leading local terms of (112)-(114):  near coincidence (1/y)^m -> (aH)^(-2m)(dx^2)^(-m), Box -> a^-2 d^2,
      and Lorentzian delta coefficients c_L map to Euclidean ones by c_E = i c_L (Wick rotation, d^Dx_L = -i d^Dx_E,
      fixed by Lap r^(2-D) = -(D-2)Omega_D delta  <->  d^2 (dx^2)^(1-D/2) = +i (D-2) Omega_D delta).
      Leading (D -> 4) local terms of the derived (112), (113), (114):  K 16(D-2), K 8/(D-2) B, K 4/((D-2)(D-1)D) B^2,
      K = i H^-D pi^(D/2)/((D-4)(D-3)Gamma(D/2)4^(D/2)).  The printed A (114) B^2 coefficient (Box^2/H^2) cannot
      be compared because it has the wrong dimension (an extra H^2).
Expected: all True.  Only the highest-derivative local term of each identity is tested by (c).
Runtime: about 1 s.
"""
import sympy as sp
from printed_inputs import D, H, B
import derived

e = sp.Symbol('epsilon')
Om = 2*sp.pi**(D/2)/sp.gamma(D/2)
mom = lambda p: Om*sp.gamma(D/2 - p)/2                         # <r^-2p, phi>
lapmom = lambda p: 4*mom(p - 1) - 2*D*mom(p)                     # <r^-2p, Lap phi> = <Lap r^-2p, phi>
same = lambda u, v: sp.simplify(sp.gammasimp(u - v)) == 0
# (a)
lhs = mom(D - 2)
rhs = (lapmom(D - 3) - lapmom(D/2 - 1) - (D - 2)*Om*1)/(2*(D - 3)*(D - 4))
print('(a) flat add-zero identity exact in D:', same(lhs, rhs))
print('    (check Lap r^(2-D) = -(D-2) Omega delta on phi: <r^(2-D), Lap phi> =', sp.simplify(sp.gammasimp(lapmom(D/2 - 1))), ' = -(D-2) Omega:',
      same(lapmom(D/2 - 1), -(D - 2)*Om), ')')
# (b)
print('(b) r^(-2(D-1)) = Lap r^(-2(D-2))/(2(D-2)^2):', same(mom(D - 1), lapmom(D - 2)/(2*(D - 2)**2)))
print('    r^(-2D) = Lap r^(-2(D-1))/(2D(D-1)):    ', same(mom(D), lapmom(D - 1)/(2*D*(D - 1))))
# (c) residues
res_flat = {m: sp.limit((D - 4)*mom(m), D, 4) for m in (D - 2, D - 1, D)}
K = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
r = derived.assemble(with_commutators=False)
lead = {'112': (r['112']['locP'], 0, D - 2), '113': (r['113']['locP'].coeff(B, 1), 1, D - 1), '114': (r['114']['locP'].coeff(B, 2), 2, D)}
testval = {0: sp.Integer(1), 1: -2*D, 2: 4*D*(D + 2)}                         # delta, Lap delta, Lap^2 delta on phi
for k, (coef, nB, m) in lead.items():
    # Lorentzian coefficient of (d^2)^nB delta in (dx^2)^(-m): K coef H^(-2 nB) a^(-D-2nB) times (aH)^(2m) -> D = 4 residue
    cL = sp.limit((D - 4)*K*coef*H**(-2*nB)*H**(2*m.subs(D, 4)), D, 4)   # a-powers cancel at D = 4: a^(-4-2nB) a^(2m)
    cE = sp.I*cL
    pred = sp.simplify(cE*testval[nB].subs(D, 4))
    print(f'(c) ({k}): residue of <r^(-2m),phi> = {sp.simplify(res_flat[m])},  from dS local term = {pred}:', sp.simplify(pred - res_flat[m]) == 0)
