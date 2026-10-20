"""check_02_extraction.py -- Paper A (106)-(109) = Paper B (139)-(142): extraction of Box from (4/y)^q.

Method (SymPy, exact, D symbolic): with L = (4y - y^2) d^2/dy^2 + D(2 - y) d/dy (derived in check_01),
  general formula  L[z^q] = q[(4(q+1) - 2D)/y + (D - q - 1)] z^q,  z = 4/y,
then solve for z^(q+1) with q = D-1, D-2, D-3; q = D/2-1 gives the zero (109) with the delta term of (105).
The pointwise identities are verified directly (independently of the solver in derived.py) and the
coefficients compared with the printed ones.  The residues (no delta term in (106)-(108)) are from check_01 (e).
Expected: all True.
Runtime: < 5 s.
"""
import sympy as sp
from printed_inputs import D, H
from printed_targets import P
import derived

Y = derived.Y
L = lambda f: sp.expand((4*Y - Y**2)*sp.diff(f, Y, 2) + D*(2 - Y)*sp.diff(f, Y))
z = lambda q: (4/Y)**q
q = sp.Symbol('q')
print('general L[z^q] formula:', sp.simplify(sp.powsimp(L(z(q)) - q*((4*(q + 1) - 2*D)/Y + (D - q - 1))*z(q), force=True)) == 0)
chk = lambda e: sp.simplify(sp.powsimp(sp.expand(e), force=True)) == 0
print('(106) pointwise z^D - 2/((D-1)D) L z^(D-1) == 0:', chk(z(D) - P['106']['c']*L(z(D - 1))))
print('(107) pointwise:', chk(z(D - 1) - P['107']['c1']*L(z(D - 2)) - P['107']['c2']*z(D - 2)))
print('(108) pointwise:', chk(z(D - 2) - P['108']['c1']*L(z(D - 3)) - P['108']['c2']*z(D - 3)))
print('(109) pointwise part: L z^(D/2-1) - D/2(D/2-1) z^(D/2-1) == 0:', chk(L(z(D/2 - 1)) - P['109']['beta']*z(D/2 - 1)))
res = derived.assemble(with_commutators=False)
print('derived (106) c =', res['106']['c'], ' remainder =', res['106']['remainder'], ' printed match:', sp.simplify(res['106']['c'] - P['106']['c']) == 0)
for k in ('107', '108'):
    print(f'derived ({k}) =', res[k], ' printed match:', all(sp.simplify(res[k][c] - P[k][c]) == 0 for c in ('c1', 'c2')))
# (109) delta: residue of y^(D/2-2) z^(D/2-1) is 4^(D/2-1); times Cres, divided by H^2
cd = sp.gammasimp(4**(D/2 - 1)*res['Cres']/H**2)
print('(109) delta coeff 4^(D/2-1) Cres/H^2 == (4pi)^(D/2) H^-D/Gamma(D/2-1):', sp.simplify(sp.gammasimp(cd - P['109']['cdelta'])) == 0,
      '; assemble():', sp.simplify(sp.gammasimp(res['109']['cdelta'] - P['109']['cdelta'])) == 0)
