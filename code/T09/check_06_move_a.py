"""check_06_move_a.py -- A (115), (116) = B (148), (149), and B (150): moving a^n through Box, Box^2, Box d_0.

Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap (A (62)), a = -1/(H eta), d_0 a = H a^2.
Method (SymPy, exact, n and D symbolic): the identities are operator identities (exact Leibniz rule), so they are
tested on a generic smooth f(eta, x1, x2) (two spatial coordinates, Lap = d_x1^2 + d_x2^2; D enters through the
friction term only).  Since they hold for every smooth f they hold for delta^D(x - x') and its derivatives in the
distributional sense (apply the transpose to a test function).  Independent of the ansatz solver in derived.py,
whose coefficients are also compared.  Extra: numerical spot check with an explicit f and non-integer n, D (mpmath).
Expected: all True.
Runtime: about 2 s.
"""
import sympy as sp
import mpmath as mp
from printed_inputs import D, H
from printed_targets import P
import derived

n = derived.n
eta = sp.Symbol('eta', negative=True); x1, x2 = sp.symbols('x1 x2')
a = -1/(H*eta)
print('d_0 a == H a^2:', sp.simplify(sp.diff(a, eta) - H*a**2) == 0)
f = sp.Function('f')(eta, x1, x2)
lap = lambda g: sp.diff(g, x1, 2) + sp.diff(g, x2, 2)
box = lambda g: -a**-2*sp.diff(g, eta, 2) - (D - 2)*H*a**-1*sp.diff(g, eta) + a**-2*lap(g)
d0 = lambda g: sp.diff(g, eta)
zero = lambda e: sp.simplify(sp.powsimp(sp.expand(e/a**n), force=True)) == 0
p = P['115']
r115 = a**n*box(f) + p['H^2 a^n']*H**2*a**n*f + p['H a^(n-1) d0']*H*a**(n - 1)*d0(f)
print('(115)/(148) printed, generic f, symbolic n, D:', zero(box(a**n*f) - r115))
p = P['116']
r116 = (a**n*box(box(f)) + p['H^2 a^n Box']*H**2*a**n*box(f) + p['H a^(n-1) d0 Box']*H*a**(n - 1)*d0(box(f))
        + p['H^3 a^(n-1) d0']*H**3*a**(n - 1)*d0(f) + p['H^2 a^(n-2) Lap']*H**2*a**(n - 2)*lap(f) + p['H^4 a^n']*H**4*a**n*f)
print('(116)/(149) printed, generic f, symbolic n, D:', zero(box(box(a**n*f)) - r116))
p = P['150']
r150 = a**n*(box(d0(f)) + p['H^2 a^n d0']*H**2*d0(f) + p['H a^(n-1) d0^2']*H*a**-1*d0(d0(f)))
print('(150) printed, generic f, symbolic n, D:', zero(box(a**n*d0(f)) - r150))
# intermediate lemma used in the derivation: [Box, d_0] f = 2 H a Box f + (D-2) H^2 d_0 f
print('lemma Box d0 f = d0 Box f + 2 H a Box f + (D-2) H^2 d0 f:',
      sp.simplify(sp.expand(box(d0(f)) - d0(box(f)) - 2*H*a*box(f) - (D - 2)*H**2*d0(f))) == 0)
# compare with the ansatz solution in derived.py
r = derived.assemble()
cmp = lambda got, want: all(sp.simplify(g - w) == 0 for g, w in zip(got, want))
print('derived (115) coefficients equal printed:', cmp(r['115'], [1, P['115']['H^2 a^n'], P['115']['H a^(n-1) d0']]))
print('derived (116) coefficients equal printed:', cmp(r['116'], [1, P['116']['H^2 a^n Box'], P['116']['H a^(n-1) d0 Box'],
      P['116']['H^3 a^(n-1) d0'], P['116']['H^2 a^(n-2) Lap'], P['116']['H^4 a^n']]))
print('derived (150) coefficients equal printed:', cmp(r['150'], [1, P['150']['H^2 a^n d0'], P['150']['H a^(n-1) d0^2']]))
# numerical spot check, explicit f, non-integer n and D
vals = {n: sp.Rational(27, 10), D: sp.Rational(18, 5), H: sp.Rational(13, 10)}
fx = sp.exp(sp.Rational(3, 10)*eta)*sp.sin(x1 + 2*x2)*sp.cos(x1 - x2/3)
pt = {eta: sp.Rational(-7, 5), x1: sp.Rational(1, 3), x2: sp.Rational(-2, 7)}
mp.mp.dps = 30
for name, lhs, rhs in (('(115)', box(a**n*fx), r115.subs(f, fx)), ('(116)', box(box(a**n*fx)), r116.subs(f, fx)),
                       ('(150)', box(a**n*d0(fx)), r150.subs(f, fx))):
    L = sp.N(lhs.doit().subs(vals).subs(pt), 30); R = sp.N(rhs.doit().subs(vals).subs(pt), 30)
    print(f'numerical {name} at n=2.7, D=3.6: lhs = {sp.N(L, 15)}, rhs = {sp.N(R, 15)}, |diff| < 1e-25: {abs(L - R) < 1e-25}')
