"""check_04_pointwise_D4.py -- pointwise test (x != x', D = 4) of the nonlocal parts of A (112)-(114) = B (145)-(147).

At D = 4 and y != 0 the delta terms vanish, Box/H^2 acts as L4 = (4y - y^2) d^2/dy^2 + 4(2 - y) d/dy, and the
nonlocal parts 4^-4 Q(L4; Lg, Z) must reproduce (1/y)^2, (1/y)^3, (1/y)^4 exactly.
Method: (a) SymPy exact, on the derived and the printed Q; (b) mpmath numerical, independent derivative
implementation (mpmath.diff, 30 digits) at sample points y = 0.37, 1.9, 3.3 (spacelike and timelike-type values),
nested L4 evaluated by numerical differentiation of the nested functions.
Diagnostic variant: the printed (114) with the signs of the B^2 group and of the last group flipped (a variant that
reproduces a bookkeeping of Table IV of Paper A reported in the structural map) is also tested.
Expected: derived Q112, Q113, Q114 -> 1/y^2, 1/y^3, 1/y^4 (True); printed Q112, Q113 True; printed Q114 False
(and the variant False).
Runtime: about 2 s.
"""
import sympy as sp
import mpmath as mp
from printed_inputs import B, Lg, Z
from printed_targets import P
import derived

y = sp.Symbol('y', positive=True)
L4 = lambda f: sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))
FUN = {Lg: 4/y*sp.log(y/4), Z: 4/y}


def evaluate(Q):
    Q = sp.expand(Q); tot = 0
    for k in range(0, 4):
        part = Q.coeff(B, k) if k else Q.subs(B, 0)
        for s, fn in FUN.items():
            c = part.coeff(s)
            g = fn
            for _ in range(k):
                g = L4(g)
            tot += c*g
    return sp.simplify(tot/4**4)


r = derived.assemble(with_commutators=False)
variant = -(sp.Rational(1, 12)*B**3*Lg - B**2*(Lg/3 - Z/12) + Lg/3 - Z/6)
cases = [('derived (112)', r['112']['nonlocQ'], 2), ('derived (113)', r['113']['nonlocQ'], 3), ('derived (114)', r['114']['nonlocQ'], 4),
         ('printed (112)', P['112']['nonlocQ'], 2), ('printed (113)', P['113']['nonlocQ'], 3), ('printed (114)=(147)', P['114A']['nonlocQ'], 4),
         ('variant (114) sign-flipped', variant, 4)]
print('(a) SymPy exact')
for name, Q, p in cases:
    v = evaluate(Q)
    ok = sp.simplify(v - y**-p) == 0
    print(f'  {name:28s} -> (1/y)^{p}: {ok}' + ('' if ok else f'   residual = {sp.simplify(v - y**-p)}'))

print('(b) mpmath numerical (independent differentiation)')
mp.mp.dps = 30
fL = lambda t: 4/t*mp.log(t/4)
fZ = lambda t: 4/t


def L4n(fn):
    return lambda t: (4*t - t**2)*mp.diff(fn, t, 2) + 4*(2 - t)*mp.diff(fn, t)


def nest(fn, k):
    for _ in range(k):
        fn = L4n(fn)
    return fn


def evaln(Q, t):
    Q = sp.expand(Q); tot = mp.mpf(0)
    for k in range(0, 4):
        part = Q.coeff(B, k) if k else Q.subs(B, 0)
        for s, fn in ((Lg, fL), (Z, fZ)):
            c = part.coeff(s)
            if c != 0:
                tot += mp.mpf(sp.Rational(c).p)/sp.Rational(c).q*nest(fn, k)(t)
    return tot/4**4


for name, Q, p in cases:
    errs = [abs(evaln(Q, mp.mpf(t)) - mp.mpf(t)**-p)/mp.mpf(t)**-p for t in ('0.37', '1.9', '3.3')]
    print(f'  {name:28s} max relative error = {mp.nstr(max(errs), 3)}')
