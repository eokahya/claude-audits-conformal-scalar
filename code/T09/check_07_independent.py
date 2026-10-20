"""check_07_independent.py -- verifier's independent re-checks of T09 (routes different from checks 01-06).

Equations checked: A (105)/B (138) pointwise part and delta coefficient; the FULL local parts (including the
subleading local terms) of A (112)-(114) = B (145)-(147); the nonlocal part of A (114) = B (147).

Method (SymPy exact unless stated):
  (a) A (105) pointwise part in explicit Cartesian coordinates (eta, x_1..x_{D-1}) for integer D = 3, 4, 5, 6, with a
      non-power test function f(y) = y^(13/10) ln(1+y^2) + exp(-y/3), evaluated at random points with y > 0
      (no radial reduction, no elimination of r; compare check_01).
  (b) Exact conformal identity (Box - xi R)(a^(1-D/2) phi) = a^(-1-D/2) d^2 phi for a generic phi(eta, x1, x2),
      symbolic D, xi R = D(D-2)H^2/4.  With A (63), F(y) = (aa')^(1-D/2) i Delta_flat, and the flat Feynman
      normalization d^2 i Delta_flat = i delta^D, it gives (Box - xi R) F = i delta^D/a^D exactly, i.e. the delta
      coefficient of A (105) and A (109) (compare the near-coincidence argument of check_01 (d)).
  (c) D = 4 pole residues of the full local parts.  Pair both sides with a^D chi(x) d^Dx, chi generic.  Left side:
      (1/y)^m = (aa'H^2)^(-m) (Dx^2)^(-m) with the flat Lorentzian residues Res (Dx^2)^(2-D) = 2 pi^2 i delta,
      Res (Dx^2)^(1-D) = (i pi^2/4) d^2 delta, Res (Dx^2)^(-D) = (i pi^2/96) d^4 delta (from d^2 (Dx^2)^(-1) =
      4 pi^2 i delta^4 and d^2 (Dx^2)^(-p) = 2p(2p+2-D)(Dx^2)^(-p-1)).  Right side: P(Box/H^2) chi at x' times
      Res K = i pi^2/(16 H^4) (the transpose of Box w.r.t. d^Dx is a^D Box a^-D).  This tests every local term of
      (112)-(114), including the "-8" of (113) and the "-4/((D-1)D) Box/H^2" of (114), independently of the
      extraction chain.  Controls (terms dropped, printed A (114) Box^2/H^2) must fail.
  (d) Pointwise D = 4, x != x' test of the nonlocal parts by rational algebra in the basis z^q, z^q ln z (z = 4/y),
      using L4 z^q = q(q-1) z^(q+1) + q(3-q) z^q and its q-derivative for z^q ln z (no symbolic or numerical
      differentiation).  Then the general solution of "4^-D-normalized combination of B^k Lg, B^k Z (k <= 3)
      reproduces (1/y)^4 pointwise": the Lg coefficients are unique; the Z coefficients are fixed up to
      P(B)(B-2)Z, which is purely local at D = 4 (B Z = 2Z + delta term).  Membership of the derived and printed forms.
Expected: (a) relative differences <= 1e-30 (exact zeros at these rational points); (b) True (all three lines);
(c) True, True, True, then False for the printed A (114) and the
two controls; (d) printed (112), (113) and derived (114') give 0, printed (114) a nonzero residual; solution space
{a0: 0, a1: 1/3, a2: -1/3, a3: 1/12, b0: -2 b1 - 4 b2 - 8 b3}; derived (114') in it, printed (114) not.
Runtime: about 4 s.
"""
import random
import time
from fractions import Fraction as F
import sympy as sp
from printed_targets import P
from printed_inputs import B as Bs, Lg as Lgs, Z as Zs

t0 = time.time()
# ------------------------------------------------------------------ (a)
print('(a) A (105) pointwise part, Cartesian coordinates, integer D, generic f')
random.seed(7)
Hn = sp.Rational(13, 10)
for Dn in (3, 4, 5, 6):
    eta, etp = sp.symbols('eta etap')
    xs = sp.symbols('x1:%d' % Dn)
    xps = [sp.Rational(random.randint(-9, 9), 7) for _ in xs]
    a = -1/(Hn*eta); ap = -1/(Hn*etp)
    y = a*ap*Hn**2*(sum((xi - xpi)**2 for xi, xpi in zip(xs, xps)) - (eta - etp)**2)
    Y = sp.Symbol('Y')
    fY = Y**sp.Rational(13, 10)*sp.log(1 + Y**2) + sp.exp(-Y/3)
    f = fY.subs(Y, y)
    box = -a**-2*sp.diff(f, eta, 2) - (Dn - 2)*Hn/a*sp.diff(f, eta) + a**-2*sum(sp.diff(f, xi, 2) for xi in xs)
    rhs = Hn**2*((4*Y - Y**2)*sp.diff(fY, Y, 2) + Dn*(2 - Y)*sp.diff(fY, Y))
    worst, used = 0, 0
    for trial in range(4):
        pt = {eta: -sp.Rational(random.randint(5, 30), 10), etp: -sp.Rational(random.randint(5, 30), 10)}
        pt.update({xi: sp.Rational(random.randint(-20, 20), 9) for xi in xs})
        yv = y.subs(pt)
        if yv <= 0:
            continue
        lv = sp.N(box.subs(pt), 40); rv = sp.N(rhs.subs(Y, yv), 40)
        worst = max(worst, abs((lv - rv)/rv)); used += 1
    print(f'    D = {Dn}: {used} points, max relative difference = {sp.N(worst, 3)}')
# ------------------------------------------------------------------ (b)
D = sp.Symbol('D'); H = sp.Symbol('H', positive=True)
eta, x1, x2 = sp.symbols('eta x1 x2')
a = -1/(H*eta)
lap = lambda g: sp.diff(g, x1, 2) + sp.diff(g, x2, 2)
boxD = lambda g: -a**-2*sp.diff(g, eta, 2) - (D - 2)*H/a*sp.diff(g, eta) + a**-2*lap(g)
phi = sp.Function('phi')(eta, x1, x2)
xiR = (D - 2)/(4*(D - 1))*D*(D - 1)*H**2
lhs = boxD(a**(1 - D/2)*phi) - xiR*a**(1 - D/2)*phi
rhs = a**(-1 - D/2)*(-sp.diff(phi, eta, 2) + lap(phi))
print('(b) (Box - xi R)(a^(1-D/2) phi) == a^(-1-D/2) d^2 phi (generic phi, symbolic D):',
      sp.simplify(sp.powsimp(sp.expand((lhs - rhs)*a**(1 + D/2)), force=True)) == 0)
NF = H**(D - 2)*sp.gamma(D/2 - 1)/(4*sp.pi)**(D/2)
# F = NF z^(D/2-1) = (aa')^(1-D/2) iDelta_flat, iDelta_flat = Gamma(D/2-1)/(4 pi^(D/2)) (Dx^2)^(1-D/2)  [A (63)]
# (positive symbols A = a, aprime = a' so that SymPy can combine the non-integer powers; a = -1/(H eta) > 0 for eta < 0)
Dx2, ap_, Apos = sp.symbols('Dx2 aprime A', positive=True)
ratio_fn = sp.simplify(sp.powsimp(sp.expand_power_base(
    NF*(4/((Apos*ap_*H**2)*Dx2))**(D/2 - 1)
    / ((Apos*ap_)**(1 - D/2)*sp.gamma(D/2 - 1)/(4*sp.pi**(D/2))*Dx2**(1 - D/2)), force=True), force=True))
same_fn = (ratio_fn == 1)
print('    A (34) F(y) == (aa\')^(1-D/2) x flat propagator (A (63)):', same_fn)
cdelta = sp.gammasimp(1/(NF*H**2))     # coefficient of i delta/a^D in Box/H^2 z^(D/2-1)
print('    => coefficient of i delta/a^D in (Box/H^2)(4/y)^(D/2-1) =', sp.simplify(cdelta), ' equals printed A (109):',
      sp.simplify(sp.gammasimp(cdelta - P['109']['cdelta'])) == 0)
print('    => (105) delta coefficient 4^(1-D/2) H^2 cdelta =', sp.simplify(sp.gammasimp(4**(1 - D/2)*H**2*cdelta)), ' equals printed:',
      sp.simplify(sp.gammasimp(4**(1 - D/2)*H**2*cdelta - P['105']['Cres'])) == 0)
# ------------------------------------------------------------------ (c)
print('(c) D = 4 pole residues of the full local parts (pairing with a^D chi d^Dx)')
chi = sp.Function('chi')(eta, x1, x2)
box4 = lambda g: -a**-2*sp.diff(g, eta, 2) - 2*H/a*sp.diff(g, eta) + a**-2*lap(g)
flat = lambda g: -sp.diff(g, eta, 2) + lap(g)
c0 = sp.limit((D - 4)*(sp.I*4*sp.pi**(D/2)/sp.gamma(D/2 - 1))/(2*(D - 3)*(D - 4)), D, 4)
c1 = c0/(2*(4 - 2)**2)
c2 = c1/(2*4*(4 - 1))
ResK = sp.limit((D - 4)*sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2)), D, 4)
print(f'    flat residues c0, c1, c2 = {c0}, {c1}, {c2};  Res K = {ResK}')


def lhs_res(m, k, c):
    g = a**(4 - m)*chi
    for _ in range(k):
        g = flat(g)
    return H**(-2*m)*a**(-m)*c*g


def rhs_res(poly):           # poly: SymPy polynomial in the formal symbol Bs (= Box/H^2) at D = 4, may contain H
    poly = sp.expand(poly); out = 0; g = chi
    for j in range(0, 4):
        out += poly.coeff(Bs, j)*g if j else poly.subs(Bs, 0)*g
        g = box4(g)/H**2
    return ResK*out


P112 = P['112']['locP'].subs(D, 4)
P113 = sp.expand(P['113']['locP'].subs(D, 4))
P147 = sp.expand(P['147B']['locP'].subs(D, 4))
P114A = sp.expand(P['114A']['locP'].subs(D, 4)).subs(sp.Symbol('H', positive=True), H)
cases = [('(112)=(145) printed local, K 16(D-2)', 2, 0, c0, P112),
         ('(113)=(146) printed local, K{8/(D-2)B - 8}', 3, 1, c1, P113),
         ('(147) printed local = derived (114\') local', 4, 2, c2, P147),
         ('(114) printed A local (Box^2/H^2)', 4, 2, c2, P114A),
         ('control: (113) without the -8', 3, 1, c1, P113 + 8),
         ('control: (147) without the B^1 term', 4, 2, c2, P147 - P147.coeff(Bs, 1)*Bs)]
for name, m, k, c, poly in cases:
    ok = sp.simplify(sp.expand(lhs_res(m, k, c) - rhs_res(poly))) == 0
    print(f'    {name:46s}: residues agree: {ok}')
# ------------------------------------------------------------------ (d)
print('(d) pointwise D = 4 test by rational algebra in the basis z^q, z^q ln z')


def L4(f):
    out = {}

    def add(key, v):
        out[key] = out.get(key, 0) + v
    for (q, j), c in f.items():
        if j == 0:
            add((q + 1, 0), c*q*(q - 1)); add((q, 0), c*q*(3 - q))
        else:
            add((q + 1, 0), c*(2*q - 1)); add((q + 1, 1), c*q*(q - 1)); add((q, 0), c*(3 - 2*q)); add((q, 1), c*q*(3 - q))
    return {kk: v for kk, v in out.items() if v != 0}


BASE = {'Lg': {(1, 1): F(-1)}, 'Z': {(1, 0): F(1)}}     # Lg = (4/y) ln(y/4) = -z ln z, Z = z


def evaluate(Q):             # Q: SymPy polynomial in Bs with coefficients linear in Lgs, Zs; returns dict
    Q = sp.expand(Q); out = {}
    for k in range(0, 4):
        part = Q.coeff(Bs, k) if k else Q.subs(Bs, 0)
        for name, sym in (('Lg', Lgs), ('Z', Zs)):
            c = sp.Rational(part.coeff(sym))
            if c == 0:
                continue
            g = BASE[name]
            for _ in range(k):
                g = L4(g)
            for key, v in g.items():
                out[key] = out.get(key, 0) + F(int(c.p), int(c.q))*v
    return {kk: v for kk, v in out.items() if v != 0}


def show(f):
    return ' + '.join(f'({v}) z^{q}' + (' ln z' if j else '') for (q, j), v in sorted(f.items())) or '0'


Q114d = -(sp.Rational(1, 12)*Bs**3*Lgs - Bs**2*(Lgs/3 - Zs/12) + Bs*(Lgs/3 - Zs/6))   # derived (114'), inside 4^-D
for name, Q, p in (('printed (112)=(145)', P['112']['nonlocQ'], 2), ('printed (113)=(146)', P['113']['nonlocQ'], 3),
                   ('derived (114\')', Q114d, 4), ('printed (114)=(147)', P['147B']['nonlocQ'], 4)):
    res = evaluate(Q)
    tgt = (p, 0)
    res[tgt] = res.get(tgt, 0) - F(4**4, 4**p)
    res = {kk: v for kk, v in res.items() if v != 0}
    print(f'    4^4 x [{name:20s}] - 4^4 (1/y)^{p} = {show(res)}')
al = sp.symbols('a0:4'); be = sp.symbols('b0:4')
tot = {}
for k in range(4):
    for name, sym in (('Lg', al[k]), ('Z', be[k])):
        g = BASE[name]
        for _ in range(k):
            g = L4(g)
        for key, v in g.items():
            tot[key] = tot.get(key, 0) + sym*sp.Rational(v.numerator, v.denominator)
tot[(4, 0)] = tot.get((4, 0), 0) + 1          # nonlocal part written as -4^-D{sum}; require -{sum} = z^4
sol = sp.solve(list(tot.values()), list(al) + list(be), dict=True)
print('    general solution, nonlocal part = -4^-D{sum_k a_k B^k Lg + b_k B^k Z}:', sol)


def member(Q):
    Q = -sp.expand(Q)
    vals = {al[k]: (Q.coeff(Bs, k) if k else Q.subs(Bs, 0)).coeff(Lgs) for k in range(4)}
    vals.update({be[k]: (Q.coeff(Bs, k) if k else Q.subs(Bs, 0)).coeff(Zs) for k in range(4)})
    return all(sp.simplify(sp.sympify(lhs_).subs(vals) - sp.sympify(rhs_).subs(vals)) == 0 for lhs_, rhs_ in sol[0].items())


print('    derived (114\') in the solution set:', member(Q114d), ';  printed (114)=(147) in the solution set:', member(P['147B']['nonlocQ']))
print(f'runtime {time.time() - t0:.1f} s')
