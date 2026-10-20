"""check_03_coords.py -- T26 global pointwise test of Table X in explicit conformal coordinates at D = 4.

Planned check of T26 (independent of the y-form of Box and of the a-structure splitting): at three spacelike pairs
(x, x') with x != x', compare
   LHS = cN * sum_X X_literal[f_X(D=4)] + Table II        (cN = +1)
   RHS = sum_rows (operator of the row)[coefficient function of the row],
where X_literal are the operators (90)-(100) at D = 4 exactly as printed (gamma3 = (aa')^2(a+a')^2 H^4 and
eps3 = (aa')(a+a')^2 H^2 Lap are NOT split), Box is the de Sitter d'Alembertian (55),
Box = -a^-2 d_eta^2 - (D-2) H a^-1 d_eta + a^-2 Lap, and Lap = d_r^2 + (2/r) d_r on functions of eta and
r = |x - x'| (the coefficient functions depend on x only through y, hence through eta and r).  f_X(D=4) is the
printed Total at D = 4: (H^4/pi^4)[c1(4)/y^3 + c2(4)/y^2 + e/y], i.e. 256 U [...] with U = H^4/(4 pi)^4.
All derivatives are taken by brute force (sympy) and evaluated with mpmath at 40 digits.

Rows tested: derived V0 (derived.py), the printed Table X of Paper B, C's Table III.
Expected: |LHS - RHS| / |LHS| ~ 1e-35 for the derived rows; O(1) for the printed tables.
This is a numerical check at sample points, not a proof.  Runtime: ~1-2 min.
"""
import random
import sympy as sp
import mpmath as mp
import printed_inputs as PI
import printed_targets as PT
import derived as DV

mp.mp.dps = 40
eta, r = sp.symbols('eta r', real=True)
etap, H = sp.symbols('etap H', positive=True)
a = -1/(H*eta)
ap = -1/(H*etap)
Dv = 4
yy = a*ap*H**2*(r**2 - (eta - etap)**2)
xx = yy/4


def lap(f):
    return sp.diff(f, r, 2) + 2/r*sp.diff(f, r)


def box(f):
    return -a**-2*sp.diff(f, eta, 2) - (Dv - 2)*H/a*sp.diff(f, eta) + a**-2*lap(f)


BASIS = {'lam': sp.log(xx)/xx, 'om': 1/xx, 'lnx': sp.log(xx), 'y1': 1/yy, 'y2': 1/yy**2, 'y3': 1/yy**3}
_cache = {}


def op_on(name, nb, nl):
    """Lap^nl Box^nb applied to a basis function (symbolic, cached)."""
    key = (name, nb, nl)
    if key not in _cache:
        if nb == 0 and nl == 0:
            _cache[key] = BASIS[name]
        elif nl > 0:
            _cache[key] = lap(op_on(name, nb, nl - 1))
        else:
            _cache[key] = box(op_on(name, nb - 1, 0))
    return _cache[key]


Ls, Ws = sp.symbols('Ls Ws')


def decompose(g):
    """g(x) = c_lam ln(x)/x + c_om/x + c_lnx ln(x)  ->  {'lam': c, 'om': c, 'lnx': c}."""
    c = DV.coeffs(g)
    bad = set(c) - {'lam', 'om', 'lnx'}
    if bad:
        raise ValueError('unexpected monomials %s' % bad)
    return c


ASTR = {k: v.subs({PI.a: a, PI.ap: ap}) for k, v in PI.ASTRUCT.items()}


def rows_terms(rows):
    """List of (prefactor expr, basis, nb, nl, numeric coefficient) for RHS = sum of rows."""
    out = []
    for (astr, nb, nl), g in rows.items():
        pre = ASTR[astr]*H**(4 - 2*nb - 2*nl)
        for name, c in decompose(g).items():
            out.append((pre, name, nb, nl, c))
    return out


def lhs_terms(cN=1):
    out = []
    for X in PI.ORDER_X:
        t = PI.TOTALS[X]
        pref, nb, nl, hp = PI.OPERATORS_LITERAL[X]
        pre = pref.subs({PI.a: a, PI.ap: ap, PI.D: Dv})*H**hp
        for name, c in (('y3', 256*PI.at4(t['c1'])), ('y2', 256*PI.at4(t['c2'])), ('y1', 256*sp.sympify(t['e']))):
            if c != 0:
                out.append((pre, name, nb, nl, cN*c))
    for (astr, nb, nl), g in PI.TABLE_II.items():
        pre = ASTR[astr]*H**(4 - 2*nb - 2*nl)
        for name, c in decompose(g).items():
            out.append((pre, name, nb, nl, c))
    return out


def evaluate(terms, pt):
    tot = mp.mpf(0)
    for pre, name, nb, nl, c in terms:
        val = sp.N((pre*op_on(name, nb, nl)).subs(pt), 45)
        tot += mp.mpf(sp.Rational(c).p)/mp.mpf(sp.Rational(c).q)*mp.mpf(str(val))
    return tot


random.seed(26)
points = []
while len(points) < 3:
    e1 = sp.Rational(-random.randint(50, 200), 100)
    e2 = sp.Rational(-random.randint(50, 200), 100)
    rr = abs(e1 - e2) + sp.Rational(random.randint(10, 150), 100)
    points.append({eta: e1, etap: e2, r: rr, H: sp.Rational(73, 100)})

V0 = DV.assemble()['rows']
L = lhs_terms(1)
print('== explicit-coordinate test at D = 4 (literal operators (90)-(100), Box of (55)), 40 digits ==')
for i, pt in enumerate(points, 1):
    yv = sp.N(yy.subs(pt), 20)
    lhs = evaluate(L, pt)
    line = '  point %d: eta=%s, eta\'=%s, r=%s, H=%s, y=%s, LHS/U = %s' % (
        i, pt[eta], pt[etap], pt[r], pt[H], yv, mp.nstr(lhs, 15))
    print(line)
    for name, rows in (('derived V0', V0), ('printed B Table X', PT.TABLE_X), ('C Table III', PT.C_TABLE_III)):
        rhs = evaluate(rows_terms(rows), pt)
        print('     %-18s RHS/U = %-24s (LHS-RHS)/|LHS| = %s' % (name, mp.nstr(rhs, 15), mp.nstr((lhs - rhs)/abs(lhs), 5)))
