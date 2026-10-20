"""check_03_tableIV_coords.py -- global pointwise test of Table IV in explicit conformal coordinates (D = 4).

Paper A = arXiv:1409.7753v2: Table IV (p. 16) against the Totals of Tables IX-XIX (pp. 22-27) and the external
operators (80)-(90) (p. 10), with the de Sitter Box of (62) and y of (33).  Sequential pass: printed and
ledger-corrected inputs (corrected_inputs.py: Table XVI Total from T07-1/T08, ln y terms from T08-1, (114) from T09-2).

Away from coincidence (spacelike x != x') the local terms vanish and every localization identity holds
pointwise.  Therefore
    LHS = (aa') sum_X X[f_X(y)],   f_X = Total at D = 4 ((1/y)^(D-k) -> y^-(4-k)) [+ T08-1 ln y terms],
    RHS = sum_rows (row operator)[g_row(y/4)],
must agree for the correct table.  Both sides are computed by brute-force differentiation in conformal
coordinates (eta, r = |x - x'|), x' = (eta', 0), with Box = -a^-2 d_eta^2 - 2 H a^-1 d_eta + a^-2 Lap,
Lap = d_r^2 + (2/r) d_r (functions of r only), a = -1/(H eta), a' = -1/(H eta').  The operators are applied
literally as defined in (80)-(90): gamma3 = aa'(a+a')^2 H^4 and eps3 = (a+a')^2 H^2 Lap are NOT split on the
left-hand side.  No reduction to functions of y is used (independent of check_02).  The common factor
kappa_tilde^2 H^4/(4 pi)^4 (and the prefactor of (91)) drops out.

Implementation: Box^n Lap^m of each elementary function (y^-1..y^-4, ln y, ln(x)/x, 1/x, ln x with x = y/4) is
differentiated symbolically once (cached) and evaluated with mpmath at 30 digits.
Pairs tested (LHS inputs | RHS): corrected V5 | corrected V5 rows; corrected V5 | printed Table IV;
corrected V5b | V5b rows; printed | printed-input rows (recomposed (114)); printed | printed Table IV.
Expected: relative residual < 1e-25 for the matching pairs; 1e-3..1 for the printed table.
Numerical test at sample points only.  Runtime: about 40 s.
"""
import sympy as sp
import mpmath as mp
import printed_inputs as PI
import corrected_inputs as CI
import printed_targets as PT
import derived as DV

mp.mp.dps = 30
R = sp.Rational
eta, etap, r, H = sp.symbols('eta etap r H', real=True)
a = -1/(H*eta)
ap = -1/(H*etap)
yy = a*ap*H**2*(r**2 - (eta - etap)**2)
x = DV.x
lx = sp.log(x)
D = PI.D
UNIT = DV.UNIT


def box(F):
    return -a**-2*sp.diff(F, eta, 2) - 2*H/a*sp.diff(F, eta) + a**-2*(sp.diff(F, r, 2) + 2/r*sp.diff(F, r))


def lap(F):
    return sp.diff(F, r, 2) + 2/r*sp.diff(F, r)


ELEM = {'y-1': 1/yy, 'y-2': yy**-2, 'y-3': yy**-3, 'y-4': yy**-4, 'lny': sp.log(yy),
        'g': sp.log(yy/4)/(yy/4), 'o': 1/(yy/4), 'l': sp.log(yy/4)}
_cache = {}


def D_elem(name, nbox, nlap):
    """Box^nbox Lap^nlap of an elementary function, as an mpmath-callable of (eta, etap, r, H)."""
    key = (name, nbox, nlap)
    if key not in _cache:
        F = ELEM[name]
        for _ in range(nbox):
            F = box(F)
        for _ in range(nlap):
            F = lap(F)
        _cache[key] = sp.lambdify((eta, etap, r, H), F, 'mpmath')
    return _cache[key]


def num(expr, pt):
    return mp.mpf(sp.N(expr.subs(pt), 40))


def lhs(pt, inputs):
    av, apv, Hv = num(a, pt), num(ap, pt), num(H, pt)
    args = tuple(mp.mpf(sp.N(v, 40)) for v in (pt[eta], pt[etap], pt[r], pt[H]))
    tot = mp.mpf(0)
    for X in DV.ORDER_X:
        t, o = inputs['TOTALS'][X], inputs['OPERATORS'][X]
        pref = av*apv*mp.mpf(sp.N(o['astruct'].subs({PI.a: av, PI.ap: apv}), 40))*Hv**o['hpow']
        for k, nm in (('p0', 'y-4'), ('p1', 'y-3'), ('p2', 'y-2'), ('inv', 'y-1')):
            if t[k] == 0:
                continue
            c = sp.nsimplify(sp.simplify((t[k]/UNIT).subs(D, 4)))
            tot += pref*mp.mpf(sp.N(c, 40))*D_elem(nm, o['nbox'], o['nlap'])(*args)
        for kind, cval in inputs.get('EXTRA_D4', {}).get(X, {}).items():
            c = sp.nsimplify(sp.simplify(cval/UNIT))
            tot += pref*mp.mpf(sp.N(c, 40))*D_elem('lny', o['nbox'], o['nlap'])(*args)
    return tot


ASTR = {'p3': lambda A, B: (A*B)**3, 'p2s': lambda A, B: (A*B)**2*(A**2 + B**2), 'p2': lambda A, B: (A*B)**2,
        'p1s': lambda A, B: A*B*(A**2 + B**2), 'p1': lambda A, B: A*B}


def rhs(rows, pt):
    av, apv, Hv = num(a, pt), num(ap, pt), num(H, pt)
    args = tuple(mp.mpf(sp.N(v, 40)) for v in (pt[eta], pt[etap], pt[r], pt[H]))
    tot = mp.mpf(0)
    for (lab, nb, nl), gfun in rows.items():
        cg, co, cl, rest = DV.split_fn(sp.sympify(gfun))
        assert rest == 0, gfun
        val = mp.mpf(0)
        for c, nm in ((cg, 'g'), (co, 'o'), (cl, 'l')):
            if c != 0:
                val += mp.mpf(sp.N(c, 40))*D_elem(nm, nb, nl)(*args)
        tot += ASTR[lab](av, apv)*Hv**(4 - 2*nb - 2*nl)*val
    return tot


C5, C5b, P = CI.CORRECTED_INPUTS, CI.V5B_INPUTS, PI.PRINTED_INPUTS
pairs = [
    ('corrected V5  | corrected V5 rows', C5, DV.assemble(C5, 'corrected')[0]),
    ('corrected V5  | printed Table IV', C5, PT.TABLE_IV),
    ('corrected V5b | V5b rows', C5b, DV.assemble(C5b, 'corrected')[0]),
    ('printed       | printed-input rows (recomposed)', P, DV.assemble(P, 'recomposed')[0]),
    ('printed       | printed Table IV', P, PT.TABLE_IV),
]
pts = [{H: R(13, 10), eta: -R(5, 4), etap: -R(9, 2), r: R(109, 20)},
       {H: R(7, 10), eta: -R(1, 1), etap: -R(4, 1), r: R(16, 5)},
       {H: R(3, 2), eta: -R(3, 2), etap: -R(7, 2), r: R(21, 5)}]
print('== Global pointwise test at D = 4 (30 digits); residual = LHS - RHS ==')
for i, pt in enumerate(pts):
    assert yy.subs(pt) > 0
    lcache = {}
    print(f'  point {i}: H={pt[H]}, eta={pt[eta]}, eta\'={pt[etap]}, r={pt[r]}, y={sp.N(yy.subs(pt), 8)}')
    for name, inp, rows in pairs:
        key = id(inp)
        if key not in lcache:
            lcache[key] = lhs(pt, inp)
        Lv = lcache[key]
        Rv = rhs(rows, pt)
        print(f'     {name:46s}: LHS = {mp.nstr(Lv, 12):>18s}, residual = {mp.nstr(Lv - Rv, 6):>13s},'
              f'  relative = {mp.nstr(abs(Lv - Rv)/abs(Lv), 3)}')
