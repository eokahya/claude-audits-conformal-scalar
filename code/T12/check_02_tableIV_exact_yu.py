"""check_02_tableIV_exact_yu.py -- exact pointwise test of Table IV at D = 4 in the two invariants (y, u).

Paper A = arXiv:1409.7753v2, Table IV (p. 16) against the Totals of Tables IX-XIX (pp. 22-27), with the
external operators (80)-(90) (p. 10).  Sequential pass: printed and ledger-corrected inputs.

Idea.  Away from coincidence (x != x') the local terms vanish and every localization identity holds pointwise,
so the TOTAL  (aa') sum_X X[f_X(y)]  (Totals at D = 4: (1/y)^(D-k) -> y^-(4-k), plus the non-analytic terms of
T08-1 for the corrected inputs) must equal the TOTAL of the 13 Table IV operators acting on their functions.
Both sides are reduced exactly to (aa')^3 H^4 x [polynomial in u] x [function of y], with
      u = (a^2 + a'^2)/(aa'),   so that  aa' H^2 (eta - eta')^2 = u - 2   (a = -1/(H eta)).
Reduction rules on functions of y (D = 4, x != x'):
      Box g(y)  = H^2 L g,       L g = (4y - y^2) g'' + 4 (2 - y) g'          [checked in check_01 (A)]
      Lap h(y;u) = aa' H^2 M h,  M h = 4 (y + u - 2) d_y^2 h + 6 d_y h           (u is constant in space)
(Box is applied first; [Box, Lap] = 0, and Box must never act on u, which depends on time.)  M annihilates
constants and M^2 annihilates linear functions of y, so the ln 4 in ln y = ln x + ln 4 drops out automatically.
Unlike the per-a-structure test of the first draft, this test does not assume that the Lap rows decouple from
the (aa')^3 and (aa')^2(a^2+a'^2) rows: M brings in u, and the residual must vanish identically in (y, u).

The left-hand sides are built from the inputs (printed_inputs / corrected_inputs) directly, not via derived.py.
Tested pairs (LHS inputs | RHS rows):
  (a) corrected V5 | corrected V5 rows (derived.py)                    expected 0
  (b) corrected V5b | V5b rows                                          expected 0
  (c) corrected V5 | corrected V5b LHS (booking independence)           expected 0
  (d) corrected V5 | printed Table IV                                   expected nonzero
  (e) corrected V5 | rows with corrected Totals but flipped (114)       expected nonzero (T09-2 effect)
  (f) printed inputs | printed-input rows, recomposed (114)             expected 0
  (g) printed inputs | printed Table IV                                 expected nonzero (first-draft result)
  (h) printed inputs | printed-input rows, printed (114)                expected nonzero
Runtime: about 10 s.
"""
import sympy as sp
import printed_inputs as PI
import corrected_inputs as CI
import printed_targets as PT
import derived as DV

y = PI.y
u = sp.Symbol('u', positive=True)
x = DV.x
D = PI.D
UNIT = DV.UNIT
a, ap = PI.a, PI.ap


def L(g):
    return sp.expand((4*y - y**2)*sp.diff(g, y, 2) + 4*(2 - y)*sp.diff(g, y))


def M(h):
    return sp.expand(4*(y + u - 2)*sp.diff(h, y, 2) + 6*sp.diff(h, y))


def apply_ops(g, nbox, nlap):
    for _ in range(nbox):
        g = L(g)
    for _ in range(nlap):
        g = M(g)
    return g


def u_factor(P, nlap):
    """P(a, a') (aa')^nlap / (aa')^3 as a polynomial in u (P homogeneous of degree 6 - 2 nlap)."""
    rat = sp.expand(P*(a*ap)**nlap)
    assert sp.Poly(rat, a, ap).is_homogeneous and sp.Poly(rat, a, ap).total_degree() == 6, P
    c0, c1, c2 = sp.symbols('c0 c1 c2')
    trial = (a*ap)**3*(c0 + c1*u + c2*u**2)
    eq = sp.expand((trial - rat).subs(u, (a**2 + ap**2)/(a*ap)))
    sol = sp.solve(sp.Poly(sp.expand(eq*(a*ap)**2), a, ap).coeffs(), [c0, c1, c2], dict=True)
    assert sol, P
    return sp.expand((c0 + c1*u + c2*u**2).subs(sol[0]))


ROW_ASTR = {'p3': (a*ap)**3, 'p2s': (a*ap)**2*(a**2 + ap**2), 'p2': (a*ap)**2,
            'p1s': a*ap*(a**2 + ap**2), 'p1': a*ap}


def fX(inputs, X):
    """D = 4 coefficient function of operator X, units H^4/(4 pi)^4, as a function of y."""
    t = inputs['TOTALS'][X]
    val = 0
    for k, p in (('p0', 4), ('p1', 3), ('p2', 2)):
        if t[k] != 0:
            val += sp.nsimplify(sp.simplify((t[k]/UNIT).subs(D, 4)))*y**(-p)
    if t['inv'] != 0:
        val += sp.nsimplify(sp.simplify(t['inv']/UNIT))/y
    for kind, c in inputs.get('EXTRA_D4', {}).get(X, {}).items():
        assert kind == 'lny'
        val += sp.nsimplify(sp.simplify(c/UNIT))*sp.log(y)
    return sp.expand(val)


def lhs(inputs):
    tot = 0
    for X in DV.ORDER_X:
        op = inputs['OPERATORS'][X]
        tot += u_factor(a*ap*op['astruct'], op['nlap'])*apply_ops(fX(inputs, X), op['nbox'], op['nlap'])
    return sp.expand(tot)


def rhs(rows):
    tot = 0
    for (lab, nb, nl), g in rows.items():
        g = sp.expand(sp.sympify(g)).subs(x, y/4)
        if g == 0:
            continue
        tot += u_factor(ROW_ASTR[lab], nl)*apply_ops(sp.expand(g), nb, nl)
    return sp.expand(tot)


def by_u(expr):
    expr = sp.expand(sp.simplify(expr))
    if expr == 0:
        return 0
    P = sp.Poly(expr, u)
    return {f'u^{m[0]}': sp.factor(sp.simplify(c)) for m, c in zip(P.monoms(), P.coeffs())}


if __name__ == '__main__':
    C5, C5b, P = CI.CORRECTED_INPUTS, CI.V5B_INPUTS, PI.PRINTED_INPUTS
    L5, L5b, LP = lhs(C5), lhs(C5b), lhs(P)
    rows = {
        'V5': DV.assemble(C5, 'corrected')[0],
        'V5b': DV.assemble(C5b, 'corrected')[0],
        'V5flip': DV.assemble(C5, 'flipped')[0],
        'Prec': DV.assemble(P, 'recomposed')[0],
        'Pprint': DV.assemble(P, 'printed')[0],
    }
    tests = [
        ('(a) corrected V5 LHS - corrected V5 rows', L5 - rhs(rows['V5'])),
        ('(b) corrected V5b LHS - V5b rows', L5b - rhs(rows['V5b'])),
        ('(c) corrected V5 LHS - corrected V5b LHS', L5 - L5b),
        ('(d) corrected V5 LHS - printed Table IV', L5 - rhs(PT.TABLE_IV)),
        ('(e) corrected V5 LHS - rows (corrected Totals, flipped (114))', L5 - rhs(rows['V5flip'])),
        ('(f) printed-input LHS - printed-input rows (recomposed (114))', LP - rhs(rows['Prec'])),
        ('(g) printed-input LHS - printed Table IV', LP - rhs(PT.TABLE_IV)),
        ('(h) printed-input LHS - printed-input rows (printed (114))', LP - rhs(rows['Pprint'])),
    ]
    print('== Exact D = 4 pointwise test of the totals; residual / ((aa\')^3 H^4) by powers of u ==')
    for name, res in tests:
        print(f'-- {name}:')
        r = by_u(res)
        if r == 0:
            print('     0')
        else:
            for k, v in r.items():
                print(f'     {k}: {v}')
    # the corrected-LHS total itself, for the record (units (aa')^3 H^4 x H^4/(4pi)^4)
    print('== For the record: the T08-1 non-analytic part of the corrected LHS ==')
    lnpart = sp.expand(u_factor(a*ap*PI.OPERATORS['eps1']['astruct'], 1)*M(72*sp.log(y))
                       + u_factor(a*ap*PI.OPERATORS['zeta']['astruct'], 2)*M(M(-8*sp.log(y))))
    print('   (72 eps1 + (-8) zeta)[ln y] / ((aa\')^3 H^4) =', sp.factor(sp.simplify(lnpart)))
    print('   (T08-1 in units (aa\')^2 H^4 H^4/pi^4 with eps1 = aa\' H^2 Lap: (9y^3+34y^2-18uy^2-32y+16uy+48u^2-192u+192)/(16y^4);'
          ' x 256 =', sp.factor(sp.simplify(256*(9*y**3 + 34*y**2 - 18*u*y**2 - 32*y + 16*u*y + 48*u**2 - 192*u + 192)/(16*y**4)
                                        - lnpart)), '(difference))')
