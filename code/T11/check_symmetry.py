"""check_symmetry.py -- x <-> x' symmetry test of the local terms of Paper A, Tables I-III and (123).

Purpose
  The self-mass-squared is symmetric, M^2(x;x') = M^2(x';x).  Each localized block of T11,
  (aa')^(D/2-1) X [ (1/y)^P ]_local, is itself symmetric (a' factors and Box act on the covariant delta function
  delta^D/a^D).  A local kernel  S_x delta^D(x-x')  is symmetric iff the differential operator S is formally
  self-adjoint with respect to d^Dx.  This gives linear constraints between the columns of Tables II and III that do
  not depend on (115)-(116), on the Totals of Tables IX-XIX, or on derived.py.

Method
  psi = f(eta) e^{ik.x}, nabla^2 -> -k^2, a = -1/(H eta) (tau = -eta).  For O f = sum_m b_m(tau) d^m f/dtau^m the
  formal adjoint is O^+ f = sum_m (-d/dtau)^m (b_m f).  For S = c1 H^4a^2 + c2 a^2Box^2 + c3 H^2a^2Box + c4 H^2nabla^2
  + c5 H a d0 Box + c6 H^3 a d0 we solve S^+ = S for the c's (symbolic D).
  Then every printed and derived row/Total of Tables II-III is tested, and (123) is tested.

Expected result: constraints  c5 = 2(D-2) c2,  c6 = (D-2) c3 - (D-2)^2 c2,  c1 and c4 free.  The printed gamma2 row
  and the printed Total of Table III (column 2) violate the second constraint; all derived rows satisfy both.
Runtime: about 10 s.
"""
import sympy as sp

import derived
import printed_targets as PT
from printed_inputs import D, H

tau = sp.Symbol('tau', positive=True)
K2 = sp.Symbol('k2', positive=True)
f = sp.Function('f')(tau)
a = 1 / (H * tau)


def d0(g):
    return -sp.diff(g, tau)


def box(g):
    return -a**-2 * d0(d0(g)) - (D - 2) * H / a * d0(g) - K2 * a**-2 * g


STRUCT = {'H4a2': lambda g: H**4 * a**2 * g,
          'a2Box2': lambda g: a**2 * box(box(g)),
          'H2a2Box': lambda g: H**2 * a**2 * box(g),
          'H2Lap': lambda g: -K2 * H**2 * g,
          'Ha_d0Box': lambda g: H * a * d0(box(g)),
          'H3a_d0': lambda g: H**3 * a * d0(g)}


FS = sp.symbols('F0:7')


def to_F(expr):
    """replace f and its tau-derivatives by symbols F0..F6 (structural replacement)."""
    rep = {sp.Derivative(f, (tau, m)): FS[m] for m in range(1, 7)}
    rep[f] = FS[0]
    return sp.expand(sp.expand(expr).xreplace(rep))


def adjoint_minus_op(Of):
    """Of = O applied to f (linear in f and its derivatives).  Return O^+ f - O f (in terms of F0..F6)."""
    E = to_F(Of)
    adj = 0
    for m in range(0, 7):
        bm = E.coeff(FS[m])
        g = bm * f
        for _ in range(m):
            g = -sp.diff(g, tau)
        adj += g
    return sp.expand(to_F(adj) - E)


def is_symmetric(coeffs):
    Of = sum(coeffs[c] * STRUCT[c](f) for c in coeffs)
    return sp.simplify(adjoint_minus_op(Of)) == 0


cs = sp.symbols('c1:7')
cols = ['H4a2', 'a2Box2', 'H2a2Box', 'H2Lap', 'Ha_d0Box', 'H3a_d0']
gen = dict(zip(cols, cs))
expr = adjoint_minus_op(sum(gen[c] * STRUCT[c](f) for c in cols))
eqs = []
for m in range(0, 7):
    cm = sp.expand(sp.simplify(expr.coeff(FS[m]) * tau**2))
    if cm == 0:
        continue
    for term in sp.Poly(cm, K2, tau).coeffs():
        if sp.simplify(term) != 0:
            eqs.append(sp.simplify(term))
sol = sp.solve(eqs, [cs[4], cs[5]], dict=True)
print('== (A) general self-adjoint combination of the six structures ==')
print('  equations:', len(eqs), ' solution:', {k: sp.factor(v) for k, v in sol[0].items()})
print('  i.e. T3a = 2(D-2) T2a,  T3b = (D-2) T2b - (D-2)^2 T2a;  H^4a^2 and H^2 nabla^2 are free')
print('  check: H^2 [a^2 Box + (D-2) H a d0] equals the flat H^2 d^2 (d^2 = -d0^2 + nabla^2):',
      sp.simplify(STRUCT['H2a2Box'](f) + (D - 2) * STRUCT['H3a_d0'](f) - H**2 * (-d0(d0(f)) - K2 * f)) == 0)
print('  H^3 a d0 alone symmetric?', is_symmetric({'H3a_d0': 1}), '   H^2 a^2 Box alone symmetric?',
      is_symmetric({'H2a2Box': 1}))


def defects(row):
    g = lambda k: (row.get(k) or 0)
    return (sp.factor(sp.simplify(g('Ha_d0Box') - 2 * (D - 2) * g('a2Box2'))),
            sp.factor(sp.simplify(g('H3a_d0') - (D - 2) * g('H2a2Box') + (D - 2) ** 2 * g('a2Box2'))))


print('== (B) printed Tables II-III rows: (T3a - 2(D-2)T2a, T3b - (D-2)T2b + (D-2)^2 T2a) ==')
for X in ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2']:
    print('  %-7s' % X, defects(PT.TABLE[X]))
print('  Total  ', defects(PT.TOTAL))
print('  direct self-adjointness test, printed gamma2 row (cols II-III):',
      is_symmetric({k: PT.TABLE['gamma2'][k] for k in ['a2Box2', 'H2a2Box', 'Ha_d0Box', 'H3a_d0']}))
print('  direct self-adjointness test, printed Total (cols II-III):',
      is_symmetric({k: PT.TOTAL[k] for k in ['a2Box2', 'H2a2Box', 'Ha_d0Box', 'H3a_d0']}))
R = derived.derive_all()
print('== (C) derived rows ==')
for X in ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2']:
    print('  %-7s' % X, defects(R['rows'][X]), ' direct:', is_symmetric(R['rows'][X]))
print('  Total  ', defects(R['totals']), ' direct:', is_symmetric(R['totals']))
print('== (D) (123) at D=4: H^2 sector  -i kappa^2 d2 H^2 a^2 Box + c_d0 i kappa^2 H^3 a d0  (units 1/16pi^2) ==')
d2 = sp.Rational(7, 80)
for name, cd0 in [('printed (123): +9/40', sp.Rational(9, 40)), ('printed magnitude, (91) sign: -9/40', -sp.Rational(9, 40)),
                  ('derived: -7/40', -sp.Rational(7, 40))]:
    Dval = 4
    ok = sp.simplify(STRUCT['H2a2Box'](f).subs(D, Dval) * (-d2) + cd0 * STRUCT['H3a_d0'](f).subs(D, Dval))
    sym = sp.simplify(adjoint_minus_op(ok)) == 0
    print('  %-40s symmetric: %s' % (name, sym))
