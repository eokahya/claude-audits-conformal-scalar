"""check_numeric_distribution.py -- numerical distributional test of the localized blocks (Paper A, Tables I-III).

Purpose
  Pair both sides of each localized kernel identity used by T11 with explicit test functions and integrate
  numerically (mpmath, 30 digits), at D = 4 and at the non-integer values D = 37/10, 53/10:
      < a^s a'^t H^(h-2m) Box^(j+m) [a^-D delta^D(x-x')] , phi(x) psi(x') >
          = int d eta  phi(eta)  a^s H^(h-2m) Box^(j+m) [a^(t-D) psi](eta)        (left side)
      < sum_col R[col] S_col delta^D(x-x') , phi psi >  = int d eta phi(eta) sum_col R[col] S_col[psi](eta)  (right side)
  with psi(x') = g(eta') e^{i k.x'}, phi(x) = h(eta) e^{-i k.x} (spatial integral factored out), g, h Gaussians
  centred at eta = -1 (width 0.12), k = 0.7, H = 1.  Box is built from its definition (62); (115)-(116) are not used.
  R[col] are the coefficients produced by derived.py.  As negative controls, the printed (119) brace (alpha block) is
  paired in the same way, and the x<->x' antisymmetric part <S psi, phi> - <S phi, psi> of the printed and derived
  gamma2 rows (Tables II-III) is evaluated.
  Part 2 (black box): the same identities pointwise at two values of eta, D = 37/10, with every derivative taken by
  nested mpmath.diff (no SymPy differentiation, no common canonical form of the two sides).

Expected result: part 1, residual 0 for every derived block (SymPy brings both integrands to the same canonical sum,
  so this part mainly shows that the pairings are finite and well defined); printed (119): relative difference
  ~3e-4 to 4e-4; gamma2 antisymmetric part: ~1e-23 at D = 4 for both rows (the printed error is O(D-4)), but -1.70
  (printed) versus ~1e-23 (derived) at D = 37/10.  Part 2: relative residuals ~1e-31.  Runtime: about 45 s.
"""
import mpmath as mp
import sympy as sp

import derived
import printed_targets as PT
from printed_inputs import D, H, INPUTS

mp.mp.dps = 30
eta = sp.Symbol('eta', negative=True)
kk = sp.Rational(7, 10)
eta0, w = -1, sp.Rational(12, 100)
g = sp.exp(-(eta - eta0) ** 2 / w**2) * (1 + eta / 3)          # psi profile (not symmetric, to be generic)
hfun = sp.exp(-(eta - sp.Rational(-21, 20)) ** 2 / w**2)        # phi profile


def make_ops(Dv):
    a = -1 / eta                                               # H = 1
    d0 = lambda u: sp.diff(u, eta)
    box = lambda u: -a**-2 * d0(d0(u)) - (Dv - 2) / a * d0(u) - kk**2 * a**-2 * u
    S = {'H4a2': lambda u: a**2 * u,
         'a2Box2': lambda u: a**2 * box(box(u)),
         'H2a2Box': lambda u: a**2 * box(u),
         'H2Lap': lambda u: -kk**2 * u,
         'Ha_d0Box': lambda u: a * d0(box(u)),
         'H3a_d0': lambda u: a * d0(u)}
    return a, box, S


def pair(expr):
    fn = sp.lambdify(eta, hfun * expr, "mpmath")          # unexpanded: both sides evaluated through different trees
    return mp.quad(fn, [-1.8, -1.2, -1.0, -0.8, -0.35])


def block_lhs(X, P, Dv, a, box):
    lhs = 0
    for m, cm in INPUTS['local'][P].items():
        for (coef, p, q, j, l, h) in INPUTS['operators'][X]:
            s = sp.Rational(p) + Dv / 2 - 1
            t = sp.Rational(q) + Dv / 2 - 1
            u = a ** (t - Dv) * g
            for _ in range(j + m):
                u = box(u)
            for _ in range(l):
                u = -kk**2 * u
            lhs += coef * sp.sympify(cm).subs(D, Dv) * a**s * u
    return lhs


CONV = derived.CONV
print('block                    D      <LHS>                          rel. residual')
worst = 0
for Dv in (sp.Integer(4), sp.Rational(37, 10), sp.Rational(53, 10)):
    a, box, S = make_ops(Dv)
    for X, P in [('alpha', 'D-2'), ('beta2', 'D-2'), ('gamma1', 'D'), ('gamma1', 'D-1'), ('gamma2', 'D'),
                 ('gamma2', 'D-1'), ('eps3', 'D-2')]:
        inp = dict(INPUTS)
        inp['totals'] = {X: {'D': 0, 'D-1': 0, 'D-2': 0, 'fin': 0}}
        inp['totals'][X][P] = 1 / CONV
        R, _ = derived.local_row(X, inp)
        lhs = block_lhs(X, P, Dv, a, box)
        rhs = sum(R[c].subs(D, Dv) * S[c](g) for c in derived.COLUMNS if R[c] != 0)
        L_, R_ = pair(lhs), pair(rhs)
        rel = abs(L_ - R_) / max(abs(L_), mp.mpf('1e-30'))
        worst = max(worst, rel)
        print('  %-7s (1/y)^(%-3s)  %-5s  %-30s %s' % (X, P, Dv, mp.nstr(L_, 18), mp.nstr(rel, 3)))
print('  worst relative residual (derived blocks):', mp.nstr(worst, 3))

print('negative controls:')
for Dv in (sp.Integer(4), sp.Rational(37, 10)):
    a, box, S = make_ops(Dv)
    # alpha block with the printed (119) brace (the 16(D-2) of (112) is inside the brace)
    lhs = 0
    s = 1 + Dv / 2
    lhs = 16 * (Dv - 2) * a**s * box(box(a ** (1 - Dv / 2) * g))
    rhs = sum(PT.EQ119_BRACE[c].subs(D, Dv) * S[c](g) for c in PT.EQ119_BRACE)
    L_, R_ = pair(lhs), pair(rhs)
    print('  (119) as printed vs direct, D=%s: <LHS>=%s  <RHS>=%s  rel. diff=%s' % (Dv, mp.nstr(L_, 12), mp.nstr(R_, 12),
                                                                                   mp.nstr(abs(L_ - R_) / abs(L_), 4)))
    # symmetry of the printed gamma2 row (cols II-III): <S psi, phi> - <S phi, psi>
    row = PT.TABLE['gamma2']
    Sg = sum(row[c].subs(D, Dv) * S[c](g) for c in ['a2Box2', 'H2a2Box', 'Ha_d0Box', 'H3a_d0'])
    Sh = sum(row[c].subs(D, Dv) * S[c](hfun) for c in ['a2Box2', 'H2a2Box', 'Ha_d0Box', 'H3a_d0'])
    A1 = pair(Sg)
    fn = sp.lambdify(eta, sp.expand(g * Sh), 'mpmath')
    A2 = mp.quad(fn, [-1.8, -1.2, -1.0, -0.8, -0.35])
    rowd = derived.derive_all()['rows']['gamma2']
    Sgd = sum(rowd[c].subs(D, Dv) * S[c](g) for c in ['a2Box2', 'H2a2Box', 'Ha_d0Box', 'H3a_d0'])
    Shd = sum(rowd[c].subs(D, Dv) * S[c](hfun) for c in ['a2Box2', 'H2a2Box', 'Ha_d0Box', 'H3a_d0'])
    B1 = pair(Sgd)
    fn = sp.lambdify(eta, sp.expand(g * Shd), 'mpmath')
    B2 = mp.quad(fn, [-1.8, -1.2, -1.0, -0.8, -0.35])
    print('  x<->x\' antisymmetric part, gamma2 cols II-III, D=%s: printed %s   derived %s' %
          (Dv, mp.nstr(A1 - A2, 6), mp.nstr(B1 - B2, 3)))

print('black-box pointwise test (nested mpmath.diff, no SymPy differentiation), D = 37/10, k = 0.7, H = 1:')
Dn = mp.mpf(37) / 10
kn = mp.mpf(7) / 10
an = lambda e: -1 / e
gn = lambda e: mp.exp(-(e + 1) ** 2 / mp.mpf('0.0144')) * (1 + e / 3)


def boxn(F):
    return lambda e: (-an(e) ** -2 * mp.diff(F, e, 2) - (Dn - 2) / an(e) * mp.diff(F, e, 1)
                      - kn**2 * an(e) ** -2 * F(e))


def d0n(F):
    return lambda e: mp.diff(F, e, 1)


Sn = {'H4a2': lambda F: (lambda e: an(e) ** 2 * F(e)),
      'a2Box2': lambda F: (lambda e: an(e) ** 2 * boxn(boxn(F))(e)),
      'H2a2Box': lambda F: (lambda e: an(e) ** 2 * boxn(F)(e)),
      'H2Lap': lambda F: (lambda e: -kn**2 * F(e)),
      'Ha_d0Box': lambda F: (lambda e: an(e) * d0n(boxn(F))(e)),
      'H3a_d0': lambda F: (lambda e: an(e) * d0n(F)(e))}
mp.mp.dps = 40
worst2 = 0
for X, P in [('alpha', 'D-2'), ('gamma1', 'D'), ('gamma2', 'D')]:
    inp = dict(INPUTS)
    inp['totals'] = {X: {'D': 0, 'D-1': 0, 'D-2': 0, 'fin': 0}}
    inp['totals'][X][P] = 1 / CONV
    R, _ = derived.local_row(X, inp)
    Rn = {c: mp.mpf(sp.Rational(R[c].subs(D, sp.Rational(37, 10))).p) / sp.Rational(R[c].subs(D, sp.Rational(37, 10))).q
          for c in derived.COLUMNS if R[c] != 0}
    for e0 in (mp.mpf('-1.07'), mp.mpf('-0.93')):
        lhs = 0
        for m, cm in INPUTS['local'][P].items():
            cmn = sp.Rational(sp.sympify(cm).subs(D, sp.Rational(37, 10)))
            for (coef, p, q, j, l, h) in INPUTS['operators'][X]:
                s = p + Dn / 2 - 1
                t = q + Dn / 2 - 1
                F = (lambda tt: (lambda e: an(e) ** (tt - Dn) * gn(e)))(t)
                for _ in range(j + m):
                    F = boxn(F)
                lhs += coef * (mp.mpf(cmn.p) / cmn.q) * an(e0) ** s * F(e0) * (-kn**2) ** l
        rhs = sum(Rn[c] * Sn[c](gn)(e0) for c in Rn)
        rel = abs(lhs - rhs) / abs(lhs)
        worst2 = max(worst2, rel)
        print('  %-7s (1/y)^(%-3s) eta=%s  LHS=%s  rel. residual=%s' % (X, P, mp.nstr(e0, 4), mp.nstr(lhs, 15), mp.nstr(rel, 3)))
print('  worst relative residual (black-box):', mp.nstr(worst2, 3))
