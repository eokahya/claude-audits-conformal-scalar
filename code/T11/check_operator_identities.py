"""check_operator_identities.py -- independent check of the a' -> a conversions behind Tables I-III.

Purpose
  Paper A (arXiv:1409.7753v2) moves factors of a through Box with (115)-(116) [p. 14].  This script checks,
  WITHOUT using (115)-(116), every distributional identity that T11 needs:
      K_{X,P}(x,x') = sum_terms a^s a'^t H^(h-2m) (nabla^2)^l Box^(j+m) [ a^(-D) delta^D(x-x') ]  (summed over m with the
      local coefficients of (112)-(114))  =  sum_col R_{X,P}[col] S_col delta^D(x-x'),
  where R_{X,P} are the coefficients produced by derived.py (which uses (115)-(116)).

Method
  A distribution K(x,x') = A_x[ a(eta')^t delta(x-x') ] paired with test functions phi(x) psi(x') gives
      int dx phi(x) A_x[ a^t psi ](x),
  and S_col delta paired the same way gives  int dx phi(x) S_col[psi](x).  The two kernels are equal as
  distributions iff the differential operators agree on every smooth psi.  We take psi = f(eta) e^{i k.x} with a
  GENERIC function f (SymPy Function) and nabla^2 -> -k^2, compute both sides directly from the definition (62)
  Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 nabla^2, a = -1/(H eta), with symbolic D, and simplify the difference.
  (115) and (116) themselves are also checked for symbolic n and D.
  Constant-mode test: on psi = 1 (k = 0) every structure except H^4 a^2 vanishes, so the Table I coefficient of each block is
  lambda^k with Box a^m = lambda H^2 a^m; this recomputes Table I without (115)-(116).

Expected result: every line prints 0 / True.  Runtime: about 40 s.
"""
import sympy as sp

import derived
from printed_inputs import D, H, INPUTS, BOX1, BOX2

tau = sp.Symbol('tau', positive=True)        # tau = -eta > 0
K2 = sp.Symbol('k2', positive=True)          # nabla^2 -> -k2 on e^{i k.x}
nn = sp.Symbol('n')
f = sp.Function('f')(tau)
a = 1 / (H * tau)                            # a = -1/(H eta)


def d0(g):
    return -sp.diff(g, tau)                  # d/d eta = - d/d tau


def box(g):
    return -a**-2 * d0(d0(g)) - (D - 2) * H / a * d0(g) - K2 * a**-2 * g


def lap(g):
    return -K2 * g


def S(col, g):
    """the six table structures acting on g (in place of delta)"""
    return {'H4a2': H**4 * a**2 * g,
            'a2Box2': a**2 * box(box(g)),
            'H2a2Box': H**2 * a**2 * box(g),
            'H2Lap': H**2 * lap(g),
            'Ha_d0Box': H * a * d0(box(g)),
            'H3a_d0': H**3 * a * d0(g)}[col]


def zero(expr):
    e = sp.expand(sp.powsimp(sp.expand(expr), force=True))
    return sp.simplify(e) == 0


print('== (A) Paper A (115) and (116) for symbolic n and D, acting on a generic f(eta) e^{ik.x} ==')
lhs1 = box(a**nn * f)
rhs1 = 0
for (hp, da, op), c in BOX1(nn).items():
    g = {'Box': box(f), '1': f, 'd0': d0(f)}[op]
    rhs1 += c * H**hp * a**(nn + da) * g
print('  (115):', zero(lhs1 - rhs1))
lhs2 = box(box(a**nn * f))
rhs2 = 0
for (hp, da, op), c in BOX2(nn).items():
    g = {'Box2': box(box(f)), 'Box': box(f), 'd0Box': d0(box(f)), 'd0': d0(f), 'Lap': lap(f), '1': f}[op]
    rhs2 += c * H**hp * a**(nn + da) * g
print('  (116):', zero(lhs2 - rhs2))

print('== (B) every (operator, divergent power) block of Tables I-III, directly from (62) ==')
CONV = derived.CONV
allok = True
for X in ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'eps1', 'eps2', 'eps3']:
    for P in ('D', 'D-1', 'D-2'):
        if INPUTS['totals'][X][P] == 0:
            continue
        # coefficients from derived.py for this block alone (total coefficient set to 1/CONV)
        inp = dict(INPUTS)
        inp['totals'] = {X: {'D': 0, 'D-1': 0, 'D-2': 0, 'fin': 0}}
        inp['totals'][X][P] = 1 / CONV
        R, extra = derived.local_row(X, inp)
        # direct computation
        lhs = 0
        for m, cm in INPUTS['local'][P].items():
            for (coef, p, q, j, l, h) in INPUTS['operators'][X]:
                s = p + D / 2 - 1
                t = q + D / 2 - 1
                g = a**(t - D) * f
                for _ in range(j + m):
                    g = box(g)
                for _ in range(l):
                    g = lap(g)
                lhs += coef * cm * H**(h - 2 * m) * a**s * g
        rhs = sum(R[c] * S(c, f) for c in derived.COLUMNS)
        ok = zero(lhs - rhs) and not extra
        allok &= ok
        print('  %-7s (1/y)^(%s): %s' % (X, P, ok))
print('  all blocks:', allok)

print('== (C) constant-mode recomputation of Table I (no (115)-(116)) ==')
lam = {}
R0 = derived.derive_all()
for X in ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2']:
    T1 = 0
    for P in ('D', 'D-1', 'D-2'):
        cP = INPUTS['totals'][X][P]
        if cP == 0:
            continue
        for m, cm in INPUTS['local'][P].items():
            for (coef, p, q, j, l, h) in INPUTS['operators'][X]:
                if l:
                    continue
                t = q + D / 2 - 1
                ev = sp.simplify(box(a**(t - D)).subs(K2, 0) / (H**2 * a**(t - D)))   # eigenvalue lambda(t), direct (k=0)
                T1 += coef * cP * CONV * cm * ev**(j + m)
    diff = sp.simplify(T1 - R0['rows'][X]['H4a2'])
    print('  %-7s Table I via constant mode - derived.py: %s' % (X, diff))
print('  eigenvalue check: Box a^m = -m(m+D-1) H^2 a^m :',
      sp.simplify(box(a**nn).subs(K2, 0) + nn * (nn + D - 1) * H**2 * a**nn) == 0)
m_alpha = 1 - D / 2
print('  alpha block: a^(D/2+1) Box^2 a^(1-D/2) on psi=1 gives',
      sp.factor(sp.simplify((a**(D / 2 + 1) * box(box(a**m_alpha))).subs(K2, 0) / (H**4 * a**2))), ' * H^4 a^2',
      '  [(119) would need -(D-2)D^2/16 for its 6th term]')
