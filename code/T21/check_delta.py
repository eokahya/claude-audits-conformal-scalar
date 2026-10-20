"""check_delta.py -- T21 (sequential pass): delta-function content of the derived rows (reading R).

Purpose
    T18 (corrected output (6)) predicts "hidden" delta terms in the normal parts of the 3rd-6th
    terms of (B 104), in the kink convention of (B 60) (d_0^2 i Delta_cf > -i delta^D, no delta
    from spatial derivatives):  terms 3+4 normal: X/P = -8(D-1)(D^2-2D+2)/(D(D-2));
    terms 5+6 normal: X/P = -8(D-1)/(D-2).  The pointwise tests (check_derived.py) are blind to
    delta terms.  This script checks whether our derived rows (derived.rows_closed) carry exactly
    this delta content when read as in T16 ("reading R": f_X are functions of y, the external
    operators act as distributions, delta terms arise only from Box acting on the propagator
    power y^{1-D/2}:  Box y^{1-D/2} = m y^{1-D/2} + u delta^D / a^D,  m = D(D-2)/4).
Equations checked
    For X = y^n (n = 0, 1, 2, 3; only n = 1 can give delta terms in the exact terms) and
    F = y^{1-D/2} (H = 1, unit u = i/N, N the normalization of F):
      exact (kink convention):  T34[y^n] > -u [Lap'X + Lap X](x;x) delta,
                                T56[y^n] > -u [d0'^2 X + d0^2 X](x;x) delta,
      rows (reading R), kernels acting on delta^D (from Box F = m F + u delta/a^D):
         alpha : c0 (-d0^2 + Lap + 2 m a^2) + c1 (8 - 2D) a^2
         beta1 : c0 a^2,   beta2 : 2 c0 a^2,   delta : 2 c0 Lap,   others: none
      with c0, c1 the coefficients of y^{1-D/2} and y^{2-D/2} in f_op.
Method
    Exact symbolic (sympy, D symbolic) on power sums.
Expected result: rows = exact for every n, both labels (printed by the script).
Runtime: a few seconds.
"""
import sympy as sp
from t21lib import D, PS
import derived as DV

p0 = sp.expand(1 - D / 2)
m = D * (D - 2) / 4
a2, d00, lap = sp.symbols('a2 d0sq Lap')   # basis: H^2 a^2 delta, d_0^2 delta, Lap delta


def coeff(f, k):
    k = sp.expand(k)
    for kk, c in f.t.items():
        if sp.simplify(kk - k) == 0:
            return sp.simplify(c)
    return 0


def delta_content(rows):
    tot = 0
    c0 = coeff(rows['alpha'], p0)
    c1 = coeff(rows['alpha'], p0 + 1)
    tot += c0 * (-d00 + lap + 2 * m * a2) + c1 * (8 - 2 * D) * a2
    tot += coeff(rows['beta1'], p0) * a2
    tot += 2 * coeff(rows['beta2'], p0) * a2
    tot += 2 * coeff(rows['delta'], p0) * lap
    return sp.expand(sp.simplify(tot))


EXACT = {('34', 1): -4 * (D - 1) * a2, ('56', 1): 4 * a2}
F = PS({p0: 1})
allok = True
for n in (0, 1, 2, 3):
    X = PS({sp.Integer(n): 1})
    f34, f56 = DV.rows_closed(F, X, D)
    for lab, rows in (('34', f34), ('56', f56)):
        got = delta_content(rows)
        ex = EXACT.get((lab, n), 0)
        ok = sp.simplify(got - ex) == 0
        allok &= ok
        print('X = y^%d  T%s : rows %-28s exact %-14s %s' % (n, lab, got, ex, 'OK' if ok else 'DIFFERENT'))

# combine with the (104) weights and A'(0), C'(0) (T18): -iM^2 > -i kappa kappa~ Xc delta
k = sp.Symbol('k')
Ap, Cp = k * (D - 1) / (2 * D), k / (D * (D - 2))
C2, C3, C4 = 4 * (D - 2) / (D - 3), 4 / (D - 3), 4 * (D - 1) / (D - 3)
X34 = sp.factor((-C2 * Ap + C3 * Cp) * EXACT[('34', 1)] / a2 / k)   # units i k H^2 a^2 delta (P = k H^2 a^2)
X56 = sp.factor((C4 * Ap - C4 * Cp) * EXACT[('56', 1)] / a2 / k)
print('\n-iM^2 > +i kappa kappa~ Y P delta with Y (P = k H^2 a^2):  terms 3+4:', X34, '  terms 5+6:', X56)
print('T18 prediction X/P (-iM^2 > -i kappa kappa~ X delta):  3+4:',
      sp.factor(-8 * (D - 1) * (D**2 - 2 * D + 2) / (D * (D - 2))), '  5+6:', sp.factor(-8 * (D - 1) / (D - 2)))
print('agreement (rows = exact, and exact = T18):', allok
      and sp.simplify(-X34 - (-8 * (D - 1) * (D**2 - 2 * D + 2) / (D * (D - 2)))) == 0
      and sp.simplify(-X56 - (-8 * (D - 1) / (D - 2))) == 0)

# ------------------------------------------------------------------------------------------
# For comparison: the PRINTED row sets (typo-corrected headers: -C2 f_eps1(3A), +C4 f_eps3(4A),
# I^3[FA^(3)] in f_zeta(4A)) read in the same way.
import printed_targets as PT
from t21lib import evaluate, OPNAMES
print('\nprinted row sets (typo-corrected), reading R:')
for n in (1, 2, 3):
    X = PS({sp.Integer(n): 1})
    for lab, key in (('34', '3A'), ('56', '4A')):
        rows = {op: PS() for op in OPNAMES}
        for op in PT.ROWS_A:
            s = PT.ROWS_A[op].get(key)
            if s is None:
                continue
            if op == 'zeta' and key == '4A':
                s = PT.VARIANTS[('zeta', '4A', 'I3[FA(3)]')]
            rows[op] = evaluate(s, F, X, D)
        got = delta_content(rows)
        ex = EXACT.get((lab, n), 0)
        print('X = y^%d  printed (%s): %-40s exact %-14s %s' % (n, key, got, ex,
              'OK' if sp.simplify(got - ex) == 0 else 'DIFFERENT'))
