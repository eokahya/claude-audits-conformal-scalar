"""
check_03_numeric_mpmath.py -- T27 check 3: independent numerical confirmation (mpmath, 110 digits) of the
Laurent data of check_02, without sympy series.

Method: for f(D) = A/(D-4) + F + O(D-4) (F = B + C*gamma), evaluate at D = 4 +- h with h = 1e-25:
   A ~ h [f(4+h) - f(4-h)]/2 ,   F ~ [f(4+h) + f(4-h)]/2      (errors O(h^2) ~ 1e-50; 110 digits absorb the cancellation of the 1/h poles).
The closed forms are evaluated with mpmath gamma and cot directly.  Compared with the sympy (A, B + C*gamma)
of derived.assemble (derived totals) and of the printed forms.
Expected: agreement to better than 1e-40 for every entry.
Runtime: about 5 s.   Output: expected_output/check_03_numeric_mpmath.txt
"""
import mpmath as mp
import sympy as sp
from common import D, laurent, gE
import printed_inputs as PI
import printed_targets as PT

mp.mp.dps = 110
h = mp.mpf('1e-25')


def num_laurent(expr):
    f = sp.lambdify(D, expr, modules='mpmath')
    fp, fm = f(4 + h), f(4 - h)
    return h * (fp - fm) / 2, (fp + fm) / 2


def compare(label, expr):
    A, B, C = laurent(expr)
    An, Fn = num_laurent(expr)
    Fs = mp.mpf(sp.Rational(B).p) / mp.mpf(sp.Rational(B).q) + mp.mpf(sp.Rational(C).p) / mp.mpf(sp.Rational(C).q) * mp.euler
    As = mp.mpf(sp.Rational(A).p) / mp.mpf(sp.Rational(A).q)
    errA, errF = abs(An - As), abs(Fn - Fs)
    print('  %-28s A_num=%s  F_num=%s  |dA|=%.1e |dF|=%.1e' % (label, mp.nstr(An, 15), mp.nstr(Fn, 15),
                                                               float(errA), float(errF)))
    return max(errA, errF)


worst = 0
print('Check 3: numerical Laurent data (mpmath, h=1e-25, 110 digits) vs exact sympy data')
for i in range(1, 6):
    worst = max(worst, compare('derived total d%d (K+X first)' % i, PI.DK_FIRST[i] + PI.DX_FIRST[i]))
for i in range(1, 6):
    worst = max(worst, compare('printed (%d) first form' % (165 + i), PT.DT_FIRST[i]))
    worst = max(worst, compare('printed (%d) second form' % (165 + i), PT.DT_SECOND[i]))
for i in (2, 3, 4):
    worst = max(worst, compare('printed (15%d) first form' % (2 + i), PI.DK_FIRST[i]))
    worst = max(worst, compare('printed (15%d) second form' % (2 + i), PI.DK_SECOND[i]))
for i in (3, 4):
    worst = max(worst, compare('printed (16%d) first form' % (-1 + i), PI.DX_FIRST[i]))
    worst = max(worst, compare('printed (16%d) second form' % (-1 + i), PI.DX_SECOND[i]))
print('worst deviation:', mp.nstr(worst, 5), '->', 'PASS' if worst < mp.mpf('1e-40') else 'FAIL')
