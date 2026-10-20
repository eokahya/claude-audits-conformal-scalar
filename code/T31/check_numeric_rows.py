"""check_numeric_rows.py -- numerical test of the late-time row values with the EXACT functions.

Purpose
    The row values w a^(p-2) Dop^N S_K[f] are built from the exact closed forms of engine_T31.py
    (all orders in 1/a, with ln(1-1/a) and Li_2(1/a) kept exactly; Dop applied exactly by the chain
    rule) and evaluated with mpmath (150 digits) at a = 1e3 ... 1e30.  Checks:
      (i)   fit of (R(a) - a0(a))/a = A ln a + B at a = 1e25, 1e30 reproduces the derived (A, B);
            here a0(a) is the a^0 part of the asymptotic series (polynomial in ln a);
      (ii)  |R(a) - [a (A ln a + B) + a0(a)]| decreases like ln^2(a)/a, i.e. nothing grows faster
            than a ln a and the neglected part is O(ln^2 a) (rows 1-4: R itself is O(ln^2 a));
      (iii) the printed entries that differ from the derived ones are excluded numerically.
    No printed Table IV-VII entry is used.
Normalization: kappa^2 units for VIII and IX, raw units (no 1/12) for X, as printed.
Expected result: |fit - derived| < 1e-15 for every row; remainder shrinking ~ ln^2 a / a.
Runtime: about 15 s.
"""
import sympy as sp
import mpmath as mp
import engine_T31 as E
import printed_inputs as PI
import printed_targets as PT
import derived as DV

DPS = 150
mp.mp.dps = DPS
W = {'VIII': sp.Rational(1, 144), 'IX': 1, 'X': 1}          # X compared in its printed (raw) units
TAB = {'VIII': 'I', 'IX': 'II', 'X': 'III'}
PIECES = DV.PIECES

inp_e = DV.default_inputs()
key = {}
for K in (1, 2, 3, 4):
    for f in ('1/x', 'lnx/x', 'lnx', 'ln2x'):
        key[(K, f)] = E.asym(E.S(K, f), 6).subs(E.La, DV.La).subs(E.a, DV.a)
inp_e['key'] = key
inp_e['weight_in_entry'] = {'VIII': True, 'IX': True, 'X': False}
der = DV.assemble(inp_e)


def exact_row(row, w):
    n, lab, Et, N, coef = row
    tot = 0
    for (p, K) in PIECES[Et]:
        g = 0
        for f, c in coef.items():
            if f in ('lnx/x', '1/x'):
                g += c*E.S(K, f)
            elif f == 'Laa/x':
                g += c*(E.La*E.S(K, '1/x') + E.S(K, '1/x*lnap'))
        tot += E.a**(p - 2)*E.Dop_n(sp.expand(g), N)
    return sp.expand(w*tot)


def mpf_of(x):
    return mp.mpf(sp.N(x, DPS))


a_rem = [mp.mpf(10)**e for e in (3, 6, 10, 20, 30)]
a_fit = (mp.mpf(10)**25, mp.mpf(10)**30)
worst = mp.mpf(0)
for T in ('VIII', 'IX', 'X'):
    print(f"===== Table {T} =====")
    for row in PI.ROWS[TAB[T]]:
        n = row[0]
        ex = exact_row(row, W[T])
        dA, dB = der['rows'][T][n]['lead']
        a0 = der['rows'][T][n]['a0']
        a0f = sp.lambdify(DV.La, a0, modules='mpmath')

        def pred(av):
            return av*(mpf_of(dA)*mp.log(av) + mpf_of(dB)) + a0f(mp.log(av))

        # (i) fit
        g = [(E.numeric(ex, av, DPS) - a0f(mp.log(av)))/av for av in a_fit]
        A = (g[1] - g[0])/(mp.log(a_fit[1]) - mp.log(a_fit[0]))
        B = g[0] - A*mp.log(a_fit[0])
        err = max(abs(A - mpf_of(dA)), abs(B - mpf_of(dB)))
        worst = max(worst, err)
        # (ii) remainder
        rem = [abs(E.numeric(ex, av, DPS) - pred(av)) for av in a_rem]
        scaled = [rem[i]*a_rem[i]/mp.log(a_rem[i])**2 for i in range(len(a_rem))]
        # (iii) exclusion of the printed value
        pA, pB = PT.PRINTED[T][n]
        excl = ''
        if (pA, pB) != (dA, dB):
            excl = f"  | printed ({pA}, {pB}) excluded: |fit - printed| = {mp.nstr(max(abs(A - mpf_of(pA)), abs(B - mpf_of(pB))), 5)}"
        print(f" row {n}: fit (A, B) = ({mp.nstr(A, 15)}, {mp.nstr(B, 15)}); derived ({dA}, {dB});"
              f" |fit - derived| = {mp.nstr(err, 2)}{excl}")
        print(f"        |R - prediction| at a = 1e3,1e6,1e10,1e20,1e30: {[mp.nstr(r, 3) for r in rem]}"
              f"   (times a/ln^2 a: {[mp.nstr(s_, 3) for s_ in scaled]})")
print(f"largest |fit - derived| over all 24 rows: {mp.nstr(worst, 3)}  ->",
      "OK" if worst < mp.mpf(10)**-15 else "FAIL")
