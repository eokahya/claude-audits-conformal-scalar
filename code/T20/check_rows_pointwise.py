"""check_rows_pointwise.py -- pointwise test of the rows (1A), (2A), (7A), (B) of Tables XXI-XXXI.

Purpose
    For each audited term of (B.104) (kappa~^2 stripped), compare the brute-force normal part
    (brute.py: explicit coordinates, sympy, F = y^p, A = y^q, B = y^s) with
        S = sum over tables of  header * op[ f_op(term) ]          (pslib.py)
    for several row sets:
        printed            rows and header coefficients exactly as printed
        printed, eps1:-C1  same, but the (2A) row of Table XXVIII multiplied by -C1 (not -C2)
        derived            the T20 hand-derived rows (1A), (7A), (2A); canonical rows for (B)
        corrected          printed rows with the minimal correction of derived.py (2A, B)
    The ratio N/S must be +1 if the rows are right AND -iM^2 = +kappa~^2 sum op f; it would be
    -1 for the printed sign of (B.130).
Points: D = 4, 5, 6; two space-time points; exponents p generic and p = 1 - D/2 (the actual
    power of F), q, s generic.  40-digit arithmetic.
Expected: printed (1A), (7A) and all derived/corrected sets give N/S = 1 to ~1e-35; printed
    (2A) and (B) fail (relative deviations O(1)).
Runtime: ~1-2 min.
"""
import sympy as sp
import mpmath as mp
import brute
import pslib
import rowcalc as rc
import printed_inputs as PI
import derived as dv

mp.mp.dps = 40
R = sp.Rational
D = sp.Symbol('D')


def rows_from(dct):
    return {op: rc.to_list(row) for op, row in dct.items()}


def main():
    res = dv.assemble()
    sets = {}
    for term in ['1A', '7A', '2A', 'B']:
        pr = {op: PI.P[(op, t)] for (op, t) in PI.P if t == term}
        sets[(term, 'printed')] = (pr, dict(PI.HEAD[term]))
        if term == '2A':
            h = dict(PI.HEAD[term]); h['eps1'] = -PI.C1
            sets[(term, 'printed, eps1:-C1')] = (pr, h)
        hd = dv.DEFAULT_INPUTS['head'][term]
        if term in ('1A', '7A', '2A'):
            rows = rows_from(res['rows_' + term])
            sets[(term, 'derived')] = (rows, {op: hd for op in rows})
        else:
            rows = rows_from(res['canonical_B'])
            sets[(term, 'derived (canonical)')] = (rows, {op: hd for op in rows})
        if term in ('2A', 'B'):
            corr = dict(pr)
            corr.update(rows_from(res['mincorr_' + term]))
            sets[(term, 'corrected (min.)')] = (corr, {op: hd for op in corr})
            simple = dict(pr)
            for op in ('eps1', 'gamma1'):
                simple[op] = list(pr.get(op, [])) + PI_list(dv.SIMPLE_CORR[(term, op)])
            sets[(term, 'printed + compact corr.')] = (simple, {op: hd for op in simple})
    keymap = {'1A': 'T1A', '7A': 'T7A', '2A': 'T2A', 'B': 'TB'}
    pts = [(R(-7, 10), R(-3, 10), [R(3, 10), R(5, 11), R(2, 7), R(1, 3), R(2, 9)]),
           (R(-1, 2), R(-6, 5), [R(1, 2), R(7, 11), R(3, 7), R(2, 3), R(1, 5)])]
    H = R(13, 10)
    worst = {}
    for Dval in [4, 5, 6]:
        for (q, s) in [(R(7, 3), R(-5, 7))]:
            for p in [R(-13, 10), 1 - R(Dval, 2)]:
                T, _ = brute.terms(Dval, H, p, q, s)
                for (tv, tpv, xv) in pts:
                    sub, pt = brute.point(Dval, H, tv, tpv, xv[:Dval - 1])
                    assert pt['y'] > 0
                    for (term, name), (rows, head) in sets.items():
                        N = brute.evaluate(T[keymap[term]], sub)
                        S = pslib.op_sum(rows, p, {'A': q, 'B': s}, pt, Dval, head)
                        rel = abs(N - S) / abs(N)
                        print('D=%d p=%-6s pt=(%s,%s) %-3s %-24s N=%-22s S=%-22s N/S=%s'
                              % (Dval, p, tv, tpv, term, name, mp.nstr(N, 15), mp.nstr(S, 15),
                                 mp.nstr(N / S, 12)))
                        worst[(term, name)] = max(worst.get((term, name), 0), rel)
    print('\nSUMMARY: max relative deviation |N - S|/|N| over all D, points, exponents')
    for k, v in worst.items():
        print('   %-3s %-24s %s   %s' % (k[0], k[1], mp.nstr(v, 5), 'PASS' if v < 1e-30 else 'FAIL'))


def PI_list(lst):
    return [tuple(t) for t in lst]


if __name__ == '__main__':
    main()
