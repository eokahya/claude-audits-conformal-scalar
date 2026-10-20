"""check_exact_P.py -- exact (u, y) expansion of the (1A), (2A), (B) terms; exact comparison of row sets.

Purpose
    1. Validates derived.exact_P (radial chain rule, abstract F, A, B, general D) against the
       explicit-coordinate brute force (brute.py) at numerical points, D = 4, 5, 6.
    2. Exact symbolic comparison (general D, arbitrary F, A, B) of every row set with the exact
       expansion, via the normal form rowcalc.canon:
            residual_i = canon( sum_op head*triple_i(op[f_op]) - pref*P_i ),  i = 0, 1, 2.
       For the printed (2A) and (B) sets the residual is printed in the normal form; it is
       nonzero in P0, P1 and zero in P2 (the u^2 sector).
Expected: item 1 ratios = 1; item 2 residuals = 0 for the derived/corrected sets and for the
    printed (1A); nonzero (P0, P1 only) for the printed (2A) (with either header reading) and (B).
Runtime: ~30 s.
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


def eval_P(P, p, ex, pt, Dval):
    u = (pt['a']**2 + pt['ap']**2) / (pt['a'] * pt['ap'])
    pre = mp.mpf(sp.N((pt['a'] * pt['ap'])**(R(Dval, 2) + 1) * pt['H']**4, 50))
    tot = 0
    for i, Pi in enumerate(P):
        ps = pslib.row_ps(rc.to_list(Pi), p, ex, Dval)
        tot += mp.mpf(sp.N(u, 50))**i * pslib.evalps(ps, pt['y'])
    return pre * tot


def main():
    P = {k: dv.exact_P(k) for k in ['1A', '2A', 'B']}
    H = R(13, 10)
    print('1. exact_P versus brute force (ratio brute / (pref * exact_P))')
    for Dval in [4, 5, 6]:
        p, q, s = R(-13, 10), R(7, 3), R(-5, 7)
        T, _ = brute.terms(Dval, H, p, q, s)
        for (tv, tpv, xv) in [(R(-7, 10), R(-3, 10), [R(3, 10), R(5, 11), R(2, 7), R(1, 3), R(2, 9)]),
                              (R(-1, 2), R(-6, 5), [R(1, 2), R(7, 11), R(3, 7), R(2, 3), R(1, 5)])]:
            sub, pt = brute.point(Dval, H, tv, tpv, xv[:Dval - 1])
            for k, key, pref in [('1A', 'T1A', PI.C1), ('2A', 'T2A', -PI.C1), ('B', 'TB', PI.C1)]:
                N = brute.evaluate(T[key], sub)
                E = pref * eval_P(P[k], p, {'A': q, 'B': s}, pt, Dval)
                print('   D=%d pt=(%s,%s) %-2s ratio = %s' % (Dval, tv, tpv, k, mp.nstr(N / E, 25)))
    print('\n2. exact normal-form residuals  canon(sum head*op[f] - pref*P)  (general D, arbitrary F, A, B)')
    res = dv.assemble()
    prefs = {'1A': PI.C1, '2A': -PI.C1, 'B': PI.C1}

    def report(label, k, rows, head):
        rows = {op: (rc.from_list(r_) if isinstance(r_, list) else r_) for op, r_ in rows.items()}
        T = rc.total_triple(rows, head)
        for i in range(3):
            resid = rc.canon(rc.add(T[i], rc.scale(P[k][i], -prefs[k])))
            print('   %-36s P%d residual: %s' % (label, i, rc.pretty(resid)))
    for k in ['1A', '2A', 'B']:
        pr = {op: PI.P[(op, t)] for (op, t) in PI.P if t == k}
        report('printed %s' % k, k, pr, PI.HEAD[k])
        if k == '2A':
            h = dict(PI.HEAD[k]); h['eps1'] = -PI.C1
            report('printed 2A, eps1 header -C1', k, pr, h)
        hd = dv.DEFAULT_INPUTS['head'][k]
        if k in ('1A', '2A'):
            report('derived %s' % k, k, res['rows_' + k], {op: hd for op in res['rows_' + k]})
        else:
            report('derived B (canonical)', k, res['canonical_B'], {op: hd for op in res['canonical_B']})
        if k in ('2A', 'B'):
            corr = dict(pr)
            for op in ('eps1', 'gamma1'):
                corr[op] = list(pr.get(op, [])) + list(dv.SIMPLE_CORR[(k, op)])
            report('printed %s + compact correction' % k, k, corr, {op: hd for op in corr})


if __name__ == '__main__':
    main()
