"""check_2A_relations.py -- exact row-by-row relations between the printed and the derived (2A) rows.

Purpose
    Verifies (normal form rowcalc.canon: general D, arbitrary F, A) the relations quoted in the
    T20 notes, with w = I[F'A'] - 2 I^2[F'A'']:
        zeta : printed = derived - I^2[w]
        eps2 : printed = derived + 4 w
        eps1 : printed = derived + 4(y-2) w + 2(D-1) I[w] + 32 I^3[F'A'']   (row of Table XXVIII)
        gamma1: printed == -64(D-1) I^2[F'A''];  gamma2: printed == 0;  delta, eps3 identical
    and the lemma  zeta I^2[w] = eps1[4(y-2)w + 2(D-1)I[w]] + 4 eps2[w]  (as (u,y) triples),
    which together give  printed - derived = eps1[32 I^3[F'A'']] + gamma1[-64(D-1) I^2[F'A'']]
                                           = gamma1[128 (y-2) I[F'A'']] + gamma2[128 I[F'A'']].
Expected: all True.  Runtime: ~3 s.
"""
import sympy as sp
import rowcalc as rc
import derived as dv
import printed_inputs as PI

D = sp.Symbol('D')
r = PI.r


def main():
    der = dv.base_rows()['2A']
    pr = {op: rc.from_list(PI.P[(op, '2A')]) for op in ['zeta', 'eps2', 'eps1', 'gamma1', 'gamma2', 'delta', 'eps3']}
    w = rc.from_list([r(1, 0, 1, 0, 1, 1, 'A'), r(-2, 0, 2, 0, 1, 2, 'A')])
    print('zeta  : printed = derived - I^2[w]                        :',
          rc.equal(pr['zeta'], rc.add(der['zeta'], rc.scale(rc.integ(w, 2), -1))))
    print('eps2  : printed = derived + 4 w                           :',
          rc.equal(pr['eps2'], rc.add(der['eps2'], rc.scale(w, 4))))
    g = rc.add(rc.scale(rc.ymul(w), 4), rc.scale(w, -8), rc.scale(rc.integ(w), 2 * (D - 1)))
    extra = rc.add(g, rc.from_list([r(32, 0, 3, 0, 1, 2, 'A')]))
    print("eps1  : printed = derived + 4(y-2)w + 2(D-1)I[w] + 32I^3[F'A''] :",
          rc.equal(pr['eps1'], rc.add(der['eps1'], extra)))
    print("gamma1: printed == -64(D-1) I^2[F'A'']                     :",
          rc.equal(pr['gamma1'], rc.from_list([r(-64 * (D - 1), 0, 2, 0, 1, 2, 'A')])))
    print('gamma2: printed == 0                                      :', rc.canon(pr['gamma2']) == {})
    print('delta, eps3 identical                                     :',
          rc.equal(pr['delta'], der['delta']), rc.equal(pr['eps3'], der['eps3']))
    T1 = rc.triple('zeta', rc.integ(w, 2))
    T2 = rc.total_triple({'eps1': g, 'eps2': rc.scale(w, 4)}, {'eps1': 1, 'eps2': 1})
    print('lemma zeta I^2[w] = eps1[...] + 4 eps2[w]                 :', all(rc.equal(T1[i], T2[i]) for i in range(3)))
    h = rc.from_list([r(1, 0, 1, 0, 1, 2, 'A')])
    A1 = rc.total_triple({'eps1': rc.from_list([r(32, 0, 3, 0, 1, 2, 'A')]),
                          'gamma1': rc.from_list([r(-64 * (D - 1), 0, 2, 0, 1, 2, 'A')])}, {'eps1': 1, 'gamma1': 1})
    A2 = rc.total_triple({'gamma1': rc.add(rc.scale(rc.ymul(h), 128), rc.scale(h, -256)),
                          'gamma2': rc.scale(h, 128)}, {'gamma1': 1, 'gamma2': 1})
    print("eps1[32I^3] + gamma1[-64(D-1)I^2] = gamma1[128(y-2)h] + gamma2[128h] :",
          all(rc.equal(A1[i], A2[i]) for i in range(3)))


if __name__ == '__main__':
    main()
