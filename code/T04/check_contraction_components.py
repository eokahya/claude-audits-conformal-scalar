"""check_contraction_components.py -- brute-force component contraction of A (26) -> A (60) -> A (66)/(67).

Paper A = arXiv:1409.7753v2.  Independent of derived.py (no use of the invariant basis or of its closed forms).
Adapted from the prior audit code/03_three_point_setup/check_47_49.py.

Purpose and equations checked
    (a) Structure lemma.  With a GENERIC two-point tensor X^{mu nu rho sigma}(x;x') (symmetric within each pair,
        no pair-exchange symmetry since x != x') and formal commuting derivative vectors P_mu (= d_mu, acting on the
        first argument) and Pp_mu (= d'_mu, second argument), the four terms obtained from A (24)-(25),
            d^2 d'^2 X^a_a^b_b - d_mu d_nu d'^2 X^{mu nu b}_b - d'_mu d'_nu d^2 X^a_a^{mu nu} + d_mu d_nu d'_a d'_b X^{mu nu a b},
        equal  Pi_{mu nu}(P) X^{mu nu rho sigma} Pi_{rho sigma}(Pp),  Pi_{mu nu}(P) = P_mu P_nu - eta_{mu nu} P.P .
        The printed (26) writes the second term with X^a_a^{mu nu} (trace on the x pair): different for a generic
        X, equal once X is pair-symmetric (as the propagator (42)-(46) is).
    (b) Contraction with A (42)-(46).  X = T^A dA + T^B dB + T^C dC with T^I built literally from A (32), (44)-(46)
        (printed_inputs.T_components); dI mark which scalar propagator is differentiated.  After A (61)
        (Pp_i -> -P_i on functions of x - x'), the result is compared with
          - the printed bracket of A (60)                               (expected: identical)
          - the seven structures of A (66) with the derived coefficients (expected: identical)
          - the seven structures with the printed A (67)                (expected: different; only C1c, C3c)
        D = 4, 5, 6 (exact rational arithmetic).
    (c) The printed index placement of (26) gives the same contraction for the actual propagator (pair-symmetric T^I).

Expected result   all True except the printed-(67) line (False), whose difference is exactly
                  (C1c_der - C1c_pr) d0^2 d0'^2 dC + (C3c_der - C3c_pr) nabla^2 (d0^2 + d0'^2) dC.
Runtime           ~10 s.        Run: python3 check_contraction_components.py
"""
import itertools
import sympy as sp
import printed_inputs as PI

dA, dB, dC = sp.symbols('dA dB dC')
Dsym = PI.D

# derived coefficients, written out here by hand (from the chapter), independent of derived.py
C_der = {'C1a': -4 * (Dsym - 1) / (Dsym - 3), 'C2a': -2 * (Dsym - 2) / (Dsym - 3), 'C3a': 4 * (Dsym - 2) / (Dsym - 3),
         'Cb': sp.Integer(4), 'C1c': 2 * (Dsym - 1)**2 / ((Dsym - 3) * (Dsym - 2)),
         'C2c': 2 / ((Dsym - 3) * (Dsym - 2)), 'C3c': -2 * (Dsym - 1) / ((Dsym - 3) * (Dsym - 2))}


def run(Dv):
    d = sp.Integer(Dv)
    R = range(Dv)
    eta = sp.diag(*([-1] + [1] * (Dv - 1)))
    ei = eta.inv()
    P = sp.symbols(f'P0:{Dv}')
    Pp = sp.symbols(f'Pp0:{Dv}')
    dot = lambda a, b: sum(ei[m, n] * a[m] * b[n] for m in R for n in R)
    PP, PpPp = dot(P, P), dot(Pp, Pp)
    quad = list(itertools.product(R, R, R, R))

    def bracket(X, placement='derived'):
        t1 = PP * PpPp * sum(eta[m, n] * eta[r, s] * X(m, n, r, s) for m, n, r, s in quad)
        t2 = -PpPp * sum(P[m] * P[n] * eta[r, s] * X(m, n, r, s) for m, n, r, s in quad)
        if placement == 'derived':      # d'_mu d'_nu d^2 acts on X^a_a^{mu nu}  (trace on x pair)
            t3 = -PP * sum(eta[m, n] * Pp[r] * Pp[s] * X(m, n, r, s) for m, n, r, s in quad)
        t4 = sum(P[m] * P[n] * Pp[r] * Pp[s] * X(m, n, r, s) for m, n, r, s in quad)
        if placement == 'printed':      # printed (26): BOTH middle terms act on X^a_a^{mu nu}
            t2 = -PpPp * sum(eta[a, b] * P[m] * P[n] * X(a, b, m, n) for a, b, m, n in quad)
            t3 = -PP * sum(eta[m, n] * Pp[r] * Pp[s] * X(m, n, r, s) for m, n, r, s in quad)
        return sp.expand(t1 + t2 + t3 + t4)

    def PiXPi(X):
        Pi = lambda V, VV, m, n: V[m] * V[n] - eta[m, n] * VV
        return sp.expand(sum(Pi(P, PP, m, n) * X(m, n, r, s) * Pi(Pp, PpPp, r, s) for m, n, r, s in quad))

    # ---- (a) generic X with UPPER indices, symmetric within pairs, no pair exchange ----
    pairs = [(i, j) for i in R for j in range(i, Dv)]
    Xs = {(A_, B_): sp.Symbol(f'X_{A_}_{B_}') for A_ in range(len(pairs)) for B_ in range(len(pairs))}
    Xg = lambda m, n, r, s: Xs[(pairs.index(tuple(sorted((m, n)))), pairs.index(tuple(sorted((r, s)))))]
    a1 = sp.expand(bracket(Xg) - PiXPi(Xg)) == 0
    a2 = sp.expand(bracket(Xg, 'printed') - bracket(Xg)) == 0
    # pair-symmetric generic X
    def Xsym(m, n, r, s):
        i1 = pairs.index(tuple(sorted((m, n))))
        i2 = pairs.index(tuple(sorted((r, s))))
        return Xs[(min(i1, i2), max(i1, i2))]
    a3 = sp.expand(bracket(Xsym, 'printed') - bracket(Xsym)) == 0

    # ---- (b) the graviton propagator (42)-(46): upper-index components ----
    Tl = PI.T_components(Dv)

    def Tup(I):
        return lambda m, n, r, s: ei[m, m] * ei[n, n] * ei[r, r] * ei[s, s] * Tl[I](m, n, r, s)   # eta diagonal
    TA, TB, TC = Tup('A'), Tup('B'), Tup('C')
    Xprop = lambda m, n, r, s: TA(m, n, r, s) * dA + TB(m, n, r, s) * dB + TC(m, n, r, s) * dC
    full = bracket(Xprop)
    hom = {Pp[i]: -P[i] for i in range(1, Dv)}          # A (61) on functions of x - x'
    fullh = sp.expand(full.subs(hom))
    lap = sum(P[i]**2 for i in range(1, Dv))
    d0, d0p = P[0], Pp[0]
    sub60 = {PI.d0: d0, PI.d0p: d0p, PI.L: lap}
    p60 = sp.expand(sum(PI.P60[I].subs(PI.D, d).subs(sub60) * dI for I, dI in zip('ABC', (dA, dB, dC))))

    def seven(C):
        C = {k: sp.sympify(v).subs(PI.D, d) for k, v in C.items()}
        return sp.expand(C['C1a'] * d0**2 * d0p**2 * dA + C['C2a'] * lap**2 * dA + C['C3a'] * lap * (d0**2 + d0p**2) * dA
                         + C['Cb'] * lap * d0 * d0p * dB
                         + C['C1c'] * d0**2 * d0p**2 * dC + C['C2c'] * lap**2 * dC + C['C3c'] * lap * (d0**2 + d0p**2) * dC)
    b1 = sp.expand(fullh - p60) == 0
    b2 = sp.expand(fullh - seven(C_der)) == 0
    diffp = sp.expand(seven(PI.P67) - fullh)
    b3 = diffp == 0
    expect = sp.expand(((PI.P67['C1c'] - C_der['C1c']) * d0**2 * d0p**2
                        + (PI.P67['C3c'] - C_der['C3c']) * lap * (d0**2 + d0p**2)).subs(PI.D, d) * dC)
    b4 = sp.expand(diffp - expect) == 0
    # (c) printed placement with the actual propagator
    c1 = sp.expand(bracket(Xprop, 'printed') - full) == 0
    return a1, a2, a3, b1, b2, b3, b4, c1


if __name__ == '__main__':
    for Dv in (4, 5, 6):
        a1, a2, a3, b1, b2, b3, b4, c1 = run(Dv)
        print(f'D={Dv}:')
        print('  (a) four-term bracket (placement from (24)-(25)) == Pi(P) X Pi(Pp), generic X   :', a1)
        print('      printed placement of (26) == derived placement, generic X (no pair symmetry):', a2)
        print('      printed placement == derived placement, pair-symmetric generic X            :', a3)
        print('  (b) contraction with T^A,T^B,T^C, after (61) == printed (60) bracket             :', b1)
        print('      == seven structures with DERIVED coefficients                                 :', b2)
        print('      == seven structures with PRINTED (67)                                         :', b3)
        print('      printed-(67) difference is exactly the C1c and C3c terms                      :', b4)
        print('  (c) printed placement with the actual propagator gives the same result            :', c1)
