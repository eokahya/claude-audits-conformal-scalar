"""check_contractions.py -- T18 brute-force component contractions of the cross part, B (28) -> (104), (113)-(120).

Purpose
    Independent component-level check of the tensor contractions of the kinetic-conformal cross part of
    Paper B (arXiv:1704.05880v3), for both vertex orderings, at D = 4..9.
Method
    Literal component arrays of B (42)-(44) (printed_inputs.T_components).  Derivatives are formal commuting vectors
    (adapted from the prior audit's check_47_49.py):
        ordering 3K (conformal at x, kinetic at x'):  Pp (outer, at x', acts on everything), Qp (on i Delta_cf),
                                                      R (at x, on the graviton propagator);
        ordering K3 (kinetic at x, conformal at x'):   P, Q, Rp (computed separately, not by symmetry).
    Route V   (vertex level):  -iM^2 = i*i * V(x) V(x') T  with V_C = 2 kappa~ (eta^{rs} R.R - R^r R^s) and
              V_K = -kappa (P^m Q^n - eta^{mn} P.Q/2), the vertex functions of B (19), (21) with the prior 3-point
              rule (KW07 audit Ch. 3 Task 6).  This route does not use (28).
    Route 28  the printed bracket of B (28), with the printed index placement, prefactor kept as a symbol.
    Then: each of the eight terms of (28) against the printed (113)-(120) (both '=' forms of (113), (114));
    the sum against the printed (104) with (105); the pair symmetry of T^I (index-slot question).
    General D: the closed forms of derived.py (general-D interpolation from an independent basis) are compared with
    the literal-T components at D = 4..9; every coefficient is N(D)/((D-3)(D-2)) with deg N <= 4, so agreement at
    six values of D establishes the identity for all D.
Expected result
    Route V == kappa kappa~ x (28-bracket) for both orderings; printed prefactor kappa~^2 differs by 8(D-1)/(D-2);
    (113)-(120) and (104)/(105) agree term by term with the bracket (per prefactor); T^I pair symmetric.
Runtime
    About 20 s.
"""
import sympy as sp
from itertools import product

import printed_inputs as PI
import printed_targets as PT
import derived as DV

kappa, kt = sp.symbols('kappa kappa_t')
dA, dB, dC = sp.symbols('dA dB dC')
PROP = {'A': dA, 'B': dB, 'C': dC}
D = PI.D


def setup(Dv):
    eta = [[(-1 if (m == 0 and q == 0) else (1 if m == q else 0)) for q in range(Dv)] for m in range(Dv)]
    T = PI.T_components(Dv)
    return eta, T


def ups(v, eta):
    return [eta[m][m] * v[m] for m in range(len(v))]


def dot(u, v, eta):
    return sum(eta[m][m] * u[m] * v[m] for m in range(len(u)))


def route_V(Dv, order):
    """i*i * V(x) V(x') T with both vertex functions written out (no use of (28))."""
    eta, T = setup(Dv)
    if order == '3K':
        Po, Qs, Rg = DV.formal_vectors(Dv, ('Pp', 'Qp', 'R'))
    else:
        Po, Qs, Rg = DV.formal_vectors(Dv, ('P', 'Q', 'Rp'))
    Ru, Pu, Qu = ups(Rg, eta), ups(Po, eta), ups(Qs, eta)
    RR, PQ = dot(Rg, Rg, eta), dot(Po, Qs, eta)
    VC = lambda r, s: 2 * kt * (eta[r][s] * RR - Ru[r] * Ru[s])              # conformal vertex function (upper)
    VK = lambda m, q: -kappa * (Pu[m] * Qu[q] - sp.Rational(1, 2) * eta[m][q] * PQ)   # kinetic vertex function
    idx = list(product(range(Dv), repeat=4))
    tot = 0
    for I, dI in PROP.items():
        s = 0
        for (r, s_, m, q) in idx:
            if order == '3K':      # graviton two-point function: x-pair (r s_) first, x'-pair (m q) second
                tv = T[I](r, s_, m, q)
                if tv != 0:
                    s += VC(r, s_) * VK(m, q) * tv
            else:                  # K3: x-pair (kinetic, m q) first, x'-pair (conformal, r s_) second
                tv = T[I](m, q, r, s_)
                if tv != 0:
                    s += VK(m, q) * VC(r, s_) * tv
        tot += sp.I * sp.I * s * dI
    return sp.expand(tot), (Po, Qs, Rg)


def route_28_terms(Dv, order, slots='printed'):
    """The four terms of the printed (28) bracket (weights 2,-1,-2,1, prefactor 1), printed index placement.
    3K: 2 d'_m[d'_n iDcf d_r d^r i[^{mn} D^g_g]] - d'_m[d'^m iDcf d^2 i[^a_a D^g_g]]
        - 2 d'_m[d'_n iDcf d_r d_s i[^{mn} D^{rs}]] + d'_m[d'^m iDcf d_r d_s i[^a_a D^{rs}]]
    (printed: the x'-pair m n stands in the FIRST slot; slots='derived' puts the x-pair first)."""
    eta, T = setup(Dv)
    if order == '3K':
        Po, Qs, Rg = DV.formal_vectors(Dv, ('Pp', 'Qp', 'R'))
    else:
        Po, Qs, Rg = DV.formal_vectors(Dv, ('P', 'Q', 'Rp'))
    Ru, Pu, Qu = ups(Rg, eta), ups(Po, eta), ups(Qs, eta)
    RR, PQ = dot(Rg, Rg, eta), dot(Po, Qs, eta)
    rng = range(Dv)

    def Tsl(I, a1, a2, b1, b2):
        # (a1 a2) = pair contracted with the vertex at the 'outer' point, (b1 b2) = the other pair
        if order == '3K':
            # outer point x' ; printed: x'-pair first; derived: x-pair first
            return T[I](a1, a2, b1, b2) if slots == 'printed' else T[I](b1, b2, a1, a2)
        else:
            # K3 printed (117)-(120): i[^{mn} D^{..}] with m n (x-pair, outer point x) first = derived placement
            return T[I](a1, a2, b1, b2) if slots == 'printed' else T[I](a1, a2, b1, b2)

    out = {}
    for I, dI in PROP.items():
        t1 = 2 * sum(Pu[m] * Qu[q] * RR * eta[g][g] * Tsl(I, m, q, g, g) for m in rng for q in rng for g in rng)
        t2 = -PQ * RR * sum(eta[al][al] * eta[g][g] * Tsl(I, al, al, g, g) for al in rng for g in rng)
        t3 = -2 * sum(Pu[m] * Qu[q] * Ru[r] * Ru[s] * Tsl(I, m, q, r, s)
                      for m in rng for q in rng for r in rng for s in rng)
        t4 = PQ * sum(eta[al][al] * Ru[r] * Ru[s] * Tsl(I, al, al, r, s) for al in rng for r in rng for s in rng)
        for t, e in zip((1, 2, 3, 4), (t1, t2, t3, t4)):
            out[(t, I)] = sp.expand(e)
    return out, (Po, Qs, Rg)


def table_to_poly(tab, vecs, Dv):
    inv = DV.invariant_exprs(*vecs, Dv)
    return sp.expand(sum(v.subs(D, Dv) * inv[i] * PROP[I] for (i, I), v in tab.items()))


def first_forms(vecs, Dv):
    """The first '=' forms of (113) and (114) (with d^2 unexpanded), per kappa~^2, 3K ordering."""
    Pp, Qp, R = vecs
    S = lambda X, Y: sum(X[i] * Y[i] for i in range(1, Dv))
    box = -R[0]**2 + S(R, R)
    d = sp.Integer(Dv)
    f113 = (-8 / (d - 3) * S(Pp, Qp) * box * dA + 8 / (d - 2) * Pp[0] * Qp[0] * box * dC
            + 8 / ((d - 3) * (d - 2)) * S(Pp, Qp) * box * dC)
    f114 = (4 * (d - 1) / (d - 3) * S(Pp, Qp) * box * dA - 4 * (d - 1) / (d - 3) * Pp[0] * Qp[0] * box * dA
            - 8 / ((d - 3) * (d - 2)) * S(Pp, Qp) * box * dC + 8 / ((d - 3) * (d - 2)) * Pp[0] * Qp[0] * box * dC)
    return sp.expand(f113), sp.expand(f114)


if __name__ == '__main__':
    print('== T18: component contractions of the cross part (literal T^A, T^B, T^C of B (42)-(44)) ==')
    out = DV.assemble()
    pref_d = out['prefactor_28']                       # kappa*kappa~ (as a function of kappa, D)
    allok = True
    for Dv in (4, 5, 6, 7, 8, 9):
        eta, T = setup(Dv)
        # pair symmetry and within-pair symmetry of T^I
        idx = list(product(range(Dv), repeat=4))
        pair_sym = all(T[I](m, q, r, s) == T[I](r, s, m, q) for I in 'ABC' for (m, q, r, s) in idx)
        within = all(T[I](m, q, r, s) == T[I](q, m, r, s) == T[I](m, q, s, r) for I in 'ABC' for (m, q, r, s) in idx)
        line = ['D=%d: T^I pair-symmetric %s, within-pair symmetric %s' % (Dv, pair_sym, within)]
        for order in ('3K', 'K3'):
            rv, vecs = route_V(Dv, order)
            r28, _ = route_28_terms(Dv, order, 'printed')
            r28d, _ = route_28_terms(Dv, order, 'derived')
            br = sp.expand(sum(sp.expand(e) * PROP[I] for (t, I), e in r28.items()))
            brd = sp.expand(sum(sp.expand(e) * PROP[I] for (t, I), e in r28d.items()))
            # route V = c * bracket ; solve for c
            c = sp.Symbol('c')
            sol = sp.solve(sp.Poly(sp.expand(rv - c * br), *(vecs[0] + vecs[1] + vecs[2] + [dA, dB, dC])).coeffs(), c)
            cval = sol[c] if isinstance(sol, dict) else (sol[0] if sol else None)
            ok_c = sp.simplify(cval - kappa * kt) == 0
            ok_slots = sp.expand(br - brd) == 0
            # per-term vs printed (113)-(120)
            names = {('3K', 1): '113', ('3K', 2): '114', ('3K', 3): '115', ('3K', 4): '116',
                     ('K3', 1): '117', ('K3', 2): '118', ('K3', 3): '119', ('K3', 4): '120'}
            per = []
            for t in (1, 2, 3, 4):
                e = sp.expand(sum(r28[(t, I)] * PROP[I] for I in 'ABC'))
                ptab = PT.TERMS[names[(order, t)]]
                pp = table_to_poly(ptab, vecs, Dv)
                per.append(sp.expand(e - pp) == 0)
            # first '=' forms of (113), (114)
            ff = ''
            if order == '3K':
                f113, f114 = first_forms(vecs, Dv)
                e1 = sp.expand(sum(r28[(1, I)] * PROP[I] for I in 'ABC'))
                e2 = sp.expand(sum(r28[(2, I)] * PROP[I] for I in 'ABC'))
                ff = ' first forms (113),(114): %s,%s' % (sp.expand(e1 - f113) == 0, sp.expand(e2 - f114) == 0)
            # sum vs printed (104) (per prefactor), and vs derived closed forms (general-D tables)
            p104 = table_to_poly(PT.T104_3K if order == '3K' else PT.T104_K3, vecs, Dv)
            ok104 = sp.expand(br - p104) == 0
            dtot = table_to_poly(out['total_3K'], vecs, Dv)
            ok_gen = sp.expand(br - dtot) == 0
            okterms_gen = all(sp.expand(sum(r28[(t, I)] * PROP[I] for I in 'ABC')
                                        - table_to_poly(out['terms'][t], vecs, Dv)) == 0 for t in (1, 2, 3, 4))
            allok &= ok_c and ok_slots and all(per) and ok104 and ok_gen and okterms_gen
            line.append('  %s: routeV = c*(28-bracket) with c = %s [== kappa*kappa~: %s]; printed vs derived slots '
                        'equal: %s; per-term == printed (%s)-(%s): %s;%s sum == printed (104): %s; '
                        'general-D closed forms (sum, per term): %s, %s'
                        % (order, sp.sstr(cval), ok_c, ok_slots, names[(order, 1)], names[(order, 4)], per, ff,
                           ok104, ok_gen, okterms_gen))
        print('\n'.join(line))
    print('\nPrefactor: derived kappa*kappa~ =', sp.sstr(sp.factor(pref_d)), '; printed (28)/(104)/(113)-(120): kappa~^2;',
          'ratio =', sp.sstr(sp.factor(sp.simplify(pref_d / PT.PREFACTOR_28))), '(=12 at D=4:',
          sp.simplify((pref_d / PT.PREFACTOR_28).subs(D, 4)), ')')
    print('ALL structural checks passed:', allok)
