"""check_G07_fourpoint.py -- G07 parts E4 and E5: the 4-point formal expressions A (21) and B (17) in the Weyl mode, and
the complete (3-point + 4-point) Weyl-mode Ward identity including its local terms.

Purpose
    (E4) With the pure-trace graviton two-point function <h_{mn}(x) h_{rs}(x')> = eta_{mn} eta_{rs} G(x;x') at
         coincidence, the conformal 4-point expression A (21) and the kinetic one B (17) must reproduce the Weyl-mode
         quartic couplings derived in check_G07_vertices.py:
             conformal:  -iM^2 = i (D-2) kappa^2/4 [ (D-4)/2 G2 + (D-6)/4 G11 ] delta^D,
             kinetic  :  -iM^2 = i kappa^2 (D-2)(D-4)/8 d_m [ g d^m delta^D ],
         with g = G(x;x), G2 = lim d_x^2 G (both derivatives on one leg), G11 = lim d_x . d_x' G (one per leg).
    (E5) Exact Weyl Ward identity for the whole one-loop self-mass of the Weyl mode.  The field redefinition
         chi = (1 + kappa sigma)^{(D-2)/4} phi~ gives <phi~ phi~'> = <Omega^-n Omega'^-n> i Delta exactly, hence
             -iM^2_3pt - iM^2_4pt = -kappa^2 d^2 d'^2 [a^2 G S] - i kappa^2 (a^2 - b) { d^2[g delta] + d'^2[g' delta] },
         a = (D-2)/4, b = a(a-1)/2, S = i Delta_cf.  The nonlocal part is the 3-point identity of E1/E2; this script
         checks the local part: the delta terms that the 3-point form produces through d^2 S = i delta, plus A (21) and
         B (17), must equal the local right-hand side.  Acting on a test function phi(x'):
             -a^2 (T1 + T2 + T3) + (D-2)/(2(D-1)) * [A (21) bracket] phi + d_m(Q^{mn} d_n phi)
                 = -(a^2 - b) [ d^2(g phi) + g d^2 phi ],                                    (common factor i kappa^2)
             T1 = [d_y^2 (G(x;y) phi(y))]_{y=x},  T2 = g d^2 phi,  T3 = d^2 (g phi).

Equations checked
    A (21) (printed placement of the derivatives, and T03-2's corrected placement) with the prefactor
    32(D-1) kappa~^2/(D-2) of A (19)/(21); B (17) (printed third coefficient -i/4 with T13-2's index repair, and
    T13-1's -i/2; coincident propagators per T13-2, and the literal (x;x') argument as a variant).

Method
    (E4) symbolic D, abstract contraction (g07_abstract.py) with r (x leg) and rp (x' leg); r.r -> G2, r.rp -> G11.
    (E5) symbolic D in the functional basis P1 = G2 phi, P2 = G11 phi, P3 = dg.dphi, P4 = g d^2 phi (symmetric G:
         d^2 g = 2 G2 + 2 G11, [d_y G]_{y=x} = dg/2), and independently with explicit component sums at D = 4 and 5,
         a random symmetric polynomial G(x;y) and a random polynomial phi(x) (exact sympy polynomials).
Expected result
    Ledger (T03-2 placement, -i/2, coincident arguments): E4 and E5 hold exactly for all D.
    Printed A (21) placement: fails for D != 4 (the difference is (D-2)(D-4)/8 (G11 - G2) kappa^2, zero at D = 4).
    Printed -i/4 in B (17): fails for every D, including D = 4 (difference D/4 * kappa^2 d.(g d delta)).
    Literal (x;x') argument in B (17): fails for D != 4.
Runtime
    About 1 second.
"""
import random
import time

import sympy as sp

import g07_abstract as G

t0 = time.time()
D = G.Dsym
kt2_over_k2 = ((D - 2) / (8 * (D - 1)))**2
pref21 = sp.factor(32 * (D - 1) / (D - 2) * kt2_over_k2)       # A (21) prefactor in units of kappa^2
a = (D - 2) / 4
b = a * (a - 1) / 2

# ============================================================================ (E4) A (21) and B (17) at coincidence
print('== (E4) 4-point expressions with <h h\'> = eta eta G at coincidence (symbolic D) ==')
print('  A (21) prefactor 32(D-1) kappa~^2/(D-2) = %s kappa^2' % pref21)
C21 = [1, -sp.Rational(1, 2), -sp.Rational(1, 2), -sp.Rational(3, 8), -sp.Rational(1, 2), sp.Rational(1, 2),
       sp.Rational(1, 4), sp.Rational(1, 8), sp.Rational(1, 4), -sp.Rational(1, 4)]


def a21_terms(placement):
    """The ten structures of A (21) with pure-trace X (WW channel): derivative vectors r (x leg), rp (x' leg)."""
    out = []
    # 1: d^l d'_m X^{mn}_{ln}  | corrected  d^l d_m X^{mn}_{ln}
    l, m, n = G.fresh(3)
    out.append(G.Gx(l) * (G.Gxp(m) if placement == 'printed' else G.Gx(m)) * G.X(m, n, l, n, 'WW'))
    # 2: d^l d'_l X^{mn}_{mn}  | corrected  d^l d_l X^{mn}_{mn}
    l, m, n = G.fresh(3)
    out.append(G.Gx(l) * (G.Gxp(l) if placement == 'printed' else G.Gx(l)) * G.X(m, n, m, n, 'WW'))
    # 3: d_m d'_n X^{mn a}_a   | corrected  d_m d_n X^a_a^{mn}
    m, n, al = G.fresh(3)
    if placement == 'printed':
        out.append(G.Gx(m) * G.Gxp(n) * G.X(m, n, al, al, 'WW'))
    else:
        out.append(G.Gx(m) * G.Gx(n) * G.X(al, al, m, n, 'WW'))
    # 4: d^l d'_l X^{mn}_{mn}   (both)
    l, m, n = G.fresh(3)
    out.append(G.Gx(l) * G.Gxp(l) * G.X(m, n, m, n, 'WW'))
    # 5: d_m d'_n X^a_a^{mn}    (both)
    m, n, al = G.fresh(3)
    out.append(G.Gx(m) * G.Gxp(n) * G.X(al, al, m, n, 'WW'))
    # 6: d^l d'_m X^{mn}_{ln}  | corrected  d_m d'^l X^{mn}_{ln}
    l, m, n = G.fresh(3)
    if placement == 'printed':
        out.append(G.Gx(l) * G.Gxp(m) * G.X(m, n, l, n, 'WW'))
    else:
        out.append(G.Gx(m) * G.Gxp(l) * G.X(m, n, l, n, 'WW'))
    # 7: d^m d'_l X^{ln}_{mn}   (both)
    l, m, n = G.fresh(3)
    out.append(G.Gx(m) * G.Gxp(l) * G.X(l, n, m, n, 'WW'))
    # 8: d_m d'^m X^a_a^b_b     (both)
    m, al, be = G.fresh(3)
    out.append(G.Gx(m) * G.Gxp(m) * G.X(al, al, be, be, 'WW'))
    # 9: d^l d'_l X^a_a^b_b     | corrected  d^m d_m X^a_a^b_b
    l, al, be = G.fresh(3)
    out.append(G.Gx(l) * (G.Gxp(l) if placement == 'printed' else G.Gx(l)) * G.X(al, al, be, be, 'WW'))
    # 10: d_m d'_n X^a_a^{mn}   | corrected  d_m d_n X^{mn a}_a
    m, n, al = G.fresh(3)
    if placement == 'printed':
        out.append(G.Gx(m) * G.Gxp(n) * G.X(al, al, m, n, 'WW'))
    else:
        out.append(G.Gx(m) * G.Gx(n) * G.X(m, n, al, al, 'WW'))
    return out


G2s, G11s, gs = sp.symbols('G2 G11 g')
weyl_conf = sp.expand((D - 2) / 4 * ((D - 4) / 2 * G2s + (D - 6) / 4 * G11s))
res21 = {}
for pl in ('corrected', 'printed'):
    br = sp.expand(sum(c * G.evaluate(t) for c, t in zip(C21, a21_terms(pl))))
    br = br.subs({G.dot('r', 'r'): G2s, G.dot('r', 'rp'): G11s, G.dot('rp', 'rp'): G2s})
    val = sp.expand(pref21 * br)
    res21[pl] = val
    diff = sp.factor(sp.simplify(val - weyl_conf))
    print('  A (21), %-9s placement: -iM^2_4pt,conf / (i kappa^2 delta) = %s' % (pl, sp.collect(sp.factor_terms(val), [G2s, G11s])))
    print('       minus Weyl prediction = %s   [zero at D=4: %s, at D=5: %s]'
          % (diff, sp.simplify(diff.subs(D, 4)) == 0, sp.simplify(diff.subs(D, 5)) == 0))


def b17_Q(c3, Dv=D):
    """<Q^{mn}> o_m d_n for the pure trace at coincidence; coefficients (1/8, -1/4, -c3, +1) of B (17)/(B.17')."""
    al, rh, m, n = G.fresh(4)
    t1 = G.V('o', m) * G.V('d', m) * G.X(al, al, rh, rh, 'WW')            # (1/8) d^m[ i[^a_a D^r_r] d_m delta ]
    al, be, m = G.fresh(3)
    t2 = G.V('o', m) * G.V('d', m) * G.X(al, be, al, be, 'WW')            # -(1/4) d^m[ i[^{ab} D_{ab}] d_m delta ]
    al, rh, sg = G.fresh(3)
    t3 = G.V('o', rh) * G.V('d', sg) * G.X(al, al, rh, sg, 'WW')          # -c3 d_r[ i[^a_a D^{rs}] d_s delta ]
    al, rh, sg = G.fresh(3)
    t4 = G.V('o', al) * G.V('d', sg) * G.X(al, rh, rh, sg, 'WW')          # + d^a[ i[_{ar} D^{rs}] d_s delta ]
    return sp.expand(sp.Rational(1, 8) * G.evaluate(t1) - sp.Rational(1, 4) * G.evaluate(t2)
                     - c3 * G.evaluate(t3) + G.evaluate(t4)).subs(G.dot('d', 'o'), 1)


weyl_kin = sp.expand((D - 2) * (D - 4) / 8)
kq = {}
for lab, c3 in (('(B.17\') -i/2', sp.Rational(1, 2)), ('printed -i/4', sp.Rational(1, 4))):
    val = sp.factor(b17_Q(c3))
    kq[lab] = val
    diff = sp.factor(sp.simplify(val - weyl_kin))
    print('  B (17), %-13s: -iM^2_K4pt = i kappa^2 * %s * d_m[g d^m delta] ; minus Weyl prediction = %s  [zero at D=4: %s]'
          % (lab, val, diff, sp.simplify(diff.subs(D, 4)) == 0))
print('  Weyl predictions: conformal (D-2)/4[(D-4)/2 G2 + (D-6)/4 G11], kinetic (D-2)(D-4)/8 (from check_G07_vertices.py)')

# ============================================================================ (E5a) symbolic D, functional basis
print('\n== (E5a) complete local Weyl Ward identity, symbolic D (functional basis, symmetric G) ==')
P1, P2, P3, P4 = sp.symbols('P1 P2 P3 P4')   # G2 phi, G11 phi, dg.dphi, g d^2 phi ; d^2 g = 2 G2 + 2 G11
# 3-point local terms: T1 = G2 phi + 2 [d_y G].dphi + g d^2 phi = P1 + P3 + P4 ; T2 = P4 ; T3 = d^2(g phi)
T123 = (P1 + P3 + P4) + P4 + (2 * P1 + 2 * P2 + 2 * P3 + P4)
rhs = -(a**2 - b) * ((2 * P1 + 2 * P2 + 2 * P3 + P4) + P4)


def conf_on_phi(val):          # val = c2 G2 + c11 G11 (per i kappa^2 delta) acting on phi
    return val.subs({G2s: P1, G11s: P2})


def kin_on_phi(coef, literal=False):   # coef * d_m(g d^m phi); literal (x;x'): extra d_m([d_y^m G] phi) = (1/2) d.(dg phi)
    out = coef * (P3 + P4)
    if literal:
        out += coef * (P1 + P2 + sp.Rational(1, 2) * P3)
    return out


cases = [('ledger: A (21) T03 placement, (B.17\') -i/2, coincident', res21['corrected'], kq['(B.17\') -i/2'], False),
         ('printed A (21) placement', res21['printed'], kq['(B.17\') -i/2'], False),
         ('printed -i/4 in B (17)', res21['corrected'], kq['printed -i/4'], False),
         ('literal (x;x\') argument in B (17)', res21['corrected'], kq['(B.17\') -i/2'], True),
         ('all three printed readings', res21['printed'], kq['printed -i/4'], True)]
for lab, cv, kc, lit in cases:
    lhs = -a**2 * T123 + conf_on_phi(cv) + kin_on_phi(kc, lit)
    r = sp.expand(lhs - rhs)
    coeffs = [sp.factor(sp.simplify(r.coeff(P))) for P in (P1, P2, P3, P4)]
    print('  %-55s residual coefficients of (P1,P2,P3,P4): %s' % (lab, coeffs))
    print('  %-55s   at D=4: %s ; at D=5: %s' % ('', [sp.simplify(c.subs(D, 4)) for c in coeffs],
                                                    [sp.simplify(c.subs(D, 5)) for c in coeffs]))

# ============================================================================ (E5b) explicit polynomials at D = 4, 5
print('\n== (E5b) the same identity with explicit component sums, random symmetric polynomial G and polynomial phi ==')


def run_explicit(Dv, seed=11):
    rng = random.Random(seed + Dv)
    X = sp.symbols('x0:%d' % Dv)
    Y = sp.symbols('y0:%d' % Dv)
    eta = [-1] + [1] * (Dv - 1)

    def rpoly(vars_a, vars_b, nterms):
        e = sp.Integer(0)
        for _ in range(nterms):
            mon = sp.Integer(1)
            for _ in range(rng.randint(0, 2)):
                mon *= vars_a[rng.randrange(Dv)]
            for _ in (range(rng.randint(0, 2)) if vars_b else []):
                mon *= vars_b[rng.randrange(Dv)]
            e += sp.Rational(rng.randint(-5, 5) or 1, rng.randint(1, 4)) * mon
        return e
    p = rpoly(X, Y, 14)
    Gxy = sp.expand(p + p.subs({**{X[i]: Y[i] for i in range(Dv)}, **{Y[i]: X[i] for i in range(Dv)}}, simultaneous=True))
    phi = rpoly(X, None, 8) + X[0] * X[1] * X[2]
    coinc = {Y[i]: X[i] for i in range(Dv)}
    box = lambda F, V: sum(eta[m] * sp.diff(F, V[m], 2) for m in range(Dv))
    av = sp.Rational(Dv - 2, 4)
    bv = av * (av - 1) / 2
    g = Gxy.subs(coinc)
    phiY = phi.subs({X[i]: Y[i] for i in range(Dv)}, simultaneous=True)
    T1 = box(Gxy * phiY, Y).subs(coinc)
    T2 = g * box(phi, X)
    T3 = box(g * phi, X)
    # pure-trace X^{mn rs}(x;y) = eta^{mn} eta^{rs} G ; lower: X^{mn}_{rs} = eta_rr eta_ss X^{mnrs}
    def Xu(m, n, r, s):
        return (eta[m] if m == n else 0) * (eta[r] if r == s else 0) * Gxy
    rng_ = range(Dv)
    dX = lambda F, i: sp.diff(F, X[i])      # x leg
    dY = lambda F, i: sp.diff(F, Y[i])      # x' leg

    def a21(placement):
        def pr(F, i, j):        # first derivative on x leg (index i), second on x' (printed) or x (corrected)
            return dY(dX(F, i), j) if placement == 'printed' else dX(dX(F, i), j)
        t = [0] * 10
        # 1: d^l d_m X^{mn}_{ln}
        t[0] = sum(eta[l] * pr(eta[l] * eta[n] * Xu(m, n, l, n), l, m) for l in rng_ for m in rng_ for n in rng_)
        # 2: d^l d_l X^{mn}_{mn}
        t[1] = sum(eta[l] * pr(eta[m] * eta[n] * Xu(m, n, m, n), l, l) for l in rng_ for m in rng_ for n in rng_)
        # 3: printed d_m d'_n X^{mn a}_a ; corrected d_m d_n X^a_a^{mn}
        if placement == 'printed':
            t[2] = sum(dY(dX(eta[al] * Xu(m, n, al, al), m), n) for m in rng_ for n in rng_ for al in rng_)
        else:
            t[2] = sum(dX(dX(eta[al] * Xu(al, al, m, n), m), n) for m in rng_ for n in rng_ for al in rng_)
        # 4: d^l d'_l X^{mn}_{mn}
        t[3] = sum(eta[l] * dY(dX(eta[m] * eta[n] * Xu(m, n, m, n), l), l) for l in rng_ for m in rng_ for n in rng_)
        # 5: d_m d'_n X^a_a^{mn}
        t[4] = sum(dY(dX(eta[al] * Xu(al, al, m, n), m), n) for m in rng_ for n in rng_ for al in rng_)
        # 6: printed d^l d'_m X^{mn}_{ln} ; corrected d_m d'^l X^{mn}_{ln}
        if placement == 'printed':
            t[5] = sum(eta[l] * dY(dX(eta[l] * eta[n] * Xu(m, n, l, n), l), m) for l in rng_ for m in rng_ for n in rng_)
        else:
            t[5] = sum(eta[l] * dY(dX(eta[l] * eta[n] * Xu(m, n, l, n), m), l) for l in rng_ for m in rng_ for n in rng_)
        # 7: d^m d'_l X^{ln}_{mn}
        t[6] = sum(eta[m] * dY(dX(eta[m] * eta[n] * Xu(l, n, m, n), m), l) for l in rng_ for m in rng_ for n in rng_)
        # 8: d_m d'^m X^a_a^b_b
        t[7] = sum(eta[m] * dY(dX(eta[al] * eta[be] * Xu(al, al, be, be), m), m) for m in rng_ for al in rng_ for be in rng_)
        # 9: d^l d_l X^a_a^b_b
        t[8] = sum(eta[l] * pr(eta[al] * eta[be] * Xu(al, al, be, be), l, l) for l in rng_ for al in rng_ for be in rng_)
        # 10: printed d_m d'_n X^a_a^{mn} ; corrected d_m d_n X^{mn a}_a
        if placement == 'printed':
            t[9] = sum(dY(dX(eta[al] * Xu(al, al, m, n), m), n) for m in rng_ for n in rng_ for al in rng_)
        else:
            t[9] = sum(dX(dX(eta[al] * Xu(m, n, al, al), m), n) for m in rng_ for n in rng_ for al in rng_)
        br = sum(c * tt for c, tt in zip(C21, t))
        pref = sp.Rational(Dv - 2, 2 * (Dv - 1))
        return sp.expand(pref * br.subs(coinc) * phi)

    def b17(c3, literal):
        # Q^{mn}(x;y) for the pure trace, coefficients (1/8, -1/4, -c3, +1)
        def Q(m, n):
            tr2 = sum(eta[al] * eta[rh] * Xu(al, al, rh, rh) for al in rng_ for rh in rng_)
            hh = sum(eta[al] * eta[be] * Xu(al, be, al, be) for al in rng_ for be in rng_)
            t3 = sum(eta[al] * Xu(al, al, m, n) for al in rng_)
            t4 = sum(eta[r] * Xu(m, r, r, n) for r in rng_)
            return (sp.Rational(1, 8) * (eta[m] if m == n else 0) * tr2 - sp.Rational(1, 4) * (eta[m] if m == n else 0) * hh
                    - c3 * t3 + t4)
        tot = 0
        for m in rng_:
            for n in rng_:
                q = Q(m, n)
                if q == 0:
                    continue
                if literal:
                    inner = dY(q * phiY, n).subs(coinc)        # [d_{y n}(Q(x;y) phi(y))]_{y=x}
                else:
                    inner = q.subs(coinc) * dX(phi, n)
                tot += dX(inner, m)
        return sp.expand(tot)

    rhs_ = -(av**2 - bv) * (box(g * phi, X) + g * box(phi, X))
    out = {}
    for lab, pl, c3, lit in (('ledger', 'corrected', sp.Rational(1, 2), False),
                             ('printed A (21) placement', 'printed', sp.Rational(1, 2), False),
                             ('printed -i/4 in B (17)', 'corrected', sp.Rational(1, 4), False),
                             ('literal (x;x\') argument in B (17)', 'corrected', sp.Rational(1, 2), True)):
        lhs_ = -av**2 * (T1 + T2 + T3) + a21(pl) + b17(c3, lit)
        r = sp.expand(lhs_ - rhs_)
        out[lab] = (r == 0, len(sp.Add.make_args(r)) if r != 0 else 0)
    return out


for Dv in (4, 5):
    tD = time.time()
    res = run_explicit(Dv)
    print('  D=%d: %s   [%.1f s]' % (Dv, '; '.join('%s: %s' % (k, 'holds' if v[0] else 'FAILS (%d terms)' % v[1])
                                              for k, v in res.items()), time.time() - tD))
print('\ntotal runtime %.1f s' % (time.time() - t0))
