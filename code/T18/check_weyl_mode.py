"""check_weyl_mode.py -- T18 pure-trace (Weyl-mode) test of the cross structure B (28) and of its normalization.

Purpose
    Internal check of the RELATIVE factor between the conformal vertex (B (19), coupling kappa~) and the kinetic
    vertex (B (21), coupling kappa).  The rescaled matter action is Weyl invariant, so a pure-trace graviton
    h_{mu nu} = eta_{mu nu} sigma couples only through the scalar equation of motion:
        L_K3 + L_3 |_{h = eta sigma} = (D-2) kappa/4 * sigma phi d^2 phi   (+ total derivative),
    hence, with <sigma sigma> = G, the sum of the three 3-point parts must take the EOM form
        CC + cross(3K) + cross(K3) + KK = -c^2 { d^2 d'^2[G u] + d^2[G d'^2 u] + d'^2[G d^2 u] + G d^2 d'^2 u },
        c = (D-2) kappa/4,  u = i Delta_cf,
    which for x != x' (d^2 u = 0) reduces to -c^2 d^2 d'^2 [G u]  (global test G07 in its simplest form).
Method
    (a) Exact formal test (all functions): derivatives are formal vectors with the Leibniz rule, outer derivative at x
        = q + r (q on u, r on G), at x' = q' + r'.  The printed formal expressions A (26) = B (20) [CC], B (28) [both
        orderings] and B (22) [KK] are contracted in components at D = 4, 5 with the pure-trace propagator
        i[_{mn} Delta_{rs}] -> eta_{mn} eta_{rs} G, with free prefactors; the prefactors that reproduce the EOM form
        are solved for.
    (b) Pointwise test with true derivatives (sympy) at D = 4: u = (Delta x^2)^(1-D/2) (rescaled CC propagator up to
        normalization), G = (a a')^p (Delta x^2)^s with p = 3/10, s = -7/10, at three spacelike pairs, 30 digits.
Expected result
    (a) unique solution: CC prefactor -4 kappa~^2 (printed -kappa~^2, cf. task T04), cross prefactor kappa kappa~
        (printed kappa~^2), given the KK prefactor kappa^2 of B (22).  Sequential pass: with the CC prefactor fixed
        to the corrected -4 kappa~^2 of ledger entry T04-1 and KK = kappa^2 (T14), the cross prefactor alone is
        solved for: p_x = kappa kappa~.
    (b) the derived normalizations satisfy the identity to ~1e-25 relative; the printed ones do not.
Runtime
    About 2 s.
"""
import sympy as sp
import mpmath as mp

kappa = sp.Symbol('kappa', positive=True)


def kt_of(Dv):
    return sp.Rational(Dv - 2, 8 * (Dv - 1)) * kappa


# ------------------------------------------------------------------------------------------------ (a) formal
def formal_parts(Dv):
    eta = [(-1 if m == 0 else 1) for m in range(Dv)]
    q, r = list(sp.symbols('q0:%d' % Dv)), list(sp.symbols('r0:%d' % Dv))
    qp, rp = list(sp.symbols('qp0:%d' % Dv)), list(sp.symbols('rp0:%d' % Dv))
    P = [q[m] + r[m] for m in range(Dv)]          # outer derivative at x  = on u + on G
    Pp = [qp[m] + rp[m] for m in range(Dv)]       # outer derivative at x' = on u + on G
    up = lambda v: [eta[m] * v[m] for m in range(Dv)]
    dot = lambda a_, b_: sum(eta[m] * a_[m] * b_[m] for m in range(Dv))
    rng = range(Dv)
    g = lambda m, n: eta[m] if m == n else 0       # eta_{mn} = eta^{mn}
    # pure-trace graviton two-point function: i[_{mn} D_{rs}] = eta_{mn} eta_{rs} G -> with indices raised the same
    Tpt = lambda m, n, r_, s: g(m, n) * g(r_, s)
    tr1 = lambda r_, s: sum(eta[a_] * Tpt(a_, a_, r_, s) for a_ in rng)          # i[^a_a D^{rs}]
    trtr = sum(eta[a_] * eta[b_] * Tpt(a_, a_, b_, b_) for a_ in rng for b_ in rng)
    Ru, Rpu, Ppu, Pu, Qu, Qpu = up(r), up(rp), up(Pp), up(P), up(q), up(qp)
    # CC, A (26) = B (20) structure (prefactor stripped): u { d^2 d'^2 i[^a_a D^b_b] - [d_m d_n d'^2 + d'_m d'_n d^2]
    #                                                      i[^a_a D^{mn}] + d_m d_n d'_a d'_b i[^{mn} D^{ab}] }
    rr, rrp = dot(r, r), dot(rp, rp)
    CC = (rr * rrp * trtr
          - sum((Ru[m] * Ru[n] * rrp + Rpu[m] * Rpu[n] * rr) * tr1(m, n) for m in rng for n in rng)
          + sum(Ru[m] * Ru[n] * Rpu[a_] * Rpu[b_] * Tpt(m, n, a_, b_) for m in rng for n in rng for a_ in rng for b_ in rng))
    # cross, B (28) bracket (prefactor stripped), both orderings, printed index placement
    X3K = (2 * sum(Ppu[m] * Qpu[n] * rr * tr1(m, n) for m in rng for n in rng)
           - dot(Pp, qp) * rr * trtr
           - 2 * sum(Ppu[m] * Qpu[n] * Ru[a_] * Ru[b_] * Tpt(m, n, a_, b_) for m in rng for n in rng for a_ in rng for b_ in rng)
           + dot(Pp, qp) * sum(Ru[a_] * Ru[b_] * tr1(a_, b_) for a_ in rng for b_ in rng))
    XK3 = (2 * sum(Pu[m] * Qu[n] * rrp * tr1(m, n) for m in rng for n in rng)
           - dot(P, q) * rrp * trtr
           - 2 * sum(Pu[m] * Qu[n] * Rpu[a_] * Rpu[b_] * Tpt(m, n, a_, b_) for m in rng for n in rng for a_ in rng for b_ in rng)
           + dot(P, q) * sum(Rpu[a_] * Rpu[b_] * tr1(a_, b_) for a_ in rng for b_ in rng))
    # KK, B (22) bracket (prefactor stripped):
    #  1/2 d_a d'^n[i[^{ab} D^r_r] d_b d'_n u] - d_a d'_r[i[^{ab} D^{rs}] d_b d'_s u]
    #  - 1/4 d^m d'^n[i[^a_a D^r_r] d_m d'_n u] + 1/2 d^m d'_r[i[^a_a D^{rs}] d_m d'_s u]
    KK = (sp.Rational(1, 2) * sum(Pu[a_] * Qu[b_] * tr1(a_, b_) for a_ in rng for b_ in rng) * dot(Pp, qp)
          - sum(Pu[a_] * Qu[b_] * Ppu[r_] * Qpu[s] * Tpt(a_, b_, r_, s) for a_ in rng for b_ in rng for r_ in rng for s in rng)
          - sp.Rational(1, 4) * dot(P, q) * dot(Pp, qp) * trtr
          + sp.Rational(1, 2) * dot(P, q) * sum(Ppu[r_] * Qpu[s] * tr1(r_, s) for r_ in rng for s in rng))
    # EOM target (without -c^2): d^2 d'^2[G u] + d^2[G d'^2 u] + d'^2[G d^2 u] + G d^2 d'^2 u
    target = dot(P, P) * dot(Pp, Pp) + dot(P, P) * dot(qp, qp) + dot(Pp, Pp) * dot(q, q) + dot(q, q) * dot(qp, qp)
    allv = q + r + qp + rp
    return [sp.expand(e) for e in (CC, X3K + XK3, KK, target)], allv


def part_a():
    print('(a) exact formal test, pure-trace propagator, printed formal structures A (26)=B (20), B (28), B (22)')
    for Dv in (4, 5):
        (CC, X, KK, target), allv = formal_parts(Dv)
        kt = kt_of(Dv)
        c2 = (sp.Rational(Dv - 2, 4) * kappa)**2
        lcc, lx = sp.symbols('lambda_CC lambda_x')
        # sum with free prefactors (CC: lcc * printed, cross: lx * printed), KK printed (kappa^2)
        expr = sp.expand(lcc * (-kt**2) * CC + lx * kt**2 * X + kappa**2 * KK + c2 * target)
        eqs = sp.Poly(expr, *allv).coeffs()
        sol = sp.solve(eqs, [lcc, lx], dict=True)
        printed_ok = sp.expand(expr.subs({lcc: 1, lx: 1})) == 0
        print('  D = %d: printed prefactors (-kt^2, kt^2, kappa^2) satisfy the EOM identity: %s' % (Dv, printed_ok))
        print('         solution for the multipliers of the printed prefactors: %s' % sol)
        if sol:
            s = sol[0]
            print('         -> CC prefactor = %s (= -4 kappa~^2: %s);  cross prefactor = %s (= kappa kappa~: %s)'
                  % (sp.factor(s[lcc] * (-kt**2)), sp.simplify(s[lcc] * (-kt**2) + 4 * kt**2) == 0,
                     sp.factor(s[lx] * kt**2), sp.simplify(s[lx] * kt**2 - kappa * kt) == 0))
        # sensitivity: cross normalization alone wrong (kt^2) with CC corrected
        bad = sp.expand(expr.subs({lcc: 4, lx: 1})) == 0
        good = sp.expand(expr.subs({lcc: 4, lx: kappa / kt})) == 0
        print('         CC corrected, cross printed (kappa~^2): %s;  CC corrected, cross kappa kappa~: %s' % (bad, good))
        # sequential pass: CC prefactor fixed to the corrected -4 kappa~^2 (ledger T04-1), KK = kappa^2 (T14 (1));
        # solve for the cross prefactor p_x alone (no assumption about it)
        px = sp.Symbol('p_x')
        expr_seq = sp.expand(-4 * kt**2 * CC + px * X + kappa**2 * KK + c2 * target)
        sol_seq = sp.solve(sp.Poly(expr_seq, *allv).coeffs(), [px], dict=True)
        print('         sequential (CC = -4 kappa~^2 from T04-1, KK = kappa^2): p_x = %s ; = kappa kappa~: %s'
              % ([sp.factor(s[px]) for s in sol_seq],
                 len(sol_seq) == 1 and sp.simplify(sol_seq[0][px] - kappa * kt) == 0))


# ------------------------------------------------------------------------------------------------ (b) pointwise
def part_b():
    print('(b) pointwise test with true derivatives, D = 4, u = (Dx^2)^(1-D/2), G = (a a\')^p (Dx^2)^s')
    Dv = 4
    mp.mp.dps = 30
    X = sp.symbols('x0:4'); Xp = sp.symbols('y0:4')
    Hh = sp.Rational(1)
    a = -1 / (Hh * X[0]); ap = -1 / (Hh * Xp[0])
    eta = [-1, 1, 1, 1]
    dx2 = sum(eta[m] * (X[m] - Xp[m])**2 for m in range(Dv))
    u = dx2**(1 - sp.Rational(Dv, 2))
    p_, s_ = sp.Rational(3, 10), sp.Rational(-7, 10)
    G = (a * ap)**p_ * dx2**s_
    d = lambda f, m: sp.diff(f, X[m])
    dp = lambda f, m: sp.diff(f, Xp[m])
    box = lambda f: sum(eta[m] * d(d(f, m), m) for m in range(Dv))
    boxp = lambda f: sum(eta[m] * dp(dp(f, m), m) for m in range(Dv))
    Dd = sp.Integer(Dv)
    # reduced pure-trace forms (each equals its printed structure on eta eta, see part (a)):
    #   CC  : (D-1)^2 u d^2 d'^2 G
    #   3K  : -(D-1)(D-2) d'_m[d'^m u d^2 G],  K3: -(D-1)(D-2) d_m[d^m u d'^2 G]
    #   KK  : -(D-2)^2/4 d_m d'_n[d^m d'^n u G]
    bxG = box(G); bxpG = boxp(G)
    CC = (Dd - 1)**2 * u * box(bxpG)
    X3K = -(Dd - 1) * (Dd - 2) * sum(eta[m] * dp(dp(u, m) * bxG, m) for m in range(Dv))
    XK3 = -(Dd - 1) * (Dd - 2) * sum(eta[m] * d(d(u, m) * bxpG, m) for m in range(Dv))
    KK = -(Dd - 2)**2 / 4 * sum(eta[m] * eta[n] * d(dp(d(dp(u, n), m) * G, n), m) for m in range(Dv) for n in range(Dv))
    target = box(boxp(G * u))
    pts = [((-1.3, 0.2, -0.4, 0.7), (-0.9, 1.1, 0.3, -0.5)),
           ((-2.0, 0.0, 0.5, 0.1), (-1.6, -0.8, 1.2, 0.9)),
           ((-0.7, 0.9, -1.0, 0.0), (-1.1, 0.0, 0.4, 1.3))]
    kt = kt_of(Dv)
    c2 = (sp.Rational(Dv - 2, 4) * kappa)**2
    fns = [sp.lambdify(X + Xp, e, 'mpmath') for e in (CC, X3K + XK3, KK, target)]
    for pt in pts:
        args = [mp.mpf(str(v)) for v in pt[0] + pt[1]]
        dx2v = sum(eta[m] * (args[m] - args[4 + m])**2 for m in range(Dv))
        vals = [f(*args) for f in fns]
        kv = 1
        ktv = mp.mpf(Dv - 2) / (8 * (Dv - 1))
        c2v = (mp.mpf(Dv - 2) / 4)**2
        derived = -4 * ktv**2 * vals[0] + kv * ktv * vals[1] + kv**2 * vals[2]
        printed = -ktv**2 * vals[0] + ktv**2 * vals[1] + kv**2 * vals[2]
        tgt = -c2v * vals[3]
        print('  Dx^2 = %s:  rel.res. derived = %s ;  printed = %s'
              % (mp.nstr(dx2v, 4), mp.nstr(abs(derived - tgt) / abs(tgt), 3), mp.nstr(abs(printed - tgt) / abs(tgt), 3)))


if __name__ == '__main__':
    print('== T18: Weyl-mode (pure-trace) test of the relative normalization of the three 3-point parts ==')
    part_a()
    part_b()
