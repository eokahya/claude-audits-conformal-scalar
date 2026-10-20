"""check_seq_hidden_delta.py -- T18 sequential pass: inner and hidden delta-function content of the cross part.

Purpose
    Independent checks (separate from derived.py) of the delta-function statements of the T18 sequential pass for
    the kinetic-conformal cross part of Paper B (arXiv:1704.05880v3), B (104)-(108):
    (a) Normalization of the kink rule with the Feynman i*delta regulator of B (31)/(58).  For
        G = c(eta, eta') (Dx^2)^alpha,  Dx^2 = r^2 - (|eta - eta'| - i eps)^2,
        d_0^2 G contains 2 dG/d|Deta| delta(Deta) = 4 i eps c alpha (r^2 + eps^2)^(alpha-1) delta(Deta).
        Its integral over the D-1 spatial directions is eps-independent only for the propagator power
        alpha = 1 - D/2, where it equals -2 i c (D-2) pi^(D/2)/Gamma(D/2) delta^D; higher powers give O(eps^(2 alpha+D-2)).
        Hence d_0^2 i Delta_cf -> -i delta^D (no power of a) and d_0^2 F(y) -> -i a^(2-D) delta^D (B (60) with the
        unmixed sign).  The radial integral is evaluated numerically (mpmath quad) at D = 3, 3.7, 4, 5.
    (b) Inner delta of terms 5, 6 of (104) (the A-C cancellation of (106)-(107)): with the T02-2 reading of
        B (47)-(48) ('i Delta_cf' = F(y)) the leading singular terms of i Delta_A and i Delta_C coincide and the delta
        parts cancel exactly; with the literal reading the sum is -i C4 (a^(2-D) - 1) delta^D (it multiplies
        [d_0 i Delta_cf](x;x) = 0 in dim reg, so (108) holds either way).  Term 2: inner delta times [d_i i Delta_cf](x;x).
    (c) Hidden delta content of the normal and log parts in the kink convention of (60) (outer d'_0 meets the inner
        d'_0 on i Delta_cf: d'_0^2 i Delta_cf -> -i delta^D, times the coincident graviton factor), per term and both
        orderings, from the coincidence data of task T03 (S^I_ab = P(s_I eta_ab + delta_IA u_a u_b), P = k H^2 a^2):
        a route independent of the y^1 coefficients used in derived.py.  Compared with derived.assemble().
    (d) Consistency of the kink convention with the propagator equation: for a constant graviton factor the
        3K bracket d'_mu[d'^mu i Delta_cf c] must give c d^2 i Delta_cf = i c delta^D.
    (e) d3 shares (T10 units k/H^2) and D = 4 values in units i kappa^2 H^4 a^2/(16 pi^2), with the corrected
        prefactor kappa kappa~ and, for comparison only, with the printed kappa~^2.
Expected result
    (a) I(D) = pi^(D/2)/Gamma(D/2) to 25 digits at every D, independent of eps; subleading power -> 0 linearly.
    (b) 0 with the T02-2 reading; -4 i (D-1)(a^(2-D) - 1)/(D-3) with the literal one.
    (c) equal to derived.py: terms 3+4 (normal) d3 = (D^2-2D+2)/D, terms 5+6 (normal) d3 = 1, terms 5+6 (log)
        d3 = -(D-2)/(D-3), total (D^3-5D^2+7D-6)/(D(D-3)) = 3/2 at D = 4.
    (d) True.   (e) total +3 i kappa^2 H^4 a^2 delta^4/(16 pi^2) (normal +7, log -4).
Runtime
    About 5 s (sympy + four 1-D mpmath quadratures).
"""
import sympy as sp
import mpmath as mp

import printed_inputs as PI
import derived as DV

D, H, a, kappa = PI.D, PI.H, PI.a, PI.kappa
Nrm = PI.Nrm


def part_a():
    print('(a) kink rule with the Feynman i*eps regulator: delta(Deta) part of d_0^2 [c (Dx^2)^alpha]')
    mp.mp.dps = 30
    ok = True
    for Dv in (mp.mpf(3), mp.mpf('3.7'), mp.mpf(4), mp.mpf(5)):
        omega = 2 * mp.pi**((Dv - 1) / 2) / mp.gamma((Dv - 1) / 2)          # area of S^(D-2)
        for eps in (mp.mpf(1), mp.mpf('0.37')):
            I = omega * mp.quad(lambda r: r**(Dv - 2) * eps * (r**2 + eps**2)**(-Dv / 2), [0, eps, 10 * eps, mp.inf])
            ref = mp.pi**(Dv / 2) / mp.gamma(Dv / 2)
            good = abs(I / ref - 1) < mp.mpf(10)**-25
            ok = ok and good
        # delta coefficient for alpha = 1 - D/2: 4 i c alpha I = -2 i c (D-2) pi^(D/2)/Gamma(D/2); flat c:
        c_flat = mp.gamma(Dv / 2 - 1) / (4 * mp.pi**(Dv / 2))
        coeff = 4 * c_flat * (1 - Dv / 2) * mp.pi**(Dv / 2) / mp.gamma(Dv / 2)     # times i
        print('    D = %-4s  integral / (pi^(D/2)/Gamma(D/2)) = 1 (eps = 1, 0.37): %s ;  flat i Delta_cf: d_0^2 -> %s i delta^D'
              % (mp.nstr(Dv, 3), good, mp.nstr(coeff, 12)))
        ok = ok and abs(coeff + 1) < mp.mpf(10)**-25
    # subleading power alpha = 2 - D/2 (next term of A, B, C): coefficient ~ eps (cutoff R = 1), D = 4
    Dv = mp.mpf(4)
    omega = 2 * mp.pi**((Dv - 1) / 2) / mp.gamma((Dv - 1) / 2)
    vals, lin = [], True
    for eps in (mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')):
        J = omega * mp.quad(lambda r: r**(Dv - 2) * eps * (r**2 + eps**2)**(2 - Dv / 2 - 1), [0, eps, 1])
        exact = 4 * mp.pi * eps * (1 - eps * mp.atan(1 / eps))          # closed form at D = 4, alpha = 0
        lin = lin and abs(J / exact - 1) < mp.mpf(10)**-20
        vals.append(J)
    print('    alpha = 2 - D/2 (D = 4, R = 1): J(eps) for eps = 1e-2, 1e-3, 1e-4 =', [mp.nstr(v, 6) for v in vals],
          '= 4 pi eps (1 - eps atan(1/eps)) -> 0 linearly:', lin)
    print('    => d_0^2 F(y) -> -i (a a\')^(1-D/2) delta^D = -i a^(2-D) delta^D; only the leading power matters.')
    return ok and lin


def part_b():
    print('(b) inner delta of terms 5, 6 of (104) (A - C), and term 2')
    C1, C4 = sp.Integer(4), 4 * (D - 1) / (D - 3)
    lam_F = -sp.I * a**(2 - D)            # unmixed delta coefficient of a propagator whose leading term is F(y)
    lam_flat = -sp.I                      # ... whose leading term is the flat i Delta_cf = (a a')^(D/2-1) F
    corr = sp.simplify(C4 * (lam_F - lam_F))
    lit = sp.factor(C4 * (lam_F - lam_flat))
    print('    T02-2 reading (i Delta_A, i Delta_C both lead with F(y)): C4 (lambda_A - lambda_C) =', corr)
    print('    literal reading (i Delta_C leads with (a a\')^(D/2-1) F):  C4 (lambda_A - lambda_C) =', sp.sstr(lit),
          ' -> multiplies [d_0 i Delta_cf](x;x) = 0 in dim reg')
    der = DV.assemble({'lead': {'A': sp.gamma(D / 2 - 1), 'B': a**(D - 2) * sp.gamma(D / 2 - 1),
                                'C': a**(D - 2) * sp.gamma(D / 2 - 1)}})
    same_lit = sp.simplify(der['local_I4'] - lit) == 0
    print('    derived.py, literal-reading variant agrees:', same_lit)
    t2 = sp.simplify(-C1 * 2 * lam_F)
    print('    term 2: -C1 (d_0^2 + d\'_0^2) i Delta_A -> inner delta coefficient', sp.sstr(t2),
          'x [d_i i Delta_cf](x;x) = 0 (odd; dim-reg coincidence rule)')
    return corr == 0 and same_lit


def part_c():
    print('(c) hidden delta content (kink convention), per term, both orderings, from the T03 coincidence data')
    T3 = PI.COINCIDENCE_T03
    sA, sC = T3['s_A'], T3['s_C']
    C2, C3, C4 = 4 * (D - 2) / (D - 3), 4 / (D - 3), 4 * (D - 1) / (D - 3)
    # coincident graviton factors in units P = k H^2 a^2  (eta_00 = -1, sum_i eta_ii = D-1)
    lapA, d00A = sA * (D - 1), -sA                # A(y) part
    lapC, d00C = sC * (D - 1), -sC
    d00L = T3['log_uu']                           # k ln(a a'):  d_0^2 -> u_0 u_0 = 1 (in units P); nabla^2 -> 0
    # each ordering: outer d'_0 x inner d'_0 on i Delta_cf gives -i delta^D times the graviton factor
    X = {'terms 3+4, normal (A, C)': 2 * (-C2 * lapA + C3 * lapC),
         'terms 5+6, normal (A, C)': 2 * C4 * (d00A - d00C),
         'terms 5+6, log (k ln aa\')': 2 * C4 * d00L}
    der = DV.assemble()['hidden_delta']
    ok = True
    kfac = (D - 2) / (8 * (D - 1))                # kappa kappa~ / kappa^2
    for name, x in X.items():
        x = sp.factor(sp.simplify(x))
        d3 = sp.factor(sp.simplify(-kfac * x))
        same = sp.simplify(x - der[name]['X_over_P']) == 0 and sp.simplify(d3 - der[name]['d3']) == 0
        ok = ok and same
        print('    %-26s X/P = %-50s d3 = %-28s (= derived.py: %s)' % (name, sp.sstr(x), sp.sstr(d3), same))
    tot = sp.factor(sp.simplify(sum(X.values())))
    sameT = sp.simplify(tot - der['total']['X_over_P']) == 0
    print('    total X/P =', sp.sstr(tot), '(= derived.py:', sameT, ')')
    # cross-check of the y^1 coefficients against T03: A'(0) = k (D-1)/(2D), C'(0) = k/(D(D-2))
    k = PI.INPUTS['45']['k']
    Ap0 = Nrm * PI.INPUTS['46']['data']['c_int'](1) / 4
    Cp0 = Nrm * PI.INPUTS['48']['data']['c_int'](1) / 4
    okA = sp.simplify(sp.gammasimp(Ap0 / k) - (D - 1) / (2 * D)) == 0
    okC = sp.simplify(sp.gammasimp(Cp0 / k) - 1 / (D * (D - 2))) == 0
    print("    y^1 coefficients of B (46), (48) agree with T03: A'(0) = k(D-1)/(2D):", okA, "; C'(0) = k/(D(D-2)):", okC)
    return ok and sameT and okA and okC, X


def part_d():
    print('(d) kink convention vs the propagator equation, constant graviton factor c:')
    c = sp.Symbol('c')
    # 3K bracket d'_mu[d'^mu i Delta_cf c] = -<00> + <ii>; kink rule: <00> -> -i c delta, <ii> -> 0
    val = -(-sp.I * c) + 0
    print('    -<00> + <ii> ->', val, '; c d^2 i Delta_cf = i c delta^D:', sp.simplify(val - sp.I * c) == 0)
    return sp.simplify(val - sp.I * c) == 0


def part_e(X):
    print('(e) D = 4 values, units i kappa^2 H^4 a^2 delta^4/(16 pi^2) (k = H^2/(8 pi^2) = 2 H^2/(16 pi^2) at D = 4)')
    for label, pref in (('corrected kappa kappa~', (D - 2) / (8 * (D - 1))),
                        ('printed kappa~^2 (comparison only)', ((D - 2) / (8 * (D - 1)))**2)):
        vals = {}
        for name, x in X.items():
            # -i pref kappa^2 x k H^2 a^2 delta = i kappa^2 H^4 a^2/(16 pi^2) * (-2 pref x)
            vals[name] = sp.nsimplify(sp.limit(-2 * pref * x, D, 4))
        print('    %-36s' % label, {k_: str(v) for k_, v in vals.items()}, ' total =', sum(vals.values()))
    return True


if __name__ == '__main__':
    print('== T18 sequential pass: inner and hidden delta-function content of the cross part ==')
    ra = part_a()
    rb = part_b()
    rc, X = part_c()
    rd = part_d()
    re_ = part_e(X)
    print('all checks passed:', all([ra, rb, rc, rd, re_]))
