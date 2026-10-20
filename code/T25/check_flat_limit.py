"""
check_flat_limit.py -- T25: flat-space limit of the cross part (the check proposed after Paper B (179), not done there).

Purpose
    The most singular part of the de Sitter graviton propagator is the flat de Donder propagator B (179), and
    the rescaled scalar propagator is the flat massless one.  In the flat limit (H -> 0 at fixed conformal
    coordinates, a -> 1) only S1 = a^2 Box^2 survives among the counterterm structures, so the flat cross kernel
    fixes d1 exactly in D.  This script derives the flat kernel from scratch and checks the corrected Totals.

Checks
  (a) <R1(x) P_{rho sigma}(x')> = 2 (d_rho d_sigma - eta_{rho sigma} d^2) i Delta  with the flat de Donder tensor
      T = eta_{a r} eta_{b s} + eta_{a s} eta_{b r} - 2/(D-2) eta_{ab} eta_{rs}, R1 = d^a d^b h_ab - d^2 h,
      P = h - eta h/2: explicit components at D = 4, 5 and 6, generic function i Delta(x).
  (b) Flat cross kernel (both orderings, definition sign, per kappa kappa~; B (28') of T18):
        (3K) + (K3) = -4 d_mu{d_nu G d^mu d^nu G} + contact = -4 d^2(d G . d G)  for x != x',
      G = c_G (x^2)^(1-D/2), c_G = Gamma(D/2-1)/(4 pi^(D/2));  hence
        flat kernel = -D(D-1)(D-2)^2 Gamma(D/2-1)^2/(2 pi^D) (x^2)^(-D)        (exact in D).
  (c) Flat limits of the corrected representations (T22):  R3 -> gamma1[c_D y^-D] only;  R2 -> beta2, gamma1,
      gamma2 (c_D, c_Dp1), delta, eps1, eps2 terms.  Both must equal (b) pointwise, exactly in D.
  (d) Local part of (b) in flat dimensional regularization, with the flat limit of B (145) fixing the scale
      (mu = H/2):  -iM^2_flat,loc = i kappa^2 d1 d^4 delta^D with
        d1 = H^(D-4)/(4pi)^(D/2) Gamma(D/2)/((D-4)(D-3)) b1,   b1 = -1/(D-1)   (kappa kappa~ weight),
      i.e. the S1 Total must be -8/(D-2) exactly in D (table units).  Compared with R3, R2 and the printed (160).
Method: exact sympy (symbolic D for (b)-(d), explicit components for (a)).
Expected: (a)-(c) hold exactly; (d) b1 = -1/(D-1); R3 reproduces it exactly in D, R2 at D = 4 (pole) only (the
    O(D-4) difference is printed as information), printed (160) x 8(D-1)/(D-2) exactly.   Runtime: about 25 s.
Run:  python3 check_flat_limit.py
"""
import itertools
import sympy as sp

import corrected_inputs as CI
import printed_targets as PT
import derived as DV

D = sp.Symbol('D')
ok_all = True


def report(label, ok):
    global ok_all
    ok_all &= bool(ok)
    print('   %-92s %s' % (label, 'OK' if ok else 'FAIL'))


# ------------------------------------------------------------------------------------------------ (a)
def check_a(Dn):
    X = sp.symbols('x0:%d' % Dn)
    f = sp.Function('f')(*X)
    eta = sp.diag(-1, *([1] * (Dn - 1)))
    up = lambda m: eta[m, m]          # eta^{mm} = eta_{mm} for the diagonal metric
    T = lambda a, b, r, s: eta[a, r] * eta[b, s] + eta[a, s] * eta[b, r] - sp.Rational(2, Dn - 2) * eta[a, b] * eta[r, s]
    d = lambda e, m: sp.diff(e, X[m])
    box = lambda e: sum(up(m) * d(d(e, m), m) for m in range(Dn))
    ok = True
    for r, s in itertools.product(range(Dn), repeat=2):
        # <R1(x) h_rs(x')> with R1 = d^a d^b h_ab - d^2 eta^{ab} h_ab (derivatives on the x leg)
        R1h = sum(up(a) * up(b) * T(a, b, r, s) * d(d(f, a), b) for a in range(Dn) for b in range(Dn)) \
            - box(sum(up(a) * T(a, a, r, s) for a in range(Dn)) * f)
        # trace over (r, s) for P = h - eta h/2
        trace = sum(up(rr) * (sum(up(a) * up(b) * T(a, b, rr, rr) * d(d(f, a), b) for a in range(Dn) for b in range(Dn))
                              - box(sum(up(a) * T(a, a, rr, rr) for a in range(Dn)) * f)) for rr in range(Dn))
        R1P = R1h - sp.Rational(1, 2) * eta[r, s] * trace
        target = 2 * (d(d(f, r), s) - eta[r, s] * box(f))
        ok &= sp.simplify(R1P - target) == 0
    return ok


def main():
    print('(a) flat contraction <R1(x) P_rs(x\')> = 2 (d_r d_s - eta_rs d^2) i Delta (explicit components)')
    for Dn in (4, 5, 6):
        report('D = %d' % Dn, check_a(Dn))

    # -------------------------------------------------------------------------------------------- (b)
    print('(b) flat cross kernel, pointwise, exact in D')
    t, r = sp.symbols('t r', positive=True)          # t = Delta eta, r = |Delta x|
    x2 = r**2 - t**2
    cG = sp.gamma(D / 2 - 1) / (4 * sp.pi**(D / 2))
    G = cG * x2**(1 - D / 2)

    Xs = sp.Symbol('X', positive=True)

    def is_zero(e):
        """exact test of a sum of t^(2k) (x^2)^p terms: substitute r^2 = X + t^2, multiply by X^(D+2), expand."""
        e = sp.expand(e).subs(r, sp.sqrt(Xs + t**2))
        e = sp.expand(sp.powsimp(sp.expand(e * Xs**(D + 2)), force=True))
        e = sp.expand(sp.powsimp(e, force=True))
        return sp.simplify(e) == 0

    def lap(e):                                       # radial Laplacian in D-1 dimensions
        return sp.diff(e, r, 2) + (D - 2) / r * sp.diff(e, r)

    def box(e):
        return -sp.diff(e, t, 2) + lap(e)
    dGdG = -sp.diff(G, t)**2 + sp.diff(G, r)**2      # d_mu G d^mu G (radial components)
    k_flat = -4 * box(dGdG)
    target = -D * (D - 1) * (D - 2)**2 * sp.gamma(D / 2 - 1)**2 / (2 * sp.pi**D) * x2**(-D)
    report('-4 d^2(dG.dG) = -D(D-1)(D-2)^2 Gamma(D/2-1)^2/(2 pi^D) (x^2)^-D', is_zero(k_flat - target))
    # also: -4 d_mu{d_nu G d^mu d^nu G} = -2 d^2(dG.dG) per ordering  (x != x', d^2 G = 0)
    report('d^2 G = 0 for x != x\' (so the eta^{mu nu} d^2 i Delta part is a contact term)', is_zero(box(G)))

    # -------------------------------------------------------------------------------------------- (c)
    print('(c) flat limits of the corrected representations (pointwise, exact in D)')
    U = sp.gamma(D / 2 - 1)**2 / sp.pi**D            # U H^(2D-4) with the H powers cancelled in the flat limit
    pw = lambda lam: x2**(-lam)
    R3 = CI.R3
    k_R3 = U * R3['gamma1']['c_D'] * pw(D)
    report('R3: gamma1[c_D y^-D] -> flat kernel', is_zero(k_R3 - target))
    R2 = CI.R2
    # leading flat limits (a = a' = 1, (a-a')^2 = (aa')^2 H^2 Delta eta^2, everything else O(H^2)):
    k_R2 = U * (2 * R2['beta2']['c_Dm1'] * box(pw(D - 1))
                + (R2['gamma1']['c_D'] + 2 * R2['gamma2']['c_D']) * pw(D)
                - R2['gamma1']['c_Dp1'] / 2 * t**2 * pw(D + 1)
                + 2 * R2['delta']['c_Dm2'] * lap(box(pw(D - 2)))
                + (R2['eps1']['c_Dm1'] + 2 * R2['eps2']['c_Dm1']) * lap(pw(D - 1)))
    report('R2: gamma2 c_Dp1 = -gamma1 c_Dp1/2 (so that only (a-a\')^2 y^(-1-D) survives)',
           sp.simplify(R2['gamma2']['c_Dp1'] + R2['gamma1']['c_Dp1'] / 2) == 0)
    report('R2: beta2 + gamma1,2 (c_D, c_Dp1) + delta + eps1 + eps2 -> flat kernel', is_zero(k_R2 - target))

    # -------------------------------------------------------------------------------------------- (d)
    print('(d) flat local part and d1')
    # flat limit of B (145): (x^2)^(2-D) -> local 16(D-2) i H^(D-4) pi^(D/2)/((D-4)(D-3) Gamma(D/2) 4^(D/2)) delta
    # flat dim reg:          (x^2)^(2-D) -> local 2 i pi^(D/2) mu^(D-4)/(Gamma(D/2-1)(D-3)(D-4)) delta
    H, mu = sp.symbols('H mu', positive=True)
    ds_loc = 16 * (D - 2) * sp.I * H**(D - 4) * sp.pi**(D / 2) / ((D - 4) * (D - 3) * sp.gamma(D / 2) * 4**(D / 2))
    flat_loc = 2 * sp.I * sp.pi**(D / 2) * mu**(D - 4) / (sp.gamma(D / 2 - 1) * (D - 3) * (D - 4))
    ratio = sp.simplify(sp.gammasimp(ds_loc / flat_loc.subs(mu, H / 2)))
    report('flat limit of (145) = flat dim-reg local part with mu = H/2 (ratio %s)' % ratio, sp.simplify(ratio - 1) == 0)
    # (x^2)^(1-D) = d^2 (x^2)^(2-D) / (2(D-2)^2)  (exact)
    report('(x^2)^(1-D) = d^2 (x^2)^(2-D)/(2(D-2)^2) pointwise', is_zero(box(pw(D - 2)) / (2 * (D - 2)**2) - pw(D - 1)))
    # flat kernel = -4 cG^2 (D-2)^2 d^2 (x^2)^(1-D)  ->  local: -4 cG^2 (D-2)^2 d^4 local[(x^2)^(2-D)]/(2(D-2)^2)
    loc_coef = -4 * cG**2 * (D - 2)**2 / (2 * (D - 2)**2) * flat_loc.subs(mu, H / 2)   # coefficient of d^4 delta
    # -iM^2 > kappa kappa~ loc_coef d^4 delta = i kappa^2 d1 d^4 delta, kappa kappa~ = w kappa^2
    w = CI.WEIGHT_KK
    d1 = sp.simplify(w * loc_coef / sp.I)
    unit = H**(D - 4) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2) / ((D - 4) * (D - 3))
    b1 = sp.simplify(sp.gammasimp(sp.powsimp(sp.expand_power_base(d1 / unit, force=True), force=True)))
    print('   b1 (flat) =', sp.factor(b1))
    report('b1 = -1/(D-1) exactly in D', sp.simplify(b1 + 1 / (D - 1)) == 0)
    T_S1_required = sp.factor(b1 / w)
    print('   required S1 Total (table units) =', T_S1_required)
    for name in ('R3', 'corrected'):
        res = DV.assemble(DV.variant_inputs(name))
        T1 = res['totals']['S1']
        diff = sp.factor(sp.simplify(T1 - T_S1_required))
        print('   %-10s S1 Total = %s ; minus required = %s' % (name, T1, diff))
        report('%s: S1 Total equals the flat value at D = 4 (pole of d1)' % name, sp.limit(diff, D, 4) == 0)
        if name == 'R3':
            report('R3: S1 Total equals the flat value exactly in D', diff == 0)
        else:
            print('   (info) R2 differs from the flat value by O(D-4), i.e. only in the finite part of d1 '
                  '(representation dependence, chapter Sec. T25:repr)')
    pr = sp.factor(PT.D_BRACKET[1] * 8 * (D - 1) / (D - 2))
    print('   printed (160) bracket x 8(D-1)/(D-2) =', pr)
    report('printed d1 x 8(D-1)/(D-2) = flat b1 exactly (only the T18-1 weight is wrong in (160))', sp.simplify(pr - b1) == 0)
    print('ALL CHECKS PASSED' if ok_all else 'SOME CHECKS FAILED')


if __name__ == '__main__':
    main()
