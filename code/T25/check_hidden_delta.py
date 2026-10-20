"""
check_hidden_delta.py -- T25: where the hidden delta of the cross normal part sits (T18 hand-off), exact in D.

Purpose
    T18 (corrected output (5)) found that the normal parts of terms 3-6 of B (104) hide a finite delta term,
    -iM~^2 > i kappa^2 (k/H^2) d3 H^4 a^2 delta^D with d3 = (D^2-2D+2)/D + 1 = (D^2-D+2)/D (kink convention), and
    T21 found that the derived rows carry it under "reading R" (f_X pointwise; delta only from Box acting on the
    propagator power y^(1-D/2)).  This script checks it on the corrected Totals and says how it is booked.

Checks
  (1) U (G1/g) / c_F = 8 (D-1) k, with U = H^(2D-4) pi^-D Gamma(D/2-1)^2, G1/g = Gamma(D+1)/(Gamma(D/2+1)
      Gamma(D/2-1) 4^(D/2)), F = c_F y^(1-D/2) (A (34)), k = H^(D-2) Gamma(D-1)/((4pi)^(D/2) Gamma(D/2));
      Box y^(1-D/2) = m H^2 y^(1-D/2) + (i/c_F) delta^D/a^D  (B (142)).
  (2) R2: the delta content of beta1, beta2 acting on b1 U (G1/g) y^(1-D/2), times kappa kappa~ = w kappa^2:
      d3 = 8(D-1) w [b1(beta1) + 2 b1(beta2)] = (D-2)[b1(beta1) + 2 b1(beta2)]  must equal (D^2-D+2)/D (T18).
      No other R2 row can give a delta in reading R (alpha = 0; delta has b1 = 0; Lap gives none in the kink
      convention; the gamma's have no derivative).
  (3) R3 has no Box operator: its reading-R delta content is 0; hence R2 = R3 + T18 delta.
  (4) D -> 4 with the 1/y slot used as a distribution (bookkeeping (L)): Box (1/y) at D = 4 contains
      4 pi^2 i delta^4/(H^2 a^4), so the full slot a3 y^(3-D) + b1 (G1/g) y^(1-D/2) of beta1, beta2 carries
      [c4(beta1) + 2 c4(beta2)] x (8/3) = 4 (units k/H^2, S3, kappa kappa~ weight included); of this, 7/2 is T18's
      exact-D (b1) delta and 1/2 comes from the a3 part via (4-D) (1/y)^(D-2) -> finite delta.
Method: exact sympy.
Expected: (1)-(4) hold.   Runtime: a few seconds.
Run:  python3 check_hidden_delta.py
"""
import sympy as sp

import corrected_inputs as CI

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
ok_all = True


def report(label, ok):
    global ok_all
    ok_all &= bool(ok)
    print('   %-90s %s' % (label, 'OK' if ok else 'FAIL'))


def main():
    U = H**(2 * D - 4) * sp.pi**(-D) * sp.gamma(D / 2 - 1)**2
    G1g = sp.gamma(D + 1) / (sp.gamma(D / 2 + 1) * sp.gamma(D / 2 - 1) * 4**(D / 2))
    cF = H**(D - 2) * sp.gamma(D / 2 - 1) * 4**(D / 2 - 1) / (4 * sp.pi)**(D / 2)
    k = H**(D - 2) * sp.gamma(D - 1) / ((4 * sp.pi)**(D / 2) * sp.gamma(D / 2))
    r = sp.simplify(sp.gammasimp(sp.powsimp(sp.expand_power_base(U * G1g / (cF * k), force=True), force=True)))
    print('(1) U (G1/g)/(c_F k) =', sp.factor(r))
    report('U (G1/g)/c_F = 8(D-1) k', sp.simplify(r - 8 * (D - 1)) == 0)
    # (142) check of c_F: Box y^(1-D/2) > 4^(1-D/2) (4pi)^(D/2) H^(2-D)/Gamma(D/2-1) i delta/a^D = (i/c_F) delta/a^D
    report('(142): delta coefficient of Box y^(1-D/2) is i/c_F',
           sp.simplify(sp.powsimp(4**(1 - D / 2) * (4 * sp.pi)**(D / 2) * H**(2 - D) / sp.gamma(D / 2 - 1) * cF, force=True)
                       - 1) == 0)
    w = CI.WEIGHT_KK
    b1 = {X: CI.R2[X]['b1'] for X in CI.OPS}
    d3_R2 = sp.factor(sp.simplify(8 * (D - 1) * w * (b1['beta1'] + 2 * b1['beta2'])))
    print('(2) R2: b1(beta1) = %s, b1(beta2) = %s  ->  d3 = %s (units k/H^2)' % (b1['beta1'], b1['beta2'], d3_R2))
    report('R2 delta content = T18 hidden delta (D^2-D+2)/D', sp.simplify(d3_R2 - CI.HIDDEN_NORMAL_T18) == 0)
    report('R2: alpha has no slot, delta has b1 = 0', CI.R2['alpha']['b1'] == 0 and CI.R2['delta']['b1'] == 0)
    print('(3) R3: Box operators with b1 != 0:', [X for X in ('alpha', 'beta1', 'beta2', 'delta') if CI.R3[X]['b1'] != 0])
    report('R3 has no reading-R delta content (R2 = R3 + T18 delta)',
           all(CI.R3[X]['b1'] == 0 for X in ('alpha', 'beta1', 'beta2', 'delta')))
    # (4) D = 4 bookkeeping (L)
    c4 = {X: CI.R2[X]['c4'] for X in CI.OPS}
    # beta1[c/y] at D = 4 (unit H^4/pi^4): (aa')^3 H^2 Box(c H^4/(pi^4 y)) > c H^4/pi^4 H^2 4 pi^2 i/(H^2 a^4) a^6 delta
    #   = 4 i c H^4 a^2/pi^2 delta;  x kappa kappa~ = kappa^2/12;  units i kappa^2 (k/H^2) S3 with k/H^2 = 1/(8 pi^2)
    unit = sp.Rational(4) / 12 * 8
    d3_L = sp.nsimplify((c4['beta1'] + 2 * c4['beta2']) * unit)
    a3part = sp.nsimplify(32 * (D - 2) * sp.gamma(D / 2 - 1)**2 / sp.gamma(D - 1) * w *
                          (CI.R2['beta1']['a3'] + 2 * CI.R2['beta2']['a3'])).subs(D, 4)
    print('(4) D = 4, slot used as a distribution: delta content %s = T18 (b1) %s + a3 part %s'
          % (d3_L, CI.HIDDEN_NORMAL_T18.subs(D, 4), a3part))
    report('4 = 7/2 + 1/2', d3_L == 4 and sp.simplify(CI.HIDDEN_NORMAL_T18.subs(D, 4) + a3part - d3_L) == 0)
    print('ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED')


if __name__ == '__main__':
    main()
