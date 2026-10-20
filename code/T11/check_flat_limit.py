"""check_flat_limit.py -- the argument after (119) of Paper A that the c1 (a^2 Box^2) contribution must vanish.

Purpose
  Paper A (arXiv:1409.7753v2, p. 14) states that the contribution to the counterterm (94) vanishes "as it must,
  otherwise this counterterm would not be zero in flat space and break Poincare invariance".  This script supplies
  the flat-space fact behind the conclusion d1 = 0, independently of (60):
  in flat space (H -> 0) the graviton propagator of the gauge (35) becomes the de Donder one,
      <h_{mu nu}(x) h_{rho sigma}(x')> = [2 eta_{mu(rho} eta_{sigma)nu} - 2/(D-2) eta_{mu nu} eta_{rho sigma}] i Delta(x-x'),
  and the conformal 3-point self-mass is  -iM^2 = (const) i Delta_cf(x-x') <R1(x) R1(x')>,
  R1 = d_mu d_nu h^{mu nu} - d^2 h  (the bracket of (26)).  We compute the contraction symbolically in D.

Method: SymPy tensor contraction with symbolic momenta (d -> i p, d' -> -i p on functions of x-x').
Expected result: <R1 R1'> = -2(D-1)/(D-2) (d^2)^2 i Delta, i.e. proportional to d^2 [i delta^D(x-x')]; then
  -iM^2 is proportional to i Delta_cf(x-x') d^2 delta^D(x-x'), which vanishes in dimensional regularization
  (equivalently: the momentum integral int d^Dk (p-k)^2/k^2 is scaleless).  Hence no H-independent divergence,
  d1 = 0, as the paper concludes; a nonzero c1 would NOT break Poincare invariance (a^2 Box^2 -> d^4 as H -> 0).
Runtime: about 3 s.
"""
import itertools

import sympy as sp

D = sp.Symbol('D')
for Dn in (4, 5, 6):
    eta = sp.diag(*([-1] + [1] * (Dn - 1)))
    p = sp.symbols('p0:%d' % Dn)
    pu = [sum(eta[m, n] * p[n] for n in range(Dn)) for m in range(Dn)]   # raised index (eta diagonal)
    p2 = sum(p[m] * pu[m] for m in range(Dn))

    def T(m, n, r, s):
        return (eta[m, r] * eta[n, s] + eta[m, s] * eta[n, r]) - sp.Rational(2, Dn - 2) * eta[m, n] * eta[r, s]

    # R1 = d_mu d_nu h^{mu nu} - d^2 h.  With d -> i p (at x) and d' -> -i p (at x'), and eta^{ab} = eta_ab (diagonal),
    #   R1 -> -(p^a p^b - p^2 eta^{ab}) h_ab ,  R1' -> -(p^c p^d - p^2 eta^{cd}) h'_cd ,
    #   <R1 R1'>/iDelta(p) = (p^a p^b - p^2 eta^{ab})(p^c p^d - p^2 eta^{cd}) T_abcd .
    rng = range(Dn)
    tot = 0
    for m, n, r, s in itertools.product(rng, rng, rng, rng):
        tot += pu[m] * pu[n] * pu[r] * pu[s] * T(m, n, r, s)
    trace_left = 0   # d^2 h with h = eta^{ab} h_ab
    for m, n, r, s in itertools.product(rng, rng, rng, rng):
        if m == n:
            trace_left += eta[m, m] * p2 * pu[r] * pu[s] * T(m, n, r, s)
    trace_right = 0
    for m, n, r, s in itertools.product(rng, rng, rng, rng):
        if r == s:
            trace_right += eta[r, r] * p2 * pu[m] * pu[n] * T(m, n, r, s)
    trace_both = 0
    for m, r in itertools.product(rng, rng):
        trace_both += eta[m, m] * eta[r, r] * p2 * p2 * T(m, m, r, r)
    RR = sp.expand(tot - trace_left - trace_right + trace_both)
    print('D = %d:  <R1 R1\'>/(i Delta) = %s * (p^2)^2   expected -2(D-1)/(D-2) = %s' %
          (Dn, sp.simplify(RR / p2**2), sp.Rational(-2 * (Dn - 1), Dn - 2)))
print("Since (p^2)^2 i Delta(p) = -i p^2 (d^2 i Delta = i delta), the flat 3-point self-mass is i Delta_cf(x-x') times")
print("d^2 delta^D(x-x'), a product that vanishes in dimensional regularization (scaleless).  => d1 = 0.")
