"""check_claims.py -- T32: the claims made after (56) and in the Discussion of Paper C.

Purpose
    Quantify three statements:
      (a) after (56): the nonlocal a ln a term dominates the local ln a term of (44) at late times,
          so the arbitrary Delta c4 is negligible;
      (b) abstract / after (58): the one-loop correction is a secular growth (u_CC: tree 1/a, one loop ~ ln a);
      (c) Discussion: perturbation theory breaks down once 'the secular factor ln(a)' overcomes G H^2.
    For (c) we compute the number of e-folds N* = ln a* at which |kappa^2 u~1/u~0| = 1, i.e. at which the
    one-loop term equals the tree term, and compare with the criterion G H^2 ln a ~ 1.

Method
    derived.assemble() for three input sets (printed Totals with the printed rules; printed Totals with
    the derived operator; variant D Totals with the derived operator).  mpmath root finding.

Expected result
    (a) the ratio nonlocal/local grows like a and is >> 1 for any Delta c4 << a;
    (b) u_CC one-loop part G H^2 (16/pi)(b1 ln a + b2): logarithmic growth (b1 != 0 in all variants);
    (c) N* ~ 20-30 e-folds for G H^2 = 1e-10 ... 1e-12, not N ~ 1/(G H^2); the relative correction grows
        like a ln a.  Runtime ~2 s.
"""
import mpmath as mp
import sympy as sp

from derived import assemble
from inputs_variants import VARIANTS
from printed_inputs import dc4

mp.mp.dps = 30
R = sp.Rational
sets = {
    'P, c=3, printed rules': dict(totals=VARIANTS['P'](), friction=3, rule='printed'),
    'P, c=1, exact': dict(totals=VARIANTS['P'](), friction=1, rule='exact'),
    'D, c=1, exact': dict(totals=VARIANTS['D'](), friction=1, rule='exact'),
}
for lab, inp in sets.items():
    r = assemble(inp)
    b1, b2 = mp.mpf(sp.Rational(r['C56']['b1']).p)/sp.Rational(r['C56']['b1']).q, \
        mp.mpf(sp.Rational(r['C56']['b2']).p)/sp.Rational(r['C56']['b2']).q
    print(f'[{lab}]  kappa^2 u~1/u~0 = s (kappa^2 H^2/pi^2) [b1 a ln a + b2 a],  b1 = {mp.nstr(b1, 8)}, b2 = {mp.nstr(b2, 8)}')
    # (a) dominance
    for D4 in (0, 10, 1000):
        ell = abs(sp.N(r['local_ell'].subs(dc4, D4)))
        line = f'    (a) Delta c4 = {D4:5d}: |nonlocal/local| at N = '
        for N in (10, 30, 60):
            a = mp.e**N
            nl = abs(b1*a*N + b2*a)
            lo = abs(mp.mpf(str(ell))*N) if ell != 0 else mp.mpf(0)
            line += f'{N}: {mp.nstr(nl/lo, 4) if lo != 0 else "inf"};  '
        print(line)
    # sign change of u~1 (where b1 a ln a + b2 a = 0)
    if b1 != 0:
        print(f'    u~1 changes sign at ln a = -b2/b1 = {mp.nstr(-b2/b1, 8)}')
    # (b) secular growth in the physical frame
    print(f'    (b) u_CC one loop = G H^2 (16/pi)(b1 ln a + b2): coefficient of ln a = {mp.nstr(16*b1/mp.pi, 8)} (x s)')
    # (c) breakdown of perturbation theory
    for GH2 in (mp.mpf('1e-10'), mp.mpf('1e-12')):
        pref = 16*GH2/mp.pi                      # kappa^2 H^2/pi^2 = 16 G H^2/pi
        f = lambda N: pref*abs(b1*N + b2)*mp.e**N - 1
        Ns = mp.findroot(f, 25)
        print(f'    (c) G H^2 = {mp.nstr(GH2, 2)}: |kappa^2 u~1/u~0| = 1 at N* = ln a* = {mp.nstr(Ns, 6)} e-folds'
              f'   (criterion G H^2 ln a = 1 would give N = {mp.nstr(1/GH2, 3)})')
