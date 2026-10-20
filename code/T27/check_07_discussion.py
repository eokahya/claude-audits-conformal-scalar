"""
check_07_discussion.py -- T27 check 7: the Discussion equations (175)-(179) of Paper B.

(a) (175) equals the first form of (32) identically in D; (31) with (176) gives y = a a' H^2 Delta x^2, so the
    second form of (32), (a a')^(D/2-1) F(y), equals (175).
(b) Normalization of (175): Euclidean flux of Gamma(D/2-1)/(4 pi^(D/2) r^(D-2)) through a sphere equals 1,
    i.e. -nabla_E^2 G = delta^D  (equivalently d^2 i Delta = i delta^D in the mostly-plus signature).
(c) (179) tensor = T^A + T^B + T^C of (42)-(44), component by component (symbolic D and D = 4, 5, 6);
    leading term of A(y) of (46) = (a a')^(1-D/2) x (175): the graviton propagator of the rescaled frame
    approaches (a a')^(1-D/2) x (179) at short distance.
Expected: all identities hold.
Runtime: < 3 s.   Output: expected_output/check_07_discussion.txt
"""
import itertools
import sympy as sp
from common import D
import printed_inputs as PI

print('Check 7(a): (175) vs (32)')
print('  (175) - (32 first form) =', sp.simplify(sp.powsimp(PI.PROP_FLAT_175 - PI.PROP_CF_32_FIRST, force=True)))
F = PI.F_32
cf = (PI.aa * PI.ap)**(D / 2 - 1) * F
print('  (aa\')^(D/2-1) F(y) - (175) =', sp.simplify(sp.powsimp(sp.expand_power_base(cf - PI.PROP_FLAT_175, force=True), force=True)))

print('Check 7(b): Euclidean flux normalization of (175)')
r = sp.Symbol('r', positive=True)
Gf = sp.gamma(D / 2 - 1) / (4 * sp.pi**(D / 2) * r**(D - 2))
area = 2 * sp.pi**(D / 2) / sp.gamma(D / 2) * r**(D - 1)
flux = sp.simplify(sp.gammasimp(-sp.diff(Gf, r) * area))
print('  -dG/dr * Omega_{D-1} r^{D-1} =', flux)

print('Check 7(c): (179) vs T^A + T^B + T^C, and the short-distance limit')
def eta(m, n):
    return (-1 if m == 0 else 1) if m == n else 0
def etab(m, n):
    return 0 if (m == 0 or n == 0) else eta(m, n)
def dl(m):
    return 1 if m == 0 else 0
def TA(m, n, r_, s, Dv):
    return (etab(m, r_) * etab(s, n) + etab(m, s) * etab(r_, n)) - sp.Rational(2) / (Dv - 3) * etab(m, n) * etab(r_, s)
def TB(m, n, r_, s, Dv):
    # -4 delta^0_(mu etabar_nu)(rho delta^0_sigma): symmetrize (mu nu) and (rho sigma)
    tot = 0
    for (p, q) in ((m, n), (n, m)):
        for (u, v) in ((r_, s), (s, r_)):
            tot += dl(p) * etab(q, u) * dl(v)
    return -sp.Integer(tot)          # -4 x (1/4 from the two symmetrizations)
def TC(m, n, r_, s, Dv):
    return 2 / ((Dv - 3) * (Dv - 2)) * ((Dv - 3) * dl(m) * dl(n) + etab(m, n)) * ((Dv - 3) * dl(r_) * dl(s) + etab(r_, s))
def Tflat(m, n, r_, s, Dv):
    return (eta(m, r_) * eta(s, n) + eta(m, s) * eta(r_, n)) - 2 / (Dv - 2) * eta(m, n) * eta(r_, s)
Ds = sp.Symbol('D')
for Dv in (Ds, sp.Integer(4), sp.Integer(5), sp.Integer(6)):
    nd = 4 if Dv == Ds else int(Dv)
    bad = 0
    for m, n, r_, s in itertools.product(range(nd), repeat=4):
        diff = sp.simplify(TA(m, n, r_, s, Dv) + TB(m, n, r_, s, Dv) + TC(m, n, r_, s, Dv) - Tflat(m, n, r_, s, Dv))
        if diff != 0:
            bad += 1
    print('  D = %s : components with T^A+T^B+T^C != (179) tensor: %d' % (Dv, bad))
lead = PI.A_LEAD_46
print('  leading term of A(y) / (175) =', sp.simplify(sp.powsimp(sp.expand_power_base(lead / PI.PROP_FLAT_175, force=True), force=True)))
