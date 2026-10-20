"""check_K2d_nonlocal_xneqx.py -- K2 prerequisite: GMPW (115) and the audit's kernel agree at x != x'.

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    The K2 argument needs the two complete results to coincide away from coincidence, so that their difference is a
    purely local distribution.  This script evaluates the nonlocal part of GMPW (115) at x != x' and compares it
    with the audit's corrected closed form (task T27, corrected output (5); docs/12, 'Corrected self-mass that enters'):
        -i M~^2 |_{x != x'} = -(2 kappa^2/pi^4) [ H^2/Dx^6 + 1/(a a' Dx^8) + (15/4) H^2 Deta^2/Dx^8 ].
    (The full nonlocal comparison is task K1; this is only the prerequisite used here.)

GMPW (115), nonlocal part (D = 4, spacelike signature, Dx^2 = |dx|^2 - Deta^2):
    T1 = kappa^2/(384 pi^4) d^2 d'^2 { (1/(aa')) d^2 [ ln(mu^2 Dx^2)/Dx^2 ] }
    T2 = -kappa^2 H^2/(384 pi^4) (19 d^4 - 18 Lap d^2) [ ln(mu^2 Dx^2)/Dx^2 ]
    T3 = +kappa^2 H^2/(16 pi^4) d^2 Lap [ (1/2 ln(H^2 Dx^2/4) + 1)/Dx^2 ]

Method
    (a) Exact symbolic computation for functions of (eta, eta', r), r = |x - x'| (Lap = d_r^2 + (2/r) d_r, and the
        primed Laplacian equals the unprimed one on functions of x - x').
    (b) Independent spot check in Cartesian coordinates (x, y, z, x', y', z') at exact rational points, one of them
        timelike.

Expected result
    T1 = -2 kappa^2/(pi^4 a a' Dx^8) + kappa^2 H^2/(6 pi^4 Dx^6);  T2 + T3 = -(13/6) kappa^2 H^2/(pi^4 Dx^6)
    - (15/2) kappa^2 H^2 Deta^2/(pi^4 Dx^8);  total = audit closed form exactly; mu drops out.
    Ends with 'K2d: ALL CHECKS PASSED'.  Runtime ~20 s.
"""
import sympy as sp

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


H, mu, kap2 = sp.symbols('H mu kappa2', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)
r = sp.Symbol('r', positive=True)
pi = sp.pi
s = r**2 - (eta - etap)**2
a = -1/(H*eta)
ap = -1/(H*etap)


def lap_r(F):
    return sp.diff(F, r, 2) + 2/r*sp.diff(F, r)


def d2x(F):
    return -sp.diff(F, eta, 2) + lap_r(F)


def d2xp(F):
    return -sp.diff(F, etap, 2) + lap_r(F)


print('K2d. GMPW (115) at x != x\' versus the audit closed form (T27 (5))')
print()
print('(a) exact symbolic computation in (eta, eta\', r)')
L = sp.log(mu**2*s)/s
T1 = kap2/(384*pi**4)*d2x(d2xp(1/(a*ap)*d2x(L)))
T2 = -kap2*H**2/(384*pi**4)*(19*d2x(d2x(L)) - 18*lap_r(d2x(L)))
T3 = kap2*H**2/(16*pi**4)*d2x(lap_r((sp.log(H**2*s/4)/2 + 1)/s))
T1s = sp.simplify(sp.factor(T1))
T23s = sp.simplify(sp.factor(T2 + T3))
total = sp.simplify(T1 + T2 + T3)
audit = -(2*kap2/pi**4)*(H**2/s**3 + 1/(a*ap*s**4) + sp.Rational(15, 4)*H**2*(eta - etap)**2/s**4)
exp_T1 = -2*kap2/(pi**4*a*ap*s**4) + kap2*H**2/(6*pi**4*s**3)
exp_T23 = -sp.Rational(13, 6)*kap2*H**2/(pi**4*s**3) - sp.Rational(15, 2)*kap2*H**2*(eta - etap)**2/(pi**4*s**4)
check('T1 = -2 kappa^2/(pi^4 aa\' Dx^8) + kappa^2 H^2/(6 pi^4 Dx^6)', sp.simplify(T1s - exp_T1) == 0)
check('T2 + T3 = -(13/6) kappa^2 H^2/(pi^4 Dx^6) - (15/2) kappa^2 H^2 Deta^2/(pi^4 Dx^8)',
      sp.simplify(T23s - exp_T23) == 0)
check('mu drops out at x != x\'', sp.simplify(sp.diff(total, mu)) == 0)
check('GMPW (115) at x != x\' equals the audit\'s corrected kernel exactly', sp.simplify(total - audit) == 0)
print()

print('(b) Cartesian spot check at exact rational points (independent differentiation)')
X, Y, Z, Xp, Yp, Zp = sp.symbols('X Y Z Xp Yp Zp', real=True)
sC = (X - Xp)**2 + (Y - Yp)**2 + (Z - Zp)**2 - (eta - etap)**2
lapC = lambda F: sp.diff(F, X, 2) + sp.diff(F, Y, 2) + sp.diff(F, Z, 2)
lapCp = lambda F: sp.diff(F, Xp, 2) + sp.diff(F, Yp, 2) + sp.diff(F, Zp, 2)
d2C = lambda F: -sp.diff(F, eta, 2) + lapC(F)
d2Cp = lambda F: -sp.diff(F, etap, 2) + lapCp(F)
LC = sp.log(mu**2*sC)/sC
TC = (kap2/(384*pi**4)*d2C(d2Cp(1/(a*ap)*d2C(LC)))
      - kap2*H**2/(384*pi**4)*(19*d2C(d2C(LC)) - 18*lapC(d2C(LC)))
      + kap2*H**2/(16*pi**4)*d2C(lapC((sp.log(H**2*sC/4)/2 + 1)/sC)))
auditC = -(2*kap2/pi**4)*(H**2/sC**3 + 1/(a*ap*sC**4) + sp.Rational(15, 4)*H**2*(eta - etap)**2/sC**4)
R = sp.Rational
pts = [{eta: R(-1), etap: R(-1, 2), X: R(2), Y: R(1, 3), Z: R(-1), Xp: R(0), Yp: R(1), Zp: R(1, 2)},   # spacelike
       {eta: R(-3, 2), etap: R(-1, 3), X: R(1, 5), Y: R(0), Z: R(1), Xp: R(-1), Yp: R(1, 7), Zp: R(0)},  # spacelike
       {eta: R(-2), etap: R(-1, 4), X: R(1, 2), Y: R(1, 3), Z: R(0), Xp: R(0), Yp: R(0), Zp: R(1, 5)}]   # timelike
for p in pts:
    sv = sC.subs(p)
    vals = {H: R(7, 5), mu: R(3), kap2: 1}
    lhs = sp.nsimplify(sp.simplify(TC.subs(p).subs(vals)))
    rhs = sp.nsimplify(sp.simplify(auditC.subs(p).subs(vals)))
    kind = 'spacelike' if sv > 0 else 'timelike'
    print('   point with Dx^2 = %-10s (%s): GMPW = %s, audit = %s' % (sv, kind, sp.nsimplify(lhs), rhs))
    check('Cartesian evaluation agrees at the %s point' % kind, sp.simplify(lhs - rhs) == 0)
print()
print('K2d: ALL CHECKS PASSED' if ok_all else 'K2d: SOME CHECKS FAILED')
