"""check_04_eq158.py -- T26 independent re-derivation of the finite part of (158) (Paper B, arXiv:1704.05880v3).

(158) is the worked example beta1 f_beta1 with the Total of Table XXII,
   f_beta1 = -(D-1)/2 * PREF (1/y)^(D-2) - 3H^4/(2 pi^4) (1/y),   PREF = H^(2D-4) pi^(-D) Gamma(D/2-1)^2,
and beta1 = (aa')^(D/2+1) H^2 Box (91).  The nonlocal part of (1/y)^(D-2) is the printed (145):
   -16/4^D (Box/H^2) L + 32/4^D L - 16/4^D W + O(D-4),   L = (4/y) ln(y/4) = ln(x)/x,  W = 4/y = 1/x.
This script keeps every prefactor exact in D, takes the limit D -> 4 of each coefficient (sympy), converts to the
unit H^4/(4 pi)^4 and compares with the printed last line of (158).  Parts (A)-(B) do not use derived.py.
It also checks the result pointwise at D = 4 (y-form of Box, x != x').
Also (C): for all eleven Totals, the D -> 4 limits of the exact-D nonlocal coefficients equal the D = 4 values used
in derived.py.  Expected: coefficients 24, -48, -72 (agree with print); pointwise residual 0; (C) True.
Runtime < 1 s.
"""
import sympy as sp

D, H, y = sp.symbols('D H y', positive=True)
PREF = H**(2*D - 4)*sp.pi**(-D)*sp.gamma(D/2 - 1)**2
U = H**4/(4*sp.pi)**4
c2 = -(D - 1)/2                  # Table XXII, (1/y)^(D-2)
e = sp.Rational(-3, 2)           # Table XXII, (H^4/pi^4)(1/y)

# beta1 f = (aa')^(D/2+1) H^2 Box [ c2 PREF (1/y)^(D-2) + e (H^4/pi^4)/y ]
# nonlocal: (aa')^(D/2+1) { c2 PREF [ -16/4^D Box^2 L + 32/4^D H^2 Box L - 16/4^D H^2 Box W ] + e (H^4/pi^4) H^2 Box (W/4) }
coef = {
    "(aa')^3 Box^2 L": c2*PREF*(-16/4**D),
    "(aa')^3 H^2 Box L": c2*PREF*(32/4**D),
    "(aa')^3 H^2 Box W": c2*PREF*(-16/4**D) + e*H**4/sp.pi**4/4,
}
printed = {"(aa')^3 Box^2 L": 24, "(aa')^3 H^2 Box L": -48, "(aa')^3 H^2 Box W": -72}
print('== (A) finite part of (158), coefficients in units H^4/(4pi)^4, limit D -> 4 of exact-D prefactors ==')
ok = True
for k, v in coef.items():
    lim = sp.simplify(sp.limit(v/U, D, 4))
    ok = ok and lim == printed[k]
    print('  %-22s derived %-6s printed %-6s' % (k, lim, printed[k]))
print('  (158) finite part confirmed:', ok)
print('  (the second line of (158) prints the 1/y term as (aa\')^(D/2+1) Box 3H^4/(2pi^4)(1/y), without the H^2 of',
      'beta1; the last line has it: intermediate-line typo)')

print('== (B) pointwise check at D = 4, x != x\' (Bx f = (4y-y^2) f\'\' + 4(2-y) f\') ==')
Bx = lambda f: sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))
L = (4/y)*sp.log(y/4)
W = 4/y
lhs = Bx(256*(c2.subs(D, 4)/y**2 + e/y))                   # beta1 f / ((aa')^3 H^4 U)
rhs = Bx(Bx(24*L)) + Bx(-48*L - 72*W)
print('  Bx[f_beta1(D=4)] - {Bx^2[24 L] + Bx[-48 L - 72 W]} =', sp.simplify(sp.expand_log(lhs - rhs, force=True)))

print('== (C) all eleven Totals: limit D -> 4 of the exact-D nonlocal coefficients vs derived.py (D = 4 values) ==')
# For every Total and every (power k, Bx power j): lim_{D->4} PREF c_k(D) * printed (145)/(146) coefficient / U,
# compared with derived.total_rep (which substitutes D = 4 first).  This tests that no D-dependence (pole times
# O(D-4)) is lost when D = 4 is set in the nonlocal part.
import printed_inputs as PI
import derived as DV
okall = True
G = DV.nonlocal_D4()
for X in PI.ORDER_X:
    t = PI.TOTALS[X]
    exact = {}
    for k, key in ((1, 'c1'), (2, 'c2')):
        ck = sp.sympify(t[key]).subs(PI.D, D).subs(PI.H, H)
        if ck == 0:
            continue
        for j, (cl, co) in PI.NONLOCAL_PRINTED[k].items():
            cl, co = sp.sympify(cl).subs(PI.D, D), sp.sympify(co).subs(PI.D, D)
            vl = sp.limit(PREF*ck*cl/U, D, 4) if cl != 0 else 0
            vo = sp.limit(PREF*ck*co/U, D, 4) if co != 0 else 0
            l0, o0 = exact.get(j, (0, 0))
            exact[j] = (l0 + vl, o0 + vo)
    if t['e'] != 0:
        l0, o0 = exact.get(0, (0, 0))
        exact[0] = (l0, o0 + sp.limit(sp.sympify(t['e'])*H**4/sp.pi**4/4/U, D, 4))
    rep = DV.total_rep(t, G)
    for j in set(exact) | set(rep):
        c = DV.coeffs(rep.get(j, 0))
        okj = sp.simplify(exact.get(j, (0, 0))[0] - c.get('lam', 0)) == 0 and \
            sp.simplify(exact.get(j, (0, 0))[1] - c.get('om', 0)) == 0
        okall = okall and okj
    print('  %-7s exact-D limits {j: (L coef, W coef)} = %s' % (X, {j: tuple(v) for j, v in sorted(exact.items())}))
print('  all limits equal the D = 4 values used in derived.py:', okall)
