"""
check_G08_testfunction.py -- G08 part (d): numerical test of the delta (local) content.

Purpose
  The pointwise test (part c) is blind to delta terms.  Here the complete ln-sector 3-point
  kernel (kinetic-kinetic + cross, both orderings; CC-CC = 0) is applied to a smooth test
  function in the mixed representation (eta, eta'; p), in two independent ways:
    LHS (definition):  -sum <V1_x V1_x'> G~ acting on g, evaluated as
         -sum_{X,Y} w_XY  O_X,eta [ Phi_Y ](eta),  Phi_Y(eta) = int deta' G~(eta-eta') (O_Y g)(eta'),
       with G~ = exp(-i p|eta-eta'|)/(2p), the quadrature done numerically and the outer
       derivatives Phi', Phi'' taken by NUMERICAL differentiation (mpmath.diff).  No reduction
       rule (d^2 G~ = -p^2 G~ - i delta) and no Taylor rule is used.
    RHS (canonical form of g08lib / check_G08_sector.py):
         int deta' [c0 G~ + c1 d_eta G~] g(eta') + sum_m f_m(eta) g^{(m)}(eta).
  Agreement tests the delta normalization, the kink rule and the Taylor (left-convention)
  rule of the engine, i.e. the local terms of (b3)-(b4), including the cross local term
  -i(D-2)/(D-3) kappa^2 k H^2 a^2 delta (T19-3) and the kinetic local log terms (T15 (1)).
  As a control, RHS without its local part is also printed.
Setup: H = 1, kappa = k = 1, p = 2, g = exp(-(eta+1)^2/0.15^2), eta in {-1.07, -0.96, -1.2},
  D = 4 and D = 5.  mpmath, 30 digits.
Expected: |LHS - RHS| / |LHS| < 1e-12 for KK+cross, KK alone and cross alone; dropping the local part
  (or, for the cross part, using B (108)'s zero local term) gives O(1) relative errors.
Runtime: ~20 s.
"""
import mpmath as mp
import sympy as sp
from g08lib import (eta, etap, H, p, kap, D, u, vertex_coefficients, three_point, canonical,
                    kcontract, contraction_values, tA, tB, pA, pB, xi)

mp.mp.dps = 30
Hv, pv = 1, 2
lo, hi = mp.mpf(-1.95), mp.mpf(-0.08)
c0g, wg = -1, sp.Rational(15, 100)
s = sp.Symbol('s')
gexpr = sp.exp(-(s - c0g)**2 / wg**2)


def to_explicit(e, var_map):
    """u(var) -> ln a(var) explicitly (a = -1/(H var)), H, kappa = 1."""
    for var in (eta, etap):
        a = -1 / (H * var)
        for n in range(4, 0, -1):
            e = e.subs(sp.Derivative(u(var), (var, n)), sp.diff(sp.log(a), var, n))
        e = e.subs(u(var), sp.log(a))
    return e.subs({H: Hv, kap: 1, p: pv})


def run(Dv, mode='full'):
    """mode 'full': KK + cross; 'kin': xi -> 0 (kinetic-kinetic only)."""
    print(f"  D = {Dv}, {mode}")
    xiv = 0 if mode == 'kin' else None
    cv = contraction_values(sp.Integer(Dv))
    # operator components of V1 (per side): f (on d f d) and c
    comps = {}
    for side, var in (('x', eta), ('xp', etap)):
        f, c = vertex_coefficients(var, 1, xiv)
        f, c = f.subs(D, Dv), c.subs(D, Dv)
        for X in (tA, pA, tB, pB):
            comps[(side, X)] = (sp.expand(f).coeff(X), sp.expand(c).coeff(X))
    w = {(tA, tB): cv['tt'], (tB, tA): cv['tt'], (tA, pB): cv['tp'] * pv**2, (pB, tA): cv['tp'] * pv**2,
         (pA, tB): cv['tp'] * pv**2, (tB, pA): cv['tp'] * pv**2, (pA, pB): cv['pp'] * pv**4,
         (pB, pA): cv['pp'] * pv**4}
    # O_Y g as a function of eta' (analytic), with u(eta') = ln a'
    Og = {}
    for Y in (tA, pA, tB, pB):
        fY, cY = comps[('xp', Y)]
        fY, cY = to_explicit(fY, None), to_explicit(cY, None)
        gg = gexpr.subs(s, etap)
        expr = sp.diff(fY * sp.diff(gg, etap), etap) + cY * gg
        Og[Y] = sp.lambdify(etap, expr, 'mpmath')
    Gt = lambda d: mp.exp(-1j * pv * abs(d)) / (2 * pv)
    dGt = lambda d: -1j * mp.sign(d) * mp.exp(-1j * pv * abs(d)) / 2

    def Phi(Y, x):
        f = lambda y: Gt(x - y) * Og[Y](y)
        return mp.quad(f, [lo, x]) + mp.quad(f, [x, hi])

    # canonical RHS
    K = {k_: v.subs(D, Dv) for k_, v in kcontract(canonical(three_point(xiv)), sp.Integer(Dv)).items()}
    c0 = sp.lambdify((eta, etap), to_explicit(K.get(('G', 0), 0), None), 'mpmath')
    c1 = sp.lambdify((eta, etap), to_explicit(K.get(('G', 1), 0), None), 'mpmath')
    fl = {m: sp.lambdify(eta, to_explicit(K.get(('L', m), 0), None), 'mpmath') for m in range(3)}
    gl = {m: sp.lambdify(s, sp.diff(gexpr, s, m), 'mpmath') for m in range(3)}
    gfun = gl[0]
    out = []
    for x in (mp.mpf('-1.07'), mp.mpf('-0.96'), mp.mpf('-1.2')):
        # LHS
        lhs = 0
        cache = {}
        for (X, Y), wt in w.items():
            fX, cX = comps[('x', X)]
            fXn = sp.lambdify(eta, to_explicit(fX, None), 'mpmath')
            fXd = sp.lambdify(eta, sp.diff(to_explicit(fX, None), eta), 'mpmath')
            cXn = sp.lambdify(eta, to_explicit(cX, None), 'mpmath')
            if Y not in cache:
                ph = lambda z, Y=Y: Phi(Y, z)
                cache[Y] = (ph(x), mp.diff(ph, x, 1), mp.diff(ph, x, 2))
            P0, P1, P2 = cache[Y]
            lhs += -wt * (fXn(x) * P2 + fXd(x) * P1 + cXn(x) * P0)
        # RHS
        nl = mp.quad(lambda y: (c0(x, y) * Gt(x - y) + c1(x, y) * dGt(x - y)) * gfun(y), [lo, x]) + \
            mp.quad(lambda y: (c0(x, y) * Gt(x - y) + c1(x, y) * dGt(x - y)) * gfun(y), [x, hi])
        loc = sum(fl[m](x) * gl[m](x) for m in range(3))
        rhs = nl + loc
        out.append((lhs, nl, loc))
        print(f"    eta = {mp.nstr(x, 4)}: LHS = {mp.nstr(lhs, 12)}, RHS = {mp.nstr(rhs, 12)}, "
              f"rel.diff = {mp.nstr(abs(lhs - rhs) / abs(lhs), 3)};  control (no local part): "
              f"rel.diff = {mp.nstr(abs(lhs - nl) / abs(lhs), 3)}")
    return out


print("(d) numerical test-function check of the canonical form (local + normal) of the ln-sector 3-point kernel")
for Dv in (4, 5):
    full = run(Dv)
    kin = run(Dv, 'kin')
    print(f"  D = {Dv}, cross part = full - kinetic (its canonical local term is -i(D-2)/(D-3) H^2 a^2 delta, T19-3;"
          f" B (108) says 0):")
    for (l1, n1, c1), (l2, n2, c2) in zip(full, kin):
        lc, nc, cc = l1 - l2, n1 - n2, c1 - c2
        print(f"     cross LHS = {mp.nstr(lc, 12)}; rel.diff canonical = {mp.nstr(abs(lc - nc - cc) / abs(lc), 3)};"
              f" rel.diff with local cross term set to 0 (B (108)) = {mp.nstr(abs(lc - nc) / abs(lc), 3)}")
