"""check_04_kernel_components.py -- the full kernel (53') and (57') by explicit components.

Purpose
    End-to-end check, in explicit components, of the kinetic 4-point kernel of Paper B
    (arXiv:1704.05880v3): from the printed vertex (14), definition (13), tensor factors
    (42)-(44) and coincident scalar propagators (Lambda(eta) = k(-pi cot(pi D/2) + 2 ln a),
    b = -k/(D-2), c = k/((D-2)(D-3))) to the final local kernel, at D = 4, 5 and 6,
    acting on a test function f(eta, x^1, ..., x^{D-1}) with a(eta) obeying a' = H a^2.

Checks
    (a) kernel (Euler-Lagrange route, explicit T^I components) == derived (53'):
        -i k^2 { D(D-1)/4 d^mu(Lambda d_mu f) - D Lambda lap f }
        + i k^2 k (D-4)/(2(D-2)(D-3)) { D d_0^2 f + (D-2) lap f }.
    (b) kernel == derived (57') (exact in D):
        i k^2 k { D(D-1)/4 [Pc - ln(aa')] d^2 - D [Pc - ln(aa')] lap - D(D-1)/4 H^2 a^2
                  + (D-4)/(2(D-2)(D-3)) [D d_0^2 + (D-2) lap] } delta,
        where ln(aa') X delta acts on f as L X f + X(L f).
    (c) the B/C part alone (Lambda = 0): zero at D = 4, nonzero (proportional to D-4) at D = 5, 6.
    (d) with ln(a^2) in place of ln(aa') in (b) the identity fails (symmetric-ln subtlety).

Method
    SymPy; explicit components, Lemma-A-free Euler-Lagrange variation (as in check_01).

Expected result
    all True except (d) (False) and the D = 5, 6 parts of (c) (nonzero, as expected).

Runtime
    about 1 s.
"""
import itertools
import sympy as sp
from sympy.calculus.euler import euler_equations
import common as C
from printed_inputs import INPUTS

I = sp.I
kap, k, Pc = sp.Symbol('kappa', positive=True), sp.Symbol('k', positive=True), sp.Symbol('Pc')
H = C.H
q = INPUTS['q14']


def run(Dn):
    t = C.t
    X = [t] + list(sp.symbols('x1:%d' % Dn, real=True))
    a = C.a_t
    L = sp.log(a)
    eta, u, eb, TA, TB, TC = C.components(Dn, (INPUTS['tA'][0], INPUTS['tA'][1].subs(C.D, Dn)), INPUTS['tB'],
                                          (INPUTS['tC'][0].subs(C.D, Dn), INPUTS['tC'][1].subs(C.D, Dn)))
    ei = eta.inv()
    Rg = range(Dn)
    d = sp.Integer(Dn)
    Lam = k*(-Pc + 2*L)
    bb = -k/(d - 2)
    cc = k/((d - 2)*(d - 3))

    def kernel(LamV, bV, cV):
        Xc = {}
        for m, n, r, s in itertools.product(Rg, repeat=4):
            Xc[(m, n, r, s)] = TA(m, n, r, s)*LamV + TB(m, n, r, s)*bV + TC(m, n, r, s)*cV
        X1 = sum(ei[m, m]*ei[r, r]*Xc[(m, m, r, r)] for m in Rg for r in Rg)
        X2 = sum(ei[m, m]*ei[n, n]*Xc[(m, n, m, n)] for m in Rg for n in Rg)
        Q = sp.zeros(Dn, Dn)
        for M, N_ in itertools.product(Rg, Rg):
            Q[M, N_] = (q['eta_h2']*ei[M, N_]*X1 + q['eta_hh']*ei[M, N_]*X2
                        + q['h_hmn']*sum(ei[m, m]*ei[M, M]*ei[N_, N_]*Xc[(m, m, M, N_)] for m in Rg)
                        + q['hmr_hrn']*sum(ei[M, M]*ei[b_, b_]*ei[N_, N_]*Xc[(M, b_, b_, N_)] for b_ in Rg))
        phi = sp.Function('phi')(*X)
        dphi = [sp.diff(phi, xx) for xx in X]
        LK4 = INPUTS['pref14']*kap**2*sum(dphi[m]*dphi[n]*Q[m, n] for m in Rg for n in Rg)
        f = sp.Function('f')(*X)
        if sp.simplify(LK4) == 0:                       # euler_equations drops an identically zero Lagrangian
            return sp.Integer(0), f
        EL = euler_equations(LK4, [phi], X)[0].lhs
        return C.ev(INPUTS['sign13']*I*EL.subs(phi, f).doit()), f

    kern, f = kernel(Lam, bb, cc)
    lap = lambda g: sum(sp.diff(g, xx, 2) for xx in X[1:])
    d0 = lambda g: sp.diff(g, t)
    dmu = lambda G, g: -d0(G*d0(g)) + G*lap(g)            # d^mu(G d_mu g), G = G(t)
    flat = lambda g: -d0(d0(g)) + lap(g)
    # (a) derived (53')
    e53 = (-I*kap**2*(d*(d - 1)/4*dmu(Lam, f) - d*Lam*lap(f))
           + I*kap**2*k*(d - 4)/(2*(d - 2)*(d - 3))*(d*d0(d0(f)) + (d - 2)*lap(f)))
    ok_a = sp.simplify(C.ev(kern - e53)) == 0
    # (b) derived (57')
    symln = lambda op: L*op(f) + op(L*f)
    e57 = I*kap**2*k*(d*(d - 1)/4*(Pc*flat(f) - symln(flat)) - d*(Pc*lap(f) - symln(lap))
                      - d*(d - 1)/4*H**2*a**2*f + (d - 4)/(2*(d - 2)*(d - 3))*(d*d0(d0(f)) + (d - 2)*lap(f)))
    ok_b = sp.simplify(C.ev(kern - e57)) == 0
    # (c) B/C part alone
    kBC, _ = kernel(0, bb, cc)
    kBC = sp.simplify(kBC)
    # (d) ln(a^2) instead of ln(aa')
    wrong = I*kap**2*k*(d*(d - 1)/4*(Pc*flat(f) - 2*L*flat(f)) - d*(Pc*lap(f) - 2*L*lap(f))
                        - d*(d - 1)/4*H**2*a**2*f + (d - 4)/(2*(d - 2)*(d - 3))*(d*d0(d0(f)) + (d - 2)*lap(f)))
    ok_d = sp.simplify(C.ev(kern - wrong)) == 0
    return ok_a, ok_b, kBC, ok_d


for Dn in (4, 5, 6):
    ok_a, ok_b, kBC, ok_d = run(Dn)
    print(f"== D = {Dn} ==")
    print(f"  (a) kernel == derived (53') exact in D: {ok_a}")
    print(f"  (b) kernel == derived (57') exact in D: {ok_b}")
    print(f"  (c) B/C part alone (Lambda = 0): {kBC}")
    print(f"  (d) with ln(a^2) instead of ln(aa'): {ok_d}")
