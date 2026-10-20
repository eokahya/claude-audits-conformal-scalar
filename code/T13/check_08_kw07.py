"""check_08_kw07.py -- comparison with KW07 (I.41)-(I.44) after removing a^{D-2}.

Purpose
    Paper B (arXiv:1704.05880v3) obtains its kinetic 4-point part "similar to [14] = KW07
    where the background metric for this case is flat" (text above (17)).  This script
    makes the correspondence precise, using the KW07 results as derived and verified in the
    prior audit (claude-audits-quantum-gravity, notes ch02, Tasks 3-5: eqs. t3-I33, t5-I41,
    t5-I43D, t5-exactD) and the KW07 printed (I.44) as transcribed there.

Checks
    (a) KW07 kernel -d_mu[a^{D-2} K^{mu nu} d_nu delta] (prior audit, definition sign) with
        a^{D-2} -> 1 equals the T13 kernel (53') exactly in D  [vertex-level correspondence].
    (b) The prior-audit exact-D form (t5-exactD),
          -i k^2 k { D(D-1)/4 [pihat + ln(aa')] a^D Box - D [pihat + ln(aa')] a^{D-2} lap
                     + D(D-1)^2/4 H^2 a^D } delta  (+ B/C part),
        is reproduced by this code from the KW07-frame kernel (cross-check of the code).
    (c) Removing a^{D-2} from (t5-exactD) term by term (a^D Box -> d^2, a^{D-2} lap -> lap,
        a^D -> a^2) does NOT give (57'): the mass-like term differs, D(D-1)^2/4 H^2 a^2
        versus D(D-1)/4 H^2 a^2 (9 versus 3 at D = 4), because a^{D-2} sits inside the
        derivative in d^mu(a^{D-2} ln a d_mu delta) = (1/2) ln(aa') a^D Box delta
        + (D-1)/2 H^2 a^D delta, whereas d^mu(ln a d_mu delta) = (1/2) ln(aa') d^2 delta
        + (1/2) H^2 a^2 delta.  General weight w: the mass term is (w+1)/2 H^2 a^{w+2}.
    (d) Relation of (57') to the KW07 printed (I.44): (57') = - (I.44)|printed with
        a^D Box -> d^2, a^{D-2} lap -> lap, the constants -2, +2 dropped and 9 H^2 a^D -> 3 H^2 a^2
        (so the KW07 sign finding S1 and the B1 constants are not present in (57')).

Method
    SymPy, kernels acting on f(eta, x1), a' = H a^2, exact in D.

Expected result
    (a) True; (b) True; (c) False for the naive removal, True with the corrected mass term,
    weight-w mass term (w+1)/2 True; (d) True.

Runtime
    about 1 s.
"""
import sympy as sp
import common as C

D, H, t, f, a, L, Pc = C.D, C.H, C.t, C.f, C.a_t, C.L_t, C.Pc
d0, lap, flat, symln = C.d0, C.lap, C.flat_box, C.sym_ln
k = sp.Symbol('k', positive=True)
I = sp.I
pihat = -Pc
Lam = k*(pihat + 2*L)
b = -k/(D - 2)


def same(e1, e2):
    dif = C.coeffs(sp.expand(e1 - e2))
    return all(sp.simplify(v) == 0 for v in dif.values())


def kernel_w(w):
    """-i k^2 { D(D-1)/4 d^mu(a^w Lam d_mu f) - D a^w Lam lap f } - i k^2 b (D-4)/(2(D-3)) {D d0(a^w d0 f) + (D-2) a^w lap f}
       (prior audit t5-kernelD with a^{D-2} -> a^w), divided by kappa^2."""
    dmu = lambda G, g: -d0(G*d0(g)) + G*lap(g)
    return (-I*(D*(D - 1)/4*dmu(a**w*Lam, f) - D*a**w*Lam*lap(f))
            - I*b*(D - 4)/(2*(D - 3))*(D*d0(a**w*d0(f)) + (D - 2)*a**w*lap(f)))


der53 = (-I*(D*(D - 1)/4*(-d0(Lam*d0(f)) + Lam*lap(f)) - D*Lam*lap(f))
         + I*k*(D - 4)/(2*(D - 2)*(D - 3))*(D*d0(d0(f)) + (D - 2)*lap(f)))
print("== (a) KW07-frame kernel with a^{D-2} -> 1 == T13 kernel (53') ==")
print("  ", same(kernel_w(0), der53))

print("== (b) prior-audit exact-D form (t5-exactD) reproduced from the KW07-frame kernel ==")
aDBox = lambda g: -d0(a**(D - 2)*d0(g)) + a**(D - 2)*lap(g)        # a^D Box = d^mu(a^{D-2} d_mu)
exactD_KW = (-I*k*(D*(D - 1)/4*(pihat*aDBox(f) + symln(aDBox)) - D*(pihat*a**(D - 2)*lap(f)
                                                                   + symln(lambda g: a**(D - 2)*lap(g)))
                   + D*(D - 1)**2/4*H**2*a**D*f)
             - I*b*(D - 4)/(2*(D - 3))*(D*d0(a**(D - 2)*d0(f)) + (D - 2)*a**(D - 2)*lap(f)))
print("  ", same(kernel_w(D - 2), exactD_KW))

print("== (c) term-by-term removal of a^{D-2} from (t5-exactD) versus (57') ==")
der57 = I*k*(D*(D - 1)/4*(Pc*flat(f) - symln(flat)) - D*(Pc*lap(f) - symln(lap)) - D*(D - 1)/4*H**2*a**2*f
             + (D - 4)/(2*(D - 2)*(D - 3))*(D*d0(d0(f)) + (D - 2)*lap(f)))
naive = (-I*k*(D*(D - 1)/4*(pihat*flat(f) + symln(flat)) - D*(pihat*lap(f) + symln(lap))
               + D*(D - 1)**2/4*H**2*a**2*f)
         - I*b*(D - 4)/(2*(D - 3))*(D*d0(d0(f)) + (D - 2)*lap(f)))
print("  naive removal (mass term D(D-1)^2/4 H^2 a^2) == (57'):", same(naive, der57))
fixed = naive + I*k*D*(D - 1)*(D - 2)/4*H**2*a**2*f
print("  with the mass term D(D-1)/4 H^2 a^2 instead == (57'):", same(fixed, der57))
wsym = sp.Symbol('w')
lhs_w = -d0(a**wsym*L*d0(f)) + a**wsym*L*lap(f)
rhs_w = sp.Rational(1, 2)*symln(lambda g: -d0(a**wsym*d0(g)) + a**wsym*lap(g)) + (wsym + 1)/2*H**2*a**(wsym + 2)*f
print("  d^mu(a^w ln a d_mu delta) == (1/2) ln(aa') d^mu(a^w d_mu delta) + (w+1)/2 H^2 a^{w+2} delta:",
      same(lhs_w, rhs_w))

print("== (d) (57') versus the KW07 printed (I.44) ==")
# printed (I.44): i k^2 k { [-D(D-1)/4 Pc - 2 + 3 ln(aa')] a^D Box + [D Pc + 2 - 4 ln(aa')] a^{D-2} lap + 9 H^2 a^D } delta
mapped = I*k*((-D*(D - 1)/4*Pc - 0)*flat(f) + 3*symln(flat) + (D*Pc + 0)*lap(f) - 4*symln(lap) + 3*H**2*a**2*f)
lc_m = C.laurent_op(-mapped/(I*k))
lc_d = C.laurent_op(der57/(I*k))
print("  (57') == -[(I.44) printed: a^D Box -> d^2, a^{D-2} lap -> lap, -2,+2 -> 0, 9H^2a^D -> 3H^2a^2] (to O(eps^0)):",
      all(sp.simplify(lc_m[kk][0] - lc_d[kk][0]) == 0 and sp.simplify(lc_m[kk][1] - lc_d[kk][1]) == 0 for kk in lc_d))
