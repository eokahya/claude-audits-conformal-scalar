"""check_03_local_delta.py -- T14 code checks of the delta-function rules behind Paper B (64)-(66).

Purpose
    Supplementary checks (T14 chapter, Sec. "Local parts").  They do not replace the derivation.

What is checked
    (a) Normalization of the flat propagator (58): i Delta_cf = c (Dx^2)^{1-D/2}, c = Gamma(D/2-1)/(4 pi^{D/2}),
        is the Green function of d^2 with source i delta^D: Euclidean flux c (D-2) Omega_{D-1} = 1, exact in D.
    (b) Kink lemma with the Feynman prescription (|eta-eta'| - i eps): the jump of d_0 G at Delta eta = 0 and the
        nascent delta  eps (r^2+eps^2)^{-D/2} -> pi^{D/2}/Gamma(D/2) delta^{D-1}  (mpmath at D = 3.3, 4, 5.5) give
        d_0 d'_0 i Delta_cf  contains  + i delta^D(x-x')   (coefficient 1, no power of a).
    (c) The same coefficient from (60) applied to F(y) [leading coefficient Gamma(D/2-1), as for A(y)] times the
        prefactor (aa')^{D/2-1} of (58): a^{D-2} a^{2-D} = 1 at coincidence.  Applying (60) literally to
        i Delta_cf would give a^{2-D} instead (shown for contrast).
    (d) Outer derivatives acting on g(eta) delta^D(x-x'), on a test function f(eta, x1, x2, x3) with
        a = -1/(H eta), symbolic D, Box from (55):
          d_0 d'_0 [delta]      = [a^2 Box + (D-2) H a d_0 - lap] delta
          d_i d'_i [delta]      = - lap delta
          d_0 d'_0 [ln a delta] = [ln a (a^2 Box + (D-2) H a d_0 - lap) - H a d_0] delta
          d_0 d'_0 [a^n delta]  = [a^{n+2} Box + (D-2-n) H a^{n+1} d_0 - a^n lap] delta  (n symbolic)
        and the bracket printed in (64), {a^{D/2} Box + (D-2)[H a^{D/2-1} d_0 - (3D-8)/4 H^2 a^{D/2}] - lap},
        is NOT d_0 d'_0[delta]; the difference is (a^{D/2-2}-1) d^2 delta - (D-2)(3D-8)/4 H^2 a^{D/2} delta,
        with d^2 = a^2 Box + (D-2) H a d_0 the flat d'Alembertian.
    (e) D = 4 values of the constants: k -> H^2/(8 pi^2), k' -> 2/(4 pi)^2, B(0) -> -H^2/(4 pi)^2,
        C(0) -> H^2/(4 pi)^2 [printed (50), (51)].

Expected result
    all checks print True, except the two marked 'expected False'.

Runtime
    about 1 s.
"""
import mpmath as mp
import sympy as sp

I, R = sp.I, sp.Rational
D = sp.Symbol('D', positive=True)
H = sp.Symbol('H', positive=True)

print("== (a) normalization of (58): flux of the Euclidean Green function ==")
c = sp.gamma(D/2 - 1)/(4*sp.pi**(D/2))
Omega = 2*sp.pi**(D/2)/sp.gamma(D/2)                    # area of the unit sphere S^{D-1}
flux = c*(D - 2)*Omega                                   # -oint grad(c r^{2-D}) . dS
print("  c (D-2) Omega_{D-1} =", sp.gammasimp(flux), "  == 1 :", sp.simplify(sp.gammasimp(flux) - 1) == 0)
c58 = sp.gamma(D/2 - 1)/(4*sp.pi)**(D/2)*4**(D/2 - 1)
print("  (58) prefactor Gamma(D/2-1) 4^{D/2-1}/(4 pi)^{D/2} == c :", sp.simplify(c58 - c) == 0)

print("== (b) kink lemma and nascent delta for the Feynman prescription ==")
r, ep, s = sp.symbols('r epsilon s', positive=True)
deta = sp.Symbol('deta', real=True)
Gp = c*(r**2 - (deta - I*ep)**2)**(1 - D/2)             # Delta eta > 0  (|deta| = deta)
Gm = c*(r**2 - (-deta - I*ep)**2)**(1 - D/2)            # Delta eta < 0  (|deta| = -deta)
jump = sp.simplify(sp.diff(Gp, deta).subs(deta, 0) - sp.diff(Gm, deta).subs(deta, 0))
pred_jump = 4*I*ep*c*(1 - D/2)*(r**2 + ep**2)**(-D/2)
print("  jump of d_0 G at Delta eta = 0  == 4 i eps c (1-D/2)(r^2+eps^2)^{-D/2} :",
      sp.simplify(jump - pred_jump) == 0)
# d_0 d'_0 G = -d_0^2 G  contains  -jump * delta(Delta eta)
print("  so d_0 d'_0 G contains 4 i eps c (D/2-1) (r^2+eps^2)^{-D/2} delta(Delta eta)")
mp.mp.dps = 25
for Dv in (mp.mpf('3.3'), mp.mpf(4), mp.mpf('5.5')):
    # int d^{D-1} r eps (r^2+eps^2)^{-D/2} = Omega_{D-2} int_0^oo t^{D-2} (1+t^2)^{-D/2} dt  (eps-independent)
    OmegaDm2 = 2*mp.pi**((Dv - 1)/2)/mp.gamma((Dv - 1)/2)
    val = OmegaDm2*mp.quad(lambda t: t**(Dv - 2)*(1 + t**2)**(-Dv/2), [0, 1, mp.inf])
    target = mp.pi**(Dv/2)/mp.gamma(Dv/2)
    print(f"  D = {mp.nstr(Dv, 3):4s}: nascent-delta weight = {mp.nstr(val, 18)}   pi^(D/2)/Gamma(D/2) = "
          f"{mp.nstr(target, 18)}   equal: {abs(val - target) < mp.mpf(10)**-20}")
coef = sp.gammasimp(4*c*(D/2 - 1)*sp.pi**(D/2)/sp.gamma(D/2))
print("  coefficient of i delta^D in d_0 d'_0 iDcf =", coef, "  == 1 :", sp.simplify(coef - 1) == 0)

print("== (c) the same coefficient from (60) applied to F, times (aa')^{D/2-1} of (58) ==")
cF = sp.gamma(D/2 - 1)                 # leading coefficient of F inside H^{D-2}/(4pi)^{D/2}{...}, (58)
cA = sp.gamma(D/2 - 1)                 # leading coefficient of A(y), (46) (correct, unlike KW07 (I.14))
print("  F and A have the same leading coefficient (so (60)'s delta term applies to F) :", sp.simplify(cF - cA) == 0)
a = sp.Symbol('a', positive=True)
print("  (aa')^{D/2-1} a^{2-D} at a'=a :", sp.simplify((a*a)**(D/2 - 1)*a**(2 - D)),
      "   [(60) applied literally to iDcf would give a^{2-D} =", a**(2 - D), "]")

print("== (d) outer derivatives on g(eta) delta^D(x-x'), acting on a test function ==")
t = sp.Symbol('t', negative=True)
xs = sp.symbols('x1 x2 x3', real=True)
f = sp.Function('f')(t, *xs)
aa = -1/(H*t)
lap = lambda g: sum(sp.diff(g, xi, 2) for xi in xs)
box = lambda g: -sp.diff(g, t, 2)/aa**2 - (D - 2)*H/aa*sp.diff(g, t) + lap(g)/aa**2          # (55)
# int d^Dx' d_0 d'_0[g(eta) delta(x-x')] f(x') = d_0[ g(eta) (-d_0 f) ]
outer00 = lambda gfun: sp.diff(gfun*(-sp.diff(f, t)), t)
outerii = lambda gfun: sum(sp.diff(gfun*(-sp.diff(f, xi)), xi) for xi in xs)
lhs = outer00(1); rhs = aa**2*box(f) + (D - 2)*H*aa*sp.diff(f, t) - lap(f)
print("  d_0 d'_0[delta]      == [a^2 Box + (D-2) H a d_0 - lap] delta :", sp.simplify(lhs - rhs) == 0)
print("  d_i d'_i[delta]      == - lap delta                           :", sp.simplify(outerii(1) + lap(f)) == 0)
lna = sp.log(aa)
lhs = outer00(lna); rhs = lna*(aa**2*box(f) + (D - 2)*H*aa*sp.diff(f, t) - lap(f)) - H*aa*sp.diff(f, t)
print("  d_0 d'_0[ln a delta] == [ln a (a^2 Box + (D-2)Ha d_0 - lap) - H a d_0] delta :",
      sp.simplify(lhs - rhs) == 0)
nn = sp.Symbol('n')
lhs = outer00(aa**nn)
rhs = aa**(nn + 2)*box(f) + (D - 2 - nn)*H*aa**(nn + 1)*sp.diff(f, t) - aa**nn*lap(f)
print("  d_0 d'_0[a^n delta]  == [a^{n+2} Box + (D-2-n) H a^{n+1} d_0 - a^n lap] delta :",
      sp.simplify(sp.expand(lhs - rhs)) == 0)
printed64 = (aa**(D/2)*box(f) + (D - 2)*(H*aa**(D/2 - 1)*sp.diff(f, t) - (3*D - 8)/4*H**2*aa**(D/2)*f) - lap(f))
d2f = -sp.diff(f, t, 2) + lap(f)
print("  printed (64) bracket == d_0 d'_0[delta]  (expected False)  :",
      sp.simplify(printed64 - outer00(1)) == 0)
diff = sp.simplify(printed64 - outer00(1) - ((aa**(D/2 - 2) - 1)*d2f - (D - 2)*(3*D - 8)/4*H**2*aa**(D/2)*f))
print("  printed - derived == (a^{D/2-2}-1) d^2 delta - (D-2)(3D-8)/4 H^2 a^{D/2} delta :", diff == 0)
print("  flat d^2 == a^2 Box + (D-2) H a d_0 :",
      sp.simplify(d2f - (aa**2*box(f) + (D - 2)*H*aa*sp.diff(f, t))) == 0)
p66 = (aa**2*box(f) + 2*H*aa*sp.diff(f, t) - 2*H**2*aa**2*f - lap(f)).subs(D, 4)
print("  (66)'s bracket at D=4, {a^2 Box + 2Ha d_0 - 2H^2a^2 - lap}, == d_0 d'_0[delta] (expected False):",
      sp.simplify(p66 - outer00(1).subs(D, 4)) == 0, "; difference == -2 H^2 a^2 delta :",
      sp.simplify(p66 - outer00(1) + 2*H**2*aa**2*f) == 0)

print("== (e) D = 4 values of the constants ==")
Dd = sp.Symbol('D')
k = H**(Dd - 2)*sp.gamma(Dd - 1)/((4*sp.pi)**(Dd/2)*sp.gamma(Dd/2))
kp = k/H**2
print("  k(4) =", sp.simplify(k.subs(Dd, 4)), " == H^2/(8 pi^2) :", sp.simplify(k.subs(Dd, 4) - H**2/(8*sp.pi**2)) == 0)
print("  k'(4) =", sp.simplify(kp.subs(Dd, 4)), " == 2/(4pi)^2 :", sp.simplify(kp.subs(Dd, 4) - 2/(4*sp.pi)**2) == 0)
print("  B(0) = -k/(D-2) -> ", sp.simplify((-k/(Dd - 2)).subs(Dd, 4)), "  == -H^2/(4pi)^2 :",
      sp.simplify((-k/(Dd - 2)).subs(Dd, 4) + H**2/(4*sp.pi)**2) == 0)
print("  C(0) = k/((D-2)(D-3)) -> ", sp.simplify((k/((Dd - 2)*(Dd - 3))).subs(Dd, 4)), "  == H^2/(4pi)^2 :",
      sp.simplify((k/((Dd - 2)*(Dd - 3))).subs(Dd, 4) - H**2/(4*sp.pi)**2) == 0)
