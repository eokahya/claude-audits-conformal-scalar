"""verify_independent.py -- verification pass for T13 (Paper B, kinetic 4-point part), separate routes.

Purpose
    Adversarial re-check of the main T13 results by routes that differ from the derivation
    scripts.  This file imports NOTHING from the other T13 scripts (no common.py, no
    printed_inputs.py, no derived.py); every input is typed in again from the page renders of
    Paper B (arXiv:1704.05880v3).

Checks
    (V0) Input (14): sqrt(-g) g^{mu nu} for g = eta + kappa h with a random rational symmetric h at
         D = 5 (the derivation checked D = 3, 4 with symbolic h), series to O(kappa^2).
    (V1) <Q^{mu nu}> by direct Wick contraction of Q^{mu nu} = 1/8 eta h^2 - 1/4 eta h.h
         - 1/2 h h^{mu nu} + h^{mu rho} h_rho^nu with <h_ab h_rs> = T^A Lam + T^B b + T^C c
         [(42)-(44)], explicit components at D = 4, ..., 8 (one D beyond the derivation),
         against the closed forms <Q>_A = Lam[-D(D-1)/4 eta + D etabar] and
         <Q>_BC = (D-4)k/(2(D-2)(D-3)) [(D-2) etabar + D d0d0]; the D = 4 finite parts of (52).
    (V2) Test functions with the explicit scale factor a = -1/(H t), ln a = -ln(-H t):
         (a) master kernel i kappa^2 d_mu[<Q> d_nu f] == derived (B.57'), exact in D, both in the
             d^2/lap basis and in Paper B's a^2 Box / H a d_0 / lap layout;
         (b) Box from its definition a^{-D} d_mu(a^{D-2} eta^{mu nu} d_nu) == printed (55);
         (c) (B.54') and the printed (54) line 2 (difference on f);
         (d) weight-w identity d^mu(a^w ln a d_mu delta) = 1/2 ln(aa') d^mu(a^w d_mu delta)
             + (w+1)/2 H^2 a^{w+2} delta for symbolic w;
         (e) Laurent coefficients (pole/eps, finite) of d_t^2 f, lap f, d_t f, f in units
             i kappa^2 k for the derived (B.57'), the printed (57) (literal a^{D/2}, a^{D/2-1}),
             the printed (53), and the printed (53) with the printed (54) inserted;
         (f) formal adjoint (x <-> x') test, order by order, of the same kernels.
    (V3) Numerical coincidence limits of the printed series (45)-(48) at D = 1.4 (the derivation
         used D = 0.6), a = a' = 0.8, both readings of "i Delta_cf" in (47)-(48).
    (V4) Diagnosis only: scan of simple readings of the D = 4 finite parts of (52) for the printed
         finite term -i kappa^2 (H^2/4 pi^{D/2}) (1/4) d_0^2 delta of (53), i.e. <Q>_BC = -chi d0d0.
    (V5) Diagnosis only: 1/4 x [ln term of the printed (53) through the printed (54)] at D = 4,
         in Paper B's layout, against the printed finite part of (57).

Method
    SymPy (exact, general D where stated); mpmath (40 digits) for (V3); exact fractions for (V4).
    Kernel rule: c(x) g(x') O_x delta(x - x') acts on f as c(x) O_x[g f](x); in particular
    ln(aa') O delta acts as L O f + O(L f).

Expected result
    (V0) True. (V1) True at D = 4..8; finite parts X1 = 4, X2 = -2, X3 = [2 d0d0 + 2 etabar],
    i[_{a r} D^{r s}] = -2 d^0_a d^s_0 (units chi = H^2/16pi^2); <Q>_BC(D=4) = 0.
    (V2) (a), (b), (c: derived) True; printed (54) - LHS = 2L f_tt + H a f_t + H^2 a^2 f/2;
    (d) True; (e) as Table tab:T13:57b of the chapter; (f) derived and printed (53) symmetric,
    printed (57) not (pole: -16 H a d_t - 8 H^2 a^2).
    (V3) differences -> 0 like (y/4)^{0.3} for both readings.
    (V4) no reading with the printed line-3 etabar coefficient 1 and at most two other changes;
    two single factor-2 slips reproduce the term, both with the derived line-3 etabar coefficient 2.
    (V5) three of the four printed finite numbers agree; the ln(aa') lap one has the opposite sign.

Runtime
    about 6 s.
"""
import itertools
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

R = sp.Rational
I = sp.I


def head(s):
    print("\n== " + s + " ==")


# ---------------------------------------------------------------------------------------------- (V0)
head("(V0) input (14) at D = 5, random rational symmetric h")
kap = sp.Symbol('kappa')
n5 = 5
eta5 = sp.diag(-1, 1, 1, 1, 1)
vals = [R(3, 7), R(-2, 5), R(1, 3), R(5, 11), R(-1, 4), R(2, 9), R(-3, 8), R(1, 6), R(4, 13), R(-5, 7),
        R(1, 2), R(-2, 3), R(3, 5), R(1, 9), R(-4, 11)]
h = sp.zeros(n5, n5)
it = iter(vals)
for i in range(n5):
    for j in range(i, n5):
        h[i, j] = h[j, i] = next(it)
g = eta5 + kap*h
ginv_series = (eta5.inv() - kap*eta5.inv()*h*eta5.inv() + kap**2*eta5.inv()*h*eta5.inv()*h*eta5.inv())
assert sp.simplify((g*ginv_series - sp.eye(n5)).applyfunc(lambda z: sp.series(z, kap, 0, 3).removeO())) == sp.zeros(n5, n5)
sq = sp.series(sp.sqrt(-g.det()), kap, 0, 3).removeO()
lhs = (ginv_series*sq).applyfunc(lambda z: sp.expand(sp.series(sp.expand(z), kap, 0, 3).removeO()))
hup = eta5.inv()*h*eta5.inv()                     # h^{mu nu}
htr = sum(eta5.inv()[i, i]*h[i, i] for i in range(n5))
hh = sum(hup[i, j]*h[i, j] for i in range(n5) for j in range(n5))
hmrhrn = hup*eta5*hup                             # h^{mu rho} h_rho^nu
rhs = eta5.inv() + kap*(R(1, 2)*eta5.inv()*htr - hup) \
      + kap**2*(R(1, 8)*eta5.inv()*htr**2 - R(1, 4)*eta5.inv()*hh - R(1, 2)*htr*hup + hmrhrn)
print("  sqrt(-g) g^{mu nu} == (14) bracket to O(kappa^2):", sp.simplify(lhs - rhs.applyfunc(sp.expand)) == sp.zeros(n5, n5))

# ---------------------------------------------------------------------------------------------- (V1)
head("(V1) <Q^{mu nu}> by direct Wick contraction, D = 4..8")
Lam, b, c, k = sp.symbols('Lambda b c k')


def wick(Dv):
    n = Dv
    eta = sp.diag(*([-1] + [1]*(n - 1)))
    etab = sp.diag(*([0] + [1]*(n - 1)))
    u = [1] + [0]*(n - 1)
    TA = lambda a_, b_, r, s: etab[a_, r]*etab[b_, s] + etab[a_, s]*etab[b_, r] - R(2, Dv - 3)*etab[a_, b_]*etab[r, s]
    TB = lambda a_, b_, r, s: -(u[a_]*etab[b_, r]*u[s] + u[a_]*etab[b_, s]*u[r] + u[b_]*etab[a_, r]*u[s] + u[b_]*etab[a_, s]*u[r])
    fT = lambda a_, b_: (Dv - 3)*u[a_]*u[b_] + etab[a_, b_]
    TC = lambda a_, b_, r, s: R(2, (Dv - 3)*(Dv - 2))*fT(a_, b_)*fT(r, s)
    Rg = range(n)
    X = {ix: TA(*ix)*Lam + TB(*ix)*b + TC(*ix)*c for ix in itertools.product(Rg, Rg, Rg, Rg)}
    ei = eta.inv()
    X1 = sp.expand(sum(ei[p, p]*ei[r, r]*X[(p, p, r, r)] for p in Rg for r in Rg))
    X2 = sp.expand(sum(ei[p, p]*ei[q, q]*X[(p, q, p, q)] for p in Rg for q in Rg))
    X3 = sp.Matrix(n, n, lambda m, l: sp.expand(sum(ei[p, p]*ei[m, m]*ei[l, l]*X[(p, p, m, l)] for p in Rg)))
    Y = sp.Matrix(n, n, lambda al, si: sp.expand(sum(ei[r, r]*ei[si, si]*X[(al, r, r, si)] for r in Rg)))
    X4 = sp.Matrix(n, n, lambda m, l: sp.expand(sum(ei[m, p]*Y[p, l] for p in Rg)))
    Q = (R(1, 8)*X1 - R(1, 4)*X2)*ei - R(1, 2)*X3 + X4
    d0d0 = sp.zeros(n, n)
    d0d0[0, 0] = 1
    QA = Lam*(-R(Dv*(Dv - 1), 4)*ei + Dv*etab)
    QBC = (R(Dv - 4, 2*(Dv - 2)*(Dv - 3))*k*((Dv - 2)*etab + Dv*d0d0))
    okQ = sp.simplify(Q.subs({b: -k/(Dv - 2), c: k/((Dv - 2)*(Dv - 3))}) - QA - QBC) == sp.zeros(n, n)
    okX4 = X4 == X4.T
    return okQ, okX4, X1, X2, X3, Y, Q


for Dv in range(4, 9):
    okQ, okX4, X1, X2, X3, Y, Q = wick(Dv)
    print(f"  D={Dv}: <Q> == <Q>_A + <Q>_BC (closed forms, b=-k/(D-2), c=k/((D-2)(D-3))): {okQ};  X4 symmetric: {okX4}")
    if Dv == 4:
        chi = sp.Symbol('chi')
        sub = {b: -chi, c: chi, Lam: 0}
        print(f"    D=4 finite parts (units chi=H^2/16pi^2): X1 = {X1.subs(sub)}, X2 = {X2.subs(sub)}, "
              f"X3^00 = {X3[0, 0].subs(sub)}, X3^11 = {X3[1, 1].subs(sub)}, "
              f"i[_ar D^r s]: (0,0) = {Y[0, 0].subs(sub)}, (1,1) = {Y[1, 1].subs(sub)}")
        print(f"    D=4 <Q>_BC = {[Q[i, i].subs(sub) for i in range(4)]}  (diagonal; off-diagonal zero: "
              f"{all(Q[i, j] == 0 for i in range(4) for j in range(4) if i != j)})")

# ---------------------------------------------------------------------------------------------- (V2)
head("(V2) test functions, explicit a = -1/(H t)")
D, H, eps = sp.symbols('D H epsilon', positive=True)
w = sp.Symbol('w')
t = sp.Symbol('t', negative=True)
x = sp.Symbol('x', real=True)
Pc, kap2 = sp.symbols('Pc kappa2')
kk = sp.Symbol('k')
a = -1/(H*t)
L = -sp.log(-H*t)                  # ln a
f = sp.Function('f')(t, x)
lap = lambda F: sp.diff(F, x, 2)
d2 = lambda F: -sp.diff(F, t, 2) + lap(F)
box = lambda F: -sp.diff(F, t, 2)/a**2 - (D - 2)*H/a*sp.diff(F, t) + lap(F)/a**2      # printed (55)
lnaa = lambda op, F: L*op(F) + op(L*F)

# (b) Box from its definition with g^ = a^2 eta (sqrt(-g^) = a^D, g^{mu nu} = a^{-2} eta^{mu nu})
boxdef = (-sp.diff(a**(D - 2)*sp.diff(f, t), t) + a**(D - 2)*lap(f))/a**D
print("  (b) a^{-D} d_mu(a^{D-2} eta^{mu nu} d_nu f) == printed (55):", sp.simplify(sp.expand(boxdef - box(f))) == 0)

# (a) master kernel vs derived (B.57')
LamT = kk*(-Pc + 2*L)
bb, cc = -kk/(D - 2), kk/((D - 2)*(D - 3))
q0 = D*(D - 1)/4*LamT - (D - 1)/2*bb - R(3, 2)*cc          # <Q^{00}>
qs = (D - D*(D - 1)/4)*LamT - (D - 3)/2*bb - R(1, 2)*cc     # <Q^{ii}>
master = I*kap2*(sp.diff(q0*sp.diff(f, t), t) + qs*lap(f))
BC = I*kap2*kk*(D - 4)/(2*(D - 2)*(D - 3))*(D*sp.diff(f, t, 2) + (D - 2)*lap(f))
K57 = I*kap2*kk*(D*(D - 1)/4*(Pc*d2(f) - lnaa(d2, f)) - D*(Pc*lap(f) - lnaa(lap, f)) - D*(D - 1)/4*H**2*a**2*f) + BC
K57lay = I*kap2*kk*(D*(D - 1)/4*(Pc*a**2*box(f) - a**2*lnaa(box, f))
                    + D*(D - 1)*(D - 2)/4*(Pc*H*a*sp.diff(f, t) - H*a*lnaa(lambda F: sp.diff(F, t), f))
                    - D*(Pc*lap(f) - lnaa(lap, f)) - D*(D - 1)/4*H**2*a**2*f) + BC
print("  (a) i k^2 d_mu[<Q> d_nu f] == derived (B.57') [d^2, lap basis], exact D:", sp.simplify(sp.expand(master - K57)) == 0)
print("      ... == derived (B.57') [Paper B layout a^2 Box, H a d_t, lap, H^2 a^2], exact D:",
      sp.simplify(sp.expand(master - K57lay)) == 0)

# (c) (54)
lhs54 = -sp.diff(L*sp.diff(f, t), t) + L*lap(f)                       # d^mu(ln a d_mu f)
der54 = R(1, 2)*lnaa(d2, f) + R(1, 2)*H**2*a**2*f
pr54 = -(H*a*sp.diff(f, t) + R(1, 2)*a**2*lnaa(box, f) + (D - 2)/2*H*a*lnaa(lambda F: sp.diff(F, t), f) - lnaa(lap, f))
print("  (c) (B.54') == LHS:", sp.simplify(sp.expand(der54 - lhs54)) == 0)
dd = sp.expand(pr54 - lhs54)
c_tt = dd.coeff(sp.diff(f, t, 2))
c_t = dd.coeff(sp.diff(f, t))
c_0 = sp.expand(dd - c_tt*sp.diff(f, t, 2) - c_t*sp.diff(f, t)).coeff(f)
print("      printed (54) - LHS == 2 ln a f_tt + H a f_t + H^2 a^2 f/2:",
      all(sp.simplify(z) == 0 for z in (c_tt - 2*L, c_t - H*a, c_0 - H**2*a**2/2, dd.coeff(sp.diff(f, x, 2)))))
print("      printed (54) == LHS:", sp.simplify(dd) == 0)

# (d) weight-w identity
lw = -sp.diff(a**w*L*sp.diff(f, t), t) + a**w*L*lap(f)
opw = lambda F: -sp.diff(a**w*sp.diff(F, t), t) + a**w*lap(F)
rw = R(1, 2)*lnaa(opw, f) + (w + 1)/2*H**2*a**(w + 2)*f
print("  (d) weight-w identity (symbolic w):", sp.simplify(sp.expand(lw - rw)) == 0)

# (e) Laurent coefficients
fs = [sp.diff(f, t, 2), sp.diff(f, x, 2), sp.diff(f, t), f]
names = ['d_t^2 f', 'lap f  ', 'd_t f  ', 'f      ']
A_, L_ = sp.symbols('A L')
PcS = sp.series(sp.pi*sp.cot(sp.pi*(4 + eps)/2), eps, 0, 2).removeO()


def coeffs(expr):
    expr = sp.expand(expr)
    out, rest = [], expr
    for F in fs[:3]:
        cf = expr.coeff(F)
        out.append(cf)
        rest = sp.expand(rest - cf*F)
    out.append(rest.coeff(f))
    assert sp.simplify(sp.expand(rest - out[-1]*f)) == 0
    return out


def conv(z):
    z = sp.expand(z).subs({sp.log(-H*t): -L_, sp.log(-1/(H*t)): L_}).subs(t, -1/(H*A_))
    z = sp.expand(sp.expand_log(sp.expand(z), force=True)).subs(sp.log(A_), L_)
    return sp.simplify(sp.expand(z))


def laurent(cf):
    e = sp.series(sp.expand(cf.subs(D, 4 + eps).subs(Pc, PcS)), eps, 0, 1).removeO()
    e = sp.expand(e)
    return conv(e.coeff(eps, -1)), conv(e.coeff(eps, 0))


kfull = H**(D - 2)*sp.gamma(D - 1)/((4*sp.pi)**(D/2)*sp.gamma(D/2))
r53 = sp.simplify(H**2/(4*sp.pi**(D/2))/kfull)                      # (53) finite prefactor / k
Kp57 = I*kap2*kk/H**2*(H**2*a**(D/2)*(Pc*D*(D - 5)/4*box(f) - R(1, 4)*lnaa(box, f))
                       + H**3*a**(D/2 - 1)*((Pc*(D - 2) - R(1, 2))*sp.diff(f, t) - R(1, 2)*lnaa(lambda F: sp.diff(F, t), f))
                       - H**2*(Pc*D*(D - 5)/4*lap(f) + R(1, 2)*lnaa(lap, f)))
Kp53 = I*kap2*kk*Pc*(D*(D - 1)/4 - D)*d2(f) - I*kap2*kk*r53*((D*(D - 1)/4 - D)*lhs54 + R(1, 4)*sp.diff(f, t, 2))
Kch = I*kap2*kk*Pc*(D*(D - 1)/4 - D)*d2(f) - I*kap2*kk*r53*((D*(D - 1)/4 - D)*pr54 + R(1, 4)*sp.diff(f, t, 2))
kernels = [("derived (B.57')", K57), ("printed (57), literal a^{D/2}", Kp57), ("printed (53)", Kp53),
           ("printed (53) + printed (54)", Kch)]
cds = {}
print("  (e) Laurent coefficients, units i kappa^2 k (A = a, L = ln a)")
for nm, K in kernels:
    cd = coeffs(K/(I*kap2*kk))
    cds[nm] = cd
    print(f"    {nm}")
    for lab, cf in zip(names, cd):
        p, fi = laurent(cf)
        print(f"       {lab}: pole/eps {str(p):12s} finite {fi}")

# (f) formal adjoint
print("  (f) x<->x' symmetry (K^T - K), units i kappa^2 k")
g_ = sp.Function('g')(t, x)
for nm, _ in kernels:
    ctt, cxx, ct, c0 = cds[nm]
    Kg = ctt*sp.diff(g_, t, 2) + cxx*sp.diff(g_, x, 2) + ct*sp.diff(g_, t) + c0*g_
    KTg = sp.diff(ctt*g_, t, 2) + cxx*sp.diff(g_, x, 2) - sp.diff(ct*g_, t) + c0*g_
    dif = sp.expand(KTg - Kg)
    dt_c = dif.coeff(sp.diff(g_, t))
    d0_c = sp.expand(dif - dt_c*sp.diff(g_, t)).coeff(g_)
    pt, ft = laurent(dt_c)
    p0, f0 = laurent(d0_c)
    sym = all(sp.simplify(z) == 0 for z in (pt, ft, p0, f0))
    print(f"    {nm:30s}: symmetric {sym};  d_t: pole {pt}, fin {ft};  f: pole {p0}, fin {f0}")

# ---------------------------------------------------------------------------------------------- (V3)
head("(V3) numerical coincidence limits of (45)-(48) at D = 1.4, H = 1, a = a' = 0.8")
mp.mp.dps = 40
Dv, a0 = mp.mpf('1.4'), mp.mpf('0.8')
N = 1/(4*mp.pi)**(Dv/2)
kN = N*mp.gamma(Dv - 1)/mp.gamma(Dv/2)
A_y = lambda y: N*(mp.gamma(Dv/2 - 1)*(4/y)**(Dv/2 - 1) + mp.gamma(Dv/2 + 1)/(Dv/2 - 2)*(4/y)**(Dv/2 - 2)
                   - mp.pi*mp.cot(mp.pi*Dv/2)*mp.gamma(Dv - 1)/mp.gamma(Dv/2)
                   + mp.nsum(lambda n: mp.gamma(n + Dv - 1)/mp.gamma(n + Dv/2)*(y/4)**n/n
                             - mp.gamma(n + Dv/2 + 1)/mp.gamma(n + 2)*(y/4)**(n - Dv/2 + 2)/(n - Dv/2 + 2), [1, mp.inf]))
F_y = lambda y: N*mp.gamma(Dv/2 - 1)*(4/y)**(Dv/2 - 1)
B_y = lambda y, cf: cf(y) - N*mp.nsum(lambda n: mp.gamma(n + Dv - 2)/mp.gamma(n + Dv/2)*(y/4)**n
                                     - mp.gamma(n + Dv/2)/mp.gamma(n + 2)*(y/4)**(n - Dv/2 + 2), [0, mp.inf])
C_y = lambda y, cf: cf(y) + N*mp.nsum(lambda n: (n + 1)*mp.gamma(n + Dv - 3)/mp.gamma(n + Dv/2)*(y/4)**n
                                     - (n - Dv/2 + 3)*mp.gamma(n + Dv/2 - 1)/mp.gamma(n + 2)*(y/4)**(n - Dv/2 + 2), [0, mp.inf])
limA = kN*(-mp.pi*mp.cot(mp.pi*Dv/2) + 2*mp.log(a0))
limB, limC = -kN/(Dv - 2), kN/((Dv - 2)*(Dv - 3))
for rd, cf in [("F(y)", F_y), ("(aa')^{D/2-1} F(y)", lambda y: (a0*a0)**(Dv/2 - 1)*F_y(y))]:
    print("  reading of i Delta_cf:", rd)
    for y in [mp.mpf('1e-3'), mp.mpf('1e-6'), mp.mpf('1e-9'), mp.mpf('1e-12')]:
        print(f"    y={mp.nstr(y, 2):6s}  A-(49) {mp.nstr(A_y(y) + kN*mp.log(a0*a0) - limA, 5):>12s}"
              f"  B-(50) {mp.nstr(B_y(y, cf) - limB, 5):>12s}  C-(51) {mp.nstr(C_y(y, cf) - limC, 5):>12s}"
              f"  (y/4)^0.3 = {mp.nstr((y/4)**(1 - Dv/2), 4)}")

# ---------------------------------------------------------------------------------------------- (V4)
head("(V4) diagnosis: readings of the D=4 finite parts of (52) that give the printed (1/4) d_0^2 term of (53)")
der = dict(X1=Fr(4), X2=Fr(-2), al=Fr(2), be=Fr(2), g=Fr(-2), c3=Fr(1, 2))
print("  <Q>_BC = 1/8 eta X1 - 1/4 eta X2 - c3 [al d0d0 + be etabar] + eta^{m a}(g d^0_a d^n_0), units chi;")
print("  derived: X1=4, X2=-2, al=2, be=2, g=-2, c3=1/2;  printed (52): be=1;  target <Q>_BC = -d0d0 (kernel -i k^2 chi d_0^2)")
half = [Fr(m, 2) for m in range(-12, 13)]
grid = dict(X1=[Fr(4), Fr(2), Fr(8), Fr(-4), Fr(0)], X2=[Fr(-2), Fr(-1), Fr(-4), Fr(2), Fr(0)], al=half, be=half, g=half,
            c3=[Fr(1, 2), Fr(1, 4)])
hits = []
for X1v, X2v, al, be, gg, c3 in itertools.product(*grid.values()):
    e_c = Fr(1, 8)*X1v - Fr(1, 4)*X2v
    if e_c - c3*be == 0 and -e_c - c3*al - gg == -1:
        dev = [nm for nm, v in zip(grid, (X1v, X2v, al, be, gg, c3)) if v != der[nm]]
        hits.append((len(dev), dev, dict(X1=X1v, X2=X2v, al=al, be=be, g=gg, c3=c3)))
hits.sort(key=lambda z: (z[0], str(z[1])))
for nd, dev, dct in hits:
    if nd <= 1:
        print(f"    {nd} change(s) {dev}: " + ", ".join(f"{kx}={vx}" for kx, vx in dct.items()))
print("    readings with the printed be = 1: minimal number of further changes =",
      min(nd - 1 for nd, dev, dct in hits if dct['be'] == 1))

# ---------------------------------------------------------------------------------------------- (V5)
head("(V5) diagnosis: 1/4 x [printed (53) ln term through printed (54)] at D = 4, units i kappa^2 k/H^2")
# printed (53) ln term at D=4: -i k^2 (2k) [3 - 4] d^mu[ln a d_mu] delta = +2 i k^2 k d^mu[ln a d_mu] delta
# printed (54) at D=4: d^mu[ln a d_mu] delta = -[H a d_0 + 1/2 ln(aa') a^2 Box + ln(aa') H a d_0 - ln(aa') lap] delta
rec = {k_: R(1, 4)*2*v for k_, v in {'const H^3 a d_0': -1, 'ln H^2 a^2 Box': -R(1, 2), 'ln H^3 a d_0': -1,
                                      'ln H^2 lap': 1}.items()}
prt = {'const H^3 a d_0': -R(1, 2), 'ln H^2 a^2 Box': -R(1, 4), 'ln H^3 a d_0': -R(1, 2), 'ln H^2 lap': -R(1, 2)}
for k_ in rec:
    print(f"    {k_:17s}: reconstruction {str(rec[k_]):5s} printed (57) {str(prt[k_]):5s} {'agree' if rec[k_] == prt[k_] else 'DIFFER'}")
print("    prefactor ratio H^2/(4 pi)^{D/2} : H^2/(4 pi^{D/2}) at D = 4 =", sp.nsimplify((1/(4*sp.pi)**2)/(1/(4*sp.pi**2))))
