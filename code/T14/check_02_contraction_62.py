"""check_02_contraction_62.py -- T14 code checks of Paper B (62)-(63): contraction of (22) with T^A, T^B, T^C.

Purpose
    Supplementary checks of the analytic contraction (T14 chapter, Sec. "Contraction into nine terms").
    They do not replace the derivation (which is in general D).

Method
    For D = 4, 5, 6, 7, 8, 9 the tensor factors (42)-(44) are built as explicit component arrays
    (eta = diag(-1,1,...,1), etabar = eta + d^0 d^0).  Outer derivatives P, P' and inner derivatives Q, Q'
    are formal vectors (lower-index components); dA, dB, dC label the scalar propagator i Delta_{A,B,C}
    multiplying the inner derivatives of i Delta_cf.  Two routes:
      route 1: the four terms of the printed (22) (traces taken with eta);
      route 2: directly (13) with the vertex of (21): <i dS i dS'> = -V V' X, V = kappa[P_(mu Q_nu) - eta (P.Q)/2].
    Both are compared with the derived nine terms (62') plus the crossed spatial pair
    dA[(P.Q)(P'.Q') - (P.Q')(Q.P')], with the printed (62), with -(printed (62)) [= KW07's printed
    (I.47)-(I.49) pattern], and the D-dependence of the two non-trivial coefficients is reconstructed from the
    six values of D: (D-3) x coefficient must be the linear polynomial (D-1), resp. 2(D-2).
    Only the homogeneity of the INNER function i Delta_cf (Q'_i -> -Q_i) is used in the comparison.
    Homogeneity (d'_i = -d_i on functions of x-x' and of y) is verified on explicit functions:
    the flat i Delta_cf(Dx^2), and F = A(y) + k ln(aa') with y of (31).

Expected result
    For each D: route1 == route2 True; route1 == derived + crossed pair True; crossed pair vanishes under
    homogeneity True; route1 == printed (62) (after homogeneity) True; route1 == -(printed (62)) False.
    C_A, C_C reconstructed: (D-1)/(D-3), 2(D-2)/(D-3).  Homogeneity checks True.

Runtime
    about 4 s.
"""
import itertools
import sympy as sp

I, R = sp.I, sp.Rational
dA, dB, dC = sp.symbols('dA dB dC')
Dsym = sp.Symbol('D')
CAvals, CCvals = {}, {}

for Dv in (4, 5, 6, 7, 8, 9):
    d = sp.Integer(Dv); Rg = range(Dv)
    eta = sp.diag(*([-1] + [1]*(Dv - 1))); ei = eta.inv()
    u = [1 if m == 0 else 0 for m in Rg]                                   # d^0_mu
    eb = [[eta[m, n] + u[m]*u[n] for n in Rg] for m in Rg]                 # etabar_{mu nu}  (30)
    TA = lambda m, n, r, s: eb[m][r]*eb[s][n] + eb[m][s]*eb[r][n] - 2/(d - 3)*eb[m][n]*eb[r][s]       # (42)
    TB = lambda m, n, r, s: -(u[m]*eb[n][r]*u[s] + u[n]*eb[m][r]*u[s] + u[m]*eb[n][s]*u[r] + u[n]*eb[m][s]*u[r])  # (43)
    fT = lambda m, n: (d - 3)*u[m]*u[n] + eb[m][n]
    TC = lambda m, n, r, s: 2/((d - 3)*(d - 2))*fT(m, n)*fT(r, s)                                       # (44)
    X = lambda m, n, r, s: TA(m, n, r, s)*dA + TB(m, n, r, s)*dB + TC(m, n, r, s)*dC                   # (40)
    P = sp.symbols(f'P0:{Dv}'); Q = sp.symbols(f'Q0:{Dv}'); Pp = sp.symbols(f'Pp0:{Dv}'); Qp = sp.symbols(f'Qp0:{Dv}')
    up = lambda v: [sum(ei[m, n]*v[n] for n in Rg) for m in Rg]
    dot = lambda a_, b_: sum(ei[m, n]*a_[m]*b_[n] for m in Rg for n in Rg)
    sdot = lambda a_, b_: sum(a_[i]*b_[i] for i in range(1, Dv))
    Pu, Qu, Ppu, Qpu = up(P), up(Q), up(Pp), up(Qp)
    # nonzero components only (speed): T is nonzero only for index patterns built from etabar / u
    quad = [(a, b, r, s) for a, b, r, s in itertools.product(Rg, Rg, Rg, Rg) if X(a, b, r, s) != 0]
    # route 1: printed (22) / kappa^2
    t1 = R(1, 2)*dot(Pp, Qp)*sum(Pu[a]*Qu[b]*ei[r, s]*X(a, b, r, s) for a, b, r, s in quad)
    t2 = -sum(Pu[a]*Qu[b]*Ppu[r]*Qpu[s]*X(a, b, r, s) for a, b, r, s in quad)
    t3 = -R(1, 4)*dot(P, Q)*dot(Pp, Qp)*sum(ei[a, b]*ei[r, s]*X(a, b, r, s) for a, b, r, s in quad)
    t4 = R(1, 2)*dot(P, Q)*sum(ei[a, b]*Ppu[r]*Qpu[s]*X(a, b, r, s) for a, b, r, s in quad)
    r1 = sp.expand(t1 + t2 + t3 + t4)
    # route 2: (13) with the vertex of (21)
    V = lambda Pu_, Qu_, P_, Q_: (lambda m, n: R(1, 2)*(Pu_[m]*Qu_[n] + Pu_[n]*Qu_[m]) - R(1, 2)*ei[m, n]*dot(P_, Q_))
    Vx, Vxp = V(Pu, Qu, P, Q), V(Ppu, Qpu, Pp, Qp)
    r2 = sp.expand(I**2*sum(Vx(a, b)*Vxp(r, s)*X(a, b, r, s) for a, b, r, s in quad))
    # derived (62') and the crossed pair
    P0, Q0, Pp0, Qp0 = P[0], Q[0], Pp[0], Qp[0]
    CA, CC = (d - 1)/(d - 3), 2*(d - 2)/(d - 3)
    nine = (-sdot(P, Pp)*sdot(Q, Qp)*dA + CA*P0*Q0*Pp0*Qp0*dA - sdot(P, Q)*Pp0*Qp0*dA - P0*Q0*sdot(Pp, Qp)*dA
            + P0*Pp0*sdot(Q, Qp)*dB + sdot(P, Qp)*Pp0*Q0*dB + P0*sdot(Q, Pp)*Qp0*dB + sdot(P, Pp)*Q0*Qp0*dB
            - CC*P0*Q0*Pp0*Qp0*dC)
    cross = (sdot(P, Q)*sdot(Pp, Qp) - sdot(P, Qp)*sdot(Q, Pp))*dA
    hom = {Qp[i]: -Q[i] for i in range(1, Dv)}          # inner derivatives on iDcf(x-x') only: d'_i = -d_i
    print(f"D={Dv}: route (22) == route (13)+(21)                       :", sp.expand(r1 - r2) == 0)
    print(f"       route (22) == derived nine terms + crossed pair       :", sp.expand(r1 - nine - cross) == 0)
    print(f"       crossed pair vanishes under homogeneity               :", sp.expand(cross.subs(hom)) == 0)
    print(f"       == printed (62)      (after homogeneity)              :", sp.expand((r1 - nine).subs(hom)) == 0)
    print(f"       == -(printed (62))   (after homogeneity)              :", sp.expand((r1 + nine).subs(hom)) == 0)
    poly = sp.Poly(r1, *(list(P) + list(Q) + list(Pp) + list(Qp) + [dA, dB, dC]))
    mono = P0*Q0*Pp0*Qp0
    CAvals[Dv] = poly.coeff_monomial(mono*dA)
    CCvals[Dv] = -poly.coeff_monomial(mono*dC)

print("== D-dependence of the coefficients of d_0 d'_0[iDA d_0 d'_0 iDcf] and -d_0 d'_0[iDC ...] ==")
x = Dsym
pA = sp.interpolate([(Dv, (Dv - 3)*CAvals[Dv]) for Dv in CAvals], x)
pC = sp.interpolate([(Dv, (Dv - 3)*CCvals[Dv]) for Dv in CCvals], x)
print("  (D-3) * C_A interpolated from D=4..9 :", sp.expand(pA), "  == D-1      :", sp.expand(pA - (x - 1)) == 0)
print("  (D-3) * C_C interpolated from D=4..9 :", sp.expand(pC), "  == 2(D-2)   :", sp.expand(pC - 2*(x - 2)) == 0)
print("  (63) C_A = (D-1)/(D-3), C_C = 2(D-2)/(D-3) reproduced          :",
      sp.expand(pA - (x - 1)) == 0 and sp.expand(pC - 2*(x - 2)) == 0)

print("== homogeneity on explicit functions (D = 4 coordinates) ==")
H, k = sp.symbols('H k', positive=True)
t, tp = sp.symbols('t tp', negative=True)
xs = sp.symbols('x1:4', real=True); xps = sp.symbols('y1:4', real=True)
a = -1/(H*t); ap = -1/(H*tp)
Dx2 = sum((xs[i] - xps[i])**2 for i in range(3)) - (t - tp)**2
y = a*ap*H**2*Dx2
Af = sp.Function('A'); Gf = sp.Function('G')
for name, F in (("A(y) + k ln(aa')", Af(y) + k*sp.log(a*ap)), ("iDcf = G(Dx^2)", Gf(Dx2))):
    print(f"  {name:18s}: d'_i F + d_i F = 0 :",
          all(sp.simplify(sp.diff(F, xps[i]) + sp.diff(F, xs[i])) == 0 for i in range(3)),
          "   d_i d'_j F symmetric in i,j :",
          all(sp.simplify(sp.diff(F, xs[i], xps[j]) - sp.diff(F, xs[j], xps[i])) == 0
              for i in range(3) for j in range(3)))
