"""check_01_vertex_22.py -- T14 code checks of Paper B (22) [and Paper A (30)] from (13) and (21).

Purpose
    Supplementary checks of the analytic derivation of the kinetic-kinetic 3-point expression
    (T14 chapter, Sec. "Derivation of (22)").  They do not replace the derivation.

What is checked
    (a) Euler-Lagrange variation of the kinetic cubic vertex (21), with explicit components in D = 3
        (symbolic fields phi(t,x,y), h_{mu nu}(t,x,y), h symmetric):
            dS_K3c/dphi = -kappa d_mu( d_nu phi h^{mu nu} ),   dS_K3d/dphi = +(kappa/2) d_mu( d^mu phi h ).
    (b) Plane waves phi = exp(i q.x), h^{mu nu} = eps^{mu nu} exp(i l.x): the vertex is
            -[kappa P_mu Q_nu eps^{mu nu} - (kappa/2)(P.Q) eps]   with  P = i(q+l) (outer: total momentum),
        Q = i q (inner: scalar line only)  --  the derivative rule used in (22).
    (c) Index algebra, D = 3, generic graviton tensor X_{ab rs}(x;x') symmetric within each pair
        (36 independent symbols, no pair exchange): <i dS/dphi(x) i dS/dphi(x')> built from the vertex of (b)
        equals the printed (22) (four terms) and equals KW07 (I.46) with (aa')^{D-2} -> 1, term by term
        [(22)_1,2,3,4 = (I.46)_3,1,4,2]; the four (I,J) products of A (30) / B (22) line 1 are identified.
    (d) Normalization of the definition (13): zero-dimensional Gaussian model with the mixing vertex
        g Phi phi h: d^2(i Gamma_1)/dPhi^2 = <i dS/dphi i dS/dphi>_0 at O(g^2).
    (e) Outer-leg rule with test functions (1D toy, exact integrals): for
        i Gamma = (1/2) int int W(z,z') Phi'(z) Phi'(z'), the Gateaux second derivative equals
        int int f1(x) [d_x d_x' W] f2(x'), i.e. (-d)(-d') = +d d' on everything; the rule with one
        opposite sign gives the negative.

Expected result
    all checks print True; (e) prints equal values for the Gateaux derivative and the rule.

Runtime
    about 30 s.
"""
import itertools
import sympy as sp

I, R = sp.I, sp.Rational
kappa = sp.Symbol('kappa', positive=True)

print("== (a) Euler-Lagrange variation of (21), explicit components, D = 3 ==")
Dv = 3
X3 = sp.symbols('t x y', real=True)
eta = sp.diag(-1, 1, 1)
phi = sp.Function('phi')(*X3)
hl = {}
for m in range(Dv):
    for n in range(m, Dv):
        hl[(m, n)] = hl[(n, m)] = sp.Function(f'h{m}{n}')(*X3)
hu = {(m, n): eta[m, m]*eta[n, n]*hl[(m, n)] for m in range(Dv) for n in range(Dv)}   # h^{mu nu}
htr = sum(eta[m, m]*hl[(m, m)] for m in range(Dv))                                     # h = h^mu_mu
dphi = [sp.diff(phi, X3[m]) for m in range(Dv)]
LK3c = R(1, 2)*kappa*sum(dphi[m]*dphi[n]*hu[(m, n)] for m in range(Dv) for n in range(Dv))
LK3d = -R(1, 4)*kappa*sum(eta[m, m]*dphi[m]**2 for m in range(Dv))*htr
# check (21) itself: -1/2 kappa d phi d phi (-h^{mu nu} + 1/2 eta^{mu nu} h) = LK3c + LK3d
L21 = -R(1, 2)*kappa*sum(dphi[m]*dphi[n]*(-hu[(m, n)] + R(1, 2)*(eta[m, n])*htr)
                         for m in range(Dv) for n in range(Dv))
print("  (21) == L_K3c + L_K3d with L_K3c = +kappa/2 dphi dphi h^{mn}, L_K3d = -kappa/4 (dphi)^2 h :",
      sp.simplify(L21 - LK3c - LK3d) == 0)


def EL(L):
    """variational derivative dS/dphi for L(phi, d phi) (no explicit phi dependence)."""
    return -sum(sp.diff(sp.diff(L, sp.diff(phi, X3[m])), X3[m]) for m in range(Dv))


claim_c = -kappa*sum(sp.diff(dphi[n]*hu[(m, n)], X3[m]) for m in range(Dv) for n in range(Dv))
claim_d = R(1, 2)*kappa*sum(sp.diff(eta[m, m]*dphi[m]*htr, X3[m]) for m in range(Dv))
print("  dS_K3c/dphi == -kappa d_mu(d_nu phi h^{mu nu}) :", sp.simplify(EL(LK3c) - claim_c) == 0)
print("  dS_K3d/dphi == +(kappa/2) d_mu(d^mu phi h)      :", sp.simplify(EL(LK3d) - claim_d) == 0)

print("== (b) plane waves: outer derivative = total momentum, inner = scalar momentum ==")
q = sp.symbols('q0:3', real=True); l = sp.symbols('l0:3', real=True)
epsl = {}
for m in range(Dv):
    for n in range(m, Dv):
        epsl[(m, n)] = epsl[(n, m)] = sp.Symbol(f'e{m}{n}')
qx = sum(q[m]*X3[m] for m in range(Dv)); lx = sum(l[m]*X3[m] for m in range(Dv))     # q.x = q_mu x^mu
subsd = {phi: sp.exp(I*qx)}
for (m, n), f in hl.items():
    subsd[f] = epsl[(m, n)]*sp.exp(I*lx)
vert = sp.simplify(((EL(LK3c) + EL(LK3d)).subs(subsd).doit())/sp.exp(I*(qx + lx)))
P = [I*(q[m] + l[m]) for m in range(Dv)]; Qv = [I*q[m] for m in range(Dv)]
epsu = {(m, n): eta[m, m]*eta[n, n]*epsl[(m, n)] for m in range(Dv) for n in range(Dv)}
etr = sum(eta[m, m]*epsl[(m, m)] for m in range(Dv))
PQ = sum(eta[m, m]*P[m]*Qv[m] for m in range(Dv))
pred = -(kappa*sum(P[m]*Qv[n]*epsu[(m, n)] for m in range(Dv) for n in range(Dv)) - kappa/2*PQ*etr)
print("  dS_K3/dphi on plane waves == -[kappa P_mu Q_nu eps^{mu nu} - kappa/2 (P.Q) eps] :",
      sp.simplify(sp.expand(vert - pred)) == 0)

print("== (c) index algebra (13)+(21) -> (22), D = 3, generic within-pair-symmetric X ==")
ei = eta.inv()
pairs = [(i, j) for i in range(Dv) for j in range(i, Dv)]
Xs = {(A, B): sp.Symbol(f'X{A}_{B}') for A in range(len(pairs)) for B in range(len(pairs))}


def X(a, b, r, s):  # lower-index graviton tensor X_{ab rs}(x;x')
    return Xs[(pairs.index(tuple(sorted((a, b)))), pairs.index(tuple(sorted((r, s)))))]


Pl = sp.symbols('P0:3'); Ql = sp.symbols('Q0:3'); Ppl = sp.symbols('Pp0:3'); Qpl = sp.symbols('Qp0:3')
up = lambda v: [sum(ei[m, n]*v[n] for n in range(Dv)) for m in range(Dv)]
dot = lambda u, v: sum(ei[m, n]*u[m]*v[n] for m in range(Dv) for n in range(Dv))
Pu, Qu, Ppu, Qpu = up(Pl), up(Ql), up(Ppl), up(Qpl)
Rg4 = list(itertools.product(range(Dv), repeat=4))


def Vup(Pu_, Qu_, Pl_, Ql_, cc, cd):     # V^{mu nu} = 2cc P^(mu Q^nu) + 2cd eta^{mu nu}(P.Q)
    return lambda m, n: cc*(Pu_[m]*Qu_[n] + Pu_[n]*Qu_[m]) + 2*cd*ei[m, n]*dot(Pl_, Ql_)


cc, cd = kappa/2, -kappa/4
Vx = Vup(Pu, Qu, Pl, Ql, cc, cd); Vxp = Vup(Ppu, Qpu, Ppl, Qpl, cc, cd)
# <i dS i dS'> = i^2 (-V)(-V') X  (outer P, P' outermost; inner Q, Q' on iDcf)
route13 = sp.expand(I**2*sum(Vx(a, b)*Vxp(r, s)*X(a, b, r, s) for a, b, r, s in Rg4))
# printed (22), in its printed order
p1 = R(1, 2)*dot(Ppl, Qpl)*sum(Pu[a]*Qu[b]*ei[r, s]*X(a, b, r, s) for a, b, r, s in Rg4)
p2 = -sum(Pu[a]*Qu[b]*Ppu[r]*Qpu[s]*X(a, b, r, s) for a, b, r, s in Rg4)
p3 = -R(1, 4)*dot(Pl, Ql)*dot(Ppl, Qpl)*sum(ei[a, b]*ei[r, s]*X(a, b, r, s) for a, b, r, s in Rg4)
p4 = R(1, 2)*dot(Pl, Ql)*sum(ei[a, b]*Ppu[r]*Qpu[s]*X(a, b, r, s) for a, b, r, s in Rg4)
printed22 = sp.expand(kappa**2*(p1 + p2 + p3 + p4))
print("  <i dS/dphi(x) i dS/dphi(x')> == printed (22)                         :",
      sp.expand(route13 - printed22) == 0)
# the four products of A (30) / (22) line 1, one by one
Vc = Vup(Pu, Qu, Pl, Ql, cc, 0); Vd = Vup(Pu, Qu, Pl, Ql, 0, cd)
Vcp = Vup(Ppu, Qpu, Ppl, Qpl, cc, 0); Vdp = Vup(Ppu, Qpu, Ppl, Qpl, 0, cd)
prod = lambda V1, V2: sp.expand(I**2*sum(V1(a, b)*V2(r, s)*X(a, b, r, s) for a, b, r, s in Rg4))
print("  (c,c) product == (22) term 2 ; (c,d) == term 1 ; (d,c) == term 4 ; (d,d) == term 3 :",
      sp.expand(prod(Vc, Vcp) - kappa**2*p2) == 0, sp.expand(prod(Vc, Vdp) - kappa**2*p1) == 0,
      sp.expand(prod(Vd, Vcp) - kappa**2*p4) == 0, sp.expand(prod(Vd, Vdp) - kappa**2*p3) == 0)
# KW07 (I.46) (prior-verified) with W = (aa')^{D-2} inside the outer derivatives: here W is a symbol
W = sp.Symbol('W')
k1 = -sum(Pu[a]*Ppu[r]*W*X(a, b, r, s)*Qu[b]*Qpu[s] for a, b, r, s in Rg4)
k2 = R(1, 2)*dot(Pl, Ql)*sum(Ppu[r]*W*ei[a, b]*X(a, b, r, s)*Qpu[s] for a, b, r, s in Rg4)
k3 = R(1, 2)*dot(Ppl, Qpl)*sum(Pu[a]*W*X(a, b, r, s)*ei[r, s]*Qu[b] for a, b, r, s in Rg4)
k4 = -R(1, 4)*dot(Pl, Ql)*dot(Ppl, Qpl)*sum(W*ei[a, b]*ei[r, s]*X(a, b, r, s) for a, b, r, s in Rg4)
KW = sp.expand(kappa**2*(k1 + k2 + k3 + k4))
print("  KW07 (I.46) with W -> 1 == printed (22)                                :",
      sp.expand(KW.subs(W, 1) - printed22) == 0)
print("  term map (22)_1,2,3,4 == (I.46)_3,1,4,2 (W -> 1)                         :",
      all(sp.expand(x.subs(W, 1) - y) == 0 for x, y in ((k3, p1), (k1, p2), (k4, p3), (k2, p4))))

print("== (d) normalization of (13): zero-dimensional Gaussian model ==")
g, Phi, a_, b_ = sp.symbols('g Phi a_ b_', positive=True)
# i S_quad = -(1/2) v^T M v,  v = (phi, h),  S_quad = -phi^2/(2a) - h^2/(2b) + g Phi phi h
M = I*sp.Matrix([[1/a_, -g*Phi], [-g*Phi, 1/b_]])
iGamma1 = -R(1, 2)*sp.log(M.det()/(I**2/(a_*b_)))       # constant (Phi-independent) part removed
lhs = sp.diff(sp.series(iGamma1, g, 0, 3).removeO(), Phi, 2).subs(Phi, 0)
prop_phi, prop_h = 1/(I/a_), 1/(I/b_)                    # <phi phi>_0, <h h>_0 from M at Phi = 0
rhs = (I*g)**2*prop_phi*prop_h                           # < i dS/dphi i dS/dphi >,  dS/dphi -> g phi h
print("  d^2(i Gamma_1)/dPhi^2 =", sp.simplify(lhs), "   <i dS/dphi i dS/dphi>_0 =", sp.simplify(rhs),
      "   equal:", sp.simplify(lhs - rhs) == 0)

print("== (e) outer-leg rule with test functions (1D toy, exact integrals) ==")
z, zp = sp.symbols('z zp', real=True)
Wk = sp.exp(-z**2 - zp**2)*(1 + z*zp + z**2 + zp**2)          # symmetric kernel
f1 = sp.exp(-z**2); f2 = z*sp.exp(-(z - R(1, 2))**2)
g1, g2 = sp.diff(f1, z), sp.diff(f2, z)
gat = R(1, 2)*sp.integrate(sp.integrate(Wk*(g1*g2.subs(z, zp) + g2*g1.subs(z, zp)), (z, -sp.oo, sp.oo)),
                           (zp, -sp.oo, sp.oo))
K = sp.diff(Wk, z, zp)                                         # (-d_x)(-d_x') on everything
rule = sp.integrate(sp.integrate(f1*K*f2.subs(z, zp), (z, -sp.oo, sp.oo)), (zp, -sp.oo, sp.oo))
print("  Gateaux d^2(i Gamma)/de1 de2 =", sp.N(gat, 15))
print("  rule int f1 [d d' W] f2      =", sp.N(rule, 15), "  equal:", sp.simplify(gat - rule) == 0)
print("  one outer leg with + sign    =", sp.N(-rule, 15), "  equal:", sp.simplify(gat + rule) == 0)
