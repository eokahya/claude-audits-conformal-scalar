"""check_01_vertex_17.py -- Paper B (14) -> (17): the kinetic 4-point kernel and its coefficients.

Purpose
    Independent code check of the derivation of the kinetic 4-point kernel (17) of
    Paper B (arXiv:1704.05880v3) from its definition (13) and the kinetic vertex (14).

Checks
    (a) Input check of (14): (eta + kappa h)^{-1} and sqrt(-det(eta + kappa h)) to O(kappa^2)
        with explicit symbolic h components (D = 3 and D = 4), multiplied out.
    (b) Kernel by the Euler-Lagrange route (does NOT use the closed form of Lemma A):
        D = 3, a generic pair-symmetric coincident propagator X_{ab rs}(x) built from 21
        independent functions of (t, x1, x2); every h_{ab} h_{rs} in L_K4 is replaced by
        X_{ab rs}(x) before the variation; delta S/delta phi from sympy's euler_equations;
        -iM^2 f = i (delta S/delta phi)[phi = f]  [definition (13)].
        Compared with  c1 d^m[X1 d_m f] + c2 d^m[X2 d_m f] + c3 d_r[X3^{rs} d_s f] + c4 d^a[X4_a^s d_s f]
        for the derived (c1..c4) = (i/8, -i/4, -i/2, i) and the printed (i/8, -i/4, -i/4, i).
    (c) Same with the closed form of Lemma A (prior KW07 audit, ch02 eq. t3-lemmaA) applied to
        the symmetric coefficient K = pref14 kappa^2 <Q>: identical to (b).
    (d) Calibration of the derivative-on-delta sign with Paper B's own counterterm vertex
        (135)->(136): L = -1/2 c4 kappa^2 H^2 grad phi . grad phi gives i c4 kappa^2 H^2 lap delta.
        (Not a T13 target; also prints what the same rule gives for (131)->(133).)

Method
    SymPy, explicit components, eta = diag(-1, 1, ..., 1).

Expected result
    (a) True, True; (b) derived True, printed False; (c) True; (d) True (136); for (131) the rule
    gives i c2 kappa^2 H^2 d^2 delta = i c2 kappa^2 H^2 [a^2 Box + (D-2) H a d_0] delta.

Runtime
    about 3 s.
"""
import itertools
import sympy as sp
from sympy.calculus.euler import euler_equations
from printed_inputs import INPUTS

I = sp.I
kap = sp.Symbol('kappa', positive=True)

# ---------------------------------------------------------------------------- (a)
print("== (a) input check of (14): expansion of g~^{mu nu} sqrt(-g~) to O(kappa^2), g~ = eta + kappa h ==")
q = INPUTS['q14']
for Dn in (3, 4):
    eta = sp.diag(*([-1] + [1]*(Dn - 1)))
    hs = sp.Matrix(Dn, Dn, lambda i, j: sp.Symbol('h%d%d' % (min(i, j), max(i, j))))
    g = eta + kap*hs
    hup = eta*hs*eta                                   # h^{mu nu}
    htr = sum(eta[i, i]*hs[i, i] for i in range(Dn))   # h = eta^{mu nu} h_{mu nu}
    hh = sum(hup[i, j]*hs[i, j] for i in range(Dn) for j in range(Dn))
    ginv10 = eta - kap*hup + kap**2*hup*hs*eta         # (10): eta - kappa h^{mn} + kappa^2 h^m_r h^{rn}
    prod = sp.expand(g*ginv10)
    ok10 = all(sp.expand(sp.series(prod[i, j], kap, 0, 3).removeO() - (1 if i == j else 0)) == 0
               for i in range(Dn) for j in range(Dn))
    sq = sp.series(sp.sqrt(-g.det()), kap, 0, 3).removeO()
    ok11 = sp.expand(sq - (1 + kap*htr/2 + kap**2*htr**2/8 - kap**2*hh/4)) == 0
    # (14): g^{mn} sqrt(-g) at O(kappa^2)
    full = (ginv10*sq).applyfunc(lambda e: sp.expand(sp.series(sp.expand(e), kap, 0, 3).removeO()))
    pr14 = eta*(1 + kap*htr/2) - kap*hup + kap**2*(q['eta_h2']*eta*htr**2 + q['eta_hh']*eta*hh
                                                  + q['h_hmn']*htr*hup + q['hmr_hrn']*hup*hs*eta)
    ok14 = all(sp.expand(full[i, j] - pr14[i, j]) == 0 for i in range(Dn) for j in range(Dn))
    print(f"  D={Dn}: (10) inverse to O(kappa^2): {ok10};  (11) sqrt(-g) to O(kappa^2): {ok11};  "
          f"(14) coefficients (1/8, -1/4, -1/2, 1): {ok14}")

# ---------------------------------------------------------------------------- (b), (c)
print("== (b) kernel from (13)+(14) by the Euler-Lagrange route, D=3, generic pair-symmetric X(x) ==")
Dn = 3
X = sp.symbols('t x1 x2', real=True)
eta = sp.diag(-1, 1, 1)
ei = eta.inv()
pairs = [(i, j) for i in range(Dn) for j in range(i, Dn)]
Xf = {}
cnt = 0
for p1, p2 in itertools.combinations_with_replacement(range(len(pairs)), 2):
    fn = sp.Function('X%d' % cnt)(*X)
    cnt += 1
    Xf[(p1, p2)] = fn
    Xf[(p2, p1)] = fn
print(f"  independent components of X: {cnt}")


def Xc(a_, b_, r_, s_):
    p1 = pairs.index(tuple(sorted((a_, b_))))
    p2 = pairs.index(tuple(sorted((r_, s_))))
    return Xf[(p1, p2)]


hsym = sp.Matrix(Dn, Dn, lambda i, j: sp.Symbol('h%d%d' % (min(i, j), max(i, j))))
hup = ei*hsym*ei
htr = sum(ei[i, j]*hsym[i, j] for i in range(Dn) for j in range(Dn))
hh = sum(hup[i, j]*hsym[i, j] for i in range(Dn) for j in range(Dn))
Qmat = (q['eta_h2']*ei*htr**2 + q['eta_hh']*ei*hh + q['h_hmn']*htr*hup + q['hmr_hrn']*hup*hsym*ei)


def expect(expr):
    """replace every bilinear h_{ab} h_{rs} by X_{ab rs}(x)."""
    expr = sp.expand(expr)
    out = 0
    for term in sp.Add.make_args(expr):
        c, hs_ = sp.Integer(1), []
        for fac in sp.Mul.make_args(term):
            base, ex = fac.as_base_exp()
            if isinstance(base, sp.Symbol) and base.name.startswith('h'):
                hs_ += [base]*int(ex)
            else:
                c *= fac
        assert len(hs_) == 2, term
        (i1, j1), (i2, j2) = [(int(s.name[1]), int(s.name[2])) for s in hs_]
        out += c*Xc(i1, j1, i2, j2)
    return out


Qeff = Qmat.applyfunc(expect)                         # <Q^{mu nu}>(x)
phi = sp.Function('phi')(*X)
dphi = [sp.diff(phi, xx) for xx in X]
LK4 = INPUTS['pref14']*kap**2*sum(dphi[m]*dphi[n]*Qeff[m, n] for m in range(Dn) for n in range(Dn))
EL = euler_equations(LK4, [phi], X)[0].lhs           # dL/dphi - d_mu dL/d(d_mu phi) = delta S/delta phi
fT = sp.Function('f')(*X)
kern_EL = sp.expand(INPUTS['sign13']*I*EL.subs(phi, fT).doit())   # -iM^2 acting on f, (13)

# contractions with the paper's index placement
X1 = sum(ei[a_, b_]*ei[r_, s_]*Xc(a_, b_, r_, s_) for a_, b_, r_, s_ in itertools.product(range(Dn), repeat=4))
X2 = sum(ei[a_, r_]*ei[b_, s_]*Xc(a_, b_, r_, s_) for a_, b_, r_, s_ in itertools.product(range(Dn), repeat=4))
X3up = sp.Matrix(Dn, Dn, lambda r_, s_: sum(ei[a_, b_]*ei[r_, m]*ei[s_, n]*Xc(a_, b_, m, n)
                                            for a_, b_, m, n in itertools.product(range(Dn), repeat=4)))
# X4_a^s = i[_{a r} Delta^{r s}] = eta^{r l} eta^{s k} X_{a r l k}
X4mix = sp.Matrix(Dn, Dn, lambda a_, s_: sum(ei[r_, l]*ei[s_, kk]*Xc(a_, r_, l, kk)
                                             for r_, l, kk in itertools.product(range(Dn), repeat=3)))
d = lambda e, m: sp.diff(e, X[m])
S1 = sum(ei[m, m]*d(X1*d(fT, m), m) for m in range(Dn))                 # d^m[X1 d_m f]
S2 = sum(ei[m, m]*d(X2*d(fT, m), m) for m in range(Dn))
S3 = sum(d(X3up[r_, s_]*d(fT, s_), r_) for r_ in range(Dn) for s_ in range(Dn))     # d_r[X3^{rs} d_s f]
S4 = sum(ei[a_, a_]*d(X4mix[a_, s_]*d(fT, s_), a_) for a_ in range(Dn) for s_ in range(Dn))   # d^a[X4_a^s d_s f]


def form17(cs):
    return sp.expand(kap**2*(cs[0]*S1 + cs[1]*S2 + cs[2]*S3 + cs[3]*S4))


derived = (I/8, -I/4, -I/2, I)
printed = (I/8, -I/4, -I/4, I)
print("  EL kernel == (17) with derived coefficients (i/8, -i/4, -i/2, i):", sp.simplify(kern_EL - form17(derived)) == 0)
print("  EL kernel == (17) with printed coefficients (i/8, -i/4, -i/4, i):", sp.simplify(kern_EL - form17(printed)) == 0)
print("  symmetry of X4_a^s (needs pair symmetry of X):",
      all(sp.simplify(X4mix[a_, s_]*ei[s_, s_] - X4mix[s_, a_]*ei[a_, a_]) == 0 for a_ in range(Dn) for s_ in range(Dn)))

print("== (c) same kernel from the closed form of Lemma A: -d_mu[(K+K^T)^{mu nu} d_nu delta], K = pref14 kappa^2 <Q> ==")
Kmat = INPUTS['pref14']*kap**2*Qeff
kern_LA = sp.expand(INPUTS['sign13']*I*(-sum(d((Kmat[m, n] + Kmat[n, m])*d(fT, n), m)
                                             for m in range(Dn) for n in range(Dn))))
print("  Lemma A kernel == EL kernel:", sp.simplify(kern_LA - kern_EL) == 0)

print("== (d) calibration with Paper B's own counterterm vertices (same rule, not T13 targets) ==")
c4, c2, Hs = sp.symbols('c4 c2 H', positive=True)
L4 = -sp.Rational(1, 2)*c4*kap**2*Hs**2*sum(dphi[j]**2 for j in (1, 2))
ver4 = sp.expand(I*euler_equations(L4, [phi], X)[0].lhs.subs(phi, fT).doit())
print("  (135) -> i dS/dphi dphi' acting on f == i c4 kappa^2 H^2 lap f  [(136)]:",
      sp.simplify(ver4 - I*c4*kap**2*Hs**2*(d(d(fT, 1), 1) + d(d(fT, 2), 2))) == 0)
L2 = -sp.Rational(1, 2)*c2*kap**2*Hs**2*sum(ei[m, m]*dphi[m]**2 for m in range(Dn))
ver2 = sp.expand(I*euler_equations(L2, [phi], X)[0].lhs.subs(phi, fT).doit())
flat = -d(d(fT, 0), 0) + d(d(fT, 1), 1) + d(d(fT, 2), 2)
print("  (131) c2 term -> i c2 kappa^2 H^2 d^mu d_mu f:", sp.simplify(ver2 - I*c2*kap**2*Hs**2*flat) == 0,
      " [= i c2 kappa^2 H^2 (a^2 Box + (D-2) H a d_0) f by (55); (133) prints only a^2 Box]")
