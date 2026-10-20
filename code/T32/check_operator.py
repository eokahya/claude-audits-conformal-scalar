"""check_operator.py -- T32: the left-hand operator of C (27), derived from C (26).

Purpose
    Check symbolically which differential operator acts on u~1 when the conformal-time equation
    C (26), (-d_eta^2 - k^2) u~1 = source, is rewritten in physical time t = -ln(-H eta)/H, and
    compare it with the printed C (27) operator d_t^2 + 3 H d_t + k^2/a^2.

Equations checked
    C (2), (26), (27), (23), (57); the general-D frame map phi~ = a^((D-2)/2) phi of C (7) with Omega = a;
    the MMC tree mode used in KW07/KW08 and in C (59).

Method (sympy, exact)
    1. Chain rule for G(eta) = F(t(eta)): express -d_eta^2 G - k^2 G through F', F''.
    2. General D: with u = a^{-(D-2)/2} u~, show
          [d_t^2 + (D-1) H d_t + xi_D R + k^2/a^2] u = a^{-(D-2)/2} [d_t^2 + H d_t + k^2/a^2] u~,
       xi_D = (D-2)/(4(D-1)), R = D(D-1)H^2  (conformally coupled scalar on de Sitter).
    3. Apply both candidate operators to the tree mode u~0 = exp(-i k eta)/sqrt(2k) of C (23):
       the operator of the first-order equation must annihilate the zeroth-order solution.
    4. Apply the printed operator to the MMC tree mode u = H (1 + i k eta) exp(-i k eta)/sqrt(2k^3).
    5. Physical cross-check with an exactly solvable source: a constant mass shift m^2 of the CC scalar
       (rescaled-frame source -m^2 u~0, i.e. (-d_eta^2 - k^2) u~ = a^2 m^2 u~).  The exact late-time
       exponent of u = u~/a at k = 0 is lambda = [-3 + sqrt(1 - 4 m^2/H^2)]/2, so u~ ~ a^(lambda+1)
       and d(lambda)/d(m^2) = -1/H^2.  First-order perturbation theory with the operator
       d_t^2 + c H d_t gives u~1 = -(m^2/(c H^2)) ln a: only c = 1 reproduces the exact result.

Expected result
    -d_eta^2 - k^2 = -a^2 [d_t^2 + H d_t + k^2/a^2] for every D (not 3H);  the map of step 2 holds
    identically in D;  the derived operator annihilates u~0, the printed one gives -2 i k H u~0/a;
    the printed operator annihilates the MMC tree mode (it is KW08's (II.29) MMC operator);
    mass-shift test: exact coefficient of m^2 ln a in u~/u~0 is -1/H^2; c = 1 gives -1/H^2, c = 3 gives -1/(3H^2).
    Runtime ~2 s.
"""
import sympy as sp

t, Hs, k, D = sp.symbols('t H k D', positive=True)
eta = sp.Symbol('eta', negative=True)
F = sp.Function('F')

# 1. chain rule: eta(t) = -exp(-H t)/H, a = exp(H t)
a_t = sp.exp(Hs*t)
t_of_eta = -sp.log(-Hs*eta)/Hs
G = F(t_of_eta)
lhs26 = -sp.diff(G, eta, 2) - k**2*G
lhs26_t = sp.simplify(lhs26.subs(eta, -sp.exp(-Hs*t)/Hs))
Ft = F(t)
cand = {c: -a_t**2*(sp.diff(Ft, t, 2) + c*Hs*sp.diff(Ft, t) + k**2/a_t**2*Ft) for c in (1, 3)}
print('1. (-d_eta^2 - k^2) F(t(eta)) rewritten in t:')
print('   ', sp.simplify(lhs26_t))
for c, expr in cand.items():
    print(f'    difference to -a^2 [d_t^2 + {c} H d_t + k^2/a^2] F :', sp.simplify(lhs26_t - expr))

# 2. general D frame map
p = (D - 2)/2
xiR = (D - 2)/(4*(D - 1))*D*(D - 1)*Hs**2
u = a_t**(-p)*Ft
lhs_phys = sp.diff(u, t, 2) + (D - 1)*Hs*sp.diff(u, t) + (xiR + k**2/a_t**2)*u
rhs_resc = a_t**(-p)*(sp.diff(Ft, t, 2) + Hs*sp.diff(Ft, t) + k**2/a_t**2*Ft)
print('2. general D: [d_t^2+(D-1)H d_t+xi R+k^2/a^2](a^{-(D-2)/2} F) - a^{-(D-2)/2}[d_t^2+H d_t+k^2/a^2]F =',
      sp.simplify(sp.expand(lhs_phys - rhs_resc)))
print('   D = 4: xi R =', sp.simplify(xiR.subs(D, 4)), ' (physical-frame CC operator d_t^2 + 3H d_t + 2H^2 + k^2/a^2)')

# 3. tree mode u~0 = exp(-i k eta)/sqrt(2k), as a function of t
u0 = sp.exp(-sp.I*k*(-sp.exp(-Hs*t)/Hs))/sp.sqrt(2*k)
for c in (1, 3):
    res = sp.simplify((sp.diff(u0, t, 2) + c*Hs*sp.diff(u0, t) + k**2/a_t**2*u0)/u0)
    print(f'3. [d_t^2 + {c} H d_t + k^2/a^2] u~0 / u~0 =', res)

# 4. MMC tree mode
etat = -sp.exp(-Hs*t)/Hs
umm = Hs/sp.sqrt(2*k**3)*(1 + sp.I*k*etat)*sp.exp(-sp.I*k*etat)
res = sp.simplify(sp.diff(umm, t, 2) + 3*Hs*sp.diff(umm, t) + k**2/a_t**2*umm)
print('4. [d_t^2 + 3 H d_t + k^2/a^2] u_MMC =', res, ';  u_MMC(eta -> 0) =',
      sp.limit(umm.subs(t, sp.Symbol('T')), sp.Symbol('T'), sp.oo))

# 5. exactly solvable test: constant mass shift m^2 of the CC scalar
m2 = sp.Symbol('m2', positive=True)
lam = (-3 + sp.sqrt(1 - 4*m2/Hs**2))/2               # physical-frame exponent, u ~ a^lam (k = 0)
mu = lam + 1                                         # rescaled frame, u~ = a u ~ a^mu
exact_coeff = sp.series(mu, m2, 0, 2).removeO().coeff(m2, 1)
print('5. mass shift m^2: exact u~ ~ a^mu, d mu/d m^2 at m^2 = 0 =', sp.simplify(exact_coeff))
Lsym = sp.Symbol('L')                                # L = ln a, d_t = H d_L
for c in (1, 3):
    # first order: H^2 (d_L^2 + c d_L) u~1 = -m^2 (u~0 -> 1 at late times)  ->  u~1 = beta L
    beta = sp.Symbol('beta')
    sol = sp.solve(sp.Eq(Hs**2*(sp.diff(beta*Lsym, Lsym, 2) + c*sp.diff(beta*Lsym, Lsym)), -m2), beta)[0]
    print(f'   operator d_t^2 + {c} H d_t: u~1 = ({sp.simplify(sol)}) ln a ;  coefficient of m^2 ln a:',
          sp.simplify(sol/m2), ' matches exact:', sp.simplify(sol/m2 - exact_coeff) == 0)
