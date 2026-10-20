"""check_07_direct_D4_bracket.py -- direct D = 4 evaluation of the conformal-conformal 3-point bracket at x != x'.

Paper A = arXiv:1409.7753v2.  Independent of the identity tables, the Totals and Table IV: the bracket of (66)
(= T04 corrected output (3)),
    Br = C1a d0^2 d0'^2 A + C2a Lap^2 A + C3a Lap (d0^2 + d0'^2) A + Cb Lap d0 d0' B
         + C1c d0^2 d0'^2 C + C2c Lap^2 C + C3c Lap (d0^2 + d0'^2) C,
with -iM~^2_3pt = -4 kappa~^2 (aa')^(D/2-1) F(y) Br (T04-1), is evaluated pointwise at spacelike x != x' with the
closed-form D = 4 propagators (T02/T08: the series of (48)-(50) cancel pairwise at D = 4)
    F = 4N/y,   A = N (4/y - 2 ln y) + const + k ln(aa'),   B = C = F,     N = H^2/(16 pi^2),
and the D = 4 coefficients of (67) as corrected by T04-2 (from (60)):
    C1a = -12, C2a = -4, C3a = 8, Cb = 4, C1c = 9, C2c = 1, C3c = -3.
Each structure has two derivatives at each point (or Lap^2), so const and k ln(aa') drop out; contact terms vanish
at x != x'.  Derivatives act on the propagator only (d0 = d/d eta, d0' = d/d eta', Lap on x), in conformal
coordinates (eta, eta', r = |x - x'|), y = aa'H^2 (r^2 - (eta - eta')^2), a = -1/(H eta).

What is tested
  (1) Br at several exact rational spacelike points (exact rational arithmetic: every structure differentiates ln y).
  (2) the two pieces separately: the F part (all seven structures acting on F) and the -2N ln y part of A, to show
      that the zero is a cancellation and not trivial;
  (3) the same with the PRINTED C1c = 4, C3c = 3/2 of (67) (expected nonzero; T04-2).
  (4) symbolic simplification of Br as a rational function of (eta, eta', r) (exact identity check).
  (5) independent of T04's reduction (60)/(67): the scalar operators P_I = Pi^{mu nu}(d) Pi^{rho sigma}(d') T^I_{mu nu rho sigma}
      are contracted by explicit index sums from the tensor factors of (44)-(46) (as summed in (134)), at D = 4
      and D = 5, with Pi^{mu nu} = d^mu d^nu - eta^{mu nu} d^2 and d'_i = -d_i; the seven coefficients are read off
      and compared with C1a..C3c, and Br is re-evaluated at D = 4 with the contracted operators.
Expected (if the corrected Table IV is a pointwise null combination, see check_02/check_03): Br = 0 exactly at every
point and identically; the F part and the ln part are separately nonzero; the printed-(67) variant is nonzero.
Runtime: about 20 s.
"""
import sympy as sp

R = sp.Rational
r, H = sp.symbols('r H', positive=True)
N = sp.Symbol('N', positive=True)
# conformal time eta < 0: write eta = -s, eta' = -sp with s, sp > 0
s, sp_ = sp.symbols('s sp', positive=True)
a = 1/(H*s)            # a = -1/(H eta) with eta = -s
ap = 1/(H*sp_)
# derivatives: d/d eta = -d/ds
yy = a*ap*H**2*(r**2 - (s - sp_)**2)        # (eta - eta')^2 = (s - sp)^2


def d0(f):
    return -sp.diff(f, s)


def d0p(f):
    return -sp.diff(f, sp_)


def lap(f):
    return sp.diff(f, r, 2) + 2/r*sp.diff(f, r)


Ffun = 4*N/yy
Aln = -2*N*sp.log(yy)          # the non-F part of A (const and k ln(aa') drop out)


def structures(G):
    """the four kinds of structures acting on a function G of (s, sp, r)."""
    t1 = d0(d0(d0p(d0p(G))))                       # d0^2 d0'^2
    t2 = lap(lap(G))                               # Lap^2
    t3 = lap(d0(d0(G)) + d0p(d0p(G)))              # Lap (d0^2 + d0'^2)
    tb = lap(d0(d0p(G)))                           # Lap d0 d0'
    return t1, t2, t3, tb


SF = structures(Ffun)
SA = structures(Aln)


def bracket(C, part='all'):
    C1a, C2a, C3a, Cb, C1c, C2c, C3c = C
    Fpart = (C1a + C1c)*SF[0] + (C2a + C2c)*SF[1] + (C3a + C3c)*SF[2] + Cb*SF[3]   # A, B, C all contain F
    Lpart = C1a*SA[0] + C2a*SA[1] + C3a*SA[2]
    return {'all': Fpart + Lpart, 'F': Fpart, 'ln': Lpart}[part]


C_corr = (-12, -4, 8, 4, 9, 1, -3)
C_print = (-12, -4, 8, 4, 4, 1, R(3, 2))
pts = [{H: R(13, 10), s: R(5, 4), sp_: R(9, 2), r: R(109, 20)},
       {H: R(7, 10), s: R(1, 1), sp_: R(4, 1), r: R(16, 5)},
       {H: R(3, 2), s: R(3, 2), sp_: R(7, 2), r: R(21, 5)},
       {H: R(1, 1), s: R(2, 7), sp_: R(3, 11), r: R(1, 3)},
       {H: R(5, 3), s: R(9, 5), sp_: R(1, 8), r: R(17, 6)}]
print('== Direct D = 4 bracket of (66) at exact spacelike points (units N = H^2/16pi^2) ==')
for i, pt in enumerate(pts):
    pt = dict(pt)
    pt[N] = 1
    yv = yy.subs(pt)
    assert yv > 0
    va = sp.nsimplify(bracket(C_corr, 'all').subs(pt))
    vF = sp.nsimplify(bracket(C_corr, 'F').subs(pt))
    vL = sp.nsimplify(bracket(C_corr, 'ln').subs(pt))
    vp = sp.nsimplify(bracket(C_print, 'all').subs(pt))
    print(f'  point {i}: y = {yv} ;  Br(corrected C) = {sp.simplify(va)} ;  F part = {sp.N(vF, 12)} ;'
          f'  ln part = {sp.N(vL, 12)} ;  Br(printed (67)) = {sp.N(vp, 12)}')
print('== Symbolic: Br(corrected C) as a rational function of (eta, eta\', r) ==')
Br = sp.together(sp.expand(bracket(C_corr, 'all')))
print('  numerator after cancel:', sp.factor(sp.cancel(Br)))
BrF = sp.factor(sp.cancel(sp.together(bracket(C_corr, 'F'))))
print('  F part alone (factored):', BrF)


# ---------------------------------------------------------------------------------------------------------------
# (5) contraction of the tensor factors (44)-(46), independent of (60)/(67)
# ---------------------------------------------------------------------------------------------------------------
def contract(Dv):
    """P_A, P_B, P_C as polynomials in p0 (= d0), q0 (= d0'), k2 (= Lap) after q_i -> -p_i."""
    p = sp.symbols('p0:%d' % Dv)
    q = sp.symbols('q0:%d' % Dv)
    eta_ = sp.diag(*([-1] + [1]*(Dv - 1)))
    etab = sp.diag(*([0] + [1]*(Dv - 1)))
    d0 = [1] + [0]*(Dv - 1)
    pu = [-p[0]] + list(p[1:])                  # p^mu = eta^{mu nu} p_nu
    qu = [-q[0]] + list(q[1:])
    pp = sum(eta_[m, m]*p[m]**2 for m in range(Dv))
    qq = sum(eta_[m, m]*q[m]**2 for m in range(Dv))
    Pip = [[pu[m]*pu[n] - eta_[m, n]*pp for n in range(Dv)] for m in range(Dv)]   # eta^{mn} = eta_{mn} here
    Piq = [[qu[m]*qu[n] - eta_[m, n]*qq for n in range(Dv)] for m in range(Dv)]
    Dd = sp.Integer(Dv)

    def TA(m, n, r_, s_):
        return (etab[m, r_]*etab[s_, n] + etab[m, s_]*etab[r_, n]) - 2*etab[m, n]*etab[r_, s_]/(Dd - 3)

    def TB(m, n, r_, s_):
        return -(d0[m]*etab[n, r_]*d0[s_] + d0[m]*etab[n, s_]*d0[r_] + d0[n]*etab[m, r_]*d0[s_]
                 + d0[n]*etab[m, s_]*d0[r_])

    def TC(m, n, r_, s_):
        V1 = (Dd - 3)*d0[m]*d0[n] + etab[m, n]
        V2 = (Dd - 3)*d0[r_]*d0[s_] + etab[r_, s_]
        return 2*V1*V2/((Dd - 3)*(Dd - 2))

    out = {}
    for nm, T in (('A', TA), ('B', TB), ('C', TC)):
        tot = 0
        for m in range(Dv):
            for n in range(Dv):
                for r_ in range(Dv):
                    for s_ in range(Dv):
                        c = T(m, n, r_, s_)
                        if c != 0:
                            tot += Pip[m][n]*Piq[r_][s_]*c
        tot = sp.expand(tot.subs({q[i]: -p[i] for i in range(1, Dv)}))
        # rotational reduction: replace p_i^2-sums by k2; check by substituting a single nonzero p_1
        k2 = sp.Symbol('k2')
        red = sp.expand(tot.subs({p[i]: 0 for i in range(2, Dv)}).subs(p[1], sp.sqrt(k2)))
        out[nm] = red
    return out, p[0], q[0], sp.Symbol('k2')


print('== (5) contraction of the tensor factors (44)-(46), independent of (60)/(67) ==')
for Dv in (4, 5):
    P, p0, q0, k2 = contract(Dv)
    Dd = sp.Integer(Dv)
    C1a, C2a, C3a = -4*(Dd - 1)/(Dd - 3), -2*(Dd - 2)/(Dd - 3), 4*(Dd - 2)/(Dd - 3)
    Cb = 4
    C1c, C2c, C3c = 2*(Dd - 1)**2/((Dd - 3)*(Dd - 2)), 2/((Dd - 3)*(Dd - 2)), -2*(Dd - 1)/((Dd - 3)*(Dd - 2))
    expA = C1a*p0**2*q0**2 + C2a*k2**2 + C3a*k2*(p0**2 + q0**2)
    expB = Cb*k2*p0*q0
    expC = C1c*p0**2*q0**2 + C2c*k2**2 + C3c*k2*(p0**2 + q0**2)
    print(f'  D = {Dv}: P_A - (60)_A = {sp.simplify(P["A"] - expA)};  P_B - (60)_B = {sp.simplify(P["B"] - expB)};'
          f'  P_C - (60)_C = {sp.simplify(P["C"] - expC)}')
    print(f'          P_A = {sp.factor(P["A"])};  P_B = {P["B"]};  P_C = {sp.factor(P["C"])}')
# D = 4: apply the contracted operators to A, B, C and re-evaluate Br at two points
P4, p0, q0, k2 = contract(4)


def apply_poly(poly, G):
    """apply a polynomial in p0 (d0), q0 (d0'), k2 (Lap) to G(s, sp, r)."""
    poly = sp.Poly(sp.expand(poly), p0, q0, k2)
    tot = 0
    for (i, j, k), c in zip(poly.monoms(), poly.coeffs()):
        g = G
        for _ in range(i):
            g = d0(g)
        for _ in range(j):
            g = d0p(g)
        for _ in range(k):
            g = lap(g)
        tot += c*g
    return tot


Atot = Ffun + Aln
Br_contracted = apply_poly(P4['A'], Atot) + apply_poly(P4['B'], Ffun) + apply_poly(P4['C'], Ffun)
for i, pt in enumerate(pts[:2]):
    pt = dict(pt)
    pt[N] = 1
    print(f'  D = 4, point {i}: Br from the contracted tensor factors = {sp.simplify(sp.nsimplify(Br_contracted.subs(pt)))}')
