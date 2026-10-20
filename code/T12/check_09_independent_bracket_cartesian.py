"""check_09_independent_bracket_cartesian.py -- independent direct check that <R1(x) R1(x')> vanishes at D = 4, x != x'.

Sequential pass of T12 (Paper A = arXiv:1409.7753v2).  The conformal-conformal 3-point kernel is (T04 output (2))
    -i M~^2_3pt = -4 kappa~^2 iDelta_cf(x;x') Pi_{mu nu}(d) Pi_{rho sigma}(d') i[^{mu nu} Delta^{rho sigma}](x;x'),
so its pointwise value at x != x' vanishes iff  Br = sum_I P_I(d, d') iDelta_I = 0.  This script is independent of
check_07, of T04's reduction (60)/(67), of every identity table, Total and Table IV:
  * the scalar operators P_I are contracted here with sympy from the tensor factors of (44)-(46) written with UPPER
    indices (etabar^{mu nu} = diag(0,1,1,1), delta^mu_0 -> u^mu = (1,0,0,0)), with Pi_{mu nu}(d) = d_mu d_nu - eta_{mu nu} d^2
    and d'_i = -d_i (spatial homogeneity);
  * derivatives are taken in CARTESIAN coordinates x = (eta, X1, X2, X3), x' = (eta', 0, 0, 0) (no radial Laplacian);
  * propagators at D = 4 (the series of (48)-(50) cancel pairwise; T02, T08):
        A = N (4/y - 2 ln y) + const + k ln(aa'),   B = C = F = 4N/y,   N = H^2/(16 pi^2) -> 1, H -> 1,
    y = aa'H^2 (|X|^2 - (eta - eta')^2), a = -1/(H eta).  const and k ln(aa') are annihilated (two d at each point).
Tested: (a) the contracted P_I at D = 4 and D = 5 against T04's coefficients (C1a, C2a, C3a, Cb, C1c, C2c, C3c);
(b) Br at three exact spacelike points: F part, ln part and their sum; (c) controls: C -> A in the C sector, and the
printed C1c = 2(D-2)^2/((D-3)(D-2)), C3c = (D-1)/((D-3)(D-2)) of (67) in place of the contracted P_C.
Expected: (a) agreement; (b) sum = 0 exactly with both parts nonzero; (c) nonzero.
Runtime: a few seconds.
"""
import itertools
import sympy as sp

R = sp.Rational
p = sp.symbols('p0:4')       # d_mu at x (lower index)
q = sp.symbols('q0:4')       # d'_mu at x'


def contract(Dv):
    """P_A, P_B, P_C as polynomials in p_mu, q_mu (before q_i -> -p_i), in Dv dimensions (indices 0..3 used for the
    explicit components; for Dv = 5 an extra spatial direction is included)."""
    n = Dv
    pp_ = sp.symbols(f'pp0:{n}')
    qq_ = sp.symbols(f'qq0:{n}')
    eta = sp.diag(*([-1] + [1]*(n - 1)))
    etab = sp.diag(*([0] + [1]*(n - 1)))
    u = [1] + [0]*(n - 1)
    Dd = sp.Integer(Dv)
    pu2 = sum(eta[m, m]*pp_[m]**2 for m in range(n))
    qu2 = sum(eta[m, m]*qq_[m]**2 for m in range(n))
    Pix = [[pp_[m]*pp_[k] - eta[m, k]*pu2 for k in range(n)] for m in range(n)]
    Pixp = [[qq_[m]*qq_[k] - eta[m, k]*qu2 for k in range(n)] for m in range(n)]

    def TA(m, k, r, s):
        return etab[m, r]*etab[s, k] + etab[m, s]*etab[r, k] - 2*etab[m, k]*etab[r, s]/(Dd - 3)

    def TB(m, k, r, s):
        return -(u[m]*etab[k, r]*u[s] + u[m]*etab[k, s]*u[r] + u[k]*etab[m, r]*u[s] + u[k]*etab[m, s]*u[r])

    def TC(m, k, r, s):
        return 2*((Dd - 3)*u[m]*u[k] + etab[m, k])*((Dd - 3)*u[r]*u[s] + etab[r, s])/((Dd - 3)*(Dd - 2))

    out = {}
    for nm, T in (('A', TA), ('B', TB), ('C', TC)):
        tot = 0
        for m, k, r, s in itertools.product(range(n), repeat=4):
            c = T(m, k, r, s)
            if c != 0:
                tot += Pix[m][k]*Pixp[r][s]*c
        tot = sp.expand(tot.subs({qq_[i]: -pp_[i] for i in range(1, n)}))
        # isotropy: keep one spatial component, Lap -> k2
        k2 = sp.Symbol('k2')
        out[nm] = sp.expand(tot.subs({pp_[i]: 0 for i in range(2, n)}).subs(pp_[1], sp.sqrt(k2)))
    return out, pp_[0], qq_[0], sp.Symbol('k2')


def t04_coeffs(Dv):
    Dd = sp.Integer(Dv)
    return dict(C1a=-4*(Dd - 1)/(Dd - 3), C2a=-2*(Dd - 2)/(Dd - 3), C3a=4*(Dd - 2)/(Dd - 3), Cb=sp.Integer(4),
                C1c=2*(Dd - 1)**2/((Dd - 3)*(Dd - 2)), C2c=2/((Dd - 3)*(Dd - 2)), C3c=-2*(Dd - 1)/((Dd - 3)*(Dd - 2)))


print('== (a) P_I contracted from the tensor factors (44)-(46), compared with T04 (60) and corrected (67) ==')
for Dv in (4, 5):
    P, p0, q0, k2 = contract(Dv)
    C = t04_coeffs(Dv)
    eA = C['C1a']*p0**2*q0**2 + C['C2a']*k2**2 + C['C3a']*k2*(p0**2 + q0**2)
    eB = C['Cb']*k2*p0*q0
    eC = C['C1c']*p0**2*q0**2 + C['C2c']*k2**2 + C['C3c']*k2*(p0**2 + q0**2)
    print(f'   D = {Dv}: P_A - T04 = {sp.simplify(P["A"] - eA)},  P_B - T04 = {sp.simplify(P["B"] - eB)},'
          f'  P_C - T04 = {sp.simplify(P["C"] - eC)}')

# ---------------------------------------------------------------------------------------------------------------
# (b) Br at D = 4 in Cartesian coordinates
# ---------------------------------------------------------------------------------------------------------------
e, ep = sp.symbols('eta etap', negative=True)
X = sp.symbols('X1:4', real=True)
a, ap = -1/e, -1/ep                                    # H = 1
yy = a*ap*(X[0]**2 + X[1]**2 + X[2]**2 - (e - ep)**2)
Fy = 4/yy
Aln = -2*sp.log(yy)
P4, p0, q0, k2 = contract(4)


def apply(poly, G):
    """apply a polynomial in p0 (d/d eta), q0 (d/d eta'), k2 (Lap = sum_i d_i^2 in Cartesian X) to G."""
    poly = sp.Poly(sp.expand(poly), p0, q0, k2)
    tot = 0
    for (i, j, k), c in zip(poly.monoms(), poly.coeffs()):
        g = G
        if i:
            g = sp.diff(g, e, i)
        if j:
            g = sp.diff(g, ep, j)
        for _ in range(k):
            g = sum(sp.diff(g, Xi, 2) for Xi in X)
        tot += c*g
    return tot


C4 = t04_coeffs(4)
Dd = sp.Integer(4)
C1c_pr, C3c_pr = 2*(Dd - 2)**2/((Dd - 3)*(Dd - 2)), (Dd - 1)/((Dd - 3)*(Dd - 2))
PC_printed = C1c_pr*p0**2*q0**2 + C4['C2c']*k2**2 + C3c_pr*k2*(p0**2 + q0**2)
parts = {
    'F part (A, B, C sectors on 4/y)': apply(P4['A'], Fy) + apply(P4['B'], Fy) + apply(P4['C'], Fy),
    'ln part (A sector on -2 ln y)': apply(P4['A'], Aln),
}
controls = {
    'control: C sector with A(y) instead of C(y)': apply(P4['A'], Fy + Aln) + apply(P4['B'], Fy) + apply(P4['C'], Fy + Aln),
    'control: printed (67) C1c, C3c in the C sector': apply(P4['A'], Fy + Aln) + apply(P4['B'], Fy) + apply(PC_printed, Fy),
}
pts = [{e: -R(1, 2), ep: -R(3), X[0]: R(2), X[1]: R(5, 2), X[2]: R(7, 4)},
       {e: -R(5, 4), ep: -R(9, 2), X[0]: R(3), X[1]: R(-4), X[2]: R(9, 5)},
       {e: -R(2, 7), ep: -R(3, 11), X[0]: R(1, 5), X[1]: R(1, 4), X[2]: R(-1, 7)}]
print('== (b) Br = sum_I P_I iDelta_I at D = 4, exact spacelike points (units N = H^2/16pi^2, H = 1) ==')
for pt in pts:
    yv = yy.subs(pt)
    assert yv > 0
    vals = {k: sp.simplify(v.subs(pt)) for k, v in parts.items()}
    tot = sp.simplify(sum(vals.values()))
    print(f'   y = {yv}: ' + ';  '.join(f'{k} = {v}' for k, v in vals.items()) + f';  SUM = {tot}')
    for k, v in controls.items():
        print(f'        {k}: {sp.N(v.subs(pt), 12)}')
