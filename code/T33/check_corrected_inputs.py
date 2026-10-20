"""check_corrected_inputs.py -- T33 sequential pass: pointwise test of the transcribed corrected inputs.

Purpose
    (A) Every complete corrected table in corrected_inputs.py (all rows, including nabla^2 rows) must represent
        the corrected kernel of its owner task at x != x', D = 4.  Each table is mapped to its canonical form
            -iM~^2 = (coupling) H^8/(4pi)^4 [ p^3 Phi_pp + p^2 s Phi_ps + p s^2 Phi_ss ],  p = aa', s = a^2 + a'^2,
        and compared with
            Table I'  (T12 V5, V5b)          : Phi = 0                                   (T08-1, T12 (4))
            Table II' (T24 R, canonical)     : Phi_pp = 3840/y^4 - 384/y^3, Phi_ps = -1920/y^4, Phi_ss = 0  (T24 (1))
            Table III'(T26 canonical, R3, R2): Phi_pp = -1536 (y+4)/y^4, Phi_ps = Phi_ss = 0  (T26 (1)).
    (B) The conformal-coordinate form KERNEL_POLY used by flat_rep.py,
            -iM~^2_nl = -(kappa^2 H^2/(4pi)^4)[c3/Dx^6 + c4p eta eta'/Dx^8 + c4d Deta^2/Dx^8],
        must equal the canonical forms above (kinetic per kappa^2; cross per kappa kappa~ times 1/12), checked in
        explicit coordinates at exact rational points.
    (C) The polynomial criterion: a canonical term p^3/y^n, p^2 s/y^n, p s^2/y^n is a polynomial in (eta, eta')
        times a function of Dx^2 iff n >= 3, 4, 5 respectively (shown symbolically).

Method (adapted from T31 check_corrected_inputs.py; independent of the owner tasks' code)
    Box/H^2 f(y) = (4y - y^2) f'' + 4(2 - y) f'  and  Lap f(y) = H^2[p(6f' + 4yf'' - 8f'') + s 4f''], both verified
    in explicit conformal coordinates from C (12), (13); then the rows are mapped to (p, s) monomials.

Expected result: every complete table reproduces its closed form exactly; (B) residual 0; (C) as stated.
Runtime: about 5 s.
"""
import sympy as sp
import corrected_inputs as CI

y, p, s = sp.symbols('y p s', positive=True)
BASIS = {'L': 4*sp.log(y/4)/y, 'W': 4/y, 'W2': 16/y**2, 'l': sp.log(y/4)}
CLOSED = {
    'I': {'pp': sp.Integer(0), 'ps': sp.Integer(0), 'ss': sp.Integer(0)},
    'II': {'pp': 3840/y**4 - 384/y**3, 'ps': -1920/y**4, 'ss': sp.Integer(0)},
    'III': {'pp': -1536*(y + 4)/y**4, 'ps': sp.Integer(0), 'ss': sp.Integer(0)},
}


def B(f):
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))


def lap_parts(g):
    return (sp.expand(6*sp.diff(g, y) + 4*y*sp.diff(g, y, 2) - 8*sp.diff(g, y, 2)),
            sp.expand(4*sp.diff(g, y, 2)))


def canon_row(row):
    lab, st, nb, nl, coef = row
    g = sum(c*BASIS[k] for k, c in coef.items())
    for _ in range(nb):
        g = B(g)
    if nl == 0:
        return sp.expand({'33': p**3, '22': p**2*s}[st]*g)
    h1, h2 = lap_parts(g)
    if nl == 1:
        return sp.expand({'2': p**2, '1s': p*s}[st]*(p*h1 + s*h2))
    a1, a2 = lap_parts(h1)
    b1, b2 = lap_parts(h2)
    return sp.expand(p*(p*(p*a1 + s*a2) + s*(p*b1 + s*b2)))


def phis(expr):
    P = sp.Poly(sp.expand(expr), p, s)
    out = {'pp': sp.Integer(0), 'ps': sp.Integer(0), 'ss': sp.Integer(0)}
    for (i, j), c in P.terms():
        if sp.simplify(c) == 0:
            continue
        out[{(3, 0): 'pp', (2, 1): 'ps', (1, 2): 'ss'}[(i, j)]] = sp.simplify(c)
    return out


def verify_box_lap():
    H = sp.Symbol('H', positive=True)
    eta, etp = sp.symbols('eta etap', negative=True)
    x1, x2, x3 = sp.symbols('x1 x2 x3', real=True)
    a = -1/(H*eta)
    ap = -1/(H*etp)
    yy = a*ap*H**2*(x1**2 + x2**2 + x3**2 - (eta - etp)**2)
    F = sp.Function('F')
    f = F(yy)
    lap = sum(sp.diff(f, xi, 2) for xi in (x1, x2, x3))
    box = (-sp.diff(f, eta, 2) - 2*a*H*sp.diff(f, eta) + lap)/a**2
    Y = sp.Symbol('Y')
    fy = sp.Function('F')(Y)
    tb = H**2*((4*Y - Y**2)*sp.diff(fy, Y, 2) + 4*(2 - Y)*sp.diff(fy, Y))
    tl = H**2*(a*ap*(6*sp.diff(fy, Y) + 4*Y*sp.diff(fy, Y, 2) - 8*sp.diff(fy, Y, 2)) + (a**2 + ap**2)*4*sp.diff(fy, Y, 2))
    test = lambda e: e.replace(F, sp.Lambda(Y, Y**3 + sp.exp(Y)/7)).doit()
    pt = {H: R(3, 2), eta: R(-2, 3), etp: R(-5, 4), x1: R(1, 3), x2: R(-1, 5), x3: R(2, 7)}
    yv = yy.subs(pt)
    return (sp.simplify(test(box).subs(pt) - test(tb).subs(Y, yv).subs(pt)),
            sp.simplify(test(lap).subs(pt) - test(tl).subs(Y, yv).subs(pt)))


R = sp.Rational


def check_kernel_poly():
    """(B): canonical forms (kappa^2 units) versus the conformal-coordinate polynomial form, explicit coordinates"""
    H = sp.Symbol('H', positive=True)
    eta, etp, r = sp.symbols('eta etap r', real=True)
    a = -1/(H*eta)
    ap = -1/(H*etp)
    dx2 = r**2 - (eta - etp)**2
    yv = a*ap*H**2*dx2
    canon = {'kinetic': CLOSED['II'],
             'cross': {kk: v/12 for kk, v in CLOSED['III'].items()}}
    res = {}
    for sec, ph in canon.items():
        lhs = H**8*(a*ap)*((a*ap)**2*ph['pp'] + (a*ap)*(a**2 + ap**2)*ph['ps'] + (a**2 + ap**2)**2*ph['ss'])
        lhs = lhs.subs(y, yv)
        c = CI.KERNEL_POLY[sec]
        rhs = -H**2*(c['c3']/dx2**3 + c['c4p']*eta*etp/dx2**4 + c['c4d']*(eta - etp)**2/dx2**4)
        vals = []
        for pt in ({H: R(3, 2), eta: R(-2, 3), etp: R(-5, 4), r: R(1, 3)},
                   {H: R(1, 1), eta: R(-1, 7), etp: R(-3, 2), r: R(11, 5)},
                   {H: R(2, 3), eta: R(-1, 2), etp: R(-1, 9), r: R(1, 10)}):
            vals.append(sp.simplify(lhs.subs(pt) - rhs.subs(pt)))
        res[sec] = vals
    return res


def check_poly_criterion():
    """(C): (aa')^m (a^2+a'^2)^j / y^n with m + j... -> polynomial in eta, eta' iff exponents of eta, eta' >= 0"""
    H = sp.Symbol('H', positive=True)
    eta, etp, X = sp.symbols('eta etap X')       # X = Dx^2
    a = -1/(H*eta)
    ap = -1/(H*etp)
    out = {}
    for name, mono in (('p^3', (a*ap)**3), ('p^2 s', (a*ap)**2*(a**2 + ap**2)), ('p s^2', (a*ap)*(a**2 + ap**2)**2)):
        ok = []
        for n in range(1, 7):
            e = sp.factor(sp.simplify(mono/(a*ap*H**2*X)**n*X**n))
            num, den = sp.fraction(sp.together(e))
            ok.append((n, not (den.has(eta) or den.has(etp))))
        out[name] = ok
    return out


if __name__ == '__main__':
    rb, rl = verify_box_lap()
    print(f"(i)  Box/H^2 f(y) formula in explicit coordinates: residual {rb}")
    print(f"(ii) Lap f(y) formula in explicit coordinates:     residual {rl}")
    allok = (rb == 0 and rl == 0)
    print("(A) complete corrected tables -> canonical form vs closed form")
    for t, reps in CI.TABLE_RAW.items():
        for rep, rows in reps.items():
            ph = phis(sum(canon_row(r) for r in rows))
            diff = {kk: sp.simplify(ph[kk] - CLOSED[t][kk]) for kk in ph}
            ok = all(v == 0 for v in diff.values())
            allok &= ok
            nn = phis(sum(canon_row(r) for r in rows if r[3] == 0))
            print(f"   Table {t}' [{rep:9s}]: Phi_pp = {sp.factor(ph['pp'])}, Phi_ps = {sp.factor(ph['ps'])}, "
                  f"Phi_ss = {sp.factor(ph['ss'])}  -> closed form: {ok}")
            if any(r[3] > 0 for r in rows):
                print(f"        rows without nabla^2 only: Phi_pp = {sp.factor(nn['pp'])}, Phi_ps = {sp.factor(nn['ps'])},"
                      f" Phi_ss = {sp.factor(nn['ss'])}")
    print("(B) conformal-coordinate polynomial form of the kernel (residuals at 3 exact points):")
    kp = check_kernel_poly()
    for sec, vals in kp.items():
        print(f"   {sec}: {vals}   c = {CI.KERNEL_POLY[sec]}")
        allok &= all(v == 0 for v in vals)
    print(f"   total: {CI.KERNEL_POLY['total']}")
    print("(C) polynomial criterion: (n, polynomial in eta, eta'?) for monomial/y^n")
    for name, ok in check_poly_criterion().items():
        print(f"   {name}/y^n: {ok}")
    print("ALL CORRECTED INPUTS VERIFIED" if allok else "MISMATCH FOUND")
