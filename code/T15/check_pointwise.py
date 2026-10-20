"""check_pointwise.py -- 30-digit pointwise check of the NONLOCAL logarithm terms (T15).

Purpose
    Brute-force check, at non-coincident (spacelike) points, of the nonlocal parts of the
    k ln(aa') contributions of terms 1-4 of Paper B (B.62):
        T1 = -kappa^2 d_i d'_i [k L d_i d'_i G]     T2 = +kappa^2 C_A d_0 d'_0 [k L d_0 d'_0 G]
        T3 = -kappa^2 d_i d'_0 [k L d_i d'_0 G]     T4 = -kappa^2 d_0 d'_i [k L d_0 d'_i G]
    with L = ln(aa'), G = i Delta_cf = (aa')^(D/2-1) F(y) (B.58).  At separated points the
    delta-function terms vanish, so brute force = nonlocal part.  Compared with
      (1) the derived nonlocal parts, term by term (notes, eqs. T15.V1-T15.V4), D = 4;
      (2) the printed nonlocal parts of (B.68)-(B.71) and of (B.72);
      (3) the derived Table I and the printed Table I (functions of x = y/4, unit kappa^2 H^4/(4pi)^4);
      (4) the general-D total  kappa^2 k { -2(D-4)/(D-3) L Lap^2 G
                                + 2/(D-3) (aa')^(D/2-1)[H^2 aa' Lap F - (1/2) Lap^2 I[F]] }  at D = 5.
    This adapts part (d) of the prior audit's check_60_67.py (KW07 Task 10).

Method
    sympy differentiation in explicit conformal coordinates (eta, eta', x1..x_{D-1}; x' = 0),
    evaluation with 30 significant digits at three spacelike points; kappa = 1, H = 7/10.
    The brute force uses only (B.62) [terms 1-4], (B.45) [k ln(aa')], (B.58) and y of (B.31).

Expected result
    relative differences ~1e-28 or smaller for (1), (3)-derived and (4); O(1) for the printed
    (69), (70), (71), (72) and printed Table I; (68) agrees.

Runtime  ~10 s.
"""
import sympy as sp

H = sp.Rational(7, 10)
eta, etap = sp.symbols('eta etap', negative=True)
PTS = [dict(eta=sp.Rational(-13, 10), etap=sp.Rational(-7, 10), x=(sp.Rational(9, 10), sp.Rational(-1, 2), sp.Rational(7, 5))),
       dict(eta=sp.Rational(-21, 10), etap=sp.Rational(-3, 2), x=(sp.Rational(2, 1), sp.Rational(3, 10), sp.Rational(-4, 5))),
       dict(eta=sp.Rational(-4, 10), etap=sp.Rational(-9, 10), x=(sp.Rational(-1, 5), sp.Rational(11, 10), sp.Rational(3, 5)))]


def setup(Dn):
    n = Dn - 1
    xs = sp.symbols(f'x1:{n + 1}', real=True)
    a, ap = -1 / (H * eta), -1 / (H * etap)
    r2 = sum(xi**2 for xi in xs)
    y = a * ap * H**2 * (r2 - (eta - etap)**2)
    Dq = sp.Integer(Dn)
    F = H**(Dq - 2) / (4 * sp.pi)**(Dq / 2) * sp.gamma(Dq / 2 - 1) * (4 / y)**(Dq / 2 - 1)
    G = (a * ap)**(Dq / 2 - 1) * F
    k = H**(Dq - 2) / (4 * sp.pi)**(Dq / 2) * sp.gamma(Dq - 1) / sp.gamma(Dq / 2)
    CA = (Dq - 1) / (Dq - 3)
    L = sp.log(a) + sp.log(ap)
    return dict(xs=xs, a=a, ap=ap, y=y, F=F, G=G, k=k, CA=CA, L=L, D=Dq)


def ops(S):
    xs = S['xs']
    d0 = lambda f: sp.diff(f, eta)
    d0p = lambda f: sp.diff(f, etap)
    lap = lambda f: sum(sp.diff(f, xi, 2) for xi in xs)
    di_dpi = lambda f, i: -sp.diff(f, xs[i], 2)        # d_i d'_i = -d_i^2 on functions of x - x'
    return d0, d0p, lap, di_dpi


def brute(S):
    d0, d0p, lap, _ = ops(S)
    xs, L, G, k, CA = S['xs'], S['L'], S['G'], S['k'], S['CA']
    n = len(xs)
    # d'_i acts on x' : on functions of x - x' it is -d_i; L does not depend on x, x'
    T1 = -sum(-sp.diff(k * L * sum(-sp.diff(G, xs[j], 2) for j in range(n)), xs[i], 2) for i in range(n))
    T2 = CA * d0(d0p(k * L * d0(d0p(G))))
    T3 = -sum(sp.diff(d0p(k * L * sp.diff(d0p(G), xs[i])), xs[i]) for i in range(n))
    T4 = -sum(-sp.diff(d0(k * L * (-sp.diff(d0(G), xs[i]))), xs[i]) for i in range(n))
    return dict(T1=T1, T2=T2, T3=T3, T4=T4)


def num(e, pt, S):
    sub = {eta: pt['eta'], etap: pt['etap']}
    sub.update({xi: pt['x'][i] if i < len(pt['x']) else sp.Rational(1, 3) for i, xi in enumerate(S['xs'])})
    return sp.N(e.subs(sub), 30)


def rel(u, v):
    return float(abs(u - v) / (abs(u) + abs(v) + sp.Float(1e-60)))


def main():
    S = setup(4)
    d0, d0p, lap, _ = ops(S)
    a, ap, y, F, G, k, L = S['a'], S['ap'], S['y'], S['F'], S['G'], S['k'], S['L']
    IF = H**2 / (4 * sp.pi**2) * sp.log(y)        # I[F] = int dy H^2/(4 pi^2 y)
    yFp = y * sp.diff(F, eta) / sp.diff(y, eta)   # y dF/dy
    B = {'B1': (a * ap)**3 * H**4 * F, 'B2': (a * ap)**2 * H**2 * lap(IF), 'B3': (a * ap)**2 * H**2 * lap(F),
         'B3y': (a * ap)**2 * H**2 * lap(yFp), 'B4': a * ap * (a**2 + ap**2) * H**2 * lap(F),
         'B4y': a * ap * (a**2 + ap**2) * H**2 * lap(yFp), 'B5': a * ap * lap(lap(IF)), 'B6': a * ap * lap(lap(F)),
         'P3': H**2 * a * ap * ap**2 * lap(F), 'Q3': H * a * ap * ap * d0p(lap(F)),
         'P4': H**2 * a * ap * a**2 * lap(F), 'Q4': H * a * ap * a * d0(lap(F))}
    Bs = sp.symbols('B1 B2 B3 B3y B4 B4y B5 B6 P3 Q3 P4 Q4')
    Ls = sp.Symbol('L')
    tobasis = lambda e: k * sp.sympify(e).subs({s: B[str(s)] for s in Bs}).subs(Ls, L)
    BR = brute(S)

    import derived as DV, printed_inputs as PI
    out = DV.assemble()
    PT = PI.PRINTED_TARGETS
    labels = {'T1': '68', 'T2': '69', 'T3': '70', 'T4': '71'}
    # derived nonlocal parts in G form (notes):
    X = H * (ap * d0(lap(G)) + a * d0p(lap(G)))
    derG = {'T1': -k * L * lap(lap(G)),
            'T2': S['CA'] * k * (L * lap(lap(G)) - X),
            'T3': -k * (L * lap(lap(G)) + H * ap * d0p(lap(G))),
            'T4': -k * (L * lap(lap(G)) + H * a * d0(lap(G)))}
    print('== D = 4: brute force vs derived (G form and F basis) vs printed, term by term ==')
    for ip, pt in enumerate(PTS):
        print(f' point {ip}: eta={pt["eta"]}, eta\'={pt["etap"]}, x={pt["x"]}')
        tot_b = 0
        for t in ('T1', 'T2', 'T3', 'T4'):
            b = num(BR[t], pt, S)
            tot_b += b
            g = num(derG[t], pt, S)
            fb = num(tobasis(out['terms_D4'][t][0]), pt, S)
            pr = num(tobasis(PT[labels[t]]['nonlocal_']), pt, S)
            print(f'   {t}: brute={sp.N(b, 14)}  rel(derived G)={rel(b, g):.1e}  rel(derived F-basis)={rel(b, fb):.1e}'
                  f'  rel(printed ({labels[t]}))={rel(b, pr):.1e}')
        dtot = num(tobasis(out['total_D4_basis'][0]), pt, S)
        ptot = num(tobasis(PT['72']['nonlocal_']), pt, S)
        print(f'   sum: brute={sp.N(tot_b, 14)}  rel(derived 2B3 - B5)={rel(tot_b, dtot):.1e}  rel(printed (72))={rel(tot_b, ptot):.1e}')
        # Table I (functions of x = y/4), unit kappa^2 H^4/(4pi)^4
        xx = sp.Symbol('x', positive=True)
        U = H**4 / (4 * sp.pi)**4

        def table_value(rows):
            f = {kk: sp.sympify(v).subs(Ls, L).subs(xx, y / 4) for kk, v in rows.items()}
            return U * ((a * ap)**3 * H**4 * f["(aa')^3 H^4"] + (a * ap)**2 * H**2 * lap(f["(aa')^2 H^2 Lap"])
                        + a * ap * (a**2 + ap**2) * H**2 * lap(f["(aa')(a^2+a'^2) H^2 Lap"])
                        + a * ap * lap(lap(f["(aa') Lap^2"])))
        tder = num(table_value(out['TableI_y']), pt, S)
        tpr = num(table_value(PT['TableI']['rows']), pt, S)
        tx = num(table_value(out['TableI_x']), pt, S)
        print(f'   Table I: rel(derived, y-calculus)={rel(tot_b, tder):.1e}  rel(derived, x-calculus)={rel(tot_b, tx):.1e}'
              f'  rel(printed Table I)={rel(tot_b, tpr):.1e}')

    print('== D = 5: brute-force sum vs the general-D formula ==')
    S5 = setup(5)
    d0, d0p, lap, _ = ops(S5)
    a, ap, y, F, G, k, L, Dq = S5['a'], S5['ap'], S5['y'], S5['F'], S5['G'], S5['k'], S5['L'], S5['D']
    p = 1 - Dq / 2
    IF = F * y / (p + 1)
    BR5 = brute(S5)
    gen = k * (-2 * (Dq - 4) / (Dq - 3) * L * lap(lap(G))
               + 2 / (Dq - 3) * (a * ap)**(Dq / 2 - 1) * (H**2 * a * ap * lap(F) - lap(lap(IF)) / 2))
    wrong = k * (2 / (Dq - 3) * (a * ap)**(Dq / 2 - 1) * (H**2 * a * ap * lap(F) - lap(lap(IF)) / 2))
    for ip, pt in enumerate(PTS[:2]):
        b = num(sum(BR5.values()), pt, S5)
        print(f' point {ip}: brute={sp.N(b, 14)}  rel(general-D formula)={rel(b, num(gen, pt, S5)):.1e}'
              f'  rel(formula without the O(D-4) L Lap^2 G term)={rel(b, num(wrong, pt, S5)):.1e}')


if __name__ == '__main__':
    main()
