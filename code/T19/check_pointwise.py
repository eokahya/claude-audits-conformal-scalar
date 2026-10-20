"""check_pointwise.py -- 30-digit pointwise brute-force check of the NONLOCAL logarithm terms (T19).

Purpose
    Brute-force check, at non-coincident points, of the nonlocal parts of the k ln(aa')
    contributions of terms 2, 5, 6 of Paper B (B.104):
        T2 = -kappa~^2 C1 d_i[d_i G (d_0^2 + d'_0^2) k L]
        T5 = +kappa~^2 C4 d_0[d_0 G d'_0^2 k L]
        T6 = +kappa~^2 C4 d'_0[d'_0 G d_0^2 k L]
    with L = ln(aa'), G = i Delta_cf = (aa')^(D/2-1) F(y) of (B.58), C1, C4 of (B.105), k of (B.45).
    At separated points the delta-function terms vanish, so brute force = nonlocal part.
    Compared with
      (1) the derived nonlocal parts, term by term, in the G form (T2: -C1 k H^2 (a^2+a'^2) Lap G,
          T5: C4 k H^2 a'^2 Lap G, T6: C4 k H^2 a^2 Lap G) and in the basis of derived.py;
      (2) the printed (B.109), (B.110), (B.111) and (B.112);
      (3) the derived Table II and the printed Table II (functions of x = y/4, unit kappa~^2 H^4/(4pi)^4),
          and the printed (112) converted to a table with consistent y-calculus;
      (4) the general-D total  kappa~^2 k H^2 8/(D-3) (aa')^(D/2-1)(a^2+a'^2) Lap F  at D = 5 and D = 6.
    This adapts part (d) of the prior audit's check_60_67.py (KW07 Task 10) and T15's check.

Method
    sympy differentiation in explicit conformal coordinates (eta, eta', x1..x_{D-1}; x' = 0),
    30 significant digits at three spacelike points and one timelike point; kappa~ = 1, H = 7/10.
    The brute force uses only (B.104) [terms 2, 5, 6], (B.105), (B.45), (B.58) and y of (B.31).
    The basis elements are evaluated by brute-force differentiation too (not by the chain-rule
    formulas of derived.py), so this is independent of derived.explicit().

Expected result
    relative differences ~1e-28 or smaller for (1), (3)-derived and (4); O(1) for printed (110),
    (111), (112), printed Table II and the y-calculus table of printed (112); (109) agrees.

Runtime  ~10 s.
"""
import sympy as sp
import derived as DV
import printed_inputs as PI

H = sp.Rational(7, 10)
eta, etap = sp.symbols('eta etap', negative=True)
PTS = [dict(eta=sp.Rational(-13, 10), etap=sp.Rational(-7, 10), x=(sp.Rational(9, 10), sp.Rational(-1, 2), sp.Rational(7, 5))),
       dict(eta=sp.Rational(-21, 10), etap=sp.Rational(-3, 2), x=(sp.Rational(2, 1), sp.Rational(3, 10), sp.Rational(-4, 5))),
       dict(eta=sp.Rational(-4, 10), etap=sp.Rational(-9, 10), x=(sp.Rational(-1, 5), sp.Rational(11, 10), sp.Rational(3, 5))),
       dict(eta=sp.Rational(-3, 1), etap=sp.Rational(-1, 2), x=(sp.Rational(1, 2), sp.Rational(-1, 3), sp.Rational(1, 4)))]  # timelike


def setup(Dn):
    xs = sp.symbols(f'x1:{Dn}', real=True)
    a, ap = -1 / (H * eta), -1 / (H * etap)
    y = a * ap * H**2 * (sum(xi**2 for xi in xs) - (eta - etap)**2)
    Dq = sp.Integer(Dn)
    F = H**(Dq - 2) / (4 * sp.pi)**(Dq / 2) * sp.gamma(Dq / 2 - 1) * (4 / y)**(Dq / 2 - 1)
    G = (a * ap)**(Dq / 2 - 1) * F
    k = H**(Dq - 2) / (4 * sp.pi)**(Dq / 2) * sp.gamma(Dq - 1) / sp.gamma(Dq / 2)
    C1, C4 = sp.Integer(4), 4 * (Dq - 1) / (Dq - 3)
    L = sp.log(a) + sp.log(ap)
    return dict(xs=xs, a=a, ap=ap, y=y, F=F, G=G, k=k, C1=C1, C4=C4, L=L, D=Dq)


def brute(S):
    xs, L, G, k, C1, C4 = S['xs'], S['L'], S['G'], S['k'], S['C1'], S['C4']
    d0 = lambda f: sp.diff(f, eta)
    d0p = lambda f: sp.diff(f, etap)
    T2 = -C1 * sum(sp.diff(sp.diff(G, xi) * (d0(d0(k * L)) + d0p(d0p(k * L))), xi) for xi in xs)
    T5 = C4 * d0(d0(G) * d0p(d0p(k * L)))
    T6 = C4 * d0p(d0p(G) * d0(d0(k * L)))
    return dict(T2=T2, T5=T5, T6=T6)


def num(e, pt, S):
    sub = {eta: pt['eta'], etap: pt['etap']}
    sub.update({xi: pt['x'][i] if i < len(pt['x']) else sp.Rational(1, 3) for i, xi in enumerate(S['xs'])})
    return sp.N(e.subs(sub), 30)


def rel(u, v):
    return float(abs(u - v) / (abs(u) + abs(v) + sp.Float(1e-60)))


def main():
    S = setup(4)
    xs, a, ap, y, F, G, k = S['xs'], S['a'], S['ap'], S['y'], S['F'], S['G'], S['k']
    d0 = lambda f: sp.diff(f, eta)
    d0p = lambda f: sp.diff(f, etap)
    lap = lambda f: sum(sp.diff(f, xi, 2) for xi in xs)
    c = H**2 / (4 * sp.pi**2)
    IF, I2F = c * sp.log(y), c * (y * sp.log(y) - y)
    yFp = y * sp.diff(F, eta) / sp.diff(y, eta)   # y dF/dy
    u, v = a, ap
    B = {'G1': (u * v)**3 * H**4 * F, 'G1y': (u * v)**3 * H**4 * yFp, 'G2': (u * v)**2 * (u**2 + v**2) * H**4 * F,
         'G2y': (u * v)**2 * (u**2 + v**2) * H**4 * yFp, 'E1': (u * v)**2 * H**2 * lap(F),
         'E1I': (u * v)**2 * H**2 * lap(IF), 'E2': u * v * (u**2 + v**2) * H**2 * lap(F), 'Z2': u * v * lap(lap(I2F)),
         'T5b': (u * v)**2 * H**3 * u * d0(F), 'T5bc': (u * v)**2 * H**3 * v * d0(F),
         'T5c': u * v * H**2 * u**2 * F, 'T5cc': u * v * H**2 * v**2 * d0(d0(F)),
         'T6b': (u * v)**2 * H**3 * v * d0p(F), 'T6bc': (u * v)**2 * H**3 * u * d0p(F),
         'T6c': u * v * H**2 * v**2 * F, 'T6cc': u * v * H**2 * u**2 * d0p(d0p(F))}
    tobasis = lambda e: k * sp.sympify(e).subs({s: B[str(s)] for s in PI.BASIS})
    BR = brute(S)
    out = DV.assemble()
    PT = PI.PRINTED_TARGETS
    derG = {'T2': -S['C1'] * k * H**2 * (a**2 + ap**2) * lap(G),
            'T5': S['C4'] * k * H**2 * ap**2 * lap(G), 'T6': S['C4'] * k * H**2 * a**2 * lap(G)}
    labels = {'T2': '109', 'T5': '110', 'T6': '111'}
    U = H**4 / (4 * sp.pi)**4
    xx = PI.x

    def table_value(rows):
        f = [sp.sympify(rows[r]).subs(xx, y / 4) for r in DV.ROWS]
        return U * ((a * ap)**3 * H**4 * f[0] + (a * ap)**2 * (a**2 + ap**2) * H**4 * f[1]
                    + (a * ap)**2 * H**2 * lap(f[2]) + a * ap * (a**2 + ap**2) * H**2 * lap(f[3]))
    t112y = DV.to_table(PT['112']['nonlocal_'], out['k4'], out['Fn4'], out['p4'], 'y')
    print('== D = 4: brute force vs derived (G form, basis) vs printed, term by term ==')
    for ip, pt in enumerate(PTS):
        kind = 'timelike' if ip == 3 else 'spacelike'
        print(f' point {ip} ({kind}): eta={pt["eta"]}, eta\'={pt["etap"]}, x={pt["x"]},  y={sp.N(num(y, pt, S), 8)}')
        tot = 0
        for t in ('T2', 'T5', 'T6'):
            b = num(BR[t], pt, S)
            tot += b
            g = num(derG[t], pt, S)
            fb = num(tobasis(out['terms_D4'][labels[t]][0]), pt, S)
            pr = num(tobasis(PT[labels[t]]['nonlocal_']), pt, S)
            print(f'   {t}: brute={sp.N(b, 14)}  rel(derived G)={rel(b, g):.1e}  rel(derived basis)={rel(b, fb):.1e}'
                  f'  rel(printed ({labels[t]}))={rel(b, pr):.1e}')
        dtot = num(tobasis(out['total_D4'][0]), pt, S)
        ptot = num(tobasis(PT['112']['nonlocal_']), pt, S)
        print(f'   sum: brute={sp.N(tot, 14)}  rel(derived 8 E2)={rel(tot, dtot):.1e}  rel(printed (112))={rel(tot, ptot):.1e}')
        tder = num(table_value(out['TableII']), pt, S)
        tpr = num(table_value(PT['TableII']['rows']), pt, S)
        t12 = num(table_value(t112y), pt, S)
        print(f'   Table II: rel(derived)={rel(tot, tder):.1e}  rel(printed Table II)={rel(tot, tpr):.1e}'
              f'  rel(printed (112) as y-table)={rel(tot, t12):.1e}  rel(printed (112), its y-table)={rel(ptot, t12):.1e}')

    for Dn in (5, 6):
        print(f'== D = {Dn}: brute-force sum vs the general-D formula 8/(D-3) k H^2 (aa\')^(D/2-1)(a^2+a\'^2) Lap F ==')
        S5 = setup(Dn)
        xs5, a5, ap5 = S5['xs'], S5['a'], S5['ap']
        lap5 = lambda f: sum(sp.diff(f, xi, 2) for xi in xs5)
        Dq = S5['D']
        gen = S5['k'] * H**2 * 8 / (Dq - 3) * (a5 * ap5)**(Dq / 2 - 1) * (a5**2 + ap5**2) * lap5(S5['F'])
        BR5 = brute(S5)
        for ip, pt in enumerate(PTS[:2]):
            b = num(sum(BR5.values()), pt, S5)
            print(f'   point {ip}: brute={sp.N(b, 14)}  rel(general-D formula)={rel(b, num(gen, pt, S5)):.1e}')


if __name__ == '__main__':
    main()
