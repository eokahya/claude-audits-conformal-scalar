"""opmaps.py -- canonical form of the eleven external operators of B (90)-(100) acting on f(y) (T16).

Purpose   Map  sum_X X[f_X]  (X in alpha, beta1, beta2, gamma1..3, delta, eps1..3, zeta) to the unique
          canonical form  (aa')^{D/2-1} H^4 [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss],  p = aa', s = a^2+a'^2,
          so that it can be compared exactly with bruteforce.py.
Method    For g = g(y) (H = 1):
            Box g  = Bop g = (4y - y^2) g'' + D (2 - y) g'                        [KW07 (I.93)]
            Lap g  = 4 s g'' + p Lop g,   Lop g = (4y - 8) g'' + 2(D-1) g'      [from d_i y = 2aa'H^2 Dx_i]
            Lap^2 g = 16 s^2 g'''' + 4 s p (Lop g'' + (Lop g)'') + p^2 Lop Lop g
          and the definitions (90)-(100) (operators act first, then the a-factors multiply).
          gamma3 = 2 gamma1 + gamma2 and eps3 = 2 eps1 + eps2 follow from (95), (99).
Expected  imported by the checks; running it verifies the Lap and Box formulas against bruteforce.py.
Runtime   < 2 s.
"""
import sympy as sp
from powcalc import PS, Y, d, from_poly

D = sp.Symbol('D')
OPS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']


def Bop(g):
    return d(g, 2) * (4 * Y - Y**2) + d(g) * (D * (2 - Y))


def Lop(g):
    return d(g, 2) * (4 * Y - 8) + d(g) * (2 * (D - 1))


def canon(rows):
    """rows: dict op -> PS.  Returns (Phi_pp, Phi_ps, Phi_ss) as PS."""
    pp, ps, ss = PS(), PS(), PS()
    for op, g in rows.items():
        if g is None:
            continue
        if op == 'alpha':
            pp = pp + Bop(Bop(g))
        elif op == 'beta1':
            pp = pp + Bop(g)
        elif op == 'beta2':
            ps = ps + Bop(g)
        elif op == 'gamma1':
            pp = pp + g
        elif op == 'gamma2':
            ps = ps + g
        elif op == 'gamma3':
            pp = pp + 2 * g; ps = ps + g
        elif op == 'delta':
            Bg = Bop(g)
            ss = ss + 4 * d(Bg, 2); ps = ps + Lop(Bg)
        elif op == 'eps1':
            ps = ps + 4 * d(g, 2); pp = pp + Lop(g)
        elif op == 'eps2':
            ss = ss + 4 * d(g, 2); ps = ps + Lop(g)
        elif op == 'eps3':
            ps = ps + 8 * d(g, 2); pp = pp + 2 * Lop(g)          # 2 eps1
            ss = ss + 4 * d(g, 2); ps = ps + Lop(g)              # + eps2
        elif op == 'zeta':
            ss = ss + 16 * d(g, 4)
            ps = ps + 4 * (Lop(d(g, 2)) + d(Lop(g), 2))
            pp = pp + Lop(Lop(g))
        else:
            raise KeyError(op)
    return pp, ps, ss


def add(*dicts, coeffs=None):
    out = {}
    coeffs = coeffs or [1] * len(dicts)
    for dd, c in zip(dicts, coeffs):
        for k, g in dd.items():
            out[k] = out.get(k, PS()) + g * c
    return out


if __name__ == '__main__':
    import bruteforce as bf
    q = sp.Symbol('q')
    g = PS.mono(q)
    # Lap g(y) and Box g(y) from the chain-rule engine
    G = bf.Af(Y)
    lap = bf.div(bf.di(G)) * (bf.u * bf.v)**bf.n0
    # canonical() expects degree 4: multiply Lap (degree 2) by p = uv
    pp, ps, ss, an = bf.canonical(lap * bf.u * bf.v)
    cp = canon({'eps1': g})            # eps1 = (aa')^{D/2} Lap
    ok = all((bf.to_ps(x, {'A': q}) - y_).is_zero() for x, y_ in zip((pp, ps, ss), cp))
    print('Lap formula (via eps1) agrees with chain-rule engine:', ok)
    box = (-bf.d0(bf.d0(G)) / bf.u**2 - (D - 2) / bf.u * bf.d0(G) + bf.div(bf.di(G)) / bf.u**2)
    print('Box formula (B (55)) agrees with Bop:', (bf.to_ps(sp.simplify(box), {'A': q}) - Bop(g)).is_zero())
