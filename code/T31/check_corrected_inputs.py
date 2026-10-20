"""check_corrected_inputs.py -- T31 sequential pass: pointwise test of the transcribed corrected Tables I'-III'.

Purpose
    Before the corrected tables are fed through (55), check that the values transcribed into
    corrected_inputs.py represent the corrected kernels of the owner tasks.  Each complete table (all
    rows, including the nabla^2 rows) is mapped to its canonical form at x != x', D = 4,
        -iM~^2 = (coupling) H^8/(4pi)^4 [ p^3 Phi_pp + p^2 s Phi_ps + p s^2 Phi_ss ],  p = aa', s = a^2 + a'^2,
    and compared with the closed forms:
        Table I'  (T12 V5, V5b)          : Phi = 0                                  (T08-1, T12 (4))
        Table II' (T24 R, canonical)     : Phi_pp = 3840/y^4 - 384/y^3, Phi_ps = -1920/y^4, Phi_ss = 0  (T24 (1))
        Table III'(T26 canonical, R3, R2): Phi_pp = -1536 (y+4)/y^4, Phi_ps = Phi_ss = 0          (T26 (1))
    It also prints the canonical form of the rows WITHOUT nabla^2 only (what enters Tables VIII-X).

Method (independent of the owner tasks' code)
    (i)  Box/H^2 on a function of y (D = 4):  B f = (4y - y^2) f'' + 4 (2 - y) f'.  Verified here symbolically
         in explicit conformal coordinates from Paper C (12) (Box = a^-2[-d0^2 - 2aH d0 + Lap]) and (13)
         (y = aa'H^2 (|dx|^2 - deta^2)), with a = -1/(H eta).
    (ii) Lap f(y) = H^2 [ p (6 f' + 4 y f'' - 8 f'') + s (4 f'') ]  (from d_i y = 2aa'H^2 dx_i and
         aa'H^2 deta^2 = (s - 2p)/p), verified in the same coordinates.
    (iii) a row  struct * H^(4-2nbox-2nlap) Box^nbox Lap^nlap f(x),  x = y/4, is mapped to (p, s) monomials.

Expected result: every complete table reproduces its closed form exactly (difference 0); the T12 tables sum to 0.
Runtime: about 3 s.
"""
import sympy as sp
import corrected_inputs as CI

y, p, s = sp.symbols('y p s', positive=True)
BASIS = {'L': 4*sp.log(y/4)/y, 'W': 4/y, 'W2': 16/y**2, 'l': sp.log(y/4)}


def B(f):
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))


def lap_parts(g):
    """Lap g(y) / H^2 = p * L1[g] + s * L2[g]"""
    return (sp.expand(6*sp.diff(g, y) + 4*y*sp.diff(g, y, 2) - 8*sp.diff(g, y, 2)),
            sp.expand(4*sp.diff(g, y, 2)))


def canon_row(row):
    lab, st, nb, nl, coef = row
    f = sum(c*BASIS[k] for k, c in coef.items())
    g = f
    for _ in range(nb):
        g = B(g)
    if nl == 0:
        mono = {'33': p**3, '22': p**2*s}[st]
        return sp.expand(mono*g)
    if nl == 1:
        h1, h2 = lap_parts(g)
        lapg = p*h1 + s*h2
        mono = {'2': p**2, '1s': p*s}[st]
        return sp.expand(mono*lapg)
    if nl == 2:
        h1, h2 = lap_parts(g)
        a1, a2 = lap_parts(h1)
        b1, b2 = lap_parts(h2)
        lap2 = p*(p*a1 + s*a2) + s*(p*b1 + s*b2)
        assert st == '1'
        return sp.expand(p*lap2)
    raise ValueError(row)


def phis(expr):
    e = sp.expand(expr)
    P = sp.Poly(e, p, s)
    out = {'pp': 0, 'ps': 0, 'ss': 0}
    for (i, j), c in P.terms():
        if sp.simplify(c) == 0:
            continue
        key = {(3, 0): 'pp', (2, 1): 'ps', (1, 2): 'ss'}.get((i, j))
        if key is None:
            raise ValueError(f"unexpected monomial p^{i} s^{j}")
        out[key] = sp.simplify(c)
    return out


def verify_box_lap():
    """(i), (ii) in explicit coordinates (D = 4, conformal time, H symbolic)."""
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
    target_box = H**2*((4*Y - Y**2)*sp.diff(fy, Y, 2) + 4*(2 - Y)*sp.diff(fy, Y))
    target_lap = H**2*(a*ap*(6*sp.diff(fy, Y) + 4*Y*sp.diff(fy, Y, 2) - 8*sp.diff(fy, Y, 2))
                       + (a**2 + ap**2)*4*sp.diff(fy, Y, 2))
    # compare at a numerical point (exact rationals) with F an arbitrary test function F(Y) = Y^3 + exp(Y)/7
    test = lambda e: e.replace(F, sp.Lambda(Y, Y**3 + sp.exp(Y)/7)).doit()
    pt = {H: sp.Rational(3, 2), eta: sp.Rational(-2, 3), etp: sp.Rational(-5, 4),
          x1: sp.Rational(1, 3), x2: sp.Rational(-1, 5), x3: sp.Rational(2, 7)}
    yv = yy.subs(pt)
    rb = sp.simplify(test(box).subs(pt) - test(target_box).subs(Y, yv).subs(pt))
    rl = sp.simplify(test(lap).subs(pt) - test(target_lap).subs(Y, yv).subs(pt))
    return rb, rl


if __name__ == '__main__':
    rb, rl = verify_box_lap()
    print(f"(i)  Box/H^2 f(y) = (4y - y^2) f'' + 4(2 - y) f'  in explicit coordinates: residual {rb}")
    print(f"(ii) Lap f(y) = H^2[p(6f' + 4yf'' - 8f'') + s 4f'']   in explicit coordinates: residual {rl}")
    allok = (rb == 0 and rl == 0)
    for t, reps in CI.TABLES_CORR.items():
        target = CI.KERNEL_CLOSED[t]
        for rep, rows in reps.items():
            tot = sum(canon_row(r) for r in rows)
            ph = phis(tot)
            diff = {k: sp.simplify(ph[k] - target[k].subs(CI.y, y)) for k in ph}
            ok = all(v == 0 for v in diff.values())
            allok &= ok
            nn = phis(sum(canon_row(r) for r in CI.no_nabla_rows(rows)))
            print(f"Table {t}' [{rep}] complete table: Phi = {{pp: {sp.factor(ph['pp'])}, ps: {sp.factor(ph['ps'])}, "
                  f"ss: {sp.factor(ph['ss'])}}}  -> closed form reproduced: {ok}")
            print(f"      rows without nabla^2 only: Phi_pp = {sp.factor(nn['pp'])},  Phi_ps = {sp.factor(nn['ps'])}")
    print("ALL CORRECTED INPUTS REPRODUCE THEIR CLOSED FORMS" if allok else "MISMATCH FOUND")
