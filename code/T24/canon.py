"""canon.py -- T24 helper (sequential pass): exact canonical form, at D = 4 and x != x', of
  (i)  any table of rows  'prefactor * H^hp Box^nBox Lap^nLap [g(x)]'  (Table VI, Table I, or X[f_X]),
  (ii) the kinetic 3-point kernel computed DIRECTLY from the nine terms of Paper B (62)
       (normal part with the D = 4 propagators A, B, C, and the logarithm part k ln(aa')).

Canonical form.  For x != x' every symmetric kernel of this sector can be written uniquely as
      (aa')^{D/2-1} H^8 [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],   p = a a',  s = a^2 + a'^2,
because a, a', y are independent coordinates of the pair (x, x') (r^2 is fixed by them).  Comparing two
kernels therefore means comparing three functions of y; this is exact for all points at once.

Calculus (H = 1, D = 4 unless Dval is given).  Variables u = a, v = a', Y = y; logarithms are kept as
sympy logs during differentiation.  Conformal coordinates: a = -1/eta, y = u v (r^2 - (eta - eta')^2).
      d_0  = u^2 d_u + (u Y - 2u + 2v) d_Y ,      d'_0 = v^2 d_v + (v Y - 2v + 2u) d_Y ,
      d_i S = Dx_i * 2uv S_Y   (radial vector, class V),   d'_i S = -d_i S,
      d_i (Dx_i S) = (D-1) S + [2Y + 2(u-v)^2/(uv)] S_Y   (Dx^2 = Y/(uv) + (u-v)^2/(uv)^2),
      Lap = d_i d_i ,   Box = -u^-2 d_0^2 - (D-2) u^-1 d_0 + u^-2 Lap   (Paper B (55) = A (62)).
These are derived from the definitions (no use of (138)-(147), of the y-ODE form of Box, or of the
extraction identities); box_matches_Bop() verifies that Box f(y) = (4y - y^2) f'' + D (2 - y) f'.
This is our own implementation; it is independent of code/T16/bruteforce.py (same method, written anew).

Units: propagators in units N = H^2/(16 pi^2) (H = 1), so a kernel / kappa^2 is in units
N^2 = H^4/(4 pi)^4 = the unit of Tables I and VI.  H^4/pi^4 = 256 N^2.

D = 4 propagators (units N):  F = B = C = 4/y (the sums of (47), (48) vanish at D = 4);
      A = 4/y - 2 ln(y/4) - 1 + cA   (cA = arbitrary constant: drops out, see direct_kernel());
      k ln(aa') = 2 ln(aa')          (k = H^2/(8 pi^2) = 2N);   i Delta_cf = (aa') F = 4 u v / y (flat).
No input from the paper other than the structure of (62) and C_A = (D-1)/(D-3) -> 3, C_C = 2(D-2)/(D-3) -> 4.
"""
import sympy as sp

u, v, Y = sp.symbols('u v Y', positive=True)
Lu, Lv, LYs = sp.symbols('Lu Lv LYs')          # placeholders for log(u), log(v), log(Y) after differentiation
cA = sp.Symbol('cA')                          # arbitrary constant in A at D = 4
DIM = 4


class V:
    """Radial vector Dx_i * S."""

    def __init__(self, S):
        self.S = S


def d0(X):
    if isinstance(X, V):
        return V(d0(X.S))
    return u**2*sp.diff(X, u) + (u*Y - 2*u + 2*v)*sp.diff(X, Y)


def d0p(X):
    if isinstance(X, V):
        return V(d0p(X.S))
    return v**2*sp.diff(X, v) + (v*Y - 2*v + 2*u)*sp.diff(X, Y)


def grad(S):
    return V(2*u*v*sp.diff(S, Y))


def gradp(S):
    return V(-2*u*v*sp.diff(S, Y))


def div(X, Dval=DIM):
    S = X.S
    return (Dval - 1)*S + (2*Y + 2*(u - v)**2/(u*v))*sp.diff(S, Y)


def divp(X, Dval=DIM):
    return -div(X, Dval)


def lap(S, Dval=DIM):
    return div(grad(S), Dval)


def box(S, Dval=DIM):
    return -u**-2*d0(d0(S)) - (Dval - 2)*u**-1*d0(S) + u**-2*lap(S, Dval)


def tidy(e):
    """Simplify while keeping the expression differentiable (logs stay sympy logs)."""
    return sp.cancel(sp.expand(sp.expand_log(e, force=True)))


PREF = {'aa3': (u*v)**3, 'aa2s': (u*v)**2*(u**2 + v**2), 'aa2': (u*v)**2,
        'aa1s': (u*v)*(u**2 + v**2), 'aa1': u*v}


def row_expr(key, coef, xsym, lnaa_sym, Dval=DIM):
    """prefactor * Box^nb Lap^nl [coef] with coef a function of x = Y/4 (and lnaa = ln(u v)); H = 1."""
    pref, nb, nl = key
    g = sp.sympify(coef).subs(lnaa_sym, sp.log(u) + sp.log(v)).subs(xsym, Y/4)
    g = tidy(g)
    for _ in range(nl):
        g = tidy(lap(g, Dval))
    for _ in range(nb):
        g = tidy(box(g, Dval))
    return tidy(PREF[pref]*g)


def rows_expr(rows, xsym, lnaa_sym, Dval=DIM):
    tot = 0
    for k, c in rows.items():
        if sp.sympify(c) != 0:
            tot += row_expr(k, c, xsym, lnaa_sym, Dval)
    return tot


def canonical(expr, Dval=DIM):
    """Return dict with Phi_pp, Phi_ps, Phi_ss (functions of Y, logs as LYs = log Y, Lu, Lv) and the
    antisymmetric remainder; raises if expr/(uv)^{D/2-1} is not a homogeneous quartic in u, v."""
    Rr = sp.expand_log(sp.expand(expr/(u*v)**sp.Rational(Dval - 2, 2)), force=True)
    Rr = Rr.subs({sp.log(u): Lu, sp.log(v): Lv, sp.log(Y): LYs})
    Rr = sp.cancel(sp.together(sp.expand(Rr)))
    num, den = sp.fraction(Rr)
    if den.has(u) or den.has(v):
        raise ValueError('denominator depends on u, v: %s' % den)
    poly = sp.Poly(sp.expand(num), u, v)
    c = {}
    for (i, j), val in poly.terms():
        if i + j != 4:
            raise ValueError('not homogeneous of degree 4: monomial u^%d v^%d' % (i, j))
        c[(i, j)] = val
    g = lambda m: c.get(m, 0)
    css = (g((4, 0)) + g((0, 4)))/2
    cps = (g((3, 1)) + g((1, 3)))/2
    cpp = g((2, 2)) - 2*css
    anti = ((g((4, 0)) - g((0, 4)))/2, (g((3, 1)) - g((1, 3)))/2)
    simp = lambda e: sp.expand(sp.cancel(e/den))
    return {'pp': simp(cpp), 'ps': simp(cps), 'ss': simp(css),
            'anti': (simp(anti[0]), simp(anti[1]))}


def canon_diff(c1, c2):
    return {k: sp.expand(c1[k] - c2[k]) for k in ('pp', 'ps', 'ss')}


def is_zero_canon(c):
    return all(sp.simplify(c[k]) == 0 for k in ('pp', 'ps', 'ss'))


def canon_str(c, unit=''):
    def f(e):
        e = sp.expand(e)
        # ln x = ln(Y/4) = LYs - ln 4 ; write in terms of LYs only
        return sp.collect(e, [Lu, Lv, LYs])
    return f"Phi_pp = {f(c['pp'])};\n      Phi_ps = {f(c['ps'])};\n      Phi_ss = {f(c['ss'])}"


# ---------------------------------------------------------------- the nine terms of (62), D = 4
def nine_terms(P, Phi, Dval=DIM):
    """Unit brackets (no coefficients) of the nine terms of (62) for a propagator expression P
    (terms 1-4 use i Delta_A, 5-8 i Delta_B, 9 i Delta_C) and Phi = i Delta_cf."""
    Pt = P
    lapPhi = lap(Phi, Dval)
    t = {}
    # 1: d_i d'_i [P d_j d'_j Phi],  d_j d'_j Phi = -Lap Phi,  d_i d'_i S = -Lap S
    t[1] = -lap(Pt*(-lapPhi), Dval)
    # 2: d_0 d'_0 [P d_0 d'_0 Phi]
    d00 = d0(d0p(Phi))
    t[2] = d0(d0p(Pt*d00))
    # 3: d_i d'_0 [P d_i d'_0 Phi]
    g3 = grad(d0p(Phi))
    t[3] = div(V(d0p(Pt*g3.S)), Dval)
    # 4: d_0 d'_i [P d_0 d'_i Phi]
    g4 = gradp(d0(Phi))
    t[4] = d0(divp(V(Pt*g4.S), Dval))
    # 5: d_0 d'_0 [P d_i d'_i Phi]
    t[5] = d0(d0p(Pt*(-lapPhi)))
    # 6: d_i d'_0 [P d_0 d'_i Phi]
    t[6] = div(V(d0p(Pt*g4.S)), Dval)
    # 7: d_0 d'_i [P d_i d'_0 Phi]
    t[7] = d0(divp(V(Pt*g3.S), Dval))
    # 8: d_i d'_i [P d_0 d'_0 Phi]
    t[8] = -lap(Pt*d00, Dval)
    # 9: d_0 d'_0 [P d_0 d'_0 Phi]
    t[9] = t[2]
    return t


def direct_kernel(with_cA=False):
    """-iM~^2_3ptK / kappa^2 at D = 4, x != x', units N^2, split into normal and log parts:
         C_A T2[A] - T1[A] - T3[A] - T4[A] + T5[B] + T6[B] + T7[B] + T8[B] - C_C T9[C],
       C_A = 3, C_C = 4 (D = 4), definition sign of B (13) (T14 (2))."""
    Phi = 4*u*v/Y
    A_norm = 4/Y - 2*sp.log(Y/4) - 1 + (cA if with_cA else 0)
    A_log = 2*(sp.log(u) + sp.log(v))
    B = 4/Y
    CA_, CC_ = 3, 4

    def combo(PA, PB, PC):
        tA = nine_terms(PA, Phi) if PA != 0 else {k: 0 for k in range(1, 10)}
        tB = nine_terms(PB, Phi) if PB != 0 else {k: 0 for k in range(1, 10)}
        tC = nine_terms(PC, Phi) if PC != 0 else {k: 0 for k in range(1, 10)}
        return (CA_*tA[2] - tA[1] - tA[3] - tA[4] + tB[5] + tB[6] + tB[7] + tB[8] - CC_*tC[9])

    normal = combo(A_norm, B, B)
    log = combo(A_log, 0, 0)
    return normal, log


def box_matches_Bop(Dval=DIM):
    f = sp.Function('f')
    lhs = box(f(Y), Dval)
    rhs = (4*Y - Y**2)*sp.diff(f(Y), Y, 2) + Dval*(2 - Y)*sp.diff(f(Y), Y)
    return sp.simplify(lhs - rhs) == 0


def lap_matches_PQ(Dval=DIM):
    """Lap f(y) = p P f + s Q f with P = 4(y-2) d^2 + 2(D-1) d, Q = 4 d^2 (H = 1)."""
    f = sp.Function('f')
    lhs = lap(f(Y), Dval)
    fy, fyy = sp.diff(f(Y), Y), sp.diff(f(Y), Y, 2)
    rhs = u*v*(4*(Y - 2)*fyy + 2*(Dval - 1)*fy) + (u**2 + v**2)*4*fyy
    return sp.simplify(lhs - rhs) == 0
