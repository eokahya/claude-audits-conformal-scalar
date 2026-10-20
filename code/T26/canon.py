"""canon.py -- T26 helper (sequential pass): exact canonical form, at D = 4 and x != x', of
  (i)  any table of rows 'astructure * H^hp Box^nBox Lap^nLap [g(x)]' (Table X, Table II, or X[f_X]),
  (ii) the cross 3-point kernel computed DIRECTLY from the twelve terms of Paper B (104) in both vertex orderings
       (normal part with the D = 4 propagators A, B, C; logarithm part k ln(aa')), per prefactor kappa kappa~ (T18-1),
       definition sign of B (13) (T20-1: + kappa kappa~).

Provenance.  The calculus (d0, d0p, grad, gradp, div, divp, lap, box, tidy, canonical) is copied from code/T24/canon.py
(written and validated there: Box f(y) = Bop f, Lap f(y) = p P f + s Q f, and a 45-digit explicit-coordinate test of the
kinetic kernel).  Here it is re-validated by box_matches_Bop(), lap_matches_PQ() and by the explicit-coordinate brute force
of check_06_direct_kernel.py.  The cross kernel (I_terms, TABLE104, cross_kernel) is new.

Canonical form.  For x != x' every symmetric kernel of this sector is uniquely
      (aa')^{D/2-1} H^8 [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],   p = a a',  s = a^2 + a'^2,
since a, a', y are independent coordinates of the pair (x, x').  Comparing kernels = comparing three functions of y.

Calculus (H = 1, D = 4).  u = a, v = a', Y = y; conformal coordinates a = -1/eta, y = u v (r^2 - (eta - eta')^2):
      d_0  = u^2 d_u + (u Y - 2u + 2v) d_Y ,      d'_0 = v^2 d_v + (v Y - 2v + 2u) d_Y ,
      d_i S = Dx_i * 2uv S_Y (radial vector V),   d'_i S = -d_i S,
      d_i (Dx_i S) = (D-1) S + [2Y + 2(u-v)^2/(uv)] S_Y   (|Dx|^2 = Y/(uv) + (u-v)^2/(uv)^2),
      Lap = d_i d_i ,   Box = -u^-2 d_0^2 - (D-2) u^-1 d_0 + u^-2 Lap   (Paper B (55)).
Units: propagators in units N = H^2/(16 pi^2), so kernels are in units N^2 = H^4/(4pi)^4 (the Table X unit without kappas).
D = 4 propagators (units N):  F = B = C = 4/y (the series of (47), (48) vanish at D = 4);
      A = 4/y - 2 ln(y/4) - 1 + cA (cA arbitrary: drops out);  k ln(aa') = 2 ln(aa') (k = H^2/(8 pi^2) = 2N);
      i Delta_cf = (aa') F = 4 u v / y (the flat rescaled propagator 1/(4 pi^2 Dx^2) in units N).
"""
import sympy as sp

u, v, Y = sp.symbols('u v Y', positive=True)
Lu, Lv, LYs = sp.symbols('Lu Lv LYs')
cA = sp.Symbol('cA')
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
    return sp.cancel(sp.expand(sp.expand_log(e, force=True)))


PREF = {'p3': (u*v)**3, 'p2s': (u*v)**2*(u**2 + v**2), 'p2': (u*v)**2, 'p1s': (u*v)*(u**2 + v**2), 'p1': u*v}


def row_expr(key, coef, xsym):
    """astructure * Box^nb Lap^nl [coef], coef a function of x = Y/4; H = 1."""
    pref, nb, nl = key
    g = tidy(sp.sympify(coef).subs(xsym, Y/4))
    for _ in range(nl):
        g = tidy(lap(g))
    for _ in range(nb):
        g = tidy(box(g))
    return tidy(PREF[pref]*g)


def rows_expr(rows, xsym):
    tot = 0
    for k, c in rows.items():
        if sp.sympify(c) != 0:
            tot += row_expr(k, c, xsym)
    return tot


def canonical(expr, Dval=DIM):
    """dict with Phi_pp, Phi_ps, Phi_ss (functions of Y; logs as LYs = log Y, Lu, Lv) and the antisymmetric remainder."""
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
    return {'pp': simp(cpp), 'ps': simp(cps), 'ss': simp(css), 'anti': (simp(anti[0]), simp(anti[1]))}


def canon_rows(rows, xsym):
    return canonical(rows_expr(rows, xsym))


def canon_diff(c1, c2):
    return {k: sp.expand(c1[k] - c2[k]) for k in ('pp', 'ps', 'ss')}


def is_zero_canon(c):
    return all(sp.simplify(c[k]) == 0 for k in ('pp', 'ps', 'ss'))


def canon_str(c):
    return "Phi_pp = %s;  Phi_ps = %s;  Phi_ss = %s" % tuple(sp.factor(c[k]) for k in ('pp', 'ps', 'ss'))


# ---------------------------------------------------------------- the cross kernel of B (104), D = 4
C1, C2, C3, C4 = 4, 8, 4, 12          # B (105) at D = 4: 4, 4(D-2)/(D-3), 4/(D-3), 4(D-1)/(D-3)
DX2 = Y/(u*v) + (u - v)**2/(u*v)**2   # |Dx|^2 (H = 1)

# (invariant, propagator) -> coefficient (T18 printed_targets T104_3K, confirmed in T18; same table for the K3 mirror)
TABLE104 = {('I1', 'A'): C1, ('I2', 'A'): -C1, ('I3', 'A'): -C2, ('I3', 'C'): C3,
            ('I4', 'A'): C4, ('I4', 'C'): -C4, ('I6', 'B'): C1, ('I5', 'B'): C1, ('I7', 'A'): -C1}


def I_terms(P, Phi):
    """The seven invariants (T18's formal-vector language) in the 3K ordering (conformal vertex at x: outer and inner
    derivatives at x' act on everything / on i Delta_cf, two derivatives at x on the graviton function P) and in the K3
    mirror ordering:
      I1 d'_i[d'_i Phi Lap P]   I2 d'_i[d'_i Phi d_0^2 P]   I3 d'_0[d'_0 Phi Lap P]   I4 d'_0[d'_0 Phi d_0^2 P]
      I5 d'_i[d'_0 Phi d_0 d_i P]   I6 d'_0[d'_i Phi d_0 d_i P]   I7 d'_i[d'_j Phi d_i d_j P]   (K3: primes exchanged)."""
    t = {}
    lapP = lap(P)
    gp = gradp(Phi).S          # d'_i Phi = Dx_i gp
    g = grad(Phi).S            # d_i Phi  = Dx_i g
    gP = grad(P).S             # d_i P = Dx_i gP,  d'_i P = -Dx_i gP
    t[('3K', 'I1')] = divp(V(gp*lapP))
    t[('K3', 'I1')] = div(V(g*lapP))
    t[('3K', 'I2')] = divp(V(gp*d0(d0(P))))
    t[('K3', 'I2')] = div(V(g*d0p(d0p(P))))
    t[('3K', 'I3')] = d0p(d0p(Phi)*lapP)
    t[('K3', 'I3')] = d0(d0(Phi)*lapP)
    t[('3K', 'I4')] = d0p(d0p(Phi)*d0(d0(P)))
    t[('K3', 'I4')] = d0(d0(Phi)*d0p(d0p(P)))
    t[('3K', 'I5')] = divp(V(d0p(Phi)*d0(gP)))
    t[('K3', 'I5')] = div(V(d0(Phi)*d0p(-gP)))
    t[('3K', 'I6')] = d0p(DX2*gp*d0(gP))
    t[('K3', 'I6')] = d0(DX2*g*d0p(-gP))
    hess = 2*u*v*sp.diff(P, Y) + DX2*4*u**2*v**2*sp.diff(P, Y, 2)   # (d_i d_j P) Dx_j = Dx_i hess (= d'_i d'_j P Dx_j)
    t[('3K', 'I7')] = divp(V(gp*hess))
    t[('K3', 'I7')] = div(V(g*hess))
    return t


def cross_kernel(PA, PB, PC, Phi):
    tt = {lab: (I_terms(P, Phi) if P != 0 else None) for lab, P in (('A', PA), ('B', PB), ('C', PC))}
    tot = 0
    for (inv, prop), c in TABLE104.items():
        if tt[prop] is not None:
            tot += c*(tt[prop][('3K', inv)] + tt[prop][('K3', inv)])
    return tot


PHI_CF = 4*u*v/Y
A_NORM = 4/Y - 2*sp.log(Y/4) - 1 + cA
A_LOG = 2*(sp.log(u) + sp.log(v))
B_D4 = 4/Y
C_D4 = 4/Y


def direct_kernel():
    """(normal, log) parts of -iM~^2_3pt,cross/(kappa kappa~) at D = 4, x != x', units N^2 (H = 1)."""
    return cross_kernel(A_NORM, B_D4, C_D4, PHI_CF), cross_kernel(A_LOG, 0, 0, PHI_CF)


def box_matches_Bop(Dval=DIM):
    f = sp.Function('f')
    lhs = box(f(Y), Dval)
    rhs = (4*Y - Y**2)*sp.diff(f(Y), Y, 2) + Dval*(2 - Y)*sp.diff(f(Y), Y)
    return sp.simplify(lhs - rhs) == 0


def lap_matches_PQ(Dval=DIM):
    f = sp.Function('f')
    lhs = lap(f(Y), Dval)
    fy, fyy = sp.diff(f(Y), Y), sp.diff(f(Y), Y, 2)
    rhs = u*v*(4*(Y - 2)*fyy + 2*(Dval - 1)*fy) + (u**2 + v**2)*4*fyy
    return sp.simplify(lhs - rhs) == 0
