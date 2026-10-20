"""
canon.py -- T28 helper (sequential pass), copied unchanged from code/T27/canon.py: exact canonical form, at D = 4 and x != x', of a table of nonlocal rows, and
the two DIRECT kernels of Paper B (rescaled frame, definition sign of B (13)):
  * the kinetic 3-point kernel from the nine terms of B (62)            (per kappa^2),
  * the cross 3-point kernel from the twelve terms of B (104), both vertex orderings (per kappa kappa~).

Provenance (copied, not re-derived; T27 only re-uses it):
  * the calculus d0, d0p, grad, gradp, div, divp, lap, box, tidy, row_expr (with ln(aa') support), canonical, and the
    kinetic nine_terms / direct_kernel are copied from code/T24/canon.py (validated there, incl. a 45-digit
    explicit-coordinate test);
  * the cross part I_terms / TABLE104 / cross_kernel / direct kernel is copied from code/T26/canon.py (validated there by
    an explicit-coordinate brute force of the 24 terms).
  The self-tests box_matches_Bop() and lap_matches_PQ() are re-run by T28's check_08_sequential.py.

Canonical form.  For x != x' every symmetric kernel of this sector is uniquely
      (aa') H^8 [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],   p = a a',  s = a^2 + a'^2   (D = 4),
since a, a', y are independent coordinates of the pair (x, x').
Calculus (H = 1, D = 4): u = a, v = a', Y = y;  a = -1/eta,  y = u v (r^2 - (eta - eta')^2);
      d_0 = u^2 d_u + (u Y - 2u + 2v) d_Y ,  d'_0 = v^2 d_v + (v Y - 2v + 2u) d_Y ,  d_i S = Dx_i 2uv S_Y ,
      d_i (Dx_i S) = (D-1) S + [2Y + 2(u-v)^2/(uv)] S_Y ,  Box = -u^-2 d_0^2 - (D-2) u^-1 d_0 + u^-2 Lap  (B (55)).
Units: propagators in units N = H^2/(16 pi^2), kernels in N^2 = H^4/(4pi)^4.  D = 4 propagators: F = B = C = 4/y,
      A = 4/y - 2 ln(y/4) - 1 (+ arbitrary constant), k ln(aa') = 2 ln(aa'), i Delta_cf = (aa') F = 4uv/Y.
"""
import sympy as sp

u, v, Y = sp.symbols('u v Y', positive=True)
Lu, Lv, LYs = sp.symbols('Lu Lv LYs')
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


PREF = {'aa3': (u*v)**3, 'aa2s': (u*v)**2*(u**2 + v**2), 'aa2': (u*v)**2, 'aa1s': (u*v)*(u**2 + v**2), 'aa1': u*v}


def row_expr(key, coef, xsym, lnaa_sym=None):
    """prefactor * Box^nb Lap^nl [coef], coef a function of x = Y/4 (and lnaa = ln(u v)); H = 1."""
    pref, nb, nl = key
    g = sp.sympify(coef)
    if lnaa_sym is not None:
        g = g.subs(lnaa_sym, sp.log(u) + sp.log(v))
    g = tidy(g.subs(xsym, Y/4))
    for _ in range(nl):
        g = tidy(lap(g))
    for _ in range(nb):
        g = tidy(box(g))
    return tidy(PREF[pref]*g)


def rows_expr(rows, xsym, lnaa_sym=None):
    tot = 0
    for k, c in rows.items():
        if sp.sympify(c) != 0:
            tot += row_expr(k, c, xsym, lnaa_sym)
    return tot


def canonical(expr, Dval=DIM):
    """dict with Phi_pp, Phi_ps, Phi_ss (functions of Y; logs as LYs, Lu, Lv) and the antisymmetric remainder."""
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


def canon_add(c1, c2, w2=1):
    return {k: sp.expand(c1[k] + w2*c2[k]) for k in ('pp', 'ps', 'ss')}


def canon_diff(c1, c2):
    return {k: sp.expand(c1[k] - c2[k]) for k in ('pp', 'ps', 'ss')}


def is_zero_canon(c):
    return all(sp.simplify(c[k]) == 0 for k in ('pp', 'ps', 'ss'))


def canon_str(c):
    return "Phi_pp = %s;  Phi_ps = %s;  Phi_ss = %s" % tuple(sp.factor(c[k]) for k in ('pp', 'ps', 'ss'))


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


# --------------------------------------------------------------- kinetic: the nine terms of B (62)  (from T24)
def nine_terms(P, Phi, Dval=DIM):
    lapPhi = lap(Phi, Dval)
    t = {}
    t[1] = -lap(P*(-lapPhi), Dval)
    d00 = d0(d0p(Phi))
    t[2] = d0(d0p(P*d00))
    g3 = grad(d0p(Phi))
    t[3] = div(V(d0p(P*g3.S)), Dval)
    g4 = gradp(d0(Phi))
    t[4] = d0(divp(V(P*g4.S), Dval))
    t[5] = d0(d0p(P*(-lapPhi)))
    t[6] = div(V(d0p(P*g4.S)), Dval)
    t[7] = d0(divp(V(P*g3.S), Dval))
    t[8] = -lap(P*d00, Dval)
    t[9] = t[2]
    return t


def kinetic_direct_kernel():
    """(normal, log) parts of -iM~^2_3ptK / kappa^2 at D = 4, x != x', units N^2:
       C_A T2[A] - T1[A] - T3[A] - T4[A] + T5[B] + T6[B] + T7[B] + T8[B] - C_C T9[C], C_A = 3, C_C = 4."""
    Phi = 4*u*v/Y
    A_norm = 4/Y - 2*sp.log(Y/4) - 1
    A_log = 2*(sp.log(u) + sp.log(v))
    Bp = 4/Y

    def combo(PA, PB, PC):
        z = {k: 0 for k in range(1, 10)}
        tA = nine_terms(PA, Phi) if PA != 0 else z
        tB = nine_terms(PB, Phi) if PB != 0 else z
        tC = nine_terms(PC, Phi) if PC != 0 else z
        return 3*tA[2] - tA[1] - tA[3] - tA[4] + tB[5] + tB[6] + tB[7] + tB[8] - 4*tC[9]

    return combo(A_norm, Bp, Bp), combo(A_log, 0, 0)


# ---------------------------------------------------------------- cross: the twelve terms of B (104)  (from T26)
C1, C2, C3, C4 = 4, 8, 4, 12          # B (105) at D = 4
DX2 = Y/(u*v) + (u - v)**2/(u*v)**2
TABLE104 = {('I1', 'A'): C1, ('I2', 'A'): -C1, ('I3', 'A'): -C2, ('I3', 'C'): C3,
            ('I4', 'A'): C4, ('I4', 'C'): -C4, ('I6', 'B'): C1, ('I5', 'B'): C1, ('I7', 'A'): -C1}


def I_terms(P, Phi):
    t = {}
    lapP = lap(P)
    gp = gradp(Phi).S
    g = grad(Phi).S
    gP = grad(P).S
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
    hess = 2*u*v*sp.diff(P, Y) + DX2*4*u**2*v**2*sp.diff(P, Y, 2)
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


def cross_direct_kernel():
    """(normal, log) parts of -iM~^2_3pt,cross / (kappa kappa~) at D = 4, x != x', units N^2."""
    Phi = 4*u*v/Y
    A_norm = 4/Y - 2*sp.log(Y/4) - 1
    A_log = 2*(sp.log(u) + sp.log(v))
    return cross_kernel(A_norm, 4/Y, 4/Y, Phi), cross_kernel(A_log, 0, 0, Phi)
