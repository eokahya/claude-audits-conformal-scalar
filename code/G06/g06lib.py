"""
g06lib.py -- helpers for G06 (short-distance / flat-space limit test).

Written for G06; shares no code with the T-tasks or with G01-G05.

Contents
--------
1. y-calculus at D = 4 for the external operators of A Table IV, B Tables VI, X
   and C Tables II, III.  A table row is
        c * (aa')^alpha (a^2+a'^2)^beta  H^h  Lap^n  Box^m  [ f(x) ],   x = y/4,
   with the operators acting on f only (prefactors outside).  For a function of y
   (de Sitter, conformal coordinates, D = 4):
        Box f(y)  = H^2 Lbox f,     Lbox = (4y - y^2) d_y^2 + 4(2 - y) d_y
        Lap f(y)  = (aa') H^2 (P + u Q) f,   P = 4(y-2) d_y^2 + 6 d_y,  Q = 4 d_y^2,
        u = (a^2+a'^2)/(aa')
   (both identities are verified in explicit coordinates by check_G06c_ycalc.py;
   Lap commutes with Box and u does not depend on the spatial coordinates).
   Hence every row equals  U' (aa')^3 H^{4+h+2m+2n} * Psi_row(y,u)  with
        Psi_row = c * u^beta * (P+uQ)^n Lbox^m f,
   provided alpha + beta + n = 3 (asserted).  For a dimensionally consistent row
   h + 2m + 2n = 4, so the kernel is  U' (aa')^3 H^8 Psi(y,u),  U' = coupling/(4 pi)^4.

2. Flat (short-distance) limit.  With a = a0/(1 - a0 H tau) one has, as H -> 0 at
   fixed conformal coordinates,  y = aa' H^2 Dx^2 = O(H^2)  and
   w = u - 2 = (a-a')^2/(aa') = aa' H^2 Deta^2 = O(H^2).
   So the H^0 part of the kernel is  U' (aa')^3 H^8 * [eps^-4 coefficient of
   Psi(eps*Y, 2 + eps*w)]  (H^2 ~ eps), i.e. the part of Psi homogeneous of degree
   -4 in (y, w).  More singular orders (eps^-5, ...) and log(eps) terms at order
   eps^-4 must vanish for a finite, H-independent flat limit; any w dependence of
   the eps^-4 part is a Lorentz-violating (Deta^2/Dx^2 dependent) flat kernel.
   The flat cross kernel derived in check_G06a_flat.py is
        -4 kappa kappa~ d^2(dG.dG) = -6144 kappa kappa~ /((4pi)^4 aa' Dx^8)
   i.e. Psi_lead = -6144 / y^4  in units kappa kappa~ H^4/(4pi)^4.
"""
import sympy as sp

y, u, w, eps, Y = sp.symbols('y u w epsilon Y', positive=True)
lp = sp.Symbol('lnaap')        # ln(aa'), a constant for the y-calculus
leps = sp.Symbol('lneps')      # stands for ln(eps)

# basis functions of the tables, x = y/4
lnx = sp.log(y / 4)
Lf = lnx / (y / 4)             # ln x / x
Wf = 1 / (y / 4)               # 1/x
W2 = Wf**2                     # 1/x^2


def Lbox(f):
    return sp.expand((4 * y - y**2) * sp.diff(f, y, 2) + 4 * (2 - y) * sp.diff(f, y))


def Nab(f):
    """(P + u Q) f : Lap f(y) / (aa' H^2) at D = 4."""
    return sp.expand(4 * (y - 2) * sp.diff(f, y, 2) + 6 * sp.diff(f, y) + u * 4 * sp.diff(f, y, 2))


def row_psi(op, f):
    """op = (alpha, beta, n, m, h); returns (Psi_row, extra H power)."""
    alpha, beta, n, m, h = op
    assert alpha + beta + n == 3, op
    g = f
    for _ in range(m):
        g = Lbox(g)
    for _ in range(n):
        g = Nab(g)
    extra = h + 2 * m + 2 * n - 4          # 0 for a dimensionally consistent row
    return sp.expand(u**beta * g), extra


def table_psi(rows):
    """rows: list of (label, op, coefficient expression in Lf, Wf, W2, lnx, lp).
    Returns Psi (dimensionally consistent rows) and a list of extra-H rows."""
    tot = 0
    extra_rows = []
    for lab, op, c in rows:
        p, extra = row_psi(op, c)
        if extra == 0:
            tot += p
        else:
            extra_rows.append((lab, extra, p))
    return sp.expand(tot), extra_rows


def laurent_eps(expr):
    """Substitute y -> eps*Y, u -> 2 + eps*w, ln(eps) -> leps; return dict power -> coeff."""
    e = expr.subs({u: 2 + eps * w}).subs(y, eps * Y)
    e = sp.expand(sp.expand_log(e, force=True))
    e = e.subs(sp.log(eps), leps)
    e = sp.expand(e)
    d = sp.collect(e, eps, evaluate=False)
    out = {}
    for k, v in d.items():
        if k == 1:
            pw = 0
        else:
            b, ex = k.as_base_exp()
            assert b == eps, k
            pw = int(ex)
        out[pw] = sp.simplify(v)
    return out


def flat_part(expr):
    """Returns (most singular power, eps^-4 coefficient as function of Y, w, leps)."""
    d = laurent_eps(expr)
    nz = [k for k, v in d.items() if sp.simplify(v) != 0]
    mn = min(nz) if nz else None
    lead = sp.expand(d.get(-4, 0))
    return mn, lead, d


def describe_lead(lead):
    """Split the eps^-4 coefficient into Lorentz-invariant A/Y^4, w-dependent part and log(eps) part."""
    lead = sp.expand(lead)
    logpart = sp.expand(lead.coeff(leps))
    rest = sp.expand(lead - logpart * leps)
    w0 = sp.expand(rest.subs(w, 0))
    wdep = sp.expand(rest - w0)
    A = sp.simplify(w0 * Y**4)
    return A, sp.simplify(wdep), sp.simplify(logpart)


def leading_row_sum(rows):
    """Naive sum at a=a' of the ln x/x coefficients of the rows (aa')^3 Box^3/H^2 and
    (aa')^2 sigma Box^3/H^2 (the latter counted twice, sigma -> 2 (aa'))."""
    s = 0
    for lab, op, c in rows:
        if op in [(3, 0, 0, 3, -2), (2, 1, 0, 3, -2)]:
            cc = sp.expand(sp.expand_log(c * y / 4, force=True)).coeff(sp.log(y))   # coeff. of ln x / x
            assert not cc.has(y), (lab, cc)
            s += cc * (1 if op[1] == 0 else 2)
    return sp.nsimplify(s)
