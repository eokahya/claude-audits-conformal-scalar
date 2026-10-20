"""rows_D4.py -- T26 helper (sequential pass): the COMPLETE coefficient functions f_X(y) of the cross normal part at D = 4,
from the corrected rows of representation R2 (T20/T21 derived rows, as assembled by T22: t22_corrected_rows.py), evaluated on
the closed-form D = 4 propagators.

Why: the Totals of Tables XXI-XXXI (printed, and T22's corrected Totals in the same format) keep only the divergent powers,
the half-integer slot h0 y^(-D/2) and the D = 4 1/y slot.  At D = 4 the f_X may contain further non-analytic terms (y^0 ln y,
...), which the external operators map to nonlocal terms; they belong in Table X (same type as T08-1, T24-6).

Method.  The R2 row expressions (T22 engine DSL: X(y), F(y), Derivative, Iop(expr, n), powers of y) are evaluated with
      F = B = C = 4/y,  A = 4/y - 2 ln(y/4) - 1 + cA      (units N = H^2/(16 pi^2), H = 1; cA arbitrary),
D -> 4 in every coefficient, and I^n = sympy integrate without constants.  The constant ambiguity of I only adds polynomials
in y to f_X (no row multiplies an integral by a non-polynomial factor), whose images are polynomials: they cannot change
the non-analytic part.  Headers (T22, all tables): +C1 (1A), -C1 (2A), -C1 (7A), +C1 (B), -C2 (3A), +C3 (3C), +C4 (4A),
-C4 (4C), with C1..C4 = 4, 8, 4, 12 at D = 4.  -iM~^2|normal = + kappa kappa~ sum_X X[f_X] (T18-1, T20-1).
Units of f_X: N^2 = H^4/(4pi)^4 (the Table X unit without kappas); the paper's Totals are in H^4/pi^4 = 256 N^2.
"""
import sympy as sp
import t22_corrected_rows as cr
import t22_printed_inputs as pi_
from t22_engine import Xf, Ff, Af, Iop, y as yE, D as DE

Y = sp.Symbol('Y', positive=True)
cA = sp.Symbol('cA')
A4 = 4/Y - 2*sp.log(Y/4) - 1 + cA
F4 = 4/Y
PROP4 = {'A': A4, 'B': 4/Y, 'C': 4/Y}
HEAD4 = {"1A": 4, "2A": -4, "7A": -4, "B": 4, "3A": -8, "3C": 4, "4A": 12, "4C": -12}
OPS = list(pi_.OPERATORS)


def integ(f, n):
    for _ in range(n):
        f = sp.expand(sp.integrate(sp.expand(f), Y))
    return f


def ev4(expr, Xs):
    """Evaluate a T22 DSL row expression at D = 4 with X -> Xs (sympy expression in Y), F -> F4."""
    expr = sp.sympify(expr)
    if expr.is_Add:
        return sp.Add(*[ev4(a, Xs) for a in expr.args])
    if expr.is_Mul:
        r = sp.Integer(1)
        for a in expr.args:
            r = r*ev4(a, Xs)
        return sp.expand(r)
    if isinstance(expr, Iop):
        inner, n = expr.args
        return integ(ev4(inner, Xs), int(n))
    if isinstance(expr, sp.Derivative):
        n = sum(c for _, c in expr.variable_count)
        return sp.expand(sp.diff(ev4(expr.expr, Xs), Y, int(n)))
    if expr.func == Xf:
        return Xs
    if expr.func == Af:
        return A4
    if expr.func == Ff:
        return F4
    if expr == yE:
        return Y
    if expr.is_Pow and expr.base == yE:
        return Y**int(expr.exp)
    if expr.is_Pow and expr.exp.is_Integer and int(expr.exp) > 0 and expr.base.has(yE, Xf, Ff, Af, Iop):
        return sp.expand(ev4(expr.base, Xs)**int(expr.exp))
    if not expr.has(yE, Xf, Ff, Iop, Af):
        return sp.sympify(expr).subs(DE, 4)
    raise ValueError("cannot evaluate %s" % expr)


def r2_expressions():
    """{label: {op: DSL expression}} of the R2 rows (identical to t22_corrected_rows.build('R2'), as expressions)."""
    pr = cr.printed_label_rows(cr.TYPO_FIXED)
    out = {lab: dict(r) for lab, r in pr.items()}
    f3A, f4A = cr.rows_T21(cr.X)
    out["2A"] = {op: cr.from_list(v) for op, v in cr.up.ROWS_2A_DERIVED.items()}
    out["B"] = {op: cr.from_list(v) for op, v in cr.up.ROWS_B_CANONICAL.items()}
    out["3A"], out["3C"], out["4A"], out["4C"] = dict(f3A), dict(f3A), dict(f4A), dict(f4A)
    return out


def f_full_R2():
    """Complete f_X at D = 4 (units N^2), {op: sympy expression in Y}."""
    tot = {op: sp.Integer(0) for op in OPS}
    for lab, rr in r2_expressions().items():
        Xs = PROP4[pi_.prop_of(lab)]
        for op, e in rr.items():
            if e != 0:
                tot[op] = sp.expand(tot[op] + HEAD4[lab]*ev4(e, Xs))
    return {op: sp.expand(sp.expand_log(v, force=True)) for op, v in tot.items()}


def split(f):
    """Split f (units N^2) into the Totals format (negative powers of y, at D = 4) and the remainder.
    Returns (trunc, rem, coeffs), coeffs = {(k, m): c} for the monomials y^k ln(y)^m."""
    Lg = sp.Symbol('Lg')
    g = sp.expand(sp.expand_log(f, force=True).subs(sp.log(Y), Lg))
    poly = sp.Poly(sp.expand(g*Y**8), Y, Lg)
    co = {}
    for (k, m), c in poly.terms():
        co[(k - 8, m)] = co.get((k - 8, m), 0) + c
    trunc = sum(c*Y**k for (k, m), c in co.items() if k < 0 and m == 0)
    rem = sp.expand(f - trunc)
    return sp.expand(trunc), rem, co
