"""g04rows.py -- the row sets of Tables XXI-XXXI used by G04, evaluated as exact power sums.

Paper B = arXiv:1704.05880v3.  A row set is {label: {op: sympy expression}} in the symbols of g04sym.py; to_PS()
evaluates an expression for generic powers X = y^qX, A = y^qA (for Af), F = y^pF and fixed D, returning a g04lib.PS.

Row sets
  printed(variant)   the printed rows (g04_printed_rows.py = T22 transcription, spot-checked by G04 on fresh renders),
                     with the reading switches of that file (VARIANT_DEFAULTS = literal print; TYPO_FIXED = the
                     ledger's typo readings T20-2, T21-3: XXVIII 4C C'', XXVIII header -C1 f(2A) and -C2 f(3A),
                     XXX +C4 f_eps3(4A) restored, XXXI I^3[F X^(3)]).
  ledger()           OUR corrected rows, representation R2 of T22 (the rows behind T22's corrected Totals and
                     T26's corrected Table X):
                       (1A), (7A): printed (confirmed by T20);
                       (2A): T20 derived rows (ledger T20-3);      (B): T20 canonical rows (ledger T20-4);
                       (3A), (3C), (4A), (4C): T21 derived rows T21:R34 / T21:R56 (ledger T21-1, T21-2);
                     with the corrected headers +C1 (1A), -C1 (2A), -C1 (7A), +C1 (B), -C2 (3A), +C3 (3C), +C4 (4A),
                     -C4 (4C) for EVERY operator, and overall -iM~^2|normal = + kappa kappa~ sum_X X[f_X] (T18-1, T20-1).
  minimal()          the printed rows with the ledger's minimal fixes of T20-3 and T20-4 (SIMPLE_CORR: eps1, gamma1 of
                     (2A) and (B)), typo readings as TYPO_FIXED; labels 3, 4 left printed (T21 says no small fix exists).
Headers
  headers_printed(variant) -> {op: {label: coefficient}} from the printed header lines (C1..C4 of (105) inserted);
  headers_ledger()          -> the corrected pattern above.
"""
from fractions import Fraction as Fr
import sympy as sp
from g04sym import Xf, Ff, Af, Iop, y, D
import g04_printed_rows as PR
import g04_upstream_T20 as UP
import g04lib as L

R = sp.Rational
X = Xf(y)
F = Ff(y)
TYPO_FIXED = {"XXIV_B": "printed", "XXVIII_4C": "corrected", "XXVIII_B": "plus", "XXVIII_hdr": "regular",
              "XXX_4A": "added", "XXXI_4A": "corrected", "XXXI_hdr": "zeta4A"}
HEAD_LEDGER = {"1A": "C1", "2A": "-C1", "7A": "-C1", "B": "C1", "3A": "-C2", "3C": "C3", "4A": "C4", "4C": "-C4"}


# ------------------------------------------------------------------------------------------- evaluation
def to_PS(expr, Xps, Aps, Fps, Dval):
    """evaluate a row expression to a PS (exact), with X -> Xps, Af -> Aps, F -> Fps, D -> Dval."""
    expr = sp.sympify(expr)
    if expr.is_Add:
        r = L.PS()
        for a in expr.args:
            r = r + to_PS(a, Xps, Aps, Fps, Dval)
        return r
    if expr.is_Mul:
        r = L.ypoly(1)
        for a in expr.args:
            r = r * to_PS(a, Xps, Aps, Fps, Dval)
        return r
    if isinstance(expr, Iop):
        inner, n = expr.args
        return to_PS(inner, Xps, Aps, Fps, Dval).I(int(n))
    if isinstance(expr, sp.Derivative):
        n = sum(c for v, c in expr.variable_count)
        return to_PS(expr.expr, Xps, Aps, Fps, Dval).d(int(n))
    if expr.func == Xf:
        return Xps
    if expr.func == Af:
        return Aps
    if expr.func == Ff:
        return Fps
    if expr == y:
        return L.PS.mono(1)
    if expr.is_Pow and expr.base == y:
        return L.PS.mono(int(expr.exp))
    if expr.is_Pow and expr.exp.is_Integer and int(expr.exp) > 0 and expr.has(y, Xf, Ff, Af, Iop):
        b = to_PS(expr.base, Xps, Aps, Fps, Dval)
        r = L.ypoly(1)
        for _ in range(int(expr.exp)):
            r = r * b
        return r
    if not expr.has(y, Xf, Ff, Af, Iop):
        v = sp.nsimplify(expr.subs(D, Dval))
        assert v.is_Rational, expr
        return L.ypoly(Fr(int(v.p), int(v.q)))
    raise ValueError('cannot evaluate %s' % expr)


def Cvals(Dval):
    C1, C2, C3, C4 = L.C105(Dval)
    return {"C1": C1, "C2": C2, "C3": C3, "C4": C4}


# ------------------------------------------------------------------------------------------- printed
def printed(variant=None):
    v = dict(PR.VARIANT_DEFAULTS)
    v.update(variant or {})
    rw = PR.rows(v)
    out = {}
    for op in PR.OPERATORS:
        for lab, e in rw[op].items():
            if lab == "delta4A":
                continue
            out.setdefault(lab, {})[op] = e
    return out


def headers_printed(variant, Dval):
    v = dict(PR.VARIANT_DEFAULTS)
    v.update(variant or {})
    H = PR.headers(v)
    subs = {PR.C1: L.C105(Dval)[0], PR.C2: L.C105(Dval)[1], PR.C3: L.C105(Dval)[2], PR.C4: L.C105(Dval)[3]}
    out = {}
    for op, lst in H.items():
        for coef, lab in lst:
            if lab == "delta4A":
                lab = "delta4A"
            c = sp.nsimplify(sp.sympify(coef).subs({k: sp.Rational(val.numerator, val.denominator) for k, val in subs.items()}))
            out.setdefault(op, {})[lab] = out.get(op, {}).get(lab, Fr(0)) + Fr(int(c.p), int(c.q))
    return out


def headers_ledger(Dval):
    cv = Cvals(Dval)
    out = {}
    for op in L.OPS11:
        out[op] = {}
        for lab, s in HEAD_LEDGER.items():
            sg = -1 if s.startswith('-') else 1
            out[op][lab] = sg * cv[s.lstrip('-')]
    return out


# ------------------------------------------------------------------------------------------- ledger rows (R2)
def d(g, n=1):
    return sp.Derivative(g, (y, n)) if n else g


def I(g, n=1):
    return Iop(g, n) if n else g


def from_list(lst, XX=X):
    """T20 row list (coef, l, n, j, k, m, X) -> coef y^l I^n[y^j F^(k) X^(m)]."""
    e = 0
    for (c, l, n, j, k, m, Xn) in lst:
        e += sp.sympify(c, locals={"D": D}) * y**l * I(y**j * d(F, k) * d(XX, m), n)
    return e


def boxhat(g):
    return (4 * y - y**2) * d(g, 2) + D * (2 - y) * d(g)


def rows_T21(XX=X):
    """T21 derived rows (T21:R34 -> label 3, T21:R56 -> label 4), as in the ledger entries T21-1, T21-2; the
    label-4 gamma1, gamma2 rows (given in T21.tex eq. (T21:R56), not spelled out in the ledger text) follow T22's
    DSL port (code/T22/corrected_rows.py rows_T21, which T22 found identical to T21's own code)."""
    Fp, Xp, Xpp, Xppp = d(F), d(XX), d(XX, 2), d(XX, 3)
    K1, K2, Lr, K3 = I(Fp * Xp), I(Fp * Xpp, 2), I(Fp * Xpp), I(Fp * Xpp, 3)
    J2, J3, N1 = I(F * Xpp, 2), I(F * Xppp, 3), I(F * Xpp)
    Z = boxhat(XX)
    w = Fp * Xpp
    f3 = {}
    f3["beta2"] = -2 * (D - 1) * K1
    f3["gamma1"] = (4 * (D - 1)**2 * K1 - 8 * (D - 1) * Fp * Xp - 4 * (D - 1) * (D + 4) * Lr
                    - 16 * (D + 1) * (y - 2) * w)
    f3["gamma2"] = (R(1, 2) * (D - 2) * (D - 1) * (D + 2) * K1 + (D - 1) * (D + 2) * K2
                    - (D - 1) * (D + 2) * (y - 2) * Lr - 2 * (D - 1) * (y - 2) * Fp * Xp
                    - 2 * (D - 1) * (y - 2)**2 * w - 8 * (D + 3) * w)
    f3["gamma3"] = 4 * (D - 1) * y * Fp * Xp
    f3["delta"] = J3 - J2
    f3["eps1"] = 4 * (D - 1) * K1 - 2 * (D - 1) * I(K1) + R(1, 2) * (D - 1) * (D - 2) * J3
    f3["eps2"] = R(1, 4) * D * (D - 2) * J2 - D * K3 - 2 * (y - 2) * K2
    f3["eps3"] = R(1, 2) * (D - 2) * y * I(F * Xppp, 2)
    f3["zeta"] = 2 * (J2 - J3) - R(1, 4) * (D - 2) * I(J3)
    f4 = dict(f3)
    f4["beta1"] = 2 * F * Z + 2 * (D - 2) * (y - 2) * K1
    f4["beta2"] = -2 * K1
    f4["gamma1"] = (f3["gamma1"] - R(1, 2) * D * (D - 2) * F * Z + (D + 2) * (y - 2) * F * d(Z)
                    + 2 * y * (y - 4) * d(F * d(Z))
                    - (D - 2) * (R(1, 2) * (D**2 - 4 * D - 4) * (y - 2) * K1 + 4 * (D - 1) * K1
                                 + R(1, 2) * (D - 2) * (D + 2) * (y - 2) * N1
                                 + (D - 2) * (y**2 - 4 * y + 8) * F * Xpp - 2 * (y - 2)**2 * Fp * Xp))
    f4["gamma2"] = (f3["gamma2"] - (D - 2) * F * d(Z)
                    - (D - 2) * (R(1, 2) * (D + 4) * (D - 2) * (K1 + N1) + 2 * (D - 2) * (y - 2) * F * Xpp
                                 - 2 * (y - 2) * Fp * Xp))
    f4["gamma3"] = 4 * y * Fp * Xp
    f4["eps1"] = f3["eps1"] - (D - 2) * (4 * K1 - 2 * I(K1))
    f4["eps2"] = f3["eps2"] - F * Z + I(F * d(Z)) - (D - 2) * ((y - 2) * K1 - I(K1))
    return f3, f4


def ledger():
    pr = printed(TYPO_FIXED)
    out = {"1A": pr["1A"], "7A": pr["7A"]}
    out["2A"] = {op: from_list(v) for op, v in UP.ROWS_2A_DERIVED.items()}
    out["B"] = {op: from_list(v) for op, v in UP.ROWS_B_CANONICAL.items()}
    f3, f4 = rows_T21(X)
    out["3A"], out["3C"], out["4A"], out["4C"] = dict(f3), dict(f3), dict(f4), dict(f4)
    return out


def minimal():
    pr = printed(TYPO_FIXED)
    out = {k: dict(v) for k, v in pr.items()}
    for key, lst in UP.SIMPLE_CORR.items():
        lab, op = key.split("|")
        out[lab][op] = out[lab].get(op, 0) + from_list(lst)
    return out


# ------------------------------------------------------------------------------------------- group evaluation
def group_rows_PS(rows, heads, label, Dval, qX, qA, pF):
    """{op: PS} = sum over ops of h[op][label] * f_op(label), evaluated with X = y^qX (Af = y^qA), F = y^pF."""
    Xps, Aps, Fps = L.PS.mono(qX), L.PS.mono(qA), L.PS.mono(pF)
    out = {}
    for op, e in rows.get(label, {}).items():
        h = heads.get(op, {}).get(label, Fr(0))
        if h == 0 or e == 0:
            continue
        out[op] = to_PS(e, Xps, Aps, Fps, Dval) * h
    return out
