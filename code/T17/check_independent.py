"""check_independent.py -- second, independent evaluation of the T17 targets (no use of engine.py).

Purpose
    Recompute the coefficients of (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2} and the two pieces of the D=4
    1/y slot for every kinetic coefficient function, by a different method from derived.py:
      * the propagators (32), (46)-(48) are re-transcribed here as plain sympy expressions in y with
        symbolic exponents (overall H^{D-2}/(4 pi)^{D/2} set to 1, Gamma functions kept explicit),
        truncated at n <= NT;
      * d/dy by the power rule, I[.] term by term, y^p -> y^{p+1}/(p+1);
      * functions are dicts {symbolic exponent: sympy coefficient} (no field arithmetic); slot
        coefficients are simplified with gammasimp at the end;
      * the table rows are re-typed here from the page images (not imported from printed_inputs.py).
    The result is compared with derived.assemble for both signs of C_C.

Equations checked: Paper B Tables XI-XX (rows -> Totals), with (32), (46)-(48), (63).
Expected result: 'ALL AGREE: True'.  Runtime: see expected_output.
"""
import sympy as sp

D = sp.Symbol("D")
P = sp.Symbol("P")              # pi cot(pi D/2)
y = sp.Symbol("y", positive=True)
NT = 5
G = sp.gamma


class S:
    """Finite sum  sum_p c_p y^p  with symbolic exponents p (expanded sympy expressions in D) and
    sympy coefficients (Gamma functions kept unevaluated until the end)."""

    def __init__(self, t=None):
        self.t = {}
        for p, c in (t or {}).items():
            p = sp.expand(p)
            self.t[p] = self.t.get(p, 0) + c

    @staticmethod
    def lift(o):
        if isinstance(o, S):
            return o
        o = sp.sympify(o)
        if o.has(y):
            pl = sp.Poly(o, y)
            return S({sp.Integer(k[0]): c for k, c in pl.terms()})
        return S({sp.Integer(0): o})

    def __add__(self, o):
        o = S.lift(o)
        r = dict(self.t)
        for p, c in o.t.items():
            r[p] = r.get(p, 0) + c
        return S(r)

    __radd__ = __add__

    def __neg__(self):
        return S({p: -c for p, c in self.t.items()})

    def __sub__(self, o):
        return self + (-S.lift(o))

    def __rsub__(self, o):
        return S.lift(o) - self

    def __mul__(self, o):
        o = S.lift(o)
        r = {}
        for p1, c1 in self.t.items():
            for p2, c2 in o.t.items():
                p = sp.expand(p1 + p2)
                r[p] = r.get(p, 0) + c1 * c2
        return S(r)

    __rmul__ = __mul__

    def __truediv__(self, o):
        return self * (1 / sp.sympify(o))


def mono(c, p):
    return S({p: c})


def F():
    return mono(G(D / 2 - 1) * 4 ** (D / 2 - 1), 1 - D / 2)


def A():
    e = F() + mono(G(D / 2 + 1) / (D / 2 - 2) * 4 ** (D / 2 - 2), 2 - D / 2) + mono(-P * G(D - 1) / G(D / 2), 0)
    for n in range(1, NT + 1):
        e = e + mono(sp.Rational(1, n) * G(n + D - 1) / G(n + D / 2) / 4 ** n, n) \
            + mono(-1 / (n - D / 2 + 2) * G(n + D / 2 + 1) / G(n + 2) * 4 ** (D / 2 - 2 - n), n - D / 2 + 2)
    return e


def B():
    e = F()
    for n in range(0, NT + 1):
        e = e + mono(-G(n + D - 2) / G(n + D / 2) / 4 ** n, n) \
            + mono(G(n + D / 2) / G(n + 2) * 4 ** (D / 2 - 2 - n), n - D / 2 + 2)
    return e


def C():
    e = F()
    for n in range(0, NT + 1):
        e = e + mono((n + 1) * G(n + D - 3) / G(n + D / 2) / 4 ** n, n) \
            + mono(-(n - D / 2 + 3) * G(n + D / 2 - 1) / G(n + 2) * 4 ** (D / 2 - 2 - n), n - D / 2 + 2)
    return e


def norm(e):
    return S.lift(e)


def I(e, n=1):
    e = S.lift(e)
    for _ in range(n):
        e = S({p + 1: c / (p + 1) for p, c in e.t.items()})
    return e


def d(e, n=1):
    e = S.lift(e)
    for _ in range(n):
        e = S({p - 1: c * p for p, c in e.t.items() if p != 0})
    return e


def rows(X, Fn, which, CA):
    """Re-typed rows of Tables XI-XX for propagator X (which = 'A','B','C')."""
    h = D / 2 - 1
    R = sp.Rational
    Xp, F0, F1, F2 = d(X), Fn, d(Fn), d(Fn, 2)
    q = (D - 2) ** 2
    CAi = 1 / CA
    r = {}
    m = lambda a, b: a * b
    XF, XpF, XpF1, XF1, XF2 = m(X, F0), m(Xp, F0), m(Xp, F1), m(X, F1), m(X, F2)
    if which in "AC":
        r["alpha"] = 2 * I(XF2, 2)
        r["beta2"] = -h * D / 4 * XF + h * R(1, 2) * (D - 1) * I(XpF) + I(XpF1) - R(1, 2) * (D - 1) * I(XpF1, 2)
        r["gamma1"] = (-h * D / 2 * q * XF + h * (D - 1) * q * I(XpF) + ((h**2 - 1) * (2 - y) - 2 * (D - 1)) * I(XpF1)
                       + h * (D - 1) * I(XpF1, 2) + (D - 1) * y * I(XpF1) - (D - 1) * R(1, 4) * q * I(XpF1, 2))
        r["gamma2"] = (-h * D / 4 * y * d(XF) + h * (D - 1) * R(1, 2) * y * XpF
                       - R(1, 2) * y * ((4 * y - y**2) * d(XpF1) + D * (2 - y) * XpF1)
                       + (2 - y) * R(1, 2) * y * XpF1 - (D - 1) * y * I(XpF1))
        r["gamma3"] = (-h * D / 4 * ((D - 1) * y * d(XF) + y**2 * d(XF, 2))
                       + h * (D - 1) * R(1, 2) * ((D - 1) * y * XpF + y**2 * d(XpF)) - 2 * y * XpF1
                       + (2 - y) * R(1, 2) * ((D - 1) * y * XpF1 + y**2 * d(XpF1))
                       - (D - 1) * R(1, 2) * ((D - 1) * y * I(XpF1) + y**2 * XpF1))
        r["delta"] = h * R(1, 4) * I(XF1, 2) - I(XF2, 2) + R(1, 4) * I(XpF1, 3)
        r["eps1"] = (-h * D / 4 * (R(1, 2) * I(XF) - XF) + h * R(1, 8) * q * I(XF1, 2)
                     + h * (D - 1) * (R(1, 2) * I(XpF, 2) - I(XpF)) + (h**2 - 1 - h) * R(1, 2) * I(XpF1, 3)
                     - R(1, 2) * I(y * XpF1, 2) + 2 * I(XpF1, 2) - 2 * I(XpF1) + I(y * d(XpF1), 2)
                     - (D - 1) * (R(1, 2) * I(XpF1, 3) - I(XpF1, 2)))
        r["eps2"] = h * R(1, 4) * y * I(XF1) + R(1, 4) * I(XF1, 2)
        r["eps3"] = (h * R(1, 2) * (R(1, 2) * (D - 1) * y * I(XF1) + R(1, 2) * y**2 * XF1)
                     + R(1, 2) * (R(1, 2) * (D - 1) * y * I(XpF1) + R(1, 2) * y**2 * I(XpF1)))
        r["zeta"] = (h * R(1, 2) * (R(1, 2) * I(XF1, 3) - I(XF1, 2)) + I(XF2, 2) - R(1, 2) * I(XpF1, 3)
                     + h * R(1, 2) * I(XF1, 2))
        if which == "A":
            r["delta"] += CAi * I(XF2, 2)
            r["eps1"] += -CAi * 2 * (D - 1) * I(XpF1) - CAi * (h * (D - 1) * I(XF1) + (D - 1) * I(XpF1, 2))
            r["eps2"] += -CAi * D / 2 * (h * I(XF1) + I(XpF1, 2))
            r["eps3"] += -CAi * (h * y * XF1 + y * I(XpF1))
            r["zeta"] += -CAi * I(XF2, 2) + CAi * (-2 * I(XF2, 2) + R(1, 2) * I(XpF1, 3))
    else:
        r["alpha"] = 0
        r["beta2"] = -(D - 1) * I(XpF1)
        r["gamma1"] = -(D - 1) * R(1, 4) * q * I(XpF1)
        r["gamma2"] = -(D - 1) * y * XpF1
        r["gamma3"] = -(D - 1) * ((D - 1) * y * XpF1 + y**2 * d(XpF1))
        r["delta"] = -R(1, 2) * I(XF2, 2) - I(XF2, 2)
        r["eps1"] = (-h**2 * I(XF2, 2) - 2 * (D - 1) * (R(1, 2) * I(XpF1, 2) - I(XpF1)) + h * I(XF1)
                     + D / 2 * I(XpF1, 2) - h**2 * XF + 2 * (D - 1) * I(XpF1))
        r["eps2"] = (-R(1, 2) * y * I(XF2) - (I(XF1) + I(y * XF2)) + D / 2 * I(XpF1, 2)
                     - R(1, 2) * ((4 * y - y**2) * XF2 + D * (2 - y) * XF1) - R(1, 2) * y * XF)
        r["eps3"] = (-R(1, 2) * ((D - 1) * y * I(XF2) + y**2 * XF2) - h * (I(XF1) + I(y * XF2)) - y * XF1
                     - y**2 * XF2 + y * I(XpF1) - R(1, 2) * ((D - 1) * y * XF1 + y**2 * XF2))
        r["zeta"] = I(XF2, 2) - h * R(1, 2) * I(XF1, 2) + 2 * I(XF2, 2) - R(1, 2) * I(XpF1, 3) + I(XF2, 2)
    return {k: S.lift(v) for k, v in r.items()}


def slots(e):
    """Coefficients of y^{-D}, y^{1-D}, y^{2-D}, y^{3-D}, y^{1-D/2} in units U = Gamma(D/2-1)^2 4^D
    (resp. U*G1/g for y^{1-D/2})."""
    e = S.lift(e)
    want = {"c_D": -D, "c_Dm1": 1 - D, "c_Dm2": 2 - D, "a": 3 - D, "b": 1 - D / 2}
    acc = {k: 0 for k in want}
    for p, c in e.t.items():
        for k, w in want.items():
            if sp.expand(p - w) == 0:
                acc[k] += c
    U = G(D / 2 - 1) ** 2 * 4 ** D
    G1g = G(D + 1) / (G(D / 2 + 1) * G(D / 2 - 1) * 4 ** (D / 2))
    out = {}
    for k, v in acc.items():
        unit = U * G1g if k == "b" else U
        out[k] = sp.factor(sp.simplify(sp.gammasimp(sp.expand(v / unit))))
    return out


def main():
    import derived, printed_inputs as pi_
    from engine import K
    CA = (D - 1) / (D - 3)
    CC = 2 * (D - 2) / (D - 3)
    Fn = F()
    RA, RB, RC = rows(A(), Fn, "A", CA), rows(B(), Fn, "B", CA), rows(C(), Fn, "C", CA)
    RCA = rows(A(), Fn, "C", CA)   # literal Table XIX C row (A functions in the C row)
    ok = True
    for sC in (+1, -1):
        ref = derived.assemble({"s_C": sC, "variant": {"XIX_C": "literal"}})
        for op in pi_.OPERATORS:
            rc = RCA[op] if op == "eps3" else RC[op]
            tot = CA * RA[op] + RB[op] + sC * CC * rc
            s = slots(tot)
            f, _ = derived.f_series(op, {"C_A": CA, "C_C": CC, "s_C": sC, "variant": {"XIX_C": "literal"}})
            from engine import to_expr
            cmp = {"c_D": f.coeff(-2, 0), "c_Dm1": f.coeff(-2, 1), "c_Dm2": f.coeff(-2, 2),
                   "a": f.coeff(-2, 3), "b": f.coeff(-1, 1)}
            agree = all(sp.simplify(s[k] - to_expr(cmp[k])) == 0 for k in cmp)
            ok &= agree
            print("s_C=%+d %-6s agree=%s  (1/y)^{D-1}: %s  (1/y)^{D-2}: %s" % (sC, op, agree, s["c_Dm1"], s["c_Dm2"]))
    print("ALL AGREE:", ok)


if __name__ == "__main__":
    main()
