"""check_leading_sympy.py -- second, independent computation of the exact-D leading coefficients.

Purpose
    Recompute the coefficients of (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2} of every f_X with sympy's own
    symbolic calculus (sp.diff, power rule on sympy terms), independently of the
    rational-function engine in engine.py.  Only the propagator terms that can reach these powers
    are kept: the half-family terms y^{1-D/2}, y^{2-D/2}, y^{3-D/2} of A, B, C (the n=1 terms of
    the series (48)-(50)) and F = y^{1-D/2}; the int-family terms cannot reach y^{j-D}.
Method: table rows from printed_inputs.py evaluated on sympy expressions; results compared with
    derived.assemble() for the variants V4 (reproduces the printed Totals) and V5 (corrected).
Expected result: 'agree: True' for all 11 operators and both variants.
Runtime: about 5-10 minutes.
"""
import sympy as sp
import printed_inputs as PI
from derived import assemble, coeff_from_60

D = sp.Symbol("D")
y = sp.Symbol("y", positive=True)


class SymFn:
    """sum_e c_e y^e stored as {exponent (sympy expr in D): coefficient (sympy expr in D)}.
    d/dy and the canonical integral use sympy's diff / integrate(conds='none') on y**e."""

    def __init__(self, t):
        self.t = {}
        for e, c in t.items():
            e = sp.expand(e)
            self.t[e] = self.t.get(e, 0) + c

    def __add__(self, o):
        t = dict(self.t)
        for e, c in o.t.items():
            t[e] = t.get(e, 0) + c
        return SymFn(t)

    def __neg__(self):
        return SymFn({e: -c for e, c in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, c):
        if hasattr(c, "as_expr"):
            c = sp.sympify(c.as_expr()).subs(sp.Symbol("D"), D)
        return SymFn({e: cc * c for e, cc in self.t.items()})

    __rmul__ = __mul__

    def d(self, n=1):
        f = self
        for _ in range(n):
            f = SymFn({e - 1: c * sp.powsimp(sp.diff(y ** e, y) / y ** (e - 1), force=True) for e, c in f.t.items()})
        return f

    def I(self, n=1):
        f = self
        for _ in range(n):
            f = SymFn({e + 1: c * sp.powsimp(sp.integrate(y ** e, y, conds="none") / y ** (e + 1), force=True)
                       for e, c in f.t.items()})
        return f

    def ymul(self, k):
        return SymFn({e + k: c for e, c in self.t.items()})

    def times(self, o):
        t = {}
        for e1, c1 in self.t.items():
            for e2, c2 in o.t.items():
                e = sp.expand(e1 + e2)
                t[e] = t.get(e, 0) + c1 * c2
        return SymFn(t)


def to_dict(expr):
    """sum of c*y**e -> {e: c}"""
    out = {}
    for t in sp.Add.make_args(expr):
        c, ypart = t.as_independent(y, as_Add=False)
        ypart = sp.powsimp(ypart, force=True)
        e = sp.expand(ypart.as_base_exp()[1]) if ypart != 1 else sp.Integer(0)
        assert ypart.as_base_exp()[0] == y and not c.has(y)
        out[e] = out.get(e, 0) + c
    return out


def lead_props():
    """Half-family terms j=1,2,3 of F, A, B, C in units N Gamma(D/2-1) 4^{D/2} (cf. (48)-(50)).
    Each term is written as coefficient * (4/y)^k or (y/4)^k and divided by Gamma(D/2-1) 4^{D/2}."""
    h = D / 2
    G = sp.gamma(h - 1)

    def T(coef, base, k):
        # coef * (4/y)^k  (base='4/y')  or  coef * (y/4)^k  (base='y/4'), divided by G 4^h
        if base == "4/y":
            c = sp.gammasimp(coef / G) * sp.Integer(4) ** sp.expand(k - h)
            return sp.simplify(c) * y ** (-k)
        c = sp.gammasimp(coef / G) * sp.Integer(4) ** sp.expand(-k - h)
        return sp.simplify(c) * y ** k

    F = T(sp.gamma(h - 1), "4/y", h - 1)
    A = F + T(sp.gamma(h + 1) / (h - 2), "4/y", h - 2) + T(-sp.gamma(1 + h + 1) / ((1 - h + 2) * sp.gamma(3)), "y/4", 1 - h + 2)
    B = F + T(sp.gamma(0 + h) / sp.gamma(2), "y/4", 0 - h + 2) + T(sp.gamma(1 + h) / sp.gamma(3), "y/4", 1 - h + 2)
    C = F + T(-(0 - h + 3) * sp.gamma(0 + h - 1) / sp.gamma(2), "y/4", 0 - h + 2) \
        + T(-(1 - h + 3) * sp.gamma(1 + h - 1) / sp.gamma(3), "y/4", 1 - h + 2)
    return {"F": F, "A": A, "B": B, "C": C}


class SCtx:
    def __init__(self, X, P):
        self.F = SymFn(to_dict(P["F"]))
        self.Xf = SymFn(to_dict(P[X]))

    def P(self, a, b):
        return self.F.d(a).times(self.Xf.d(b))


if __name__ == "__main__":
    P = lead_props()
    C60 = coeff_from_60()
    base = dict(PI.DEFAULT_VARIANT, V_third_label="zeta", VI_gamma1_last="primed", VI_gamma2_32y="primed", VI_beta_swap=True)
    allok = True
    for name, var in [("V4", base), ("V5", dict(base, VII_eps1_sign="flipped"))]:
        ctx = {X: SCtx(X, P) for X in "ABC"}
        rows = {comp: tab(ctx[X], var) for comp, (tab, X) in PI.COMPONENTS.items()}
        ex = assemble({"coeff": C60, "variant": var})["totals"]
        print(f"=== {name}")
        for op in PI.OPS:
            tot = SymFn({})
            for comp in PI.COMPONENTS:
                if op in rows[comp]:
                    tot = tot + rows[comp][op] * C60[comp].subs(sp.Symbol("D"), D)
            got = [sp.factor(sp.simplify(tot.t.get(sp.expand(p), 0))) for p in (-D, 1 - D, 2 - D)]
            exact = [sp.sympify(ex[op]["lead"][k]) for k in ("D", "D-1", "D-2")]
            ok = all(sp.simplify(a - b) == 0 for a, b in zip(got, exact))
            allok &= ok
            print(f"  {op:7s} sympy: {[str(g) for g in got]}  agree with engine: {ok}")
    print("ALL AGREE:", allok)
