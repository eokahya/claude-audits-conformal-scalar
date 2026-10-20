"""check_D4_direct.py -- independent D=4 evaluation of the coefficient functions f_X.

Purpose
    Second, independent method for the finite D=4 parts of the Totals (and the D=4 values of the
    exact-D leading coefficients).  Here everything is done directly at D=4 with the closed-form
    D=4 propagators, in a basis y^k (ln y)^l, with exact antiderivatives (no dimensional
    regularization, integration constants zero):
        F = 4N/y,  A = N (4/y - 2 ln y) + const,  B = C = F      (N = H^2/(16 pi^2)),
    which follow from (48)-(50), (63) at D=4 (the series terms cancel pairwise at D=4; the pole of
    the (4/y)^{D/2-2} term cancels against -pi cot(pi D/2)...).
    The Laurent coefficients of 1/y^4, 1/y^3, 1/y^2, 1/y must equal the exact-D results of
    derived.py evaluated at D=4; ln y / y must be absent; the coefficient of ln y (y^0) is printed
    because the Totals drop it.
Method: exact rational arithmetic in the y^k ln^l y basis; table rows from printed_inputs.py with
    D=4 substituted in their coefficients.
Expected result: agreement for every operator (see README / expected_output).
Runtime: about 1 minute (the exact-D comparison calls derived.assemble three times).
"""
import sympy as sp
from fractions import Fraction
import printed_inputs as PI
from derived import assemble, coeff_from_60

Dsym = sp.Symbol("D")


def fr(x):
    x = sp.nsimplify(x)
    return Fraction(int(sp.numer(x)), int(sp.denom(x)))


class LogFn:
    """sum c_{k,l} y^k ln(y)^l, exact Fractions."""

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    def __add__(self, o):
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, 0) + v
        return LogFn(t)

    def __neg__(self):
        return LogFn({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, c):
        if hasattr(c, "as_expr"):
            c = sp.sympify(c.as_expr()).subs(Dsym, 4)
        c = fr(c)
        return LogFn({k: v * c for k, v in self.t.items()})

    __rmul__ = __mul__

    def d(self, n=1):
        f = self
        for _ in range(n):
            t = {}
            for (k, l), v in f.t.items():
                if k != 0:
                    t[(k - 1, l)] = t.get((k - 1, l), 0) + v * k
                if l > 0:
                    t[(k - 1, l - 1)] = t.get((k - 1, l - 1), 0) + v * l
            f = LogFn(t)
        return f

    @staticmethod
    def _int_term(k, l):
        """antiderivative of y^k ln^l y (zero constant)."""
        if k == -1:
            return {(0, l + 1): Fraction(1, l + 1)}
        # int y^k L^l = y^{k+1} L^l/(k+1) - l/(k+1) int y^k L^{l-1}
        out = {(k + 1, l): Fraction(1, k + 1)}
        if l > 0:
            for kk, vv in LogFn._int_term(k, l - 1).items():
                out[kk] = out.get(kk, 0) - Fraction(l, k + 1) * vv
        return out

    def I(self, n=1):
        f = self
        for _ in range(n):
            t = {}
            for (k, l), v in f.t.items():
                for kk, vv in LogFn._int_term(k, l).items():
                    t[kk] = t.get(kk, 0) + v * vv
            f = LogFn(t)
        return f

    def ymul(self, m):
        return LogFn({(k + m, l): v for (k, l), v in self.t.items()})

    def times(self, o):
        t = {}
        for (k1, l1), v1 in self.t.items():
            for (k2, l2), v2 in o.t.items():
                key = (k1 + k2, l1 + l2)
                t[key] = t.get(key, 0) + v1 * v2
        return LogFn(t)


class Ctx4:
    def __init__(self, X):
        self.F = LogFn({(-1, 0): Fraction(4)})
        self.Xf = LogFn({(-1, 0): Fraction(4), (0, 1): Fraction(-2)}) if X == "A" else LogFn({(-1, 0): Fraction(4)})

    def P(self, a, b):
        return self.F.d(a).times(self.Xf.d(b))


def f_D4(coeff, variant):
    ctx = {X: Ctx4(X) for X in "ABC"}
    rows = {comp: tab(ctx[X], variant) for comp, (tab, X) in PI.COMPONENTS.items()}
    f = {}
    for op in PI.OPS:
        tot = LogFn()
        for comp in PI.COMPONENTS:
            if op in rows[comp]:
                tot = tot + rows[comp][op] * coeff[comp]
        f[op] = tot
    return f


if __name__ == "__main__":
    C60 = coeff_from_60()
    base = dict(PI.DEFAULT_VARIANT, V_third_label="zeta", VI_gamma1_last="primed", VI_gamma2_32y="primed", VI_beta_swap=True)
    variants = [("V4", base), ("V5", dict(base, VII_eps1_sign="flipped")), ("V5b", dict(base, VII_eps1_sign="gamma_equiv"))]
    N2 = Fraction(1, 256)          # N^2 in units H^4/pi^4
    allok = True
    for name, var in variants:
        print(f"=== {name}")
        f4 = f_D4(C60, var)
        ex = assemble({"coeff": C60, "variant": var})["totals"]
        for op in PI.OPS:
            t = f4[op].t
            c = {k: t.get((k, 0), 0) * N2 for k in (-4, -3, -2, -1)}
            logy_over_y = t.get((-1, 1), 0)
            ln0 = t.get((0, 1), 0) * N2
            exact = [sp.nsimplify(sp.sympify(ex[op]["lead"][p]).subs(Dsym, 4)) for p in ("D", "D-1", "D-2")] + [ex[op]["fin"]]
            got = [sp.Rational(c[k].numerator, c[k].denominator) for k in (-4, -3, -2, -1)]
            ok = all(sp.simplify(a - b) == 0 for a, b in zip(got, exact)) and logy_over_y == 0
            allok &= ok
            others = sorted(k for k in t if k[0] < -1 and k[1] > 0 or k[0] < -4)
            print(f"  {op:7s} D=4 direct [y^-4,y^-3,y^-2,y^-1] = {[str(g) for g in got]}  exact-D at D=4 = {[str(e) for e in exact]}"
                  f"  agree: {ok};  ln y coefficient (y^0): {sp.Rational(ln0.numerator, ln0.denominator)};"
                  f"  ln^l y/y^k with k>=1 present: {others}")
    print("ALL AGREE:", allok)
