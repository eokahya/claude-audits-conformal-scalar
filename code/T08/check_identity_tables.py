"""check_identity_tables.py -- pointwise test of the printed identity Tables V-VIII (input check).

Purpose
    T08 uses the printed Tables V-VIII as inputs.  Some entries look misprinted (unprimed F in
    two Table VI terms, the beta1/beta2 rows of Table VI versus Tables X/XI, the reading of
    '1/2 (D-2) 2D' in Table VI eps1, the 'delta' label of the third row of Table V).  This script
    decides between the variants by testing each identity pointwise:
        LHS = F(y) * (derivative structure) X(y)     evaluated directly in coordinates,
        RHS = sum_X  Op_X [ row_X(y) ]               Op_X = external operators (80)-(90),
    with generic powers F = y^p, X = y^q (non-integer p, q), so that every I^n is a pure power
    and the canonical antiderivatives make the integration-by-parts relations exact.
Equations checked
    Tables V, VI, VII, VIII of Paper A (with the variants of printed_inputs.DEFAULT_VARIANT).
Method
    Coordinates eta, eta' (conformal times), r = |x - x'|, with H = 1, a = -1/eta, a' = -1/eta',
    y = a a' (r^2 - (eta-eta')^2); nabla^2 acts radially in D-1 dimensions; the de Sitter
    Box is (62); derivatives are 'naive' (pointwise, x != x', spacelike).  sympy differentiation,
    40-digit evaluation, D = 43/10 and D = 5, two spacelike points.
Expected result
    Relative residual ~1e-35 for the variants that hold; O(1) for those that fail.  (See README.)
Runtime: about 1-2 minutes.
"""
import itertools
import sympy as sp
import printed_inputs as PI
from engine import K

eta, etap, r = sp.symbols("eta etap r", real=True)
Dsym = sp.Symbol("D")


class PowFn:
    """sum c_s y^s with numeric (rational) exponents s and numeric coefficients."""

    def __init__(self, t=None, Dval=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}
        self.Dval = Dval

    def _new(self, t):
        return PowFn(t, self.Dval)

    def __add__(self, o):
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, 0) + v
        return self._new(t)

    def __neg__(self):
        return self._new({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, c):
        if hasattr(c, "as_expr"):
            c = sp.sympify(c.as_expr()).subs(Dsym, self.Dval)
        c = sp.nsimplify(c)
        return self._new({k: v * c for k, v in self.t.items()})

    __rmul__ = __mul__

    def d(self, n=1):
        f = self
        for _ in range(n):
            f = f._new({s - 1: v * s for s, v in f.t.items()})
        return f

    def I(self, n=1):
        f = self
        for _ in range(n):
            f = f._new({s + 1: v / (s + 1) for s, v in f.t.items()})
        return f

    def ymul(self, k):
        return self._new({s + k: v for s, v in self.t.items()})

    def times(self, o):
        t = {}
        for s1, v1 in self.t.items():
            for s2, v2 in o.t.items():
                t[s1 + s2] = t.get(s1 + s2, 0) + v1 * v2
        return self._new(t)


class TestCtx:
    def __init__(self, p, q, Dval):
        self.F = PowFn({p: 1}, Dval)
        self.Xf = PowFn({q: 1}, Dval)

    def P(self, a, b):
        return self.F.d(a).times(self.Xf.d(b))


def yexpr():
    a, ap = -1 / eta, -1 / etap
    return a * ap * (r ** 2 - (eta - etap) ** 2)


def lap(f, Dv):
    return sp.diff(f, r, 2) + (Dv - 2) / r * sp.diff(f, r)


def box(f, Dv):
    a = -1 / eta
    return -sp.diff(f, eta, 2) / a ** 2 - (Dv - 2) / a * sp.diff(f, eta) + lap(f, Dv) / a ** 2


def apply_op(op, g, Dv):
    a, ap = -1 / eta, -1 / etap
    if op == "alpha":
        return (a * ap) ** 2 * box(box(g, Dv), Dv)
    if op == "beta1":
        return (a * ap) ** 2 * box(g, Dv)
    if op == "beta2":
        return a * ap * (a ** 2 + ap ** 2) * box(g, Dv)
    if op == "gamma1":
        return (a * ap) ** 2 * g
    if op == "gamma2":
        return a * ap * (a ** 2 + ap ** 2) * g
    if op == "gamma3":
        return a * ap * (a + ap) ** 2 * g
    if op == "delta":
        return (a ** 2 + ap ** 2) * lap(box(g, Dv), Dv)
    if op == "eps1":
        return a * ap * lap(g, Dv)
    if op == "eps2":
        return (a ** 2 + ap ** 2) * lap(g, Dv)
    if op == "eps3":
        return (a + ap) ** 2 * lap(g, Dv)
    if op == "zeta":
        return lap(lap(g, Dv), Dv)
    raise KeyError(op)


def to_y(fn):
    y = yexpr()
    return sum(v * y ** s for s, v in fn.t.items())


def lhs(table, p, q, Dv):
    y = yexpr()
    F, X = y ** p, y ** q
    if table == "V":
        return F * lap(lap(X, Dv), Dv)
    if table == "VI":
        return F * sp.diff(X, eta, 2, etap, 2)
    if table == "VII":
        return F * lap(sp.diff(X, eta, 2) + sp.diff(X, etap, 2), Dv)
    if table == "VIII":
        return F * lap(sp.diff(X, eta, etap), Dv)


TABLES = {"V": PI.table_V, "VI": PI.table_VI, "VII": PI.table_VII, "VIII": PI.table_VIII}
POINTS = [{eta: sp.Rational(-7, 10), etap: sp.Rational(-13, 10), r: sp.Rational(9, 10)},
          {eta: sp.Rational(-3, 2), etap: sp.Rational(-2, 5), r: sp.Rational(17, 10)}]


def residual(table, variant, p, q, Dv):
    c = TestCtx(p, q, Dv)
    rows = TABLES[table](c, variant)
    L = lhs(table, p, q, Dv)
    R = sum(apply_op(op, to_y(g), Dv) for op, g in rows.items())
    out = []
    for pt in POINTS:
        lv = sp.N(L.subs(pt), 40)
        rv = sp.N(R.subs(pt), 40)
        out.append(float(abs(lv - rv) / abs(lv)))
    return out


if __name__ == "__main__":
  for (p, q) in [(sp.Rational(-7, 3), sp.Rational(-5, 4)), (sp.Rational(2, 9), sp.Rational(-3, 7))]:
    base = dict(PI.DEFAULT_VARIANT)
    tests = [
        ("V", {"V_third_label": "zeta"}), ("V", {"V_third_label": "delta"}),
        ("VI", {}),
        ("VI", {"VI_gamma1_last": "primed", "VI_gamma2_32y": "primed"}),
        ("VI", {"VI_gamma1_last": "primed", "VI_gamma2_32y": "primed", "VI_beta_swap": True}),
        ("VI", {"VI_gamma1_last": "primed", "VI_gamma2_32y": "primed", "VI_eps1_first": "D2sq"}),
        ("VII", {}), ("VII", {"VII_eps1_sign": "flipped"}), ("VII", {"VII_eps1_sign": "gamma_equiv"}), ("VIII", {}),
    ]
    for Dv in [sp.Rational(43, 10), sp.Integer(5)]:
        print(f"D = {Dv}, F = y^({p}), X = y^({q})")
        for tab, var in tests:
            v = dict(base); v.update(var)
            res = residual(tab, v, p, q, Dv)
            print(f"  Table {tab:5s} variant {var}: relative residuals {['%.2e' % x for x in res]}")
