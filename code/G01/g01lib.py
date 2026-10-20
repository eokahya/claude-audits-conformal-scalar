"""g01lib.py -- helpers for global test G01 (Paper A appendix, arXiv:1409.7753v2).

Nothing here is a printed input; the printed material is in printed_tables.py.

Contents
  PowFn      exact algebra of finite sums  sum_s c_s y^s  (rational exponents s, rational coefficients
             at integer D), with d/dy, the canonical antiderivative I[y^s] = y^(s+1)/(s+1)
             (no integration constant; exact because every exponent is non-integer), and y^k.
  Ctx        the four generic power functions F = y^p, A = y^qA, B = y^qB, C = y^qC and the row DSL
             P(a, b, X) = F^(a) X^(b),  I(n, f),  Y(k, f).
  Point      one explicit spacelike pair (x, x') in conformal coordinates, D components each.
             y = a a' H^2 (|x-x'|^2 - (eta-eta')^2), a = -1/(H eta)  [A (33), (4)].
             deriv(f, vars): naive partial derivative of f(y(x,x')) w.r.t. a list of coordinates
             (0..D-1 = x^mu, D..2D-1 = x'^mu), by the multivariate Faa di Bruno formula over set
             partitions, with the y-derivatives computed exactly (sympy, rational point).
  OpNum      the eleven external operators (80)-(90) acting on a PowFn g(y) at the point: the de Sitter
             d'Alembertian of A (62) written out in conformal coordinates, Box^2 and nabla^2 Box
             expanded by the product rule (eta-dependent coefficients differentiated explicitly),
             naive x-derivatives of g(y(x,x')) from Point.deriv.  box_closed() gives the dS-invariant
             closed form H^2[(4y-y^2) g'' + D(2-y) g'] used only as a cross-check of OpNum.
Precision: mpmath, mp.dps = 30 (set by the caller).
"""
import itertools
import sympy as sp
import mpmath as mp

R = sp.Rational
OPS = ["alpha", "beta1", "beta2", "gamma1", "gamma2", "gamma3", "delta", "eps1", "eps2", "eps3", "zeta"]


# ----------------------------------------------------------------------------------------------
class PowFn:
    def __init__(self, t=None):
        self.t = {sp.Rational(k): sp.Rational(v) for k, v in (t or {}).items() if v != 0}

    def __add__(self, o):
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, 0) + v
        return PowFn(t)

    def __neg__(self):
        return PowFn({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, c):
        c = sp.Rational(c)
        return PowFn({k: v * c for k, v in self.t.items()})

    __rmul__ = __mul__

    def d(self, n=1):
        f = self
        for _ in range(n):
            f = PowFn({s - 1: v * s for s, v in f.t.items()})
        return f

    def I(self, n=1):
        f = self
        for _ in range(n):
            assert all(s != -1 for s in f.t), "integer exponent -1 hit: choose other generic powers"
            f = PowFn({s + 1: v / (s + 1) for s, v in f.t.items()})
        return f

    def ymul(self, k):
        return PowFn({s + k: v for s, v in self.t.items()})

    def times(self, o):
        t = {}
        for s1, v1 in self.t.items():
            for s2, v2 in o.t.items():
                t[s1 + s2] = t.get(s1 + s2, 0) + v1 * v2
        return PowFn(t)

    def is_zero(self):
        return len(self.t) == 0


ZERO = PowFn()


class Ctx:
    """Generic powers; the row DSL used by printed_tables.py and derived_rows.py."""

    def __init__(self, p, q):
        self.F = PowFn({sp.Rational(p): sp.Integer(1)})
        self.X = {k: PowFn({sp.Rational(v): sp.Integer(1)}) for k, v in q.items()}

    def P(self, a, b, X):
        return self.F.d(a).times(self.X[X].d(b))

    @staticmethod
    def I(n, f):
        return f.I(n)

    @staticmethod
    def Y(k, f):
        return f.ymul(k)


# ----------------------------------------------------------------------------------------------
def set_partitions(lst):
    if not lst:
        yield []
        return
    first, rest = lst[0], lst[1:]
    for part in set_partitions(rest):
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]
        yield [[first]] + part


class Point:
    def __init__(self, Dv, H, coords):
        """coords: list of 2*Dv sympy Rationals (x^0..x^{D-1}, x'^0..x'^{D-1}); x^0 = eta < 0."""
        self.Dv, self.H = Dv, H
        self.sym = sp.symbols(f"u0:{2 * Dv}", real=True)
        X, Xp = self.sym[:Dv], self.sym[Dv:]
        a = -1 / (H * X[0])
        ap = -1 / (H * Xp[0])
        self.yexpr = a * ap * H ** 2 * (sum((X[i] - Xp[i]) ** 2 for i in range(1, Dv)) - (X[0] - Xp[0]) ** 2)
        self.sub = dict(zip(self.sym, coords))
        self.coords = coords
        self.y0 = sp.Rational(self.yexpr.subs(self.sub))
        self.a = sp.Rational(a.subs(self.sub))
        self.ap = sp.Rational(ap.subs(self.sub))
        self._yd = {}
        self._dexpr = {(): self.yexpr}

    def yder(self, vars_):
        key = tuple(sorted(vars_))
        if key not in self._yd:
            if key not in self._dexpr:
                self._dexpr[key] = sp.diff(self._dexpr_get(key[:-1]), self.sym[key[-1]])
            self._yd[key] = sp.Rational(self._dexpr[key].subs(self.sub))
        return self._yd[key]

    def _dexpr_get(self, key):
        if key not in self._dexpr:
            self._dexpr[key] = sp.diff(self._dexpr_get(key[:-1]), self.sym[key[-1]])
        return self._dexpr[key]

    def fk(self, f, k):
        """f^(k)(y0) for a PowFn f (or any object with its own fk(y0, k)), as mpf."""
        if not isinstance(f, PowFn):
            return f.fk(self.y0, k)
        g = f.d(k)
        y0 = mp.mpf(self.y0.p) / self.y0.q
        return mp.fsum(mp.mpf(v.p) / v.q * mp.power(y0, mp.mpf(s.p) / s.q) for s, v in g.t.items())

    def deriv(self, f, vars_):
        """naive d_{v1}...d_{vk} f(y(x,x')) at the point (Faa di Bruno over set partitions)."""
        vars_ = list(vars_)
        tot = mp.mpf(0)
        cache = {}
        for part in set_partitions(list(range(len(vars_)))):
            k = len(part)
            if k not in cache:
                cache[k] = self.fk(f, k)
            prod = sp.Integer(1)
            for blk in part:
                prod *= self.yder([vars_[i] for i in blk])
                if prod == 0:
                    break
            if prod != 0:
                tot += cache[k] * (mp.mpf(prod.p) / prod.q)
        return tot


# ----------------------------------------------------------------------------------------------
def random_points(Dv, n, seed, H):
    import random
    rng = random.Random(seed)
    out = []
    while len(out) < n:
        c = [R(-rng.randint(5, 30), 10)] + [R(rng.randint(-20, 20), 10) for _ in range(Dv - 1)]
        cp = [R(-rng.randint(5, 30), 10)] + [R(rng.randint(-20, 20), 10) for _ in range(Dv - 1)]
        y = (sum((c[i] - cp[i]) ** 2 for i in range(1, Dv)) - (c[0] - cp[0]) ** 2) / (c[0] * cp[0])
        if y > R(1, 4) and c[0] != cp[0]:
            out.append(Point(Dv, H, c + cp))
    return out


def tensors(Dv):
    """A (32), (44)-(46): T^I with LOWER indices, eta = diag(-1, 1, ..., 1), etabar = eta + delta^0 delta^0."""
    d = sp.Integer(Dv)
    u = [1 if m == 0 else 0 for m in range(Dv)]
    eta = [[(-1 if m == 0 else 1) if m == n else 0 for n in range(Dv)] for m in range(Dv)]
    eb = [[eta[m][n] + u[m] * u[n] for n in range(Dv)] for m in range(Dv)]
    TA = lambda m, n, r, s: eb[m][r] * eb[s][n] + eb[m][s] * eb[r][n] - R(2) / (d - 3) * eb[m][n] * eb[r][s]
    TB = lambda m, n, r, s: -(u[m] * eb[n][r] * u[s] + u[m] * eb[n][s] * u[r] + u[n] * eb[m][r] * u[s]
                              + u[n] * eb[m][s] * u[r])
    fC = lambda a_, b_: (d - 3) * u[a_] * u[b_] + eb[a_][b_]
    TC = lambda m, n, r, s: R(2) / ((d - 3) * (d - 2)) * fC(m, n) * fC(r, s)
    return {"A": TA, "B": TB, "C": TC}, eta


# ----------------------------------------------------------------------------------------------
class OpNum:
    """External operators (80)-(90) applied to a PowFn g(y), evaluated at the point with naive
    coordinate derivatives.  Box of A (62) in conformal coordinates, with a^-2 = H^2 eta^2 and
    -(D-2) H a^-1 = (D-2) H^2 eta:
        Box G = H^2 eta^2 (-d0^2 G + nabla^2 G) + (D-2) H^2 eta d0 G ;
    Box^2 g and nabla^2 Box g are expanded by the product rule (the eta-dependent coefficients are
    differentiated explicitly), and every x-derivative of g(y(x,x')) comes from Point.deriv."""

    def __init__(self, pt):
        self.pt = pt
        Dv = pt.Dv
        self.sp_idx = list(range(1, Dv))
        H = pt.H
        self.H = mp.mpf(H.p) / H.q
        e0 = pt.coords[0]
        self.eta = mp.mpf(e0.p) / e0.q
        self.a = mp.mpf(pt.a.p) / pt.a.q
        self.ap = mp.mpf(pt.ap.p) / pt.ap.q

    def ds(self, g, spec):
        """sum over spatial indices for each 'L' (= nabla^2) in spec; integers are coordinates."""
        nL = spec.count("L")
        base = [v for v in spec if v != "L"]
        tot = mp.mpf(0)
        for idx in itertools.product(self.sp_idx, repeat=nL):
            vs = list(base)
            for i in idx:
                vs += [i, i]
            tot += self.pt.deriv(g, vs)
        return tot

    def all_ops(self, g):
        H2, eta, Dm2 = self.H ** 2, self.eta, self.pt.Dv - 2
        d = lambda *spec: self.ds(g, list(spec))
        g0, g00, g000, g0000 = d(0), d(0, 0), d(0, 0, 0), d(0, 0, 0, 0)
        gL, gL0, gL00, gLL, g0L, g00L = d("L"), d("L", 0), d("L", 0, 0), d("L", "L"), d(0, "L"), d(0, 0, "L")
        G0, dG0, ddG0 = -g00 + gL, -g000 + gL0, -g0000 + gL00
        box = H2 * eta ** 2 * G0 + Dm2 * H2 * eta * g0
        d_box = H2 * (2 * eta * G0 + eta ** 2 * dG0) + Dm2 * H2 * (g0 + eta * g00)
        dd_box = H2 * (2 * G0 + 4 * eta * dG0 + eta ** 2 * ddG0) + Dm2 * H2 * (2 * g00 + eta * g000)
        lap_box = H2 * eta ** 2 * (-g00L + gLL) + Dm2 * H2 * eta * g0L
        box2 = H2 * eta ** 2 * (-dd_box + lap_box) + Dm2 * H2 * eta * d_box
        a, ap, H = self.a, self.ap, self.H
        m, n = a * ap, a ** 2 + ap ** 2
        g_ = self.pt.fk(g, 0)
        return {
            "alpha": m ** 2 * box2, "beta1": m ** 2 * H ** 2 * box, "beta2": m * n * H ** 2 * box,
            "gamma1": m ** 2 * H ** 4 * g_, "gamma2": m * n * H ** 4 * g_, "gamma3": m * (a + ap) ** 2 * H ** 4 * g_,
            "delta": n * lap_box, "eps1": m * H ** 2 * gL, "eps2": n * H ** 2 * gL,
            "eps3": (a + ap) ** 2 * H ** 2 * gL, "zeta": gLL,
        }

    def apply(self, op, g):
        """op[g] = sum_s c_s op[y^s]; op[y^s] is computed once per exponent and cached (linearity)."""
        if not hasattr(self, "_cache"):
            self._cache = {}
        tot = mp.mpf(0)
        for s, v in g.t.items():
            if s not in self._cache:
                self._cache[s] = self.all_ops(PowFn({s: 1}))
            tot += mp.mpf(v.p) / v.q * self._cache[s][op]
        return tot


def box_closed(g, D, H):
    """dS-invariant closed form of Box g(y) (cross-check only): H^2[(4y - y^2) g'' + D (2 - y) g']."""
    t1, t2 = g.d(2), g.d(1)
    return (t1.ymul(1) * 4 + t1.ymul(2) * -1 + t2 * (2 * D) + t2.ymul(1) * -D) * sp.Rational(H) ** 2


class SymFn:
    """A function of y given as a sympy expression (used only for the D = 4 side check with the
    closed-form propagators, which contain ln y)."""

    def __init__(self, expr, y):
        self.e, self.y = expr, y
        self._d = {0: expr}

    def fk(self, y0, k):
        return mp.mpf(str(sp.N(self.fk_expr(k).subs(self.y, y0), mp.mp.dps + 10)))

    def fk_expr(self, k):
        if k not in self._d:
            self._d[k] = sp.diff(self.fk_expr(k - 1), self.y)
        return self._d[k]
