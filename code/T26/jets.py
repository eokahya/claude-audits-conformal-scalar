# VERBATIM COPY of code/T24/jets.py (T24 sequential pass, 2026-10-19), used by T26's check_09_rows_explicit.py.
"""jets.py -- T24 helper: exact pointwise evaluation of de Sitter operators acting on functions of y at a
single spacelike point pair (x, x'), by truncated bivariate Taylor series ("jets").

Coordinates: conformal time eta at x, eta' at x', r = |x_vec - x_vec'|.
  a = -1/(H eta),  a' = -1/(H eta'),  y = a a' H^2 (r^2 - (eta - eta')^2) = (r^2 - (eta-eta')^2)/(eta eta').
Operators act on the unprimed point and are written in explicit coordinates (NOT via the y-ODE form):
  Lap = d_r^2 + ((Dim-2)/r) d_r          (functions depend on x_vec only through r; Dim-1 = 3 at D = 4)
  Box = a^-2 (-d_eta^2 - (Dim-2) H a d_eta + Lap) = H^2 eta^2 (-d_eta^2 + Lap) + (Dim-2) H^2 eta d_eta.
A function g(eta, r) is represented by its Taylor polynomial in (s, t) = (eta - eta0, r - r0) up to total
degree N.  A second-order operator maps a jet accurate to degree N to one accurate to degree N-2, so
N = 2 * (number of second-order operators) suffices; the value at the point is the (0,0) coefficient.

Functions of y are passed as dictionaries {k: c_k(Y)} meaning sum_k c_k(Y) * Ly^k, where Ly stands for
ln(Y/4) (d Ly/dY = 1/Y) and c_k are rational functions (or powers) of the SymPy symbol Y.  Taylor
coefficients therefore are polynomials in the formal symbol LY = ln(y0/4) with exact coefficients; the
factor ln(aa') of Tables I/VI is carried as the formal symbol LAA.  A residual is "exactly zero" when
all its coefficients vanish.  For Dim != 4 (formal radial continuation) exponents may be non-integer.

Used by check_pointwise_tableVI.py, check_localization.py.  No input from the paper.
"""
import sympy as sp

R = sp.Rational
Y = sp.Symbol('Y', positive=True)
LY = sp.Symbol('LY')       # ln(y0/4) at the point
LAA = sp.Symbol('LAA')     # ln(a a') at the point


class Jet:
    """Truncated bivariate Taylor polynomial {(i, j): c} for s^i t^j, i + j <= N."""

    def __init__(self, c, N):
        self.c = {k: v for k, v in c.items() if v != 0 and k[0] + k[1] <= N}
        self.N = N

    def __add__(self, o):
        if not isinstance(o, Jet):
            o = Jet({(0, 0): sp.sympify(o)}, self.N)
        N = min(self.N, o.N)
        c = dict()
        for k, v in list(self.c.items()) + list(o.c.items()):
            if k[0] + k[1] <= N:
                c[k] = c.get(k, 0) + v
        return Jet({k: sp.expand(v) for k, v in c.items()}, N)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k, v in self.c.items()}, self.N)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if not isinstance(o, Jet):
            o = sp.sympify(o)
            return Jet({k: sp.expand(v*o) for k, v in self.c.items()}, self.N)
        N = min(self.N, o.N)
        c = {}
        for (i, j), v in self.c.items():
            for (k, l), w in o.c.items():
                if i + j + k + l <= N:
                    c[(i + k, j + l)] = c.get((i + k, j + l), 0) + v*w
        return Jet({k: sp.expand(v) for k, v in c.items()}, N)

    __rmul__ = __mul__

    def ds(self):
        return Jet({(i - 1, j): i*v for (i, j), v in self.c.items() if i > 0}, self.N - 1)

    def dt(self):
        return Jet({(i, j - 1): j*v for (i, j), v in self.c.items() if j > 0}, self.N - 1)

    def value(self):
        return self.c.get((0, 0), sp.Integer(0))


def dY(fd):
    """Derivative of {k: c_k(Y)} (meaning sum c_k Ly^k, Ly = ln(Y/4)) with respect to Y."""
    out = {}
    for k, c in fd.items():
        out[k] = out.get(k, 0) + sp.diff(c, Y)
        if k > 0:
            out[k - 1] = out.get(k - 1, 0) + k*c/Y
    return {k: sp.simplify(v) for k, v in out.items() if sp.simplify(v) != 0}


class Point:
    """A spacelike point pair (eta0, eta', r0) with Hubble rate H; builds jets of functions of y."""

    def __init__(self, eta0, etap, r0, H, N=6, Dim=4):
        self.eta0, self.etap, self.r0, self.H = [sp.Rational(v) for v in (eta0, etap, r0, H)]
        self.N, self.Dim = N, sp.Rational(Dim)   # exact rationals (no nsimplify: it rounds 4 + 1e-9 to 4)
        s_jet = Jet({(1, 0): 1}, N)
        t_jet = Jet({(0, 1): 1}, N)
        self.eta = Jet({(0, 0): self.eta0}, N) + s_jet
        self.r = Jet({(0, 0): self.r0}, N) + t_jet
        inv_eta = Jet({(n, 0): (-1)**n/self.eta0**(n + 1) for n in range(N + 1)}, N)
        self.cr = Jet({(0, n): (self.Dim - 2)*(-1)**n/self.r0**(n + 1) for n in range(N + 1)}, N)
        dta = self.eta - self.etap
        self.y = (self.r*self.r - dta*dta)*inv_eta*(1/self.etap)
        self.y0 = self.y.value()
        assert self.y0 > 0, "point pair must be spacelike (y > 0)"
        self.a = -1/(self.H*self.eta0)
        self.ap = -1/(self.H*self.etap)
        self.dy = self.y - self.y0

    def of_y(self, fd):
        """Jet of f(y), f given as {k: c_k(Y)} = sum_k c_k(Y) ln(Y/4)^k."""
        if not isinstance(fd, dict):
            fd = {0: sp.sympify(fd)}
        N = self.N
        out = Jet({}, N)
        powk = Jet({(0, 0): 1}, N)
        cur = fd
        for k in range(N + 1):
            ck = sum(sp.expand(c.subs(Y, self.y0))*LY**m for m, c in cur.items())
            out = out + powk*(ck/sp.factorial(k))
            powk = powk*self.dy
            cur = dY(cur)
        return out

    def lap(self, g):
        return g.dt().dt() + self.cr*g.dt()

    def box(self, g):
        H2 = self.H**2
        return (self.eta*self.eta*H2)*(-g.ds().ds() + self.lap(g)) + ((self.Dim - 2)*H2)*self.eta*g.ds()

    def op(self, g, nbox, nlap, lap_first=True):
        if lap_first:
            for _ in range(nlap):
                g = self.lap(g)
            for _ in range(nbox):
                g = self.box(g)
        else:
            for _ in range(nbox):
                g = self.box(g)
            for _ in range(nlap):
                g = self.lap(g)
        return g

    def prefactor(self, cls):
        a, ap = self.a, self.ap
        return {'aa3': (a*ap)**3, 'aa2s': (a*ap)**2*(a**2 + ap**2), 'aa2': (a*ap)**2,
                'aa1s': (a*ap)*(a**2 + ap**2), 'aa1': a*ap}[cls]

    def numeric(self, v, n=30):
        """Numerical value with LY = ln(y0/4), LAA = ln(a a')."""
        return sp.N(sp.sympify(v).subs({LY: sp.log(self.y0/4), LAA: sp.log(self.a*self.ap)}), n)


def as_ydict(coef, xsym, lnaa_sym):
    """Convert a coefficient function of x (= y/4) with ln(x) and lnaa into {k: c_k(Y)} with ln(Y/4)
    powers, and LAA kept as a formal factor inside c_k."""
    c = sp.expand(coef).subs(lnaa_sym, LAA)
    Ls = sp.Symbol('Ls')
    c = sp.expand(sp.expand_log(c, force=True).subs(sp.log(xsym), Ls)).subs(xsym, Y/4)
    poly = sp.Poly(sp.expand(c), Ls)
    out = {}
    for (k,), v in poly.terms():
        out[k] = sp.simplify(v)
    return out
