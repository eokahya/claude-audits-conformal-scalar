"""g03lib.py -- machinery for global test G03 (Paper B, kinetic-kinetic 3-point part).

Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3.  Written for G03, sharing no code with T14-T17, T24,
G01 or G02.  Everything is exact rational arithmetic (fractions.Fraction).

Contents
  * Jets: truncated multivariate Taylor polynomials in the displacement variables t_k of the 2D coordinates
    (eta, x_1..x_{D-1}, eta', x'_1..x'_{D-1}) around a rational point.  Bi-jets (unprimed degree <= 2, primed
    degree <= 2) give every derivative d^alpha d'^alpha' with |alpha|, |alpha'| <= 2; uni-jets (x' fixed, total
    degree <= N) carry the external operators Box, Lap.
  * Generic powers with a formal factor: for f = sum_s c_s y^s with all s in s0 + Z, the values f^(k)(y0) are
    returned divided by y0^s0 (exact rationals).  Both sides of every comparison carry the same y0^s0.
  * Propagators: graviton tensors B (42)-(44), D = 4 functions A = 4/y - 2 ln y + c + 2 ln(aa'), B = C = F = 4/y
    (units N = H^2/16pi^2, k = 2N), conformal propagator iDelta_cf = (aa')^{D/2-1} F (B (58)).
  * The kinetic vertex from the printed Lagrangian B (21) by sympy's Euler-Lagrange routine, and the 3-point
    kernel from the definition B (13)/(22): -iM^2 = <i dS/dphi(x) i dS/dphi(x')>_0, contracted component by
    component (no pre-contracted form, no d'_i = -d_i).
  * The nine terms of B (62), evaluated by the Leibniz rule from derivative tables.
  * Power sums (class PS), the printed rows of Tables XI-XX (own transcription, pp. 32-36, 170-300 dpi), and
    the ledger (T16 derived) rows, encoded from the T16 unit brackets U1, U2, U3+U4, U5, U6+U7, U8.
  * The eleven operators B (90)-(100) and the Table VI operators on uni-jets.
"""
from fractions import Fraction as Fr
from math import factorial
import itertools
import sympy as sp

# ============================================================================ exact helpers

def ratpow(a, s):
    """exact a^s for rational a > 0 and rational s, if rational (else error)."""
    a = Fr(a); s = Fr(s)
    num = sp.Rational(a.numerator, a.denominator) ** sp.Rational(s.numerator, s.denominator)
    if not num.is_Rational:
        raise ValueError('irrational power %s^%s' % (a, s))
    return Fr(int(num.p), int(num.q))


def binom(s, k):
    """generalized binomial coefficient (s choose k), s rational."""
    r = Fr(1)
    for j in range(k):
        r *= (Fr(s) - j)
    return r / factorial(k)


def falling(s, k):
    r = Fr(1)
    for j in range(k):
        r *= (Fr(s) - j)
    return r


# ============================================================================ jets

class Jet:
    """Truncated Taylor polynomial: dict monomial(tuple of nv ints) -> Fraction.
    groups: list of tuples of variable indices; valid: per-group maximal degree that is exact."""
    __slots__ = ('c', 'groups', 'valid')

    def __init__(self, c, groups, valid):
        self.c = c
        self.groups = groups
        self.valid = tuple(valid)

    def _ok(self, m, valid):
        for g, cap in zip(self.groups, valid):
            if sum(m[i] for i in g) > cap:
                return False
        return True

    def __add__(self, o):
        if not isinstance(o, Jet):
            o = self.const(o)
        v = tuple(min(a, b) for a, b in zip(self.valid, o.valid))
        c = dict()
        for m, x in itertools.chain(self.c.items(), o.c.items()):
            if self._ok(m, v):
                c[m] = c.get(m, 0) + x
        return Jet({m: x for m, x in c.items() if x != 0}, self.groups, v)

    __radd__ = __add__

    def __neg__(self):
        return Jet({m: -x for m, x in self.c.items()}, self.groups, self.valid)

    def __sub__(self, o):
        return self + (-o if isinstance(o, Jet) else -Fr(o))

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, k):
        k = Fr(k)
        if k == 0:
            return Jet({}, self.groups, self.valid)
        return Jet({m: x * k for m, x in self.c.items()}, self.groups, self.valid)

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return self.scale(o)
        v = tuple(min(a, b) for a, b in zip(self.valid, o.valid))
        c = {}
        items_b = list(o.c.items())
        for ma, xa in self.c.items():
            for mb, xb in items_b:
                m = tuple(i + j for i, j in zip(ma, mb))
                if self._ok(m, v):
                    c[m] = c.get(m, 0) + xa * xb
        return Jet({m: x for m, x in c.items() if x != 0}, self.groups, v)

    __rmul__ = __mul__

    def const(self, k):
        nv = len(next(iter(self.c))) if self.c else self.nv()
        return Jet({(0,) * nv: Fr(k)} if k != 0 else {}, self.groups, (10**6,) * len(self.groups))

    def nv(self):
        return 1 + max(max(g) for g in self.groups)

    def d(self, k):
        """partial derivative with respect to t_k; validity of k's group drops by one."""
        c = {}
        for m, x in self.c.items():
            if m[k] > 0:
                mm = list(m); mm[k] -= 1
                c[tuple(mm)] = c.get(tuple(mm), 0) + x * m[k]
        v = list(self.valid)
        for gi, g in enumerate(self.groups):
            if k in g:
                v[gi] -= 1
        return Jet(c, self.groups, v)

    def value(self):
        return self.c.get((0,) * self.nv(), Fr(0))

    def deriv(self, idx):
        """d^alpha f at the point, alpha given as list of variable indices (with repetition)."""
        nv = self.nv()
        m = [0] * nv
        for i in idx:
            m[i] += 1
        for g, cap in zip(self.groups, self.valid):
            if sum(m[i] for i in g) > cap:
                raise ValueError('derivative beyond jet validity')
        f = 1
        for e in m:
            f *= factorial(e)
        return self.c.get(tuple(m), Fr(0)) * f


def compose(coeffs, delta, one):
    """sum_k coeffs[k] delta^k, delta nilpotent jet; one = unit jet."""
    out = one.scale(coeffs[0])
    p = one
    for k in range(1, len(coeffs)):
        p = p * delta
        if coeffs[k] != 0:
            out = out + p.scale(coeffs[k])
    return out


# ============================================================================ points and base jets

class Point:
    """A point pair x != x' in conformal coordinates.  a = -1/(H eta).  t-variables: 0..D-1 unprimed (0 = eta),
    D..2D-1 primed.  mode 'bi' (bidegree caps cu, cp) or 'uni' (x' fixed, total degree N)."""

    def __init__(self, D, H, a, ap, xs, xps, mode='bi', caps=(2, 2), N=4):
        self.D, self.H, self.a, self.ap = D, Fr(H), Fr(a), Fr(ap)
        self.eta = -1 / (self.H * self.a)
        self.etap = -1 / (self.H * self.ap)
        self.xs = [Fr(v) for v in xs]
        self.xps = [Fr(v) for v in xps]
        assert len(self.xs) == D - 1 and len(self.xps) == D - 1
        self.mode = mode
        if mode == 'bi':
            self.nv = 2 * D
            self.groups = [tuple(range(D)), tuple(range(D, 2 * D))]
            self.valid = caps
        else:
            self.nv = D
            self.groups = [tuple(range(D))]
            self.valid = (N,)
        self.one = Jet({(0,) * self.nv: Fr(1)}, self.groups, self.valid)
        S0 = sum((u - v) ** 2 for u, v in zip(self.xs, self.xps)) - (self.eta - self.etap) ** 2
        self.y0 = self.a * self.ap * self.H ** 2 * S0
        assert self.y0 != 0
        self._build()

    def var(self, k):
        m = [0] * self.nv; m[k] = 1
        return Jet({tuple(m): Fr(1)}, self.groups, self.valid)

    def _inv_eta(self, k, e0):
        """jet of 1/(e0 + t_k)."""
        nmax = 8
        c = {}
        for n in range(nmax + 1):
            m = [0] * self.nv; m[k] = n
            c[tuple(m)] = Fr((-1) ** n) / e0 ** (n + 1)
        j = Jet(c, self.groups, self.valid)
        return j * self.one

    def _pow_eta(self, k, e0, s):
        """jet of (e0 + t_k)^s / e0^s = (1 + t_k/e0)^s."""
        c = {}
        for n in range(9):
            m = [0] * self.nv; m[k] = n
            c[tuple(m)] = binom(s, n) / e0 ** n
        return Jet(c, self.groups, self.valid) * self.one

    def _build(self):
        D = self.D
        bi = self.mode == 'bi'
        eta = self.one.scale(self.eta) + self.var(0)
        etap = (self.one.scale(self.etap) + self.var(D)) if bi else self.one.scale(self.etap)
        S = (eta - etap) * (eta - etap) * (-1)
        for i in range(1, D):
            xi = self.one.scale(self.xs[i - 1]) + self.var(i)
            xpi = (self.one.scale(self.xps[i - 1]) + self.var(D + i)) if bi else self.one.scale(self.xps[i - 1])
            S = S + (xi - xpi) * (xi - xpi)
        inv_e = self._inv_eta(0, self.eta)
        inv_ep = self._inv_eta(D, self.etap) if bi else self.one.scale(1 / self.etap)
        y = S * inv_e * inv_ep                       # y = aa'H^2 S = S/(eta eta')
        self.yjet = y
        assert y.value() == self.y0
        self.delta = y - self.y0
        self.etajet = eta
        # powers of delta
        nmax = sum(self.valid) if bi else self.valid[0]
        self.dpow = [self.one]
        for k in range(1, nmax + 1):
            self.dpow.append(self.dpow[-1] * self.delta)
        self.nmax = nmax

    # ----- functions of y
    def fy(self, ders):
        """jet of f(y) from the list ders[k] = f^(k)(y0) (k = 0..nmax)."""
        out = self.one.scale(0)
        for k in range(min(len(ders), self.nmax + 1)):
            if ders[k] != 0:
                out = out + self.dpow[k].scale(Fr(ders[k]) / factorial(k))
        return out

    def ders_power(self, s, kmax=None):
        """formal derivatives of y^s at y0, divided by y0^s."""
        kmax = self.nmax if kmax is None else kmax
        return [falling(s, k) / self.y0 ** k for k in range(kmax + 1)]

    def aap_pow(self, s):
        """jet of (aa')^s (exact; a, a' must make a^s, a'^s rational)."""
        D = self.D
        # a = -1/(H eta): a^s = a0^s (eta/eta0)^(-s)
        ja = self._pow_eta(0, self.eta, -Fr(s)).scale(ratpow(self.a, s))
        if self.mode == 'bi':
            jap = self._pow_eta(D, self.etap, -Fr(s)).scale(ratpow(self.ap, s))
        else:
            jap = self.one.scale(ratpow(self.ap, s))
        return ja * jap

    def ln_aap_nc(self):
        """jet of ln(aa') - ln(a0 a0') = -ln(1 + t0/eta0) - ln(1 + t0'/eta0')."""
        def lnser(k, e0):
            c = {}
            for n in range(1, 9):
                m = [0] * self.nv; m[k] = n
                c[tuple(m)] = -Fr((-1) ** (n + 1), n) / e0 ** n
            return Jet(c, self.groups, self.valid) * self.one
        j = lnser(0, self.eta)
        if self.mode == 'bi':
            j = j + lnser(self.D, self.etap)
        return j


# ============================================================================ graviton tensors B (42)-(44)

def tensors(D):
    """[T^I]_{abcd} with lower indices, I = 'A','B','C'; returns dict I -> dict (a,b,c,d) -> Fraction."""
    eb = lambda a, b: Fr(1) if (a == b and a != 0) else Fr(0)
    d0 = lambda a: Fr(1) if a == 0 else Fr(0)
    T = {'A': {}, 'B': {}, 'C': {}}
    rng = range(D)
    for a, b, c, d in itertools.product(rng, rng, rng, rng):
        tA = (eb(a, c) * eb(d, b) + eb(a, d) * eb(c, b)) - Fr(2, D - 3) * eb(a, b) * eb(c, d)
        # -4 delta^0_(a etabar_b)(c delta^0_d): symmetrize in (ab) and (cd)
        s = Fr(0)
        for (p, q) in ((a, b), (b, a)):
            for (r, t) in ((c, d), (d, c)):
                s += d0(p) * eb(q, r) * d0(t)
        tB = -4 * s / 4
        tC = Fr(2, (D - 2) * (D - 3)) * ((D - 3) * d0(a) * d0(b) + eb(a, b)) * ((D - 3) * d0(c) * d0(d) + eb(c, d))
        for I, v in (('A', tA), ('B', tB), ('C', tC)):
            if v != 0:
                T[I][(a, b, c, d)] = v
    return T


# ============================================================================ vertex from B (21)

def kinetic_vertex(D):
    """delta S/delta phi from L = -(1/2) kappa d_mu phi d_nu phi (-h^{mu nu} + (1/2) eta^{mu nu} h), kappa = 1.
    Returns list of (coeff, (a,b) with a<=b, alpha (var list), beta (var list)) meaning
    coeff * d^alpha h_ab * d^beta phi, and the reconstruction residual (sympy)."""
    X = sp.symbols('x0:%d' % D)
    phi = sp.Function('phi')(*X)
    hf = {}
    for a in range(D):
        for b in range(a, D):
            hf[(a, b)] = sp.Function('h%d%d' % (a, b))(*X)
    h = lambda a, b: hf[(min(a, b), max(a, b))]
    eta = [(-1 if m == 0 else 1) for m in range(D)]
    tr = sum(eta[m] * h(m, m) for m in range(D))
    L = 0
    for m in range(D):
        for n in range(D):
            hup = eta[m] * eta[n] * h(m, n)
            etaup = eta[m] if m == n else 0
            L += sp.Rational(-1, 2) * sp.diff(phi, X[m]) * sp.diff(phi, X[n]) * (-hup + sp.Rational(1, 2) * etaup * tr)
    EL = sp.euler_equations(L, [phi], X)[0].lhs
    EL = sp.expand(EL)
    terms = []
    inv = {v: k for k, v in hf.items()}
    for t in sp.Add.make_args(EL):
        coeff = sp.Integer(1); hpart = None; ppart = None
        for f in sp.Mul.make_args(t):
            if f.is_number:
                coeff *= f
            elif isinstance(f, sp.Derivative) and f.expr == phi:
                ppart = [X.index(v) for v, cnt in f.variable_count for _ in range(cnt)]
            elif isinstance(f, sp.Derivative) and f.expr in inv:
                hpart = (inv[f.expr], [X.index(v) for v, cnt in f.variable_count for _ in range(cnt)])
            elif f in inv:
                hpart = (inv[f], [])
            elif f == phi:
                ppart = []
            else:
                raise ValueError('unexpected factor %s' % f)
        assert hpart is not None and ppart is not None, t
        terms.append((Fr(int(coeff.p), int(coeff.q)), hpart[0], hpart[1], ppart))
    # reconstruction check
    rec = 0
    for c, ab, al, be in terms:
        hh = hf[ab]
        for i in al:
            hh = sp.diff(hh, X[i])
        pp = phi
        for i in be:
            pp = sp.diff(pp, X[i])
        rec += sp.Rational(c.numerator, c.denominator) * hh * pp
    resid = sp.expand(rec - EL)
    return terms, resid


def direct_kernel(D, terms, T, tabs_h, tab_cf):
    """-iM^2 from the definition: i*i * sum_{t,t'} c c' <d^al h_ab d'^al' h_cd> <d^be phi d'^be' phi>.
    tabs_h: dict I -> Jet of iDelta_I (bi-jet); tab_cf: bi-jet of iDelta_cf.
    Returns dict I -> value (contribution of T^I iDelta_I)."""
    out = {I: Fr(0) for I in tabs_h}
    cacheh = {}
    cachep = {}
    for (c1, ab, al1, be1) in terms:
        for (c2, cd, al2, be2) in terms:
            al = list(al1) + [D + i for i in al2]
            be = list(be1) + [D + i for i in be2]
            kb = tuple(sorted(be))
            if kb not in cachep:
                cachep[kb] = tab_cf.deriv(be)
            g = cachep[kb]
            if g == 0:
                continue
            ka = tuple(sorted(al))
            for I, J in tabs_h.items():
                tv = T[I].get(ab + cd)
                if tv is None:
                    continue
                key = (I, ka)
                if key not in cacheh:
                    cacheh[key] = J.deriv(al)
                out[I] += -(c1 * c2) * tv * cacheh[key] * g
    return out


# ============================================================================ the nine terms of B (62)

def term62(X, G, mu, nu, rho, sig):
    """d_mu d'_nu [ X d_rho d'_sig G ] by the Leibniz rule (mu, rho unprimed vars; nu, sig primed vars)."""
    return (X.deriv([mu, nu]) * G.deriv([rho, sig]) + X.deriv([mu]) * G.deriv([rho, sig, nu])
            + X.deriv([nu]) * G.deriv([mu, rho, sig]) + X.deriv([]) * G.deriv([mu, rho, sig, nu]))


def nine_terms(D, XA, XB, XC, G):
    """the nine brackets of (62) WITHOUT their coefficients; returns list t[1..9] (index 0 unused)."""
    sp_ = range(1, D)
    P = lambda i: D + i
    t = [None] * 10
    t[1] = sum(term62(XA, G, i, P(i), j, P(j)) for i in sp_ for j in sp_)
    t[2] = term62(XA, G, 0, P(0), 0, P(0))
    t[3] = sum(term62(XA, G, i, P(0), i, P(0)) for i in sp_)
    t[4] = sum(term62(XA, G, 0, P(i), 0, P(i)) for i in sp_)
    t[5] = sum(term62(XB, G, 0, P(0), i, P(i)) for i in sp_)
    t[6] = sum(term62(XB, G, i, P(0), 0, P(i)) for i in sp_)
    t[7] = sum(term62(XB, G, 0, P(i), i, P(0)) for i in sp_)
    t[8] = sum(term62(XB, G, i, P(i), 0, P(0)) for i in sp_)
    t[9] = term62(XC, G, 0, P(0), 0, P(0))
    return t


def CA_CC(D):
    return Fr(D - 1, D - 3), Fr(2 * (D - 2), D - 3)


def C62(D):
    CA, CC = CA_CC(D)
    return {1: -1, 2: CA, 3: -1, 4: -1, 5: 1, 6: 1, 7: 1, 8: 1, 9: -CC}


# ============================================================================ power sums

class PS:
    """sum_s c_s y^s, exponents s Fractions."""
    __slots__ = ('t',)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    @staticmethod
    def mono(s, c=1):
        return PS({Fr(s): Fr(c)})

    def __add__(self, o):
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, 0) + v
        return PS(t)

    def __neg__(self):
        return PS({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if isinstance(o, PS):
            t = {}
            for k1, v1 in self.t.items():
                for k2, v2 in o.t.items():
                    t[k1 + k2] = t.get(k1 + k2, 0) + v1 * v2
            return PS(t)
        o = Fr(o)
        return PS({k: v * o for k, v in self.t.items()})

    __rmul__ = __mul__

    def d(self, n=1):
        p = self
        for _ in range(n):
            p = PS({k - 1: v * k for k, v in p.t.items()})
        return p

    def I(self, n=1):
        p = self
        for _ in range(n):
            assert all(k != -1 for k in p.t), 'I[y^-1] not a power'
            p = PS({k + 1: v / (k + 1) for k, v in p.t.items()})
        return p

    def ders(self, y0, s0, kmax):
        """f^(k)(y0)/y0^s0, k = 0..kmax (all exponents in s0 + Z)."""
        out = []
        for k in range(kmax + 1):
            v = Fr(0)
            for s, c in self.t.items():
                e = s - s0 - k
                assert e.denominator == 1, 'exponent not in s0 + Z'
                v += c * falling(s, k) * Fr(y0) ** int(e)
            out.append(v)
        return out


Yv = lambda k=1: PS.mono(k)          # the function y^k


def ypoly(*cs):
    """polynomial c0 + c1 y + c2 y^2 ... as PS"""
    return PS({Fr(k): Fr(c) for k, c in enumerate(cs)})


def d(f, n=1):
    return f.d(n)


def I(f, n=1):
    return f.I(n)


OPS = ['alpha', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']
TABLE_OF = dict(zip(OPS, ['XI', 'XII', 'XIII', 'XIV', 'XV', 'XVI', 'XVII', 'XVIII', 'XIX', 'XX']))


# ============================================================================ printed rows (own transcription)

def printed_rows(D, X, F, part, variant=()):
    """Printed rows of Tables XI-XX (Paper B v3, pp. 32-36), own transcription from 170/300 dpi renders.
    part: 'A_CA' (C_A f(A) without C_A^{-1} marker), 'A_unit' (C_A^{-1}-marked entries times C_A), 'B', 'C'.
    X = A, B or C (PS), F = F (PS).  Returns dict op -> PS.
    variant flags: 'alpha1' (XI factor 2 -> 1), 'g1B_half' (XIII f(B) 1/4 -> 1/2), 'e2B_prime' (XVIII y[BF] ->
    y[BF']), 'glyph_e2_I2' (XVIII C_A^{-1} entry 'I^[AF']' read I^2), 'glyph_e3_I2' (XIX f(A) 'yI^[A'F']' read I^2)."""
    D = Fr(D); n0 = D / 2 - 1; h = Fr(1, 2)
    y = Yv(); one = ypoly(1)
    two_y = ypoly(2, -1)
    PFx = X * F; P1F = d(X) * F; PF1 = X * d(F); PF2 = X * d(F, 2); P1F1 = d(X) * d(F)
    c44 = D * D - 4 * D + 4
    r = {}
    if part in ('A_CA', 'C'):
        r['alpha'] = I(PF2, 2) * (1 if 'alpha1' in variant else 2)
        r['beta2'] = PFx * (-n0 * D / 4) + I(P1F) * (n0 * h * (D - 1)) + I(P1F1) - I(P1F1, 2) * (h * (D - 1))
        r['gamma1'] = (PFx * (-n0 * (D / 2) * c44) + I(P1F) * (n0 * (D - 1) * c44)
                       + (ypoly((n0 ** 2 - 1) * 2 - 2 * (D - 1), -(n0 ** 2 - 1))) * I(P1F1)
                       + I(P1F1, 2) * (n0 * (D - 1)) + y * I(P1F1) * (D - 1)
                       - I(P1F1, 2) * ((D - 1) * Fr(1, 4) * c44))
        r['gamma2'] = (y * d(PFx) * (-n0 * D / 4) + y * P1F * (n0 * (D - 1) * h)
                       - y * (ypoly(0, 4, -1) * d(P1F1) + ypoly(2 * D, -D) * P1F1) * h
                       + two_y * y * P1F1 * h - y * I(P1F1) * (D - 1))
        r['gamma3'] = ((y * d(PFx) * (D - 1) + Yv(2) * d(PFx, 2)) * (-n0 * D / 4)
                       + (y * P1F * (D - 1) + Yv(2) * d(P1F)) * (n0 * (D - 1) * h)
                       - y * P1F1 * 2
                       + two_y * (y * P1F1 * (D - 1) + Yv(2) * d(P1F1)) * h
                       - (y * I(P1F1) * (D - 1) + Yv(2) * P1F1) * ((D - 1) * h))
        r['delta'] = I(PF1, 2) * (n0 / 4) - I(PF2, 2) + I(P1F1, 3) * Fr(1, 4)
        r['eps1'] = ((I(PFx) * h - PFx) * (-n0 * D / 4)
                     + I(PF1, 2) * (n0 * Fr(1, 8) * c44)
                     + (I(P1F, 2) * h - I(P1F)) * (n0 * (D - 1))
                     + I(P1F1, 3) * ((n0 ** 2 - 1 - n0) * h) - I(y * P1F1, 2) * h + I(P1F1, 2) * 2
                     + (I(P1F1) * (-2) + I(y * d(P1F1), 2))
                     - (I(P1F1, 3) * h - I(P1F1, 2)) * (D - 1))
        r['eps2'] = y * I(PF1) * (n0 / 4) + I(PF1, 2) * Fr(1, 4)
        g3 = 2 if ('glyph_e3_I2' in variant and part == 'A_CA') else 1
        r['eps3'] = ((y * I(PF1) * (D - 1) * h + Yv(2) * PF1 * h) * (n0 * h)
                     + (y * I(P1F1, g3) * (D - 1) * h + Yv(2) * I(P1F1) * h) * h)
        r['zeta'] = ((I(PF1, 3) * h - I(PF1, 2)) * (n0 * h) + I(PF2, 2) - I(P1F1, 3) * h + I(PF1, 2) * (n0 * h))
    elif part == 'A_unit':
        r['delta'] = I(PF2, 2)
        r['eps1'] = I(P1F1) * (-2 * (D - 1)) - (I(PF1) * (n0 * (D - 1)) + I(P1F1, 2) * (D - 1))
        g2 = 2 if 'glyph_e2_I2' in variant else 1
        r['eps2'] = -(I(PF1, g2) * n0 + I(P1F1, 2)) * (D / 2)
        r['eps3'] = -(y * PF1 * n0 + y * I(P1F1))
        r['zeta'] = -I(PF2, 2) + (I(PF2, 2) * (-2) + I(P1F1, 3) * h)
    elif part == 'B':
        r['beta2'] = I(P1F1) * (-(D - 1))
        fac = h if 'g1B_half' in variant else Fr(1, 4)
        r['gamma1'] = I(P1F1) * (-(D - 1) * fac * c44)
        r['gamma2'] = y * P1F1 * (-(D - 1))
        r['gamma3'] = (y * P1F1 * (D - 1) + Yv(2) * d(P1F1)) * (-(D - 1))
        r['delta'] = I(PF2, 2) * (-h) - I(PF2, 2)
        r['eps1'] = (I(PF2, 2) * (-n0 ** 2) - (I(P1F1, 2) * h - I(P1F1)) * (2 * (D - 1)) + I(PF1) * n0
                     + I(P1F1, 2) * (D / 2) - PFx * n0 ** 2 + I(P1F1) * (2 * (D - 1)))
        last = PF1 if 'e2B_prime' in variant else PFx
        r['eps2'] = (y * I(PF2) * (-h) - (I(PF1) + I(y * PF2)) + I(P1F1, 2) * (D / 2)
                     - (ypoly(0, 4, -1) * PF2 + ypoly(2 * D, -D) * PF1) * h - y * last * h)
        r['eps3'] = (-(y * I(PF2) * (D - 1) + Yv(2) * PF2) * h - (I(PF1) + I(y * PF2)) * n0
                     - y * PF1 - Yv(2) * PF2 + y * I(P1F1) - (y * PF1 * (D - 1) + Yv(2) * PF2) * h)
        r['zeta'] = I(PF2, 2) - I(PF1, 2) * (n0 * h) + (I(PF2, 2) * 2 - I(P1F1, 3) * h) + I(PF2, 2)
    return r


# ============================================================================ ledger (T16 derived) rows

def _Bop(g, D):
    return ypoly(0, 4, -1) * d(g, 2) + ypoly(2 * D, -D) * d(g)


def _add(*pairs):
    out = {}
    for dd, c in pairs:
        for k, g in dd.items():
            out[k] = out.get(k, PS()) + g * c
    return out


def derived_rows(D, X, F, part):
    """Ledger rows (T16 derived, corrected outputs (3)), encoded from the T16 unit brackets:
    A_CA = U2(A), A_unit = -U1(A) - (U3+U4)(A), B = U5(B) + (U6+U7)(B) + U8(B), C = U2(C) (entering with -C_C).
    Formulas re-typed from the T16 notes/derived.py building blocks H2dd, Lapdd, Quart (no code imported)."""
    D = Fr(D); n0 = D / 2 - 1; m = D * (D - 2) / 4; h = Fr(1, 2)
    y = Yv()

    def H2dd(g):
        return {'gamma3': (y * d(g) * (D - 1) + Yv(2) * d(g, 2)) * h, 'beta2': g * h,
                'gamma2': y * d(g) * h, 'gamma1': g * ((D - 2) ** 2 / 4), 'eps1': I(g) * h - g}

    def Lapdd(g):
        return {'eps3': (y * d(g) * (D - 1) + Yv(2) * d(g, 2)) * h, 'delta': g * h,
                'eps2': y * d(g) * h, 'eps1': g * n0 ** 2, 'zeta': -g}

    def Quart(G):
        return {'alpha': G, 'gamma1': G * m ** 2 + _Bop(G, D) * (-2 * m), 'delta': -G, 'eps2': G * m, 'zeta': G}

    G = I(X * d(F, 2), 2)
    K = I(d(X) * d(F))
    W = I(X * d(F)) * n0 + I(d(X) * d(F), 2)
    if part in ('A_CA', 'C'):
        return _add((H2dd(X * F), -n0 * D / 2), (Lapdd(I(X * d(F), 2)), n0 / 2), (H2dd(I(d(X) * F)), n0 * (D - 1)),
                    (Lapdd(I(K, 2)), h), (H2dd(ypoly(2, -1) * K - I(K) * (D - 1)), 1), (Quart(G), 1),
                    (H2dd(G), n0 * D / 2), (Lapdd(I(G)), -n0 / 2))
    if part == 'A_unit':
        U1 = {'zeta': G, 'eps1': K * (2 * (D - 1))}
        U34 = {'eps2': W * (D / 2), 'eps3': y * d(W) - y * d(G) * n0, 'eps1': W * (D - 1) - G * (n0 * (D - 1)),
               'zeta': I(W) * Fr(-1, 2) + I(G) * (n0 / 2) + G * 2, 'delta': -G}
        return _add((U1, -1), (U34, -1))
    if part == 'B':
        U5 = _add((Lapdd(G), -1), (H2dd(K), -2 * (D - 1)))
        U67 = {'eps1': W - G * (n0 * (D - 1)), 'zeta': I(W) * Fr(-1, 2) + G * 2 + I(G) * (n0 / 2),
               'eps3': -(y * d(G) * (D - 1) + Yv(2) * d(G, 2)), 'delta': -G, 'eps2': -(y * d(G))}
        U8 = {'eps3': (y * X * d(F) * (D - 1) + Yv(2) * X * d(F, 2)) * Fr(-1, 2),
              'eps2': (y * X * d(F) + X * _Bop(F, D)) * Fr(-1, 2),
              'eps1': X * F * (-n0 ** 2) + K * (2 * (D - 1)), 'zeta': G}
        return _add((U5, 1), (U67, 1), (U8, 1))
    raise KeyError(part)


# ============================================================================ external operators on uni-jets

class OpEngine:
    """Values at a uni-jet point of prefactor * Box^nb Lap^nl applied to delta^k = (y - y0)^k, k = 0..N.
    Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap with a^-1 = -H eta (B (55))."""

    def __init__(self, pt):
        assert pt.mode == 'uni'
        self.pt = pt
        D, H = pt.D, pt.H
        self.ainv = pt.etajet.scale(-H)
        self.ainv2 = self.ainv * self.ainv
        self.cache = {}

    def lap(self, J):
        D = self.pt.D
        out = None
        for i in range(1, D):
            t = J.d(i).d(i)
            out = t if out is None else out + t
        return out

    def box(self, J):
        D, H = self.pt.D, self.pt.H
        J0 = J.d(0)
        return (self.ainv2 * J0.d(0)).scale(-1) + (self.ainv * J0).scale(-(D - 2) * H) + self.ainv2 * self.lap(J)

    def apply(self, nb, nl, k):
        key = (nb, nl, k)
        if key not in self.cache:
            J = self.pt.dpow[k]
            for _ in range(nl):
                J = self.lap(J)
            for _ in range(nb):
                J = self.box(J)
            self.cache[key] = J.value()
        return self.cache[key]

    def on_ders(self, nb, nl, ders):
        """Box^nb Lap^nl f at the point, f given by f^(k)(y0)."""
        return sum(Fr(ders[k]) / factorial(k) * self.apply(nb, nl, k) for k in range(len(ders)) if ders[k] != 0)


def B_operator(op, pt, eng, ders):
    """X[f] for the eleven operators of B (90)-(100) (beta1 not needed)."""
    D, H, a, ap = pt.D, pt.H, pt.a, pt.ap
    p = a * ap; s = a * a + ap * ap
    P = lambda e: ratpow(p, Fr(D, 2) + e)
    if op == 'alpha':
        return P(1) * eng.on_ders(2, 0, ders)
    if op == 'beta1':
        return P(1) * H ** 2 * eng.on_ders(1, 0, ders)
    if op == 'beta2':
        return P(0) * s * H ** 2 * eng.on_ders(1, 0, ders)
    if op == 'gamma1':
        return P(1) * H ** 4 * Fr(ders[0])
    if op == 'gamma2':
        return P(0) * s * H ** 4 * Fr(ders[0])
    if op == 'gamma3':
        return P(0) * (a + ap) ** 2 * H ** 4 * Fr(ders[0])
    if op == 'delta':
        return P(-1) * s * eng.on_ders(1, 1, ders)
    if op == 'eps1':
        return P(0) * H ** 2 * eng.on_ders(0, 1, ders)
    if op == 'eps2':
        return P(-1) * s * H ** 2 * eng.on_ders(0, 1, ders)
    if op == 'eps3':
        return P(-1) * (a + ap) ** 2 * H ** 2 * eng.on_ders(0, 1, ders)
    if op == 'zeta':
        return P(-1) * eng.on_ders(0, 2, ders)
    raise KeyError(op)


PREF_NAMES = {'aa3': "(aa')^3", 'aa2s': "(aa')^2(a^2+a'^2)", 'aa2': "(aa')^2", 'aa1s': "(aa')(a^2+a'^2)", 'aa1': "aa'"}


def table_prefactor(key, pt):
    a, ap = pt.a, pt.ap
    p = a * ap; s = a * a + ap * ap
    return {'aa3': p ** 3, 'aa2s': p ** 2 * s, 'aa2': p ** 2, 'aa1s': p * s, 'aa1': p}[key]


def row_name(key):
    pref, nb, nl = key
    hp = 4 - 2 * nb - 2 * nl
    s = PREF_NAMES[pref]
    if hp > 0:
        s += ' H^%d' % hp
    if nl == 1:
        s += ' Lap'
    if nl == 2:
        s += ' Lap^2'
    if nb == 1:
        s += ' Box'
    if nb > 1:
        s += ' Box^%d' % nb
    if hp < 0:
        s += ' /H^%d' % (-hp)
    return s
