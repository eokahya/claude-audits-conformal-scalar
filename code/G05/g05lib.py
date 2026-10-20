"""
g05lib.py -- engine for global test G05 (divergence and counterterm consistency).

Written for G05; it shares no code with T10, T11, T13-T15, T23, T25, T27 or T28.

Contents
  1. Local differential operators in the rescaled frame, acting on functions of (eta, x):
         O = sum_{m,n} c_{m,n}(a, ln a) d0^m Lap^n ,
     with a = a(eta), d0 a = H a^2, d0 ln a = H a.  Exact composition (Leibniz), flat-measure adjoint.
     A local kernel K(x,x') = O_x delta^D(x-x') acts on a test function as g -> O g.
  2. The structure basis S1..S9 of T10 (the same as Paper A Tables I-III and Paper B Tables III-IX):
         S1 = a^2 Box^2, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S5 = H a d0 Box, S6 = H^3 a d0,
         S7 = Lap Box, S8 = a^-2 Lap^2, S9 = H a^-1 Lap d0,
     with Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap  (A (62) = B (55)), and an exact decomposition
     of any operator of the right weight into S1..S9 plus (ln a) x S1..S9 (left multiplication).
  3. The symmetric ln(aa') convention used by T13/T15:  ln(aa') O delta  acts as  g -> ln a O g + O(ln a g).
  4. A bilocal calculus for the 3-point local parts: kernels c(eta,eta') d0^m Lap^n G(x-x') and
     c(eta,eta') d0^m Lap^n delta^D(x-x'), where G = i Delta_cf is the flat massless propagator with
     d^2 G = (-d0^2 + Lap) G = i delta^D.  Outer derivatives act on everything at their point, d' = -d on
     functions of x-x'.  Canonical reduction d0^2 G -> Lap G - i delta; local part converted to x-only
     coefficients with  c(eta,eta') d0^m delta = sum_j C(m,j) (d_{eta'}^j c)|_{eta'=eta} d0^(m-j) delta.
  5. Laurent data in D = 4 + eps with K = H^(D-4)/(4 pi)^(D/2) kept unexpanded.

All arithmetic is exact (sympy).
"""
import sympy as sp

D, H, eps = sp.symbols('D H epsilon')
a, la = sp.symbols('a l_a', positive=True)         # a(eta), ln a(eta)
ap, lap = sp.symbols('ap l_ap', positive=True)     # a(eta'), ln a(eta')
Pc = sp.Symbol('Pc')                                # pi cot(pi D/2), expanded only in laurent()
gE = sp.EulerGamma

# ---------------------------------------------------------------------------------------------------------
# 1. local operators
# ---------------------------------------------------------------------------------------------------------
def _norm(e):
    return sp.powsimp(sp.expand(e), force=True)


def deta(e):
    """d/d eta at x of a coefficient built from a, l_a (and constants)."""
    return _norm(sp.diff(e, a) * H * a**2 + sp.diff(e, la) * H * a)


def detap(e):
    """d/d eta' at x' of a coefficient built from ap, l_ap."""
    return _norm(sp.diff(e, ap) * H * ap**2 + sp.diff(e, lap) * H * ap)


class Op(dict):
    """{(m, n): coefficient} = sum coefficient * d0^m Lap^n (derivatives act first)."""

    def clean(self):
        out = Op()
        for k, v in self.items():
            v = _norm(v)
            if v != 0:
                out[k] = v
        return out

    def __add__(self, other):
        out = Op(self)
        for k, v in other.items():
            out[k] = out.get(k, 0) + v
        return out.clean()

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, s):
        return Op({k: s * v for k, v in self.items()}).clean()

    def __matmul__(self, other):
        """composition self o other."""
        out = Op()
        for (m1, n1), c1 in self.items():
            for (m2, n2), c2 in other.items():
                dc = c2
                for kk in range(m1 + 1):
                    key = (m1 - kk + m2, n1 + n2)
                    out[key] = out.get(key, 0) + c1 * sp.binomial(m1, kk) * dc
                    dc = deta(dc)
        return out.clean()

    def adjoint(self):
        """flat-measure formal adjoint: (c d0^m Lap^n)^T = (-1)^m d0^m o c o Lap^n."""
        out = Op()
        for (m, n), c in self.items():
            dc = c
            for kk in range(m + 1):
                key = (m - kk, n)
                out[key] = out.get(key, 0) + (-1)**m * sp.binomial(m, kk) * dc
                dc = deta(dc)
        return out.clean()

    def mul_left(self, f):
        return Op({k: f * v for k, v in self.items()}).clean()

    def subs(self, *args, **kw):
        return Op({k: sp.sympify(v).subs(*args, **kw) for k, v in self.items()}).clean()

    def apply(self, g, eta, lap_symbol):
        """apply to g(eta) * exp(i k x1): Lap -> lap_symbol (= -k^2); returns expression (coefficient of the
        plane wave).  Coefficients must be written with a = -1/(H eta) substituted by the caller."""
        tot = 0
        for (m, n), c in self.items():
            tot += c * lap_symbol**n * sp.diff(g, eta, m)
        return tot


def mono(c, m=0, n=0):
    return Op({(m, n): c}).clean()


def opzero(op):
    """robust zero test (rational functions of D are cancelled)."""
    return all(sp.simplify(sp.together(sp.expand(v))) == 0 for v in op.values())


def opeq(o1, o2):
    return opzero(o1 - o2)


ONE = mono(1)
D0 = mono(1, 1, 0)
LAP = mono(1, 0, 1)
BOX = Op({(2, 0): -a**-2, (1, 0): -(D - 2) * H / a, (0, 1): a**-2}).clean()

S_NAMES = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9']
S_TEX = {'S1': r'a^2\square^2', 'S2': r'H^2a^2\square', 'S3': r'H^4a^2', 'S4': r'H^2\nabla^2',
         'S5': r'Ha\partial_0\square', 'S6': r'H^3a\partial_0', 'S7': r'\nabla^2\square',
         'S8': r'a^{-2}\nabla^4', 'S9': r'Ha^{-1}\nabla^2\partial_0'}
S_OPS = {
    'S1': mono(a**2) @ BOX @ BOX,
    'S2': mono(H**2 * a**2) @ BOX,
    'S3': mono(H**4 * a**2),
    'S4': mono(H**2, 0, 1),
    'S5': mono(H * a, 1, 0) @ BOX,
    'S6': mono(H**3 * a, 1, 0),
    'S7': LAP @ BOX,
    'S8': mono(a**-2, 0, 2),
    'S9': mono(H / a, 1, 1),
}
# the 9 monomials (m, n, power of a); the power of H is fixed by dimension: 4 - m - 2n
MONOS = [(4, 0, -2), (2, 1, -2), (0, 2, -2), (3, 0, -1), (1, 1, -1), (2, 0, 0), (0, 1, 0), (1, 0, 1), (0, 0, 2)]


def _monocoeffs(op, tag=''):
    """coefficients of the monomials H^(4-m-2n) a^p d0^m Lap^n (no l_a allowed)."""
    vec = {mn: 0 for mn in MONOS}
    for (m, n), c in op.items():
        c = sp.expand(c)
        for term in sp.Add.make_args(c):
            pw = term.as_powers_dict()
            p = pw.get(a, 0)
            h = pw.get(H, 0)
            if term.has(la) or term.has(ap) or term.has(lap):
                raise ValueError('log/primed symbol in _monocoeffs ' + tag)
            if h != 4 - m - 2 * n:
                raise ValueError('wrong H power %s in term %s (m=%d,n=%d) %s' % (h, term, m, n, tag))
            key = (m, n, p)
            if key not in vec:
                raise ValueError('monomial %s outside the 9-dim space %s' % (str(key), tag))
            vec[key] += sp.simplify(term / (a**p * H**h))
    return vec


_MS = None


def _basis_matrix():
    global _MS
    if _MS is None:
        cols = []
        for nm in S_NAMES:
            v = _monocoeffs(S_OPS[nm], nm)
            cols.append([v[mn] for mn in MONOS])
        _MS = sp.Matrix(cols).T          # rows: monomials, cols: S_j
    return _MS


def to_S(op, tag=''):
    """exact decomposition of an operator (no logs) into S1..S9; returns dict of coefficients."""
    v = _monocoeffs(op, tag)
    rhs = sp.Matrix([v[mn] for mn in MONOS])
    sol = _basis_matrix().LUsolve(rhs)
    return {nm: sp.factor(sp.simplify(sol[i])) for i, nm in enumerate(S_NAMES)}


def split_log(op):
    """op = op0 + l_a * op1 (l_a at most linear); returns (op0, op1)."""
    o0, o1 = Op(), Op()
    for k, c in op.items():
        c = sp.expand(c)
        if sp.degree(c, la) > 1:
            raise ValueError('l_a^2 term')
        o1[k] = c.coeff(la, 1)
        o0[k] = c.coeff(la, 0)
    return o0.clean(), o1.clean()


def to_S_log(op, tag=''):
    """decompose op = sum_j x_j S_j + l_a sum_j y_j S_j  (left multiplication by l_a).
    Returns (x, y) as dicts."""
    o0, o1 = split_log(op)
    return to_S(o0, tag + ':nonlog'), to_S(o1, tag + ':log')


def from_S(vec):
    out = Op()
    for nm, c in vec.items():
        if c != 0:
            out = out + S_OPS[nm].scale(c)
    return out


def sym_ln(op):
    """the T13/T15 convention:  ln(aa') op delta  acts as  g -> l_a op g + op(l_a g)."""
    return op.mul_left(la) + (op @ mono(la))


def svec(**kw):
    v = {nm: 0 for nm in S_NAMES}
    v.update(kw)
    return v


def vadd(*vs):
    out = {nm: 0 for nm in S_NAMES}
    for v in vs:
        for nm in S_NAMES:
            out[nm] = out[nm] + v.get(nm, 0)
    return out


def vscale(v, s):
    return {nm: s * v.get(nm, 0) for nm in S_NAMES}


# ---------------------------------------------------------------------------------------------------------
# allowed space and its annihilator (the functionals are DERIVED in check_G05_basis.py; here only coded)
# ---------------------------------------------------------------------------------------------------------
def Phi(v):
    """the five functionals that vanish exactly on span{V[P1], V[P2], S3, S4} (= span of the three
    de Sitter invariant images and the gauge-induced H^2 Lap counterterm); check_G05_basis.py derives them."""
    return {'Phi5': v['S5'] - 2 * (D - 2) * v['S1'],
            'Phi6': v['S6'] - (D - 2) * v['S2'] + (D - 2)**2 * v['S1'],
            'Phi7': v['S7'], 'Phi8': v['S8'], 'Phi9': v['S9']}


def Phi_sym(v):
    """the three functionals whose vanishing is x <-> x' symmetry (without the flat-limit condition)."""
    return {'sym5': v['S5'] - 2 * (D - 2) * v['S1'],
            'sym6': v['S6'] - (D - 2) * v['S2'] + (D - 2)**2 * v['S1'],
            'sym9': v['S9'] - D * v['S7']}


# ---------------------------------------------------------------------------------------------------------
# 4. bilocal calculus
# ---------------------------------------------------------------------------------------------------------
class Bi(list):
    """list of (coef(a, l_a, ap, l_ap), kind, m, n): kind 'G' -> coef d0^m Lap^n G(x-x'),
    kind 'd' -> coef d0^m Lap^n delta^D(x-x').  d0 always acts on the x argument."""

    def add(self, other):
        return Bi(list(self) + list(other))

    def scale(self, s):
        return Bi([(s * c, k, m, n) for (c, k, m, n) in self])

    def dx0(self):           # outer d0 at x
        out = Bi()
        for c, k, m, n in self:
            out.append((deta(c), k, m, n))
            out.append((c, k, m + 1, n))
        return out

    def dxp0(self):          # outer d'0 at x' (d'0 = -d0 on functions of x - x')
        out = Bi()
        for c, k, m, n in self:
            out.append((detap(c), k, m, n))
            out.append((-c, k, m + 1, n))
        return out

    def lap(self, s=1):      # spatial derivative pair acting on the G / delta part, with sign s
        return Bi([(s * c, k, m, n + 1) for (c, k, m, n) in self])

    def reduce(self):
        """canonical form: d0^m G with m >= 2 -> d0^(m-2) (Lap G - i delta)."""
        work = list(self)
        out = Bi()
        while work:
            c, k, m, n = work.pop()
            if k == 'G' and m >= 2:
                work.append((c, 'G', m - 2, n + 1))
                work.append((-sp.I * c, 'd', m - 2, n))
            else:
                out.append((c, k, m, n))
        return out

    def local_op(self):
        """local part as an x-only operator (Taylor rule in eta' - eta)."""
        op = Op()
        for c, k, m, n in self:
            if k != 'd':
                continue
            dc = c
            for j in range(m + 1):
                cj = _norm(dc.subs({ap: a, lap: la}))
                key = (m - j, n)
                op[key] = op.get(key, 0) + sp.binomial(m, j) * cj
                dc = detap(dc)
        return op.clean()

    def nonlocal_part(self):
        acc = {}
        for c, k, m, n in self:
            if k == 'G':
                acc[(m, n)] = _norm(acc.get((m, n), 0) + c)
        return {kk: v for kk, v in acc.items() if v != 0}


def G_term(c, m=0, n=0):
    return Bi([(sp.sympify(c), 'G', m, n)])


def delta_term(c, m=0, n=0):
    return Bi([(sp.sympify(c), 'd', m, n)])


# ---------------------------------------------------------------------------------------------------------
# 5. Laurent data
# ---------------------------------------------------------------------------------------------------------
def to_eps(e):
    """substitute D = 4 + eps, Pc = pi cot(pi D/2) (exact)."""
    return sp.sympify(e).subs(Pc, sp.pi * sp.cot(sp.pi * D / 2)).subs(D, 4 + eps)


def laurent(e, order=0):
    """returns (residue, finite part) of e(D) at D = 4 (finite part may contain EulerGamma, pi)."""
    ee = to_eps(e)
    s = sp.series(ee, eps, 0, order + 1).removeO()
    s = sp.expand(s)
    res = sp.nsimplify(sp.simplify(s.coeff(eps, -1)), rational=False)
    fin = sp.simplify(s.coeff(eps, 0))
    # sanity: no higher poles
    if sp.simplify(s.coeff(eps, -2)) != 0:
        raise ValueError('double pole in %s' % e)
    return sp.simplify(res), sp.expand(fin)


Gm = sp.gamma(D / 2) / ((D - 4) * (D - 3))          # the table multiplier G (unit U = i K G)
Rr = sp.gamma(D - 1) / sp.gamma(D / 2)               # k = H^2 K R, with K = H^(D-4)/(4 pi)^(D/2)
W = (D - 2) / (8 * (D - 1))                          # kappa~/kappa
CA = (D - 1) / (D - 3)
CC = 2 * (D - 2) / (D - 3)


def fmt(e):
    return str(sp.factor(sp.simplify(e)))
